"""Ring R2: card W-53 on the micro-S0 fixture. Round 1 and the negative control (MR-09, a composition-preserving
shuffle of the seed) are searched in one pass over the target: `pyhmmer.hmmsearch([hmm, shuffled_hmm], block)` per
block, so each shard is read once for both, where the worker read the whole target a second time for the control
(card W-52: two passes of `3,160 s` and `3,140 s` on `r26.11.4`, *measured*, `wilkcomp02`, 2026-12-03).

At the fixed Z (`Z_PROT`, `DOM_Z`) a sequence's scores do not depend on what it is searched with, and the control's
profile is built from the seed alone, before any pass, so nothing about the result may change:

- in-process, on a target of several small shards (micro-S0's unique proteins plus a sequence planted from each
  case's shuffle, so the control finds something): the shards' reader (`fastz.blocks`) is called once per shard per
  round, against once more for today's separate control pass, and the rounds and the control's verdict equal those of
  the two passes exactly, at 1, 2 and 4 threads (pyhmmer's dispatch differs with the number of queries and threads);
- the `hmmsearch` binary as the oracle (AGENTS §5.2; skipped without it): each round's profile and the control's
  profile, searched by HMMER at the same Z and threshold, include the same targets with the same scores and domains;
- through the runner and the worker: a run reads the target once per round (`result.json`'s `target_passes`), its
  outputs are byte-identical to the same run without a negative control, and its control verdict is that of
  `engine.negative_control` (the separate pass) on the run's own staged shards and seed.
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

import pyarrow.parquet as pq
import pytest

from biobox.search import engine, fastz, pack, runner

sys.path.insert(0, str(Path(__file__).parent))
import test_micro_s0_search as s0  # noqa: E402
from test_micro_s0_search import world  # noqa: E402,F401  (the module fixture: micro-S0, its pack)

pytestmark = [pytest.mark.r2, pytest.mark.covers("W-53", "MR-09", "O-SEARCH")]

HMMSEARCH = shutil.which("hmmsearch")
NEG_SEED = 5353  # the shuffle's seed in the in-process tests (a run's comes from runner.negative_seed, card W-54)
BITS = 20.0
SHARD_TEXT_BYTES = 20_000  # several shards for micro-S0's proteins
BLOCK_RESIDUES = 2_000  # several blocks per shard
PLANT_HMM, PLANT_SEQ = "fe" * 16, "ff" * 16  # the planted shuffles of the two cases' control seeds


def _unique_records(world) -> list[tuple[str, str]]:
    _, _, man = world
    pdir = pack.pack_dir(s0._packs(world), s0.REL, man["pack_id"])
    return [r for s in man["shards"] if s["target"] == "unique" for r in fastz.read_records(pdir / s["path"])]


def _library_model(world):
    return engine.find_model([world[1] / "a.hmm"], "TEST0000")


def _seed_sequence(world, records: list[tuple[str, str]]) -> str:
    hit, _ = s0._seed(world[0])
    return dict(records)[hit.hex()]


@pytest.fixture(scope="module")
def target_shards(world, tmp_path_factory):
    """Shards of micro-S0's unique proteins plus the shuffle of each case's control seed (the library model's
    consensus; the seed protein) under NEG_SEED, in name order as a pack writes them."""
    records = _unique_records(world)
    planted = [(PLANT_HMM, engine.shuffled(_library_model(world).consensus.upper(), NEG_SEED)),
               (PLANT_SEQ, engine.shuffled(_seed_sequence(world, records), NEG_SEED))]
    allr = sorted(records + planted)
    d = tmp_path_factory.mktemp("w53") / "unique"
    paths = [s["path"] for s in fastz.write_records(d, ".faa.zst", allr, SHARD_TEXT_BYTES)]
    assert len(paths) > 1
    return paths, allr


def _case(world, records, case: str):
    """(seed profile, seed sequence or None, max rounds): a library model searched once (the example's
    `search hmm`), and a protein seed iterated (jackhmmer)."""
    if case == "hmm":
        return _library_model(world), None, 1
    seq = _seed_sequence(world, records)
    return engine.build_from_sequence("w53_r1", seq), seq, 3


def _settings(mx: int, cpus: int) -> engine.Settings:
    return engine.Settings(inclusion_bits=BITS, domain_bits=BITS / 2, max_rounds=mx, stop=("no_new_reps",), cpus=cpus)


def _rounds(hmm, seq, target, s, **kw) -> list:
    return list(engine.iterate(hmm, None, seq, target, s, set(), None, None, set(), "w53", **kw))


def _view(r) -> tuple:
    return r.k, r.hmm_text, r.msa_text, r.n_seq, r.n_eff, r.hits, r.labels, r.new, r.checks


@pytest.fixture
def reads(monkeypatch):
    """The shards the target's reader opens, in order: one entry per call of `fastz.blocks`."""
    calls: list[str] = []
    real = fastz.blocks

    def counted(path, alphabet, residues):
        calls.append(Path(path).name)
        return real(path, alphabet, residues)

    monkeypatch.setattr(fastz, "blocks", counted)
    return calls


@pytest.mark.parametrize("cpus", [1, 2, 4])
@pytest.mark.parametrize("case", ["hmm", "jackhmmer"])
def test_w53_round1_and_the_control_in_one_pass_equal_the_two_passes(world, target_shards, reads, case, cpus):
    paths, records = target_shards
    hmm, seq, mx = _case(world, records, case)
    s = _settings(mx, cpus)
    control_seed = seq or hmm.consensus.upper()  # the worker's choice
    names = [p.name for p in paths]

    # today: the rounds, then the control in a pass of its own
    t2 = engine.stream_target("protein", paths, len(records), block_residues=BLOCK_RESIDUES)
    two = _rounds(hmm, seq, t2, s)
    neg_two = engine.negative_control(control_seed, t2, s, NEG_SEED)
    two_reads = list(reads)
    reads.clear()

    # one pass: the control's profile searched beside round 1's
    t1 = engine.stream_target("protein", paths, len(records), block_residues=BLOCK_RESIDUES)
    ctl = engine.control_profile(control_seed, NEG_SEED)
    one = _rounds(hmm, seq, t1, s, control=ctl)
    neg_one = engine.control_result(ctl, len(one[0].control_hits), s, t1.size)
    one_reads = list(reads)

    assert sorted(two_reads) == sorted(names * (len(two) + 1))
    assert sorted(one_reads) == sorted(names * len(one)), "round 1 and the control must share one read of each shard"
    assert t1.passes == len(one)
    assert one[0].hits and (case == "hmm" or len(one) >= 2), "the comparison must hold hits and, iterated, round 2"
    assert [_view(r) for r in one] == [_view(r) for r in two]
    assert neg_one == neg_two
    assert neg_one["n_hits"] >= 1, "the planted shuffle is not found: the controls compared would be empty"
    assert all(r.control_hits is None for r in one[1:])  # later rounds search their own profile only
    reads.clear()
    assert one[0].control_hits == engine.search(ctl, t2, s.inclusion_bits, s.domain_bits, threads=cpus)


def _hmmsearch(profile: bytes, faa: Path, d: Path, name: str) -> tuple[dict[str, float], dict[str, list]]:
    """HMMER's own hmmsearch of one profile at the fixed Z and BITS: included targets' scores, their domains."""
    prof, tbl, dom = d / f"{name}.hmm", d / f"{name}.tbl", d / f"{name}.dom"
    prof.write_bytes(profile)
    subprocess.run([HMMSEARCH, "--noali", "--cpu", "1", "-Z", "1e8", "--domZ", "1e8", "-T", str(BITS), "--incT",
                    str(BITS), "--tblout", str(tbl), "--domtblout", str(dom), "-o", "/dev/null", str(prof), str(faa)],
                   check=True)
    seq_scores = {}
    for line in tbl.read_text().splitlines():
        if not line.startswith("#"):
            f = line.split()
            if float(f[5]) >= BITS:
                seq_scores[f[0]] = float(f[5])
    doms: dict[str, list] = {}
    for line in dom.read_text().splitlines():
        if not line.startswith("#"):
            f = line.split()
            if f[0] in seq_scores:
                doms.setdefault(f[0], []).append((int(f[19]) - 1, int(f[20]), float(f[13])))
    return seq_scores, doms


def _check_oracle(what: str, hits: dict, seq_scores: dict, doms: dict) -> None:
    got = {u.hex(): h["seq_bitscore"] for u, h in hits.items()}
    assert set(got) == set(seq_scores), f"{what}: included targets differ"
    assert all(abs(got[t] - seq_scores[t]) <= 0.051 for t in seq_scores), what  # tblout prints one decimal
    for t, ds in doms.items():
        best = max(ds, key=lambda x: x[2])
        want = sorted((a, b) for a, b, sc in ds if sc >= BITS / 2 or (a, b, sc) == best)
        have = sorted((x["env_start"], x["env_end"]) for x in hits[bytes.fromhex(t)]["domains"])
        assert have == want, f"{what}, {t}: kept domains differ"


@pytest.mark.skipif(HMMSEARCH is None, reason="hmmsearch binary not on PATH")
@pytest.mark.parametrize("case", ["hmm", "jackhmmer"])
def test_w53_one_pass_hits_and_control_hits_equal_the_hmmsearch_binary(world, target_shards, tmp_path, case):
    paths, records = target_shards
    hmm, seq, mx = _case(world, records, case)
    s = _settings(mx, 2)
    t = engine.stream_target("protein", paths, len(records), block_residues=BLOCK_RESIDUES)
    ctl = engine.control_profile(seq or hmm.consensus.upper(), NEG_SEED)
    rounds = _rounds(hmm, seq, t, s, control=ctl)
    faa = tmp_path / "unique.faa"
    faa.write_text("".join(f">{n}\n{q}\n" for n, q in records))
    for r in rounds:
        _check_oracle(f"round {r.k}", r.hits, *_hmmsearch(r.hmm_text, faa, tmp_path, f"r{r.k}"))
    ctl_scores, ctl_doms = _hmmsearch(engine._hmm_text(ctl), faa, tmp_path, "control")
    assert ctl_scores, "the binary finds no control hit: the comparison would be empty"
    _check_oracle("control", rounds[0].control_hits, ctl_scores, ctl_doms)


def _run_recipe(world, tool: str) -> str:
    root = world[0]
    if tool == "hmmsearch":
        dom = pq.read_table(next((root / "l1/domains").rglob("*.parquet"))).to_pylist()
        pos = sorted({r["protein_uid"] for r in dom if r["model_acc"] == "TEST0000"})[0]
        return s0._recipe(pos, pos, tool="hmmsearch").replace(f"seed: [{{protein_uid: {pos.hex()}}}]",
                                                              "seed: [{hmm: TEST0000}]")
    hit, _ = s0._seed(root)
    return s0._recipe(hit, hit, tool="jackhmmer", mx=3)


@pytest.mark.parametrize("tool", ["hmmsearch", "jackhmmer"])
def test_w53_a_run_reads_the_target_once_per_round_and_its_control_changes_no_output(world, tmp_path, tool):
    root = world[0]
    text = _run_recipe(world, tool)
    assert text.count("}]}\n") == 1
    texts = {"control": text, "none": text.replace("}]}\n", "}], negative: none}\n")}
    rid = b"\x53" * 16
    # one work directory for both runs, one after the other: a stored profile's `COM` line names the worker's job.json
    # by its path (HMMER's builder records the command line), so runs in two work directories differ there alone
    work = tmp_path / "work"
    got = {}
    for label, t in texts.items():
        runs = tmp_path / f"runs-{label}"
        row = runner.run(root, t, s0.REL, limits=s0.LIMITS, work_base=work, packs=s0._packs(world), runs=runs,
                         run_id=rid, keep_work=True)
        assert row["status"] == "ok", row["error"]
        res = json.loads((work / rid.hex() / "out" / "result.json").read_text())
        job = json.loads((work / rid.hex() / "job.json").read_text())
        rdir = runner.run_dir(runs, rid)
        files = {n: (rdir / n).read_bytes() for n in runner.RUN_FILES[1:] if (rdir / n).exists()}
        got[label] = (row, res, job, files)
        if label == "control":
            # the verdict is that of the control's own pass (engine.negative_control) on the run's staged shards
            neg = json.loads(row["controls_json"])["negative"]
            it = job["recipe"]["iterations"]
            s = engine.Settings(inclusion_bits=it["inclusion_bits"], domain_bits=it["domain_bits"], max_rounds=1,
                                stop=("no_new_reps",), cpus=2)
            seed = job["seed"]
            control_seed = seed.get("sequence") or engine.find_model([Path(p) for p in job["models"]],
                                                                     seed["value"]).consensus.upper()
            target = engine.stream_target(job["target_kind"], [Path(p) for p in job["shards"]],
                                          int(job["target_size"]))
            assert neg == engine.negative_control(control_seed, target, s, job["negative_seed"])
            shutil.rmtree(work / rid.hex())
    (row, res, _, files), (row_n, res_n, _, files_n) = got["control"], got["none"]
    assert json.loads(row_n["controls_json"])["negative"] is None
    # one read of the target per round, the control's included (two passes over the target before card W-53)
    assert res.get("target_passes") == res["rounds"] == res_n.get("target_passes"), (res.get("target_passes"),
                                                                                     res["rounds"])
    assert tool == "hmmsearch" or res["rounds"] >= 2
    # searching the control beside round 1 changes no output byte
    assert "hits.parquet" in files and files == files_n
    for k in ("rounds", "final_round", "stop_reason", "rounds_json", "target_size"):
        assert row[k] == row_n[k], k
