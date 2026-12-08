"""Ring R2: card W-55. Stored search profiles (`profiles.parquet`, `profile_zst`) carry no HMMER `COM` or `DATE`
header lines and no work-directory paths, while keeping the model body (`COMPO` included) intact, so identical runs
in different work directories produce byte-identical `profiles.parquet` files (AGENTS §4.3).
"""

from __future__ import annotations

import io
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

pytestmark = [pytest.mark.r2, pytest.mark.covers("W-55", "D-01", "O-SEARCH")]

HMMSEARCH = shutil.which("hmmsearch")
BITS = 25.0


def _raw_hmm_bytes(hmm) -> bytes:
    buf = io.BytesIO()
    hmm.write(buf)
    return buf.getvalue()


def _with_header_meta(raw: bytes, date_line: bytes, com_lines: list[bytes]) -> bytes:
    """Splice explicit `DATE` and `COM` header lines before `NSEQ` in an ASCII HMMER3 profile."""
    kept = [l for l in raw.splitlines(keepends=True) if l.split(None, 1)[:1] not in ([b"DATE"], [b"COM"])]
    idx = next(i for i, l in enumerate(kept) if l.startswith(b"NSEQ"))
    return b"".join(kept[:idx] + [date_line] + com_lines + kept[idx:])


def _assert_clean_hmm_text(raw: bytes, forbidden: tuple[bytes, ...] = ()) -> None:
    assert raw.startswith(b"HMMER3") and raw.endswith(b"//\n")
    tags = [l.split(None, 1)[0] for l in raw.splitlines() if l.split(None, 1)]
    assert b"DATE" not in tags, "stored HMM text still carries a DATE header line"
    assert b"COM" not in tags, "stored HMM text still carries a COM header line"
    assert b"COMPO" in tags, "stored HMM text lost the model's COMPO composition line"
    for bad in forbidden:
        assert bad not in raw, f"stored profile bytes still contain {bad!r}"
    parsed = engine.read_hmm_file(raw)
    assert parsed.M > 0


def test_w55_hmm_text_drops_date_and_com_lines_and_keeps_compo():
    seq1 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKAL"
    seq2 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKAM"

    built_seq = engine.build_from_sequence("w55_seq", seq1)
    built_seqs, msa = engine.build_from_sequences("w55_seqs", [("s1", seq1), ("s2", seq2)])
    built_msa = engine.build_from_msa("w55_msa", msa)

    for h in (built_seq, built_seqs, built_msa):
        raw_unfiltered = _raw_hmm_bytes(h)
        assert any(l.split(None, 1)[:1] == [b"COM"] for l in raw_unfiltered.splitlines())
        got = engine._hmm_text(h)
        _assert_clean_hmm_text(got)
        want = b"".join(
            l for l in raw_unfiltered.splitlines(keepends=True) if l.split(None, 1)[:1] not in ([b"DATE"], [b"COM"])
        )
        assert got == want

    base = _raw_hmm_bytes(built_seq)
    raw_a = _with_header_meta(
        base,
        b"DATE  Wed Dec  3 12:00:00 2026\n",
        [
            b"COM   [1] -c /tmp/work_alpha/5555/job.json\n",
            b"COM   [2] hmmpress /tmp/work_alpha/5555/model.hmm\n",
        ],
    )
    raw_b = _with_header_meta(
        base,
        b"DATE  Thu Dec  4 09:30:00 2026\n",
        [b"COM   [1] -c /srv/scratch/work_beta/5555/job.json\n"],
    )
    hmm_a = engine.read_hmm_file(raw_a)
    hmm_b = engine.read_hmm_file(raw_b)
    assert _raw_hmm_bytes(hmm_a) != _raw_hmm_bytes(hmm_b)

    text_a = engine._hmm_text(hmm_a)
    text_b = engine._hmm_text(hmm_b)
    _assert_clean_hmm_text(text_a, (b"/tmp/work_alpha", b"/srv/scratch/work_beta", b"job.json"))
    assert text_a == text_b


def _case_recipe(world, tmp_path: Path, case: str) -> str:
    root, d, _ = world
    if case == "phmmer":
        hit, _ = s0._seed(root)
        return s0._recipe(hit, hit, tool="phmmer", mx=1, bits=BITS)
    if case == "jackhmmer":
        hit, _ = s0._seed(root)
        return s0._recipe(hit, hit, tool="jackhmmer", mx=3, bits=BITS)
    dom = pq.read_table(next((root / "l1/domains").rglob("*.parquet"))).to_pylist()
    pos = sorted({r["protein_uid"] for r in dom if r["model_acc"] == "TEST0000"})[0]
    model = engine.find_model([d / "a.hmm"], "TEST0000")
    seeded = _with_header_meta(
        _raw_hmm_bytes(model),
        b"DATE  Wed Dec  3 12:00:00 2026\n",
        [b"COM   [1] hmmbuild /build/host/work/test0000.hmm /build/host/work/test0000.sto\n"],
    )
    hmm_path = tmp_path / "seed_in" / "test0000.hmm"
    hmm_path.parent.mkdir(parents=True, exist_ok=True)
    hmm_path.write_bytes(seeded)
    return (
        f"recipe: w55_hmm_file\nwritten_against: {s0.REL}\nseed: [{{hmm_file: '{hmm_path}'}}]\n"
        f"target: unique\ntool: jackhmmer\niterations: {{max: 3, inclusion_bits: {BITS}}}\n"
        f"controls: {{positive: [{{protein_uid: {pos.hex()}}}]}}\n"
    )


def _check_hmmsearch_oracle(world, out_dir: Path, rdir: Path) -> None:
    if HMMSEARCH is None:
        return
    out_dir.mkdir(parents=True, exist_ok=True)
    _, _, man = world
    pdir = pack.pack_dir(s0._packs(world), s0.REL, man["pack_id"])
    faa = out_dir / "unique.faa"
    if not faa.exists():
        records = [r for sh in man["shards"] if sh["target"] == "unique" for r in fastz.read_records(pdir / sh["path"])]
        faa.write_text("".join(f">{n}\n{seq}\n" for n, seq in records))
    profiles = pq.read_table(rdir / "profiles.parquet").to_pylist()
    hits = pq.read_table(rdir / "hits.parquet").to_pylist()
    for prof in profiles:
        k = prof["round"]
        hmm_p = out_dir / f"oracle_r{k}.hmm"
        tbl_p = out_dir / f"oracle_r{k}.tbl"
        hmm_p.write_bytes(fastz.unzst(prof["profile_zst"]))
        subprocess.run(
            [
                HMMSEARCH, "--noali", "--cpu", "1", "-Z", "1e8", "--domZ", "1e8",
                "-T", str(BITS), "--incT", str(BITS), "--tblout", str(tbl_p), "-o", "/dev/null",
                str(hmm_p), str(faa),
            ],
            check=True,
        )
        want = {}
        for line in tbl_p.read_text().splitlines():
            if not line.startswith("#"):
                f = line.split()
                if float(f[5]) >= BITS:
                    want[f[0]] = float(f[5])
        got = {h["target_uid"].hex(): h["seq_bitscore"] for h in hits if h["round"] == k}
        assert set(got) == set(want), f"round {k}: stored profile targets differ from hmmsearch binary"
        assert all(abs(got[t] - want[t]) <= 0.051 for t in want), f"round {k}: bitscores differ"


@pytest.mark.parametrize("case", ["phmmer", "jackhmmer", "hmm_file"])
def test_w55_runs_in_different_work_directories_write_identical_profiles(world, tmp_path, case):
    root = world[0]
    recipe_text = _case_recipe(world, tmp_path, case)
    rid = bytes([0x55, len(case)]) * 8

    work_a = tmp_path / "alpha" / "work_one"
    work_b = tmp_path / "beta" / "deeper" / "work_two"
    runs_a = tmp_path / "runs_one"
    runs_b = tmp_path / "runs_two"

    row_a = runner.run(root, recipe_text, s0.REL, limits=s0.LIMITS, work_base=work_a, packs=s0._packs(world),
                       runs=runs_a, run_id=rid)
    row_b = runner.run(root, recipe_text, s0.REL, limits=s0.LIMITS, work_base=work_b, packs=s0._packs(world),
                       runs=runs_b, run_id=rid)
    assert row_a["status"] == row_b["status"] == "ok", (row_a["error"], row_b["error"])

    rdir_a = runner.run_dir(runs_a, rid)
    rdir_b = runner.run_dir(runs_b, rid)

    assert (rdir_a / "profiles.parquet").read_bytes() == (rdir_b / "profiles.parquet").read_bytes(), (
        "profiles.parquet bytes differ across work directories"
    )
    for name in runner.RUN_FILES[1:]:
        if (rdir_a / name).exists() or (rdir_b / name).exists():
            assert (rdir_a / name).read_bytes() == (rdir_b / name).read_bytes(), name

    forbidden = (str(work_a).encode(), str(work_b).encode(), b"job.json", b"/build/host/work")
    profs_a = pq.read_table(rdir_a / "profiles.parquet").to_pylist()
    assert len(profs_a) == row_a["rounds"]
    assert case == "phmmer" or len(profs_a) >= 2
    for row in profs_a:
        _assert_clean_hmm_text(fastz.unzst(row["profile_zst"]), forbidden)
        if row["msa_zst"] is not None:
            msa_bytes = fastz.unzst(row["msa_zst"])
            for bad in forbidden:
                assert bad not in msa_bytes

    _check_hmmsearch_oracle(world, tmp_path / f"oracle_{case}", rdir_a)
