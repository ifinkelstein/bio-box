"""Ring R2: end-to-end byte-identity of cold-tiered earlier stages vs all-hot oracle (DEC-98 (2), card A-35).

Exercises:
- Stage `V0` cold-tiered into `aaa_cold` (lexicographically `< zzz_root`, mirroring `/stor/... < /tmp/...`) with mixed
  `< floor` (hot) and `>= floor` (cold) files, while later stage `S1` (`stage=S1` < `stage=V0` in canonical
  root-relative order, opposite to `aaa_cold/.../stage=V0` < `zzz_root/.../stage=S1`!) is built hot on `zzz_root`
  sharing a contig with `V0` (`DEC-27` contig skip + `B-47b` domain copy from cold-tiered `V0`) and adding new contigs.
- Cumulative release `rS1` (`stages=["V0", "S1"]`) with parted `cluster` (`--cluster-parts 2`), parted `tokens`
  (`B-79b`), parted `postings` (`B-79a`), `dim`, `manifest`, `catalog`, `pack.build_in_parts` (`W-49`
  `_ContigSeqStream` over cold `.fa.gz` + hot `.fai`/`.gzi`), `pack.build`, `release_saturation.py measure`,
  `train_est.py before`, and read/query commands (`sql`, `seq`, `find`, `search run`/`hits`/`nbr`/`nbr summarize`,
  `search panel` with `--carry-from` and `--stages V0`, `export proteins`).
- Asserts 100% byte-identical `manifest_hash`, `pack_id`, table hashes, query outputs, and zero `cold_dir` path
  leakage into any plan/manifest JSON (`AGENTS.md` §4.3).
"""

from __future__ import annotations

import contextlib
import hashlib
import io as stdio
import json
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

import pyarrow.parquet as pq
import pyhmmer
import pytest
import yaml

from biobox import catalog, cli, contracts, dim, fasta, ids
from biobox.l1 import domains
from biobox.l1.genecall import GENE_CALL_VERSION as V
from biobox.l3 import postings, tokens
from biobox.search import pack, panel

pytestmark = [pytest.mark.r2, pytest.mark.covers("A-35", "D-01", "LY-03", "LY-06", "C-08")]

REPO = Path(__file__).resolve().parents[2]
FIX = REPO / "tests" / "fixtures" / "micro_s0"
CONTRACT = yaml.safe_load((FIX / "sources.yaml").read_text())
SAT_SCRIPT = REPO / "scripts" / "stress" / "build_stage_pod" / "release_saturation.py"
TRAIN_EST_SCRIPT = REPO / "scripts" / "stress" / "build_stage_pod" / "train_est.py"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _files_sha256(d: Path) -> dict[str, str]:
    return {
        p.relative_to(d).as_posix(): _sha256(p)
        for p in sorted(d.rglob("*"))
        if p.is_file()
    }


def _make_profile(d: Path) -> Path:
    d.mkdir(parents=True, exist_ok=True)
    p = d / "profile.yaml"
    p.write_text(
        json.dumps(
            {
                "max_threads_day": 4,
                "max_threads_night": 4,
                "mem_scope": "8G",
                "tmp": str(d / "ptmp"),
                "durable": str(d / "durable"),
                "bulk": str(d / "bulk"),
                "cold_stages": str(d / "profile_cold"),
                "nice_monolithic": 19,
                "nice_fanout": 15,
                "day_start_hour": 8,
                "day_end_hour": 20,
                "cpu_min_per_process": 300,
                "cluster_cpu_min_max": 300,
                "small_file_floor_bytes": 1000,
                "require_mem_cap": False,
            }
        )
    )
    (d / "ptmp" / "scratch").mkdir(parents=True, exist_ok=True)
    return p


def _write_stage_specs(objs: list[dict], d: Path, tag: str) -> tuple[Path, Path]:
    d.mkdir(parents=True, exist_ok=True)
    obj_list = [
        {
            "path": str(FIX / o["file"]),
            "source_name": CONTRACT["source_name"],
            "source_release": CONTRACT["source_release"],
            "license": CONTRACT["license"],
            "redistributable": True,
        }
        for o in objs
    ]
    gen_list = []
    for o in objs:
        cu = ids.contig_uid(fasta.read(FIX / o["file"])[0].seq).hex()
        circ = [cu] if o["topology"] == "circular" else []
        gen_list.append(
            {
                "contig_uids": [cu],
                "genetic_code": o["genetic_code"],
                "kind": o["kind"],
                "circular": circ,
            }
        )
    op, gp = d / f"{tag}_objects.json", d / f"{tag}_genomes.json"
    op.write_text(json.dumps(obj_list, indent=2) + "\n")
    gp.write_text(json.dumps(gen_list, indent=2) + "\n")
    return op, gp


def _build_hmm_from_lambda(hmm_path: Path, single_hmm_path: Path) -> tuple[str, str]:
    """Build a 4-model test HMM library directly from `NC_001416.1` ORFs using pyrodigal + pyhmmer."""
    import pyrodigal

    seq = fasta.read(FIX / "NC_001416.1.fna.gz")[0].seq
    gf = pyrodigal.GeneFinder(meta=True)
    genes = gf.find_genes(seq)
    prots = sorted({g.translate().rstrip("*") for g in genes if len(g.translate()) >= 80}, key=lambda s: (-len(s), s))[:4]
    assert len(prots) == 4
    alphabet = pyhmmer.easel.Alphabet.amino()
    builder, bg = pyhmmer.plan7.Builder(alphabet, seed=42), pyhmmer.plan7.Background(alphabet)
    with open(hmm_path, "wb") as fh, open(single_hmm_path, "wb") as sfh:
        for i, aa in enumerate(prots):
            dseq = pyhmmer.easel.TextSequence(name=f"p{i}".encode(), sequence=aa).digitize(alphabet)
            hmm, _, _ = builder.build(dseq, bg)
            hmm.name, hmm.accession = f"lam{i}".encode(), f"PF9{i:04d}.1".encode()
            hmm.cutoffs.gathering = (25.0, 25.0)
            hmm.write(fh)
            if i == 0:
                hmm.write(sfh)
    return "PF90000.1", ids.protein_uid(prots[0]).hex()


def _build_tokens_in_parts(root: Path, release: str, stages: list[str], tmp: Path, parts: int = 2) -> None:
    tv = tokens.tape_version_of(V, None)
    tokens.plan(root, release, stages, V, parts=parts, out=root)
    n = tokens.phase_counts(root, release, tv)
    for g in range(n["route"]):
        tokens.route(root, release, g, V, tmp=tmp, out=root)
    for r in range(n["join"]):
        tokens.join(root, release, r, V, tmp=tmp, out=root)
    for q in range(n["number"]):
        tokens.number(root, release, q, V, tmp=tmp, out=root)
    for r in range(n["slot"]):
        tokens.slot(root, release, r, V, tmp=tmp, out=root)
    n = tokens.phase_counts(root, release, tv)
    for d in range(n["dict"]):
        tokens.dict_part(root, release, d, V, tmp=tmp, out=root)
    for w in range(n["write"]):
        tokens.write(root, release, w, V, tmp=tmp, out=root)
    tokens.merge(root, release, V, tmp=tmp, out=root)


def _build_postings_in_parts(root: Path, release: str, stages: list[str], tmp: Path, parts: int = 2) -> None:
    tv = tokens.tape_version_of(V, None)
    postings.plan(root, release, stages, V, parts=parts, out=root)
    n = postings.phase_counts(root, release, tv)
    for k in range(n["explode"]):
        postings.explode(root, release, k, V, tmp=tmp, out=root)
    for r in range(n["family"]):
        postings.family(root, release, r, V, tmp=tmp, out=root)
    n = postings.phase_counts(root, release, tv)
    for q in range(n["sort"]):
        postings.sort(root, release, q, V, tmp=tmp, out=root)
    postings.merge(root, release, V, tmp=tmp, out=root)


def _capture_cli(argv: list[str]) -> tuple[int, str]:
    buf = stdio.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = cli.main(argv)
    return rc, buf.getvalue()


def test_cold_stage_tiering_end_to_end_parity_with_hot_oracle(tmp_path):
    if shutil.which("mmseqs") is None:
        pytest.skip("mmseqs required for end-to-end build-stage cluster parity test")

    hmm_path = tmp_path / "pfam_test.hmm"
    single_hmm = tmp_path / "single.hmm"
    seed_acc, _ = _build_hmm_from_lambda(hmm_path, single_hmm)

    objs_all = CONTRACT["objects"]
    # V0 holds objects [0, 1]; S1 shares object [0] (NC_001416.1 -> DEC-27 + B-47b copy) and adds objects [2:]
    v0_objs, v0_gens = _write_stage_specs(objs_all[:2], tmp_path / "specs", "v0")
    s1_objs, s1_gens = _write_stage_specs([objs_all[0], *objs_all[2:]], tmp_path / "specs", "s1")

    # 1. Build initial stage V0 (with sharded domain scan so B-47b copies domain rows from cold V0 when S1 builds!)
    #    + initial release rV0 once, then clone into hot_root and cold_root (zzz_root)
    base_root = tmp_path / "base_root"
    base_prof = _make_profile(tmp_path / "base_prof")
    assert (
        cli.main(
            [
                "build-stage",
                "--profile",
                str(base_prof),
                "--root",
                str(base_root),
                "--stage",
                "V0",
                "--depth",
                "called",
                "--objects",
                str(v0_objs),
                "--genomes",
                str(v0_gens),
                "--threads",
                "2",
            ]
        )
        == 0
    )
    assert (
        cli.main(
            [
                "run-step",
                "--profile",
                str(base_prof),
                "--root",
                str(base_root),
                "--stage",
                "V0",
                "--step",
                "domains-pfam-38.2.plan",
                "--",
                sys.executable,
                "-m",
                "biobox.cli",
                "stage",
                "domains",
                "plan",
                "--root",
                str(base_root),
                "--stage",
                "V0",
                "--library",
                "pfam",
                "--library-version",
                "38.2",
                "--hmm",
                str(hmm_path),
                "--cutoff",
                "gathering",
                "--shard-residues",
                "200000",
            ]
        )
        == 0
    )
    rc0 = cli.main(
        [
            "build-stage",
            "--profile",
            str(base_prof),
            "--root",
            str(base_root),
            "--stage",
            "V0",
            "--release",
            "rV0",
            "--stages",
            "V0",
            "--objects",
            str(v0_objs),
            "--genomes",
            str(v0_gens),
            "--library",
            "pfam",
            "38.2",
            str(hmm_path),
            "gathering",
            "--threads",
            "2",
            "--scan-jobs",
            "1",
            "--scan-cpus",
            "2",
        ]
    )
    assert rc0 == 0

    hot_root = tmp_path / "hot_root"
    cold_root = tmp_path / "zzz_root"
    cold_dir = tmp_path / "aaa_cold"  # str(aaa_cold) < str(zzz_root), mirroring /stor/... < /tmp/...
    shutil.copytree(base_root, hot_root)
    shutil.copytree(base_root, cold_root)

    # Pick floor so ALL eligible V0 files >= min_eligible_size (including l1_domains, protein_seq, seq_shards, tapes)
    # are cold-tiered into aaa_cold while V0's ineligible tables & .fai/.gzi and all of S1 stay hot on zzz_root!
    v0_eligible_sizes = sorted(
        p.stat().st_size
        for p in cold_root.rglob("*")
        if p.is_file()
        and ("stage=V0" in p.as_posix())
        and (
            p.name.endswith(".fa.gz")
            or any(
                seg in p.as_posix()
                for seg in (
                    "l0seq/protein_seq/",
                    "l0seq/igr/",
                    "l1/feature/",
                    "l1/feature_protein/",
                    "l1/protein_occurrence/",
                    "l1/domains/",
                    "l3/tapes/",
                )
            )
        )
    )
    assert len(v0_eligible_sizes) >= 7
    floor = max(1, v0_eligible_sizes[0])

    v0_rels = sorted(
        p.relative_to(cold_root).as_posix()
        for p in cold_root.rglob("*")
        if p.is_file() and "stage=V0" in p.as_posix()
    )
    v0_tar = tmp_path / "V0.tar"
    with tarfile.open(v0_tar, "w") as tf:
        for rel in v0_rels:
            tf.add(cold_root / rel, arcname=rel)
    v0_tar_sha = _sha256(v0_tar)

    assert (
        cli.main(
            [
                "stage",
                "tier",
                "--root",
                str(cold_root),
                "--stage",
                "V0",
                "--cold-dir",
                str(cold_dir),
                "--min-file-bytes",
                str(floor),
                "--tar",
                f"{v0_tar}={v0_tar_sha}",
                "--copy",
                f"tower:/mnt/user/backup/V0.tar={v0_tar_sha}",
            ]
        )
        == 0
    )
    arch_rec = json.loads((cold_root / "archived/stage=V0.json").read_text())
    assert len(arch_rec["tiered_files"]) >= 2
    assert any(e["path"].endswith(".fa.gz") or "protein_seq" in e["path"] for e in arch_rec["tiered_files"])

    # Verify rV0 still verifies on cold_root and build initial rV0 pack + panel run for --carry-from
    assert cli.main(["release", "verify", "--root", str(cold_root), "--release", "rV0"]) == 0

    hot_env = tmp_path / "hot_env"
    cold_env = tmp_path / "cold_env"
    hot_prof = _make_profile(hot_env)
    cold_prof = _make_profile(cold_env)

    for tag_root, env_dir in ((hot_root, hot_env), (cold_root, cold_env)):
        pack.build(
            tag_root,
            "rV0",
            packs=env_dir / "packs",
            models={"pfam-38.2": hmm_path},
            scratch=env_dir / "pack_work_v0",
        )

    # Pick a guaranteed positive protein_uid from V0's l1_domains
    v0_dom_files = catalog.ReleaseFiles.of(cold_root, "rV0").table("l1_domains", library="pfam-38.2")
    pos_uid = sorted(
        r["protein_uid"].hex()
        for f in v0_dom_files
        for r in pq.read_table(f).to_pylist()
        if r["model_acc"] == seed_acc
    )[0]
    pos_ctrl = [(None, bytes.fromhex(pos_uid), f"uid:{pos_uid}")]

    for tag_root, env_dir in ((hot_root, hot_env), (cold_root, cold_env)):
        panel.run_panel(
            tag_root,
            "rV0",
            out_dir=env_dir / "panel_v0",
            packs_dir=env_dir / "packs",
            runs_dir=env_dir / "runs",
            work_base=env_dir / "panel_work",
            hmm_specs=[str(single_hmm)],
            library_specs=[],
            decoy_hmm_specs=[],
            decoy_library_specs=[],
            positives=pos_ctrl,
            cutoff="gathering",
            threads=2,
        )

    # 2. Build stage S1 (no release yet) on BOTH hot_root and cold_root (exercises DEC-27 + B-47b domain copy from V0)
    for tag_root, prof_p, env_dir in (
        (hot_root, hot_prof, hot_env),
        (cold_root, cold_prof, cold_env),
    ):
        rc_s1 = cli.main(
            [
                "build-stage",
                "--profile",
                str(prof_p),
                "--root",
                str(tag_root),
                "--stage",
                "S1",
                "--objects",
                str(s1_objs),
                "--genomes",
                str(s1_gens),
                "--library",
                "pfam",
                "38.2",
                str(hmm_path),
                "gathering",
                "--threads",
                "2",
                "--scan-jobs",
                "1",
                "--scan-cpus",
                "2",
            ]
        )
        assert rc_s1 == 0

    # Check B-47b domain_scan plan.json of S1 actually copied measured proteins from cold-tiered V0 and leaked NO cold_dir path!
    dplan_hot = json.loads((hot_root / "l1/domain_scan/library=pfam-38.2/stage=S1/plan.json").read_text())
    dplan_cold = json.loads((cold_root / "l1/domain_scan/library=pfam-38.2/stage=S1/plan.json").read_text())
    assert dplan_cold == dplan_hot
    assert len(dplan_cold["copy"]["sources"]) == 1 and dplan_cold["copy"]["sources"][0]["stage"] == "V0"
    assert dplan_cold["copy"]["proteins"] > 0 and dplan_cold["copy"]["rows"] > 0
    assert str(cold_dir) not in json.dumps(dplan_cold)

    # 3. Cut cumulative release rS1 over ["V0", "S1"] with parted cluster, parted tokens, parted postings
    from biobox.l2 import cluster as l2_cluster

    for tag_root, prof_p, env_dir in (
        (hot_root, hot_prof, hot_env),
        (cold_root, cold_prof, cold_env),
    ):
        catalog.define_release(tag_root, "rS1", ["V0", "S1"])
        # Parted clustering (--parts 2)
        c_scratch = env_dir / "cluster_tmp"
        c_scratch.mkdir(parents=True, exist_ok=True)
        l2_cluster.run_split(
            tag_root,
            "rS1",
            V,
            ["V0", "S1"],
            tmp=c_scratch,
            parts=2,
            threads=2,
            out=tag_root,
        )
        c_plan = json.loads((tag_root / "l2/cluster_plan/release=rS1/cluster.plan.json").read_text())
        assert str(cold_dir) not in json.dumps(c_plan)

        # Parted tokens (B-79b) and parted postings (B-79a)
        t_tmp = env_dir / "tok_tmp"
        t_tmp.mkdir(parents=True, exist_ok=True)
        _build_tokens_in_parts(tag_root, "rS1", ["V0", "S1"], t_tmp, parts=2)

        p_tmp = env_dir / "post_tmp"
        p_tmp.mkdir(parents=True, exist_ok=True)
        _build_postings_in_parts(tag_root, "rS1", ["V0", "S1"], p_tmp, parts=2)

        d_tmp = env_dir / "dim_tmp"
        d_tmp.mkdir(parents=True, exist_ok=True)
        dim.run(tag_root, "rS1", ["V0", "S1"], tmp=d_tmp, out=tag_root)
        man = catalog.build_manifest(tag_root, "rS1", ["V0", "S1"])
        catalog.write_manifest(man, out=tag_root)
        catalog.generate_catalog(man, root=tag_root, out=tag_root)

    # Assert zero cold_dir path leakage in any plan/manifest JSON
    for plan_glob in (
        "manifests/release=rS1.json",
        "l2/cluster_plan/release=rS1/*.json",
        "l3/tokens_plan/release=rS1/*/*.json",
        "l3/postings_plan/release=rS1/*/*.json",
    ):
        for jp in sorted(cold_root.glob(plan_glob)):
            assert str(cold_dir) not in jp.read_text(), f"cold_dir leaked into {jp}"

    man_hot = catalog.read_manifest(hot_root / "manifests/release=rS1.json")
    man_cold = catalog.read_manifest(cold_root / "manifests/release=rS1.json")
    assert catalog.manifest_hash(man_cold) == catalog.manifest_hash(man_hot)
    assert {k: v for k, v in man_cold.items() if k != "root"} == {
        k: v for k, v in man_hot.items() if k != "root"
    }

    assert catalog.verify_manifest(man_cold, cold_root) == []
    assert contracts.check_shards(man_cold) == []
    assert contracts.check_sort_order(man_cold) == []
    assert contracts.check_statistics(man_cold) == []
    assert contracts.content_hashes(man_cold) == contracts.content_hashes(man_hot)

    # 4. Pack build in parts (W-49 _ContigSeqStream) + one-process pack build + pack verify
    def inproc_pack_run(_prof, _root, _stage, _step, cmd, *, threads):
        return pack.main(list(cmd[3:]))

    from biobox import profile as prof_mod

    for tag_root, prof_p, env_dir in (
        (hot_root, hot_prof, hot_env),
        (cold_root, cold_prof, cold_env),
    ):
        rc_pk, _ = pack.build_in_parts(
            tag_root,
            "rS1",
            packs=env_dir / "packs",
            models={"pfam-38.2": hmm_path},
            prof=prof_mod.load(prof_p),
            parts=2,
            jobs=1,
            work=env_dir / "pack_work_parts",
            run=inproc_pack_run,
            allow=lambda _t: 2,
        )
        assert rc_pk == 0
        assert (
            cli.main(
                [
                    "pack",
                    "verify",
                    "--root",
                    str(tag_root),
                    "--release",
                    "rS1",
                    "--pack-dir",
                    str(env_dir / "packs"),
                ]
            )
            == 0
        )

    pdir_hot = pack.find(hot_env / "packs", "rS1", root=hot_root)
    pdir_cold = pack.find(cold_env / "packs", "rS1", root=cold_root)
    _, pid_hot = pack.read_manifest(pdir_hot)
    _, pid_cold = pack.read_manifest(pdir_cold)
    assert pid_cold == pid_hot
    assert _files_sha256(pdir_cold) == _files_sha256(pdir_hot)

    # 5. release_saturation.py measure & train_est.py before parity
    for label, tag_root, prof_p, env_dir in (
        ("hot", hot_root, hot_prof, hot_env),
        ("cold", cold_root, cold_prof, cold_env),
    ):
        for sub_tmp in ("sat_tmp", "est_tmp", "swork", "panel_work"):
            (env_dir / sub_tmp).mkdir(parents=True, exist_ok=True)
        subprocess.run(
            [
                sys.executable,
                str(SAT_SCRIPT),
                "measure",
                "--root",
                str(tag_root),
                "--release",
                "rS1",
                "--earlier",
                "rV0",
                "--out",
                str(env_dir / "sat_out"),
                "--tmp",
                str(env_dir / "sat_tmp"),
                "--threads",
                "2",
            ],
            check=True,
        )
        est_res = subprocess.run(
            [
                sys.executable,
                str(TRAIN_EST_SCRIPT),
                "before",
                "--root",
                str(tag_root),
                "--release",
                "rNext",
                "--stages",
                "V0,S1",
                "--profile",
                str(prof_p),
                "--tmp",
                str(env_dir / "est_tmp"),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        (env_dir / "est_before.json").write_text(est_res.stdout)

    sat_hot = json.loads((hot_env / "sat_out" / "saturation.json").read_text())
    sat_cold = json.loads((cold_env / "sat_out" / "saturation.json").read_text())
    assert sat_cold == sat_hot

    est_hot = json.loads((hot_env / "est_before.json").read_text())
    est_cold = json.loads((cold_env / "est_before.json").read_text())
    assert est_cold["measured"] == est_hot["measured"]
    assert est_cold["code"] == est_hot["code"]

    # 6. Query / Search / Nbr / Panel / Export CLI parity
    sample_cuid = ids.contig_uid(fasta.read(FIX / "NC_001416.1.fna.gz")[0].seq).hex()
    query_outputs: dict[str, dict[str, str]] = {"hot": {}, "cold": {}}
    for label, tag_root, env_dir in (("hot", hot_root, hot_env), ("cold", cold_root, cold_env)):
        rc_sql, out_sql = _capture_cli(
            [
                "sql",
                "--root",
                str(tag_root),
                "--release",
                "rS1",
                "-e",
                f"SELECT seq FROM protein_seq WHERE protein_uid = from_hex('{pos_uid}'); "
                f"SELECT length(seq_slice(from_hex('{sample_cuid}'), 0, 120)) AS sub_len; "
                f"SELECT count(*) AS n_dom FROM l1_domains;",
            ]
        )
        assert rc_sql == 0
        query_outputs[label]["sql"] = out_sql

        rc_seq_p, out_seq_p = _capture_cli(
            ["seq", "--root", str(tag_root), "--release", "rS1", "--protein", pos_uid]
        )
        assert rc_seq_p == 0
        query_outputs[label]["seq_p"] = out_seq_p

        rc_seq_c, out_seq_c = _capture_cli(
            ["seq", "--root", str(tag_root), "--release", "rS1", "--contig", "NC_001416.1:1..120"]
        )
        assert rc_seq_c == 0
        query_outputs[label]["seq_c"] = out_seq_c

        rc_find, out_find = _capture_cli(
            ["find", "--root", str(tag_root), "--release", "rS1", "--protein", pos_uid]
        )
        assert rc_find == 0
        query_outputs[label]["find"] = out_find

        # search run --wait + hits + nbr + nbr summarize
        recipe_p = env_dir / "recipe.yaml"
        recipe_p.write_text(
            f"recipe: test_a35\n"
            f"written_against: rS1\n"
            f"seed:\n"
            f"  - protein_uid: {pos_uid}\n"
            f"target: unique\n"
            f"tool: phmmer\n"
            f"iterations:\n"
            f"  max: 1\n"
            f"  inclusion_bits: 25.0\n"
            f"context:\n"
            f"  window: 5g\n"
            f"  edge: truncate\n"
            f"controls:\n"
            f"  positive:\n"
            f"    - protein_uid: {pos_uid}\n"
        )
        rc_sr, out_sr = _capture_cli(
            [
                "search",
                "run",
                str(recipe_p),
                "--root",
                str(tag_root),
                "--release",
                "rS1",
                "--pack-dir",
                str(env_dir / "packs"),
                "--runs",
                str(env_dir / "runs"),
                "--work",
                str(env_dir / "swork"),
                "--cpus",
                "1",
                "--wait",
            ]
        )
        assert rc_sr == 0
        run_id = out_sr.strip().splitlines()[-1].split()[0]

        rc_hits, out_hits = _capture_cli(
            [
                "search",
                "hits",
                run_id,
                "--root",
                str(tag_root),
                "--pack-dir",
                str(env_dir / "packs"),
                "--runs",
                str(env_dir / "runs"),
                "--format",
                "tsv",
            ]
        )
        assert rc_hits == 0
        # Normalize run_id out of hits TSV before comparing
        query_outputs[label]["hits"] = out_hits.replace(run_id, "<RUN_ID>")

        nbr_out = env_dir / "nbr_tsv"
        rc_nbr, _ = _capture_cli(
            [
                "nbr",
                "--root",
                str(tag_root),
                "--release",
                "rS1",
                "--pack-dir",
                str(env_dir / "packs"),
                "--runs",
                str(env_dir / "runs"),
                "--anchors",
                pos_uid,
                "--format",
                "tsv",
                "--out",
                str(nbr_out),
            ]
        )
        assert rc_nbr == 0
        query_outputs[label]["nbr_files"] = json.dumps(_files_sha256(nbr_out), sort_keys=True)

        rc_sum, out_sum = _capture_cli(
            [
                "nbr",
                "summarize",
                pos_uid,
                "--root",
                str(tag_root),
                "--release",
                "rS1",
                "--pack-dir",
                str(env_dir / "packs"),
                "--runs",
                str(env_dir / "runs"),
            ]
        )
        assert rc_sum == 0
        query_outputs[label]["nbr_sum"] = out_sum

        exp_faa = env_dir / "exported.faa"
        rc_exp, _ = _capture_cli(
            [
                "export",
                "proteins",
                "--root",
                str(tag_root),
                "--release",
                "rS1",
                "--out",
                str(exp_faa),
            ]
        )
        assert rc_exp == 0
        query_outputs[label]["export_faa"] = exp_faa.read_text()

        # search panel with --carry-from rV0 AND search panel with --stages V0 (cold-only stage subset!)
        panel.run_panel(
            tag_root,
            "rS1",
            out_dir=env_dir / "panel_s1_carry",
            packs_dir=env_dir / "packs",
            runs_dir=env_dir / "runs",
            work_base=env_dir / "panel_work",
            hmm_specs=[str(single_hmm)],
            library_specs=[],
            decoy_hmm_specs=[],
            decoy_library_specs=[],
            positives=pos_ctrl,
            cutoff="gathering",
            carry_from=env_dir / "panel_v0",
            threads=2,
        )
        panel.run_panel(
            tag_root,
            "rS1",
            out_dir=env_dir / "panel_v0_subset",
            packs_dir=env_dir / "packs",
            runs_dir=env_dir / "runs",
            work_base=env_dir / "panel_work",
            hmm_specs=[str(single_hmm)],
            library_specs=[],
            decoy_hmm_specs=[],
            decoy_library_specs=[],
            positives=pos_ctrl,
            cutoff="gathering",
            stages=["V0"],
            threads=2,
        )
        for psub in ("panel_s1_carry", "panel_v0_subset"):
            for tbl_name in ("protein_hits.parquet", "orf_hits.parquet", "loci_summary.parquet"):
                tp = env_dir / psub / tbl_name
                rows = pq.read_table(tp).to_pylist()
                for r in rows:
                    r.pop("run_id", None)
                query_outputs[label][f"{psub}/{tbl_name}"] = repr(rows)

    assert query_outputs["cold"] == query_outputs["hot"]
