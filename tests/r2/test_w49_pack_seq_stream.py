"""Ring R2: streaming contig sequence resolution and shard-ordered batch reads in `pack.py` (card W-49).

Verifies (AGENTS §4.1, §4.3, §4.4, §5.1, §7.2):
(a) O(1)-pass `seq_locator` read bound when total `seq_locator` row groups across stages exceed `SeqStore`'s
    64-row-group LRU (`8` stages x `12` row groups = `96` `seq_locator` row groups across `960` contigs and `16`
    BGZF `.fa.gz` shards): every `seq_locator` row group is decoded at most once per target (`igr` and `dark_orf`,
    both in `build_in_parts` / `_run_part` with `rng` and in one-process `build`), and open `.fa.gz` file
    descriptors never exceed `8`.
(b) Exact byte-for-byte parity (`pack_id`, every shard's `sha256`, `<target>_meta.parquet` `sha256`, manifest, and
    verification record) against an independent `SeqStore.get(cu)` oracle across `micro_s0` extended with multi-stage
    shared contigs (`S0` owns `is_default_variant`, `S1` holds a lowercase variant and a new circular origin-wrapping
    contig) and a protein-only root without `seq_locator`, for one-process `pack.build` and `pack.build_in_parts`
    (both `W-35` single-assemble and `W-46` bucketed assemble).
(c) Error parity with `SeqStore`: missing `contig_uid` in `contig_index` or missing `raw_digest` in `seq_locator`
    raises `KeyError` naming the missing hex digest and stages.
(d) Bounded memory (`< 750 MiB` peak RSS via `runstep.measured` / `step_peak`) and bounded open `.fa.gz` handles
    (`<= 8`) in a child process on the `100x` synthetic store (`scripts/stress/synth_scale.py`).
"""

from __future__ import annotations

import contextlib
import hashlib
import io as stdio
import json
import os
import random
import runpy
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from blake3 import blake3

from biobox import catalog, fasta, ids, io, profile, provenance, runstep
from biobox.l0seq import SeqStore, SourceObject, ingest
from biobox.l0seq.bgzf import BgzfFasta, write_bgzf_fasta
from biobox.l0seq.inputs import write_genome_input
from biobox.l1 import igr
from biobox.l1.genecall import GENE_CALL_VERSION as V, GenomeInput, run as call_genes
from biobox.l3 import tapes
from biobox.l3.geometry import junction
from biobox.registry.schemas import table
from biobox.search import fastz, orfs, pack

sys.path.insert(0, str(Path(__file__).parent))
import test_micro_s0_l3 as micro  # noqa: E402

pytestmark = [pytest.mark.r2, pytest.mark.covers("W-49", "D-01", "LY-03", "LY-06")]

REPO = Path(__file__).resolve().parents[2]
SYNTH_SCRIPT = REPO / "scripts/stress/synth_scale.py"


def _allow(_threads: int) -> int:
    return 8


def _make_profile(d: Path, cpu_min: int = 300) -> profile.Profile:
    d.mkdir(parents=True, exist_ok=True)
    p = d / "profile.yaml"
    p.write_text(
        json.dumps(
            {
                "max_threads_day": 4,
                "max_threads_night": 4,
                "mem_scope": "4G",
                "tmp": str(d / "ptmp"),
                "durable": str(d / "durable"),
                "bulk": str(d / "bulk"),
                "nice_monolithic": 19,
                "nice_fanout": 15,
                "day_start_hour": 8,
                "day_end_hour": 20,
                "cpu_min_per_process": cpu_min,
                "small_file_floor_bytes": 1000,
                "require_mem_cap": False,
            }
        )
    )
    return profile.load(p)


def _files_sha256(pdir: Path) -> dict[str, str]:
    return {
        p.relative_to(pdir).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(pdir.rglob("*"))
        if p.is_file()
    }


def _open_fa_gz_count(under: Path) -> int:
    fd_dir = Path("/proc/self/fd")
    if not fd_dir.is_dir():
        return 0
    prefix = str(Path(under).resolve()) + os.sep
    n = 0
    for entry in fd_dir.iterdir():
        try:
            target = os.readlink(entry)
        except OSError:
            continue
        if target.startswith(prefix) and target.endswith(".fa.gz"):
            n += 1
    return n


def _seqstore_oracle_pack(
    root: Path,
    release: str,
    out_dir: Path,
    *,
    models: dict[str, Path] | None = None,
    shard_text_bytes: int = pack.SHARD_TEXT_BYTES,
) -> tuple[str, dict[str, str]]:
    """Independent reference pack builder using direct `SeqStore(root, rf).get(...)` lookups."""
    from biobox.l1 import domains

    root = Path(root).resolve()
    rf = catalog.ReleaseFiles.of(root, release)
    producers = [V]
    tv, iv = tapes.tape_version(producers), igr.igr_version(producers)
    models = dict(models or {})

    prots: dict[bytes, str] = {}
    for f in rf.table("protein_seq", gene_call_version=V):
        for r in pq.read_table(f, partitioning=None).to_pylist():
            prots[r["protein_uid"]] = r["seq"]

    has_seq = bool(rf.table("seq_locator"))
    igr_rows: list[tuple[dict, str]] = []
    dark_rows: list[tuple[dict, str]] = []

    if has_seq:
        lengths: dict[bytes, int] = {}
        circular: set[bytes] = set()
        strands: dict[bytes, int] = {}
        for f in rf.table("contig_tapes", tape_version=tv):
            for r in pq.read_table(f, partitioning=None).to_pylist():
                lengths[r["contig_uid"]] = r["contig_len"]
                if r["is_circular"]:
                    circular.add(r["contig_uid"])
                strands.update(zip(r["feature_uids"], r["strands"]))

        genes: dict[bytes, list[tuple[int, int, int]]] = defaultdict(list)
        for f in rf.table("protein_occurrence", gene_call_version=V):
            for r in pq.read_table(f, partitioning=None).to_pylist():
                genes[r["contig_uid"]].append((r["start"], r["end"], r["strand"]))

        codes: dict[bytes, Counter] = defaultdict(Counter)
        for f in rf.table("feature_protein", gene_call_version=V):
            for r in pq.read_table(f, partitioning=None).to_pylist():
                codes[r["contig_uid"]][r["genetic_code"]] += 1

        def mk_reg(kind: str, cu: bytes, s: int, e: int, st: int, n_res: int, **kw) -> dict:
            row = {
                "region_uid": ids.region_uid(cu, s, e, st),
                "target_kind": kind,
                "contig_uid": cu,
                "start": s,
                "end": e,
                "strand": st,
                "n_residues": n_res,
                "orientation": None,
                "gc": None,
                "dist_to_contig_end_bp": None,
                "partial": False,
                "at_contig_end": False,
                "gene_overlap_frac": None,
                "genetic_code": None,
                "left_feature_uid": None,
                "right_feature_uid": None,
            }
            row.update(kw)
            return row

        def gc_frac(seq: bytes) -> float:
            up = seq.upper()
            acgt = sum(up.count(b) for b in (b"A", b"C", b"G", b"T"))
            return (up.count(b"G") + up.count(b"C")) / acgt if acgt else 0.0

        store = SeqStore(root, rf)
        try:
            for f in rf.table("igr", igr_version=iv):
                for r in pq.read_table(f, partitioning=None).to_pylist():
                    cu, s, e = r["contig_uid"], r["start"], r["end"]
                    if e - s < pack.IGR_MIN_NT:
                        continue
                    circ = cu in circular
                    clen = lengths[cu]
                    seq = store.get(cu, s, e, 1, circular=circ)
                    lf, rt = r["left_feature_uid"], r["right_feature_uid"]
                    orient = junction((0, 1, strands[lf]), (2, 3, strands[rt])) if lf and rt else None
                    igr_rows.append(
                        (
                            mk_reg(
                                "igr",
                                cu,
                                s,
                                e,
                                1,
                                e - s,
                                left_feature_uid=lf,
                                right_feature_uid=rt,
                                orientation=orient,
                                gc=gc_frac(seq),
                                dist_to_contig_end_bp=None if circ else min(s, clen - e),
                                partial=not circ and (s == 0 or e == clen),
                            ),
                            seq.decode("ascii"),
                        )
                    )
            for cu in sorted(lengths):
                code = codes[cu].most_common(1)[0][0] if cu in codes else 11
                c_seq = store.get(cu)
                for o, frac, at_end in orfs.dark_orfs(c_seq, cu in circular, sorted(genes.get(cu, ())), code):
                    dark_rows.append(
                        (
                            mk_reg(
                                "dark_orf",
                                cu,
                                o.start,
                                o.end,
                                o.strand,
                                len(o.aa),
                                partial=o.partial,
                                at_contig_end=at_end,
                                gene_overlap_frac=frac,
                                genetic_code=code,
                            ),
                            o.aa,
                        )
                    )
        finally:
            store.close()

    out_dir.mkdir(parents=True, exist_ok=True)
    built: dict[str, list[dict]] = {}
    u_recs = sorted((u.hex(), s.replace("*", "")) for u, s in prots.items())
    built["unique"] = fastz.write_records(out_dir / "unique", ".faa.zst", u_recs, shard_text_bytes)

    reg_schema = table("search_region").schema
    for t, rows, suf in (("igr", igr_rows, ".fna.zst"), ("dark_orf", dark_rows, ".faa.zst")):
        rows.sort(key=lambda x: (x[0]["region_uid"], x[1]))
        built[t] = fastz.write_records(
            out_dir / t, suf, [(m["region_uid"].hex(), s) for m, s in rows], shard_text_bytes
        )
        meta_tbl = pa.Table.from_pylist([m for m, _ in rows], schema=reg_schema).combine_chunks()
        pq.write_table(
            meta_tbl,
            out_dir / f"{t}/{t}_meta.parquet",
            compression="zstd",
            row_group_size=pack.META_ROW_GROUP_ROWS,
        )

    model_shards = []
    (out_dir / "models").mkdir(parents=True, exist_ok=True)
    for lib in sorted(models):
        mp = out_dir / f"models/{lib}.hmm"
        n_m = m_len = 0
        with open(mp, "wb") as fh:
            for hmm in domains.iter_hmms(models[lib]):
                hmm.write(fh)
                n_m += 1
                m_len += hmm.M
        model_shards.append({"path": mp, "n_seq": n_m, "n_residues": m_len})
    built["models"] = model_shards

    def src_hash(paths: list[Path]) -> dict:
        h = blake3()
        for p in sorted(paths):
            h.update(f"{p.relative_to(root).as_posix()}:{ids.sha256_file(p).hex()}\n".encode())
        return {"files": len(paths), "blake3": h.hexdigest()}

    seq_hash = src_hash(rf.artifact("seq_shards"))
    sources = {
        "unique": {"protein_seq": src_hash(rf.table("protein_seq", gene_call_version=V))},
        "igr": {"igr": src_hash(rf.table("igr", igr_version=iv)), "seq_shards": seq_hash},
        "dark_orf": {
            "protein_occurrence": src_hash(rf.table("protein_occurrence", gene_call_version=V)),
            "contig_tapes": src_hash(rf.table("contig_tapes", tape_version=tv)),
            "seq_shards": seq_hash,
        },
        "models": {
            lib: {"files": 1, "sha256": ids.sha256_file(p).hex()} for lib, p in sorted(models.items())
        },
    }
    manifest = {
        "pack_format": pack.PACK_FORMAT,
        "release_id": release,
        "gene_call_version": V,
        "igr_version": iv,
        "tape_version": tv,
        "z": pack.Z,
        "rules": {
            "igr_min_nt": pack.IGR_MIN_NT,
            "dark_orf_min_aa": orfs.MIN_AA,
            "dark_orf_end_bp": orfs.END_BP,
            "dark_orf_max_gene_overlap": orfs.MAX_GENE_OVERLAP,
            "shard_text_bytes": shard_text_bytes,
        },
        "builder": provenance.tool_versions("bio-box", "pyhmmer", "pyarrow"),
        "missing_targets": pack.MISSING_AT_S0,
        "targets": {
            t: {
                "kind": pack.TARGET_KIND.get(t, t),
                "n_seq": sum(s["n_seq"] for s in sh),
                "n_residues": sum(s["n_residues"] for s in sh),
                "sources": sources[t],
            }
            for t, sh in built.items()
        },
        "shards": [
            {
                "target": t,
                "path": s["path"].relative_to(out_dir).as_posix(),
                "sha256": ids.sha256_file(s["path"]).hex(),
                "bytes": s["path"].stat().st_size,
                "n_seq": s["n_seq"],
                "n_residues": s["n_residues"],
            }
            for t, sh in built.items()
            for s in sh
        ],
        "meta": [
            {
                "target": t,
                "path": f"{t}/{t}_meta.parquet",
                "sha256": ids.sha256_file(out_dir / f"{t}/{t}_meta.parquet").hex(),
                "bytes": (out_dir / f"{t}/{t}_meta.parquet").stat().st_size,
            }
            for t in ("igr", "dark_orf")
        ],
    }
    mbytes = json.dumps(manifest, sort_keys=True, indent=1).encode()
    (out_dir / pack.MANIFEST).write_bytes(mbytes)
    pid = blake3(mbytes).digest(length=16)
    vbytes = json.dumps(
        {
            "pack_id": pid.hex(),
            "release_id": release,
            "manifest_blake3": blake3(mbytes).hexdigest(),
            "check": (
                "pack verify (C-12) at build: every listed file's size and sha256, each shard's "
                "record count, each target's count against its sources"
            ),
            "problems": [],
        },
        sort_keys=True,
        indent=1,
    ).encode()
    (out_dir / pack.VERIFIED).write_bytes(vbytes)
    return pid.hex(), _files_sha256(out_dir)


# --- (a) O(1)-pass seq_locator read bound & <= 8 open .fa.gz handles --------------------------------------------------


def _build_many_rg_store(root: Path, *, n_stages: int = 8, rgs_per_stage: int = 12, rows_per_rg: int = 10) -> str:
    """Build a synthetic multi-stage release with `n_stages * rgs_per_stage` (`96 > 64`) `seq_locator` row groups and
    `2 * n_stages` (`16 > 8`) BGZF `.fa.gz` shards, where every contig has a CDS, an IGR >= 30 nt, and a dark ORF."""
    rng = random.Random(4901)
    bases = "ACGT"
    tv = tapes.tape_version([V])
    iv = igr.igr_version([V])
    stages = [f"S{i}" for i in range(n_stages)]
    rel = "rW49.manyrg"

    spec_ci = table("contig_index")
    spec_sl = table("seq_locator")
    spec_ps = table("protein_seq")
    spec_fp = table("feature_protein")
    spec_po = table("protein_occurrence")
    spec_igr = table("igr")
    spec_ct = table("contig_tapes")

    # Dark ORF motif: ATG + 40 AAA codons + TAA = 126 nt (41 aa >= orfs.MIN_AA=35)
    orf_dna = "ATG" + ("AAA" * 40) + "TAA"
    cds_dna = "ATG" + ("GCT" * 32) + "TAA"  # 99 nt (32 aa)

    for s_idx, stage_name in enumerate(stages):
        n_contigs = rgs_per_stage * rows_per_rg
        contigs = []
        for k in range(n_contigs):
            flank_a = "".join(rng.choice(bases) for _ in range(60))
            igr_mid = "".join(rng.choice(bases) for _ in range(54))
            flank_b = "".join(rng.choice(bases) for _ in range(45))
            # [0..99): CDS1, [99..153): 54 nt IGR, [153..252): CDS2, [252..312): spacer, [312..438): dark ORF, [438..483)
            seq_str = cds_dna + igr_mid + cds_dna + flank_a + orf_dna + flank_b
            seq_b = seq_str.encode("ascii")
            cu = ids.contig_uid(seq_b)
            rd = ids.raw_digest(seq_b)
            shard_idx = k % 2
            shard_rel = f"l0seq/seq_shards/stage={stage_name}/shard-{shard_idx:04d}.fa.gz"
            contigs.append((cu, rd, seq_b, shard_idx, shard_rel))

        for shard_idx in (0, 1):
            recs = sorted(
                ((rd.hex(), seq_b) for _, rd, seq_b, si, _ in contigs if si == shard_idx),
                key=lambda x: x[0],
            )
            shard_path = root / f"l0seq/seq_shards/stage={stage_name}/shard-{shard_idx:04d}.fa.gz"
            write_bgzf_fasta(recs, shard_path)

        ci_rows = sorted(
            [
                {
                    "contig_uid": cu,
                    "raw_digest": rd,
                    "contig_len": len(seq_b),
                    "is_default_variant": True,
                }
                for cu, rd, seq_b, _, _ in contigs
            ],
            key=lambda r: (r["contig_uid"], r["raw_digest"]),
        )
        io.write_table(
            pa.Table.from_pylist(ci_rows, schema=spec_ci.schema),
            spec_ci,
            root / f"l0seq/contig_index/stage={stage_name}/part-0.parquet",
            row_group_rows=rows_per_rg,
        )

        sl_rows = sorted(
            [{"raw_digest": rd, "shard": shard_rel, "contig_len": len(seq_b)} for _, rd, seq_b, _, shard_rel in contigs],
            key=lambda r: r["raw_digest"],
        )
        io.write_table(
            pa.Table.from_pylist(sl_rows, schema=spec_sl.schema),
            spec_sl,
            root / f"l0seq/seq_locator/stage={stage_name}/part-0.parquet",
            row_group_rows=rows_per_rg,
        )

        ps_map: dict[bytes, dict] = {}
        fp_rows, po_rows, igr_rows, ct_rows = [], [], [], []
        for cu, _, seq_b, _, _ in sorted(contigs, key=lambda x: x[0]):
            clen = len(seq_b)
            p_aa = f"M{'A' * 30}{'C' if (s_idx + cu[0]) % 2 else 'D'}"
            p_uid = ids.protein_uid(p_aa)
            ps_map[p_uid] = {
                "protein_uid": p_uid,
                "protein_digest": ids.raw_digest(p_aa.encode("ascii")),
                "length": len(p_aa),
                "seq": p_aa,
            }
            f1 = ids.feature_uid(cu, 0, 99, 1, ids.KIND["cds"])
            f2 = ids.feature_uid(cu, 153, 252, -1, ids.KIND["cds"])
            for f_uid, s_pos, e_pos, st in ((f1, 0, 99, 1), (f2, 153, 252, -1)):
                fp_rows.append(
                    {
                        "contig_uid": cu,
                        "start": s_pos,
                        "end": e_pos,
                        "strand": st,
                        "feature_uid": f_uid,
                        "protein_uid": p_uid,
                        "genetic_code": 11,
                        "edit_type": "none",
                    }
                )
                po_rows.append(
                    {
                        "protein_uid": p_uid,
                        "contig_uid": cu,
                        "start": s_pos,
                        "end": e_pos,
                        "strand": st,
                        "feature_uid": f_uid,
                        "dist_to_contig_end_bp": min(s_pos, clen - e_pos),
                    }
                )
            igr_rows.append(
                {
                    "contig_uid": cu,
                    "start": 99,
                    "end": 153,
                    "strand": 1,
                    "left_feature_uid": f1,
                    "right_feature_uid": f2,
                }
            )
            ct_rows.append(
                {
                    "contig_uid": cu,
                    "contig_len": clen,
                    "is_circular": False,
                    "n_slots": 2,
                    "feature_kinds": [ids.KIND["cds"], ids.KIND["cds"]],
                    "strands": [1, -1],
                    "start_bps": [0, 153],
                    "end_bps": [99, 252],
                    "delta_bp_prev_slots": [0, 54],
                    "junction_topology_prevs": [None, 3],
                    "orfs_to_contig_starts": [0, 1],
                    "orfs_to_contig_ends": [1, 0],
                    "slot_flags": [0, 0],
                    "protein_uids": [p_uid, p_uid],
                    "feature_uids": [f1, f2],
                }
            )

        ps_rows = sorted(ps_map.values(), key=lambda r: r["protein_uid"])
        po_rows.sort(key=lambda r: (r["protein_uid"], r["contig_uid"], r["start"], r["end"], r["strand"]))
        io.write_table(
            pa.Table.from_pylist(ps_rows, schema=spec_ps.schema),
            spec_ps,
            root / f"{spec_ps.location}/gene_call_version={V}/stage={stage_name}/protein_prefix=all/part-0.parquet",
        )
        io.write_table(
            pa.Table.from_pylist(fp_rows, schema=spec_fp.schema),
            spec_fp,
            root / f"{spec_fp.location}/gene_call_version={V}/stage={stage_name}/part-0.parquet",
        )
        io.write_table(
            pa.Table.from_pylist(po_rows, schema=spec_po.schema),
            spec_po,
            root / f"{spec_po.location}/gene_call_version={V}/stage={stage_name}/part-0.parquet",
        )
        io.write_table(
            pa.Table.from_pylist(igr_rows, schema=spec_igr.schema),
            spec_igr,
            root / f"{spec_igr.location}/igr_version={iv}/stage={stage_name}/part-0.parquet",
        )
        io.write_table(
            pa.Table.from_pylist(ct_rows, schema=spec_ct.schema),
            spec_ct,
            root / f"{spec_ct.location}/tape_version={tv}/stage={stage_name}/part-0.parquet",
        )

    catalog.define_release(root, rel, stages)
    return rel


def test_w49_seq_locator_each_row_group_read_at_most_once_and_open_shards_bounded(tmp_path, monkeypatch):
    """When total `seq_locator` row groups (`96`) exceed `SeqStore`'s 64-row-group LRU and BGZF shards (`16`) exceed
    `8`, both `pack.build_in_parts` (`igr` and `dark_orf` parts) and `pack.build` decode every `seq_locator` row group
    at most once per target call and hold at most `8` open `.fa.gz` file descriptors at any instant."""
    root = tmp_path / "root"
    rel = _build_many_rg_store(root, n_stages=8, rgs_per_stage=12, rows_per_rg=10)
    rf = catalog.ReleaseFiles.of(root, rel)
    loc_paths = {p.resolve() for p in rf.table("seq_locator")}
    total_loc_rgs = sum(pq.read_metadata(p).num_row_groups for p in loc_paths)
    assert total_loc_rgs == 96
    assert len(rf.artifact("seq_shards")) == 16

    orig_ParquetFile = pq.ParquetFile
    loc_rg_counts: Counter[tuple[Path, int]] = Counter()
    max_open_fds = [0]

    class CountingParquetFile:
        def __init__(self, source, *args, **kwargs):
            self._path = Path(source).resolve() if isinstance(source, (str, os.PathLike)) else None
            self._pf = orig_ParquetFile(source, *args, **kwargs)

        def __getattr__(self, name):
            return getattr(self._pf, name)

        def read_row_group(self, i, *args, **kwargs):
            if self._path in loc_rg_counts or self._path in loc_paths:
                loc_rg_counts[(self._path, int(i))] += 1
            return self._pf.read_row_group(i, *args, **kwargs)

    orig_fetch = BgzfFasta.fetch

    def counting_fetch(self, name: str, start: int, end: int) -> bytes:
        out = orig_fetch(self, name, start, end)
        n_open = _open_fa_gz_count(root)
        if n_open > max_open_fds[0]:
            max_open_fds[0] = n_open
        return out

    monkeypatch.setattr(pq, "ParquetFile", CountingParquetFile)
    monkeypatch.setattr(BgzfFasta, "fetch", counting_fetch)

    prof = _make_profile(tmp_path)
    step_reads: dict[str, tuple[int, int, int]] = {}

    def inproc_run(prof_, root_, stage_, step, cmd, *, threads):
        loc_rg_counts.clear()
        max_open_fds[0] = 0
        # cmd is [sys.executable, "-m", "biobox.search.pack", ...]
        rc = pack.main(list(cmd[3:]))
        total_reads = sum(loc_rg_counts.values())
        max_per_rg = max(loc_rg_counts.values(), default=0)
        step_reads[step] = (total_reads, max_per_rg, max_open_fds[0])
        return rc

    code2, man2 = pack.build_in_parts(
        root,
        rel,
        packs=tmp_path / "packs_p2",
        prof=prof,
        parts=2,
        jobs=1,
        work=tmp_path / "work_p2",
        run=inproc_run,
        allow=_allow,
    )
    assert code2 == 0 and man2 is not None
    for step_name in ("igr-0-of-2", "igr-1-of-2", "dark_orf-0-of-2", "dark_orf-1-of-2"):
        reads, max_rg, peak_fds = step_reads[step_name]
        assert reads <= total_loc_rgs, (
            f"{step_name} read {reads} seq_locator row groups across {total_loc_rgs} total row groups"
        )
        assert max_rg <= 1, f"{step_name} decoded a single seq_locator row group {max_rg} times (> 1)"
        assert peak_fds <= 8, f"{step_name} held {peak_fds} open .fa.gz file descriptors (> 8)"
    assert _open_fa_gz_count(root) == 0

    step_reads.clear()
    code1, man1 = pack.build_in_parts(
        root,
        rel,
        packs=tmp_path / "packs_p1",
        prof=prof,
        parts=1,
        jobs=1,
        work=tmp_path / "work_p1",
        run=inproc_run,
        allow=_allow,
    )
    assert code1 == 0 and man1 is not None
    for step_name in ("igr-0-of-1", "dark_orf-0-of-1"):
        reads, max_rg, peak_fds = step_reads[step_name]
        assert reads <= total_loc_rgs, (
            f"{step_name} read {reads} seq_locator row groups across {total_loc_rgs} total row groups"
        )
        assert max_rg <= 1, f"{step_name} decoded a single seq_locator row group {max_rg} times (> 1)"
        assert peak_fds <= 8, f"{step_name} held {peak_fds} open .fa.gz file descriptors (> 8)"

    loc_rg_counts.clear()
    max_open_fds[0] = 0
    man_one = pack.build(root, rel, packs=tmp_path / "packs_one")
    one_reads = sum(loc_rg_counts.values())
    one_max_rg = max(loc_rg_counts.values(), default=0)
    assert one_reads <= 2 * total_loc_rgs, (
        f"one-process pack.build read {one_reads} seq_locator row groups (> 2 * {total_loc_rgs})"
    )
    assert one_max_rg <= 2, f"one-process pack.build decoded a seq_locator row group {one_max_rg} times (> 2)"
    assert max_open_fds[0] <= 8, f"one-process pack.build held {max_open_fds[0]} open .fa.gz fds (> 8)"
    assert _open_fa_gz_count(root) == 0

    assert man_one["pack_id"] == man1["pack_id"] == man2["pack_id"]
    assert pack.verify(root, rel, packs=tmp_path / "packs_one", min_shard_bytes=0) == []


# --- (b) Exact byte-identity against direct SeqStore.get(cu) oracle ---------------------------------------------------


def _build_multistage_micro_world(d: Path) -> tuple[Path, str, Path]:
    """`micro_s0` (`S0`, including circular origin-wrapping contigs + domain HMMs) extended with stage `S1` holding:
    - a lowercase non-default variant of an `S0` contig (`is_default_variant = False` in `S1`, `True` in `S0`), so
      picking `S1` over `S0` would alter the case of `igr` FASTA records and change `pack_id`;
    - a brand-new circular contig in `S1` with an origin-wrapping IGR (`end > contig_len`) and an origin-wrapping dark
      ORF (`end > contig_len`)."""
    root = d / "world"
    circ = micro.build(root, with_postings=False)
    igr.run(root, "S0", circ)
    hmm = d / "world.hmm"

    # Pick an S0 contig and make a lowercase variant for S1 + a new circular contig with origin-wrapping IGR & dark ORF
    s0_fna = fasta.read(micro.FIX / micro.CONTRACT["objects"][0]["file"])[0]
    lower_seq = s0_fna.seq.lower()
    assert lower_seq != s0_fna.seq
    assert ids.contig_uid(lower_seq) == ids.contig_uid(s0_fna.seq)

    # New circular contig (600 bp) where:
    # - CDS1 at [120, 240) (+1), CDS2 at [300, 420) (+1)
    # - dark ORF crosses origin: starts at 540, wraps past 600 to 672 (132 nt = 43 aa >= 35):
    #   seq[540:600] = ATG + 19*AAA (60 nt), seq[0:72] = 23*AAA + TAA (72 nt)
    # - wrapping IGR from 420 to 720 (length 300 >= 30, wraps across 600!)
    wrap_head = "AAA" * 23 + "TAA"  # 72 nt at [0..72)
    pad1 = "GCT" * 16  # 48 nt at [72..120)
    cds1 = "ATG" + ("CTG" * 38) + "TAA"  # 120 nt at [120..240)
    igr1 = ("ACGT" * 15)  # 60 nt IGR at [240..300)
    cds2 = "ATG" + ("GTT" * 38) + "TAA"  # 120 nt at [300..420)
    pad2 = ("TGCA" * 30)  # 120 nt at [420..540)
    wrap_tail = "ATG" + ("AAA" * 19)  # 60 nt at [540..600)
    circ_seq = (wrap_head + pad1 + cds1 + igr1 + cds2 + pad2 + wrap_tail).encode("ascii")
    assert len(circ_seq) == 600
    circ_cu = ids.contig_uid(circ_seq)

    s1_fna = d / "s1_input.fna"
    s1_fna.write_bytes(
        b">s0_lower\n" + lower_seq + b"\n>s1_circ_wrap\n" + circ_seq + b"\n"
    )
    ingest([SourceObject(s1_fna, "s1src", "1", "CC0", True, precedence=200)], root, "S1")
    s1_gin = [GenomeInput((circ_cu,), 11, kind="plasmid", circular=(circ_cu,))]
    write_genome_input(root, "S1", s1_gin)
    call_genes(root, "S1", s1_gin)
    tapes.run(root, "S1", {circ_cu})
    igr.run(root, "S1", {circ_cu})

    rel = "rW49.ms1"
    catalog.define_release(root, rel, ["S0", "S1"])
    return root, rel, hmm


def test_w49_byte_for_byte_parity_with_seqstore_oracle_across_modes(tmp_path, monkeypatch):
    """`pack.build`, `pack.build_in_parts` (`W-35` single-assemble), and `pack.build_in_parts` (`W-46` bucketed
    assemble) match the independent `SeqStore.get(cu)` oracle byte-for-byte across multi-stage + circular-wrapping
    `micro_s0` and a protein-only root without `seq_locator`."""
    root, rel, hmm = _build_multistage_micro_world(tmp_path)
    small_shard = 3_000
    models = {"test-1": hmm}

    oracle_pid, oracle_files = _seqstore_oracle_pack(
        root, rel, tmp_path / "oracle", models=models, shard_text_bytes=small_shard
    )

    man_one = pack.build(root, rel, models=models, shard_text_bytes=small_shard, packs=tmp_path / "one")
    assert man_one["pack_id"] == oracle_pid
    assert _files_sha256(pack.pack_dir(tmp_path / "one", rel, oracle_pid)) == oracle_files

    def subproc_run(prof_, root_, stage_, step, cmd, *, threads):
        rc = subprocess.run(list(cmd), check=False).returncode
        return rc if rc >= 0 else 128 - rc

    # W-35 single-assemble mode (3 parts)
    prof_w35 = _make_profile(tmp_path / "p_w35", cpu_min=300)
    code_w35, man_w35 = pack.build_in_parts(
        root,
        rel,
        models=models,
        shard_text_bytes=small_shard,
        packs=tmp_path / "w35",
        prof=prof_w35,
        parts=3,
        jobs=2,
        work=tmp_path / "w35_work",
        run=subproc_run,
        allow=_allow,
    )
    assert code_w35 == 0 and man_w35 is not None
    assert man_w35["pack_id"] == oracle_pid
    assert _files_sha256(pack.pack_dir(tmp_path / "w35", rel, oracle_pid)) == oracle_files

    # W-46 sharded unique + bucketed assemble mode (3 parts, forced split rates)
    c = pack.release_counts(root, rel, libraries=1)
    monkeypatch.setattr(pack, "UNIQUE_CPU_MIN_PER_M_ROWS", 4.5 / (c.proteins / 1e6))
    monkeypatch.setattr(pack, "ASSEMBLE_CPU_MIN_PER_GBP", 3.6 / (c.bases / 1e9))
    monkeypatch.setattr(pack, "MODELS_CPU_MIN_PER_LIBRARY", 0.5)
    prof_w46 = _make_profile(tmp_path / "p_w46", cpu_min=4)
    code_w46, man_w46 = pack.build_in_parts(
        root,
        rel,
        models=models,
        shard_text_bytes=small_shard,
        packs=tmp_path / "w46",
        prof=prof_w46,
        parts=3,
        jobs=2,
        work=tmp_path / "w46_work",
        run=subproc_run,
        allow=_allow,
    )
    assert code_w46 == 0 and man_w46 is not None
    assert man_w46["pack_id"] == oracle_pid
    assert _files_sha256(pack.pack_dir(tmp_path / "w46", rel, oracle_pid)) == oracle_files

    # Protein-only root (no `seq_locator`)
    prot_root = tmp_path / "prot_only"
    spec_ps = table("protein_seq")
    ps_rows = [
        {
            "protein_uid": ids.protein_uid(f"M{'A' * (30 + i)}"),
            "protein_digest": ids.raw_digest(f"M{'A' * (30 + i)}".encode("ascii")),
            "length": 31 + i,
            "seq": f"M{'A' * (30 + i)}*",
        }
        for i in range(25)
    ]
    ps_rows.sort(key=lambda r: r["protein_uid"])
    io.write_table(
        pa.Table.from_pylist(ps_rows, schema=spec_ps.schema),
        spec_ps,
        prot_root / f"l0seq/protein_seq/gene_call_version={V}/stage=S0/protein_prefix=all/part-0.parquet",
    )
    prot_rel = "rW49.prot"
    catalog.define_release(prot_root, prot_rel, ["S0"])
    prot_oracle_pid, prot_oracle_files = _seqstore_oracle_pack(
        prot_root, prot_rel, tmp_path / "prot_oracle", shard_text_bytes=500
    )
    prot_one = pack.build(prot_root, prot_rel, shard_text_bytes=500, packs=tmp_path / "prot_one")
    assert prot_one["pack_id"] == prot_oracle_pid
    assert _files_sha256(pack.pack_dir(tmp_path / "prot_one", prot_rel, prot_oracle_pid)) == prot_oracle_files
    monkeypatch.undo()
    code_prot, prot_parts = pack.build_in_parts(
        prot_root,
        prot_rel,
        shard_text_bytes=500,
        packs=tmp_path / "prot_parts",
        prof=prof_w35,
        parts=2,
        jobs=2,
        work=tmp_path / "prot_work",
        run=subproc_run,
        allow=_allow,
    )
    assert code_prot == 0 and prot_parts is not None
    assert prot_parts["pack_id"] == prot_oracle_pid
    assert _files_sha256(pack.pack_dir(tmp_path / "prot_parts", prot_rel, prot_oracle_pid)) == prot_oracle_files


# --- (c) Missing contig_uid / missing raw_digest KeyError parity ------------------------------------------------------


def test_w49_missing_contig_uid_and_missing_raw_digest_raise_keyerror(tmp_path):
    """Missing `contig_uid` in `contig_index` or missing `raw_digest` in `seq_locator` raises `KeyError` naming the
    missing hex digest and stages, matching `SeqStore.get(cu)`."""
    # Base 1-stage store with 2 contigs
    root_missing_cu = tmp_path / "missing_cu"
    rel = _build_many_rg_store(root_missing_cu, n_stages=1, rgs_per_stage=1, rows_per_rg=4)
    rf = catalog.ReleaseFiles.of(root_missing_cu, rel)

    ci_path = rf.table("contig_index")[0]
    ci_rows = pq.read_table(ci_path, partitioning=None).to_pylist()
    dropped_cu = ci_rows[0]["contig_uid"]
    kept_ci = ci_rows[1:]
    ci_path.unlink()
    io.write_table(pa.Table.from_pylist(kept_ci, schema=table("contig_index").schema), table("contig_index"), ci_path)

    with contextlib.closing(SeqStore(root_missing_cu, rf)) as st:
        with pytest.raises(KeyError, match=dropped_cu.hex()):
            st.get(dropped_cu)
    with pytest.raises(KeyError, match=dropped_cu.hex()):
        pack.build(root_missing_cu, rel, packs=tmp_path / "packs_mcu")

    # Now test missing raw_digest in seq_locator
    root_missing_rd = tmp_path / "missing_rd"
    rel_rd = _build_many_rg_store(root_missing_rd, n_stages=1, rgs_per_stage=1, rows_per_rg=4)
    rf_rd = catalog.ReleaseFiles.of(root_missing_rd, rel_rd)
    ci_rows_rd = pq.read_table(rf_rd.table("contig_index")[0], partitioning=None).to_pylist()
    victim_cu = ci_rows_rd[0]["contig_uid"]
    victim_rd = ci_rows_rd[0]["raw_digest"]

    sl_path = rf_rd.table("seq_locator")[0]
    sl_rows = [r for r in pq.read_table(sl_path, partitioning=None).to_pylist() if r["raw_digest"] != victim_rd]
    sl_path.unlink()
    io.write_table(pa.Table.from_pylist(sl_rows, schema=table("seq_locator").schema), table("seq_locator"), sl_path)

    with contextlib.closing(SeqStore(root_missing_rd, rf_rd)) as st2:
        with pytest.raises(KeyError, match=victim_rd.hex()):
            st2.get(victim_cu)
    with pytest.raises(KeyError, match=victim_rd.hex()):
        pack.build(root_missing_rd, rel_rd, packs=tmp_path / "packs_mrd")


# --- (d) 100x synthetic store peak RSS < 750 MiB & <= 8 open .fa.gz handles -------------------------------------------

SYNTH_CHILD = r"""
import json, os, sys
from pathlib import Path
from biobox.l0seq.bgzf import BgzfFasta
from biobox.search import pack

root, packs = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
root_prefix = str(root) + os.sep
max_open_fa_gz = 0
orig_fetch = BgzfFasta.fetch

def count_fa_gz() -> int:
    fd_dir = Path("/proc/self/fd")
    if not fd_dir.is_dir():
        return 0
    n = 0
    for e in fd_dir.iterdir():
        try:
            t = os.readlink(e)
        except OSError:
            continue
        if t.startswith(root_prefix) and t.endswith(".fa.gz"):
            n += 1
    return n

def tracked_fetch(self, name: str, start: int, end: int) -> bytes:
    global max_open_fa_gz
    out = orig_fetch(self, name, start, end)
    cur = count_fa_gz()
    if cur > max_open_fa_gz:
        max_open_fa_gz = cur
    return out

BgzfFasta.fetch = tracked_fetch
man = pack.build(root, "rS0.syn", packs=packs)
problems = pack.verify(root, "rS0.syn", packs=packs, min_shard_bytes=0)
print(json.dumps({
    "pack_id": man["pack_id"],
    "targets": {t: v["n_seq"] for t, v in man["targets"].items()},
    "problems": problems,
    "max_open_fa_gz": max_open_fa_gz,
    "open_after": count_fa_gz(),
}))
"""

PEAK_RSS_BOUND = 750 * 2**20  # 750 MiB


def test_w49_100x_synth_scale_peak_rss_and_open_handles(tmp_path, record_property):
    """On the `100x` synthetic store (`synth_scale.py`, `rS0.syn`), building and verifying the pack in a measured child
    process stays under `750 MiB` peak RSS and holds at most `8` open `.fa.gz` handles at any instant."""
    synth_out = tmp_path / "synth100"
    argv_prev = sys.argv
    sys.argv = [str(SYNTH_SCRIPT), str(REPO), str(synth_out), "100", "--shard-bases", str(2**26), "--seed", "1"]
    try:
        with contextlib.redirect_stdout(stdio.StringIO()):
            g = runpy.run_path(str(SYNTH_SCRIPT), run_name="__main__")
    finally:
        sys.argv = argv_prev
    g["con"].close()
    root = Path(g["root"])
    igr.run(root, "S0")

    peak_file = tmp_path / "peak_100x.json"
    cmd = runstep.measured([sys.executable, "-c", SYNTH_CHILD, str(root), str(tmp_path / "packs")], peak_file, False)
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
    assert proc.returncode == 0, proc.stderr[-4000:]
    rss_bytes, source = runstep.step_peak(peak_file)
    assert rss_bytes is not None, source
    payload = json.loads(proc.stdout.strip().splitlines()[-1])
    record_property("w49_100x_peak_rss_bytes", rss_bytes)
    record_property("w49_100x_peak_rss_source", source)
    record_property("w49_100x_max_open_fa_gz", payload["max_open_fa_gz"])
    assert payload["problems"] == [], payload
    assert payload["max_open_fa_gz"] <= 8, payload
    assert payload["open_after"] == 0, payload
    assert rss_bytes < PEAK_RSS_BOUND, (
        f"100x pack build peak RSS ({source}): {rss_bytes / 2**20:.1f} MiB >= 750 MiB"
    )
