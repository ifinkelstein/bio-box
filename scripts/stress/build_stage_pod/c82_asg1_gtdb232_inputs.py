#!/usr/bin/env python3
"""Cards C-82 / C-85 (DEC-27, DEC-80 (3), DEC-110, DEC-119 (2), DEC-120): stage NCBI `.fna.gz` assemblies as
prokaryote stages for `r26.12.2` on the OCI instance: the Appler et al. 2026 *Asgardarchaeota* MAGs (`ASG1`, list
`23_r26_11_6_asg1_fna.tsv`) and the GTDB R232 delta (`GTDB232A`, `GTDB232B`, list `27_r26_11_6_gtdb_r232_delta.tsv`).

    python c82_asg1_gtdb232_inputs.py stage --input SUB=DIR [...] --stage NAME [...] --out DIR
        --inputs-base DIR --r232-index DIR [--summary FILE ...] [--names TSV] [--root DIR] [--owner STAGE=DIR ...]
        [--threads N] [--object-bytes N] [--cap-bp N] --source-name S --source-release S --license S
        --redistributable yes|no --retrieved-at ISO
    python c82_asg1_gtdb232_inputs.py conf --report OUT/<STAGE>/stage_report.json --note NOTE --after STAGE
        [--inputs-base DIR] [--comment LINE ...]

`stage` reads every `*.fna.gz` under each SUB=DIR (recursively; subcohorts in the order given, assemblies by
accession within one) with ingest's reader (`biobox.fasta.iter_records`, `biobox.ids.contig_uid`), one genome at a
time, twice: once to list each genome's contigs and screen its genetic code (card C-92's screen of codes 11, 4 and
25, `c92_ext2_phg2_inputs.screen_prokaryote_code`, on its longest contigs up to 500 kb, the organism name, the first
header and the GTDB R232 taxonomy as the hint; a code-25 call needs a code-25 lineage in the hint, `guard_code`),
once to write. Between the two reads:

- the r232 status of each assembly from card C-74's index (`r232_index.lookup`; recorded, nothing removed for it);
- the assembly quality from the NCBI `assembly_summary` row (`assembly_quality`), and a contig circular only in a
  Complete Genome assembly whose header says `complete genome` or `complete sequence` (card C-58's rule);
- DEC-27: an assembly with the contig set of one before it is a repeat (`repeated_records.tsv`); genomes that share
  a contig take one genetic code (`c92_ext2_phg2_inputs.resolve_within_stage_code_conflicts`, the larger genome's);
- exact `contig_uid` ownership against the data root (`biobox.l0seq.store.index_files`, the ingest anti-join's
  files) and the given earlier stages' `genomes.json`, in that order (the first holder is the owner); an assembly
  whose every contig an earlier stage holds is left out (`left_out.tsv`, card C-82: "a genome removed only if a built
  or staged stage holds it");
- the genomes cut, in order, into the named stages at equal shares of the new bases (`split_parts`); each stage at
  most `--cap-bp` new bases (DEC-119 (2), about 40 Gbp), else refused.

Each stage directory holds its FASTA objects `<stage>_genomes.part-<k>.fna.gz` (gzip level 1, mtime 0), each at most
`--object-bytes` of FASTA (B-82's `2^28`, so `b82_split_objects.py` copies them as they are and the split set's
`SUM=` lines are these), every contig written once per stage (DEC-110 cannot arise); `genomes.json`, `objects.json`
(paths under `--inputs-base/<stage>/`), `records.tsv`, `shared_records.tsv`, `genetic_codes.tsv`, `r232_status.tsv`,
`stage_report.json` and `SHA256SUMS`; the first stage also the cohort's `left_out.tsv` and `repeated_records.tsv`.
A stage directory is written as `.<stage>.partial` and renamed into place; an existing one is refused. Exit 0; 2 on
a refusal. `conf` prints the stage's template (`stages/templates/<STAGE>.conf`).
"""

from __future__ import annotations

import argparse
import array
import gzip
import hashlib
import json
import shutil
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import c92_ext2_phg2_inputs as c92  # noqa: E402
import make_inputs  # noqa: E402
import r232_index  # noqa: E402
from biobox import fasta, ids  # noqa: E402
from biobox.l0seq import store  # noqa: E402
from biobox.l1 import genecall  # noqa: E402

Refused = make_inputs.Refused

OBJECT_BYTES = 1 << 28  # B-82's --target-bytes
CAP_BP = 40_000_000_000  # DEC-119 (2): a cohort over about 40 Gbp is split
ANNOTATED_MAX_NEW_BP = 1_500_000_000  # card C-86's rule: annotated up to 1.5 Gbp new, else called
SCREEN_MAX_BP = 500_000  # card C-92's screen reads at most this much of a genome
GZIP_LEVEL = 1
LEVEL_QUALITY = {"Complete Genome": "complete", "Chromosome": "chromosome", "Scaffold": "scaffold",
                 "Contig": "contig"}
SUMMARY_KEEP = ("assembly_level", "organism_name", "excluded_from_refseq", "bioproject", "biosample",
                "seq_rel_date")
LIBRARY = "pfam 38.2 gathering"  # DEC-109: r26.12.2 stays on Pfam 38.2

RECORDS_HEAD = ["ordinal", "subcohort", "genome", "name", "record_ordinal", "contig_uid", "length",
                "genetic_code", "circular", "owner_stage"]
SHARED_HEAD = ["ordinal", "genome", "record_ordinal", "contig_uid", "length", "owner_stage"]
CODES_HEAD = ["genome", "subcohort", "organism", "bp", "contigs", "assembly_quality", "screened_code",
              "genetic_code", "reason", "tested_alt", "cd_11", "cd_4", "cd_25"]
STATUS_HEAD = ["genome", "name", "subcohort", "kind", "assembly_quality", "accession", "r232_status",
               "in_gtdb_r232", "is_gtdb_representative", "gtdb_representative", "gtdb_species", "in_globdb_r232",
               "globdb_r232_id", "taxonomy", "completeness", "contamination", "contigs", "bp"]
LEFT_HEAD = ["subcohort", "genome", "name", "contigs", "bases", "reason"]
REPEAT_HEAD = ["genome", "genome_uid", "first_genome"]


# ---- rules ----------------------------------------------------------------------------------------------------------


def accession_of(path: Path) -> str:
    name = Path(path).name
    for suf in ("_genomic.fna.gz", ".fna.gz"):
        if name.endswith(suf):
            return name[: -len(suf)]
    return name


def assembly_quality(level: str, excluded: str, completeness: float | None, contamination: float | None) -> str:
    """`genome_input.assembly_quality` of an NCBI assembly: a metagenome-derived one (`excluded_from_refseq`) is a MAG,
    `mag_hq` at CheckM2 completeness >= 90 and contamination < 5 (GlobDB r232's figures), else `mag_mq`; any other by
    its `assembly_level` (unknown: `contig`)."""
    if "derived from metagenome" in (excluded or "").lower():
        if completeness is not None and contamination is not None and completeness >= 90.0 and contamination < 5.0:
            return "mag_hq"
        return "mag_mq"
    return LEVEL_QUALITY.get(level or "", "contig")


def circular_record(header: str, level: str) -> bool:
    """Card C-58's rule: a contig is circular only in a Complete Genome assembly whose header says so."""
    if level != "Complete Genome":
        return False
    h = header.lower()
    return "complete genome" in h or "complete sequence" in h


def split_parts(new_bp: list[int], n_parts: int, cap: int) -> list[int]:
    """The part of each genome, in order: genome i goes to the first part k whose share of the new bases,
    `total * (k + 1) / n_parts`, lies beyond the new bases of the genomes before it. Refused: a part with no genome,
    or one over `cap` new bases."""
    if n_parts < 1:
        raise Refused("no stage named")
    if len(new_bp) < n_parts:
        raise Refused(f"{len(new_bp)} genomes cannot fill {n_parts} stages")
    total = sum(new_bp)
    parts, before = [], 0
    for x in new_bp:
        parts.append(min(n_parts - 1, (before * n_parts) // total) if total > 0 else 0)
        before += x
    sums = [0] * n_parts
    counts = Counter(parts)
    for k, x in zip(parts, new_bp):
        sums[k] += x
    for k in range(n_parts):
        if not counts[k]:
            raise Refused(f"stage {k + 1} of {n_parts} gets no genome")
        if sums[k] > cap:
            raise Refused(f"stage {k + 1} of {n_parts}: {sums[k]:,} new bp over the cap {cap:,}: name more stages")
    return parts


def read_summaries(paths: list[Path], want: set[str]) -> dict[str, dict]:
    """The NCBI `assembly_summary.txt(.gz)` rows of the wanted versioned accessions (the first row of each)."""
    out: dict[str, dict] = {}
    for p in paths:
        opener = gzip.open if str(p).endswith(".gz") else open
        with opener(p, "rt", encoding="utf-8", errors="replace") as fh:
            cols = None
            for line in fh:
                if line.startswith("##"):
                    continue
                if line.startswith("#"):
                    cols = line[1:].rstrip("\n").split("\t")
                    continue
                if cols is None:
                    continue
                acc = line.split("\t", 1)[0]
                if acc in want and acc not in out:
                    row = dict(zip(cols, line.rstrip("\n").split("\t")))
                    out[acc] = {k: row.get(k, "") for k in SUMMARY_KEEP}
    return out


def read_names(path: Path | None) -> dict[str, str]:
    """Versioned accession -> study name, from card C-85's `asg1_mapping.tsv` (`study_bin`, `acc_ver`)."""
    if path is None:
        return {}
    out = {}
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    head = lines[0].split("\t")
    i_name, i_acc = head.index("study_bin"), head.index("acc_ver")
    for ln in lines[1:]:
        f = ln.split("\t")
        if len(f) > max(i_name, i_acc) and f[i_acc]:
            out[f[i_acc]] = f[i_name]
    return out


def r232_status(index_dir: Path, accessions: list[str]) -> dict[str, dict]:
    """Per accession, its membership of GTDB R232 and GlobDB r232 (card C-74's `lookup`), its GTDB taxonomy and
    GlobDB's CheckM2 completeness and contamination."""
    import pyarrow.parquet as pq

    rows = r232_index.lookup(index_dir, accessions)
    gt = pq.read_table(Path(index_dir) / "gtdb_r232.parquet", columns=["accession", "taxonomy"]).to_pydict()
    tax = dict(zip(gt["accession"], gt["taxonomy"]))
    gl = pq.read_table(Path(index_dir) / "globdb_r232.parquet",
                       columns=["globdb_id", "completeness", "contamination"]).to_pydict()
    ck = {g: (c, k) for g, c, k in zip(gl["globdb_id"], gl["completeness"], gl["contamination"])}
    out = {}
    for r in rows:
        a = r["accession"]
        in_gt, in_gl = r["in_gtdb_r232"], r["in_globdb_r232"]
        status = ("in_both_gtdb_and_globdb_r232" if in_gt and in_gl else "in_gtdb_r232_only" if in_gt
                  else "in_globdb_r232_only" if in_gl else "not_in_r232")
        c, k = ck.get(r["globdb_r232_id"], (None, None))
        out[a] = {**r, "r232_status": status, "taxonomy": tax.get(r232_index.nover(a), "") if in_gt else "",
                  "completeness": c, "contamination": k}
    return out


def find_owners(uids: set[bytes], root: Path | None, owners: list[tuple[str, Path]], threads: int = 1) \
        -> dict[bytes, str]:
    """contig_uid -> the first stage that holds it: the data root's stages (each contig stored once), then the given
    staged stages' `genomes.json` in the order given."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    pa.set_cpu_count(max(1, threads))
    pa.set_io_thread_count(max(1, threads))
    out: dict[bytes, str] = {}
    if root is not None and uids:
        want = pa.array(sorted(uids), type=pa.binary(16))
        for f in store.index_files(Path(root)):
            stage = f.parent.name.split("=", 1)[1]
            for b in pq.ParquetFile(f).iter_batches(columns=["contig_uid"], batch_size=1 << 20):
                col = b.column(0).cast(pa.binary(16))
                for u in pc.filter(col, pc.is_in(col, value_set=want)).to_pylist():
                    out.setdefault(bytes(u), stage)
    for stage, d in owners:
        gj = Path(d) / "genomes.json"
        if not gj.is_file():
            raise Refused(f"--owner {stage}: no genomes.json in {d}")
        for g in json.loads(gj.read_text(encoding="utf-8")):
            for h in g["contig_uids"]:
                u = bytes.fromhex(h)
                if u in uids and u not in out:
                    out[u] = stage
    return out


def screen_input(seqs: list[bytes], cut: bool = False) -> list[bytes]:
    """The contigs card C-92's screen reads (`c58._prefix_seqs_for_screen` at 500 kb): all, or the longest first
    until 500 kb; passed to the worker instead of the whole genome (the screen then takes the same ones). With `cut`,
    the last contig taken is cut so that 500 kb are read in all (`--screen-cut`, the GTDB delta: whole contigs
    would train on each complete genome's whole chromosome, about 7 CPU-s a genome, *measured* OCI 2026-12-11)."""
    if sum(len(s) for s in seqs) <= SCREEN_MAX_BP:
        return list(seqs)
    kept, acc = [], 0
    for s in sorted(seqs, key=len, reverse=True):
        if cut and acc + len(s) > SCREEN_MAX_BP:
            s = s[: SCREEN_MAX_BP - acc]
        kept.append(s)
        acc += len(s)
        if acc >= SCREEN_MAX_BP and acc >= genecall.SINGLE_MODE_MIN_BP:
            break
    return kept


def guard_code(result: dict, hint: str) -> dict:
    """The code a genome is staged with: the screen's, except a code-25 call without a lineage that reads UGA as Gly
    in the hint (card C-92's `_CODE25_TAX_RE`: Patescibacteria, Gracilibacteria, SR1, ...), which keeps code 11. The
    GTDB delta's first run gave code 25 to an *Escherichia coli*, a *Streptomyces*, a *Vibrio* and a
    *Thermoanaerobacter* assembly (*measured*, OCI, 2026-12-11); code 4 calls (Mycoplasmatota, Spiroplasma) pass."""
    if int(result["genetic_code"]) == 25 and not c92._CODE25_TAX_RE.search(hint or ""):
        return {**result, "genetic_code": 11, "screened_code": 25,
                "reason": f"{result['reason']}_without_lineage_kept_11"}
    return result


def _screen(args: tuple[str, list[bytes], str]) -> tuple[str, dict]:
    gid, seqs, hint = args
    return gid, c92.screen_prokaryote_code(seqs, hint)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def _tsv(path: Path, head: list[str], rows) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(head) + "\n")
        for r in rows:
            fh.write("\t".join("" if v is None else str(v) for v in r) + "\n")


def _fmt(v) -> str:
    if v is None:
        return ""
    if isinstance(v, bool):
        return "true" if v else "false"
    return str(v)


# ---- the stage step -------------------------------------------------------------------------------------------------


@dataclass
class Genome:
    sub: str
    acc: str
    path: Path
    uids: list[bytes] = field(default_factory=list)
    lens: list[int] = field(default_factory=list)
    circ: set[bytes] = field(default_factory=set)
    header: str = ""

    @property
    def bp(self) -> int:
        return sum(self.lens)


class _Objects:
    """FASTA objects of at most `limit` bytes of FASTA (a record larger than `limit` alone in its object)."""

    def __init__(self, d: Path, prefix: str, limit: int) -> None:
        self.d, self.prefix, self.limit = d, prefix, limit
        self.names: list[str] = []
        self.fasta_bytes = 0
        self._raw = self._gz = None
        self._n = 0

    def _open(self) -> None:
        name = f"{self.prefix}.part-{len(self.names):05d}.fna.gz"
        self.names.append(name)
        self._raw = open(self.d / name, "wb")
        self._gz = gzip.GzipFile(filename="", mode="wb", compresslevel=GZIP_LEVEL, fileobj=self._raw, mtime=0)
        self._n = 0

    def write(self, rec: bytes) -> None:
        if self._gz is None or (self._n and self._n + len(rec) > self.limit):
            self.close()
            self._open()
        self._gz.write(rec)
        self._n += len(rec)
        self.fasta_bytes += len(rec)

    def close(self) -> None:
        if self._gz is not None:
            self._gz.close()
            self._raw.close()
            self._gz = self._raw = None


def discover(inputs: list[tuple[str, Path]]) -> list[tuple[str, str, Path]]:
    out, seen = [], {}
    for sub, d in inputs:
        files = sorted(Path(d).rglob("*.fna.gz"), key=lambda p: (accession_of(p), str(p)))
        if not files:
            raise Refused(f"{d}: no .fna.gz assembly")
        for p in files:
            a = accession_of(p)
            if a in seen:
                raise Refused(f"{a} twice: {seen[a]} and {p}")
            seen[a] = p
            out.append((sub, a, p))
    return out


def _records(path: Path):
    for rec in fasta.iter_records(path):
        if not rec.seq:
            raise Refused(f"{path}: empty record {rec.header!r}")
        yield rec


def stage_cohort(*, inputs, stages, out_dir, inputs_base, root, owners, summaries, index_dir, names, threads,
                 object_bytes, cap_bp, source, screen_cut: bool = False) -> dict:
    """The `stage` step (module docstring); its report."""
    out_dir = Path(out_dir)
    for st in stages:
        for p in (out_dir / st, out_dir / f".{st}.partial"):
            if p.exists():
                raise Refused(f"{p} exists: the step writes new directories")
    files = discover([(s, Path(d)) for s, d in inputs])
    accs = [a for _, a, _ in files]
    summ = read_summaries([Path(p) for p in summaries], set(accs))
    status = r232_status(Path(index_dir), accs)
    names = names or {}

    # pass 1: contigs and the genetic-code screen
    workers = max(0, threads - 1)
    pool = ProcessPoolExecutor(max_workers=workers) if workers else None
    gcode: dict[str, dict] = {}
    hints: dict[str, str] = {}
    genomes: list[Genome] = []
    pending = []
    try:
        for sub, acc, path in files:
            level = summ.get(acc, {}).get("assembly_level", "")
            g = Genome(sub, acc, path)
            seqs = []
            for rec in _records(path):
                u = ids.contig_uid(rec.seq)
                if not g.header:
                    g.header = rec.header
                g.uids.append(u)
                g.lens.append(len(rec.seq))
                if circular_record(rec.header, level):
                    g.circ.add(u)
                seqs.append(rec.seq)
            if not g.uids:
                raise Refused(f"{path}: no record")
            genomes.append(g)
            hint = " ".join((summ.get(acc, {}).get("organism_name", ""), g.header, status[acc]["taxonomy"] or ""))
            hints[acc] = hint
            job = (acc, screen_input(seqs, cut=screen_cut), hint)
            del seqs
            if pool is None:
                gcode[acc] = _screen(job)[1]
            else:
                pending.append(pool.submit(_screen, job))
                while len(pending) >= 4 * workers:
                    k, r = pending.pop(0).result()
                    gcode[k] = r
        for f in pending:
            k, r = f.result()
            gcode[k] = r
    finally:
        if pool is not None:
            pool.shutdown(wait=True, cancel_futures=True)
    gcode = {a: guard_code(r, hints[a]) for a, r in gcode.items()}

    # DEC-27 repeats, then ownership and what earlier stages hold whole
    first_of: dict[bytes, str] = {}
    repeated, unique = [], []
    for g in genomes:
        gu = ids.genome_uid(list(dict.fromkeys(g.uids)))
        if gu in first_of:
            repeated.append((g.acc, gu.hex(), first_of[gu]))
        else:
            first_of[gu] = g.acc
            unique.append(g)
    owner = find_owners({u for g in unique for u in g.uids}, Path(root) if root else None,
                        [(s, Path(d)) for s, d in owners], threads)
    left, kept = [], []
    for g in unique:
        if all(u in owner for u in g.uids):
            by = ",".join(sorted({owner[u] for u in g.uids}))
            left.append((g.sub, g.acc, names.get(g.acc, ""), len(set(g.uids)), g.bp, f"all_contigs_held_by:{by}"))
        else:
            kept.append(g)
    if not kept:
        raise Refused("every genome is held by an earlier stage")

    # DEC-27: genomes sharing a contig take one code
    contigs_by = {g.acc: (b"".join(g.uids), array.array("Q", g.lens)) for g in kept}
    resolved, _guids, conflicts = c92.resolve_within_stage_code_conflicts([g.acc for g in kept], contigs_by, gcode)

    # new bases in order, then the stages
    seen: set[bytes] = set()
    marginal = []
    for g in kept:
        n = 0
        for u, ln in zip(g.uids, g.lens):
            if u not in owner and u not in seen:
                n += ln
            seen.add(u)
        marginal.append(n)
    parts = split_parts(marginal, len(stages), cap_bp)

    report = {"stages": {}, "assemblies": len(files), "repeated": len(repeated), "left_out": len(left),
              "left_out_bp": sum(r[4] for r in left), "kept": len(kept), "total_new_bp": sum(marginal),
              "code_conflicts": conflicts, "subcohorts": dict(Counter(g.sub for g in kept)),
              "r232_status": dict(sorted(Counter(status[g.acc]["r232_status"] for g in kept).items()))}
    earlier_stage: dict[bytes, str] = {}
    out_dir.mkdir(parents=True, exist_ok=True)
    for k, st in enumerate(stages):
        members = [g for g, p in zip(kept, parts) if p == k]
        rep = _write_stage(st, members, out_dir, inputs_base, owner, earlier_stage, resolved, gcode, summ, status,
                           names, object_bytes, source,
                           cohort=(left, repeated) if k == 0 else None)
        report["stages"][st] = rep
        for g in members:
            for u in g.uids:
                earlier_stage.setdefault(u, st)
    (out_dir / f"report_{'_'.join(stages)}.json").write_text(json.dumps(report, indent=1, sort_keys=True) + "\n")
    return report


def _write_stage(st, members, out_dir, inputs_base, owner, earlier_stage, resolved, gcode, summ, status, names,
                 object_bytes, source, cohort) -> dict:
    tmp = out_dir / f".{st}.partial"
    tmp.mkdir(parents=True)
    try:
        objs = _Objects(tmp, f"{st.lower()}_genomes", object_bytes)
        listing = make_inputs.Listing()
        gj, recs, shared, codes, stat = [], [], [], [], []
        written: set[bytes] = set()
        lens: dict[bytes, int] = {}
        held_c: Counter = Counter()
        held_b: Counter = Counter()
        ordinal = 0
        for g in members:
            summary = summ.get(g.acc, {})
            st_row = status[g.acc]
            quality = assembly_quality(summary.get("assembly_level", ""), summary.get("excluded_from_refseq", ""),
                                       st_row["completeness"], st_row["contamination"])
            code = int(resolved[g.acc])
            i = 0
            for rec in _records(g.path):
                u = ids.contig_uid(rec.seq)
                if i >= len(g.uids) or u != g.uids[i]:
                    raise Refused(f"{g.path}: record {i + 1} changed between the two reads")
                if u not in written:
                    written.add(u)
                    objs.write(b"\n".join(fasta.format_record(rec.header, rec.seq, rec.line_width)) + b"\n")
                who = owner.get(u) or earlier_stage.get(u, "")
                if u not in lens:
                    lens[u] = len(rec.seq)
                    if who:
                        held_c[who] += 1
                        held_b[who] += len(rec.seq)
                if who:
                    shared.append((ordinal, g.acc, i, u.hex(), len(rec.seq), who))
                recs.append((ordinal, g.sub, g.acc, names.get(g.acc, ""), i, u.hex(), len(rec.seq), code,
                             _fmt(u in g.circ), who))
                ordinal += 1
                i += 1
            if i != len(g.uids):
                raise Refused(f"{g.path}: {i} records on the second read, {len(g.uids)} on the first")
            e = listing.add(g.uids, code, "prokaryote", quality)
            if e is None:
                raise Refused(f"{g.acc}: a repeat inside stage {st} (repeats are removed before the cut)")
            e["circular"] = sorted(u.hex() for u in set(g.uids) & g.circ)
            gj.append(e)
            r = gcode[g.acc]
            codes.append((g.acc, g.sub, summary.get("organism_name", ""), g.bp, len(g.uids), quality,
                          r.get("screened_code", r["genetic_code"]), code, r["reason"], _fmt(r.get("tested_alt")), _fmt(r.get("cd_11")),
                          _fmt(r.get("cd_4")), _fmt(r.get("cd_25"))))
            stat.append((g.acc, names.get(g.acc, ""), g.sub, "prokaryote", quality, g.acc, st_row["r232_status"],
                         _fmt(st_row["in_gtdb_r232"]), _fmt(st_row["is_representative"]),
                         st_row["representative"] or "", st_row["species"] or "", _fmt(st_row["in_globdb_r232"]),
                         st_row["globdb_r232_id"] or "", st_row["taxonomy"] or "", _fmt(st_row["completeness"]),
                         _fmt(st_row["contamination"]), len(g.uids), g.bp))
        objs.close()
        (tmp / "genomes.json").write_text(json.dumps(gj))
        base = str(Path(inputs_base) / st)
        objects = [{"path": f"{base}/{n}", "source_name": source["source_name"],
                    "source_release": source["source_release"], "license": source["license"],
                    "redistributable": bool(source["redistributable"]), "retrieved_at": source["retrieved_at"]}
                   for n in objs.names]
        (tmp / "objects.json").write_text(json.dumps(objects, indent=1) + "\n")
        _tsv(tmp / "records.tsv", RECORDS_HEAD, recs)
        _tsv(tmp / "shared_records.tsv", SHARED_HEAD, shared)
        _tsv(tmp / "genetic_codes.tsv", CODES_HEAD, codes)
        _tsv(tmp / "r232_status.tsv", STATUS_HEAD, stat)
        if cohort is not None:
            left, repeated = cohort
            _tsv(tmp / "left_out.tsv", LEFT_HEAD, left)
            _tsv(tmp / "repeated_records.tsv", REPEAT_HEAD, repeated)
        bp = sum(lens.values())
        sum_lines = [f"SUM={sha256(tmp / n)} {n}" for n in ("genomes.json", "objects.json", *objs.names)]
        rep = {"stage": st, "genomes": len(gj), "records": len(recs), "contigs": len(lens), "bp": bp,
               "held_by": dict(sorted(held_c.items())), "held_bp": dict(sorted(held_b.items())),
               "new_contigs": len(lens) - sum(held_c.values()), "new_bp": bp - sum(held_b.values()),
               "circular_contigs": sum(len(e["circular"]) for e in gj),
               "codes": dict(sorted(Counter(e["genetic_code"] for e in gj).items())),
               "assembly_quality": dict(sorted(Counter(e["assembly_quality"] for e in gj).items())),
               "subcohorts": dict(sorted(Counter(g.sub for g in members).items())),
               "r232_status": dict(sorted(Counter(status[g.acc]["r232_status"] for g in members).items())),
               "objects": len(objs.names), "fasta_bytes": objs.fasta_bytes, "sum_lines": sum_lines}
        (tmp / "stage_report.json").write_text(json.dumps(rep, indent=1, sort_keys=True) + "\n")
        files = sorted(p.name for p in tmp.iterdir() if p.is_file() and p.name != "SHA256SUMS")
        (tmp / "SHA256SUMS").write_text("".join(f"{sha256(tmp / n)}  {n}\n" for n in files))
        tmp.rename(out_dir / st)
    except BaseException:
        shutil.rmtree(tmp, ignore_errors=True)
        raise
    return rep


# ---- the conf -------------------------------------------------------------------------------------------------------


def render_conf(stage: str, st: dict, *, note: str, after: str, inputs_base: str = "/tmp/if2453/s2/inputs",
                comment: list[str] | None = None) -> str:
    """The stage's template: its SUM= lines, depth by its new bases (annotated up to 1.5 Gbp, Pfam 38.2), CRISPR,
    AFTER and one EXPECT line per earlier stage that holds its contigs."""
    annotated = st["new_bp"] <= ANNOTATED_MAX_NEW_BP
    lines = [f"# {c}" if c else "#" for c in (comment or [])]
    lines += ["# PRE-BUILD TEMPLATE (promoted to stages/ by the r26.12.2 chain card, with staged files copied into "
              "INPUTS).",
              "# Read by stage_driver.sh through `stage_est.py conf`; every value is from the note below unless said.",
              f"STAGE={stage}", f"NOTE={note}", f"INPUTS={inputs_base}/{stage}", *st["sum_lines"],
              f"# Depth and CRISPR: {st['new_bp']:,} bp new "
              + (f"(<= {ANNOTATED_MAX_NEW_BP:,} bp), so annotated with Pfam 38.2 (DEC-109)" if annotated
                 else f"(> {ANNOTATED_MAX_NEW_BP:,} bp), so called")
              + "; default gene-call mode (codes from the screen), both CRISPR producers.",
              "DEPTH=annotated" if annotated else "DEPTH=called"]
    if annotated:
        lines.append(f"LIBRARY={LIBRARY}")
    lines += ["CRISPR=yes", "# Preliminary r26.12.2 build order (the r26.12.2 chain card fixes the order).",
              f"AFTER={after}"]
    held = st.get("held_by", {})
    if held:
        lines.append(f"# Contigs of {stage} held by earlier stages (exact contig_uid; {sum(held.values()):,} "
                     f"contigs, {sum(st.get('held_bp', {}).values()):,} bp).")
        lines += [f"EXPECT=held_by {s} {n} {note}" for s, n in sorted(held.items())]
    lines.append("# Whole contigs (DEC-60 (1): MAGs and assemblies stay whole). No JUDGE or ACCEPTED line.")
    return "\n".join(lines) + "\n"


# ---- command line ---------------------------------------------------------------------------------------------------


def _pairs(items: list[str], what: str) -> list[tuple[str, Path]]:
    out = []
    for it in items or []:
        k, eq, v = it.partition("=")
        if not eq or not k or not v:
            raise Refused(f"{what} {it!r}: expected NAME=DIR")
        out.append((k, Path(v)))
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="mode", required=True)
    p = sub.add_parser("stage")
    p.add_argument("--input", action="append", required=True, help="SUB=DIR, in order")
    p.add_argument("--stage", action="append", required=True, help="stage names, in order")
    p.add_argument("--out", required=True)
    p.add_argument("--inputs-base", required=True)
    p.add_argument("--r232-index", required=True)
    p.add_argument("--summary", action="append", default=[])
    p.add_argument("--names")
    p.add_argument("--root")
    p.add_argument("--owner", action="append", default=[], help="STAGE=DIR, in build order")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--object-bytes", type=int, default=OBJECT_BYTES)
    p.add_argument("--cap-bp", type=int, default=CAP_BP)
    p.add_argument("--screen-cut", action="store_true", help="the code screen reads at most 500 kb in all")
    p.add_argument("--source-name", required=True)
    p.add_argument("--source-release", required=True)
    p.add_argument("--license", required=True)
    p.add_argument("--redistributable", choices=("yes", "no"), required=True)
    p.add_argument("--retrieved-at", required=True)
    p = sub.add_parser("conf")
    p.add_argument("--report", required=True)
    p.add_argument("--note", required=True)
    p.add_argument("--after", required=True)
    p.add_argument("--inputs-base", default="/tmp/if2453/s2/inputs")
    p.add_argument("--comment", action="append", default=[])
    a = ap.parse_args(argv)
    try:
        if a.mode == "conf":
            st = json.loads(Path(a.report).read_text())
            sys.stdout.write(render_conf(st["stage"], st, note=a.note, after=a.after, inputs_base=a.inputs_base,
                                         comment=a.comment))
            return 0
        rep = stage_cohort(
            inputs=_pairs(a.input, "--input"), stages=a.stage, out_dir=Path(a.out), inputs_base=a.inputs_base,
            root=Path(a.root) if a.root else None, owners=_pairs(a.owner, "--owner"),
            summaries=[Path(s) for s in a.summary], index_dir=Path(a.r232_index),
            names=read_names(Path(a.names) if a.names else None), threads=max(1, a.threads),
            object_bytes=a.object_bytes, cap_bp=a.cap_bp, screen_cut=a.screen_cut,
            source={"source_name": a.source_name, "source_release": a.source_release, "license": a.license,
                    "redistributable": a.redistributable == "yes", "retrieved_at": a.retrieved_at})
    except (Refused, OSError, ValueError, KeyError) as e:
        print(f"refused: {e}", file=sys.stderr)
        return 2
    print(json.dumps(rep, indent=1, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
