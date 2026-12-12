"""Card C-104 (DEC-119, DEC-92, DEC-65, DEC-80 (3), DEC-26, DEC-27): stage the Dryad CC0 bonus sets of
`tower:sources_incoming/DRYAD_BONUS/` for `r26.12.2`.

  - `DRYPHG1` (kind=virus, gv-meta): `PROPHAGE_DB` (Prophage-DB, Dryad doi:10.5061/dryad.3n5tb2rs5: three tarballs of
    one-record VIBRANT `.fna` members) and `NM_SOIL_VIROMES` (CheckV medium and high-quality viruses of New Mexico soil
    viromes and metagenomes, Dryad doi:10.5061/dryad.h1893200p). One genome per distinct contig, code 11 (gv-meta picks
    each contig's table at gene calling), `assembly_quality="vOTU"`.
  - `DRYPRO1` (kind=prokaryote): `KAMCHATKA_THERMAL_MAGS` (doi:10.25338/B8N01R, one `.fna` per MAG) and
    `SHIPWORM_SYMBIONTS` (doi:10.5061/dryad.ksn02v7jd, `Supplementary_data_files.zip`: isolate genomes and MAGs). One
    genome per FASTA file, its code from card C-92's screen (11, 4, 25), its quality from the provider's CheckM table.

DEC-65, record by record (`dtr_policy`): a piece of a host contig (VIBRANT `_fragment_N`, CheckV `provirus`) stays
linear and untrimmed; a record of a public-database genome (Prophage-DB members from GTDB, NCBI RefSeq or SPIRE's
specI representatives, which are INSDC assemblies) is kept as deposited (DEC-65 (2)); a whole metagenome-assembled
record (SPIRE MAGs, the NM soil sets) with an exact non-low-complexity 20..1,000 bp direct terminal repeat has its
trailing copy trimmed and is staged circular (DEC-65 (1), the rule `c67_peony_lr_viromes.apply_dec65_metagenomic`
applied to `V4`), every other one linear and untrimmed.

Each distinct contig is written once (the first record's header) and listed in one genome (DEC-27); exact contig_uid
ownership against earlier stages is card C-92's bounded DuckDB join (`c92._duck_ownership_from_parts`), first owner in
the order given (DEC-26). Every source is CC0-1.0, so `redistributable: true` on every object (DEC-80 (3): one licence
class per stage). Files of 64 MiB and more are placed under `--stor-dir`, smaller ones beside the metadata (AGENTS
§7.3). Output is deterministic: inputs are sorted, gzip has mtime 0 and no name.

    c104_dryad_bonus_inputs.py stage-dryphg1 --prophage-tar T ... --nm-soil-dir D --meta-dir M [--stor-dir S]
        --final-dir F [--root R --root-stages ...] [--owner-inputs NAME=DIR ...] [--owner-inputs-tsv TSV]
        --work-dir W --retrieved ISO [--threads N] [--memory-limit 8GB]
    c104_dryad_bonus_inputs.py stage-drypro1 --kamchatka-dir D --shipworm-zip Z --meta-dir M [--stor-dir S] ...
"""
from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import re
import shutil
import sys
import tarfile
import zipfile
from collections import Counter
from collections.abc import Callable, Iterable, Iterator
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # the staging modules beside this script

import c48c_virus_inputs as v2  # noqa: E402
import c67_peony_lr_viromes as c67  # noqa: E402
import make_inputs  # noqa: E402
from biobox import fasta, ids  # noqa: E402

csv.field_size_limit(1 << 30)
Refused = make_inputs.Refused

STOR_MIN_BYTES = 64 * 1024 * 1024  # AGENTS §7.3: nothing under 64 MiB on /stor (read at call time)
SOURCE_NAME = "dryad_bonus_cc0_r26_12"
LICENSE = "CC0-1.0"
VALID_DNA_RE = c67.VALID_DNA_RE
FASTA_SUFFIXES = (".fna", ".fa", ".fasta", ".fna.gz", ".fa.gz", ".fasta.gz")

STAGE_V = "DRYPHG1"
STAGE_P = "DRYPRO1"
OBJ_PROPHAGE = "dryphg1_prophage_db.fna.gz"
OBJ_NM_SOIL = "dryphg1_nm_soil_viromes.fna.gz"
OBJ_KAMCHATKA = "drypro1_kamchatka_thermal_mags.fna.gz"
OBJ_SHIPWORM = "drypro1_shipworm_symbionts.fna.gz"
RELEASE_PROPHAGE = ("Prophage-DB (Dryad doi:10.5061/dryad.3n5tb2rs5; archaeal_host_prophages.tar.gz, "
                    "bacterial_host_prophages.tar.gz, unknown_host_prophages.tar.gz)")
RELEASE_NM_SOIL = ("New Mexico soil viromes and metagenomes, CheckV medium and high-quality viruses "
                   "(Dryad doi:10.5061/dryad.h1893200p)")
RELEASE_KAMCHATKA = "Kamchatka thermal spring MAGs (Dryad doi:10.25338/B8N01R)"
RELEASE_SHIPWORM = ("Shipworm symbiont isolate genomes and MAGs, Supplementary_data_files.zip "
                    "(Dryad doi:10.5061/dryad.ksn02v7jd)")

# VIBRANT names an excised prophage `<scaffold>_fragment_<n>`; CheckV marks a trimmed provirus `provirus`.
PARTIAL_RE = re.compile(r"(?i)(?:_fragment_\d+\b|(?:^|[\s|;_=-])(?:provirus|fragment|partial)(?:$|[\s|;_=-]))")
CLOSED_RE = re.compile(r"(?i)closed|rotated")
SHIPWORM_MAG_RE = re.compile(r"(?i)(?:^|[_.-])bins?(?:[_.-]|$)|^(?:LP|TB)-(?:RF|FL)-")

RECORD_HEAD_V = ["ordinal", "source", "member", "origin", "accession", "contig_uid", "length", "dtr_class", "circular",
                 "source_contig_uid", "source_length", "trimmed_bases"]
RECORD_HEAD_P = ["source", "genome_id", "member", "accession", "contig_uid", "length", "genetic_code"]
TRIM_HEAD = ["source", "member", "accession", "source_contig_uid", "contig_uid", "source_length", "repeat_length",
             "bases_removed", "length"]
LEFT_HEAD = ["source", "member", "accession", "length", "reason"]
META_HEAD_P = ["stage", "source", "genome_id", "category", "genome_uid", "n_contigs", "bases", "genetic_code",
               "code_reason", "assembly_quality", "completeness", "contamination", "taxonomy"]
STATUS_HEAD = ["genome_id", "source", "kind", "assembly_quality", "accession", "r232_status"]


# ---- small helpers --------------------------------------------------------------------------------------------------

def _is_fasta_name(name: str) -> bool:
    return name.lower().endswith(FASTA_SUFFIXES)


def _stem(name: str) -> str:
    base = name.rsplit("/", 1)[-1]
    for suf in sorted(FASTA_SUFFIXES, key=len, reverse=True):
        if base.lower().endswith(suf):
            return base[: -len(suf)]
    return base


def _sha256(path: Path) -> str:
    return ids.sha256_file(path).hex()


def _gz_writer(raw):
    return gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=6, mtime=0)


def _write_gz_tsv(path: Path, head: list[str], rows: Iterable[Iterable]) -> None:
    with open(path, "wb") as raw, _gz_writer(raw) as gz:
        text = io.TextIOWrapper(gz, encoding="utf-8", newline="")
        w = csv.writer(text, delimiter="\t", lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)
        text.flush()
        text.detach()


def _place(tmp: Path, name: str, meta_dir: Path, stor_dir: Path | None) -> Path:
    """Move a finished file to `stor_dir` when it is of STOR_MIN_BYTES or more (and a stor_dir is given), else beside
    the metadata. Refuses to replace a file."""
    dest_dir = stor_dir if (stor_dir is not None and tmp.stat().st_size >= STOR_MIN_BYTES) else meta_dir
    dest_dir.mkdir(parents=True, exist_ok=True)
    dest = dest_dir / name
    if dest.exists() and dest.resolve() != tmp.resolve():
        raise Refused(f"{dest} exists; not replaced")
    if dest_dir == tmp.parent:
        tmp.rename(dest)
    else:
        shutil.move(str(tmp), str(dest))
    return dest


def parse_owner_inputs(items: list[str], tsv: str | None) -> dict[str, Path]:
    """NAME=DIR items, after the NAME<TAB>DIR lines of `tsv` (`#` comments), in the order given."""
    out: dict[str, Path] = {}
    if tsv:
        for ln in Path(tsv).read_text(encoding="utf-8").splitlines():
            if not ln.strip() or ln.startswith("#"):
                continue
            k, v = ln.split("\t", 1)
            out[k.strip()] = Path(v.strip())
    for item in items:
        if "=" not in item:
            raise Refused(f"--owner-inputs expects NAME=DIR, got {item!r}")
        k, v = item.split("=", 1)
        out[k] = Path(v)
    return out


def _owners(uid_len: dict[bytes, int], *, root: Path | None, root_stages: list[str], owner_inputs: dict[str, Path],
            work_dir: Path, threads: int, memory_limit: str) -> dict:
    """Card C-92's bounded DuckDB join of this stage's contig uids against the earlier stages (first owner wins)."""
    import c92_ext2_phg2_inputs as c92  # noqa: PLC0415 (heavy imports; only where ownership is computed)

    work_dir.mkdir(parents=True, exist_ok=True)
    pw = c92._UidPartWriter(work_dir / "uids")
    for cu in sorted(uid_len):
        pw.add(cu, uid_len[cu])
    pw.flush()
    own = c92._duck_ownership_from_parts(pw.parts, root, list(root_stages), dict(owner_inputs), {}, work_dir,
                                         threads, memory_limit)
    return own


# ---- DRYPHG1 --------------------------------------------------------------------------------------------------------

def prophage_origin(member: str) -> str:
    """Where a Prophage-DB member's host genome came from, by the member's file name."""
    base = member.rsplit("/", 1)[-1]
    if base.startswith("SPIRE_spire_mag_"):
        return "spire_mag"
    if base.startswith("SPIRE_specI_"):
        return "spire_speci"
    if base.startswith("GTDB_"):
        return "gtdb"
    if base.startswith("NCBI_"):
        return "ncbi"
    return "unknown"


def is_metagenomic_origin(origin: str) -> bool:
    """Only metagenome-assembled records fall under DEC-65 (1); public-database and unknown origins are kept as
    deposited."""
    return origin in ("spire_mag", "nm_soil")


def dtr_policy(header: str, seq: bytes, *, metagenomic: bool) -> tuple[bytes, int, str, bool]:
    """(staged sequence, bases trimmed, class, circular) for one viral record under DEC-65 (see the module text)."""
    if PARTIAL_RE.search(header or ""):
        return seq, 0, "partial_kept_linear", False
    if not metagenomic:
        return seq, 0, "public_db_as_deposited", False
    return c67.apply_dec65_metagenomic(seq)


def _iter_prophage(tars: list[Path], skipped: list[tuple]) -> Iterator[tuple[str, str, str, fasta.Record]]:
    for tp in sorted(tars, key=lambda p: Path(p).name):
        with tarfile.open(tp, "r:gz") as tf:
            for m in tf:
                if not m.isfile():
                    continue
                if not _is_fasta_name(m.name):
                    skipped.append((Path(tp).name, m.name, "not_sequence"))
                    continue
                fh = tf.extractfile(m)
                if fh is None:
                    skipped.append((Path(tp).name, m.name, "unreadable"))
                    continue
                for r in v2.iter_fasta_stream(fh):
                    yield Path(tp).name, m.name, prophage_origin(m.name), r


def _iter_nm_soil(d: Path, skipped: list[tuple]) -> Iterator[tuple[str, str, str, fasta.Record]]:
    for f in sorted(Path(d).iterdir(), key=lambda p: p.name):
        if not f.is_file():
            continue
        if not _is_fasta_name(f.name):
            skipped.append(("NM_SOIL_VIROMES", f.name, "not_sequence"))
            continue
        with c67._open_bin(f) as fh:
            for r in v2.iter_fasta_stream(fh):
                yield "NM_SOIL_VIROMES", f.name, "nm_soil", r


def stage_dryphg1(*, prophage_tars: list[Path], nm_soil_dir: Path, meta_dir: Path, stor_dir: Path | None,
                  final_dir: Path, root: Path | None, root_stages: Iterable[str], owner_inputs: dict[str, Path],
                  work_dir: Path, threads: int, memory_limit: str, retrieved: str) -> dict:
    meta_dir = Path(meta_dir)
    meta_dir.mkdir(parents=True, exist_ok=True)
    root_stages = list(root_stages) if root is not None else []
    skipped: list[tuple] = []
    left: list[tuple] = []
    trims: list[tuple] = []
    recs: list[tuple] = []  # (source, member, origin, acc, cu, len, cls, circ, src_cu, src_len, k)
    dtr_classes: Counter[str] = Counter()
    uid_len: dict[bytes, int] = {}
    obj_contigs: Counter[str] = Counter()
    obj_bases: Counter[str] = Counter()
    read = refused = 0
    objects = [
        (OBJ_PROPHAGE, RELEASE_PROPHAGE, lambda: _iter_prophage([Path(p) for p in prophage_tars], skipped), True),
        (OBJ_NM_SOIL, RELEASE_NM_SOIL, lambda: _iter_nm_soil(Path(nm_soil_dir), skipped), False),
    ]
    placed: dict[str, Path] = {}
    for obj_name, _release, it, prefix_member in objects:
        tmp = meta_dir / f".{obj_name}.tmp"
        with open(tmp, "wb") as raw, _gz_writer(raw) as gz:
            for source, member, origin, r in it():
                read += 1
                acc = r.accession
                if not r.seq or not VALID_DNA_RE.match(r.seq):
                    refused += 1
                    left.append((source, member, acc, len(r.seq), "not_dna_or_empty"))
                    continue
                src_len = len(r.seq)
                src_cu = ids.contig_uid(r.seq)
                seq, k, cls, circ = dtr_policy(r.header, r.seq, metagenomic=is_metagenomic_origin(origin))
                dtr_classes[cls] += 1
                cu = ids.contig_uid(seq) if k else src_cu
                if k:
                    trims.append((source, member, acc, src_cu.hex(), cu.hex(), src_len, k, k, len(seq)))
                if cu not in uid_len:
                    uid_len[cu] = len(seq)
                    hdr = f"{_stem(member)}|{r.header}" if prefix_member else r.header
                    gz.write(b"\n".join(fasta.format_record(hdr, seq, r.line_width or 70)) + b"\n")
                    obj_contigs[obj_name] += 1
                    obj_bases[obj_name] += len(seq)
                recs.append((source, member, origin, acc, cu, len(seq), cls, circ, src_cu, src_len, k))
        placed[obj_name] = _place(tmp, obj_name, meta_dir, stor_dir)
    if not recs:
        raise Refused("no valid DNA record for DRYPHG1")

    own = _owners(uid_len, root=root, root_stages=root_stages, owner_inputs=owner_inputs, work_dir=Path(work_dir),
                  threads=threads, memory_limit=memory_limit)
    owners: dict[bytes, str] = own["owners"]

    listing = make_inputs.Listing()
    genomes: list[dict] = []
    rec_rows: list[tuple] = []
    repeated: list[tuple] = []
    shared: list[tuple] = []
    first_of: dict[bytes, str] = {}
    by_source: Counter[str] = Counter()
    for n, (source, member, origin, acc, cu, ln, cls, circ, src_cu, src_len, k) in enumerate(recs):
        rec_rows.append((n, source, member, origin, acc, cu.hex(), ln, cls, str(circ).lower(), src_cu.hex(), src_len,
                         k))
        g = listing.add([cu], 11, "virus", "vOTU")
        guid = ids.genome_uid([cu])
        if g is None:
            repeated.append((n, member, acc, guid.hex(), first_of[guid]))
            continue
        first_of[guid] = f"{member}|{acc}"
        g["circular"] = [cu.hex()] if circ else []
        genomes.append(g)
        by_source[source] += 1
        if cu in owners:
            shared.append((n, member, acc, cu.hex(), owners[cu]))

    tmp_rec = meta_dir / ".records.tsv.tmp"
    make_inputs._write_tsv(tmp_rec, RECORD_HEAD_V, rec_rows)
    records_path = _place(tmp_rec, "records.tsv", meta_dir, stor_dir)
    make_inputs._write_tsv(meta_dir / "trims.tsv", TRIM_HEAD, sorted(trims))
    make_inputs._write_tsv(meta_dir / "repeated_records.tsv",
                           ["ordinal", "member", "accession", "genome_uid", "first_genome"], repeated)
    make_inputs._write_tsv(meta_dir / "shared_records.tsv",
                           ["ordinal", "member", "accession", "contig_uid", "owner_stage"], shared)
    make_inputs._write_tsv(meta_dir / "skipped_members.tsv", ["source", "member", "reason"], skipped)
    _write_gz_tsv(meta_dir / f"{STAGE_V}_left_for_later.tsv.gz", LEFT_HEAD, left)
    (meta_dir / "genomes.json").write_text(json.dumps(genomes))
    base = {"source_name": SOURCE_NAME, "license": LICENSE, "redistributable": True, "retrieved_at": retrieved}
    releases = {o[0]: o[1] for o in objects}
    final_objs = [{"path": str(Path(final_dir) / name), **base, "source_release": releases[name]}
                  for name, _r, _i, _p in objects]
    staging_objs = [{"path": str(placed[name]), **base, "source_release": releases[name]}
                    for name, _r, _i, _p in objects]
    (meta_dir / "objects.json").write_text(json.dumps(final_objs, indent=1))
    (meta_dir / "objects_staging.json").write_text(json.dumps(staging_objs, indent=1))

    held_c = dict(sorted(own["held_by"].items()))
    held_b = dict(sorted(own["held_bases"].items()))
    report = {
        "stage": STAGE_V,
        "records_read": read,
        "records_refused": refused,
        "records_valid": len(recs),
        "skipped_members": len(skipped),
        "dtr_classes": dict(sorted(dtr_classes.items())),
        "dtr_classes_by_origin": dict(sorted(Counter(f"{r[2]}:{r[6]}" for r in recs).items())),
        "trims": len(trims),
        "trimmed_bases": sum(t[7] for t in trims),
        "genomes": len(genomes),
        "genomes_by_source": dict(sorted(by_source.items())),
        "contigs": len(uid_len),
        "contig_bases": sum(uid_len.values()),
        "circular_genomes": sum(1 for g in genomes if g["circular"]),
        "repeated_genomes": len(repeated),
        "contig_length_min": min(uid_len.values()),
        "contig_length_max": max(uid_len.values()),
        "object_contigs": dict(obj_contigs),
        "object_bases": dict(obj_bases),
        "owner_contigs": held_c,
        "owner_bases": held_b,
        "held_contigs": sum(held_c.values()),
        "held_bases": sum(held_b.values()),
        "new_contigs": len(uid_len) - sum(held_c.values()),
        "new_bases": sum(uid_len.values()) - sum(held_b.values()),
        "owner_stages_compared": [*root_stages, *owner_inputs],
        "object_paths": {k: str(v) for k, v in placed.items()},
        "object_bytes": {k: v.stat().st_size for k, v in placed.items()},
        "object_sha256": {k: _sha256(v) for k, v in placed.items()},
        "records_tsv_path": str(records_path),
        "records_tsv_sha256": _sha256(records_path),
        "genomes_json_sha256": _sha256(meta_dir / "genomes.json"),
        "objects_json_sha256": _sha256(meta_dir / "objects.json"),
        **listing.report(),
    }
    (meta_dir / "stage_report.json").write_text(json.dumps(report, indent=1, sort_keys=True) + "\n")
    return report


# ---- DRYPRO1 --------------------------------------------------------------------------------------------------------

def read_kamchatka_meta(csv_path: Path) -> dict[str, dict]:
    """MAG_ID -> taxonomy (Domain..Species, `-` and empty left out), CheckM completeness and contamination and the
    authors' quality tier, from `README_Kamchatka_MAG_Taxonomy_Supp_Table.csv` (its lines end in CR alone)."""
    out: dict[str, dict] = {}
    with open(csv_path, newline="", encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            mid = (r.get("MAG_ID") or "").strip()
            if not mid:
                continue
            ranks = [(r.get(c) or "").strip() for c in ("Domain", "Phylum", "Class", "Order", "Family", "Genus",
                                                         "Species")]
            out[mid] = {
                "taxonomy": ";".join(x for x in ranks if x and x != "-"),
                "completeness": (r.get("CheckM_Perecent_Complete") or "").strip(),
                "contamination": (r.get("CheckM_Percent_Contamination") or "").strip(),
                "quality_tier": (r.get("MAG_Quality") or "").strip(),
                "name": (r.get("NCBI_Taxonomy") or "").strip(),
            }
    return out


def read_shipworm_checkm(zip_path: Path) -> dict[str, dict]:
    """Bin Id -> CheckM completeness, contamination and marker lineage, from `CheckM_isolates_results.xlsx` in the
    zip (it lists every FASTA of `Isolates_and_MAGs_fasta/`, isolates and MAGs alike)."""
    import c81_gwv1_sag3_wet1 as c81  # noqa: PLC0415

    with zipfile.ZipFile(zip_path) as zf:
        names = [n for n in zf.namelist() if n.rsplit("/", 1)[-1] == "CheckM_isolates_results.xlsx"]
        if not names:
            raise Refused(f"{zip_path}: no CheckM_isolates_results.xlsx")
        sheets = c81.read_xlsx(io.BytesIO(zf.read(names[0])))
    rows = next(iter(sheets.values()))
    head = [c.strip() for c in rows[0]]
    i_id, i_lin = head.index("Bin Id"), head.index("Marker lineage")
    i_comp, i_cont = head.index("Completeness"), head.index("Contamination")
    out: dict[str, dict] = {}
    for r in rows[1:]:
        bid = r[i_id].strip() if i_id < len(r) else ""
        if bid:
            out[bid] = {"completeness": r[i_comp].strip(), "contamination": r[i_cont].strip(),
                        "marker_lineage": r[i_lin].strip()}
    return out


def is_shipworm_mag(stem: str) -> bool:
    """The shipworm set's MAGs are its `*bin*` files and the `LP-RF-`/`TB-RF-`/`TB-FL-` sample bins; the rest are
    isolate genomes."""
    return bool(SHIPWORM_MAG_RE.search(stem))


def prokaryote_quality(stem: str, n_records: int, completeness: str, contamination: str, *, is_mag: bool) -> str:
    """A MAG by its CheckM figures (card C-92's rule: >= 90 / <= 5 mag_hq, >= 50 / <= 10 mag_mq, else scaffold; no
    figures mag_mq); an isolate `complete` when it is one record named closed or rotated, else `contig`."""
    if is_mag:
        import c92_ext2_phg2_inputs as c92  # noqa: PLC0415

        return c92._quality_from_meta(completeness, contamination, "")
    if n_records == 1 and CLOSED_RE.search(stem):
        return "complete"
    return "contig"


def _default_code_fn(seqs: list[bytes], taxonomy: str) -> dict:
    import c92_ext2_phg2_inputs as c92  # noqa: PLC0415

    return c92.screen_prokaryote_code(seqs, taxonomy)


def _iter_kamchatka(d: Path, skipped: list[tuple]) -> Iterator[tuple[str, str, list[fasta.Record]]]:
    for f in sorted(Path(d).iterdir(), key=lambda p: p.name):
        if not f.is_file():
            continue
        if not _is_fasta_name(f.name):
            skipped.append(("KAMCHATKA_THERMAL_MAGS", f.name, "not_sequence"))
            continue
        with c67._open_bin(f) as fh:
            yield _stem(f.name), f.name, list(v2.iter_fasta_stream(fh))


def _iter_shipworm(z: Path, skipped: list[tuple]) -> Iterator[tuple[str, str, list[fasta.Record]]]:
    with zipfile.ZipFile(z) as zf:
        for n in sorted(zf.namelist()):
            if n.endswith("/"):
                continue
            if not _is_fasta_name(n):
                skipped.append(("SHIPWORM_SYMBIONTS", n, "not_sequence"))
                continue
            with zf.open(n) as raw:
                fh = gzip.GzipFile(fileobj=raw) if n.lower().endswith(".gz") else raw
                yield _stem(n), n, list(v2.iter_fasta_stream(fh))


def stage_drypro1(*, kamchatka_dir: Path, shipworm_zip: Path, kamchatka_meta: dict[str, dict],
                  shipworm_checkm: dict[str, dict], meta_dir: Path, stor_dir: Path | None, final_dir: Path,
                  root: Path | None, root_stages: Iterable[str], owner_inputs: dict[str, Path], work_dir: Path,
                  threads: int, memory_limit: str, retrieved: str,
                  code_fn: Callable[[list[bytes], str], dict] | None = None) -> dict:
    meta_dir = Path(meta_dir)
    meta_dir.mkdir(parents=True, exist_ok=True)
    root_stages = list(root_stages) if root is not None else []
    code_fn = code_fn or _default_code_fn
    skipped: list[tuple] = []
    left: list[tuple] = []
    rec_rows: list[tuple] = []
    meta_rows: list[tuple] = []
    status_rows: list[tuple] = []
    repeated: list[tuple] = []
    genomes: list[dict] = []
    uid_len: dict[bytes, int] = {}
    uid_code: dict[bytes, int] = {}
    listing = make_inputs.Listing()
    by_source: Counter[str] = Counter()
    by_code: Counter[str] = Counter()
    by_quality: Counter[str] = Counter()
    code_reasons: Counter[str] = Counter()
    conflicts = 0
    read = refused = 0
    sources = [
        ("kamchatka_thermal_mags", OBJ_KAMCHATKA, RELEASE_KAMCHATKA,
         lambda: _iter_kamchatka(Path(kamchatka_dir), skipped)),
        ("shipworm_symbionts", OBJ_SHIPWORM, RELEASE_SHIPWORM, lambda: _iter_shipworm(Path(shipworm_zip), skipped)),
    ]
    placed: dict[str, Path] = {}
    for source, obj_name, _release, it in sources:
        tmp = meta_dir / f".{obj_name}.tmp"
        with open(tmp, "wb") as raw, _gz_writer(raw) as gz:
            for gid, member, recs in it():
                valid = []
                for r in recs:
                    read += 1
                    if not r.seq or not VALID_DNA_RE.match(r.seq):
                        refused += 1
                        left.append((source, member, r.accession, len(r.seq), "not_dna_or_empty"))
                        continue
                    valid.append(r)
                if not valid:
                    left.append((source, member, "*", 0, "no_valid_record"))
                    continue
                if source == "kamchatka_thermal_mags":
                    km = kamchatka_meta.get(gid, {})
                    category, tax = "mag", km.get("taxonomy", "")
                    comp, cont = km.get("completeness", ""), km.get("contamination", "")
                    is_mag = True
                else:
                    cm = shipworm_checkm.get(gid, {})
                    is_mag = is_shipworm_mag(gid)
                    category, tax = ("mag" if is_mag else "isolate"), cm.get("marker_lineage", "")
                    comp, cont = cm.get("completeness", ""), cm.get("contamination", "")
                res = code_fn([r.seq for r in valid], tax)
                code = int(res["genetic_code"])
                quality = prokaryote_quality(gid, len(valid), comp, cont, is_mag=is_mag)
                cus: list[bytes] = []
                bases = 0
                for r in valid:
                    cu = ids.contig_uid(r.seq)
                    if cu in uid_code and uid_code[cu] != code:
                        conflicts += 1
                        repeated.append((gid, r.accession, cu.hex(), f"code_conflict_{uid_code[cu]}_vs_{code}"))
                        continue
                    if cu not in uid_len:
                        uid_len[cu] = len(r.seq)
                        uid_code[cu] = code
                        gz.write(b"\n".join(fasta.format_record(f"{gid}|{r.header}", r.seq, r.line_width or 70))
                                 + b"\n")
                    elif cu in cus:
                        repeated.append((gid, r.accession, cu.hex(), "repeated_in_genome"))
                    cus.append(cu)
                    bases += len(r.seq)
                    rec_rows.append((source, gid, member, r.accession, cu.hex(), len(r.seq), code))
                if not cus:
                    left.append((source, member, "*", 0, "no_contig_after_code_conflicts"))
                    continue
                g = listing.add(cus, code, "prokaryote", quality)
                guid = ids.genome_uid(list(dict.fromkeys(cus)))
                if g is None:
                    repeated.append((gid, "*", guid.hex(), "repeated_genome"))
                    continue
                genomes.append(g)
                by_source[source] += 1
                by_code[str(code)] += 1
                by_quality[quality] += 1
                code_reasons[str(res.get("reason", ""))] += 1
                meta_rows.append((STAGE_P, source, gid, category, guid.hex(), len(g["contig_uids"]), bases, code,
                                  res.get("reason", ""), quality, comp, cont, tax))
                status_rows.append((gid, source, "prokaryote", quality, "", "not_visible_to_accession_test"))
        placed[obj_name] = _place(tmp, obj_name, meta_dir, stor_dir)
    if not genomes:
        raise Refused("no genome staged for DRYPRO1")

    own = _owners(uid_len, root=root, root_stages=root_stages, owner_inputs=owner_inputs, work_dir=Path(work_dir),
                  threads=threads, memory_limit=memory_limit)
    shared = sorted((cu.hex(), st, uid_len[cu]) for cu, st in own["owners"].items())

    tmp_rec = meta_dir / ".records.tsv.tmp"
    make_inputs._write_tsv(tmp_rec, RECORD_HEAD_P, rec_rows)
    records_path = _place(tmp_rec, "records.tsv", meta_dir, stor_dir)
    make_inputs._write_tsv(meta_dir / "drypro1_metadata.tsv", META_HEAD_P, meta_rows)
    make_inputs._write_tsv(meta_dir / "r232_status.tsv", STATUS_HEAD, status_rows)
    make_inputs._write_tsv(meta_dir / "repeated_records.tsv", ["genome_id", "accession", "uid", "reason"], repeated)
    make_inputs._write_tsv(meta_dir / "shared_records.tsv", ["contig_uid", "owner_stage", "length"], shared)
    make_inputs._write_tsv(meta_dir / "skipped_members.tsv", ["source", "member", "reason"], skipped)
    _write_gz_tsv(meta_dir / f"{STAGE_P}_left_for_later.tsv.gz", LEFT_HEAD, left)
    (meta_dir / "genomes.json").write_text(json.dumps(genomes))
    base = {"source_name": SOURCE_NAME, "license": LICENSE, "redistributable": True, "retrieved_at": retrieved}
    releases = {s[1]: s[2] for s in sources}
    names = [s[1] for s in sources]
    (meta_dir / "objects.json").write_text(json.dumps(
        [{"path": str(Path(final_dir) / n), **base, "source_release": releases[n]} for n in names], indent=1))
    (meta_dir / "objects_staging.json").write_text(json.dumps(
        [{"path": str(placed[n]), **base, "source_release": releases[n]} for n in names], indent=1))

    held_c = dict(sorted(own["held_by"].items()))
    held_b = dict(sorted(own["held_bases"].items()))
    report = {
        "stage": STAGE_P,
        "records_read": read,
        "records_refused": refused,
        "skipped_members": [s[1] for s in skipped if s[0] == "SHIPWORM_SYMBIONTS"],
        "skipped_other": [s[1] for s in skipped if s[0] != "SHIPWORM_SYMBIONTS"],
        "genomes": len(genomes),
        "genomes_by_source": dict(sorted(by_source.items())),
        "genomes_by_code": dict(sorted(by_code.items())),
        "genomes_by_quality": dict(sorted(by_quality.items())),
        "code_reasons": dict(sorted(code_reasons.items())),
        "code_conflict_contigs_dropped": conflicts,
        "contigs": len(uid_len),
        "contig_bases": sum(uid_len.values()),
        "owner_contigs": held_c,
        "owner_bases": held_b,
        "held_contigs": sum(held_c.values()),
        "held_bases": sum(held_b.values()),
        "new_contigs": len(uid_len) - sum(held_c.values()),
        "new_bases": sum(uid_len.values()) - sum(held_b.values()),
        "owner_stages_compared": [*root_stages, *owner_inputs],
        "object_paths": {k: str(v) for k, v in placed.items()},
        "object_bytes": {k: v.stat().st_size for k, v in placed.items()},
        "object_sha256": {k: _sha256(v) for k, v in placed.items()},
        "records_tsv_path": str(records_path),
        "records_tsv_sha256": _sha256(records_path),
        "genomes_json_sha256": _sha256(meta_dir / "genomes.json"),
        "objects_json_sha256": _sha256(meta_dir / "objects.json"),
        **listing.report(),
    }
    (meta_dir / "stage_report.json").write_text(json.dumps(report, indent=1, sort_keys=True) + "\n")
    return report


# ---- command line ---------------------------------------------------------------------------------------------------

def _common(p: argparse.ArgumentParser) -> None:
    p.add_argument("--meta-dir", required=True)
    p.add_argument("--stor-dir", default="")
    p.add_argument("--final-dir", required=True)
    p.add_argument("--root", default="")
    p.add_argument("--root-stages", default="")
    p.add_argument("--owner-inputs", action="append", default=[])
    p.add_argument("--owner-inputs-tsv", default="")
    p.add_argument("--work-dir", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--memory-limit", default="8GB")
    p.add_argument("--retrieved", required=True)


def _common_kwargs(a) -> dict:
    return {
        "meta_dir": Path(a.meta_dir), "stor_dir": Path(a.stor_dir) if a.stor_dir else None,
        "final_dir": Path(a.final_dir), "root": Path(a.root) if a.root else None,
        "root_stages": [s for s in a.root_stages.split(",") if s],
        "owner_inputs": parse_owner_inputs(a.owner_inputs, a.owner_inputs_tsv or None),
        "work_dir": Path(a.work_dir), "threads": a.threads, "memory_limit": a.memory_limit, "retrieved": a.retrieved,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Card C-104: stage DRYPHG1 and DRYPRO1 from the Dryad CC0 bonus sets")
    sub = ap.add_subparsers(dest="cmd", required=True)
    pv = sub.add_parser("stage-dryphg1")
    pv.add_argument("--prophage-tar", action="append", required=True)
    pv.add_argument("--nm-soil-dir", required=True)
    _common(pv)
    pp = sub.add_parser("stage-drypro1")
    pp.add_argument("--kamchatka-dir", required=True)
    pp.add_argument("--kamchatka-meta-csv", required=True)
    pp.add_argument("--shipworm-zip", required=True)
    _common(pp)
    a = ap.parse_args(argv)
    try:
        if a.cmd == "stage-dryphg1":
            rep = stage_dryphg1(prophage_tars=[Path(p) for p in a.prophage_tar], nm_soil_dir=Path(a.nm_soil_dir),
                                **_common_kwargs(a))
        else:
            rep = stage_drypro1(kamchatka_dir=Path(a.kamchatka_dir), shipworm_zip=Path(a.shipworm_zip),
                                kamchatka_meta=read_kamchatka_meta(Path(a.kamchatka_meta_csv)),
                                shipworm_checkm=read_shipworm_checkm(Path(a.shipworm_zip)), **_common_kwargs(a))
    except Refused as e:
        print(f"REFUSED: {e}", file=sys.stderr)
        return 2
    print(json.dumps(rep, indent=1, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
