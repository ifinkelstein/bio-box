"""Card C-100 (DEC-106 (3), DEC-119 (3), DEC-120, DEC-71 (1), DEC-60 (1), DEC-80 (3), DEC-26, DEC-27): stage the
`JGI_LR532` long-read metagenome assemblies (`jgi_portal_authenticated_r26_12`, 172 JGI Data Portal zips) as
`JLR1A`, `JLR1B`, ..., each of at most 40 Gbp new.

Every contig of >= 5 kb is a one-contig `kind=prokaryote` genome, linear, `assembly_quality=contig`; gene calls run
with `GENECALL_MODE=gv-meta` (DEC-71 (1), as `SPX1`, `LR1`, `JGIEXTM1`), so every gene's code (11, 4 or 15) is
pyrodigal-gv's. The genome's own `genetic_code` (read by the ORF search) is screened on contigs of `--min-bp` and more:
a code-11 single-mode training that codes densely passes as 11; any other is screened by card C-92's gv-meta screen
(`screen_viral_codes`: the dominant table of 11, 4 and 15, and code 25 by its TGA log-likelihood ratio). Shorter
contigs keep 11. The set is `redistributable: false` (JGI Data Utilization Policy; one source, DEC-80 (3)).

Each zip holds a `Download_*_File_Manifest.csv`, sometimes a `Download_*_Publications.csv`, and one FASTA member,
whose md5 is checked against the manifest while it is read. A contig in two assemblies is written once, in the first
(DEC-27); one an earlier stage holds is staged and counted held (DEC-26, card C-92's bounded DuckDB join; the root's
`contig_index` and the staged stages' `genomes.json`, never every contig in memory). Assemblies are taken whole, in
the order long-read (named so, or a long-read platform in card C-56's batch), technology unstated, short-read (named
Illumina), then by IMG OID, and cut into stages at assembly boundaries when the next would pass `--max-new-bp` new
bases. Records are written `>OID:record` into objects of at most `--part-fasta-bytes` of FASTA (B-82's 2^28 target),
so each staged set is its own B-82 split set.

Subcommands (run in order; each step's output is the next one's input):
    verify  SRC                         SHA256SUMS of the copied directory, every file
    census  SRC WORK [--batch-tsv TSV] [--dups-tsv TSV] [--workers N] [--min-len 5000]
            reads each assembly once: counts, >= min-len records to WORK/records/<oid>.rec, WORK/census.json
    screen  WORK [--workers N] [--min-bp 100000] [--max-bp 100000]
            the genetic-code screen of the records of --min-bp and more (their first --max-bp bases): WORK/screen.tsv
    stage   WORK OUT_ROOT [--prefix JLR1] [--max-new-bp 40000000000] [--inputs-root DIR] [--part-fasta-bytes N]
            [--root ROOT --root-stages A,B,..] [--owner NAME=DIR ...] [--later NAME=DIR ...] [--threads N]
            [--memory-limit 8GB] [--workers N] [--leave-out OID=REASON ...] [--no-tech-break]
            OUT_ROOT/<PREFIX>A, ... (each written as <stage>.tmp and renamed when all are written); the long-read
            assemblies end a stage of their own unless --no-tech-break; a --leave-out assembly (one that is not an
            assembly, such as corrected reads) is recorded in left_out.tsv, not staged
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import multiprocessing
import os
import re
import shutil
import sys
import time
import zipfile
from collections import Counter, deque
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import make_inputs  # noqa: E402
from biobox import ids  # noqa: E402

Refused = make_inputs.Refused

MIN_LEN = 5_000  # DEC-60 (1): unbinned metagenome contigs of 5 kb and more
MAX_NEW_BP = 40_000_000_000  # B-82, DEC-119 (2): a stage of at most about 40 Gbp new
PART_FASTA_BYTES = 1 << 28  # B-82 Part 1's --target-bytes
SCREEN_MIN_BP = 100_000  # genecall.SINGLE_MODE_MIN_BP: below it a code screen has too few genes (LR4WWC's rule)
SCREEN_MAX_BP = 100_000
GZIP_LEVEL = 6
LINE = 80
KIND = "prokaryote"
SOURCE_NAME = "jgi_portal_authenticated_r26_12"
SOURCE_RELEASE = "jgi_lr532_r26_12"
LICENSE = "JGI Data Utilization Policy (Unrestricted datasets only; accepted by the PI in JGI Portal on 2026-11-18 and 2026-11-28)"
RETRIEVED_AT = "2026-11-28T21:44:42Z"  # sources.yaml `fetched:` (SHA256SUMS on tower)
TECH_ORDER = ("long_read", "unstated", "short_read")
LONG_PLATFORMS = ("pacbio", "ont")  # card C-56's platform_class of a long-read-only sequencing method
LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"

_IUPAC = re.compile(rb"^[ACGTURYKMSWBDHVNacgturykmswbdhvn]+$")
_SHORT_RE = re.compile(r"illumina", re.IGNORECASE)
_SHORT_CS_RE = re.compile(r"metIl")  # JGI short names such as `812metIlAssembly` (an Illumina assembly)
_LONG_RE = re.compile(r"pac[\s_-]?bio|nanopore|hifi|minion|promethion|sequel|revio|long[\s_-]?read|\bONT\b",
                      re.IGNORECASE)
_BIOSAMPLE_RE = re.compile(r"^SAM[NED][A-Z]?\d+$")
_RUN_RE = re.compile(r"\b[SED]RR\d+")
LEN_BINS = ((5_000, "5k_10k"), (10_000, "10k_50k"), (50_000, "50k_100k"), (100_000, "100k_1m"), (1_000_000, "ge_1m"))


# --- the zips ------------------------------------------------------------------------------------------------------


def assembly_tech(name: str, member: str, platform_class: str) -> str:
    """`short_read` when the name or path says Illumina, `long_read` when it names a long-read technology or card
    C-56's batch gives a long-read-only platform, else `unstated` (a hybrid platform whose assembly is not named)."""
    text = f"{name} {member}"
    if _SHORT_RE.search(text) or _SHORT_CS_RE.search(text):
        return "short_read"
    if _LONG_RE.search(text) or (platform_class or "").strip() in LONG_PLATFORMS:
        return "long_read"
    return "unstated"


def zip_meta(zpath: Path) -> dict:
    """The zip's FASTA member and its manifest row; refused unless there is one manifest and one FASTA member."""
    zpath = Path(zpath)
    with zipfile.ZipFile(zpath) as z:
        infos = [i for i in z.infolist() if not i.is_dir()]
        man = [i for i in infos if i.filename.endswith("_File_Manifest.csv")]
        fas = [i for i in infos if not i.filename.lower().endswith(".csv")]
        if len(man) != 1:
            raise Refused(f"{zpath.name}: expected one File_Manifest.csv member (the manifest), found "
                          f"{[i.filename for i in infos]}")
        if len(fas) != 1:
            raise Refused(f"{zpath.name}: expected one FASTA member, found {[i.filename for i in fas]}")
        rows = list(csv.DictReader(io.StringIO(z.read(man[0]).decode("utf-8", "replace"))))
    base = fas[0].filename.rsplit("/", 1)[-1]
    match = [r for r in rows if (r.get("filename") or "").strip() == base]
    if len(match) != 1:
        match = rows if len(rows) == 1 else []
    if not match or not (match[0].get("md5 checksum") or "").strip():
        raise Refused(f"{zpath.name}: the manifest has no md5 row for {base}")
    row = match[0]
    return {
        "oid": zpath.name.split("_")[0],
        "zip": zpath.name,
        "member": fas[0].filename,
        "member_bytes": fas[0].file_size,
        "gz": fas[0].filename.lower().endswith(".gz"),
        "md5": row["md5 checksum"].strip().lower(),
        "name": (row.get("Genome/Metagenome Name") or "").strip(),
        "short_name": (row.get("Short Organism Name") or "").strip(),
        "other_members": sorted(i.filename for i in infos if i is not man[0] and i is not fas[0]),
    }


def verify_sha256sums(src: Path) -> dict:
    src = Path(src)
    ok, bad, missing = 0, [], []
    lines = [ln for ln in (src / "SHA256SUMS").read_text(encoding="utf-8").splitlines() if ln.strip()]
    for ln in lines:
        want, name = ln.split(None, 1)
        name = name.strip().lstrip("*")
        p = src / name
        if not p.is_file():
            missing.append(name)
            continue
        if _sha256(p) == want.lower():
            ok += 1
        else:
            bad.append(name)
    return {"files": len(lines), "ok": ok, "bad": sorted(bad), "missing": sorted(missing)}


# --- card C-56's crosswalk manifests: INSDC --------------------------------------------------------------------------


def _read_tsv(path: Path) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_batch(batch_tsv: Path | None) -> dict[str, dict]:
    if batch_tsv is None:
        return {}
    return {r["accession"].strip(): r for r in _read_tsv(Path(batch_tsv)) if (r.get("accession") or "").strip()}


def read_dups(dups_tsv: Path | None) -> dict[str, str]:
    """IMG OID -> the source of the open assembly it lost to in card C-56's dedup (by biosample and run)."""
    if dups_tsv is None:
        return {}
    out = {}
    for r in _read_tsv(Path(dups_tsv)):
        if (r.get("source") or "").strip() == "img_m":
            out[r["accession"].strip()] = (r.get("winner_source") or "").strip()
    return out


def insdc_census(oids: list[str], batch: dict[str, dict], dups: dict[str, str]) -> dict:
    in_b = [o for o in oids if o in batch]
    return {
        "in_batch": len(in_b),
        "not_in_batch": sorted(o for o in oids if o not in batch),
        "biosample_insdc": sum(1 for o in in_b if _BIOSAMPLE_RE.match((batch[o].get("biosample") or "").strip())),
        "reads_insdc": sum(1 for o in in_b if _RUN_RE.search(batch[o].get("runs") or "")),
        "assembly_insdc_by_crosswalk": sorted(o for o in oids if dups.get(o) in ("ena_analysis", "ncbi_wgs")),
        "basis": "card C-56 crosswalk (2026-11-23): an IMG assembly whose biosample or run has an open ENA/NCBI "
                 "primary metagenome assembly lost to it (inventory_duplicates.tsv); LR_jgi_batch.tsv lists the "
                 "winners with no such assembly, with their NCBI BioSample and SRA runs",
    }


# --- census: read each assembly once ---------------------------------------------------------------------------------


class _HashReader(io.RawIOBase):
    def __init__(self, raw, h) -> None:
        self._raw, self._h = raw, h

    def readable(self) -> bool:
        return True

    def readinto(self, b) -> int:
        data = self._raw.read(len(b))
        n = len(data)
        b[:n] = data
        if n:
            self._h.update(data)
        return n


def _iter_fasta(fh, label: str):
    hdr, parts = None, []
    for line in fh:
        if line.startswith(b">"):
            if hdr is not None:
                yield hdr, b"".join(parts)
            body = line[1:].strip()
            hdr = body.split(None, 1)[0].decode("ascii", "replace") if body else ""
            parts = []
        elif hdr is not None:
            parts.append(line.rstrip(b"\r\n"))
        elif line.strip():
            raise Refused(f"{label}: sequence before the first header")
    if hdr is not None:
        yield hdr, b"".join(parts)


def _census_one(args: tuple) -> dict:
    zpath, member, gz, want_md5, oid, rec_path, min_len = args
    c = Counter()
    bins = Counter()
    lens: list[int] = []
    md5 = hashlib.md5()
    t0 = time.process_time()
    tmp = Path(rec_path + ".tmp")
    with zipfile.ZipFile(zpath) as z, z.open(member) as raw, open(tmp, "wb") as out:
        hr = io.BufferedReader(_HashReader(raw, md5), buffer_size=1 << 22)
        fh = gzip.GzipFile(fileobj=hr, mode="rb") if gz else hr
        for hdr, seq in _iter_fasta(fh, f"{Path(zpath).name}:{member}"):
            n = len(seq)
            c["records"] += 1
            c["bp"] += n
            if n < min_len:
                c["below_records"] += 1
                c["below_bp"] += n
                continue
            if not _IUPAC.match(seq):
                c["non_iupac_records"] += 1
                c["non_iupac_bp"] += n
                continue
            c["kept_records"] += 1
            c["kept_bp"] += n
            lens.append(n)
            for lo, tag in reversed(LEN_BINS):
                if n >= lo:
                    bins[tag] += n
                    break
            if n >= SCREEN_MIN_BP:
                c["ge100kb_records"] += 1
                c["ge100kb_bp"] += n
            out.write(f">{oid}:{hdr}\t{ids.contig_uid(seq).hex()}\n".encode("ascii", "replace") + seq + b"\n")
        while hr.read(1 << 22):  # the rest of the member (a gzip trailer), so the md5 covers every byte
            pass
    if md5.hexdigest() != want_md5:
        tmp.unlink()
        raise Refused(f"{Path(zpath).name}: member md5 {md5.hexdigest()} differs from the manifest's {want_md5}")
    os.replace(tmp, rec_path)
    lens.sort(reverse=True)
    half, acc, n50 = (c["kept_bp"] + 1) // 2, 0, 0
    for n in lens:
        acc += n
        if acc >= half:
            n50 = n
            break
    print(f"census {oid}: {c['records']} records, {c['kept_bp']} bp kept, "
          f"{time.process_time() - t0:.1f} CPU-s", file=sys.stderr, flush=True)
    return {"oid": oid, "counts": dict(c), "bins_bp": dict(bins), "kept_n50": n50,
            "kept_max": lens[0] if lens else 0}


def census(zips: list[Path], work: Path, *, workers: int = 1, min_len: int = MIN_LEN,
           batch_tsv: Path | None = None, dups_tsv: Path | None = None) -> dict:
    work = Path(work)
    if (work / "census.json").exists():
        raise Refused(f"{work / 'census.json'} exists")
    metas = [zip_meta(Path(z)) for z in zips]
    paths = {m["oid"]: Path(z) for m, z in zip(metas, zips)}
    if len(paths) != len(metas):
        raise Refused("two zips of one IMG OID")
    batch, dups = read_batch(batch_tsv), read_dups(dups_tsv)
    rec_dir = work / "records"
    rec_dir.mkdir(parents=True, exist_ok=True)
    tasks = sorted(((str(paths[m["oid"]]), m["member"], m["gz"], m["md5"], m["oid"],
                     str(rec_dir / f"{m['oid']}.rec"), min_len) for m in metas),
                   key=lambda t: (-Path(t[0]).stat().st_size, t[4]))
    res = {r["oid"]: r for r in _pmap(_census_one, tasks, workers)}
    by_oid = {}
    tot = Counter()
    bins = Counter()
    by_tech, by_tech_bp, by_platform, by_habitat = Counter(), Counter(), Counter(), Counter()
    for m in sorted(metas, key=lambda m: m["oid"]):
        b = batch.get(m["oid"], {})
        tech = assembly_tech(m["name"], m["member"], b.get("platform_class", ""))
        r = res[m["oid"]]
        by_oid[m["oid"]] = {
            **{k: m[k] for k in ("zip", "member", "member_bytes", "md5", "name", "short_name", "other_members")},
            "tech": tech,
            "platform_class": (b.get("platform_class") or "").strip(),
            "habitat": (b.get("habitat") or "").strip(),
            "biosample": (b.get("biosample") or "").strip(),
            "runs": (b.get("runs") or "").strip(),
            "est_bp_c56": int(b.get("est_bp") or 0),
            **{k: r["counts"].get(k, 0) for k in ("records", "bp", "below_records", "below_bp", "non_iupac_records",
                                                    "non_iupac_bp", "kept_records", "kept_bp", "ge100kb_records",
                                                    "ge100kb_bp")},
            "kept_n50": r["kept_n50"],
            "kept_max": r["kept_max"],
        }
        tot.update(r["counts"])
        bins.update(r["bins_bp"])
        by_tech[tech] += 1
        by_tech_bp[tech] += r["counts"].get("kept_bp", 0)
        by_platform[by_oid[m["oid"]]["platform_class"] or "not_in_batch"] += r["counts"].get("kept_bp", 0)
        by_habitat[by_oid[m["oid"]]["habitat"] or "not_in_batch"] += r["counts"].get("kept_bp", 0)
    order = sorted(by_oid, key=lambda o: (TECH_ORDER.index(by_oid[o]["tech"]), o))
    rep = {
        "min_len": min_len,
        "assemblies": len(by_oid),
        **{k: tot.get(k, 0) for k in ("records", "bp", "below_records", "below_bp", "non_iupac_records",
                                      "non_iupac_bp", "kept_records", "kept_bp", "ge100kb_records", "ge100kb_bp")},
        "kept_bp_by_length": {tag: bins.get(tag, 0) for _, tag in LEN_BINS},
        "by_tech": dict(sorted(by_tech.items())),
        "kept_bp_by_tech": dict(sorted(by_tech_bp.items())),
        "kept_bp_by_platform": dict(sorted(by_platform.items())),
        "kept_bp_by_habitat": dict(sorted(by_habitat.items())),
        "insdc": insdc_census(sorted(by_oid), batch, dups) if batch_tsv is not None else None,
        "assembly_order": order,
        "by_oid": by_oid,
    }
    _write_tsv(work / "census_assemblies.tsv",
               ["oid", "tech", "platform_class", "habitat", "biosample", "runs", "short_name", "name", "member",
                "md5", "records", "bp", "kept_records", "kept_bp", "below_records", "below_bp", "non_iupac_records",
                "ge100kb_records", "ge100kb_bp", "kept_n50", "kept_max", "est_bp_c56"],
               ([o, *(by_oid[o][k] for k in ("tech", "platform_class", "habitat", "biosample", "runs", "short_name",
                                             "name", "member", "md5", "records", "bp", "kept_records", "kept_bp",
                                             "below_records", "below_bp", "non_iupac_records", "ge100kb_records",
                                             "ge100kb_bp", "kept_n50", "kept_max", "est_bp_c56"))] for o in order))
    (work / "census.json").write_text(json.dumps(rep, indent=1) + "\n", encoding="utf-8")
    return rep


# --- the genetic-code screen ----------------------------------------------------------------------------------------


def screen_contig_code(seq: bytes, max_bp: int = SCREEN_MAX_BP) -> dict:
    """Code 11 when a code-11 single-mode training codes densely (card C-90's fast pass: coding density >= 0.85 and
    mean gene >= 700 bp); else card C-92's gv-meta screen: the dominant table of 11, 4 and 15, code 25 by its TGA
    log-likelihood ratio (both on the first `max_bp` bases)."""
    import c92_ext2_phg2_inputs as c92  # noqa: PLC0415 (heavy; only where a screen runs)

    pre = seq[:max_bp].upper()
    s11 = c92._train_call_stats([pre.decode("ascii")], len(pre), 11)
    out = {"cd_11": round(s11["cd"], 5), "mean_orf_11": round(s11["mean_orf"], 2), "dominant_table": "",
           "use_c25": "", "llr_25": "", "span_by_table": ""}
    if s11["cd"] >= 0.85 and s11["mean_orf"] >= 700.0:
        return {"genetic_code": 11, "reason": "code11_fast_pass", **out}
    v = c92.screen_viral_codes([pre])
    out.update({"dominant_table": v["dominant_table"], "use_c25": int(bool(v["use_c25"])),
                "llr_25": "" if v["llr_25"] is None else v["llr_25"],
                "span_by_table": json.dumps(v["span_by_table"], separators=(",", ":"), sort_keys=True)})
    reason = f"gv_meta_dom{v['dominant_table']}" + ("_c25" if v["use_c25"] else "")
    return {"genetic_code": int(v["effective_code"]), "reason": reason, **out}


SCREEN_HEAD = ["record", "contig_uid", "length", "genetic_code", "reason", "cd_11", "mean_orf_11", "dominant_table",
               "use_c25", "llr_25", "span_by_table"]


def _screen_batch(args: tuple) -> list[list]:
    batch, max_bp = args
    rows = []
    for name, uhex, n, pre in batch:
        r = screen_contig_code(pre, max_bp)
        rows.append([name, uhex, n, r["genetic_code"], r["reason"], r["cd_11"], r["mean_orf_11"],
                     r["dominant_table"], r["use_c25"], r["llr_25"], r["span_by_table"]])
    return rows


def _read_rec(path: Path):
    with open(path, "rb") as fh:
        while True:
            h = fh.readline()
            if not h:
                return
            s = fh.readline().rstrip(b"\n")
            name, uhex = h[1:].rstrip(b"\n").decode("ascii").rsplit("\t", 1)
            yield name, uhex, s


def screen(work: Path, *, workers: int = 1, min_bp: int = SCREEN_MIN_BP, max_bp: int = SCREEN_MAX_BP,
           batch_size: int = 8) -> dict:
    work = Path(work)
    cen = json.loads((work / "census.json").read_text(encoding="utf-8"))
    if (work / "screen.json").exists():
        raise Refused(f"{work / 'screen.json'} exists")

    def tasks():
        buf = []
        for oid in cen["assembly_order"]:
            for name, uhex, s in _read_rec(work / "records" / f"{oid}.rec"):
                if len(s) >= min_bp:
                    buf.append((name, uhex, len(s), s[:max_bp]))
                    if len(buf) >= batch_size:
                        yield (buf, max_bp)
                        buf = []
        if buf:
            yield (buf, max_bp)

    codes, reasons = Counter(), Counter()
    n = 0
    t0 = time.time()
    tmp = work / "screen.tsv.tmp"
    with open(tmp, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(SCREEN_HEAD)
        for rows in _pmap(_screen_batch, tasks(), workers):
            for r in rows:
                w.writerow(r)
                codes[r[3]] += 1
                reasons[r[4]] += 1
                n += 1
                if n % 5000 == 0:
                    print(f"screen: {n} contigs, {time.time() - t0:.0f} s", file=sys.stderr, flush=True)
    os.replace(tmp, work / "screen.tsv")
    rep = {"min_bp": min_bp, "max_bp": max_bp, "screened": n,
           "by_code": {str(k): v for k, v in sorted(codes.items())}, "by_reason": dict(sorted(reasons.items()))}
    (work / "screen.json").write_text(json.dumps(rep, indent=1) + "\n", encoding="utf-8")
    return rep


# --- stage ------------------------------------------------------------------------------------------------------------


class _UidParts:
    """The set's distinct contig uids and lengths as parquet parts, for card C-92's owner join."""

    def __init__(self, out_dir: Path) -> None:
        self.out_dir = out_dir
        if out_dir.exists():
            shutil.rmtree(out_dir)
        out_dir.mkdir(parents=True)
        self.uids: list[bytes] = []
        self.lens: list[int] = []
        self.parts: list[Path] = []

    def add(self, uid: bytes, n: int) -> None:
        self.uids.append(uid)
        self.lens.append(n)
        if len(self.uids) >= 250_000:
            self.flush()

    def flush(self) -> None:
        if not self.uids:
            return
        import pyarrow as pa  # noqa: PLC0415
        import pyarrow.parquet as pq  # noqa: PLC0415

        part = self.out_dir / f"part-{len(self.parts):04d}.parquet"
        pq.write_table(pa.table({"contig_uid": pa.array(self.uids, type=pa.binary(16)),
                                 "length": pa.array(self.lens, type=pa.uint64())}), part)
        self.parts.append(part)
        self.uids, self.lens = [], []


def _gzip_part(args: tuple) -> None:
    src, dst = args
    with open(src, "rb") as fi, open(dst, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=GZIP_LEVEL, mtime=0) as gz:
            shutil.copyfileobj(fi, gz, 1 << 22)
    os.unlink(src)


def stage(work: Path, out_root: Path, *, prefix: str = "JLR1", max_new_bp: int = MAX_NEW_BP,
          inputs_root: Path | None = None, part_fasta_bytes: int = PART_FASTA_BYTES, root: Path | None = None,
          root_stages: list[str] | tuple = (), owner_inputs: dict[str, Path] | None = None,
          later_inputs: dict[str, Path] | None = None, threads: int = 1, memory_limit: str = "8GB",
          workers: int = 1, leave_out: dict[str, str] | None = None, tech_break: bool = True) -> dict:
    """Stage the census's assemblies (less `leave_out`, OID -> reason: an assembly that is not one, recorded in
    `left_out.tsv`) as PREFIX A, B, ...; with `tech_break` the long-read assemblies end a stage of their own."""
    work, out_root = Path(work), Path(out_root)
    leave_out = dict(leave_out or {})
    inputs_root = Path(inputs_root) if inputs_root is not None else out_root
    cen = json.loads((work / "census.json").read_text(encoding="utf-8"))
    if not (work / "screen.json").is_file() or not (work / "screen.tsv").is_file():
        raise Refused(f"{work}: no screen.json and screen.tsv (run the screen step first)")
    scr = {r["contig_uid"]: r for r in _read_tsv(work / "screen.tsv")}
    order = list(cen["assembly_order"])
    info = cen["by_oid"]
    unknown = sorted(set(leave_out) - set(order))
    if unknown:
        raise Refused(f"--leave-out names assemblies not in the census: {unknown}")
    t0 = time.time()

    # pass A: the first assembly of each distinct contig (DEC-27), the set's uids for the owner join
    seen: dict[bytes, int] = {}  # uid -> assembly index << 32 | length
    distinct_bp = [0] * len(order)
    parts = _UidParts(work / "stage_uids")
    for ai, oid in enumerate(order):
        if oid in leave_out:
            continue
        for _, uhex, s in _read_rec(work / "records" / f"{oid}.rec"):
            uid = bytes.fromhex(uhex)
            if uid in seen:
                continue
            seen[uid] = (ai << 32) | len(s)
            distinct_bp[ai] += len(s)
            parts.add(uid, len(s))
    parts.flush()
    if not seen:
        raise Refused(f"no contig of >= {cen['min_len']} bp in the set")
    print(f"stage: pass A {len(seen)} distinct contigs, {time.time() - t0:.0f} s", file=sys.stderr, flush=True)

    import c92_ext2_phg2_inputs as c92  # noqa: PLC0415 (pyarrow and duckdb, for the owner join)

    owner_inputs, later_inputs = dict(owner_inputs or {}), dict(later_inputs or {})
    own = c92._duck_ownership_from_parts(parts.parts, Path(root) if root else None, list(root_stages), owner_inputs,
                                         later_inputs, work, threads, memory_limit)
    owners, later = own["owners"], own["later"]
    held_bp = [0] * len(order)
    for uid in owners:
        v = seen[uid]
        held_bp[v >> 32] += v & 0xFFFFFFFF
    print(f"stage: owners {len(owners)} held, {len(later)} in later stages, {time.time() - t0:.0f} s",
          file=sys.stderr, flush=True)

    # the cut: whole assemblies, in order, a new stage when the next would pass max_new_bp new bases
    # (and, with tech_break, a new stage where the long-read assemblies end); a left-out assembly is recorded in the
    # stage it would have joined
    groups: list[list[int]] = []
    lefts: list[list[int]] = []
    cur_new = 0
    for ai in range(len(order)):
        if order[ai] in leave_out:
            if not groups:
                groups.append([])
                lefts.append([])
            lefts[-1].append(ai)
            continue
        nb = distinct_bp[ai] - held_bp[ai]
        prev_long = bool(groups and groups[-1] and info[order[groups[-1][-1]]]["tech"] == "long_read")
        tech_cut = tech_break and prev_long and info[order[ai]]["tech"] != "long_read"
        if not groups or (groups[-1] and (cur_new + nb > max_new_bp or tech_cut)):
            groups.append([])
            lefts.append([])
            cur_new = 0
        groups[-1].append(ai)
        cur_new += nb
    if any(not g for g in groups):
        raise Refused("a stage with no assembly (every assembly left out)")
    if len(groups) > len(LETTERS):
        raise Refused(f"{len(groups)} stages: more than {len(LETTERS)}")
    names = [prefix + LETTERS[i] for i in range(len(groups))]
    for st in names:
        if (out_root / st).exists() or (out_root / f"{st}.tmp").exists():
            raise Refused(f"{out_root / st} or {out_root / (st + '.tmp')} exists")

    made: list[Path] = []
    reports = []
    try:
        for st, grp, lgrp in zip(names, groups, lefts):
            tmpdir = out_root / f"{st}.tmp"
            tmpdir.mkdir(parents=True)
            made.append(tmpdir)
            reports.append(_write_stage(st, grp, order, info, seen, owners, later, scr, work, tmpdir,
                                        inputs_root / st, part_fasta_bytes, distinct_bp, held_bp, workers, t0,
                                        {order[ai]: leave_out[order[ai]] for ai in lgrp}))
        for st in names:
            os.rename(out_root / f"{st}.tmp", out_root / st)
            made = [p for p in made if p != out_root / f"{st}.tmp"]
    except BaseException:
        for p in made:
            shutil.rmtree(p, ignore_errors=True)
        raise
    summary = {
        "prefix": prefix,
        "max_new_bp": max_new_bp,
        "stages": [{**r, "out_dir": str(out_root / r["stage"])} for r in reports],
        "distinct_contigs": len(seen),
        "distinct_bp": sum(distinct_bp),
        "held_contigs": len(owners),
        "held_bp": sum(held_bp),
        "net_new_contigs": len(seen) - len(owners),
        "net_new_bp": sum(distinct_bp) - sum(held_bp),
        "later_contigs": len(later),
        "owner_stages_compared": [*(list(root_stages) if root else []), *owner_inputs],
        "later_stages_compared": list(later_inputs),
        "assemblies_left_out": dict(sorted(leave_out.items())),
        "tech_break": tech_break,
    }
    (work / "stage_summary.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    return summary


def _write_stage(st, grp, order, info, seen, owners, later, scr, work, tmpdir, inputs_dir, part_fasta_bytes,
                 distinct_bp, held_bp, workers, t0, left_asm: dict[str, str]) -> dict:
    stem = st.lower()
    part_dir = work / f"parts_{st}"
    if part_dir.exists():
        shutil.rmtree(part_dir)
    part_dir.mkdir()
    plain: list[Path] = []
    cur, cur_bytes = None, 0
    codes = Counter()
    held_c, held_b, later_c = Counter(), Counter(), Counter()
    n_written = n_rep = n_screened = 0
    bp_written = 0
    rec_f = open(tmpdir / "records.tsv", "w", encoding="utf-8", newline="")
    rep_f = open(tmpdir / "repeated_records.tsv", "w", encoding="utf-8", newline="")
    shr_f = open(tmpdir / "shared_records.tsv", "w", encoding="utf-8", newline="")
    lat_f = open(tmpdir / "later_records.tsv", "w", encoding="utf-8", newline="")
    gc_f = open(tmpdir / "genetic_codes.tsv", "w", encoding="utf-8", newline="")
    gj = open(tmpdir / "genomes.json", "w", encoding="utf-8")
    try:
        rec_w, rep_w, shr_w, lat_w, gc_w = (csv.writer(f, delimiter="\t", lineterminator="\n")
                                            for f in (rec_f, rep_f, shr_f, lat_f, gc_f))
        rec_w.writerow(["record", "oid", "contig_uid", "length", "genetic_code", "code_reason", "object"])
        rep_w.writerow(["oid", "record", "contig_uid", "first_oid"])
        shr_w.writerow(["contig_uid", "owner_stage", "length"])
        lat_w.writerow(["contig_uid", "later_stage", "length"])
        gc_w.writerow(SCREEN_HEAD)
        gj.write("[")
        first = True
        for ai in grp:
            oid = order[ai]
            written_here: set[bytes] = set()
            for name, uhex, s in _read_rec(work / "records" / f"{oid}.rec"):
                uid = bytes.fromhex(uhex)
                if (seen[uid] >> 32) != ai or uid in written_here:
                    rep_w.writerow([oid, name, uhex, order[seen[uid] >> 32]])
                    n_rep += 1
                    continue
                written_here.add(uid)
                body = b">" + name.encode("ascii", "replace") + b"\n" + b"".join(
                    s[i : i + LINE] + b"\n" for i in range(0, len(s), LINE))
                if cur is None or (cur_bytes and cur_bytes + len(body) > part_fasta_bytes):
                    if cur is not None:
                        cur.close()
                    plain.append(part_dir / f"{stem}.part-{len(plain):05d}.fna")
                    cur, cur_bytes = open(plain[-1], "wb"), 0
                cur.write(body)
                cur_bytes += len(body)
                sr = scr.get(uhex)
                if sr is not None:
                    code, why = int(sr["genetic_code"]), sr["reason"]
                    gc_w.writerow([sr[k] for k in SCREEN_HEAD])
                    n_screened += 1
                else:
                    code, why = 11, "below_screen_min_gv_meta_per_gene"
                codes[code] += 1
                gj.write(("" if first else ",\n") + json.dumps({
                    "contig_uids": [uhex], "genetic_code": code, "kind": KIND, "circular": [],
                    "assembly_quality": "contig"}, separators=(",", ":")))
                first = False
                rec_w.writerow([name, oid, uhex, len(s), code, why, plain[-1].name + ".gz"])
                n_written += 1
                bp_written += len(s)
                if uid in owners:
                    shr_w.writerow([uhex, owners[uid], len(s)])
                    held_c[owners[uid]] += 1
                    held_b[owners[uid]] += len(s)
                elif uid in later:
                    lat_w.writerow([uhex, later[uid], len(s)])
                    later_c[later[uid]] += 1
        gj.write("\n]\n")
    finally:
        for f in (rec_f, rep_f, shr_f, lat_f, gc_f, gj):
            f.close()
        if cur is not None:
            cur.close()
    print(f"stage {st}: {n_written} contigs in {len(plain)} parts, {time.time() - t0:.0f} s", file=sys.stderr,
          flush=True)
    gz_names = [p.name + ".gz" for p in plain]
    for _ in _pmap(_gzip_part, [(str(p), str(tmpdir / g)) for p, g in zip(plain, gz_names)], workers):
        pass
    shutil.rmtree(part_dir, ignore_errors=True)

    objs = [{"path": str(inputs_dir / g), "source_name": SOURCE_NAME, "source_release": SOURCE_RELEASE,
             "license": LICENSE, "redistributable": False, "retrieved_at": RETRIEVED_AT} for g in gz_names]
    (tmpdir / "objects.json").write_text(json.dumps(objs, indent=2) + "\n", encoding="utf-8")

    left_rows, asm_rows = [], []
    for oid, why in left_asm.items():
        a = info[oid]
        left_rows.append([oid, a["short_name"], a["name"], a["tech"], why, a["kept_records"], a["kept_bp"]])
    for ai in sorted([*grp, *(order.index(o) for o in left_asm)]):
        oid = order[ai]
        a = info[oid]
        for reason, key in (("below_5kb", "below"), ("non_iupac", "non_iupac")):
            if a.get(f"{key}_records"):
                left_rows.append([oid, a["short_name"], a["name"], a["tech"], reason, a[f"{key}_records"],
                                  a[f"{key}_bp"]])
        if oid in left_asm:
            continue
        asm_rows.append([oid, a["zip"], a["member"], a["md5"], a["tech"], a["platform_class"], a["habitat"],
                         a["biosample"], a["short_name"], a["name"], a["records"], a["bp"], a["kept_records"],
                         a["kept_bp"], distinct_bp[ai], held_bp[ai], distinct_bp[ai] - held_bp[ai]])
    _write_tsv(tmpdir / "left_out.tsv", ["oid", "short_name", "name", "tech", "reason", "records", "bases"],
               left_rows)
    _write_tsv(tmpdir / "assemblies.tsv",
               ["oid", "zip", "member", "member_md5", "tech", "platform_class", "habitat", "biosample", "short_name",
                "name", "records", "bases", "kept_records", "kept_bases", "distinct_bases_first_here",
                "held_bases", "net_new_bases"], asm_rows)
    held_total = sum(held_b.values())
    rep = {
        "stage": st,
        "kind": KIND,
        "genecall_mode": "gv-meta",
        "assemblies": [order[ai] for ai in grp],
        "assemblies_by_tech": dict(sorted(Counter(info[order[ai]]["tech"] for ai in grp).items())),
        "assemblies_left_out": dict(sorted(left_asm.items())),
        "genomes": n_written,
        "distinct_contigs": n_written,
        "distinct_bp": bp_written,
        "held_by": dict(sorted(held_c.items())),
        "held_bases": dict(sorted(held_b.items())),
        "net_new_contigs": n_written - sum(held_c.values()),
        "net_new_bp": bp_written - held_total,
        "later_also_in": dict(sorted(later_c.items())),
        "repeated_records": n_rep,
        "screened_contigs": n_screened,
        "genomes_by_code": {str(k): v for k, v in sorted(codes.items())},
        "below_5kb_records": sum(info[order[ai]]["below_records"] for ai in grp),
        "below_5kb_bp": sum(info[order[ai]]["below_bp"] for ai in grp),
        "non_iupac_records": sum(info[order[ai]]["non_iupac_records"] for ai in grp),
        "objects": len(gz_names),
        "part_fasta_bytes": part_fasta_bytes,
        "redistributable": False,
    }
    names = ["genomes.json", "objects.json", *gz_names]
    rep["sum_lines"] = [[_sha256(tmpdir / n), n] for n in names]
    (tmpdir / "stage_report.json").write_text(json.dumps(rep, indent=2) + "\n", encoding="utf-8")
    files = sorted(p.name for p in tmpdir.iterdir() if p.is_file())
    (tmpdir / "SHA256SUMS").write_text("".join(f"{_sha256(tmpdir / n)}  {n}\n" for n in files), encoding="utf-8")
    return rep


# --- helpers ---------------------------------------------------------------------------------------------------------


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def _write_tsv(path: Path, head: list[str], rows) -> None:
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)


def _pmap(fn, items, workers: int, inflight: int | None = None):
    """`fn` over `items` in order, in `workers` spawned processes with at most `inflight` tasks queued."""
    if workers <= 1:
        for x in items:
            yield fn(x)
        return
    inflight = inflight or workers * 3
    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("spawn")) as ex:
        q: deque = deque()
        for x in items:
            q.append(ex.submit(fn, x))
            if len(q) >= inflight:
                yield q.popleft().result()
        while q:
            yield q.popleft().result()


def _pairs(items: list[str]) -> dict[str, Path]:
    out = {}
    for item in items:
        k, d = item.split("=", 1)
        out[k] = Path(d)
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    v = sub.add_parser("verify")
    v.add_argument("src")
    c = sub.add_parser("census")
    c.add_argument("src")
    c.add_argument("work")
    c.add_argument("--batch-tsv")
    c.add_argument("--dups-tsv")
    c.add_argument("--workers", type=int, default=1)
    c.add_argument("--min-len", type=int, default=MIN_LEN)
    s = sub.add_parser("screen")
    s.add_argument("work")
    s.add_argument("--workers", type=int, default=1)
    s.add_argument("--min-bp", type=int, default=SCREEN_MIN_BP)
    s.add_argument("--max-bp", type=int, default=SCREEN_MAX_BP)
    t = sub.add_parser("stage")
    t.add_argument("work")
    t.add_argument("out_root")
    t.add_argument("--prefix", default="JLR1")
    t.add_argument("--max-new-bp", type=int, default=MAX_NEW_BP)
    t.add_argument("--inputs-root")
    t.add_argument("--part-fasta-bytes", type=int, default=PART_FASTA_BYTES)
    t.add_argument("--root")
    t.add_argument("--root-stages", default="")
    t.add_argument("--owner", action="append", default=[], help="NAME=DIR with genomes.json, in build order")
    t.add_argument("--later", action="append", default=[], help="NAME=DIR of a stage built after these")
    t.add_argument("--threads", type=int, default=1)
    t.add_argument("--memory-limit", default="8GB")
    t.add_argument("--workers", type=int, default=1)
    t.add_argument("--leave-out", action="append", default=[], help="OID=REASON: an assembly that is not one")
    t.add_argument("--no-tech-break", action="store_true", help="do not end a stage where the long-read ones end")
    a = ap.parse_args(argv)
    if a.cmd == "verify":
        rep = verify_sha256sums(Path(a.src))
        print(json.dumps(rep, indent=2))
        return 0 if rep["ok"] == rep["files"] else 1
    if a.cmd == "census":
        zips = sorted((Path(a.src) / "zips").glob("*.zip"))
        rep = census(zips, Path(a.work), workers=a.workers, min_len=a.min_len,
                     batch_tsv=Path(a.batch_tsv) if a.batch_tsv else None,
                     dups_tsv=Path(a.dups_tsv) if a.dups_tsv else None)
        print(json.dumps({k: x for k, x in rep.items() if k not in ("by_oid", "assembly_order")}, indent=1))
        return 0
    if a.cmd == "screen":
        print(json.dumps(screen(Path(a.work), workers=a.workers, min_bp=a.min_bp, max_bp=a.max_bp), indent=1))
        return 0
    rep = stage(Path(a.work), Path(a.out_root), prefix=a.prefix, max_new_bp=a.max_new_bp,
                inputs_root=Path(a.inputs_root) if a.inputs_root else None, part_fasta_bytes=a.part_fasta_bytes,
                root=Path(a.root) if a.root else None, root_stages=[x for x in a.root_stages.split(",") if x],
                owner_inputs=_pairs(a.owner), later_inputs=_pairs(a.later), threads=a.threads,
                memory_limit=a.memory_limit, workers=a.workers,
                leave_out={k: v for k, v in (x.split("=", 1) for x in a.leave_out)}, tech_break=not a.no_tech_break)
    print(json.dumps({**rep, "stages": [{k: x for k, x in r.items() if k != "sum_lines"} for r in rep["stages"]]},
                     indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
