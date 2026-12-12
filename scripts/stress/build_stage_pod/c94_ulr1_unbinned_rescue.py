#!/usr/bin/env python3
"""Card C-94 (DEC-97 (1), DEC-119, DEC-120, DEC-60 (1), DEC-65, DEC-71 (1), DEC-80 (3)): stage `ULR1A`, the unbinned
long-read and deep-sea vent contigs, from primary assemblies already on `tower`, after subtracting every contig an
earlier stage holds.

    python c94_ulr1_unbinned_rescue.py stage SOURCES_JSON --stage ULR1A --out DIR --work DIR
        [--root ROOT] [--root-stages auto|S1,P1,...] [--owner NAME=DIR ...] [--later NAME=DIR ...]
        [--target-bytes 268435456] [--threads 2] [--memory-limit 16GB]
    python c94_ulr1_unbinned_rescue.py measure SOURCES_JSON --work DIR [--root ...] [--owner ...] [--report-out F]

SOURCES_JSON is a list of sources, each `{"name", "source_name", "group", "path", "layout", "role",
"circular_rule", "license", "source_release", "retrieved_at", "redistributable"}`:

- `layout`: `fasta` (one FASTA file, gzip or not, told by its first bytes), `tar` (a tar archive, any compression;
  every member that is FASTA is read in archive order, gzip members told by their first bytes; other members are
  listed in `skipped_members.tsv`) or `genome_dir` (a directory of one FASTA file per genome, read in name order).
- `role`: `unbinned` (every record is one contig, staged as a one-contig `prokaryote` genome) or `mag` (every file of
  a `genome_dir` is one genome, taken whole: DEC-60 (1); `assembly_quality="mag_mq"`; INSDC records byte-identical as
  deposited, never trimmed: DEC-65 (2)).
- `circular_rule` (unbinned only), what the assembler's header says: `hifiasm` (a contig name ending `c`, as
  `s2.ctg000003c`), `circular_yes` (`circular=yes`, metaFlye/ONT style), `none`.

Unbinned contigs (DEC-60 (1), card C-94): DEC-65 (1) on every record (metagenome-assembled): an exact 20..1,000 bp
direct terminal repeat (DTR) is trimmed once and the contig staged circular; a contig its header flags circular with
no repeat is circular as it stands; every other contig is linear and whole. An inverted terminal repeat (ITR, the
first 20..1,000 bases equal to the reverse complement of the last, not low-complexity) is recorded and the contig
staged linear and whole. A contig is kept when it has `>= 10,000` bp, or `>= 5,000` bp when it is circular or carries
an ITR (the card's floor); shorter ones are counted in `ULR1A_left_for_later.tsv.gz` (per record from 5,000 bp, per
source and member below it). A record with a gap or non-IUPAC byte is left out (`left_out.tsv`).

Order: the `mag` sources first, then the `unbinned` ones, in SOURCES_JSON's order. Exact repeats inside the stage are
written once (DEC-27): an unbinned contig equal to a contig of a MAG of this stage is dropped (`binned_in_stage_mag`),
one equal to an earlier unbinned contig is listed in `repeated_records.tsv`.

Subtraction (the card): the contig uids are joined against every earlier stage with card C-92's bounded DuckDB join
(`c92_ext2_phg2_inputs._duck_ownership_from_parts`: the root's `contig_index` and the `genomes.json` of each
`--owner` directory; nothing loads every earlier contig into memory). An unbinned contig an earlier stage holds is
dropped (`held_dropped.tsv`); a MAG all of whose contigs earlier stages hold is dropped (`mag_all_contigs_held`); a
MAG some of whose contigs are held is kept whole and those contigs listed in `shared_records.tsv` (the template's
`EXPECT=held_by` lines). `--later` stages are compared and recorded only (`later_records.tsv`).

DEC-80 (3): every source of a stage must have the same `redistributable`; a mix is refused. Objects: one series of
FASTA objects per `group`, `<group>.part-<k>.fna.gz` of at most `--target-bytes` decompressed bytes (card B-82's
`2^28`), cut only between genomes, gzip level 1, mtime 0, no name in the header: the same inputs give the same bytes.
Records are written `>` contig uid (hex), then the sequence in lines of 80. The stage directory is written under
`<work>/<out name>.partial` (so no half-written directory sits beside the stages) and renamed into place (`work` and
`out` on one file system); `SHA256SUMS` lists every file but itself; the conf's `SUM=` lines are printed.

`measure` runs the same reading, floor and subtraction for sources that do not go into the stage (a source that is
not redistributable, DEC-80 (3)) and writes only a report.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import shutil
import sys
import tarfile
import zlib
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import c48c_virus_inputs as v2  # noqa: E402
import c78_compact_tower_sets as c78  # noqa: E402
import make_inputs  # noqa: E402
from biobox import ids  # noqa: E402

Refused = make_inputs.Refused

UNBINNED_MIN_BP = 10_000  # card C-94: unbinned contigs of 10 kb and more ...
CIRCULAR_MIN_BP = 5_000  # ... or 5 kb and more when circular, DTR-trimmed or carrying an ITR (DEC-60 (1) floor)
ITR_MIN, ITR_MAX = 20, 1_000  # the DEC-65 bounds, read for inverted repeats
TARGET_BYTES = 1 << 28  # card B-82's --target-bytes (planning/measurements/2026-12-08_b82_split_objects.md)
GZIP_LEVEL = 1  # card B-82's level: fixed, so the bytes are reproducible
LINE = 80
BLOCK = 1 << 22
IUPAC = re.compile(rb"^[ACGTURYKMSWBDHVNacgturykmswbdhvn]+$")
HIFIASM_CIRC = re.compile(r"^\S*ctg\d+c(?:\s|$)")
CIRC_YES = re.compile(r"\bcircular=(?:yes|true|y)\b", re.IGNORECASE)
COMP = bytes.maketrans(b"ACGTacgt", b"TGCAtgca")
LAYOUTS = ("fasta", "tar", "genome_dir")
ROLES = ("unbinned", "mag")
CIRCULAR_RULES = ("hifiasm", "circular_yes", "none")
FASTA_NAME = re.compile(r"\.(fa|fna|fasta|fas|fsa|contigs|scaffolds)(\.gz)?$", re.IGNORECASE)


@dataclass(frozen=True)
class Source:
    name: str
    source_name: str
    group: str
    path: str
    layout: str
    role: str
    circular_rule: str
    license: str
    source_release: str
    retrieved_at: str
    redistributable: bool


def load_sources(items: list[dict]) -> list[Source]:
    """Sources from SOURCES_JSON's list, checked; `mag` sources first, then the rest, each in the given order."""
    out = []
    for d in items:
        s = Source(name=str(d["name"]), source_name=str(d["source_name"]), group=str(d["group"]),
                   path=str(d["path"]), layout=str(d["layout"]), role=str(d["role"]),
                   circular_rule=str(d.get("circular_rule", "none")), license=str(d["license"]),
                   source_release=str(d["source_release"]), retrieved_at=str(d["retrieved_at"]),
                   redistributable=bool(d["redistributable"]))
        if s.layout not in LAYOUTS or s.role not in ROLES or s.circular_rule not in CIRCULAR_RULES:
            raise Refused(f"source {s.name}: layout {s.layout!r}, role {s.role!r} or circular_rule "
                          f"{s.circular_rule!r} unknown")
        if s.role == "mag" and s.layout != "genome_dir":
            raise Refused(f"source {s.name}: a mag source is a genome_dir")
        if not re.fullmatch(r"[a-z0-9_]+", s.group):
            raise Refused(f"source {s.name}: group {s.group!r}: lower-case letters, digits and _ only")
        out.append(s)
    if len({s.name for s in out}) != len(out):
        raise Refused("two sources share a name")
    return [s for s in out if s.role == "mag"] + [s for s in out if s.role != "mag"]


def check_redistributable(sources: list[Source]) -> bool:
    """DEC-80 (3): one value for the whole stage, else refused."""
    vals = {s.redistributable for s in sources}
    if len(vals) != 1:
        bad = sorted(s.name for s in sources if not s.redistributable)
        raise Refused(f"DEC-80 (3): a stage never mixes redistributable and non-redistributable sources "
                      f"(not redistributable: {', '.join(bad)})")
    return vals.pop()


# --- reading -----------------------------------------------------------------------------------------------------


def _magic_open(raw):
    """A binary stream, gunzipped when its first two bytes say gzip."""
    buf = io.BufferedReader(raw, buffer_size=BLOCK) if not isinstance(raw, io.BufferedReader) else raw
    head = buf.peek(2)[:2]
    if head == b"\x1f\x8b":
        return gzip.GzipFile(fileobj=buf, mode="rb")
    return buf


def iter_fasta(fobj):
    """`(header, sequence)` of each record, as `biobox.fasta.iter_records` cuts them (a record starts at a line that
    begins with `>`; blank lines dropped; CR before LF folded); refused when sequence comes before the first header."""
    header: bytes | None = None
    chunks: list[bytes] = []
    rest = b""
    while True:
        block = fobj.read(BLOCK)
        if not block:
            break
        lines = (rest + block).split(b"\n")
        rest = lines.pop()
        for ln in lines:
            if ln.endswith(b"\r"):
                ln = ln[:-1]
            if ln.startswith(b">"):
                if header is not None:
                    yield header.decode("utf-8", "replace"), b"".join(chunks)
                header, chunks = ln[1:].strip(), []
            elif ln.strip():
                if header is None:
                    raise Refused("sequence before the first FASTA header")
                chunks.append(ln.strip())
    if rest.strip():
        ln = rest[:-1] if rest.endswith(b"\r") else rest
        if ln.startswith(b">"):
            if header is not None:
                yield header.decode("utf-8", "replace"), b"".join(chunks)
            header, chunks = ln[1:].strip(), []
        else:
            if header is None:
                raise Refused("sequence before the first FASTA header")
            chunks.append(ln.strip())
    if header is not None:
        yield header.decode("utf-8", "replace"), b"".join(chunks)


def iter_unbinned(src: Source, skipped: list[list]):
    """`(member, header, sequence)` of every record of an unbinned source."""
    p = Path(src.path)
    if src.layout == "fasta":
        with open(p, "rb") as raw:
            for h, s in iter_fasta(_magic_open(raw)):
                yield p.name, h, s
    elif src.layout == "tar":
        with tarfile.open(p, "r|*") as tf:
            for m in tf:
                if not m.isfile():
                    continue
                base = m.name.rsplit("/", 1)[-1]
                if base.startswith("._") or not FASTA_NAME.search(base):
                    skipped.append([src.name, m.name, m.size, "not_a_fasta_member"])
                    continue
                f = tf.extractfile(m)
                assert f is not None
                for h, s in iter_fasta(_magic_open(f)):
                    yield m.name, h, s
    else:
        for f in sorted(q for q in p.iterdir() if q.is_file()):
            if not FASTA_NAME.search(f.name):
                skipped.append([src.name, f.name, f.stat().st_size, "not_a_fasta_file"])
                continue
            with open(f, "rb") as raw:
                for h, s in iter_fasta(_magic_open(raw)):
                    yield f.name, h, s


def iter_mags(src: Source, skipped: list[list]):
    """`(member, [(header, sequence), ...])` of every genome file of a `mag` source, in name order."""
    for f in sorted(q for q in Path(src.path).iterdir() if q.is_file()):
        if not FASTA_NAME.search(f.name):
            skipped.append([src.name, f.name, f.stat().st_size, "not_a_fasta_file"])
            continue
        with open(f, "rb") as raw:
            yield f.name, list(iter_fasta(_magic_open(raw)))


# --- the floor, DEC-65 and inverted repeats ----------------------------------------------------------------------


def header_circular(header: str, rule: str) -> bool:
    if rule == "hifiasm":
        return bool(HIFIASM_CIRC.match(header))
    if rule == "circular_yes":
        return bool(CIRC_YES.search(header))
    return False


def itr_length(seq: bytes) -> int:
    """Length of an exact inverted terminal repeat of `ITR_MIN..ITR_MAX` bases (the first k bases are the reverse
    complement of the last k), 0 when there is none, it is longer than `ITR_MAX`, it covers half the sequence (a
    palindrome) or it is low-complexity (an N, a period of up to 6, or one base at 80% or more: DEC-65's tests)."""
    s = seq.upper()
    n = len(s)
    cap = min(ITR_MAX + 1, n // 2)
    if cap < ITR_MIN:
        return 0
    a, b = s[:cap], s[n - cap:].translate(COMP)[::-1]
    if a[:ITR_MIN] != b[:ITR_MIN]:
        return 0
    k = ITR_MIN
    while k < cap and a[k] == b[k]:
        k += 1
    if k > ITR_MAX or k >= n // 2:
        return 0
    r = a[:k]
    if b"N" in r or v2._period(r) or max(r.count(x) for x in (b"A", b"C", b"G", b"T")) / k >= v2.LOW_TOP:
        return 0
    return k


def classify_unbinned(header: str, seq: bytes, rule: str) -> dict:
    """DEC-65 (1), the ITR test and the floor for one unbinned record (module docstring)."""
    flagged = header_circular(header, rule)
    staged, k, cls, circ = c78.dec65(seq, flagged=flagged)
    itr = 0 if circ else itr_length(staged)
    n = len(staged)
    floor = CIRCULAR_MIN_BP if (circ or itr) else UNBINNED_MIN_BP
    if n >= floor:
        reason = "kept"
    elif n < CIRCULAR_MIN_BP:
        reason = "below_5kb_dec60"
    else:
        reason = "below_10kb_linear_no_itr"
    return {"seq": staged, "trim": k, "dec65": cls, "circular": circ, "flagged": flagged, "itr": itr,
            "length": n, "keep": reason == "kept", "reason": reason}


# --- writing -----------------------------------------------------------------------------------------------------


def _wrap(seq: bytes) -> bytes:
    return b"\n".join(seq[i:i + LINE] for i in range(0, len(seq), LINE)) + b"\n"


class PartWriter:
    """`<group>.part-<k>.fna.gz` objects of at most `target` decompressed bytes, cut between genomes."""

    def __init__(self, out_dir: Path, group: str, target: int) -> None:
        self.out_dir, self.group, self.target = out_dir, group, target
        self.k, self.size, self.raw, self.gz = -1, 0, None, None
        self.names: list[str] = []

    def _open(self) -> None:
        self.close()
        self.k += 1
        name = f"{self.group}.part-{self.k:05d}.fna.gz"
        self.names.append(name)
        self.raw = open(self.out_dir / name, "wb")
        self.gz = gzip.GzipFile(filename="", mode="wb", compresslevel=GZIP_LEVEL, fileobj=self.raw, mtime=0)
        self.size = 0

    def write_genome(self, records: list[tuple[bytes, bytes]]) -> None:
        text = b"".join(b">" + u.hex().encode() + b"\n" + _wrap(s) for u, s in records)
        if not text:
            return
        if self.gz is None or (self.size and self.size + len(text) > self.target):
            self._open()
        self.gz.write(text)
        self.size += len(text)

    def close(self) -> None:
        if self.gz is not None:
            self.gz.close()
            self.raw.close()
            self.gz = self.raw = None


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(BLOCK), b""):
            h.update(b)
    return h.hexdigest()


def _tsv(path: Path, head: list[str], rows) -> None:
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)


# --- pass 1: read, floor, dedup inside the stage, spool ------------------------------------------------------------


def _new_stats() -> Counter:
    return Counter()


def read_sources(sources: list[Source], work: Path, spool: bool) -> dict:
    """Pass 1 (module docstring). With `spool`, the kept records go to `work/spool.fa` as
    `>uidhex<TAB>genome index<TAB>source index` lines; the uids and lengths go to parquet parts for the join."""
    import c92_ext2_phg2_inputs as c92  # noqa: PLC0415 (heavy imports, only where the join runs)

    work.mkdir(parents=True, exist_ok=True)
    pw = c92._UidPartWriter(work / "uids")
    sp = open(work / "spool.fa", "wb") if spool else None
    seen: dict[bytes, int] = {}  # uid -> length, every contig staged so far
    mag_uids: set[bytes] = set()
    mag_genomes: set[bytes] = set()
    stats: dict[str, Counter] = {s.name: _new_stats() for s in sources}
    records, repeats, left, later_left, left_out, skipped = [], [], [], [], [], []
    small: Counter = Counter()  # (source, member) -> records below 5 kb; bases in small_bp
    small_bp: Counter = Counter()
    gidx = 0
    try:
        for si, src in enumerate(sources):
            st = stats[src.name]
            if src.role == "mag":
                for member, recs in iter_mags(src, skipped):
                    uids: list[bytes] = []
                    body: list[tuple[bytes, bytes]] = []
                    for h, s in recs:
                        st["records_read"] += 1
                        st["bases_read"] += len(s)
                        if not s or not IUPAC.match(s):
                            left_out.append([src.name, member, h.split(None, 1)[0] if h else "", len(s),
                                             "empty_record" if not s else "non_iupac_or_gap"])
                            st["left_out_records"] += 1
                            continue
                        u = ids.contig_uid(s)
                        if u in uids:
                            st["repeat_inside_genome"] += 1
                            continue
                        uids.append(u)
                        body.append((u, s))
                    if not uids:
                        continue
                    g = ids.genome_uid(uids)
                    if g in mag_genomes:
                        repeats.append([src.name, member, "*", g.hex(), "duplicate_genome_uid"])
                        st["repeat_genomes"] += 1
                        continue
                    mag_genomes.add(g)
                    st["genomes"] += 1
                    for u, s in body:
                        records.append([src.name, member, "", u.hex(), len(s), len(s), "insdc_untrimmed", 0, 0,
                                        "linear", gidx, "mag_contig"])
                        mag_uids.add(u)
                        st["contigs"] += 1
                        st["bases"] += len(s)
                        if u not in seen:
                            seen[u] = len(s)
                            pw.add(u, len(s))
                        if sp is not None:
                            sp.write(b">" + u.hex().encode() + b"\t%d\t%d\n" % (gidx, si) + s + b"\n")
                    gidx += 1
                continue
            for member, h, s in iter_unbinned(src, skipped):
                st["records_read"] += 1
                st["bases_read"] += len(s)
                if len(s) < CIRCULAR_MIN_BP:  # no trim lengthens a record: below the lowest floor as read
                    small[(src.name, member)] += 1
                    small_bp[(src.name, member)] += len(s)
                    st["below_5kb_dec60"] += 1
                    st["below_5kb_dec60_bp"] += len(s)
                    continue
                name = h.split(None, 1)[0] if h else ""
                if not IUPAC.match(s):
                    left_out.append([src.name, member, name, len(s), "non_iupac_or_gap"])
                    st["left_out_records"] += 1
                    continue
                c = classify_unbinned(h, s, src.circular_rule)
                if not c["keep"]:
                    st[c["reason"]] += 1
                    st[c["reason"] + "_bp"] += c["length"]
                    if c["reason"] == "below_5kb_dec60":
                        small[(src.name, member)] += 1
                        small_bp[(src.name, member)] += c["length"]
                    else:
                        later_left.append([src.name, member, name, len(s), c["length"], c["dec65"], c["itr"],
                                           c["reason"]])
                    continue
                u = ids.contig_uid(c["seq"])
                topo = "circular" if c["circular"] else "linear"
                st[f"dec65_{c['dec65']}"] += 1
                if c["trim"]:
                    st["dtr_trimmed"] += 1
                if c["itr"]:
                    st["itr"] += 1
                if u in mag_uids:
                    records.append([src.name, member, name, u.hex(), len(s), c["length"], c["dec65"], c["trim"],
                                    c["itr"], topo, -1, "binned_in_stage_mag"])
                    st["binned_in_stage_mag"] += 1
                    st["binned_in_stage_mag_bp"] += c["length"]
                    continue
                if u in seen:
                    repeats.append([src.name, member, name, u.hex(), "duplicate_contig_uid"])
                    st["repeat_contigs"] += 1
                    continue
                seen[u] = c["length"]
                pw.add(u, c["length"])
                records.append([src.name, member, name, u.hex(), len(s), c["length"], c["dec65"], c["trim"],
                                c["itr"], topo, gidx, "candidate"])
                st["contigs"] += 1
                st["bases"] += c["length"]
                st["circular"] += c["circular"]
                if sp is not None:
                    flag = b"c" if c["circular"] else b"l"
                    sp.write(b">" + u.hex().encode() + b"\t%d\t%d\t" % (gidx, si) + flag + b"\n" + c["seq"] + b"\n")
                gidx += 1
    finally:
        if sp is not None:
            sp.close()
    pw.flush()
    for (sname, member), n in sorted(small.items()):
        later_left.append([sname, member, "*", n, small_bp[(sname, member)], "", "", "below_5kb_dec60"])
    return {"parts": pw.parts, "stats": stats, "records": records, "repeats": repeats, "later_left": later_left,
            "left_out": left_out, "skipped": skipped, "seen": seen, "mag_uids": mag_uids}


def ownership(parts, work: Path, root, root_stages, owners: dict, later: dict, threads: int, mem: str) -> dict:
    import c92_ext2_phg2_inputs as c92  # noqa: PLC0415

    return c92._duck_ownership_from_parts(list(parts), Path(root) if root else None, list(root_stages),
                                          {k: Path(v) for k, v in owners.items()},
                                          {k: Path(v) for k, v in later.items()}, work, threads, mem)


# --- the stage ---------------------------------------------------------------------------------------------------


def stage(sources: list[Source], *, stage_name: str, out: Path, work: Path, root=None, root_stages=(),
          owners: dict | None = None, later: dict | None = None, target_bytes: int = TARGET_BYTES,
          threads: int = 2, memory_limit: str = "16GB") -> dict:
    """Stage SOURCES as STAGE_NAME into OUT (written as `OUT.partial`, then renamed); the report."""
    out, work = Path(out), Path(work)
    redistributable = check_redistributable(sources)
    if out.exists():
        raise Refused(f"{out} exists")
    work.mkdir(parents=True, exist_ok=True)
    tmp = work / (out.name + ".partial")
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)
    owners, later = dict(owners or {}), dict(later or {})
    p1 = read_sources(sources, work, spool=True)
    own = ownership(p1["parts"], work, root, root_stages, owners, later, threads, memory_limit)
    owner_of, later_of = own["owners"], own["later"]

    by_gidx: dict[int, list] = {}
    for r in p1["records"]:
        if r[10] >= 0:
            by_gidx.setdefault(r[10], []).append(r)

    writers: dict[str, PartWriter] = {}
    group_src: dict[str, Source] = {}
    for s in sources:
        if s.group in group_src and (group_src[s.group].source_name, group_src[s.group].license) != (
                s.source_name, s.license):
            raise Refused(f"group {s.group}: one source_name and licence per group")
        group_src.setdefault(s.group, s)
        writers.setdefault(s.group, PartWriter(tmp, s.group, target_bytes))

    genomes, shared, held, later_rows = [], [], [], []
    written: set[bytes] = set()
    st_all = p1["stats"]
    held_by: Counter = Counter()
    held_bp: Counter = Counter()
    shared_by: Counter = Counter()

    def _genome_records(lines):
        cur, recs = None, []
        for hdr, seq in lines:
            f = hdr[1:].split(b"\t")
            g = int(f[1])
            if cur is not None and g != cur[0]:
                yield cur, recs
                recs = []
            cur = (g, int(f[2]), f[3] if len(f) > 3 else b"")
            recs.append((bytes.fromhex(f[0].decode()), seq))
        if cur is not None:
            yield cur, recs

    def _spool_lines():
        with open(work / "spool.fa", "rb") as fh:
            while True:
                hdr = fh.readline()
                if not hdr:
                    return
                seq = fh.readline()
                yield hdr.rstrip(b"\n"), seq.rstrip(b"\n")

    for (g, si, flag), recs in _genome_records(_spool_lines()):
        src = sources[si]
        st = st_all[src.name]
        rows = by_gidx[g]
        if src.role == "mag":
            uids = [u for u, _ in recs]
            held_here = [u for u in uids if u in owner_of]
            if len(held_here) == len(uids):
                st["mag_all_contigs_held"] += 1
                st["mag_all_contigs_held_bp"] += sum(len(s) for _, s in recs)
                for r in rows:
                    r[11] = f"mag_all_contigs_held:{owner_of[bytes.fromhex(r[3])]}"
                continue
            for u in held_here:
                shared.append([u.hex(), owner_of[u], len(dict(recs)[u]), src.name])
                shared_by[owner_of[u]] += 1
            for r in rows:
                u = bytes.fromhex(r[3])
                r[11] = f"kept_held_by:{owner_of[u]}" if u in owner_of else "kept"
            new = [(u, s) for u, s in recs if u not in written]
            written.update(u for u, _ in new)
            writers[src.group].write_genome(new)
            genomes.append({"contig_uids": sorted(u.hex() for u in uids), "genetic_code": 11, "kind": "prokaryote",
                            "circular": [], "assembly_quality": "mag_mq"})
            st["kept_genomes"] += 1
            continue
        (u, s), = recs
        r = rows[0]
        if u in owner_of:
            r[11] = f"held_dropped:{owner_of[u]}"
            held.append([u.hex(), owner_of[u], len(s), src.name])
            held_by[owner_of[u]] += 1
            held_bp[owner_of[u]] += len(s)
            st["held_dropped"] += 1
            st["held_dropped_bp"] += len(s)
            continue
        r[11] = "kept"
        if u in later_of:
            later_rows.append([u.hex(), later_of[u], len(s), src.name])
        written.add(u)
        writers[src.group].write_genome([(u, s)])
        circ = flag == b"c"
        genomes.append({"contig_uids": [u.hex()], "genetic_code": 11, "kind": "prokaryote",
                        "circular": [u.hex()] if circ else [], "assembly_quality": "contig"})
        st["kept_genomes"] += 1
        st["kept_contigs"] += 1
        st["kept_bp"] += len(s)
        st["kept_circular"] += circ
    for w in writers.values():
        w.close()
    (work / "spool.fa").unlink()

    for r in p1["records"]:
        if r[11] == "candidate":
            raise Refused(f"record {r[3]} of {r[0]} was not decided")  # every spooled record is decided above

    for s in sources:  # MAG contig totals of the kept MAGs
        if s.role == "mag":
            st_all[s.name]["kept_contigs"] = 0
            st_all[s.name]["kept_bp"] = 0
    seen_mag: set[bytes] = set()
    for r in p1["records"]:
        if r[11].startswith("kept") and r[6] == "insdc_untrimmed":
            u = bytes.fromhex(r[3])
            if u not in seen_mag:
                seen_mag.add(u)
                st_all[r[0]]["kept_contigs"] += 1
                st_all[r[0]]["kept_bp"] += r[5]

    if not genomes:
        shutil.rmtree(tmp)
        raise Refused("nothing to stage")
    (tmp / "genomes.json").write_text(json.dumps(genomes, separators=(",", ":")) + "\n", encoding="utf-8")
    objs = []
    for grp, w in writers.items():
        s = group_src[grp]
        for n in w.names:
            objs.append({"path": str(out / n), "source_name": s.source_name, "source_release": s.source_release,
                         "license": s.license, "redistributable": redistributable, "retrieved_at": s.retrieved_at})
    (tmp / "objects.json").write_text(json.dumps(objs, indent=1) + "\n", encoding="utf-8")
    _tsv(tmp / "records.tsv", ["source", "member", "contig_name", "contig_uid", "raw_length", "staged_length",
                               "dec65_class", "dtr_trim", "itr", "topology", "genome_index", "outcome"],
         p1["records"])
    _tsv(tmp / "repeated_records.tsv", ["source", "member", "contig_name", "uid", "reason"], p1["repeats"])
    _tsv(tmp / "left_out.tsv", ["source", "member", "contig_name", "length", "reason"], p1["left_out"])
    _tsv(tmp / "skipped_members.tsv", ["source", "member", "bytes", "reason"], p1["skipped"])
    _tsv(tmp / "held_dropped.tsv", ["contig_uid", "owner_stage", "length", "source"], held)
    _tsv(tmp / "shared_records.tsv", ["contig_uid", "owner_stage", "length", "source"], shared)
    _tsv(tmp / "later_records.tsv", ["contig_uid", "later_stage", "length", "source"], later_rows)
    with open(tmp / f"{stage_name}_left_for_later.tsv.gz", "wb") as raw, \
            gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=6, mtime=0) as gz:
        txt = io.TextIOWrapper(gz, encoding="utf-8", newline="")
        w = csv.writer(txt, delimiter="\t", lineterminator="\n")
        w.writerow(["source", "member", "contig_name", "raw_length_or_records", "staged_length_or_bases",
                    "dec65_class", "itr", "reason"])
        w.writerows(p1["later_left"])
        txt.flush()
        txt.detach()

    distinct_bp = sum(len_ for len_ in (p1["seen"][u] for u in written))
    shared_bp = sum(r[2] for r in shared)
    report = {
        "stage": stage_name, "redistributable": redistributable, "target_bytes": target_bytes,
        "genomes": len(genomes), "distinct_contigs": len(written), "distinct_bp": distinct_bp,
        "circular_contigs": sum(1 for g in genomes if g["circular"]),
        "held_dropped_contigs": len(held), "held_dropped_bp": sum(held_bp.values()),
        "held_dropped_by": dict(sorted(held_by.items())), "held_dropped_bp_by": dict(sorted(held_bp.items())),
        "shared_mag_contigs": len(shared), "shared_mag_bp": shared_bp, "shared_by": dict(sorted(shared_by.items())),
        "later_contigs": len(later_rows), "later_by": dict(sorted(Counter(r[1] for r in later_rows).items())),
        "net_new_contigs": len(written) - len(shared), "net_new_bp": distinct_bp - shared_bp,
        "owner_stages_compared": [*([] if root is None else list(root_stages)), *owners],
        "later_stages_compared": list(later),
        "objects": [o["path"].rsplit("/", 1)[-1] for o in objs],
        "per_source": {k: dict(sorted(v.items())) for k, v in st_all.items()},
    }
    (tmp / "stage_report.json").write_text(json.dumps(report, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    files = sorted(p.name for p in tmp.iterdir() if p.is_file())
    sums = {f: _sha256(tmp / f) for f in files}
    (tmp / "SHA256SUMS").write_text("".join(f"{sums[f]}  {f}\n" for f in files), encoding="utf-8")
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp.rename(out)
    report["sum_lines"] = [f"SUM={sums[n]} {n}" for n in ("genomes.json", "objects.json", *report["objects"])]
    return report


def measure(sources: list[Source], *, work: Path, root=None, root_stages=(), owners: dict | None = None,
            threads: int = 2, memory_limit: str = "16GB") -> dict:
    """Pass 1 and the join for sources kept out of the stage: what they would bring (no file but the report)."""
    p1 = read_sources(sources, Path(work), spool=False)
    own = ownership(p1["parts"], Path(work), root, root_stages, dict(owners or {}), {}, threads, memory_limit)
    total_c, total_b = len(p1["seen"]), sum(p1["seen"].values())
    held_c = len(own["owners"])
    held_b = sum(p1["seen"][u] for u in own["owners"])
    return {"contigs": total_c, "bp": total_b, "held_contigs": held_c, "held_bp": held_b,
            "net_new_contigs": total_c - held_c, "net_new_bp": total_b - held_b,
            "held_by": own["held_by"], "held_bases": own["held_bases"],
            "per_source": {k: dict(sorted(v.items())) for k, v in p1["stats"].items()}}


def render_conf(*, stage_name: str, inputs: str, sum_lines: list[str], note: str, after: str,
                expect: dict[str, int], header: list[str]) -> str:
    """A stage template (`stage_est.py conf` reads it): the given comment lines, then the keys of card C-94."""
    lines = [f"# {h}" if h else "#" for h in header]
    lines += [f"STAGE={stage_name}", f"NOTE={note}", f"INPUTS={inputs}", *sum_lines,
              "DEPTH=called", "GENECALL_MODE=gv-meta-c25", "CRISPR=yes", f"AFTER={after}"]
    lines += [f"EXPECT=held_by {s} {n} {note}" for s, n in sorted(expect.items())]
    return "\n".join(lines) + "\n"


def auto_root_stages(root: Path) -> list[str]:
    """The root's stages with a `contig_index`, in build order where card C-92 lists it, the rest by name."""
    import c92_ext2_phg2_inputs as c92  # noqa: PLC0415

    have = sorted(p.name.split("=", 1)[1] for p in (Path(root) / "l0seq" / "contig_index").glob("stage=*"))
    order = [*c92.ROOT_STAGES, *c92.R26_11_4_STAGES, *c92.R26_12_1_STAGES]
    known = [s for s in dict.fromkeys(order) if s in have]
    return known + [s for s in have if s not in known]


def _pairs(items: list[str]) -> dict[str, str]:
    out = {}
    for it in items or []:
        k, eq, v = it.partition("=")
        if not eq or not k:
            raise Refused(f"{it!r}: expected NAME=DIR")
        out[k] = v
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("stage", "measure"):
        p = sub.add_parser(name)
        p.add_argument("sources_json")
        p.add_argument("--work", required=True)
        p.add_argument("--root")
        p.add_argument("--root-stages", default="auto")
        p.add_argument("--owner", action="append", default=[])
        p.add_argument("--threads", type=int, default=2)
        p.add_argument("--memory-limit", default="16GB")
        p.add_argument("--report-out")
        if name == "stage":
            p.add_argument("--stage", required=True)
            p.add_argument("--out", required=True)
            p.add_argument("--later", action="append", default=[])
            p.add_argument("--target-bytes", type=int, default=TARGET_BYTES)
    a = ap.parse_args(argv)
    try:
        sources = load_sources(json.loads(Path(a.sources_json).read_text(encoding="utf-8")))
        rs: list[str] = []
        if a.root:
            rs = auto_root_stages(Path(a.root)) if a.root_stages == "auto" else a.root_stages.split(",")
        if a.cmd == "stage":
            rep = stage(sources, stage_name=a.stage, out=Path(a.out), work=Path(a.work), root=a.root, root_stages=rs,
                        owners=_pairs(a.owner), later=_pairs(a.later), target_bytes=a.target_bytes,
                        threads=a.threads, memory_limit=a.memory_limit)
            print("\n".join(rep["sum_lines"]))
        else:
            rep = measure(sources, work=Path(a.work), root=a.root, root_stages=rs, owners=_pairs(a.owner),
                          threads=a.threads, memory_limit=a.memory_limit)
    except (Refused, OSError, ValueError, KeyError, tarfile.TarError, zlib.error) as e:
        print(f"refused: {e}", file=sys.stderr)
        return 2
    if a.report_out:
        Path(a.report_out).write_text(json.dumps(rep, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in rep.items() if k not in ("per_source",)}, sort_keys=True), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
