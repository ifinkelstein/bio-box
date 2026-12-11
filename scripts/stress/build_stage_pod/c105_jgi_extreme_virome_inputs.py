"""Card C-105 (DEC-92, DEC-119, DEC-120, amended 2026-12-11): stage the JGI post-2024 extremophile and virome
metagenome assemblies (`JGI_BONUS_POST2024`, `jgi_portal_post2024_bonus_r26_12`) as two stages, kinds not mixed:

  JGIEXTV1  the virome assemblies (named viral by their JGI manifest), every contig of >= 5 kb a one-contig
            `kind=virus` genome, DEC-65 (1) on each (an exact 20..1,000 bp terminal repeat trimmed once, circular);
  JGIEXTM1  the bulk metagenome assemblies, every contig of >= 5 kb a one-contig `kind=prokaryote` genome, linear and
            whole (DEC-71 (1): gene calls with GENECALL_MODE=gv-meta, as SPX1, LR1 and JLR1).

Both `redistributable: false` (JGI Data Utilization Policy, DEC-80 (3)). Each zip holds one FASTA member and its
`Download_*_File_Manifest.csv`; the member's md5 is checked against the manifest while it is read. Of two versions of
one assembly (identical member md5) the later (higher IMG OID) is kept; a `covtest` subsample assembly is left out when
the full assembly of its sample (same Genome/Metagenome Name) is in the set. A contig in two assemblies is written once
(DEC-27); one an earlier stage holds is staged and counted held (card C-92's bounded DuckDB join). Records are written
`>OID:record` into objects of at most `--part-fasta-bytes` of FASTA (B-82's 2^28 target), so the staged set is its own
B-82 split set.

Subcommands:
    verify   SRC_DIR                         SHA256SUMS of the copied directory, every file
    select   SRC_DIR                         the selection and kinds (manifests only), JSON
    stage    SRC_DIR OUT_ROOT --stage S --kind virus|prokaryote [--inputs-dir DIR] [--work DIR] [--workers N]
             [--part-fasta-bytes N] [--root ROOT --root-stages A,B,..] [--owner NAME=DIR ...] [--threads N]
             [--memory-limit 8GB]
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
import zipfile
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import make_inputs  # noqa: E402
from biobox import ids  # noqa: E402

Refused = make_inputs.Refused

MIN_LEN = 5_000
PART_FASTA_BYTES = 1 << 28  # B-82 Part 1's --target-bytes
GZIP_LEVEL = 6
LINE = 80
SOURCE_NAME = "jgi_portal_post2024_bonus_r26_12"
SOURCE_RELEASE = "jgi_bonus_post2024_extreme_virome_post2024"
LICENSE = "JGI Data Utilization Policy (Unrestricted datasets only; accepted by the PI in JGI Portal on 2026-11-18 and 2026-11-28)"
RETRIEVED_AT = "2026-11-30T09:01:26Z"  # sources.yaml `fetched:` (SHA256SUMS on tower)
GENETIC_CODE = 11  # gv-meta calls codes 11, 4 and 15 per gene (DEC-71 (1))
KINDS = ("virus", "prokaryote")
STEMS = {"JGIEXTV1": "jgiextv1", "JGIEXTM1": "jgiextm1"}

_VIRAL_RE = re.compile(r"(?:^|[^a-z])vir(?:al|us)", re.IGNORECASE)  # "viral", "virus", "_viruses"; not "Environmental"
_VDNA_RE = re.compile(r"vDNA", re.IGNORECASE)
_VI_RE = re.compile(r"^VI_\d+$")
_COVTEST_RE = re.compile(r"covtest", re.IGNORECASE)
_IUPAC = re.compile(rb"^[ACGTURYKMSWBDHVNacgturykmswbdhvn]+$")


def virome_by_name(name: str) -> bool:
    """A virome assembly by its JGI Genome/Metagenome Name: viral/virus, a vDNA library, or the IAREC `VI_n` set."""
    name = (name or "").strip()
    return bool(_VIRAL_RE.search(name) or _VDNA_RE.search(name) or _VI_RE.match(name))


def select_assemblies(rows: list[dict]) -> tuple[list[dict], list[dict]]:
    """Rows (`oid`, `name`, `short_name`, `md5`, ...) to (kept with `kind`, left out with `reason`), both by OID."""
    rows = sorted(rows, key=lambda r: r["oid"])
    left: list[dict] = []
    by_md5: dict[str, list[dict]] = {}
    for r in rows:
        by_md5.setdefault(r["md5"], []).append(r)
    latest = {}
    for grp in by_md5.values():
        keep = max(grp, key=lambda r: r["oid"])
        for r in grp:
            latest[r["oid"]] = keep["oid"]
    rest = []
    for r in rows:
        if latest[r["oid"]] != r["oid"]:
            left.append({**r, "reason": f"earlier_version_of_{latest[r['oid']]}"})
        else:
            rest.append(r)
    full = {}
    for r in rest:
        if not _COVTEST_RE.search(r.get("short_name", "")):
            full.setdefault(r["name"].strip(), r["oid"])
    kept = []
    for r in rest:
        if _COVTEST_RE.search(r.get("short_name", "")) and r["name"].strip() in full:
            left.append({**r, "reason": f"covtest_subsample_of_{full[r['name'].strip()]}"})
        else:
            kept.append(r)
    for r in kept + left:
        r["kind"] = "virus" if virome_by_name(r["name"]) else "prokaryote"
    left.sort(key=lambda r: r["oid"])
    return kept, left


def _zip_meta(zpath: Path) -> dict:
    with zipfile.ZipFile(zpath) as z:
        infos = z.infolist()
        man = [i for i in infos if i.filename.endswith("_File_Manifest.csv")]
        fas = [i for i in infos if not i.filename.endswith(".csv") and not i.filename.endswith("/")]
        if len(man) != 1 or len(fas) != 1:
            raise Refused(f"{zpath.name}: expected one manifest and one FASTA member, found "
                          f"{[i.filename for i in infos]}")
        rows = list(csv.DictReader(io.StringIO(z.read(man[0]).decode("utf-8", "replace"))))
    if len(rows) != 1:
        raise Refused(f"{zpath.name}: manifest has {len(rows)} rows")
    row = rows[0]
    return {
        "oid": zpath.name.split("_")[0],
        "zip": zpath.name,
        "member": fas[0].filename,
        "member_bytes": fas[0].file_size,
        "md5": row.get("md5 checksum", "").strip().lower(),
        "name": row.get("Genome/Metagenome Name", "").strip(),
        "short_name": row.get("Short Organism Name", "").strip(),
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
        h = hashlib.sha256()
        with open(p, "rb") as fh:
            for b in iter(lambda: fh.read(1 << 22), b""):
                h.update(b)
        if h.hexdigest() == want.lower():
            ok += 1
        else:
            bad.append(name)
    return {"files": len(lines), "ok": ok, "bad": sorted(bad), "missing": sorted(missing)}


# --- one assembly: read, check, filter (a worker) ----------------------------------------------------------------


def _iter_member(z: zipfile.ZipFile, member: str, md5):
    with z.open(member) as raw:
        fh = io.BufferedReader(raw, buffer_size=1 << 22)
        hdr, parts = None, []
        for line in fh:
            md5.update(line)
            if line.startswith(b">"):
                if hdr is not None:
                    yield hdr, b"".join(parts)
                hdr = line[1:].split(None, 1)[0].decode("ascii", "replace") if line[1:].strip() else ""
                parts = []
            elif hdr is not None:
                parts.append(line.rstrip(b"\r\n"))
            elif line.strip():
                raise Refused(f"{member}: sequence before the first header")
        if hdr is not None:
            yield hdr, b"".join(parts)


def _filter_assembly(args: tuple) -> dict:
    """Write the assembly's kept records to TMP (`>hdr\\tcircular\\ttrimmed\\tclass\\n` + sequence line); return counts."""
    zpath, member, want_md5, oid, kind, tmp, min_len = args
    if kind == "virus":
        import c78_compact_tower_sets as c78  # noqa: PLC0415
    c = Counter()
    dtr = Counter()
    trims: list[list] = []
    md5 = hashlib.md5()
    with zipfile.ZipFile(zpath) as z, open(tmp, "wb") as out:
        for hdr, seq in _iter_member(z, member, md5):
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
            circ, k, cls = False, 0, "linear"
            if kind == "virus":
                seq, k, cls, circ = c78.dec65(seq, flagged=False)
                tag = "dtr_trimmed_circular" if k else {"long": "dtr_over_1000bp_kept_linear",
                                                         "low_complexity": "dtr_low_complexity_kept_linear"}.get(cls,
                                                                                                                  "linear")
                dtr[tag] += 1
                if k:
                    trims.append([oid, hdr, n, k, len(seq)])
                if len(seq) < min_len:
                    c["below_after_trim_records"] += 1
                    c["below_after_trim_bp"] += len(seq)
                    continue
            c["kept_records"] += 1
            c["kept_bp"] += len(seq)
            out.write(f">{hdr}\t{int(circ)}\t{k}\t{cls}\n".encode("ascii", "replace") + seq + b"\n")
    if md5.hexdigest() != want_md5:
        raise Refused(f"{Path(zpath).name}: member md5 {md5.hexdigest()} differs from the manifest's {want_md5}")
    return {"oid": oid, "counts": dict(c), "dtr": dict(dtr), "trims": trims}


def _read_tmp(tmp: Path):
    with open(tmp, "rb") as fh:
        while True:
            h = fh.readline()
            if not h:
                return
            s = fh.readline().rstrip(b"\n")
            hdr, circ, k, cls = h[1:].rstrip(b"\n").decode("ascii").split("\t")
            yield hdr, int(circ), int(k), cls, s


def _gzip_part(args: tuple) -> None:
    src, dst = args
    with open(src, "rb") as fi, open(dst, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=GZIP_LEVEL, mtime=0) as gz:
            shutil.copyfileobj(fi, gz, 1 << 22)


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def _map(fn, items: list, workers: int) -> list:
    if workers <= 1:
        return [fn(x) for x in items]
    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("fork")) as ex:
        return list(ex.map(fn, items))


def _write_tsv(path: Path, head: list[str], rows) -> None:
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)


def stage_jgi(
    *,
    zips: list[Path],
    stage: str,
    kind: str,
    out_root: Path,
    inputs_dir: Path | None = None,
    work: Path,
    workers: int = 1,
    part_fasta_bytes: int = PART_FASTA_BYTES,
    min_len: int = MIN_LEN,
    root: Path | None = None,
    root_stages: list[str] | tuple = (),
    owner_inputs: dict[str, Path] | None = None,
    threads: int = 1,
    memory_limit: str = "8GB",
) -> dict:
    """Stage the assemblies of KIND among ZIPS as STAGE in OUT_ROOT/STAGE (written as STAGE.tmp, then renamed)."""
    if kind not in KINDS:
        raise Refused(f"kind {kind!r}: expected one of {KINDS}")
    out_root, work = Path(out_root), Path(work)
    final = out_root / stage
    tmpdir = out_root / f"{stage}.tmp"
    inputs_dir = Path(inputs_dir) if inputs_dir is not None else final
    if final.exists() or tmpdir.exists():
        raise Refused(f"{final} or {tmpdir} exists")
    stem = STEMS.get(stage, stage.lower())
    metas = [_zip_meta(Path(z)) for z in zips]
    paths = {m["oid"]: Path(z) for m, z in zip(metas, zips)}
    kept_all, left_all = select_assemblies(metas)
    kept = [r for r in kept_all if r["kind"] == kind]
    left_asm = [r for r in left_all if r["kind"] == kind]
    if not kept:
        raise Refused(f"{stage}: no {kind} assembly in the set")
    work.mkdir(parents=True, exist_ok=True)
    rec_dir = work / "records"
    rec_dir.mkdir(exist_ok=True)
    tasks = sorted(
        ((str(paths[r["oid"]]), r["member"], r["md5"], r["oid"], kind, str(rec_dir / f"{r['oid']}.rec"), min_len)
         for r in kept),
        key=lambda t: (-Path(t[0]).stat().st_size, t[3]),
    )
    try:
        res = {r["oid"]: r for r in _map(_filter_assembly, tasks, workers)}
        tmpdir.mkdir(parents=True)
        part_dir = work / "parts"
        if part_dir.exists():
            shutil.rmtree(part_dir)
        part_dir.mkdir()

        seen: dict[bytes, str] = {}
        rec_rows, rep_rows = [], []
        parts: list[Path] = []
        cur, cur_bytes = None, 0
        distinct_bp = 0
        circular = 0
        uid_buf, uid_lens = bytearray(), []
        gj_tmp = tmpdir / "genomes.json"
        with open(gj_tmp, "w", encoding="utf-8") as gj:
            gj.write("[")
            first = True
            for r in kept:
                for hdr, circ, k, cls, seq in _read_tmp(rec_dir / f"{r['oid']}.rec"):
                    name = f"{r['oid']}:{hdr}"
                    uid = ids.contig_uid(seq)
                    if uid in seen:
                        rep_rows.append([r["oid"], hdr, uid.hex(), seen[uid]])
                        continue
                    seen[uid] = name
                    body = b">" + name.encode("ascii", "replace") + b"\n" + b"".join(
                        seq[i : i + LINE] + b"\n" for i in range(0, len(seq), LINE))
                    if cur is None or (cur_bytes and cur_bytes + len(body) > part_fasta_bytes):
                        if cur is not None:
                            cur.close()
                        parts.append(part_dir / f"{stem}.part-{len(parts):05d}.fna")
                        cur, cur_bytes = open(parts[-1], "wb"), 0
                    cur.write(body)
                    cur_bytes += len(body)
                    uhex = uid.hex()
                    gj.write(("" if first else ",\n") + json.dumps({
                        "contig_uids": [uhex], "genetic_code": GENETIC_CODE, "kind": kind,
                        "circular": [uhex] if circ else [], "assembly_quality": "contig"}, separators=(",", ":")))
                    first = False
                    uid_buf += uid
                    uid_lens.append(len(seq))
                    distinct_bp += len(seq)
                    circular += circ
                    rec_rows.append([name, r["oid"], uhex, len(seq), circ, k, cls, parts[-1].name + ".gz"])
            gj.write("\n]\n")
        if cur is not None:
            cur.close()
        if not seen:
            raise Refused(f"{stage}: no contig of >= {min_len} bp")
        # the gzip workers are forked before pyarrow and duckdb are imported (no threads to copy)
        _map(_gzip_part, [(str(p), str(tmpdir / (p.name + ".gz"))) for p in parts], workers)
        for p in parts:
            p.unlink()
        import c92_ext2_phg2_inputs as c92  # noqa: PLC0415 (pyarrow and duckdb, for the owner join)

        uid_dir = work / "uids"
        if uid_dir.exists():
            shutil.rmtree(uid_dir)
        pw = c92._UidPartWriter(uid_dir)
        for i, ln in enumerate(uid_lens):
            pw.add(bytes(uid_buf[16 * i : 16 * i + 16]), ln)
        pw.flush()
        del uid_buf, uid_lens

        own = c92._duck_ownership_from_parts(pw.parts, Path(root) if root else None, list(root_stages),
                                             dict(owner_inputs or {}), {}, work, threads, memory_limit)
        held_rows = []
        lens = {bytes.fromhex(row[2]): row[3] for row in rec_rows}
        for uid in sorted(own["owners"]):
            held_rows.append([uid.hex(), own["owners"][uid], lens[uid]])

        objs = [{"path": str(inputs_dir / (p.name + ".gz")), "source_name": SOURCE_NAME,
                 "source_release": SOURCE_RELEASE, "license": LICENSE, "redistributable": False,
                 "retrieved_at": RETRIEVED_AT} for p in parts]
        (tmpdir / "objects.json").write_text(json.dumps(objs, indent=2) + "\n", encoding="utf-8")

        _write_tsv(tmpdir / "records.tsv",
                   ["record", "oid", "contig_uid", "length", "circular", "bases_trimmed", "dtr_class", "object"],
                   rec_rows)
        _write_tsv(tmpdir / "repeated_records.tsv", ["oid", "record", "contig_uid", "first_record"], rep_rows)
        _write_tsv(tmpdir / "shared_records.tsv", ["contig_uid", "owner_stage", "length"], held_rows)
        trims = sorted((t for r in res.values() for t in r["trims"]), key=lambda t: (t[0], t[1]))
        _write_tsv(tmpdir / "dtr_trims.tsv", ["oid", "record", "length_before", "bases_trimmed", "length_after"],
                   trims)
        left_rows = []
        for r in left_asm:
            left_rows.append([r["oid"], r["short_name"], r["name"], r["reason"], "", "", r["member_bytes"]])
        for r in kept:
            cnt = res[r["oid"]]["counts"]
            for reason, key in (("below_5kb", "below"), ("below_5kb_after_dtr_trim", "below_after_trim"),
                                ("non_iupac", "non_iupac")):
                if cnt.get(f"{key}_records"):
                    left_rows.append([r["oid"], r["short_name"], r["name"], reason, cnt[f"{key}_records"],
                                      cnt[f"{key}_bp"], ""])
        left_rows.sort(key=lambda x: (x[0], x[3]))
        _write_tsv(tmpdir / "left_out.tsv",
                   ["oid", "short_name", "name", "reason", "records", "bases", "member_bytes"], left_rows)
        asm_rows = []
        for r in kept:
            cnt = res[r["oid"]]["counts"]
            asm_rows.append([r["oid"], r["zip"], r["member"], r["md5"], r["short_name"], r["name"], kind,
                             cnt.get("records", 0), cnt.get("bp", 0), cnt.get("kept_records", 0),
                             cnt.get("kept_bp", 0)])
        _write_tsv(tmpdir / "assemblies.tsv",
                   ["oid", "zip", "member", "member_md5", "short_name", "name", "kind", "records", "bases",
                    "kept_records", "kept_bases"], asm_rows)

        held_c = Counter(st for _, st, _ in held_rows)
        held_b = Counter()
        for _, st, ln in held_rows:
            held_b[st] += ln
        tot = Counter()
        dtr = Counter()
        for r in res.values():
            tot.update(r["counts"])
            dtr.update(r["dtr"])
        report = {
            "stage": stage,
            "kind": kind,
            "assemblies_staged": [r["oid"] for r in kept],
            "assemblies_left_out": {r["oid"]: r["reason"] for r in left_asm},
            "records_read": tot["records"],
            "bases_read": tot["bp"],
            "records_kept": tot["kept_records"],
            "below_5kb_records": tot["below_records"],
            "below_5kb_bp": tot["below_bp"],
            "below_5kb_after_trim_records": tot["below_after_trim_records"],
            "non_iupac_records": tot["non_iupac_records"],
            "repeated_records": len(rep_rows),
            "distinct_contigs": len(seen),
            "distinct_bp": distinct_bp,
            "circular_contigs": circular,
            "dtr": dict(sorted(dtr.items())),
            "held_by": dict(sorted(held_c.items())),
            "held_bases": dict(sorted(held_b.items())),
            "net_new_contigs": len(seen) - len(held_rows),
            "net_new_bp": distinct_bp - sum(held_b.values()),
            "owner_stages_compared": [*list(root_stages), *list(owner_inputs or {})],
            "objects": len(parts),
            "part_fasta_bytes": part_fasta_bytes,
            "redistributable": False,
        }
        names = ["genomes.json", "objects.json", *[p.name + ".gz" for p in parts]]
        report["sum_lines"] = [[_sha256(tmpdir / n), n] for n in names]
        (tmpdir / "stage_report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        files = sorted(p.name for p in tmpdir.iterdir() if p.is_file())
        (tmpdir / "SHA256SUMS").write_text("".join(f"{_sha256(tmpdir / n)}  {n}\n" for n in files), encoding="utf-8")
        os.rename(tmpdir, final)
        return report
    except BaseException:
        shutil.rmtree(tmpdir, ignore_errors=True)
        raise


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    v = sub.add_parser("verify")
    v.add_argument("src")
    s = sub.add_parser("select")
    s.add_argument("src")
    t = sub.add_parser("stage")
    t.add_argument("src")
    t.add_argument("out_root")
    t.add_argument("--stage", required=True)
    t.add_argument("--kind", required=True, choices=KINDS)
    t.add_argument("--inputs-dir")
    t.add_argument("--work", required=True)
    t.add_argument("--workers", type=int, default=1)
    t.add_argument("--part-fasta-bytes", type=int, default=PART_FASTA_BYTES)
    t.add_argument("--root")
    t.add_argument("--root-stages", default="")
    t.add_argument("--owner", action="append", default=[], help="NAME=DIR with genomes.json, in build order")
    t.add_argument("--threads", type=int, default=1)
    t.add_argument("--memory-limit", default="8GB")
    a = ap.parse_args(argv)
    src = Path(a.src)
    zips = sorted((src / "zips").glob("*.zip"))
    if a.cmd == "verify":
        rep = verify_sha256sums(src)
        print(json.dumps(rep, indent=2))
        return 0 if rep["ok"] == rep["files"] else 1
    if a.cmd == "select":
        kept, left = select_assemblies([_zip_meta(z) for z in zips])
        print(json.dumps({"kept": kept, "left": left}, indent=1))
        return 0
    owners = {}
    for item in a.owner:
        k, d = item.split("=", 1)
        owners[k] = Path(d)
    rep = stage_jgi(zips=zips, stage=a.stage, kind=a.kind, out_root=Path(a.out_root),
                    inputs_dir=Path(a.inputs_dir) if a.inputs_dir else None, work=Path(a.work), workers=a.workers,
                    part_fasta_bytes=a.part_fasta_bytes, root=Path(a.root) if a.root else None,
                    root_stages=[x for x in a.root_stages.split(",") if x], owner_inputs=owners, threads=a.threads,
                    memory_limit=a.memory_limit)
    print(json.dumps({k: v for k, v in rep.items() if k != "sum_lines"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
