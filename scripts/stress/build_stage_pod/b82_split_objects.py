"""Card B-82: cut a staged input directory's FASTA objects into many objects, so that ingest runs in parallel batches.

    python b82_split_objects.py SRC_DIR DST_DIR --target-bytes N [--threads T]

Card B-30's batched ingest cuts a stage only at source-object boundaries (`store.pass1_shards`, `store._batches`), and
most staged sets hold one or a few `.fna.gz` objects. This writes a copy of SRC_DIR (`genomes.json`, `objects.json`,
its FASTA objects and any other file) into DST_DIR in which every FASTA object of more than N decompressed bytes is
written as `<name>.part-<k>.fna.gz` objects (`<name>` is its file name less `.gz` and a FASTA suffix; k from 00000):

- cut only between records, and only where no genome of `genomes.json` has records on both sides (a genome's records
  stay together and in order, with whatever records lie between them; two genomes that share a contig, DEC-27, stay
  together). Records of a contig in no genome are kept together by contig_uid in the same way. Blocks that cannot be
  cut are packed in order into objects of at most N bytes; a block larger than N is an object of its own;
- the records in their original order: the new objects, decompressed and concatenated in `objects.json`'s order, are
  the original's bytes exactly (blank lines before the first header go with the first part);
- an object of at most N bytes, or one whose records form one block, is copied as it is (so a directory already
  split is left unchanged).

Records are found as ingest's reader finds them (`biobox.fasta.iter_records`: a record starts at each line that
begins with `>`; blank lines are dropped; CR before LF is folded) and keyed by `biobox.ids.contig_uid`. Each object is
read twice (to cut, then to write); one record is held at a time, plus two integers per record of the object.

`objects.json` names each new object where the original was named (the same directory part of `path`, absolute or
relative; every other field unchanged), in part order at the original's place; it is copied as it is when no object
was cut. An object is found in SRC_DIR by the file name of its `path` (the conf's `SUM=` convention: the files of
INPUTS by name). `genomes.json` names no object and is copied as it is, as is every other file. New objects are gzip
at level `GZIP_LEVEL` with mtime 0 and no file name in the header: the same input gives the same bytes on a second
run and at any `--threads` (objects are cut in parallel processes; the output does not depend on their order).

DST_DIR must not exist: the copy is made in `DST_DIR.partial` and renamed into place at the end. `SHA256SUMS` lists
every file of DST_DIR but itself (`sha256sum -c` format, by relative path); the `SUM=` lines of a stage conf
(`genomes.json`, `objects.json`, then each object in `objects.json`'s order) are printed on stdout, a JSON summary on
stderr. Exit 0; 2 on a usage error or a refusal (nothing is left behind but `DST_DIR.partial`, removed).
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import multiprocessing
import re
import shutil
import sys
from array import array
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from biobox import ids

GZIP_LEVEL = 6  # as the store's BGZF shards (store.BGZF_LEVEL); fixed, so the bytes are reproducible
CHUNK = 1 << 22  # bytes read at a time
FASTA_SUFFIXES = (".fna", ".fa", ".fasta", ".fas", ".ffn", ".fsa")
_STRIPPED = re.compile(rb"[ \t\r\x0b\x0c]")  # bytes `bytes.strip()` removes, but the LF the fast path handles
_KEY: dict[bytes, int] = {}  # contig_uid -> its genomes' component (set before the workers fork)


class Refused(ValueError):
    """An input the split cannot take."""


def _open(path: Path):
    return gzip.open(path, "rb") if str(path).endswith(".gz") else open(path, "rb")  # as biobox.fasta._open


def raw_records(fh, chunk: int = CHUNK):
    """The stream cut at the start of every line that begins with `>`: first the bytes before the first such line
    (possibly empty), then each record's bytes, its header line through the byte before the next header line. The
    items concatenated are the stream, byte for byte."""
    pieces: list[bytes] = []
    at_line_start = True
    while True:
        data = fh.read(chunk)
        if not data:
            break
        cuts = [0] if at_line_start and data[:1] == b">" else []
        i = data.find(b"\n>")
        while i != -1:
            cuts.append(i + 1)
            i = data.find(b"\n>", i + 1)
        pos = 0
        for c in cuts:
            pieces.append(data[pos:c])
            yield b"".join(pieces)
            pieces, pos = [], c
        pieces.append(data[pos:])
        at_line_start = data.endswith(b"\n")
    yield b"".join(pieces)


def record_seq(rec: bytes) -> bytes:
    """The sequence `fasta.iter_records` reads from a record's bytes: its lines after the header, each without its
    trailing CR/LF, whitespace-only lines dropped."""
    nl = rec.find(b"\n")
    if nl == -1:
        return b""
    body = rec[nl + 1:]
    if not _STRIPPED.search(body):
        return body.replace(b"\n", b"")
    return b"".join(ln.rstrip(b"\r") for ln in body.split(b"\n") if ln.strip())


def components(genomes: list[dict]) -> dict[bytes, int]:
    """contig_uid -> the least index of the genomes joined to its genome by shared contigs (union-find)."""
    parent = list(range(len(genomes)))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    first: dict[bytes, int] = {}
    for gi, g in enumerate(genomes):
        for h in g["contig_uids"]:
            u = bytes.fromhex(h)
            j = first.setdefault(u, gi)
            a, b = find(gi), find(j)
            if a != b:
                parent[max(a, b)] = min(a, b)
    return {u: find(g) for u, g in first.items()}


def scan(path: Path) -> tuple[int, array, array]:
    """Pass 1: the bytes before the first header, and per record its bytes and its key (the genomes' component, or
    for a contig in no genome a key of its own by contig_uid)."""
    sizes, keys = array("q"), array("q")
    own: dict[bytes, int] = {}
    with _open(path) as fh:
        it = raw_records(fh)
        prefix = next(it)
        if prefix.strip():
            raise Refused(f"{path}: sequence before the first header (ingest refuses the file)")
        for rec in it:
            u = ids.contig_uid(record_seq(rec))
            k = _KEY.get(u)
            if k is None:
                k = own.setdefault(u, -1 - len(own))
            sizes.append(len(rec))
            keys.append(k)
    return len(prefix), sizes, keys


def cut(prefix: int, sizes: array, keys: array, target: int) -> list[tuple[int, int, int]]:
    """The objects as (first record, end record, bytes): blocks end where every key seen so far has had its last
    record; blocks are packed in order into objects of at most `target` bytes (a larger block alone)."""
    last: dict[int, int] = {}
    for i, k in enumerate(keys):
        last[k] = i
    parts: list[list[int]] = []
    reach, start, acc = -1, 0, prefix
    for i, (s, k) in enumerate(zip(sizes, keys)):
        reach = max(reach, last[k])
        acc += s
        if reach == i:
            if parts and parts[-1][2] + acc <= target:
                parts[-1][1], parts[-1][2] = i + 1, parts[-1][2] + acc
            else:
                parts.append([start, i + 1, acc])
            start, acc = i + 1, 0
    if not parts:
        parts.append([0, 0, prefix])
    return [tuple(p) for p in parts]


def stem(name: str) -> str:
    s = name.removesuffix(".gz")
    for suf in FASTA_SUFFIXES:
        if s.endswith(suf):
            return s[: -len(suf)]
    return s


def part_name(name: str, k: int) -> str:
    return f"{stem(name)}.part-{k:05d}.fna.gz"


def split_object(src: Path, out: Path, target: int) -> dict:
    """Cut one object into `out` (or copy it there as it is); its report."""
    prefix, sizes, keys = scan(src)
    total = prefix + sum(sizes)
    rep = {"object": src.name, "records": len(sizes), "fasta_bytes": total}
    parts = cut(prefix, sizes, keys, target) if total > target else [(0, len(sizes), total)]
    if len(parts) == 1:
        shutil.copyfile(src, out / src.name)
        return {**rep, "parts": [{"name": src.name, "records": len(sizes), "fasta_bytes": total}]}
    rep["parts"] = []
    with _open(src) as fh:
        it = raw_records(fh)
        head = next(it)
        for k, (a, b, n) in enumerate(parts):
            name = part_name(src.name, k)
            with open(out / name, "wb") as raw, \
                    gzip.GzipFile(filename="", mode="wb", compresslevel=GZIP_LEVEL, fileobj=raw, mtime=0) as gz:
                if k == 0:
                    gz.write(head)
                for i in range(a, b):
                    rec = next(it)
                    if len(rec) != sizes[i]:
                        raise Refused(f"{src}: record {i + 1} changed between the two reads")
                    gz.write(rec)
            rep["parts"].append({"name": name, "records": b - a, "fasta_bytes": n})
        if next(it, None) is not None:
            raise Refused(f"{src}: more records than in the first read")
    return rep


def _work(args: tuple[str, str, int]) -> dict:
    src, out, target = args
    return split_object(Path(src), Path(out), target)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(CHUNK), b""):
            h.update(b)
    return h.hexdigest()


def split_dir(src: Path, dst: Path, target: int, threads: int = 1) -> tuple[list[str], dict]:
    """The split (module docstring) of `src` into `dst`; the `SUM=` lines and the summary."""
    global _KEY
    src, dst = Path(src).resolve(), Path(dst).resolve()
    if target < 1:
        raise Refused(f"--target-bytes {target}: must be at least 1")
    if dst.exists():
        raise Refused(f"{dst} exists: the split writes a new directory")
    tmp = dst.with_name(dst.name + ".partial")
    if tmp.exists():
        raise Refused(f"{tmp} exists (a run that did not finish?): remove it first")
    objs_text = (src / "objects.json").read_text()
    objs = json.loads(objs_text)
    names = [Path(o["path"]).name for o in objs]
    if len(set(names)) != len(names):
        raise Refused("objects.json names a file twice")
    for n in names:
        if not (src / n).is_file():
            raise Refused(f"object {n} is not a file of {src}")
    _KEY = components(json.loads((src / "genomes.json").read_text()))
    tmp.mkdir(parents=True)
    try:
        jobs = [(str(src / n), str(tmp), target) for n in names]
        if threads > 1 and len(jobs) > 1:
            with ProcessPoolExecutor(min(threads, len(jobs)), mp_context=multiprocessing.get_context("fork")) as ex:
                reps = list(ex.map(_work, jobs))
        else:
            reps = [_work(j) for j in jobs]
        new_objs, written = [], set()
        for o, rep in zip(objs, reps):
            parent = Path(o["path"]).parent
            for p in rep["parts"]:
                written.add(p["name"])
                new_objs.append({**o, "path": p["name"] if str(parent) == "." else str(parent / p["name"])})
        split_any = any(len(r["parts"]) > 1 for r in reps)
        for f in sorted(src.rglob("*")):
            rel = f.relative_to(src).as_posix()
            if not f.is_file() or rel in names or rel == "SHA256SUMS" or (rel == "objects.json" and split_any):
                continue
            if rel in written:
                raise Refused(f"{rel}: a new object's name is a file of {src} already")
            (tmp / rel).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(f, tmp / rel)
        if split_any:
            (tmp / "objects.json").write_text(json.dumps(new_objs, indent=1) + "\n")
        files = sorted(p.relative_to(tmp).as_posix() for p in tmp.rglob("*") if p.is_file())
        sums = {rel: sha256(tmp / rel) for rel in files}
        (tmp / "SHA256SUMS").write_text("".join(f"{h}  {rel}\n" for rel, h in sums.items()))
        tmp.rename(dst)
    except BaseException:
        shutil.rmtree(tmp, ignore_errors=True)
        raise
    lines = [f"SUM={sums[n]} {n}" for n in ("genomes.json", "objects.json", *(Path(o["path"]).name for o in new_objs))]
    summary = {"src": str(src), "dst": str(dst), "target_bytes": target, "objects_in": len(objs),
               "objects_out": len(new_objs), "objects": reps}
    return lines, summary


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("src")
    ap.add_argument("dst")
    ap.add_argument("--target-bytes", type=int, required=True, help="decompressed bytes per new object, at most")
    ap.add_argument("--threads", type=int, default=1, help="objects cut at once (processes)")
    a = ap.parse_args(argv)
    try:
        lines, summary = split_dir(Path(a.src), Path(a.dst), a.target_bytes, max(1, a.threads))
    except (Refused, OSError, ValueError, KeyError) as e:
        print(f"refused: {e}", file=sys.stderr)
        return 2
    print("\n".join(lines))
    print(json.dumps(summary, sort_keys=True), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
