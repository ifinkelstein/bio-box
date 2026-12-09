"""Card B-86, design phase: the yielding measurement's workload (not part of the package; run in the test image).

    python B-86_yield_bench.py prep --hmm-gz Pfam-A.hmm.gz --seed-gz Pfam-A.seed.gz --out DIR [--n-hmm 800] [--n-seq 100000]
    python B-86_yield_bench.py run --hmms DIR/fg.hmm --seqs DIR/seqs.fa --cpus 16 --label L [--loop]

`prep` writes DIR/fg.hmm (Pfam HMMs 0..n-1, the foreground step), DIR/bg.hmm (HMMs n..2n-1, the backfill) and
DIR/seqs.fa (the first n-seq distinct degapped Pfam seed sequences): real profiles against real proteins, the work a
domain scan does. `run` loads both into memory, times `pyhmmer.hmmsearch` alone, and prints one JSON line (wall
seconds, process CPU seconds, hits). With `--loop` it repeats forever: the saturating background load.
Deterministic: fixed inputs, no seeds.
"""

from __future__ import annotations

import argparse
import gzip
import json
import resource
import sys
import time
from pathlib import Path


def prep(a: argparse.Namespace) -> None:
    import pyhmmer

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    with gzip.open(a.hmm_gz, "rb") as fh, pyhmmer.plan7.HMMFile(fh) as hf:
        fg, bg = open(out / "fg.hmm", "wb"), open(out / "bg.hmm", "wb")
        for i, hmm in enumerate(hf):
            if i >= 2 * a.n_hmm:
                break
            hmm.write(fg if i < a.n_hmm else bg)
        fg.close()
        bg.close()
    seen: set[str] = set()
    n = 0
    with gzip.open(a.seed_gz, "rt", encoding="latin-1") as fh, open(out / "seqs.fa", "w") as fa:
        for ln in fh:
            if not ln.strip() or ln.startswith("#") or ln.startswith("//"):
                continue
            parts = ln.split()
            if len(parts) != 2:
                continue
            seq = "".join(c for c in parts[1].upper() if c.isalpha())
            if len(seq) < 30 or seq in seen:
                continue
            seen.add(seq)
            fa.write(f">s{n}\n{seq}\n")
            n += 1
            if n >= a.n_seq:
                break
    print(json.dumps({"fg_hmms": a.n_hmm, "bg_hmms": a.n_hmm, "seqs": n}))


def run(a: argparse.Namespace) -> None:
    import pyhmmer

    alpha = pyhmmer.easel.Alphabet.amino()
    with pyhmmer.plan7.HMMFile(a.hmms) as hf:
        hmms = list(hf)
    with pyhmmer.easel.SequenceFile(a.seqs, digital=True, alphabet=alpha) as sf:
        seqs = sf.read_block()
    while True:
        r0 = resource.getrusage(resource.RUSAGE_SELF)
        t0 = time.perf_counter()
        hits = sum(len(th) for th in pyhmmer.hmmsearch(hmms, seqs, cpus=a.cpus))
        wall = time.perf_counter() - t0
        r1 = resource.getrusage(resource.RUSAGE_SELF)
        cpu = (r1.ru_utime - r0.ru_utime) + (r1.ru_stime - r0.ru_stime)
        print(json.dumps({"label": a.label, "wall_s": round(wall, 3), "cpu_s": round(cpu, 3), "hits": hits,
                          "hmms": len(hmms), "seqs": len(seqs), "cpus": a.cpus, "end": time.time()}), flush=True)
        if not a.loop:
            return


def main() -> int:
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    pp = sub.add_parser("prep")
    pp.add_argument("--hmm-gz", required=True)
    pp.add_argument("--seed-gz", required=True)
    pp.add_argument("--out", required=True)
    pp.add_argument("--n-hmm", type=int, default=800)
    pp.add_argument("--n-seq", type=int, default=100000)
    pr = sub.add_parser("run")
    pr.add_argument("--hmms", required=True)
    pr.add_argument("--seqs", required=True)
    pr.add_argument("--cpus", type=int, default=16)
    pr.add_argument("--label", default="")
    pr.add_argument("--loop", action="store_true")
    a = p.parse_args()
    prep(a) if a.cmd == "prep" else run(a)
    return 0


if __name__ == "__main__":
    sys.exit(main())
