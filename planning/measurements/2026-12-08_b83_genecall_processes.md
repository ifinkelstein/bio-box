# Gene calling of MAGs in worker processes, 2026-12-08 (card B-83)

Every number here is *measured* on wilkcomp02 (112 CPUs; load average about 30 from other users during the runs) on
2026-12-08, through `scripts/pod_pytest.sh B-83 <script> -s -q` (the test image `bio-box-test_faec1f4.sif`, Python
3.14.10 with the GIL enabled: `sys._is_gil_enabled()` true, `Py_GIL_DISABLED` 0; 32 GB scope, `nice 19`, at most 16
workers), unless it is labelled *derived* or *estimate*. The scripts are described in the appendix; they are not in the
repository (the card lists no script file). "Wall" is the whole `genecall.run` call (genome input, calling, `_publish`);
"CPU" is `getrusage` of the test process and of its waited-for children (the worker processes); "cores" is CPU over wall.

## Why

On OCI (`oci_bm_opt3`, 72 threads), `GRARE1`'s `stage genecall --workers 72` used 141.74 CPU-min in 44 min of wall
time, about 3.2 cores (*measured* by the orchestrating session, `r26.12.1` wave, 2026-12-08; estimate 188.562 CPU-min;
card B-83). `GRARE1` is 4,779 MAGs, 1,659,970 contigs, 11,582,612,217 bp (*measured*, card C-75,
`planning/CATALOG_GOAL.md`): about 347 contigs of about 7.0 kb per genome (*derived*). Every genome is at least
`THREAD_MIN_BASES` (10 kb), so card B-32's routing called each in a thread of the calling process, whose calling thread
read each genome's sequences itself before handing it on.

## The fixture

`tests/r2/test_b83_genecall_long_in_processes.py::mag_world`: prokaryote genomes (single mode, code 4) built from copies
of the micro-S0 *M. genitalium* chromosome, each copy with seeded point substitutions (0.2% of bases) and a seeded
rotation, end to end to the genome's length, then cut into contigs of lognormal length (median 5 kb, sigma 0.8, clipped
to 1.5 to 60 kb; mean about 6.9 kb, *derived*), so the genes are real and no contig repeats. Fixed seeds.

| Name | Genomes | Sizes | Contigs | Bases | Seed |
|---|---|---|---|---|---|
| `mag24` | 24 | 1 to 5 Mbp | 11,633 | 80,027,314 | 20261208 |
| `mag64` | 64 | 1 to 3 Mbp | 18,036 | 123,806,545 | 20261209 |
| `complete32` | 32 | 1 to 5 Mbp, one contig each | 32 | 100,764,123 | 20261210 |
| `complete3` | 3 | 0.2 to 0.6 Mbp, one contig each | 3 | 1,222,723 | 20261211 |

## Step 1: the cause, before any change (tree `task/B-83` at `54fcd94`, the code of `plan/task-cards` `bbc3652`)

### Where one thread's time goes (`mag24`, 1 worker, every function timed by wrapping it; `b83_profile.py`)

| Part | wall s | share of 71.86 s |
|---|---|---|
| `train` (single mode, inside `_finder`) | 50.61 | 70.4% |
| `find_genes`, 11,633 calls | 10.01 | 13.9% |
| per-gene Python in `_call` (`translate`, the dicts; `_call` 61.68 less the two above) | 1.06 | 1.5% |
| `_rows` itself (uids, Arrow arrays; 68.41 less `_call` and `_sequences`) | 0.67 | 0.9% |
| `_sequences` (reading the genome's contigs from the store) | 6.06 | 8.4% |
| `ContigOwners.owner` + `_genome_bases` (one key lookup each per contig) | 0.62 + 0.62 | 1.7% |
| scratch writes (`_Scratch.add`) | 0.11 | 0.2% |
| `_publish` (sort and write) | 1.42 | 2.0% |

Per contig the read costs 0.52 ms and the two lookups 0.11 ms (*derived*: 6.06 s and 1.24 s over 11,633 contigs).

### Which parts hold the GIL (`b83_profile.py`, `b83_probe2.py`)

A pure-Python counting loop runs in the main thread for 1.5 s alone and then while another thread repeats the part;
the ratio of its counts says how much the part lets other Python run (1.0: it never holds the GIL against it).

| Part repeated in the other thread | ratio |
|---|---|
| control: a pure-Python loop | 0.348, 0.292 (two runs) |
| `GeneFinder(meta=False).train(...)` on one genome (372 contigs) | 1.227 |
| `find_genes` over the same contigs | 1.072 |
| `_call` + `_rows` of that genome | 1.052 |
| `_sequences` of that genome | 1.027, 0.943, 1.048 (three runs) |

So pyrodigal's `train` releases the GIL, as `find_genes` does: 84% of the work (the two above) runs outside it. A read
lets other threads run too (it spends its time in zlib and pyarrow calls, which release the GIL), but it must take the
GIL back after each such call, and it is then slowed by the threads it feeds (`b83_probe3.py`; one genome of 158
contigs, median of 5 reads):

| Caller's read of one genome | wall | per contig (*derived*) |
|---|---|---|
| alone | 70.5 ms | 0.45 ms |
| beside 4 threads repeatedly calling other genomes | 119.3 ms | 0.75 ms |
| beside 16 such threads | 187.3 ms | 1.19 ms |

### What bounds the thread route

| `mag24`, route as before (unprofiled) | wall | CPU-min | cores |
|---|---|---|---|
| 1 worker | 74.26 s | 1.241 | 1.00 |
| 4 workers | 25.68 s | 1.392 | 3.25 |
| 16 workers | 16.57 s | 1.563 | 5.66 |

At 16 workers (profiled) the caller spent 9.45 s of the 16.27 s wall reading sequences (7.62 s of it on the CPU), one
genome after another, before each genome could start. Counterfactuals at 16 workers (`b83_probe2.py`): the reads moved
into the worker threads, each thread with its own `SeqStore`, 18.02 s (no gain: parallel reads in threads do not
scale); every sequence read before the timed region, 10.30 s; every genome a batch alone in a worker process (each
reads its own sequences), 13.00 s.

On more genomes (`mag64`, `b83_probe3.py`, unprofiled):

| `mag64` | wall | CPU-min | cores | caller's reads (wall / CPU s) |
|---|---|---|---|---|
| threads, 1 worker | 114.27 s | 1.896 | 1.00 | 10.02 / 9.97 |
| threads, 4 workers | 36.81 s | 2.154 | 3.51 | 12.83 / 12.00 |
| threads, 16 workers | 20.57 s | 2.291 | 6.68 | 13.99 / 11.52 |
| processes, 4 workers | 34.36 s | 2.161 | 3.77 | none |
| processes, 16 workers | 14.80 s | 2.889 | 11.71 | none |

**The cause**: GIL-bound work in the calling process. The calling thread reads every MAG's sequences, a few hundred
contigs each, one genome at a time; that read takes the GIL back after every zlib and pyarrow call and slows as the
calling threads multiply (0.45 to 1.19 ms a contig from 0 to 16 busy threads), so the caller, not the calls, sets the
pace: the threads route saturates near 6 to 7 cores on 16 workers. The per-gene Python the card also named is small
(rows and translation 2.4% of one thread's time) and `train` and `find_genes` release the GIL. On `GRARE1` the same
bound gives 0.552 s of caller time per genome, about 1.59 ms per contig (*derived*: 44 min x 60 / 4,779 genomes, over
347 contigs), and 3.2 cores (*derived*: 1.78 CPU-s per genome, 141.74 x 60 / 4,779, over 0.552 s), which is what OCI
recorded.

## Step 1b: where threads win (`b83_probe4.py`)

| Fixture, workers | threads: wall, CPU-min | processes: wall, CPU-min |
|---|---|---|
| `complete32`, 1 | 90.61 s, 1.514 | (same path) |
| `complete32`, 4 | 26.44 s, 1.632 | 28.47 s, 1.771 |
| `complete32`, 16 | 10.51 s, 1.743 | 13.30 s, 2.480 |
| `complete3`, 4 (three runs) | 0.92, 0.81, 0.96 s | 2.80, 3.00, 2.97 s |

A worker process's start (interpreter, imports, store), from `_Workers` with an empty batch: 2.34 CPU-s for 1, 9.01
for 4, 43.44 for 16 (2.25 to 2.72 CPU-s each), 2.2 to 3.0 s of wall. A complete genome costs the caller one read, so
threads keep up and win by the start they save.

## The change (`src/biobox/l1/genecall.py`, `b55bbde`)

`_called`: a long genome (at least `THREAD_MIN_BASES`) goes to a worker thread only when it has at most
`THREAD_MAX_CONTIGS` contigs; a long genome of more contigs is sent to a worker process as a batch alone, where the
process reads its own sequences from its own `SeqStore` (`_Workers`, as batches of short genomes already were). Short
genomes, `_batches`, `_Workers` and the one-worker path are unchanged; the output is sorted by `_publish` as before.

**The rule, `THREAD_MAX_CONTIGS = 8`** (*derived*): threads keep W workers busy while the caller's reads of a genome,
n contigs at about 1.6 ms each with 72 busy threads (the `GRARE1` figure above), take at most 1/W of its calling, 0.92
us a base in single mode (*derived*: 113.76 CPU-s over 123.8 Mbp, `mag64`, one thread). For a genome of 1 Mbp at
W = 72: n <= 0.92 s / (72 x 1.6 ms) = 8. A complete genome (a chromosome and a few plasmids) stays in a thread, as
since card B-32; every MAG of `GRARE1` (347 contigs on average) goes to a process. Genomes of 2 to 8 contigs were not
measured on either route.

## After (tree `task/B-83` at `b55bbde`; `b83_after.py`)

The old route is this code with `THREAD_MAX_CONTIGS` raised to 10^9, run in the same session.

| Fixture, workers | old route: wall, CPU-min, cores | new route: wall, CPU-min, cores |
|---|---|---|
| `mag24`, 1 | 63.41 s, 1.062, 1.01 (same path) | |
| `mag24`, 4 | 25.26 s, 1.370, 3.25 | 24.09 s, 1.455, 3.62 |
| `mag24`, 16 | 16.29 s, 1.437, 5.29 | **11.91 s, 1.976, 9.95** |
| `mag64`, 1 | 100.22 s, 1.676, 1.00 (same path) | |
| `mag64`, 4 | 35.70 s, 2.093, 3.52 | 32.42 s, 2.028, 3.75 |
| `mag64`, 16 | 21.40 s, 2.318, 6.50 | **13.65 s, 2.751, 12.09** |

At 16 workers the wall time falls by 27% (`mag24`) and 36% (`mag64`), and the cores used rise from 5.3 to 9.9 and
from 6.5 to 12.1 (*derived*). Every run of a fixture, on either route and at every worker count, wrote the same five
files byte for byte (the digest of their sha256s: `mag24` `6a86794f7402b30b`, 17 runs; `mag64` `e31c7b4493d68d95`,
10 runs; `complete32` `f699569403451ae5`, 5 runs; `complete3` `dde594eec2ce85e4`, 7 runs; before and after the
change). The two "sequences read beforehand" runs of `b83_probe2.py` wrote other bytes (`2aeb664f8a8f8404`): that
probe's cache handed each genome's contigs to `train` in another order, which single mode's training depends on; it is
a counterfactual of the probe, not a route of the code.

### CPU-minutes (card item 4; the DEC-64 guard)

| | old route | new route | change (*derived*) |
|---|---|---|---|
| `mag24`, 4 workers | 1.370 | 1.455 | +6.2% |
| `mag24`, 16 workers | 1.437 | 1.976 | **+37.5%** |
| `mag24`, 16, less 16 process starts (43.44 CPU-s) | 1.437 | 1.252 | -12.9% |
| `mag64`, 4 workers | 2.093 | 2.028 | -3.1% |
| `mag64`, 16 workers | 2.318 | 2.751 | +18.7% |
| `mag64`, 16, less 16 process starts | 2.318 | 2.027 | -12.6% |

The extra CPU is the fixed start of the worker processes, about 2.7 CPU-s each at 16 at once, not the work per genome:
less the starts, the new route costs 13% less than the threads (no GIL hand-offs). On these fixtures 16 starts are
large against 1.4 to 2.3 CPU-min of work; on a stage of `GRARE1`'s size, 72 starts are 3.26 CPU-min (*derived*: 72 x
2.715 CPU-s, the 16-process figure) against 141.74, +2.3%. So the step's estimate (`genome_cost_us`, `merge_cpu_min`)
is left as it is. **But on `mag24` at 16 workers the run's CPU-minutes rise by more than 20%**; a stage small against
its worker count (a few tens of MAGs at `--workers 72`) pays the starts the same way, as stages of short genomes have
since card B-32. This is reported for the orchestrating session to judge against the card's stop rule.

## Projection: a stage like `GRARE1` on `oci_bm_opt3` (72 threads; *derived* and *estimate*, not measured on OCI)

- **CPU**: 141.74 CPU-min measured on the old route, plus 72 process starts (3.26 CPU-min) = **about 145 CPU-min**
  (*derived*, the per-genome work taken as unchanged; the fixtures show it 13% lower at 16 workers), against the
  estimate of 188.562 (ratio 0.77).
- **The calls**: 145 CPU-min over 72 processes is 2.0 min; with SMT (72 threads on 36 cores) CPU-time per genome rises,
  by an *estimate* of 1.3x, so about **2.6 min**.
- **The caller** (now only lookups, dispatch, results and scratch): the owner and length lookups cost 0.130 ms a contig
  (*derived*: 0.78 + 0.73 s over 11,633 contigs, `mag24`, 16 workers, profiled), and all the caller's own work at most
  0.245 ms a contig (*derived*: `mag24`'s 4.16 CPU-s in the calling process at 16 workers, less 1.31 s of `_publish`,
  over 11,633 contigs). For 1,659,970 contigs: **3.6 to 6.8 min** (*derived*; the lookups on `GRARE1`'s larger index
  are an *estimate*). The processes would consume a genome every 25 ms (*derived*: 72 / 1.78 CPU-s), faster than the
  caller supplies one (45 to 85 ms), so the caller sets the pace: about 21 to 40 cores busy (*derived*: 145 CPU-min over
  3.6 to 6.8 min).
- **`_publish`** (one thread): 15.4 us a gene (*derived*: 1.31 s for 85,239 genes, `mag24`), 10.6 M genes (*derived*:
  917.4 genes per Mbp, `GENES_PER_MBP["single"]`, x 11,583 Mbp): **about 2.7 min**.
- **Projected step wall time: about 7 to 10 min** (*derived*: 3.6 to 6.8 min of calling, bounded by the caller, plus
  2.7 min of `_publish` and about 0.5 min of start and genome input), **against 44 min measured**. The next bound is
  the caller's per-contig lookups (`_owned`, `_genome_bases`), outside this card's files.

## Tests

`tests/r2/test_b83_genecall_long_in_processes.py` (new; fails first on `54fcd94`, all four tests, before the change):
byte identity of the new route against `workers=1` at 2 and 4 workers for the default mode and `gv-meta`, with a spy
that every MAG went to a worker process and none to a thread; the rule (complete genomes in threads, MAGs in
processes, same bytes); and a timing test (48 MAG-like genomes, seed 20261214, skipped on hosts of fewer than 32 CPUs):
at 16 workers the new route's wall time is at most 0.65 of its wall at 4 and at most 0.9 of the old route's at 16.

## Appendix: the scripts

Scratch files in `tests/r2/` of the mirrored tree, run with `pod_pytest.sh B-83 <file> -s -q`; not committed.

- `b83_profile.py`: `mag24`; the GIL probes (`gil_probe`: a counting loop alone, then beside a thread repeating the
  part); `genecall.run` at 1, 4, 16 workers, profiled (every named function wrapped to sum `perf_counter` and
  `thread_time`, `find_genes` through a proxy of the finder) and then unprofiled; `getrusage` of self and children.
- `b83_probe2.py`: GIL status and the pure-Python control; at 4 and 16 workers the route as it is, reads moved into
  worker threads (a `SeqStore` per thread), sequences read beforehand, and every genome a batch alone in a process
  (`_batches` patched to `batch_bases=1`, `thread_min_bases=10**18`).
- `b83_probe3.py`: `mag64`; the caller's read of one genome alone and beside 4 and 16 threads calling other genomes;
  threads at 1, 4, 16 and processes at 4, 16, the caller's `_sequences` time summed.
- `b83_probe4.py`: worker start cost through `_Workers` with empty batches; `complete32` and `complete3` on both routes.
- `b83_after.py`: `mag24` and `mag64` on this card's code at 1, 4, 16 workers and the old route at 16 and 4.
