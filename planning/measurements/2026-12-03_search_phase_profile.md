# W-52: where a release-scale single-model search spends its time

Date: 2026-12-03
Host: `wilkcomp02.ccbb.utexas.edu` (112 logical CPUs), shared; our other work ran beside every measurement (mean 1-minute load
average `47.9` in run 1 and `30.5` in run 2, *measured* from `/proc/loadavg`, once per 10 s sample).
Task card: `W-52` (read-only; nothing was written under the data root, the pack or `/stor`).
Driver: `scripts/stress/search_phase_profile.sh` (this commit), launched detached through `systemd-run --user`.

## 0. Method

The same search the CRISPR-Cas example ran for TniQ (`examples/crispr_cas_neighbourhoods/run.sh`, step 3): `search hmm`
with the TniQ model (`sha256 5a0c3586...725fc2`, GA `27.00`), `--neighbors 10`, `--cpus 16 --threads 16`, on the
`r26.11.4` pack (`070749574f91514300d859e886a6f41a`), data root `/tmp/if2453/r10/root` bound read-only, through
`scripts/pod_run.sh` in the image `bio-box_faec1f4.sif` (`sha256:d67300aa...f9098a`), code mirror `/tmp/if2453/ci/rel1202a`.
The pack's shards were dropped from the page cache (`posix_fadvise(DONTNEED)`, read-only opens) before each run, so both runs
start cold.

```
# run 1 (the example's caps), launched 2026-12-03 03:18 CST:   run mem64 64G 62
# run 2 (twice the caps),     launched 2026-12-03 05:36 CST:   run mem128 128G 124
env TREE=/tmp/if2453/ci/rel1202a ROOT=/tmp/if2453/r10/root RELEASE=r26.11.4 IMAGE=/stor/home/if2453/bio-box/images/bio-box_faec1f4.sif \
    DIGEST=sha256:d67300aa1321b571fa8da79e74dfccdd87a8dca2e56518f324902efa6b9f098a HMM=/tmp/if2453/w52/drv/TniQ.hmm W=/tmp/if2453/w52 \
  systemd-run --user --unit=w52-drv-<label> --collect ... bash search_phase_profile.sh run <label> <unit MemoryMax> <--mem-gb>
bash search_phase_profile.sh reader <pack>/unique/part-0.faa.zst      # section 4
```

A sampler on the host (nice 19, one sample per 10 s) read the unit's cgroup (`memory.current`, `memory.stat`, `memory.events`,
`memory.pressure`, `cpu.stat`), every process of the unit (`/proc/<pid>/stat`, `/proc/<pid>/io`), every thread of the
multi-threaded ones (name, state, CPU ticks), the files of the run's work, runs and output directories (size, mtime) and
`/proc/diskstats` of the disk under `/tmp`. Phase boundaries are the first or last time a marker file or thread was seen, so
each is good to 10 s. Raw samples and the two reports are kept in `/tmp/if2453/w52/mem64` and `/tmp/if2453/w52/mem128`.

`py-spy` is not in the image (`command -v py-spy` inside `bio-box_faec1f4.sif`, 2026-12-03: nothing) and the kernel's
`ptrace_scope` is `1`, so there are no stack dumps. Per-thread CPU and state stand in for them: the worker names the thread
that reads and parses shards `biobox-prefetch` (`engine.prefetch`), one per pass over the target, so its lifetime is the pass.
cgroup `io.stat` is not available (the `io` controller is not enabled in the user slice), so I/O is the sum of
`read_bytes`/`write_bytes` deltas of the unit's processes (a process that lived under one sample interval is missed).

Target: `unique`, 245,081,508 sequences, 69,520,382,103 residues, 37 shards of 44,946,803,766 bytes zstd, plus the model
library of 2,244,461,363 bytes (*measured*, `pack_manifest.json`).

Both runs: 1,600% CPU quota (16 threads), `MemorySwapMax=0`, nice 19, `IOSchedulingClass=idle`.

## 1. Result: wall, CPU and I/O by phase

Run 2 (unit `MemoryMax=128G`, `--mem-gb 124`), the run that completed and exported. Times are seconds after launch.
All rows *measured* (host above, 2026-12-03, `bash search_phase_profile.sh report /tmp/if2453/w52/mem128`) except the last
column, which is *derived* (phase wall over the unit's `7,727 s`).

| Phase (what runs) | From s | To s | Wall s | CPU s (cgroup) | CPUs | I/O of the unit's processes | % of wall |
|---|---:|---:|---:|---:|---:|---|---:|
| Launch, release files, positive-control lookup, recipe `prepare`, pack check | 0 | 24 | 24 | 20 | 0.98 | read 1.4 GB | 0.3 |
| Stage: `runner._stage` copies the 37 shards and models to the work directory, then sha256 of each | 24 | 823 | 799 | 285 | 0.36 | read 45.6 GB, wrote 46.6 GB | 10.3 |
| Worker start, seed families (`families_of` reads the 2.24 GB model library), release files | 823 | 934 | 111 | 134 | 1.2 | read 0.2 GB | 1.4 |
| Pass 1: round 1, reader thread alive | 934 | 4,094 | 3,160 | 4,944 | 1.56 | none from disk (cache) | 40.9 |
| Round-1 wrap-up (`context(kept)` for `context_lost`, write `hits.parquet`) | 4,094 | 4,104 | 10 | 15 | | | 0.1 |
| Pass 2: negative control (second full pass, reader thread alive) | 4,104 | 7,244 | 3,140 | 4,539 | 1.45 | none | 40.6 |
| Final neighbourhood fetch, `neighborhoods.parquet`, run record | 7,244 | 7,324 | 80 | 293 | 3.7 | wrote 0.03 GB | 1.0 |
| Export `hits.tsv` | 7,324 | 7,354 | 30 | 340 | 11.3 | | 0.4 |
| Export `hits.faa` | 7,354 | 7,527 | 173 | 561 | 3.2 | read 2.3 GB | 2.2 |
| Export `neighbors.tsv` (`nbr summarize`) | 7,527 | 7,626 | 99 | 802 | 8.1 | | 1.3 |
| Export `loci/` (16,086 tables) | 7,626 | 7,727 | 101 | 537 | 5.3 | | 1.3 |
| **Total** (unit exit line) | 0 | 7,727 | 7,727 | 12,473 (`pod_run` usage: `CPUUsageNSec=12473277574000`) | 1.61 | | 100 |

Run 1 (unit `MemoryMax=64G`, `--mem-gb 62`), *measured* the same way (`.../mem64`). It ended `failed` on the negative control
(section 5), so it has no exports.

| Phase | From s | To s | Wall s | CPU s | CPUs |
|---|---:|---:|---:|---:|---:|
| Launch to pending record | 0 | 23 | 23 | 19 | 0.95 |
| Stage (copy and sha256; read 45.2 GB, wrote 46.3 GB) | 23 | 885 | 862 | 315 | 0.37 |
| Worker start | 885 | 1,003 | 118 | 130 | 1.13 |
| Pass 1 | 1,003 | 4,633 | 3,630 | 5,443 | 1.50 |
| Wrap-up | 4,633 | 4,643 | 10 | 15 | |
| Pass 2 | 4,643 | 7,973 | 3,330 | 4,828 | 1.45 |
| Final fetch and run record | 7,973 | 8,043 | 70 | 269 | 3.85 |
| Failure written, unit exits | 8,043 | 8,053 | 10 | 0 | |
| Total | 0 | 8,053 | 8,053 | 11,028 (`pod_run` usage) | 1.37 |

Both runs found the same thing the example did. Run 2's `hits.tsv`, `hits.faa` and `neighbors.tsv` are byte-identical to the
example's (`sha256` `ef1c2d2d...`, `d835a82c...`, `679484b7...`, *measured*, `sha256sum` 2026-12-03), 16,086 genes of 9,622
proteins. The example's own search command took `7,891 s` and `12,909 CPU-s` (`pod_run` log, *measured* 2026-12-02); run 2
took `7,727 s` and `12,473 CPU-s` (-2.1% and -3.4%, *derived*): the example reproduces.

## 2. What dominates: the two passes, and inside them the shard reader

- The two passes over the target are `3,160 + 3,140 = 6,300 s`, `81.5%` of run 2's wall (*derived*). Everything else together is
  `18.5%`: stage `10.3%`, exports `5.2%` (`403 s`), worker start `1.4%`, launch and tails `1.5%`.
- In a pass the `biobox-prefetch` thread (zstd decode plus Easel FASTA parse through `fastz._Stream`) runs `0.90` CPUs of
  wall in both passes (`2,832 s` and `2,812 s` of CPU over `3,160 s` and `3,140 s`; in state `R` in `284` of `316` and `289`
  of `314` samples, *measured*). It is the one thread that is almost always on a CPU, and the search waits for it.
- Where a pass's CPU goes (run 2, pass 1, *measured* from the thread table; the pool row is *derived* as the worker process
  `4,905 s` minus the threads that lived through the pass, `3,423 s`):

  | Part of pass 1 | CPU s | CPUs of wall | Share of the pass's CPU |
  |---|---:|---:|---:|
  | Reader thread (`biobox-prefetch`) | 2,832 | 0.90 | 58% |
  | Main thread (dispatch, hit conversion) | 564 | 0.18 | 11% |
  | hmmsearch pool threads (end with each block) | 1,482 | 0.47 | 30% |
  | Other threads | 27 | 0.01 | 1% |

  So the search proper is `~30%` of the CPU and uses `0.47` CPUs on average, because a block waits for the next one.
  Across the run the reader threads hold `5,644 s` of `12,473 CPU-s` (`45.3%`, *derived*).
- The reader is not slow on its own, it is slow under the search (section 4). Over the whole target the reader alone would
  take `69.52e9 residues / 67.0e6 residues/s = 1,038 s` per pass (*derived* from section 4); the pass took `3,160 s`, `3.0x`
  that. The card's estimate ("well under the observed wall time") was right for a reader alone and is `3.0x` off for the
  reader as it runs inside the search (AGENTS section 6: over `20%`, reported here).
- Disk and page cache are not the cause. In run 2 the worker read nothing from disk in either pass (`read_bytes` `0.00 GB`) and
  no thread was in `D` state in a pass. `/proc/diskstats` of the disk under `/tmp` was busy `1,037 s` of `7,720 s` over the run
  (whole host, other users included).

## 3. The memory cap

| | Run 1: 64G / 62 | Run 2: 128G / 124 |
|---|---:|---:|
| `MemoryPeak` of the unit (`pod_run` usage line) | 68,719,476,736 B (the cap) | 107,194,081,280 B |
| Max anon (`memory.stat`, sampled) | 10.5 GB (final fetch); 4.1 GB in the passes | 13.8 GB (exports); 4.0 GB in the passes |
| Max page cache (`file`, sampled) | 67.0 GB | 94.6 GB |
| `memory.events` `max` (times the cap was hit) | 4,674 | 0 |
| Reclaim (`pgscan`, `pgsteal`) | 16.2 M pages each | 0 |
| `workingset_refault_file` | 0.99 M pages | 0 |
| Memory pressure total (`some`/`full`) | 18 s / 18 s | 0 s / 0 s |
| Worker `read_bytes` from disk in passes | 28.8 GB | 0 |
| Prefetch-thread samples in `D` (of all pass samples) | 16 of 698 | 0 of 630 |
| Pass 1 wall / pass 2 wall | 3,630 s / 3,330 s | 3,160 s / 3,140 s |
| Reader-thread CPU, pass 1 / pass 2 | 3,167 s / 2,952 s | 2,832 s / 2,812 s |
| Stage wall | 862 s | 799 s |

(*measured* by the sampler and the unit's `cgroup`, `bash search_phase_profile.sh report`, 2026-12-03.)

- The "memory peaked at its cap" of the example is page cache: the stage writes 46 GB of shard copies and reads 45 GB of the
  originals, and the cgroup is charged for both. Anonymous memory was `4.0-4.3 GB` through both passes; the cap bounds nothing
  the search needs.
- At the example's cap the cache is reclaimed (`4,674` hits of the cap, `16.2 M` pages scanned) and part of the staged copy is
  read again from disk (`28.8 GB`), but the thread that reads waited in `D` in `16` of `698` samples, `160 s` at most (*derived*:
  `16 x 10 s`), `2%` of the run. The other `10-13%` difference in a pass between the runs is not I/O: the reader's CPU seconds
  for identical work also differ by `10.6%` (pass 1) and `4.7%` (pass 2) between the runs, and the host was busier in run 1 (mean
  load average `47.9` against `30.5`). CPU time for the same bytes cannot change with the cap; it follows the host's load
  (hyperthread siblings, memory bandwidth). So doubling the cap buys at most `~2%` and is not the lever.

## 4. The reader alone, and the reader under a search (one real shard)

Command (*measured*, `wilkcomp02`, 2026-12-03 07:48, one thread, then up to 16, in the image, `CPUQuota` of the largest thread
count, nice 19; the pack's `part-0.faa.zst` was dropped from the page cache first):

```
env TREE=/tmp/if2453/ci/rel1202a IMAGE=... ROOT=/tmp/if2453/r10/root HMM=/tmp/if2453/w52/drv/TniQ.hmm \
  bash search_phase_profile.sh reader <pack>/unique/part-0.faa.zst
```

The shard: 1,235,942,854 bytes compressed, 2,147,484,138 bytes of text, 6,738,772 sequences, 1,911,627,118 residues.

| Case | Threads | Wall s | CPU s | Reader-thread CPU s | Residues/s | Label |
|---|---:|---:|---:|---:|---:|---|
| zstd decode only (cold file) | 1 | 10.4 | 6.2 | | 206.9 MB/s of text | *measured* |
| `fastz.blocks` (decode and Easel parse), warm | 1 | 28.5 | 28.5 | 28.5 | 67.0 M (4.23 us per sequence) | *measured* |
| `engine.search` of the shard (the worker's call) | 1 | 33.3 | 57.8 | 28.0 | 57.5 M | *measured* |
| `engine.search` of the shard | 4 | 47.5 | 84.4 | 39.3 | 40.2 M | *measured* |
| `engine.search` of the shard | 16 | 49.1 | 98.5 | 40.3 | 39.0 M | *measured* |

All three searches found the same `267` hits. Reading:

- Decoding is a fifth of the reader (`6.2 s` of `28.5 s`); parsing through Easel is the rest. This matches `W-50`'s synthetic
  `6.6e7` residues/s (`67.0e6`, same host, real data).
- With the search on 1 thread the reader keeps its speed (`28.0 s` of its own CPU). With 4 or 16 search threads the same
  reader thread needs `39-40 s` of CPU (`+40%`) for the same bytes and the shard takes `47-49 s`, `1.7x` the reader alone
  (*derived*: `49.1 / 28.5`), although the search threads are not the bottleneck. More search threads made the shard slower
  (`33.3 s` at 1, `49.1 s` at 16). The whole target shows `3.0x`, the shard `1.7x`: the effect grows with the length of a run.
  The cause is not established here (candidates: the Python main thread and the reader contending for the GIL and the allocator,
  hyperthread siblings sharing a core with a search thread); this measurement does not separate them.

## 5. Unexpected: the negative control failed run 1

Run 1 ended `failed`: `negative control: 3 hits, expectation 0.0487` (`search hmm` stderr, *measured*). `worker.main` runs
`engine.negative_control` on a shuffled copy of the seed's consensus, seeded with `run_id[:4]` (`runner.run`: `negative_seed`),
and `run_id` hashes the submission time, so each launch shuffles differently. The example's launch and run 2 passed; run 1 found
3 chance hits at 27 bits and the criterion is `n_hits <= ceil(expectation)` = 1. So a two-hour run can fail on its control after
both passes, and then nothing is exported (`status != ok`). Not investigated further (outside this card); it is reported as an
open question.

## 6. Recommendation

The phase that dominates is **the shard reader inside the two passes over the target**: `81.5%` of wall and `45.3%` of CPU in
run 2, one thread at `0.90` CPUs (derived, sections 1 and 2). In order of return:

1. **One pass for round 1 and the negative control** (`engine.py`, `worker.py`; next card). The control's profile is built from
   the seed alone, before any pass, and at the fixed Z a sequence's score does not depend on what it is searched with (engine
   module docstring), so `pyhmmer.hmmsearch([hmm, shuffled_hmm], block)` per block gives the same hits for both. This removes
   pass 2: `3,140 s` of `7,727 s` (`41%` of wall) and `4,539 CPU-s` (`36%` of CPU), *derived* from run 2's pass 2. A recipe with
   more rounds still runs the control beside round 1. No change to the reader, no change to a result.
2. **Shard-parallel passes in processes, not threads** (`runner.py`/`worker.py`/`engine.py`; a card after it). Threads cannot help
   (`W-50`: parse in a thread pool got slower, `1.53 s` at 1 thread, `5.51 s` at 8; section 4: more search threads slow the
   reader). A card that splits the 37 shards over `K` worker processes (each with its own reader thread and 1 to 2 search threads,
   shards in pack order, hits merged in uid order, so byte-identical output) attacks the single-reader bound directly. Estimate
   only: with the reader alone at `1,038 s` per pass and `3,160 s` as it runs inside the search, `K = 8` would put a pass
   between `~130 s` and `~400 s` if the under-search slowdown does not grow with `K`; its memory is `K` times two blocks
   (`~150 MB` each, estimate in `engine.BLOCK_RESIDUES`), a few GB. That card should first measure what slows the reader under a
   search (section 4), on one shard.
3. **A faster `fastz.py` reader: not now.** The reader alone runs at `67.0 M` residues/s and `3.0x` of the observed time is the
   slowdown under the search, which a faster parser does not remove; decode is only `22%` of the reader, so a better codec
   settings change buys little (*derived*: `6.2 / 28.5`).
4. **Memory-cap change: none.** Anonymous memory is `4-4.3 GB` in the passes; doubling the cap changed no phase beyond host noise
   and saves at most `~2%` of wall (section 3).
5. Smaller, after the above: the stage is `10.3%` of wall (`799 s`) and `46 GB` of scratch per run for a copy the pack's own
   verification already guarded (copy and hash in one read; or read the pack in place); the exports are `5.2%` of wall but `18%`
   of CPU (`2,240` of `12,473 CPU-s`, *derived*) in `403 s` (the example's output directory shows the same `412 s` by file times:
   `hits.tsv` `30 s`, `hits.faa` `168 s`, `neighbors.tsv` `101 s`, `loci/` `100 s`, *measured* 2026-12-02, `stat`).

After items 1 and 2 the stage, the exports, the worker start and the tails (`1,427 s` in run 2: `799 + 403 + 111 + 114`,
*derived*) become the largest remaining part of a single-model search, and the order above can be revisited with this note's
driver.

## 7. Open points

- The cause of the reader's slowdown under a threaded search (section 4) is not established.
- The negative control's chance failure (section 5): `3` hits against an allowed `1`, with a seed that changes every launch.
- Run 1 and run 2 ran at different hours with different neighbours; the cap comparison rests on CPU seconds of identical work
  and `D` samples, not on equal host load.
