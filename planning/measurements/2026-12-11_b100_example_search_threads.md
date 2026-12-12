# B-100: why the worked examples' searches use 2–3 of their 35 threads

Date: 2026-12-11 (observation 23:32–23:47 UTC = 17:32–17:47 CST)
Task card: `B-100`, step (1), the diagnosis. Read-only on the OCI instance: `ps`, `/proc/<pid>/{stat,io,fd,status}`,
`/proc/<pid>/task/*/{comm,stat,wchan}`, file listings and the job files. No process was signalled, attached to or
stopped; nothing was written on the instance. One reproduction ran on the pod through `scripts/pod_pytest.sh` (section 4).

Earlier notes on the same path: `2026-12-02_w50_pyhmmer_threads.md` (W-50) and `2026-12-03_search_phase_profile.md`
(W-52). W-52's recommendation 1 (round 1 and the negative control in one pass) was done by W-53; its recommendation 2
(shard-parallel passes in processes) was never carded. This note finds the same bound, now on a pack `1.55x` larger.

## 1. Cause, in one paragraph

A search pass reads the target through **one reader thread per worker process** (`engine.prefetch` -> `fastz.blocks`:
zstd decode plus Easel's FASTA parse through a Python stream, one `DigitalSequence` object per sequence, built in
pyhmmer's Python-level `read_block` loop under the GIL). `--cpus` reaches only `pyhmmer.hmmsearch` on each block
(`parallel="targets"`, `cpus` chunks of the block, threads started and joined per block). The reader is the critical
path: it runs at `0.88–0.90` CPU in every search whether the search has `17` or `35` threads, and the `35`-thread
pool exists only about a third of the time, mostly waiting for its slowest chunk. The pass runs at `20–24 M`
residues/s, a third of the reader's speed alone (`67–75 M`, pod), so a `107.6 G`-residue target takes `75–87` min per
search. More threads in the same process cannot help: the reader holds the GIL for every sequence and contends with
the main thread and the pool (W-50: a thread pool of readers got slower; section 4 below). The fix is to read and
search shards in **several processes**, each with its own reader.

## 2. Measured on the OCI instance (`r26.12.1`'s train, examples step)

Host: `BM.Optimized3.36`, Intel Xeon Gold 6354, `2` sockets x `18` cores x `2` threads = `72` logical CPUs, `503 GB`
RAM (*measured*, `lscpu`, `free -g`, 2026-12-11). Load average `8.5–9.5` during the observation (*measured*,
`uptime`, `/proc/loadavg`). Python `3.14` in the image (*measured*, `/proc/<pid>/maps`), pyhmmer `0.12.3` (`uv.lock`).

### 2.1 The three searches

All three search `unique` (`target_kind protein`), one round (`iterations.max 1`), negative control `shuffled_seed`
in the same pass (W-53), `57` shards, `block_residues 33,554,432` (*measured*, each `job.json`).

| Unit | Worker pid | `--cpus` | Model | `ps` %CPU (lifetime) | Threads between / during a block search |
|---|---:|---:|---|---:|---|
| `c46-train-ex-rnap-search` | 1634622 | 35 | `RNA_pol` (PF00940.25, `449` states) | 304 | 39 / 74 |
| `c46-train-ex-crispr_cas_neighbourhoods-search-cas7f` | 1634620 | 17 | `Cas_Csy3` | 201 | 22 / ~39 |
| `c46-train-ex-crispr_cas_neighbourhoods-search-tniq` | 1634624 | 17 | `TniQ` | 180 | 21 / ~38 |

(*measured*, `ps -eo pid,nlwp,pcpu,etimes`, 23:32:40 UTC.) The CRISPR example runs its two searches at once on half
the threads each (`run.sh` step 3, card A-39), so the train's `70` example threads are `35 + 17 + 17` searching.

### 2.2 Where the CPU goes: per-thread counters

Thread table of the rnap worker (*measured*, `/proc/1634622/task/*/stat`, about 23:33 UTC, `65` min after the worker
started): the `biobox-prefetch` thread `3,067 s` user + `248 s` system = `3,314 s`, state `R`, `wchan 0`; the main
thread `491 s` (state `S`, `futex_do_wait`: waiting for a block's chores); `34` OpenBLAS threads at `0.08 s` each; the
parent-watch thread `4 s`. The whole process `11,932 CPU-s` (`/proc/1634622/stat` utime + stime). The pyhmmer pool
threads end with each block, so their time is the remainder: `~8,100 CPU-s` (*derived*).

Rates over one interval of `60.3 s` (two readings in one `ssh` call, `sleep 60` between, about 23:35:30 UTC; *measured*
from `/proc/<pid>/stat`, the reader thread's `stat`, `/proc/<pid>/io` `rchar`; the last three columns *derived*):

| Search | Process CPUs | Reader CPUs | Main CPUs | Pool CPUs (rest) | Compressed MB/s | s per 1.233 GB shard | M residues/s |
|---|---:|---:|---:|---:|---:|---:|---:|
| rnap (35) | 3.13 | 0.88 | 0.09 | 2.16 | 13.3 | 92.6 | 20.4 |
| cas7f (17) | 2.03 | 0.89 | 0.09 | 1.05 | 14.0 | 87.8 | 21.5 |
| tniq (17) | 1.82 | 0.90 | 0.09 | 0.83 | 15.9 | 77.5 | 24.3 |

Residues/s are *derived* as `1.887e9` residues per full shard (`107,572,933,327 / 57`, pack manifest; the last shard is
small) over the seconds per shard.

- **The reader sets the pace, not `--cpus`.** The `35`-thread search reads its shards no faster than the `17`-thread
  ones (it is the slowest: its larger model makes each block's search longer, and the reader waits for it a little
  more). Every reader is on a CPU `88–90%` of wall.
- **The reader runs at a third of its own speed.** At `20.4 M` residues/s and `288` residues per sequence (*derived*,
  manifest: residues / sequences), the rnap reader spends `0.88 / (20.4e6 / 288) = 12.4 us` of CPU per sequence
  (*derived*); alone it needs `4.23 us` (W-52, *measured* on `r26.11.4`'s real shard, pod). W-52 saw the same `3.0x` on
  the whole target and left the cause open (GIL handoffs: `read_block` releases and retakes the GIL around every
  sequence and its Python stream callbacks retake it inside Easel's reads; allocator; hyperthread siblings).
- **The pool idles.** In `80` samples of the rnap worker's thread count `0.25 s` apart (*measured*, 23:42 UTC), the
  pool was alive (`54–74` threads) in `28` and absent (`39–40`) in `52`. Alive `35%` of the time at `2.16` CPUs on
  average (*derived*: `2.16 / 0.35 = 6.2` busy of `35` while it lives): each block's search waits for its slowest
  chunk and for its threads to start and join, then the pool waits for the next block.
- **Search work is small next to reading.** Pool CPU per residue: rnap `2.16 / 20.4e6 = 0.106 us`, cas7f `0.049 us`,
  tniq `0.034 us` (*derived*). Over the whole target that is `11,400`, `5,300` and `3,700 CPU-s` (*derived*), which
  `35` threads would do in `5.4`, `2.5` and `1.8` min if they were fed.
- **Not the disk, not memory.** `read_bytes` grows with `rchar` (the staged shards; *measured* `/proc/<pid>/io`), no
  thread was in `D` in any reading, the host was `87%` idle (card, `metrics/samples.jsonl`). Anonymous memory of the
  rnap worker `6.8 GB` (`VmRSS 6,839,848 kB`, `VmHWM 7,667,236 kB`, *measured* `/proc/1634622/status`) against
  `--mem-gb 126`.

### 2.3 Timeline of one search (rnap and tniq)

| Phase | rnap | tniq | Source |
|---|---|---|---|
| Launch to worker start (stage: copy and hash the `69.27 GB` of shards) | 22:24:27–22:27:52 | 22:24:43–22:27:52 | *measured*: `search.launch` mtime, worker start from `ps etimes`; shard bytes `56 x ~1.233 GB + 0.225 GB` from `ls` (*derived*) |
| Worker start to reader start (release files, `_partial`, `families_of` on Pfam) | `82 s` | `82 s` | *measured*: `/proc/.../stat` start times of process and `biobox-prefetch` thread |
| The pass (57 shards) | about 22:29:14 to 23:57 (`~88` min, *derived*: 57 x 92.6 s) | 22:29:14 to about 23:42 (`~74` min) | *derived* from the rates above; tniq's run directory was written 23:42:38 (*measured*, `ls`) |
| Exports (`hits.tsv`, `hits.faa`, `neighbors.tsv`, `loci/`) | after the pass | from 23:42:42, still running at 23:47 | *measured*, `ls` of the example's directory |

So the pass is about `85%` of a search's wall; the stage is `3–4%`, the pre-pass `2%`.

### 2.4 The target sizes

From the pack manifest (`22fd1d7aaff4d23cc8b89a175df94e9f`, *measured*): `unique` `373,680,743` sequences,
`107,572,933,327` residues; `dark_orf` `2,641,878,113` sequences, `176,931,002,425` residues; `igr` `248,161,839`
sequences, `48,811,627,906` residues. The examples search `unique` only. The reader's cost is per sequence, so a
`dark_orf` search is `7.1x` the sequences of `unique` (*derived*): at the rate measured here about
`2.64e9 x 12.4 us = 9.1 h` of reader per pass (*derived*). Not on the examples' path, but the same fix covers it.

## 3. Where `--cpus` goes in the code

- `scripts/release_examples.sh` (A-39) gives each example `THREADS = 70 / 2 = 35`; `crispr_cas_neighbourhoods/run.sh`
  halves it for its two simultaneous searches; `bb search hmm --cpus N --threads N`. The launcher is not the problem:
  each search receives its threads.
- `worker.main`: `cpus` sets the thread variables and the Arrow pools, `engine.Settings(cpus=cpus)`,
  `engine.families_of(..., threads=cpus)`.
- `engine.iterate` -> `search_together(hmms, target, ..., threads=cpus)`: `for block in target.blocks()` (one
  `prefetch` reader thread, at most two blocks alive), then `_search_block` -> `pyhmmer.hmmsearch(hmms, block,
  cpus=threads, parallel="targets")`.
- pyhmmer `0.12.3` `_ReverseSEARCHDispatcher`: `cpus = min(cpus, len(block))`; `_make_chunks` walks the block in
  Python to balance residues; `cpus` new `_SEARCHThread`s per call, each with a new `Pipeline`; `TopHits.merge`; the
  threads are joined. So `cpus` does reach the inner loop, per block, but each block is a short burst after a long wait.
- `engine.stream_target`: `for p in paths: yield from fastz.blocks(p, ...)`: the 57 shards one after another, through
  one `pyhmmer.easel.SequenceFile` on a `fastz._Stream` (a Python `RawIOBase` over `pa.CompressedInputStream`).
  `SequenceFile.read_block(residues=)` is a Python-level loop: per sequence `self.read()` (a new `DigitalSequence`,
  `esl_sqio_Read` `with nogil`) and `block.append`.

## 4. Reproduction on the pod: one process against several

A temporary test (not committed; kept at the session's scratchpad as `test_b100_bench_tmp.py`) wrote random proteins
(`numpy` `default_rng(100)`, lengths `100–499`, sorted random 16-byte names, one sequence planted from the seed) to
shards with `fastz.ShardWriter`, then searched them with `engine.search_together([profile, control])`, the profile
built from a random `450`-residue seed (`engine.build_from_sequence`) and the control from `engine.control_profile`,
`20` bits. "K processes" runs `search_together` in `K` `spawn` processes over disjoint runs of shards in pack order and
merges their hit dicts. Every layout found the same hits with the same scores and domains as the one-process pass
(asserted). Reader CPU is `time.thread_time()` inside the reader thread.

```
env BIOBOX_TREE=/tmp/biobox-wt/B-100 sh scripts/pod_pytest.sh B-100 tests/r2/test_b100_bench_tmp.py -s -p no:randomly
```

Run 2 (*measured*, `wilkcomp02`, 2026-12-11 (after run 1), load average `33.9`, 112 logical CPUs; 16 shards,
`3,840,000` sequences, `1,150,344,125` residues, `781,419,631` B zstd, blocks of `2**25` residues as in production):

| Case | Processes | Search threads each | Wall s | CPU s | Reader CPU s (max of the processes) |
|---|---:|---:|---:|---:|---:|
| Reader alone (`fastz.blocks`), `75.3 M` residues/s | 1 | – | 15.27 | 15.27 | 15.27 |
| One process | 1 | 8 | 32.39 | 104.00 | 21.78 |
| One process, `gc.disable()` | 1 | 8 | 30.15 | 101.15 | 19.96 |
| K processes | 4 | 1 | 24.71 | 108.06 | 5.91 |
| K processes | 6 | 1 | 20.81 | 120.86 | 4.73 |
| K processes | 4 | 2 | 18.09 | 115.13 | 5.93 |

Run 1 (*measured*, same host and command, 2026-12-11, load `33.9`; 8 shards, `287,444,922` residues, blocks of
`2**23`): one process at `1 / 2 / 4 / 8` search threads took `19.54 / 14.15 / 9.66 / 7.88 s` of wall against the
reader alone's `3.79 s`; its reader thread used `5.29–5.76 s` of CPU (`1.4–1.5x` alone); `2x1`, `4x1`, `2x3` and `8x1`
processes took `12.09`, `7.10`, `7.37` and `4.96 s`.

Reading (*derived* from the tables):

- In one process the pass stays above the reader's own time however many search threads it has, and the reader
  needs `1.3–1.5x` its solo CPU there (on OCI `2.9x`, section 2.2; W-52 `1.7x` on a shard, `3.0x` on a whole target).
  The collector is a small part (`-7%` with it off).
- In `K` processes each reader does `1/K` of the target, so the single-reader bound goes; the synthetic search is
  heavy (`~0.08 us` of CPU per residue, near rnap's `0.106`), so these layouts are search-bound on `8–12` CPUs, and the
  total CPU grows by `4–16%` (process start and imports). Same hits in every layout.

## 5. The fix I propose (step 2, for review before any code)

**Shard-parallel passes in worker processes, in `engine.py`.** A pass over a streamed target (`stream_target`) with
more than one process runs its shards in `K` processes of a `spawn` context (not `fork`: the worker has threads), each
child reading one shard at a time with its own reader thread and searching its blocks with `t` pyhmmer threads, and
the parent takes the children's results **in shard order** (an ordered map over the shard list, so which child did
which shard does not matter):

- What a child returns per shard: for each profile, its hits in block order (the dicts `_search_block` builds today),
  the kept sequences' text (`keep_sequences`), and its block count. The parent inserts them in shard order, so `outs`,
  `target.seqs` and `blocks_read` equal today's pass item for item and in the same insertion order (blocks never cross
  shards: `fastz.blocks` is per shard). At fixed `Z`/`domZ` a sequence's scores do not depend on what it is searched
  with (the engine's own premise), so files are byte-identical at any `K` and `t` (AGENTS §4.3).
- `K` and `t` from `cpus` alone: `K = min(n_shards, cpus // 2)`, `t = 1` (each child: its reader plus the search in its
  main thread, pyhmmer's one-thread path), and `K = 1` (`cpus < 4` or one shard) is today's in-process pass byte for
  byte, threads and all. (Alternative to settle by a measurement in step 2: `t = 2`, `K = cpus // 3`, better for long
  models like RNA_pol. The rule only moves time, never results.)
- Profiles go to the children as their HMMER text (`_hmm_text`) and are read back there; the children import only
  `engine`/`fastz`, set their own Arrow and thread variables to `t`, and never read the data root.
- Failure: a child's exception is raised in the parent (a `MemoryError` stays a `MemoryError`, so `worker.entry` still
  exits `EXIT_OOM`); the pool is terminated in a `finally`, so no child outlives a failed pass or the worker (children
  also exit when their parent dies).
- Memory: two blocks per child as today (`BLOCK_RESIDUES`), plus an interpreter: about `0.5 GB` per child (*estimate*),
  `~9 GB` at `K = 17`, against `126 GB`; the parent's `partial` set (the bulk of the worker's `6.8 GB`) is not copied
  (spawn).

Tests (`tests/r1/test_b100_search_parallelism.py`, written first, seen failing): (1) on a target of several small
shards and blocks, `search_together` at `K` in `{2, 3}` (and `t` in `{1, 2}`) gives `outs`, `target.seqs` and
`blocks_read` equal to the one-process pass, including insertion order; the oracle is the one-process pass at one
thread, and the `hmmsearch` binary on the shards where present (as W-53's tests do); (2) the shards of a pass are read
in `K > 1` distinct processes (their pids recorded by a debug counter) when `cpus` allows it, and in the worker's own
process at `cpus = 1`; (3) through the runner and worker on micro-S0: `hits.parquet`, `profiles.parquet`,
`neighborhoods.parquet` byte-identical at `cpus = 1` and `cpus = 8`; (4) a child that fails (an unreadable shard)
fails the pass with its error and leaves no process behind. Existing search tests unchanged.

Files: `src/biobox/search/engine.py` and the new test only, as far as I can see now. `recipe.py` and
`release_train.sh` need no change (the launcher already hands each search its threads). Two things outside the card's
Files, for your decision: `src/biobox/search/worker.py` would need a line only if `result.json`'s debug field should
report `K` (I would leave it out); and the CRISPR example's `run.sh` comment ("a search is bound by its one shard
reader", reason for halving the threads) becomes stale, which is `examples/` (I would leave it, or a follow-up card).

## 6. Wall-time estimates (step 3, first form)

- `r26.12.1` (now, *derived* from section 2): `74–88` min per search pass; the examples' search phase about `1.5 h`.
- `r26.12.2` before the fix: `unique` grows with the release's base pairs (`r26.11.4` `242 M`, `r26.12.1` `245 M`
  residues per Gbp, *derived* from the two packs' manifests and `287.03` / `438.238` Gbp in `STATUS.md`); at DEC-119's
  `1,100–1,250` Gbp (*estimate*) that is `270–307 G` residues (*derived* from the estimate), so `3.1–4.2 h` per pass at
  `20.4–24.3 M` residues/s (*derived*), plus a stage of about `8–10` min (`175–200 GB` at section 2.3's copy rate).
- After the fix (*estimate*): rnap at `35` CPUs as `17` children: each child is search-bound at
  `1 / 0.106 us = 9.4 M` residues/s, `~160 M` residues/s in all, `107.6 G` in `~11` min for `r26.12.1` and `28–32` min
  for `r26.12.2`; TniQ and Cas7f at `17` CPUs as `8` children, each reader-bound at `~20 M` residues/s (the OCI
  under-search rate, the slow case), `~160 M` residues/s, the same `28–32` min. The three searches together use about
  `69` of `72` logical CPUs (`36` cores), so hyperthread sharing may cost a part of this; the step-2 note measures it.

## 7. Open points

- Why one reader runs `3x` slower per sequence inside a search than alone (GIL handoffs per sequence in `read_block`,
  allocator, hyperthreads) is still not separated; the fix does not depend on it, since each child's reader carries
  `1/K` of the target.
- The pool's `35%` alive time with `6` of `35` threads busy suggests uneven chunks or start/join cost per block; with
  `t = 1` per child it does not arise.
- The bench's shards are in the pod's `ci-tmp/B-100-*`; cleared at merge with the card's other scratch.

## 8. Step 2: what was built, the layout chosen, the estimate

The diagnosis was accepted by the orchestrating session (2026-12-11), with the instruction to implement both
layouts as a function of (shards, cpus), measure them with a long and a short model, and keep the faster.

### 8.1 The change (`src/biobox/search/engine.py` only)

- `pass_layout(n_shards, cpus, layout)`: `"t1"` = `min(shards, cpus // 2)` processes of `1` search thread, `"t2"` =
  `min(shards, cpus // 3)` of `2`; under two processes it is `(1, cpus)`, today's pass. `PASS_LAYOUT = "t1"`
  (section 8.2).
- `search_together(..., layout=None)`: a target read from shards (`stream_target` now records `paths` and
  `block_residues` on the `Target`) whose shards hold at least `PARALLEL_MIN_BYTES` (`64 MiB`; real shards are
  `~1.2 GB` each) is searched by `_search_shards` when the layout gives two or more processes; otherwise the code path
  is today's, line for line (it also appends `{"processes": 1, ...}` to the new `Target.pass_log`).
- `_search_shards`: `K` processes from the `spawn` context (the worker has threads, so no `fork`), started with the
  thread variables at `t` (`_thread_env`, restored after); each is sent one shard at a time over its own pipe and
  answers with that shard's hits per profile, its kept sequences and its block count (`_search_shard`: the same
  `Target.blocks` read-ahead and `_search_block` as one process). Answers are merged in shard order
  (`_merge_shard`), so `outs`, `target.seqs` and `blocks_read` equal the one-process pass's. Profiles go to the
  processes by pickle, which copies pyhmmer's float arrays exactly (`HMM.__getstate__`). An error in a process is
  raised in the caller as itself with a note naming the shard and the process's traceback; a process that ends
  without answering raises `RuntimeError`; in every case the processes are terminated and joined before the call
  returns; a process whose caller dies exits (`EXIT_ORPHAN`, a parent watch as in the worker).
- Test hooks, never in a result: `BIOBOX_SEARCH_PARALLEL_MIN_BYTES` (the floor, for a worker on a fixture pack) and
  `BIOBOX_SEARCH_PASS_LOG` (each pass's layout as a JSON line).
- Not changed: `worker.py`, `recipe.py`, `runner.py`, `release_train.sh`, the examples. **Stale now, for a later card:**
  `examples/crispr_cas_neighbourhoods/run.sh` step 3 says the two searches run at once on half the threads because "a
  search is bound by its one shard reader, ~1.6 CPUs at 16 threads; W-52"; that reason no longer holds.

### 8.2 The two layouts, measured

Command (*measured*, `wilkcomp02`, 2026-12-12 about 02:15 UTC, load average `44.6`, detached unit `b100-bench` running
the temporary `tests/r2/test_b100_layout_bench_tmp.py`, kept in the session's scratchpad): `16` shards,
`3,840,000` random proteins (`100–499` aa), `781,419,707` B zstd, production blocks (`2**25` residues), `12` cpus, a
profile from a random seed of `450` (RNA_pol-sized) or `150` residues plus its shuffled control, `20` bits. "one" is
today's pass (floor raised so the target stays in one process). Every layout found the same hits (asserted).

| Model length | Layout | Processes x search threads | Wall s | CPU s (self + children) |
|---:|---|---|---:|---:|
| 450 | one | 1 x 12 | 32.52 | 115.43 |
| 450 | t1 | 6 x 1 | 19.12 | 106.35 |
| 450 | t2 | 4 x 2 | 17.16 | 111.73 |
| 150 | one | 1 x 12 | 30.10 | 69.01 |
| 150 | t1 | 6 x 1 | 10.21 | 67.48 |
| 150 | t2 | 4 x 2 | 12.16 | 70.83 |

- Against one process: `1.7x` (t1) and `1.9x` (t2) faster for the long model, `2.9x` and `2.5x` for the short one, at
  equal or lower CPU (*derived*). At `12` cpus; at `35` the one-process pass stays at its reader's rate
  (section 2.2) while the processes grow with the cpus.
- `t2` is `10%` faster on the long model, `t1` `16%` faster on the short one; the two models' walls sum to `29.33 s`
  (t1) and `29.32 s` (t2): a tie (*derived*).
- **Default `t1`.** It ties on the sum, wins on short models (most families are shorter than RNA_pol), and runs
  `cpus / 2` readers against `cpus / 3`, which matters most on the OCI instance, where a reader under a search ran at a
  third of its solo speed (section 2.2). Choosing `t2` instead changes one constant and no result.

### 8.3 The examples before and after (step 3)

`r26.12.1`'s examples (*measured*, `release_examples.sh` log and run directories on the instance, 2026-12-11/12):
`crispr_cas_neighbourhoods` `22:23:57–00:04:10` (`100.2` min; its last run record `23:52:34`), `rnap`
`22:23:57–00:38:59` (`135.0` min; search launched `22:24:27`, run record `23:58:29`: `94.0` min of search, then
`40.5` min of flanks, SQL checks and the oracle). Every invariant held.

For `r26.12.2` (`270–307 G` residues of `unique`, section 6; everything else scaled by the same `2.51–2.85` as the
pack, *estimate*):

| | Before (today's pass) | After (t1) |
|---|---|---|
| rnap search pass (`35` cpus) | `3.7–4.2 h` (`221–251` min, *derived* from `88` min x `2.51–2.85`) | `28–32` min: `17` processes x `9.4 M` residues/s (search-bound at `0.106 us` a residue, section 2.2) |
| TniQ / Cas7f passes (`17` cpus each, at once) | `3.1–3.5 h` / `3.5–4.0 h` | `28–32` min each: `8` processes at `~20 M` residues/s (reader-bound, OCI's slow rate) |
| rnap stage, worker start | `~10` min | the same |
| rnap after its search (`40.5` min x `2.51–2.85`) | `1.7–1.9 h` | the same |
| **Examples step (rnap, the longer)** | **`5.6–6.3 h`** | **`2.3–2.6 h`** |

All rows *estimate* (inputs above). After the fix the examples step is set by rnap's work after its search (flanks,
SQL, oracle: `~1.7–1.9 h`), the next target if the step must shrink further. The three searches together keep about
`66` of the `72` logical CPUs busy (`17 x 2 + 2 x 8 x 2`), so hyperthread sharing may slow each process; the after
column assumes OCI's measured per-thread rates, which were taken on a mostly idle host.

### 8.4 Open points from step 2

- RLIMIT_CPU (`Limits.cpu_min`, per process, SD-15) now applies to each search process, so a pass's CPU may exceed one
  process's cap while none does; the runner's `cpu_min_max_pid` (from `wait4` of the worker) includes the waited-for
  processes' CPU, so on a large search it may read above the per-process cap. A process stopped by RLIMIT_CPU or the
  kernel's OOM killer makes the worker fail with `RuntimeError` (`failed`) rather than `timeout`; under a systemd scope
  the runner's cgroup check still sees an OOM kill. Under the RLIMIT_AS fallback (no cgroup) each process gets the
  whole cap. None of these changes a result; a runner card could map them if wanted.
