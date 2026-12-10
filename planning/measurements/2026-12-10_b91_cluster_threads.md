# Card B-91: the threads of the clustering steps that run alone (2026-12-10)

Card B-91 (PI, 2026-12-10: `"yes on b-91"`). The code is `biobox.stage` (`cluster_serial_want`,
`cluster_serial_threads`, `_cluster_in_parts`), the key is `Profile.cluster_serial_threads`, and the tests are
`tests/r1/test_b91_cluster_serial_threads.py`.

## 1. Which steps are serial, and their threads

In clustering in parts (`_cluster_in_parts`), the steps fall into two groups.

**Steps that run several at once.** These keep their threads as before the card:

| Steps | Threads |
|---|---|
| a call's `<call>.part-<p>` | `--scan-cpus` (C) each, up to J at once (card A-42) |
| a level's finish in buckets: `cluster.finish.<level>.tsv`, `.aln`, and the phase parts (card B-78b) | `1` each |

**Steps that run alone.** Their threads before and after the card:

| Steps | Before | After, profile without the key (`wilkcomp02`) | After, `oci_bm_opt3` (`cluster_serial_threads: 36`) |
|---|---|---|---|
| each module call run whole, or the join of its parts: linclust's `kmermatcher`, `rescorediagonal`, `clust`, `createsubdb`, `filterdb`, `mergeclusters`; the cascade's `prefilter`, `align`, `clust`; `cluster.rep90`, `cluster.merge`, `cluster.<level>.members` | `--threads` (`18` in the train) | `--threads` | `min(36, allowance)`, at least `--threads` |
| a `prefilter` run as one DEC-29 process (e.g. `cluster.nr50.11.prefilter`) | `--threads` | `--threads` | `min(36, allowance)`, at least `--threads` |
| `<call>.cut` (the shared index's `createindex`) | `--threads` | `--threads` | `min(36, allowance)`, at least `--threads` |
| `cluster.finish.<level>`, whole or as the gather of its buckets | `--threads` | `--threads` | `min(36, allowance)`, at least `--threads` |
| the final `cluster` | `--threads` | `--threads` | `min(36, allowance)`, at least `--threads` |
| `cluster.nr90.00.kmermatcher`, `cluster.nr50.00.kmermatcher` | `--threads` | `--threads` | `min(32, allowance)`, at least `--threads` |
| `cluster.plan`, the `.redo` of a lost step, a release clustered in one process | `--threads` | `--threads` | `--threads` (unchanged) |

How the count is set:

- The count is decided inside build-stage as the step starts, from the allowance read then (`allow()`; cards C-12, C-28).
- A step that is already published takes no reading and is passed over, as before.
- The count is given both as the step's `--threads` (which MMseqs2 takes) and as its run-step's threads, so the run record's `threads` states it.

Why `36` on `oci_bm_opt3`:

- `BM.Optimized3.36` has `36` physical cores and `72` hardware threads (*published*, the profile's comment).
- Above `36`, two threads share a core. A step's CPU-minutes would then likely rise (*estimate*) against estimates fitted at `16–32` threads, and DEC-64 stops above `1.50`.
- `kmermatcher` is held at `KMERMATCHER_THREAD_KNEE` (`32`). Its model (`l2/cluster.py`, card B-54, DEC-53) is flat up to `32` and rises `3.5%` per thread above it. At `72` threads that would be `2.4x` its CPU (*derived*: `1 + 0.035 × 40`). At `32` its estimate equals the estimate at the train's `18` (tested).
- No other clustering estimate takes a thread count: `call_cpu_min`, `createindex_cpu_min`, the cut and the DEC-29 check are made without it.

## 2. The files do not depend on the count

*Measured*, `wilkcomp02`, 2026-12-10, `sh scripts/pod_pytest.sh B-91 tests/r1/test_b91_cluster_serial_threads.py`, MMseqs2 of the test image.

The test clusters R-02's synthetic proteins in parts through `_cluster_in_parts` twice:

1. at `--threads 2` with the pod's profile (the oracle);
2. with `cluster_serial_threads: 8`, so every call ran at `8` threads.

It ran in both `hybrid-b1` and `cascade`. Every table (`cluster_member`, `cluster_member_aln`, `member_cluster`, the clustering ledger) and every `cluster_plan` record was byte-identical between the two runs. The records hold each step's MMseqs2 argv without `--threads`, its outputs' logical digests (`db_digest`: key and entry order), and its estimates.

## 3. A train launched before the card

- **The command line is unchanged.** The build-stage command line has no option for this, and `steps()` gives the same argv with the key set or unset (tested).
- **Resume with the new profile is refused.** `release_train.sh` (A-15, B-86c) compares the profile copy it would make now with the first launch's `$WORK/profile.yaml`. Resuming a train launched before this card with `PROFILE=<tree>/profiles/oci_bm_opt3.yaml` is therefore refused ("the profile copy … would differ"), because the profile gained `cluster_serial_threads`.
- **The documented way through.** Resume with `PROFILE=$WORK/profile.yaml`. The copy is then byte-identical, the key is unset, the launched build-stage command is the first launch's, and the train clusters as before (tested with the train's stub world).
- **Which trains this affects.** `release_train.sh` is unchanged. `r26.12.1`'s train runs on a tree without this card and is not affected. `r26.12.2`'s train is a fresh launch on the tree with it.

## 4. Projected wall saving

`r26.12.1`'s run records exist only on the OCI instance, which this card did not touch. The projection below is therefore *derived* from records in this repository. It should be redone from `r26.12.1`'s `rates-end.json` once that is copied back.

**Model.** Each step's effective parallelism `p` at `18` threads is its CPU-minutes × 60 / wall. Its serial fraction `f` comes from Amdahl's law, `p = 1 / (f + (1 - f) / 18)`. Its wall at `t` threads is then `wall × (f + (1 - f)/t) / (f + (1 - f)/18)`, and CPU-minutes are assumed unchanged at `t ≤ 36` (physical cores).

- **`r26.11.2`** (`57.8 M` proteins, cascade, `--threads 18`; `planning/measurements/2026-11-21_release_r26.11.2/rates.json`, *measured*, `wilkcomp02`). The steps that run alone took `12,465 s` of wall. At `36` (kmermatcher at `32`) they would take `11,328 s`, a saving of `1,137 s` (`19 min`, `9%`, *derived*).
  - Most serial steps barely use their threads: `cluster` (finish) `1.31`, `createsubdb` `1.0–1.4`, `clust` `2.3–2.7`, `kmermatcher` `5.5–6.8`, `rescorediagonal` `5–6.6`, `filterdb` `5–6`, `mergeclusters` `5.3–5.9` CPUs.
  - The gain is in the steps that do use them: `cluster.nr50.11.prefilter` (one process, `15.84`: `882 → 497 s`), `cluster.nr90.members` (`15.38`: `704 → 406 s`), and the `createindex` cuts (`10.4–11.4`: `211 → 152 s` and `235 → 163 s`).
- **The DEC-29 one-process prefilter at `r26.12` scale.** `r26.11.4`'s `cluster.nr50.11.prefilter` took `2,443.56` CPU-minutes (*measured*, its release note). At `1.6x` the proteins that is about `3,910` CPU-minutes (*derived*, the card's factor).
  - At `r26.11.2`'s `p = 15.84` (`f = 0.0080`) it takes `4.1 h` at `18` threads and `2.3 h` at `36`: about `1.8 h` saved on this one step (*derived*).
  - Any other call that runs as one process or whole at that size gains in the same proportion. Parts already fill the host (`J × 18`) and are unchanged.
- **For `r26.12.2`'s train:** about `2 h` of clustering wall saved (*derived*: the DEC-29 step, plus about `10%` of the remaining serial wall). This is an upper bound if OCI's cores scale worse than `wilkcomp02`'s, which was not measured.
- **Memory.** A prefilter at `36` threads holds more per-thread buffers than at `18`. `r26.11.4`'s DEC-29 prefilter peaked at `153.69 GB` at `18` threads (*measured*), under the `460G` scope with nothing else of the build running beside it; its peak at `36` is not measured.

## 5. Amended by card B-91b: the prefilter calls keep `--threads`

Every `prefilter` call, run whole (DEC-29's one process included) or as the join of its parts, now keeps build-stage's `--threads` whatever `cluster_serial_threads` says, and takes no allowance reading; its `.cut` (the shared index's `createindex`), the kmermatchers, `clust` and every other step that runs alone keep §1's rule. Why: `r26.12.1`'s `cluster.nr50.11.prefilter` peaked at `212.5 GB` at `18` threads (*measured*, OCI, 2026-12-10, `child_maxrss`), and card B-92's probe found the call's memory rises with threads (*measured* on fixtures), projecting `365–504 GB` at `36` threads for `r26.12.2` (*estimate*, card B-91b) against the `460G` scope; the chain's `nr50_peak` gate does not count threads. The cost is §4's saving on that step, about `1.8 h` at `r26.12` scale (*derived*, §4), forgone until B-92 settles the prefilter's memory. Tested in `tests/r1/test_b91_cluster_serial_threads.py` (`test_b91b_*`; §2's file comparison now runs with the prefilters at `--threads 2`).
