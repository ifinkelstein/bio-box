# B-97: the NR50 one-process prefilter takes a fixed target split, set by the plan (DEC-116 (2))

Card B-97. Code: `src/biobox/l2/cluster.py` (section "NR50 step 0's fixed target split", below `_one_process_doc`),
`src/biobox/stage.py` and `src/biobox/cli.py` (the build option), `scripts/stress/build_stage_pod/release_train.sh`
(`NR50_PREFILTER_SPLIT=1` or `--nr50-prefilter-split`). Tests: `tests/r1/test_b97_prefilter_split_plan.py`,
`tests/r2/test_b97_prefilter_split_mmseqs.py`. The design and its measurements are in
`planning/design/B-92_nr50_prefilter_memory.md` (§0, §2, §3(a), §6.2).

Labels follow AGENTS §6. *Measured* without a source means `wilkcomp02`, 2026-12-11, `env BIOBOX_TREE=/tmp/biobox-wt/B-97
sh scripts/pod_pytest.sh B-97 tests/r1/test_b97_prefilter_split_plan.py tests/r2/test_b97_prefilter_split_mmseqs.py`, in
the pod's test image (`bio-box-test_faec1f4.sif`, its MMseqs2).

## 1. What the option does

- `build-stage --nr50-prefilter-split` (default off) puts `"nr50_prefilter_split": true` in the clustering plan's `cut`.
  Without the option the plan, every cut record and every argv are as before the card, byte for byte; `PLAN_FORMAT` is
  unchanged (the card's rule; B-92 §6.2 had proposed raising it). B-49 reuse still never takes a plan made without the
  option for one made with it: the two `cut`s differ.
- `N` cannot be set when the plan is written: NR50 step 0's target (`input_step_redundancy`, the NR50 linclust
  representatives) exists only after the linclust steps. So the plan records the option, and the cut of
  `cluster.nr50.11.prefilter`, when it runs the call as one process (DEC-29), records `N` from that call's target
  residues in `prefilter_split` (`n`, `target_residues`, the projected peak, the limit, the threads it assumes).
- The call then runs `--split N --split-mode 0` in place of `--split 0 --split-mode 2`. `--split-memory-limit 0` is
  kept, as B-92's probe ran it (it is also MMseqs2's default). Its log must say exactly `step 1 of N` to `step N of N`,
  each once and in order. Any other split is refused, and B-37's `step 1 of 1` guard stays for every other prefilter
  process.
- A resume, and a `redo` of lost scratch, run the cut record's `N`, never the ladder computed again. A redo of the cut
  itself must reproduce its record, `N` included.
- `N` is not in `params_hash`, so an NR50 cluster whose member set does not move keeps its `cluster_uid`.
- NR50 step 0 cut into parts (a release small enough that its table fits the part budget) is not split. The NR90 step's
  DEC-29 prefilter (`cascade`) is not split either.

## 2. The ladder

`N` is the smallest power of two from `2` whose projected peak at `18` threads is at most `380 GB` (1e9 B). The peak is
`U x (q + (1 - q) / N)`, with:

| Constant | Value | Label and source |
|---|---:|---|
| `U` per target residue | `8.539` B (`39.57e9 / 4,633,835,937`) | *derived* from `r26.11.2`'s `cluster.nr50.11.prefilter`: peak `39.57 GB` at `18` threads (*measured*, wilkcomp02, `2026-11-21_release_r26.11.2/rates.json`) over `4,633,835,937` residues and `16,085,986` targets (*measured*, its cut record, `2026-11-21_b64_cluster_factors.md`). It is the only release record in hand with both the peak and the residues of this call. |
| `q` | `0.37` | *derived*, B-92 §2.3: the share of the variable memory a target split does not cut (least squares `q + s/N` over the `1,000,000`-protein runs at `N = 2, 4, 8`). |
| threads | `18` | the train's `--threads` (A-42), which this call keeps (B-91b). |
| limit | `380 GB` | *estimate*: the card's proposal, the note's headroom under the `460G` scope of `BM.Optimized3.36`. |
| largest `N` | `8` | the largest `N` B-92's probe measured. Above it the cut is refused: the call then needs query parts as well (B-92 §3(a), §6.3), a later card. |

Thresholds (*derived*: `380e9 / (8.539 x (0.37 + 0.63 / N))`):

| `N` | Target residues up to | Projected peak at the top of the band |
|---:|---:|---:|
| `2` | `64.96 G` | `380 GB` |
| `4` | `84.36 G` | `380 GB` |
| `8` | `99.16 G` | `380 GB` |
| refused | above `99.16 G` | |

At the note's release sizes, mapping its `U(G)` (§1, 18 threads) to residues with the same `8.539` B per residue
(*derived*; tested in `test_b97_the_ladder_at_the_notes_release_sizes`):

| Release total | `U` (note) | `N` | Peak with `N` |
|---|---:|---:|---:|
| `768 Gbp` | `332–372 GB` | `2` | `227–255 GB` |
| `1,121 Gbp` | `449–544 GB` | `2` | `308–373 GB` |
| `1,351 Gbp` (plan A′) | `521–655 GB` | `2` (low end) to `4` (high end) | `357 GB` / `346 GB` |
| `2,751 Gbp` | `919–1,334 GB` | refused | `412–599 GB` even at `N = 8` |

The note's §0 had `N = 4` at `1.1 Tbp`. That choice kept `U x (0.37 + 0.63/N)` at `36` threads under about `60%` of
the scope. The card's rule is `380 GB` at `18` threads, which gives `N = 2` there.

How safe the per-residue constant is (*estimate*): bytes per residue fall as releases grow. DEC-115 measured the peak
growing as `G^0.797`. So a constant taken from a small release (`r26.11.2`, `57.78 M` distinct proteins) projects too
high at large ones, and the ladder chooses a larger `N` than needed, never a smaller one. One check is in hand once
`r26.12.1`'s step-0 cut record is read (on the OCI instance, not read for this card). `212.5 GB` at `8.539` B per
residue corresponds to `24.9 G` target residues (*derived*). If the record shows more residues, the constant is
conservative by that ratio.

## 3. Determinism and the log check (MMseqs2)

On `test_cluster_split`'s constructed set (`synth_root`, about `6,000` proteins), clustering in parts in `hybrid-b1`
with each part's table forced over the part budget, so NR50 step 0 runs as one DEC-29 process (*measured*,
`tests/r2/test_b97_prefilter_split_mmseqs.py`):

- At `N = 2` (the ladder's choice at this size) and at `N = 4` (the ladder stood in for), every published file and
  every `cluster_plan` record is byte-identical at `1` and `4` threads.
- The cut record holds `N`. The call's record ran `--split N --split-mode 0`. No other call's argv changed.
- A clustering stopped after step 0's cut (`N = 2` recorded), then resumed without the option while the ladder was
  stood in for to say `4`, ran `--split 2`. Its files equal the build that never stopped.
- MMseqs2's own `-v 3` logs of the step-0 prefilter at `--split 1`, `2` and `4` pass `check_prefilter_log` for exactly
  their `N` and are refused for each other `N` (`1`, `2`, `4`, `8`).

## 4. What the A-44 `nr50_peak` gate must change (a follow-up card, not this one)

Today (`scripts/oci/r26122_pipeline.sh`, `nr50_peak`): the largest `peak_rss_bytes` of the previous release's
`cluster.nr50.*.prefilter*` run records, times the ratio of total Gbp, must be at most `430 GB`. With the option the
gate must:

1. Take the split into account. Project the unsplit peak `U` as today, then multiply it by `q + (1 - q) / N`. `N` is
   `cluster.prefilter_split(R)`, where `R` is the release's projected step-0 target residues, the previous release's
   cut-record `target_residues` (or `parts[*].units`) scaled by the same ratio. When the previous release already ran
   split, divide its measured peak by its own `q + (1 - q) / N_prev` first, so the gate projects from an unsplit
   equivalent.
2. Count threads. The call runs at the train's `--threads` (B-91b). The gate's anchor must be a record taken at the
   same threads, or the gate scales by B-92 §2.3's thread factor (`+10–35%` from `18` to `36` threads, *estimate*).
3. Fail, not pass, when the ladder refuses, that is when `R` passes `99.16 G` (§2). That release needs the query-part
   card first.
4. Use the same limit as the ladder (`380 GB`), or record why it differs from the `430 GB` of today.

`train_est.py` (B-92 §6.2) should also get the split's CPU. Each extra split cost `4.4e-7` CPU-s per query residue on
the fixture (B-92 §2.3, *derived*). That is `+0.32x` of the unsplit call per extra split at `1M` proteins, and
`+10–35%` at `N = 4` at `1.1 Tbp` (*estimate*). The call's estimate in its cut record (`one_process.cpu_min`, checked
against `cluster_cpu_min_max`) does not count it. Under DEC-64 the rate guard records ratios of `1.20` to `1.50` and
stops above `1.50`. `r26.11.4`'s ratio for this call was `0.831` (*measured*). `N = 2` adds one split, less than the
`+10–35%` of `N = 4`, so it should stay inside the guard (*estimate*). `N = 8` might not. This is left to that card.

## 5. Not done here

- Query parts of the split call (B-92 §3(a), §6.3): needed past `99.16 G` target residues.
- The NR90 step's DEC-29 prefilter under `cascade` is not split (DEC-116 names NR50).
- `train_plan.py`'s B-49 reuse forecast builds its `cut` without the option (not in the card's files). With the option
  on, it may forecast a reuse that build-stage then declines. build-stage decides.

## 6. Card B-97b: the anchor from two releases, the chain's split gates, the split's CPU

Card B-97b (DEC-119 (5): `r26.12.2` runs split). Code: `src/biobox/l2/cluster.py` (the anchor, `prefilter_split_cpu_min`,
the cut record), `scripts/oci/r26122_pipeline.sh` (`TRAIN_ENV`, the `nr50_peak` and `disk` gates),
`scripts/stress/build_stage_pod/train_plan.py` (`--nr50-prefilter-split`). Tests:
`tests/r1/test_b97b_chain_split_gates.py`. Numbers here are *derived* unless labelled; no new measurement was made.

### 6.1 The anchor

| Release point | Peak at `18` threads | Target residues | Bytes per residue |
|---|---:|---:|---:|
| `r26.11.2` | `39.57 GB` (*measured*, wilkcomp02, `rates.json`) | `4,633,835,937` (*measured*, its cut record) | `8.539` (*derived*) |
| `r26.12.1` | `212.5 GB` (*measured*, OCI, 2026-12-10, its run record; DEC-115) | `31,809,611,959` (*measured*, its cut record; card B-97b) | `6.680` (*derived*) |

The rule (the card's amendment): the larger rate, `8.539` B, stays the ladder's anchor
(`PREFILTER_SPLIT_BYTES_PER_RESIDUE = max(...)` of the two constants); `6.680` B is recorded beside it. The ladder of §2
is unchanged: `N = 2` up to `64.96 G` target residues, `4` up to `84.36 G`, `8` up to `99.16 G`, refused above. A
larger rate chooses a larger `N`, never a smaller one, so the rule errs on the side of memory. The rate fell from the
smaller release to the larger one (DEC-115's `G^0.797`), as §2 expected. `r26.12.2`'s own point is not in hand: it
can replace the rule's inputs once its train has run (the card's original plan).

At `r26.12.1`'s `72.59 M` target residues per Gbp (`31,809,611,959 / 438.238`), the ladder's bands in release Gbp
(*derived*, `band / 31.8096 G x 438.238`): `N = 2` up to about `895` Gbp, `4` up to `1,162`, `8` up to `1,366`,
refused above about `1,366` Gbp.

### 6.2 The chain (`scripts/oci/r26122_pipeline.sh`)

- **The train.** `TRAIN_ENV` carries `NR50_PREFILTER_SPLIT=1`; `release_train.sh` passes `--nr50-prefilter-split` to
  build-stage (card B-97). It is a setting of the chain, not read from the launch's environment.
- **`nr50_peak`, the split on.** From `r26.12.1`'s step-0 cut record (`l2/cluster_plan/release=r26.12.1/
  cluster.nr50.11.prefilter.cut.json`, read before the retire): `R = R0 x` the total-Gbp ratio, `N` = the tree's own
  ladder at `R` (`prefilter_split`, read from the tree's `cluster.py` with the standard library, since the host's
  `python3 -I` has no duckdb or pyarrow; the test runs it under `python3 -I -S`). The gate fails when the ladder
  refuses (`R > 99.16 G`). It writes, for each anchor (`r26.11.2`'s `8.539`, `r26.12.1`'s `6.68`, and the previous
  release's own records: its step-0 peak `/ (q + (1 - q) / N0) / R0`, which undoes a split it ran with), the unsplit
  `U = R x` bytes per residue, the peak `U x (0.37 + 0.63 / N)`, and the `N` that anchor alone would choose. The value
  is the largest of these and of the other NR50 prefilter records' unsplit projections; the threshold stays
  `GATE_NR50_PEAK_MAX_GB` (`430` by default). The ladder's own limit (`380 GB`) is recorded beside it
  (`ladder_peak_gb_max`): at the `8.539` anchor the ladder keeps its figure at or under `380` by construction, so
  with the split the gate passes at `430` exactly when the ladder does not refuse and no measured rate is above the
  anchor. DEC-119 (3)'s `nr50_peak <= 380 GB` for `JLR1` is met by launching with `GATE_NR50_PEAK_MAX_GB=380`.
- **Without the cut record** (card A-44's fixture), `R` and `N` are not known: the unsplit projection (A-44's) is
  gated, the safe side for the peak, and the record says why. At the default `430 GB` that also rules out a
  refusal: an unsplit `U <= 430 GB` is at most `430 / 6.68 = 64.4 G` residues at the lower anchor, under `99.16 G`.
- **Threads.** Both anchors are `18`-thread records and the train's `T` is unset in `TRAIN_ENV`, so the call runs at
  `release_train.sh`'s default `--threads` (at most `18`); the gate records the previous record's `threads`.

`r26.12.2` at DEC-119's `1,100–1,250` Gbp, from `r26.12.1`'s cut record (*derived*; `R` scales `31.8096 G` by
`G / 438.238`):

| Release total | `R` | `N` | Peak at `8.539` B (the gate's value) | Peak at `6.68` B |
|---|---:|---:|---:|---:|
| `1,100` Gbp | `79.84 G` | `4` | `359.6 GB` | `281.3 GB` |
| `1,250` Gbp | `90.73 G` | `8` | `347.7 GB` | `272.0 GB` |
| `~1,351` Gbp (plan A′) | `98.07 G` | `8` | `375.8 GB` | `294.0 GB` |

- **`disk`.** Before this card the gate did not credit `r26.12.1`'s retire: `used_now` (statvfs at the gates) holds
  `r26.12.1`'s release files, and step `retire` (`RETIRE_PREV=1`, after `wait_relayed`, before the wave) removes
  them. Now, with `RETIRE_PREV=1` and no `archived/release=r26.12.1.json` yet, the gate subtracts what the retire frees:
  the manifest's files that `release retire` removes (the tree's `catalog._is_retirable_entry`, read from source as
  above), at their size on disk, a file not there or with another link counted as `0` (`terms_tb.retire_frees`,
  `retire` in `GATES.json`). The part records (`l2/cluster_plan`, `l3/*_plan`) the retire also removes are kilobytes
  and not counted. Without `RETIRE_PREV=1`, or once the release is archived, nothing is credited (what it would free is
  still recorded).
- **`train_plan.py`.** `--nr50-prefilter-split` puts the option in the forecast's `cut` (`cut_of(...,
  nr50_prefilter_split=True)`), so the B-49 reuse forecast is made against the plan the split train makes (§5's last
  point). `release_train.sh` builds `train_plan.py`'s arguments (`PLAN_ARGS`) and does not pass it yet: that file is
  not in this card's files. The forecast is shown, not acted on (build-stage decides reuse).

### 6.3 The split call's CPU: held

The card's item (4) (the CPU estimate adds the split's cost, `(N - 1) x 4.4e-7` CPU-s per target residue, B-92 §2.3,
*derived*) is written and tested but not in this branch. To reach the DEC-64 guard, the cost must go into the cut
record's part estimate (`parts[0].cpu_min`, which `train_est.check_rates` compares a one-part call against), and that
fails card B-97's `test_b97_with_the_option_the_plan_records_it_and_step0s_cut_records_n`, which asserts that the
split record equals the unsplit one apart from `prefilter_split`. The card allows only the anchor's numbers of B-97's
tests to be migrated. Until the orchestrating session decides, the guard compares the split call against the unsplit
estimate. At `r26.12.2`'s `N = 4–8` the extra is about `1,757–4,658` CPU-min (*derived*, `1,100–1,250` Gbp, §6.2's
`R`), and each extra split was `+20%` of `r26.12.1`'s measured `1,162.6` CPU-min call (*derived*: `233 / 1,162.6`).
