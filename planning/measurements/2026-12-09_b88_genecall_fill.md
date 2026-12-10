# Gene calling fills the host: batches cut to `--scan-jobs` (card B-88)

## Rule

`stage._genecall` first cuts the plan as card B-48 does: the fewest batches that each fit `SHARD_MARGIN x cpu_min_per_process`
(`0.8 x 300 = 240` CPU-min). Card B-88 then checks how many batches would fill J: `N = genecall_fill(E, J, called) =
max(1, min(J, E // floor, called genomes))`. If N is more than the margin plan has, the plan is cut again into exactly N
batches (`genecall.plan(..., batches=N)`, card B-48's cut). That cut is kept only if every batch still fits the margin;
otherwise the margin plan is kept.

- **J** is the configured `--scan-jobs`, or 1 when it is not given. It never comes from the allowance of the hour,
  which the load on the host moves. The plan is published and resumed (card B-50), so it may depend only on the inputs
  and the parameters the build states.
- **Floor**: a batch's own process cost (`genecall.PROCESS_S = 15 s`, an *estimate*) is at most 5% of the batch, so
  `15 / 0.05 = 300 CPU-s = 5.0 CPU-min` on average a batch (*derived*). That is the reason for `E // floor`.
- **Why a count and not a size**: if the plan were cut at a size of E / J, each batch would also carry its own
  `PROCESS_S`, and whole genomes would not fall exactly on the boundaries. The fewest-batches search would then return
  J + 1 batches. With J running at once, J + 1 batches run in two waves, which takes about twice the wall time of J
  (*derived*). Cutting into exactly J batches runs them in one wave.
- **A published plan** (`l1/genecall_plan/stage=<S>/plan.json`) is resumed as it is. It is never cut again, whatever
  J the next call has (test `test_b88_a_published_plan_is_resumed_as_it_is_and_never_cut_again`).
- **The pod's plans**: `stage_driver.sh` leaves `SCAN_JOBS` unset by default, so J = 1 and every plan is the margin
  plan, unchanged. Only a build given `--scan-jobs J` changes. A stage whose margin plan has fewer than J batches is
  then cut into more, smaller batches. No plan gets fewer batches.

## Projections at r26.12.2's `CPUS=8 SCAN_JOBS=9` (oci_bm_opt3, 72 threads)

All rows are *derived*. E for a set other than RMD1 is the code's single-mode estimate:
`E = PROCESS_S/60 + STEP_OVERHEAD x CALL_S_PER_MBP[single, linear] x Mbp / 60 = 0.25 + 1.23 x 0.7941 x Mbp / 60`.
That assumes MAGs of at least 100 kb (single mode) and the net new bp of each set's staging note. RMD1's E is
*measured* (`estimate/genecall_plan.json`, OCI, 2026-12-09, card B-88).

The batch wall time assumes a batch's `8` workers keep `8` cores busy (card B-83's process route), so wall ≈ batch
CPU-min / 8. The margin plan's count is `ceil((E - 0.25) / (240 - 0.25))` (card B-48's first try; the true count may be
one more).

| Set | Gbp (source) | E CPU-min | Margin plan | Wall, margin plan | B-88 plan | Wall, B-88 plan | Cores busy |
|---|---:|---:|---:|---:|---:|---:|---:|
| RMD1 | 40.4 (card B-88) | 625 (*measured*) | 3 x ~208 | ~26 min | 9 x ~69.5 | ~8.7 min | 72 |
| JGIUG1 | 34.447 (`2026-11-27_c87_jgi_ug_inputs.md`) | 561 | 3 x ~187 | ~23 min | 9 x ~62.3 | ~7.8 min | 72 |
| SEGC1A | 38.371 (`2026-11-27_c88_segc1_ghm1_arc2_inputs.md`) | 625 | 3 x ~208 | ~26 min | 9 x ~69.4 | ~8.7 min | 72 |
| GHM1 | 44.389 (same note) | 723 | 4 x ~181 | ~23 min | 9 x ~80.3 | ~10.0 min | 72 |

Each margin plan uses 3 or 4 of the 9 slots, so 24 or 32 of the 72 threads. The B-88 plan uses all 9 slots. Gene-call
wall time per set drops by about 2.3x (GHM1) to 3x (*derived*: margin wall / B-88 wall). The CPU-minutes do not change, apart
from `PROCESS_S` for each extra batch: 5 or 6 more batches x 15 s = 1.25 to 1.5 CPU-min (*derived*). After the batches,
the merge stays one process (`merge_cpu_min`).

## Byte identity

The output does not depend on the batch count (card B-48: the merge sorts every table). `tests/r1/test_b88_genecall_fill.py`
builds card B-48's fixture stage S1 with `--scan-jobs 9`. It gets 9 batches (the margin plan has 2) and the plan
record is `genecall.plan(..., batches=9)` byte for byte. Its gene-call files equal the one-process call's, and every
other file but `runs/` and the plan records equals the build of the margin plan (*measured*, wilkcomp02, 2026-12-09,
`scripts/pod_pytest.sh B-88`).
