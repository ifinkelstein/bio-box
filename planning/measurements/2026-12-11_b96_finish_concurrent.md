# Card B-96: the two levels' finishes at the same time (DEC-117)

Card B-96 (PI, 2026-12-11: `"yes, write the card and start it"`; DEC-117). The code is `biobox.stage`
(`_cluster_in_parts`, `_Flight`, `_finish_levels_at_once`), the key is `Profile.cluster_finish_concurrent` (`true` in
`profiles/oci_bm_opt3.yaml` only), and the tests are `tests/r1/test_b96_finish_concurrent.py` (no MMseqs2) and
`tests/r2/test_b96_finish_concurrent_mmseqs.py` (MMseqs2; it skips without it).

## 1. What changes

Without the key (every profile but OCI's), the finishes run as DEC-77 (4) set them: `cluster.finish.nr90`, then
`cluster.finish.nr50`, each whole or in its card B-78b steps. The code path is the one before the card.

With the key:

- After the last call (`cluster.<level>.members`), both levels' sequences start together, each in a thread of its
  own and in its own order: `.tsv`, `.aln`, the `reps` parts, the `tables` parts, the gather (or the whole step at one
  bucket).
- Every step keeps the threads it has without the key. A level's last step reads the allowance less the other
  level's steps in flight (card B-91's rule at the allowance that is left).
- A step of one level starts only when its threads fit the allowance beside the other level's steps in flight.
  The check and the count are made at once, under one lock (`_Flight.take`). Otherwise the step is held until a step
  ends, or for `RECHECK_S`.
- A step that a level runs whole is its own `bio-box run-step` process, as the parts are. run-step in the build's own
  process installs its signal forwarding only in the main thread (card B-84's reason).
- Each level prunes only its own intermediates (`clean_consumed`, under one lock for `.pruned.json`). The inputs both
  levels read (`db`, `db_h`, `prot.parquet`) are never pruned. They go with the work directory, after `cluster`
  (tested over every prune spec of the four modes).
- Both bucket counts are read before either level starts, so a refusal (card B-78b) leaves neither level half done.
- A failed step, an exception or `STOP` in one level stops the other level's launches. Both are waited for, and the
  first failure is returned.
- A resume runs only the steps without a record. `_redo_lost_cluster` first makes again exactly what `lost()` names,
  whatever either level's state (tested: one level finished and pruned, the other stopped; both stopped mid-way).

`l2/cluster.py` is not changed. No prune of one level's finish removes anything the other level's finish reads (the
card allowed a change there only if one did).

## 2. Byte identity

Byte identity was checked with MMseqs2 (`tests/r2/test_b96_finish_concurrent_mmseqs.py`). The release was clustered
in parts by build-stage's path, every step real, up to the finishes. The root and the scratch were copied aside. The
finishes and `cluster` then ran twice from that state, in the same paths: first in DEC-77 (4)'s order (the oracle),
then with the key.

Every published file was byte-identical: `cluster_member`, `cluster_member_aln`, `member_cluster` and the clustering
ledger. So was every clustering record (`l2/cluster_plan/`, each step's inputs and outputs). This held:

- in `hybrid-b1` and in `cascade`, at 1 and at 2 buckets, on R-02's 300 synthetic proteins;
- in `hybrid-b1` at 1 and at 2 buckets, on the 100x store.

In every sequential run no finish step of NR50 overlapped one of NR90. In every concurrent run some did.

*Measured*: wilkcomp02, 2026-12-10, about 17:18–17:22 CST, `env BIOBOX_TREE=/tmp/biobox-wt/B-96 sh
scripts/pod_pytest.sh B-96 tests/r2/test_b96_finish_concurrent_mmseqs.py -s`.

## 3. Scratch peak and wall on the 100x synthetic store

The store is card B-78b's 100x synthetic store: micro-S0's proteins, each copied 100 times with 3% of residues
substituted, 85,400 proteins.

The run used `hybrid-b1` and `--threads 4`. Each finish step was a process of its own, as run-step runs it. Two parts
of a phase ran at once (J = 2, C = 1), within an allowance of 16.

How the numbers were taken:

- **Wall** runs from the first finish step's start to the last one's end.
- **Scratch** is the bytes under the work directory, sampled every 0.02 s while the finishes ran.
- **Before** is the work directory's size as the finishes start.

*Measured*: wilkcomp02, 2026-12-10, about 17:20–17:22 CST, the command of §2 with `-k syn100`. Each is a single run
on a shared host.

| Buckets | Order | Finish wall (s) | Scratch before (B) | Scratch peak (B) | Peak above before (B) |
|---|---|---|---|---|---|
| 1 | sequential | 7.591 | 45,890,561 | 58,016,257 | 12,125,696 |
| 1 | concurrent | 3.840 | 45,890,561 | 68,744,858 | 22,854,297 |
| 2 | sequential | 18.988 | 45,890,751 | 63,728,436 | 17,837,685 |
| 2 | concurrent | 11.281 | 45,890,751 | 75,679,260 | 29,788,509 |

*Derived* from the table:

| Buckets | Concurrent wall ÷ sequential | Scratch peak, concurrent ÷ sequential | Peak above before, concurrent ÷ sequential |
|---|---|---|---|
| 1 | 0.51 (3.840 ÷ 7.591) | 1.18 (68,744,858 ÷ 58,016,257) | 1.88 (22,854,297 ÷ 12,125,696) |
| 2 | 0.59 (11.281 ÷ 18.988) | 1.19 (75,679,260 ÷ 63,728,436) | 1.67 (29,788,509 ÷ 17,837,685) |

What the numbers say:

- What the finishes add to scratch is close to the sum of the two levels' additions, not the larger of them. This is
  the cost DEC-77 (4) avoided on the pod.
- On R-02's 300 proteins the walls fell from 2.69 to 1.22 s (1 bucket) and from 11.07 to 6.35 s (2 buckets) in
  `hybrid-b1`, and alike in `cascade` (*measured*, §2's run).

**Projection to a release** (*derived*, not measured):

- At `r26.11.4` the finishes took `171.7` and `170.4` min of wall, one after the other (*measured*, the OCI root's run
  records, as card B-96 gives them).
- The fixture's ratios of 0.51 to 0.59 put the concurrent wall at about `175–202` min, against `342` min sequential:
  a saving of about `2.3–2.8 h` per release. The card's estimate is `2.5–3 h`; this is within 20% of it.
- The extra scratch at a release is not measured here. By the fixture it is about one level's finish intermediates
  (the peak above before rose `1.67–1.88x`). On OCI `/tmp` had `2.5 TB` free (*measured*, 2026-12-10, as the card gives it).
