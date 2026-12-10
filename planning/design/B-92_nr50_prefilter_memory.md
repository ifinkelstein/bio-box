# B-92 design: the NR50 prefilter's memory at a release of about 1.1 Tbp, and beyond

Card B-92 (tier H, DEC-115). The orchestrating session amended the card at the PI's word ("yes, add release sizes to the B-92
note"): for each option, a release plan for the work queued after `r26.12.2`. The PI decides in a decision row. This
note changes no production code. One probe was added to measure what decides between the options:
`tests/r2/probe_b92_prefilter_split.py`. Like `probe_b30_*`, it is not collected by the suite. Its raw output is in
`planning/measurements/2026-12-10_b92_prefilter_split/`.

Labels (AGENTS §6): *measured* means `wilkcomp02`, 2026-12-10, `env BIOBOX_TREE=/tmp/biobox-wt/B-92 sh
scripts/pod_pytest.sh B-92 tests/r2/probe_b92_prefilter_split.py -s`, in the pod's test image (`bio-box-test_faec1f4.sif`,
its MMseqs2), under a 32G scope at `nice 19`, unless another source is named. *Derived* gives the formula. *Estimate*
is a judgement.

## 0. Answer

- **Recommendation: option (a).** Give `cluster.nr50.11.prefilter` (NR50 step 0, `-s 1 --diag-score 0`, the DEC-29
  one-process call) a fixed target split with MMseqs2's own `--split N --split-mode 0`.
  - The plan sets `N` from the call's target residues, never from the host or the threads. `N` is at least `2`, from a
    power-of-two ladder.
  - Adopt it in the next release, the one that takes the `11` held stages.
- **Why (a).** It is deterministic: byte-identical files at `1`, `2` and `4` threads (*measured*). It cuts the call's
  memory to about `0.53x` at `N = 4` (*measured* on a fixture), which brings `1.1 Tbp` down to about `240–290 GB`
  (*derived*). It needs no new host, quota or hand-over.
- **What (a) changes in the released tables.** NR50 membership moves against the unsplit search, once, when the split is
  adopted:
  - `0.009%` of NR50 clusters on a sparse real sample;
  - `6.1%` on a dense constructed set (*measured*).

  After that, changing `N` moves much less: `0` clusters on the real sample and `0.5–1.1%` on the dense set (*measured*).
  Between earlier releases, `22.7%` and `33.6%` of NR50 clusters changed their member set anyway (*measured*, C-35
  checks of `r26.11.3` and `r26.11.4`).
- **What (a) cannot do alone.** About `37%` of the call's variable memory does not split with the target (*derived*
  from the fixture). From about `2.2–3.2 Tbp` (at `N = 8`, *derived*), (a) needs a second step: the same call also cut by query range into a few
  DEC-29 processes. Each of those rebuilds the k-mer table (B-44). At `5–6.5 Tbp` the call's CPU, `~39,000–95,000`
  CPU-min (*derived*), also passes the OCI profile's `cluster_cpu_min_max` of `30,000`. No memory option fixes that.
- **Option (b), a larger OCI shape, is exact but only a stopgap.**
  - `BM.Standard3.64` (`1,024 GB`) carries the next two releases at about the same price per hour as today.
  - A `2 TB` shape is needed at about `2.7 Tbp`, at `2.4x` the price per hour.
  - No recorded shape holds the call at `6.5 Tbp`.
  - It also needs quota increases (the last unblock took `6` days, *measured* in `oracle-compute.md` §1.2) and moving
    the root off the local NVMe.
- **Option (c), a smaller target with an equal result, does not exist with this MMseqs2.** The one exact memory saving
  is fewer threads, about `10–35%` (*estimate*). It is worth taking now (§6), but it is not enough.
- **Incremental clustering** belongs in the comparison as option (e). It saves train hours, not memory, and it
  reverses DEC-24.
- **Urgent, found on the way (§6).** B-91 gives this call `36` threads on OCI, against the `18` of the `212.5 GB`
  measurement. The `r26.12.2` chain's NR50 gate (`<= 430 GB`) does not count that. At `768 Gbp`, `36` threads may take
  the peak to about `365–504 GB` (*estimate*), against the `460G` scope.

## 1. The call and what is known

- **The call.** `cluster.workflow("nr50", "hybrid-b1")` step 0 is `prefilter input_step_redundancy
  input_step_redundancy pref_step0 -s 1 --comp-bias-corr 0 --diag-score 0 --min-ungapped-score 0 --max-seqs 20 --split 0
  --split-mode 2 --split-memory-limit 0 ...` (`src/biobox/l2/cluster.py`, `_prefilter`).
  - With `--diag-score 0` it cannot search a shared index (B-44: MMseqs2 18.8cc5c aborts), so its query parts would each
    rebuild the table. It therefore runs as one process under DEC-29.
  - Today's `--split 0 --split-mode 2` lets MMseqs2 split by the memory it sees. `check_prefilter_log` refuses any log
    that does not say `Process prefiltering step 1 of 1`.
- **What B-37 measured.** A target split changes results: `3,081` of `78,316` entries at `--split 3 --split-mode 0`, on
  the NR90 step-0 call of a 100,000-protein S1 sample (*measured*, B-37 design §3).
- **Peak RSS.** `153.69 GB` at `r26.11.4` (`287.03 Gbp`, `245.08 M` distinct proteins, `18` threads, *measured*,
  wilkcomp02). `212.5 GB` at `r26.12.1` (`438.238 Gbp`, `398.20 M` proteins, `18` threads, `1,162.6` CPU-min, `68.5` min,
  *measured*, OCI, DEC-115).
- **No release records on the pod.** The probe's read-only pass over the pod root's `l2/cluster_plan/` found `0` prefilter
  cut records (*measured*, `recorded_done calls 0`). The releases that had them are retired, so this call's targets and
  residues at release scale are not in hand. `r26.12.1`'s records on the instance would give them, and which
  `peak_rss_source` the `212.5 GB` used.
- **Projected unsplit peak (`U`) at `18` threads.** *Derived*, `U(G) = 212.5 GB x (G / 438.238)^e`, where `e = 0.797`
  (DEC-115's measured growth) at the low end and `e = 1` (in proportion) at the high end:

| Release total `G` | `768` (`r26.12.2`) | `1,121` (`1.1 Tbp`) | `1,351` | `2,751` | `5,000` | `6,551` |
|---|---:|---:|---:|---:|---:|---:|
| `U`, GB | `332–372` | `449–544` | `521–655` | `919–1,334` | `1,479–2,424` | `1,835–3,177` |

## 2. What the probe measured

### 2.1 Determinism of a fixed split

`cluster.run` in `hybrid-b1` was run with only NR50 step 0 changed to `--split 4 --split-mode 0`.

- At `1`, `2` and `4` threads it gave byte-identical published files on both inputs (asserted, passed).
- The unsplit call at `2` and `4` threads did the same.
- Every log said `Process prefiltering step k of N` for exactly the `N` asked (asserted). On a `32G` scope MMseqs2 did
  not choose a split of its own.
- NR90 was unchanged at every `N`: `hybrid-b1`'s NR90 has no prefilter (asserted).

### 2.2 How much a fixed split changes NR50

These compare the unsplit oracle with `N = 2, 4, 8`, which all gave the same numbers against unsplit (*measured*).
"Entries" is B-37's measure: prefilter entries whose target set differs. "Clusters kept" is C-35's check: same member
set, so same `cluster_uid`.

| Input | Step-0 targets | Entries | Hits, unsplit to split | NR50 clusters kept | Members in a changed cluster | NR50 cluster count |
|---|---:|---:|---|---:|---:|---|
| S1 sample (first `100,000` proteins by uid, as B-37) | `63,204` | `658` (`1.04%`) | `150,430` to `159,265–161,997` (`+5.9%` to `+7.7%`) | `58,791 / 58,796` (`99.991%`) | `48 / 100,000` | `58,796` either way |
| Constructed: dense families up to `300` members, `2–20%` mutations per generation, `5%` fusions | `3,330` | `625` (`18.8%`) | `35,525` to `41,975–42,288` (`+18.2%` to `+19.0%`) | `1,085–1,086 / 1,156` (`93.9%`) | `2,671–2,701 / 14,099` | `1,156` to `1,169–1,170` |

Between split counts (*measured*):

- S1 sample: `0` NR50 changes for `2↔4`, `4↔8` and `2↔8`; `259–270` entries differ.
- Constructed: `99.1%` (`2↔4`), `99.5%` (`4↔8`) and `98.9%` (`2↔8`) of clusters kept.

The prefilter alone on the first `1,000,000` S1 proteins, unclustered and so dense in near-duplicates (*measured*):

- `520,918` of `1,000,000` entries differ at every `N`.
- Hits grow from `14.21 M` to `24.47 M` (`N = 2`), `27.06 M` (`N = 4`) and `30.46 M` (`N = 8`).

How to read this:

- A target split keeps **more** candidates, not fewer. Each split ranks its own targets, so more pairs pass. The split
  search is a little more sensitive, not degraded.
- The effect grows with how many homologs compete for a query's `--max-seqs 20`.
- The real step-0 target is NR90 representatives after NR50 linclust. At release scale it is denser than a
  100,000-protein sample and sparser than the raw S1 set. The release-scale change is not measured; it should lie
  between the S1 sample and the constructed set (*estimate*).
- More hits mean more work for `cluster.nr50.12.align`: about `+6%` to `+19%` (*estimate*, from the hit counts).

### 2.3 Memory and CPU of the call alone

The prefilter ran alone with step 0's argv on the first `M` S1 proteins, query = target (*measured*, `wait4`
`ru_maxrss`).

| Run | Peak RSS GB | CPU-s | Wall s |
|---|---:|---:|---:|
| `M` = 250k, 4 threads | `1.173` | `77.7` | `21.4` |
| `M` = 500k, 4 threads | `1.469` | `159.7` | `42.6` |
| 1M, threads 1 / 2 / 4 / 8 | `1.924 / 1.972 / 2.031 / 2.056` | `318 / 292 / 330 / 342` | `320 / 150 / 86 / 46` |
| 1M, 4 threads, `N` = 2 / 4 / 8 | `1.725 / 1.507 / 1.402` | `477 / 737 / 1,083` | `127 / 195 / 289` |

What follows from the table (*derived*):

- **Fixed part.** `0.909 GB` (the intercept of the 500k and 1M runs). The slope is `4.69` B per residue at 4 threads.
- **The split's effect.** The variable part at 1M (peak less `0.909`) falls to `0.73x` at `N = 2`, `0.53x` at `N = 4`
  and `0.44x` at `N = 8`. A least-squares fit `q + s/N` gives `q = 37%` that does not split and `s = 63%` that does,
  within `4.4%` of every point. The `37%` (*estimate* of what it is) is the query side, which stays whole in a target
  split: the query sequences and the per-query result buffers.
- **Threads.** From 1 to 8 threads the variable part grows by `19` MB per thread at 1M targets, about `19` B per target
  per thread. The step from 4 to 8 threads is only `6` B, the step from 1 to 2 is `48` B. Going from 18 to 36 threads
  would therefore add about `+10%` to `+35%` of the variable part, `+26%` on the linear fit (*estimate*, extrapolated
  from 1M targets).
- **CPU of a split.** Each extra split costs `106` CPU-s at 1M (`4.4e-7` CPU-s per query residue), mainly from
  regenerating the query's k-mers per split. That is `+0.32x` of the unsplit call per extra split at this size. At
  release scale the overhead is linear in residues while the work grows faster (`g = 0.63` on targets, `CALL_FIT`), so
  its share falls. At `1.1 Tbp`, `N = 4` adds about `+10–35%` to the call's CPU (*estimate*), or about `+0.3–1 h` wall
  at 36 threads.

## 3. The options

`U` is the unsplit peak of §1 at 18 threads. At 36 threads (B-91) multiply by `1.10–1.35` (*estimate*, §2.3). Scope:
`460G` on `BM.Optimized3.36` (512 GB).

### (a) A fixed, plan-chosen target split

- **Memory.** About `U x (0.37 + 0.63/N)` (*derived* from the fixture's shares; the release-scale share is an
  *estimate*).

  | Release | 18 threads | 36 threads |
  |---|---:|---:|
  | `1.1 Tbp`, `N = 4` | `238–288 GB` | `262–389 GB` |
  | `1.35 Tbp`, `N = 8` | `229–288 GB` | `252–389 GB` |
  | `2.75 Tbp`, `N = 8` | `404–587 GB` (over) | |
  | `5 Tbp`, `N = 16` | `605–991 GB` | |

  At `N = 8`, `0.44 U` passes `460G` from about `2.2–3.2 Tbp`. The floor, `0.37 U`, passes it from about `2.6–4.0 Tbp`
  (*derived*: `U(G) = 460 / 0.44` and `460 / 0.37`). Beyond that, (a) needs **query parts**: `P`
  processes over query ranges, each with the same target split, so the peak is about `U x (0.37/P + 0.63/N)`.
  - `P = 4, N = 8`: `156–229 GB` at `2.75 Tbp` (*derived*).
  - `P = 8, N = 16`: `156–270 GB` at `6.55 Tbp` (*derived*).
- **Query parts are not free.** Each part rebuilds every split's table: one whole table build per part, at about
  `2.1e-4` CPU-s per target (B-41's rate, pod CPUs). Targets at `6.5 Tbp` are about `U / 2,400 B` = `0.8–1.3` billion
  (*estimate*, from `r26.11.2`'s `39.57 GB` over `16.09 M` targets, *measured*). That makes about `2,700–4,600` CPU-min
  per part (*derived*), so each part is its own DEC-29 process.
- **Query parts and equality.** That parts of a split call equal the one-process split call is expected, as B-37 showed
  for the unsplit call with `--add-self-matches 1`, but it is **not measured**. The implementing card tests it.
- **Wall and cost.**
  - The call's CPU grows by `+10–35%` at `N = 4` (§2.3), about `+0.3–1 h` on the train.
  - `nr50.12.align` grows by `+6–19%` (§2.2), well under an hour at `1.1 Tbp` (*estimate*).
  - No host change, no quota, no copying.
- **Determinism.** It is a pure function of the plan: `N` comes from the cut record's target residues and is recorded
  there. Byte-identical files at any thread count (*measured*, §2.1).
  - Host independence rests on MMseqs2 splitting the target by residues when `N` is given, which is believed, not
    measured on a second host. The changed `check_prefilter_log` (it requires `of N`) refuses any other split.
  - `--split-mode 0` must be explicit: with today's `2`, MMseqs2 chooses between a query and a target split from the
    memory it sees.
- **What changes in released tables.**
  - `cluster_member`, `member_cluster`, `cluster_member_aln` at NR50, and the NR50 tokens and postings built on them, by
    the amounts of §2.2: once at adoption, then little when `N` changes.
  - NR90 is unchanged.
  - Keep `N` out of `params_hash` (it already leaves out the method), so a cluster with an unchanged member set keeps
    its `cluster_uid`. The plan's cut and the ledger record `N`.
  - `PLAN_FORMAT` rises, so B-49 reuse does not take a pre-split plan as equal.

### (b) A larger-memory OCI shape for the train

All shapes and prices are as recorded in `oracle-compute.md` §2 (*published*, 2026-12-02). Quotas are as measured
there.

| Shape | RAM | $/h | Quota on record |
|---|---:|---:|---|
| `BM.Optimized3.36` (today) | `512 GB` | `2.712` | in use |
| `BM.Standard3.64` | `1,024 GB` | `2.80` (`2.56` plus 4 TB block `0.24`) | `62` OCPU against `64` needed |
| `BM.Standard.E3.128` / `E4.128` | `2,048 GB` | `6.272` plus block | `100` / `0` OCPU against `128` |
| `BM.DenseIO.E6.Ax.192` | `2,304 GB` | `34.502` (as recorded) | `576` OCPU |

- **Memory.**
  - The call is unsplit: `U` at 18 threads, `1.10–1.35 U` at 36.
  - `1.1 Tbp` (`449–734 GB`) and `1.35 Tbp` (`521–884 GB`) fit `1 TB`.
  - `2.75 Tbp` (`919–1,800 GB`) needs `2 TB`.
  - `5 Tbp` (`1,479–3,270 GB`) fits only the low end of a `2 TB` shape. `6.5 Tbp` fits no recorded shape.
- **Wall.** Unchanged or shorter: more cores, if block-volume I/O keeps up. That is not measured. Every OCI build so far
  used local NVMe.
- **Cost.**
  - `BM.Standard3.64` costs about the same per hour as today.
  - The `2 TB` shapes cost `2.4x` today's per hour (*derived*: `6.512 / 2.712`).
  - Waiting for quota on a dynamic-limit tenancy: the `Optimized3` unblock took 2026-12-02 to 2026-12-08 (*measured*).
- **Hand-over of the root.** Today's root, the `11` held stages' inputs and the scratch are on the instance's local
  NVMe, which cannot be detached. Two ways:
  - Run the whole next release (wave and train) on the new shape, with block volumes. That needs copying `~1 TB` root
    plus inputs (*estimate*). Inside OCI the rate is not measured; `tower` to OCI ran at `52–104` MB/s (*measured*,
    STATUS 2026-12-08).
  - Build the wave on `Optimized3` with the root on a block volume from the start, then detach it and attach it to the
    larger shape for the train. This puts the wave's I/O on block storage.
- **Determinism.** Exact: the call as today.
- **What changes in released tables.** Nothing.

### (c) A smaller prefilter target with an equal result

None exists with MMseqs2 18.8cc5c:

- A query's top candidates depend on every target it competes with. Each split ranks its own targets (§2.2), so no
  partition of the target merged by this binary reproduces the whole search.
- NR50 "in parts" over NR90 representatives would need a partition with no edge across parts, which is known only after
  the search. Greedy clustering by length (`--cluster-mode 2`) is global.
- A length bound does not help: with `--cov-mode 1`, a query of length `L` reaches every target up to `1.25 L`, so the
  longest queries need the whole index.

What is exact and does save memory:

- **(c1) Fewer threads for this one call.** Files are identical at any thread count (§2.1; B-91). Going from 36 back to
  18 saves the `+10–35%` of §2.3 (*estimate*). Below 18 the saving is a few percent more, at proportionally longer
  wall. It does not take `1.1 Tbp` under `460G`: `449–544 GB` at 18 threads. The ceiling at 18 threads is
  `948–1,155 Gbp` (*derived*: `U(G) = 460`).
- **(c2) A smaller scope overhead.** For example `MemoryMax` from `460G` to about `490G` (*estimate*). That is `+6%`, not
  a solution.

### (d) Others considered

- **(d1) A newer MMseqs2 without the B-44 abort.** It would let step 0's query parts share one index: CPU in parts under
  300 CPU-min, and one copy of the index shared by every part. It does not shrink the index itself, about `1.26` KB per
  target at `-s 2` (B-43, *measured*), so `5 Tbp` stays over `512 GB`. Worth pinning later for the CPU of §0.
  `container/environment.yml` is the PI's.
- **(d2) A patched MMseqs2 whose target split merges candidates exactly.** That means merging each split's candidate
  scores before cutting to `--max-seqs`. In principle that would make (a) exact. It is a fork to build and pin; not
  proposed.
- **(d3) Release scoping alone** (DEC-115's split). It only delays the problem: each release clusters every protein
  again (DEC-24), so the total grows anyway.

### (e) Incremental clustering

New proteins would be searched against the existing representatives (`mmseqs clusterupdate`).

- **It belongs in the comparison as its own option, but for cost, not memory.**
  - The prefilter's target would be the existing NR50 representatives, about the same set as step 0's target today. Its
    index needs about the same memory, and it grows with the catalog.
  - What it saves is the train's clustering hours: a release searches its new proteins, not all of them. Tokens,
    postings, manifest and pack still run over the whole catalog (*estimate*; not quantified here).
- **It reverses DEC-24.** Results would depend on the order stages arrived, the from-scratch check would be lost, and
  clusters would never re-centre or merge. It needs its own H decision.
- **Not recommended now.**

## 4. Release plans for the queued work

### 4.1 The queue

The orchestrating session's order. Totals are cumulative from `r26.12.2` (`768` Gbp). Each release's train clusters the
**whole catalog again** (DEC-24), so train hours and cost per release grow with the total, not with what is new. Fewer,
larger releases cost less in all.

| Work | New Gbp | Basis |
|---|---:|---|
| `11` held `r26.12.2` stages | `352.921` | *derived*, DEC-115 |
| `JGI_LR532` | `~100–158` | *estimate*; `157.71 GB` raw FASTA, *measured*, before the `>= 5 kb` filter and dedup |
| MGnify species reps (C-99) | `~30–57` | *estimate*; `57.485 Gbp` *derived*, before removing species in GTDB/GlobDB |
| `EEMC1` (C-101) | `~20–60` | *estimate*; `181.34 Gbp` *derived*, before species dereplication |
| Tara SMAGs | `~15–25` | *estimate* from `7.30 GB` gz, *measured*; needs C-60's eukaryotic calling |
| These four together | `~230` | *estimate* |
| Pfam 39.0 rescan (DEC-109) | `0` | `~315,000` CPU-min of wave work. At 72 threads it is about `73 h`, `$198` at `$2.712/h` (*derived*, full use; *estimate* that OCI's CPU-min match). It does not change the prefilter. |
| SPIRE `SPX2` tranches 2–5 (DEC-107) | `~1,400` | *estimate* |
| SPIRE tranches 6–16 | `~3,800` | *estimate* |

### 4.2 Train hours

`H(G)` is from `12–20 h` at `438` Gbp (the orchestrating session's *estimate* for `r26.12.1`'s train). The low end
scales with `(G / 438.238)`, the high end with `20 x (G / 438.238)^1.25`, for clustering's superlinear growth
(*derived*). Cost is at `$2.712/h` unless the shape says otherwise. These are train hours only; the waves are not
included.

| Total `G` | `768` | `1,121` | `1,351` | `2,751` | `6,551` |
|---|---:|---:|---:|---:|---:|
| Train `h` | `21–40` | `31–65` | `37–82` | `75–199` | `179–588` |
| Cost at `$2.712/h` | `$57–109` | `$83–175` | `$100–222` | `$204–539` | `$487–1,595` |

### 4.3 Plans

The step-0 peaks are shown at 18 threads, then 36 threads.

| Plan | Release | Total, new Gbp | Step-0 peak | Train `h` | Train cost |
|---|---|---|---|---:|---:|
| **A**: option (a) on `BM.Optimized3.36` | A1: held `11` | `1,121`, `+353` | `N = 4`: `238–288` / `262–389 GB` | `31–65` | `$83–175` |
| | A2: LR532, MGnify, EEMC1, SMAGs (Pfam 39.0 in its wave, `+~$198`) | `~1,351`, `+~230` | `N = 8`: `229–288` / `252–389 GB` | `37–82` | `$100–222` |
| | A3: SPX2 2–5 (needs query parts) | `~2,751`, `+~1,400` | `P = 4, N = 8`: `156–229` / `172–309 GB` | `75–199` | `$204–539` |
| | A4: tranches 6–16 (needs query parts and a CPU-cap decision, §0) | `~6,551`, `+~3,800` | `P = 8, N = 16`: `156–270` / `172–365 GB` | `179–588` | `$487–1,595` |
| | **All four** | | | `322–934` | `$873–2,533` |
| **A'**: as A, with A1 and A2 one release when C-99 to C-101 are staged in time | | `~1,351` | `N = 8` | | saves one train, `$83–175` |
| **B**: option (b), unsplit | B1: held `11`, on `BM.Standard3.64` (quota `64`) | `1,121` | `449–544` / `494–734 GB`, under a `~920G` scope (*estimate*) | `31–65` | `$86–181` at `$2.80/h` |
| | B2 | `~1,351` | `521–655` / `573–884 GB` | `37–82` | `$104–229` |
| | B3: on a `2 TB` shape (`E4.128`, quota `0` to `128`) | `~2,751` | `919–1,334` / `1,011–1,800 GB` | `75–199` | `$490–1,294` at `$6.512/h` |
| | B4 | `~6,551` | `1,835–3,177 GB` | | no recorded shape; falls back to A |
| **C**: option (c1) only, 18 threads on today's host | | | | | no release beyond `r26.12.2` is safe: `1,121 Gbp` projects to `449–544 GB` against `460G` and the `430 GB` gate |
| **E**: incremental (needs DEC-24 reversed) | | | memory as B | fewer than the table's, by the share of clustering in the train (not measured) | |

Each B release also pays the hand-over or the block-storage wave of §3(b), and the quota wait.

## 5. Comparison

| | (a) fixed target split | (b) larger shape | (c1) fewer threads | (e) incremental |
|---|---|---|---|---|
| Peak at `1.1 Tbp` | `238–288 GB` (`N = 4`, 18 threads) | `449–544 GB`, needs `1 TB` | `449–544 GB`, over | as (b) |
| Peak at `5 Tbp` | `~200–330 GB` with query parts (`P = 4–8`, `N = 16`) | `1.5–2.4 TB`, low end only on `2 TB` | over | as (b) |
| Wall | `+0.3–1 h` per train at `1.1 Tbp`; query parts add table builds above `2.7 Tbp` | same or shorter, if block I/O keeps up | longer for this one call | shorter clustering |
| Cost | Today's `$2.712/h` | `$2.80/h` to `2.75 Tbp`, then `$6.51/h`; quota waits; copying the root | none | lower per train |
| Determinism | Byte-identical at any thread count (*measured*); `N` from the plan | Exact | Exact | Order-dependent, against DEC-24 |
| Released tables | NR50 moves once, `0.009–6.1%` of clusters (fixture range), then `<= 1.1%` per change of `N`; NR90 unchanged | Unchanged | Unchanged | Changes, and drifts by order |

## 6. Recommendation and what follows

1. **Now, for `r26.12.2` (running): urgent.** Check the chain's thread count for `cluster.nr50.11.prefilter`.
   - On the B-91 tree it runs at `min(36, allowance)` (`profiles/oci_bm_opt3.yaml`).
   - The gate projected `212.5 GB` at 18 threads. At 36 threads the call may need `+10–35%` (*estimate*, §2.3), giving
     `365–504 GB` at `768` Gbp against the `460G` scope.
   - Options for the orchestrating session and the PI:
     - run this one call at 18 threads (a profile or code change, exact: §2.1);
     - or accept the risk and watch the step.
   - `r26.12.1`'s step-0 record states its threads and peak source and should be read first.
2. **Decide (a) for the release that takes the `11` held stages.** It needs a code card (M) on `src/biobox/l2/cluster.py`:
   - `_prefilter` for NR50 step 0 (and the NR90 step of `cascade`) takes `--split N --split-mode 0`.
   - `N` comes from the cut: `N = max(2, 2^ceil(log2(residues / R)))`. `R` is a code constant chosen from §2.3 and
     `r26.12.1`'s record, so that `U x (0.37 + 0.63/N)` at 36 threads stays under about `60%` of the scope. `N` goes in
     the cut record and the ledger, never in `params_hash`.
   - `check_prefilter_log` requires `step k of N` for that `N`.
   - `PLAN_FORMAT` goes to `3`.
   - Tests: byte-identical at 1, 2 and 4 threads; the log check; the B-41 and B-45 equality tests against `cluster.run`
     with the same `N`; the C-35 check run on the first release with it, reported against the fixture range.
   - `train_est.py` and the A-44 `nr50_peak` gate get `r(N)` and the thread factor.
3. **Before `SPX2` (about `2.7 Tbp`): a second card for query parts of the split call.** Each part is a DEC-29 process
   rebuilding its tables, and the card must test that the parts equal the one-process split call. In the same window:
   - an H card on the step-0 CPU (`cluster_cpu_min_max` or B-44's newer MMseqs2);
   - the step-1 `createindex` and its parts. That is also a whole-target index: `55.98 GB` at `24.30 M` targets,
     `2,304` B per target at `r26.11.3` (*measured*, the hybrid design note). It is the next memory wall after step 0
     and is not in this card.
4. **Keep (b) as the fallback** if the PI will not accept any change in NR50 results. It carries the queue to about
   `2.7 Tbp` (`1 TB`, then `2 TB`) and no further. Request the `standard3-core-count >= 64` quota early if it is chosen.
5. **Release cadence.** Prefer plan A'. Every release re-clusters everything, so merging the held stages with C-99 to
   C-101 saves one full train (`$83–175`, *derived*).

## Appendix: the probe

`tests/r2/probe_b92_prefilter_split.py` runs in three parts:

- **Read-only records** of the root (none were found).
- **`cluster.run` in `hybrid-b1`**, unsplit and with NR50 step 0 at `--split N --split-mode 0`, on two inputs: the
  constructed set (seed `92`, `14,099` proteins) and the first `100,000` proteins of S1 by `protein_uid`, read from
  `/tmp/if2453/r10/root` (gene-call version `pyrodigal-3.7.1-gv-0.3.2-p2`). It asserts determinism and NR90 equality.
- **The prefilter alone** with step 0's argv on the first `250,000`, `500,000` and `1,000,000` S1 proteins: 1–8 threads,
  `N = 1–8`.

The runs took `169 s` (constructed) and `2,196 s` (S1 and memory), at most 8 threads. The raw lines are in
`planning/measurements/2026-12-10_b92_prefilter_split/probe_constructed.log` and `probe_s1_and_memory.log`.
