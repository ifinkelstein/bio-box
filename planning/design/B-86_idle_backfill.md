# B-86 Idle-capacity backfill: design note (design phase)

Card: `B-86` in `planning/tasks/TASKS.md` (tier **H**). Decisions read: `DEC-108` (the backfill scans with Pfam `39.0`;
its design starts now; its code waits for a decision row), `DEC-49`, `DEC-54`, `DEC-64`, `DEC-101`. Rules: AGENTS
§3.7, §3.9, §3.10, §4, §7.2. Written by the card's worker, 2026-12-08 (CST). This note decides nothing: it proposes,
with one measurement, and lists what the PI must decide (§9) and the code cards that follow (§10).

Measurement scripts beside this note: `B-86_yield_bench.py` (the workload), `B-86_yield_run.sh` and
`B-86_yield_run2.sh` (the two drivers, as run on `wilkcomp02`).

## 0. Summary

1. **The card's yielding mechanism does not meet its target.** A saturating background scan in a slice with
   `CPUWeight=1` made a 16-thread pyhmmer step on the same CPUs `1.38x` slower, and with `CPUWeight=idle` (cgroup v2
   `cpu.idle`, the kernel's idle class for a whole cgroup) `1.27x`; the target was `1.05x`. A background held to one
   CPU's worth (`CPUQuota=100%`) still cost `1.19x`. A background on the other hardware threads of the step's cores
   made it `1.36x` slower whatever its weight and raised the step's CPU time `1.35x`, which the `DEC-64` rate guard
   would read as an overrun. `nice` alone (the account's practice today) gave `2.72x`. Details in §1.
2. **What does work is not sharing a core:** the same background on `16` other cores left the step at `1.03x`
   (`1.015x` against the same driver's unloaded runs). So the proposed mechanism (§2) is a gate, not a weight: the
   backfill runs in its own slice (`CPUWeight=idle`, `MemoryMax`), a controller sizes it to whole idle cores and
   **freezes** the slice (`systemctl --user freeze`, *measured* to work at user level on `wilkcomp02`)
   within a poll whenever the build's own use leaves no core free; `run-step` leaves exactly that slice out of
   `own_other`, so a build step never holds for it.
3. **It writes nothing into the data root while a build or a train runs.** Every backfill step is a `run-step` on a
   separate *backfill root* (same layout); a completed, verified stage-library is **admitted** into the data root by
   one `run-step` per stage at the start of the next release train, before its listing and `release_def` (§3). The
   release that follows names it; no earlier release, no running build, no listing check sees a change.
4. **Mixed Pfam versions are the largest open risk** (§4.3): a release holding `pfam-38.2` and `pfam-39.0` domains
   splits every family into two tokens. The PI decides it with R-28 (§9).

## 1. The yielding measurement

### 1.1 Question and method

Does a background scan in a systemd slice with `CPUWeight=1` (or lower) leave a multi-threaded step within `5%` of its
unloaded wall time? On a `112`-CPU host a `16`-thread step and a `16`-thread background at most `32` threads (the
brief's limit) never meet unless they are made to share CPUs, so both were pinned with `taskset` to the same CPUs:

- `S16`: CPUs `0-15`, `16` distinct physical cores (their SMT siblings are `56-71`; `lscpu` and
  `/sys/devices/system/cpu/cpu0/topology/thread_siblings_list` = `0,56`, *measured*): competition by time-slicing only.
- `S32`: the same `16` cores with both hardware threads (`0-15,56-71`): the background takes the hardware threads the
  step leaves, as a backfill that fills a `72`-thread OCI host around a narrower step would.

Workload (`B-86_yield_bench.py`): `pyhmmer.hmmsearch` (pyhmmer `0.12.3`, Python `3.14.10`, the test image
`bio-box-test_faec1f4.sif`), the domain scan's own call. Foreground: the first `2,800` Pfam `38.2` HMMs against
`100,000` distinct degapped Pfam `38.2` seed sequences (`17.1 MB` FASTA), `cpus=16`, one transient scope in
`app.slice` under `MemoryMax=16G` at `nice 19`, as `run-step` opens one. Background: the next `2,800` HMMs against the
same sequences, looped, `cpus=16`, a service in `b86bg.slice` (`MemoryMax=16G`, `nice 19`), started `30 s` before the
foreground. The slice's `CPUWeight` was set per condition with `systemctl --user set-property --runtime`, and the
driver logged the slice's `cpu.weight` and `cpu.idle` files each time (`1`/`0` for `CPUWeight=1`, `0`/`1` for
`idle`, `100`/`0` for the default). Each condition `3` times, interleaved (`A16 W16 I16 N16 A32 W32 I32`, then the
second driver's `A16 D16 T16 Q16 P16 PI16`). Every foreground run returned the same `156,018` hits.

Host and time: `wilkcomp02`, 2026-12-08, `20:37`–`22:15` CST (night cap `56`, DEC-101). Before the start, `top`
showed no other user computing; in all `33` `top` snapshots the drivers took (one before each foreground run but the
`P16` and `PI16` ones, logs `/tmp/if2453/b86/run.log` and `run2.log` on the pod) no process of another login user
reached `20%` of a CPU (only root's daemons and uid 999's `ampscansvc`). The account's other work (other agents' test
shards and B-82p2 lanes) ran beside: the busiest `15` processes of the account summed to `2.9`–`15.3` CPUs in the
snapshots without a `16`-thread background (`A` and `Q` conditions) and at most `34.1` with one (`22:02`, `T16`), so with the foreground's `16` the account reached about `50` CPUs by that
count (*derived*; `top` lists only the busiest processes, so a lower bound), under `56`. Load average `27`–`69`.

### 1.2 cgroup facts on wilkcomp02 (*measured*, 2026-12-08)

- cgroup v2 (`cgroup2 on /sys/fs/cgroup ... nsdelegate`), kernel `6.8.0-149-generic` (EEVDF scheduler), systemd `255`
  (`255.4-1ubuntu8.18`).
- The user manager's delegated controllers are `cpu memory pids`
  (`/sys/fs/cgroup/user.slice/user-601287.slice/user@601287.service/cgroup.controllers`). So `CPUWeight`, `CPUQuota`,
  `MemoryMax` and freezing work at user level; **`IOWeight` does not**: `systemctl --user set-property ... IOWeight=1`
  is accepted and shown, but the slice has no `io.weight` file (no `io` controller), so it does nothing. No
  `cpuset` either, so `AllowedCPUs` cannot be enforced by a user unit; `taskset` (`sched_setaffinity`) can.
- `CPUWeight=1` on a user slice writes `cpu.weight` = `1`; `CPUWeight=idle` writes `cpu.idle` = `1` (and `cpu.weight`
  reads `0`).
- `systemctl --user freeze <slice>` froze a user slice and its service (`FreezerState=frozen`, the slice's
  `cgroup.events` `frozen 1`); `thaw` released it.

### 1.3 Results

All *measured*, `wilkcomp02`, 2026-12-08, by the two drivers above; summary by `B-86_yield_summary.py` over
`/tmp/if2453/b86/results.jsonl` and `results2.jsonl`. "Ratio" is the mean against the unloaded condition of the same
CPU set: `A16` pooled over both drivers (`6` runs), `A32`, and `P16` for `PI16`. "bg CPUs" is the background's CPU
during the foreground run, *derived*: the change of the slice's `cpu.stat` `usage_usec` between the driver's two log
lines divided by the foreground's wall time (slightly high: it includes the second or so between the foreground's end
and the second line).

| Cond | Step's CPUs | Background (16 threads, `nice 19`) | Wall s, each run | Mean | Ratio | Step CPU s (mean) | CPU ratio | bg CPUs |
|---|---|---|---|---|---|---|---|---|
| `A16` | `0-15` | none | `73.7`, `73.1`, `72.8`; `73.7`, `76.1`, `75.8` | `74.2` | `1` | `1,165` | `1` | - |
| `W16` | `0-15` | same CPUs, `CPUWeight=1` | `108.0`, `97.4`, `101.3` | `102.3` | `1.378` | `1,154` | `0.991` | `5.7` |
| `I16` | `0-15` | same CPUs, `CPUWeight=idle` | `96.9`, `94.3`, `92.0` | `94.4` | `1.272` | `1,152` | `0.989` | `4.9` |
| `N16` | `0-15` | same CPUs, default weight (`100`): `nice` alone | `224.6`, `179.7`, `200.4` | `201.6` | `2.716` | `1,162` | `0.998` | `10.8` |
| `Q16` | `0-15` | same CPUs, `idle`, slice `CPUQuota=100%` | `89.0`, `88.1`, `86.7` | `87.9` | `1.185` | `1,218` | `1.046` | `1.1` |
| `T16` | `0-15` | the SMT siblings `56-71`, `idle` | `105.0`, `104.6`, `115.9` | `108.5` | `1.462` | `1,644` | `1.411` | `16.1` |
| `D16` | `0-15` | `16` other cores `16-31`, `idle` | `74.9`, `77.2`, `76.9` | `76.3` | `1.028` | `1,190` | `1.021` | `15.9` |
| `A32` | `0-15,56-71` | none | `76.2`, `75.7`, `73.3` | `75.1` | `1` | `1,197` | `1` | - |
| `W32` | `0-15,56-71` | same CPUs, `CPUWeight=1` | `101.7`, `102.3`, `102.6` | `102.2` | `1.361` | `1,625` | `1.358` | `17.0` |
| `I32` | `0-15,56-71` | same CPUs, `CPUWeight=idle` | `102.1`, `102.2`, `102.0` | `102.1` | `1.360` | `1,620` | `1.354` | `16.9` |
| `P16` | `0-15` | none; the step as `16` one-thread processes | `166.3`, `165.8`, `174.0` | `168.7` | `1` | `2,614` | `1` | - |
| `PI16` | `0-15` | same CPUs, `CPUWeight=idle` | `230.3`, `262.8`, `271.4` | `254.8` | `1.510` | `2,644` | `1.011` | `5.5` |

Against the second driver's own unloaded runs (`73.7`, `76.1`, `75.8`, mean `75.2`), `D16` is `1.015` (*derived*).
(`P16`'s processes each scanned the same first `175` HMMs, so its CPU is not comparable with `A16`'s; it is only
`PI16`'s baseline.)

### 1.4 Reading

1. **A weight does not keep a step whole when it shares CPUs with the backfill.** With `CPUWeight=1` the background
   still took about `5.7` of the step's `16` CPUs, with `idle` about `4.9`, and the step's wall time rose `38%` and
   `27%`. Its CPU time did not change (`0.99`): it lost time on the CPUs, not efficiency. Held to one CPU's worth
   (`Q16`) the background still cost `18.5%`, three times its `1/16` share (*derived*: `0.185 / 0.0625`): a
   16-thread search waits for its slowest thread, so a share lost on one CPU delays all of them. Independent
   one-thread processes (`PI16`) fared no better (`1.51x`); a plausible reading, not measured, is that with no more
   CPUs than step threads the load balancer leaves some step processes stacked while a CPU runs only background work.
   Either way the card's premise, that with `CPUWeight=1` "the kernel gives the build every core it wants", does not
   hold on this host (kernel `6.8`, EEVDF).
2. **`nice` alone is far worse** (`2.72x`): the background took about `10.8` of `16` CPUs although both ran at
   `nice 19` in their own cgroups, where only the cgroups' weights count against each other.
3. **SMT siblings cost the same whatever the weight** (`W32` and `I32` both `1.36x`; `T16`, where every core of the
   step has a background thread beside it, `1.46x`): two hardware threads share one core's vector units, and no
   scheduler setting changes that. The step's **CPU time rises as much** (`1.35x` to `1.41x`), and CPU time is what
   `run-step` records and `DEC-64` judges: a step that runs at its estimate alone would be recorded at about `1.35`
   beside such a backfill, over the `1.20` line, and one already `11%` over its estimate would pass `1.50` and stop
   the build (*derived*: `1.50 / 1.355 = 1.107`).
4. **Other cores cost little** (`D16`: `1.028x`, `1.015x` against the same driver's unloaded runs): on this host the
   shared last-level cache and memory bandwidth do not slow this workload by more than the target.
5. Limits: one workload (pyhmmer's `hmmsearch`, vector-bound; MMseqs2, pyrodigal and DuckDB steps may suffer more or
   less from a shared core); one host (Xeon E7-4850 v3, four sockets) where OCI's is two sockets of Xeon Gold 8354H;
   the CPUs pinned, which is the worst case for placement, though a backfill that fills every hardware thread of an
   OCI host puts every build thread in `W16`'s or `T16`'s position. The account's other work ran beside (§1.1), the
   same for every condition; `A16`'s spread is `72.8`–`76.1 s`.

**Conclusion:** within `5%` only when the step and the backfill share no core. A weight, the idle class, or a quota
alone does not reach it.

## 2. Yielding (card point 1): a gate by whole cores, and run-step's exclusion of one slice

### 2.1 The slice

One slice per host, named in the profile (new optional key `backfill_slice`, e.g. `biobox-backfill.slice`; absent:
no backfill, and everything below is off). Properties, set by the backfill driver at its start with
`systemctl --user set-property --runtime <slice> ...`:

- `CPUWeight=idle`: when the gate (below) has not yet closed, any build thread preempts a backfill thread at once.
- `MemoryMax=<backfill_mem_max>` (new profile key) and `MemorySwapMax=0`; every backfill unit also gets
  `OOMScoreAdjust=1000`, so a host-wide shortage kills backfill work first. Size: a Pfam scan shard at `4` threads
  peaked at `0.51`–`1.09 GiB` (`peak_rss_bytes` of `C5`'s `39` shard run records, `child_maxrss`, *measured*,
  `wilkcomp02`, `/tmp/if2453/r10/root/runs/stage=C5/domains-pfam-38.2.shard-*.json`), so `18` shards of `4` threads
  need about `20 GiB` (*derived*: `18 x 1.09`); `39.0`'s larger HMM file is streamed (`domains.iter_hmms`), so per-shard memory
  should not grow much (*estimate*). Proposed `32G` on OCI (*estimate*). OCI's build scope is `460G` of `503 GiB`
  (`profiles/oci_bm_opt3.yaml`; `oracle-compute.md` §1.2): `460 + 32 = 492` leaves about `11 GiB` for the kernel and
  page cache (*derived*), thin, which is why §2.4 also holds the backfill during the clustering prefilter.
- I/O: no user-level means (§1.2). The backfill's I/O is small: a shard of `30.15 M` residues
  (`stage.shard_residues` at `cpu_min_per_process = 300`: `0.8 x 300 x 1e6 / 7.96`, *derived*) reads about `30 MB`
  of sequence for about `230` CPU-minutes of work (*derived*; `C5`'s full shards ran up to `232.8` CPU-min and
  `3,467 s` at `4` threads, the same records, *measured*). Its
  processes run under `ionice -c 3`, honoured where the device's scheduler supports it; on OCI a root drop-in
  `Delegate=cpu io memory pids` for `user@.service` would make `IOWeight` real, if ever needed.

### 2.2 The gate (why not a weight)

§1.4 shows that a weight, even `idle`, does not protect a thread pool that shares CPUs with the backfill, and that
nothing protects a step from a backfill thread on the other hardware thread of its core. So the backfill is sized to
**whole idle cores** and **frozen** when there are none:

- Every `POLL_S` (proposed `2 s`, *estimate*) the controller reads the CPU time of the account's processes outside
  the slice from the cgroup tree (`user@<uid>.service/cpu.stat` `usage_usec` less the slice's own; two reads, no
  `/proc` scan), the build's use `b` in CPUs over the poll.
- `free = cores - ceil(b) - margin` with `cores` the host's physical cores (`36` on `BM.Optimized3.36`) and `margin`
  (proposed `2`, *estimate*). The backfill may run `free` threads (one per free core, never both hardware threads of
  a core): the slice gets `CPUQuota = free x 100%`, and new shards are launched only while the threads of the shards
  in flight plus one more shard fit in `free`.
- When `free` is below one shard's threads, or `b` rose by more than `margin` since the last poll (a wide step
  starting), the controller **freezes** the slice at once (`systemctl --user freeze`); it thaws it when `free` has
  stayed at or above one shard's threads for `HOLD_S` (proposed `30 s`, *estimate*). A frozen shard keeps its memory
  and its place and loses no work; its `run-step` record's `wall_s` grows, its `cpu_min` does not.
- What a build step can lose: the time from its start to the next poll, at most `POLL_S`, during which it may share
  with the backfill (at worst `1.46x` slower while it lasts, `T16`). For a step of `10` minutes that is at most about
  `0.15%` of its wall time (*derived*: `2 s x 0.46 / 600 s`); the release's long steps are hours. What the build
  cannot be protected from by this gate: caches and memory bandwidth shared with backfill threads on other cores
  (`D16`: `1.028x`, §1.3).
- Placement: with `b + free + margin <= cores`, the kernel's idle-core search on wake-up (`select_idle_core`) puts a
  waking build thread on a fully idle core before a backfill core's sibling; that is the expected, not a guaranteed,
  placement. Code card B-86b measures it on OCI (acceptance there); if build threads are found on backfill cores'
  siblings, the controller also re-pins the backfill's threads (`taskset -a -p`) to the cores the build is not on,
  read from `/proc/<pid>/stat` field `processor` of the build's threads.

Throughput this leaves: OCI's `r26.12.1` wave averaged `4.3%` busy (card, *measured*, `samples.jsonl`), about `3` of
`72` threads, so the gate would usually allow about `31` threads (*derived*: `36 - 3 - 2`). At the pod's Pfam `38.2`
rate the card's `~143,000` CPU-minutes for the `called` stages of `r26.12.1` (card, *derived* there) take about `77` h
of such capacity (*derived*: `143,000 / 31 / 60`), less if OCI's cores are faster per CPU-minute than `wilkcomp02`'s
(`oracle-compute.md` §1.2 found `~3.5x` on clustering steps, not measured for pyhmmer) and more with `39.0`
(`53,275` against `30,134` families, `DEC-108`; about `1.8x` if cost follows the family count, an *estimate* R-28
should replace with a measured rate).

### 2.3 run-step leaves exactly one slice out

`runstep.measure_cpu` today sorts the account's processes into `own_here` (this process's cgroup and tree) and
`own_other` (everything else of ours), and `runstep.allowance` subtracts `own_other` rounded to the nearest CPU (card
C-28). That is why a one-thread rehearsal held `GRARE1.inputs` `12` min (`oracle-compute.md` §1.2). Change (card
B-86a):

- `Profile.backfill_slice: str | None = None` (`src/biobox/profile.py`; a slice unit name, checked to end in
  `.slice` and to hold no `/`).
- `measure_cpu(..., backfill_slice=None)` gains a fourth bucket `CpuUse.backfill`: a process of the account whose
  cgroup path (`_cgroup_of`) has a path component equal to `backfill_slice` **directly under the account's own user
  manager** (`/user.slice/user-<uid>.slice/user@<uid>.service/<backfill_slice>/...`). Exactly that path: a slice of
  the same name elsewhere, a nested slice (`biobox-backfill-x.slice`), a unit merely named like it, or any process of
  another user is not excluded. With `backfill_slice` unset the reading is byte-for-byte today's.
- `allowance` subtracts `own_other` only and reports `backfill` in its line ("backfill <x> CPUs (not counted, slice
  <name>)"), so every hold and every launch says what it left out.
- The callers that read the CPU pass the profile's slice: `runstep._threads`, `runstep`'s `__main__`
  (`python -m biobox.runstep --profile`, which `release_train.sh live_allowance` calls), `stage.build_stage` and
  `stage.run_round` (`reading = runstep.read_cpu`), whose `cpu` parameter keeps its test seam.
- Not changed: the cap itself (`launch_cap`), the other-users rule (`OTHERS_BUSY_CPUS`), the build lock patterns of
  `stage_driver.sh` and `release_train.sh` (`build_units`: backfill units are named `biobox-bf-<n>`, which no stage
  pattern `<stage>-[0-9]*` matches), and `r50_watch.py` (`live(prefix)` matches `/<unit prefix>` in the cgroup path,
  which a backfill unit's path never holds).

On `wilkcomp02` the profile leaves `backfill_slice` unset: AGENTS §7.2's cap is a total over everything the account
runs, so a backfill there would have to count, and then it gains nothing (§7).

### 2.4 Whole-host steps

The gate already freezes the backfill when a wide step starts. Memory is the other limit: the `nr50` prefilter
peaked at `153.69 GB` at `245 M` proteins (`oracle-compute.md` §8.1, *measured* on `wilkcomp02`), and `r26.12.2`'s
gate allows it up to about `250 GB`. The controller therefore also holds (freezes, and stops launching) while any
process of the account runs `mmseqs prefilter` or `mmseqs linclust` (read from `/proc/<pid>/cmdline`; the clustering
steps of `oracle-compute.md` §8.3) or while `MemAvailable` is below the backfill's `MemoryMax` plus `16 GiB`
(*estimate*). A frozen backfill keeps its memory (at most its `MemoryMax`); if the PI wants that memory free too, the
controller can stop the in-flight shards instead (`systemctl --user stop`, run-step publishes nothing and the shard is
scanned again later, at most one shard's `~230` CPU-min each, *derived* from §2.1).

## 3. What it may write (card point 2)

### 3.1 The constraint the code imposes

The domain files of a stage for a library already are a partition of their own,
`l1/domains/library=<name>-<version>/stage=<S>/part-<k>.parquet` (`domains._names`), with its ledger
`ledger/stage=<S>/step=domains-<lib>` and its shard records `l1/domain_scan/library=<lib>/stage=<S>/` (the
`domain_scan` artifact, never in a manifest). Card C-19 already lets a library be scanned on a stage after a release
was built: `catalog._owner_key` keys such files by table, stage and library, so a release that lists none of them
ignores them and still verifies. So the files a backfill makes need no new table, and no earlier release changes.

Considered and not proposed: writing the backfill as annotation rounds (`stage.run_round`, card C-38f), which already
enter a release only when its `release_round` names them. Round rows are kept out of family tokens and postings by
`DEC-54 (5)` (`tokens._assert_stage_domain_files`), and a round covers a protein list, not a stage, so a stage would
never reach depth `annotated`; that is not what the card asks.

But nothing may appear in the data root while a stage build or a release train runs:

- `release_train.sh` step 2 takes `before/listing.tsv`, and `train_check.py` fails the train on any new file that does
  not name the release (`stray`, lines `138`–`152`);
- `stage_driver.sh`'s `snapshot` and `stage_check.py` (its item 1: "no file of another stage changed by sha256 and
  none added") fail a stage whose run saw a file of another stage appear, and a changed root listing ends the sharing
  of a wave's verification (`stage_driver.sh` lines `582`–`634`);
- a train reads a stage's domain files twice, in `tokens` and `postings` (`tokens._domain_files`, `libraries_in`,
  directory listings) and again in `catalog.build_manifest` (`rglob`): files published between the two would be
  named by the manifest and missing from the family tokens.

### 3.2 The backfill root

Every backfill step is an ordinary `run-step` whose `--root` is a separate **backfill root** (proposed:
`<profile tmp>/backfill/root`, a new optional profile key `backfill_root` to override), laid out exactly as the data
root, so `run-step`'s publish (intent, `rsync`, rename, run record; AGENTS §3.9), its resume and its recovery work
unchanged. The scan commands are the existing ones, `bio-box stage domains` `plan`, `shard`, `merge` (and `rescan`), with
the data root as `--root` (read only: the stage's `protein_seq` files, other stages' plans and records as copy
sources) and a new option `--side <backfill root>` (card B-86c) where the plan and shard records are looked up beside
`root` and `out`, and where copy sources are also searched (`domains.sources`), after the data root. The domain files
of a stage-library are then exactly a build's (card B-24 and B-47b: byte-identical whatever the shard cut and the
copies), so AGENTS §4.3 holds and a backfilled stage is a copy source for later stages like any other.

Scratch runs of the shards live in `<backfill root>/../scratch` (never the build's scratch, which `r50_watch.py`
measures against `--scratch-max-gb`), and the merge runs as soon as a stage's last shard ends, so a stage-library is
either absent from the backfill root or complete there, with its run record listing every file with sha256.

### 3.3 Admission at the next cut

New command `bio-box backfill admit --root <data root> --side <backfill root> --stages S1,S2,...` (card B-86d). For
each stage of the list and each library with a complete record in the backfill root
(`runs/stage=<S>/domains-<lib>.json`, no `.publishing.json` beside it) and with neither files nor a record of that
step in the data root, it runs one `run-step` on the data root, stage `<S>`, step `domains-<lib>`, whose command
copies into `$BIOBOX_STAGING` the plan, the shard records, the domain files and the ledger, after checking:

- each file's bytes and sha256 against the backfill run records (plan, every shard, merge);
- that the `protein_seq` files the plan names are in the data root with the plan's sizes (a stage's files never
  change, AGENTS §3.10; a cold-tiered stage resolves through `catalog.resolve_stage_file`);
- the plan's `hmm_sha256` against the library's `refdb.yaml` entry.

`run-step` publishes the lot at once and writes the data root's `runs/stage=<S>/domains-<lib>.json`, so
`domains.sources` treats the stage as measured with that library, and `stage.build_stage` passes the step over for
that stage. Nothing is admitted that is not complete and verified.

When: `release_train.sh` runs `admit` (card B-86d) as a new step between step 1b (the pack plan check) and step 2
(the earlier releases' verify and `before/listing.tsv`), on a **first launch only** (a resume keeps its first listing,
so it must never admit), for the stages of the train's plan, and writes what it admitted to `$WORK/admitted.tsv`
(stage, library, files, bytes, the backfill's CPU-minutes). The train holds the host-wide build lock then
(`build_units`), so no stage build runs; the admitted files are in the before listing, in `release_def`'s stages'
files, in the tokens and in the manifest alike. A release that admits backfills is cut only when the train has new
stages anyway, or with `--same-stages`, as `DEC-54 (6)` says of rounds ("no release is cut for rounds alone").
Earlier releases still verify (card C-19), and earlier manifests are untouched.

One check must learn about admission: `stage_check.py` item 5 asserts "Without a library: no domain record" for a
stage built at depth `called`. A check of such a stage run again after an admission (a `check` mode, a resume) would
fail; card B-86d makes it accept a domain record whose step was published by `backfill admit` (its `argv` names the
command) and check that record's files as item 5 checks a build's.

## 4. What it scans (card point 3)

### 4.1 Units and the library

The unit is one stage and one library; the library is the one `DEC-108` names, `pfam-39.0`, with its `refdb.yaml`
entry (R-28). A rescan of a stage already annotated with `38.2` is the same mechanism with the new library: it adds
the partition `library=pfam-39.0` beside `library=pfam-38.2`; nothing is replaced (AGENTS §3.10).

### 4.2 Order

Proposed, for the PI:

1. The stages annotated with `38.2` that the next release will hold, if the PI wants one Pfam version per release
   (§4.3). They are small: `3.5%` of `r26.12.1`'s bases (card: `96.5%` called), about `5.3 Gbp` (*derived*:
   `145.9 / 0.965 - 145.9`), plus the annotated stages of earlier releases that the next release still lists
   (the driver's planner lists them from the latest manifest's `stage_depths`).
2. The stages that hold the worked examples' hits (RNA polymerase, CRISPR-Cas and Tn7), read from the latest
   release's recorded example runs: these are where a `none` or `not scanned` domain state hides most.
3. Then the `called` stages, smallest estimated CPU first (`scan_cpu_min` of the residues the plan leaves after
   copies), so the most stages are complete when the train starts; a stage half done is worth nothing to the release.

The planner records, as `DEC-59 (3)` asks of every selection, which `called` stages it did not reach.

### 4.3 Mixed Pfam versions in one release

`tokens.libraries_in` takes every library with domain files in the release's stages, by name, and the family token's
source is the library's position (`tokens` module docstring). A release with stages at `pfam-38.2` and stages at
`pfam-39.0` gets two tokens for one family (for example `PF00005` under source 1 and under source 2): neighbour
counts, postings and fusions split by version, and a protein on both kinds of stage carries `38.2`'s canonical family.
This happens with `DEC-108 (1)` alone (new stages at `39.0`, earlier ones at `38.2`), backfill or not; the backfill can
remove it by doing §4.2 item 1 first, after which the train can be told `--libraries pfam-39.0` and the release holds
`38.2` files as stage files only. The choice is the PI's with R-28 (§9, item 3).

### 4.4 DEC-49 and DEC-54

`DEC-49 (1)` and `DEC-54` stop unbinned metagenome contigs at depth `called` and annotate around search hits (rounds).
The backfill changes that only in timing: a stage scanned by idle threads becomes `annotated pfam-39.0` in the release
after its admission (`catalog.stage_depths`), its rounds' rows are unaffected (`round_domains` are never read for
tokens, `DEC-54 (5)`), and `domain_state` turns from `not scanned` to `measured`/`none` for its proteins. The decision
row should say so in words, since DEC-49 names unbinned contigs as stopping at `called`. The filtered CRISPR producer
(`crispr-<...>-pfam-<ver>`, card E-15) runs only inside a stage build; a backfilled stage does not get it (a follow-up
if the PI wants it).

## 5. Order and stops (card point 4)

- Freeze, not run, during wide steps and the clustering prefilter (§2.2, §2.4).
- `STOP`: the driver checks `<data root>/STOP` and `<backfill root>/STOP` before every launch and every poll; on
  either it launches nothing, thaws (so in-flight `run-step`s can see it), and exits when they end. `run-step` itself
  checks the backfill root's `STOP` (its own root) before and after each shard.
- Before the instance is terminated: the OCI pipeline's relay step (`oracle-compute.md` §1.2, `RELAY_READY`) first
  writes `<backfill root>/STOP` and waits for the backfill unit to exit; the host is idle by then, so in-flight shards
  end in at most one shard's wall time (at most `3,467 s` at `4` threads in `C5`'s shard records, *measured*,
  §2.1). The backfill root (small: records and merged domain files) is relayed to `tower` with the release tars. A shard's scratch run is
  lost with the host; its published record stays, and on the next host `domains.rescan_shard` (card C-12) scans it
  again into scratch and must reproduce its sha256 before the merge.
- Resume: from its own records. `run-step` passes over every step whose record exists (card C-02); the driver's queue
  is recomputed from the backfill root and the data root at each start.

## 6. Accounting (card point 5)

- Every backfill step is a `run-step` with its run record (`cpu_min`, `wall_s`, `threads`, `peak_rss_bytes`) and the
  merge writes the scan's ledger rows with `pyhmmer`'s and `pyarrow`'s versions (`domains._write`), AGENTS §4.5.
- Its CPU-minutes are its own: they are in the backfill root's records, never in a stage's or a release's run records,
  so `stage_est.py` and `train_est.py` never judge them (`DEC-64` unchanged for the build). The backfill driver judges
  its own shards against `stage.scan_cpu_min` times the library's measured factor (R-28) with `DEC-64`'s bands: a
  shard over `1.50` stops the backfill (never the build), one over `1.20` is recorded. Note §1.3: a thread on the SMT
  sibling of a busy core uses `1.35x` to `1.41x` the CPU for the same work, so backfill threads that the kernel
  places on both hardware threads of a core would trip that band; B-86b measures the backfill's CPU per residue under
  the gate on OCI before the band is set.
- The build's estimates are protected only if no backfill thread shares a core with a build thread (§1.3: `1.35x` to
  `1.41x` the CPU per step); B-86b's OCI acceptance includes a judged build step's `cpu_min` within `5%` of its
  unloaded run.
- The release note: `train_check.py` reports the admitted stage-libraries and their CPU-minutes from
  `$WORK/admitted.tsv` under their own heading, apart from the build's.

## 7. Where it runs (card point 6)

OCI during waves and trains, where the profile sets `backfill_slice` (`profiles/oci_bm_opt3.yaml`), and in the hours
after a train when the instance would otherwise wait for the relay. Not on `wilkcomp02` unless the PI and the pod
owner agree that idle-class work outside the cap is acceptable there: AGENTS §7.2 counts everything the account runs,
and a backfill inside the cap only takes threads the build could have had.

An alternative the PI may prefer to all of §2: scan in windows instead of beside the build. On OCI, between the
train's end and Terminate, and on a host of its own: at `72` threads the `38.2` backlog is about `33` h of the host
(*derived*: `143,000 / 72 / 60`, at the pod's rate, before SMT's gain), about `$90` at `$2.712/h` (*derived*). That
needs §3 (the backfill root and admission) but none of §2.2's controller.

## 8. Risks

1. **Interference the gate cannot remove**: caches and memory bandwidth shared across cores (`D16`: `1.028x` on this
   host, §1.3); on OCI's two-socket `8354H` this must be measured (B-86b acceptance).
2. **SMT co-location** if the kernel places a build thread beside a backfill thread: `1.36x` to `1.46x` slower and
   `1.35x` to `1.41x` the CPU for the step (§1.3), enough to cross `DEC-64`'s `1.20` recording line. Mitigation: one
   thread per free core, and re-pinning if B-86b finds co-location.
3. **Controller lag**: up to `POLL_S` of sharing at each wide step's start (§2.2).
4. **Memory**: build scope plus backfill `MemoryMax` near the host's RAM on OCI (§2.1); held during the prefilter.
5. **Mixed library versions** in a release (§4.3).
6. **Scratch lost with the host** (§5): rescans of in-flight shards' runs, at most the shards in flight.
7. **A guard weakened by mistake**: the exclusion is by one exact cgroup path from the profile (§2.3); its tests must
   show that any other process of the account still counts.
8. **The pod's cap**: a backfill there either counts (no gain) or needs the PI and the pod owner (§7).

## 9. What the PI decides (for the decision row)

1. The mechanism: the gate of §2.2 (with `CPUWeight=idle`, freeze, one thread per free core) instead of the card's
   `CPUWeight=1`, which §1 shows does not meet `5%`; or scanning in windows only (§7).
2. That `run-step` leaves out exactly the profile's `backfill_slice` (§2.3), on OCI only.
3. With R-28: one Pfam version per release (rescan the `38.2` stages first and train with `--libraries pfam-39.0`) or
   releases holding both versions as separate families (§4.3); and `DEC-108 (4)`'s open question, whether annotated
   `38.2` stages are rescanned.
4. That backfilled stages enter a release only at a train's start, by admission, and that no release is cut for
   backfill alone (§3.3).
5. That `DEC-49 (1)`'s "unbinned contigs stopping at called genes" yields to the backfill when it reaches them (§4.4),
   and the order of §4.2.
6. The memory and poll numbers of §2 (`MemoryMax 32G`, `POLL_S 2`, `margin 2`, `HOLD_S 30`), all *estimates*.

## 10. Code cards it implies

Each waits for the decision row; tiers by AGENTS §1.5.

| Card | Tier | Does | Files |
|---|---|---|---|
| B-86a | M | `Profile.backfill_slice`, `backfill_mem_max`, `backfill_root` (optional); `CpuUse.backfill` and the exact-path exclusion in `runstep.measure_cpu`, reported by `allowance`; callers pass the slice (§2.3). Test first: a fake `/proc` with processes in the slice, in a same-named slice elsewhere, in a nested slice and in another unit; the allowance with and without the key | `src/biobox/profile.py`, `src/biobox/runstep.py`, `src/biobox/stage.py` (the `read_cpu` callers only), `profiles/oci_bm_opt3.yaml`, `tests/r1/test_b86a_backfill_slice.py` (new) |
| B-86b | M | The backfill controller: the slice's properties, the poll of `cpu.stat`, `CPUQuota` by free cores, freeze and thaw with hold, the prefilter and memory holds (§2.2, §2.4); dry-run mode that only logs. Acceptance on OCI: a judged build step within `5%` of its unloaded wall time and `cpu_min` beside a saturating backfill, and a placement count of build threads on backfill cores' siblings | `src/biobox/backfill.py` (new: `Controller`), `tests/r1/test_b86b_controller.py` (new, a fake cgroup tree and clock) |
| B-86c | M | Scans into the backfill root: `--side` for the `stage domains` actions `plan`, `shard`, `merge` and `rescan` (`domains.plan`, `scan_shard`, `merge`, `rescan_shard`, `read_plan`, `shard_record`, `sources` look in `side` too), the driver's queue and order (§4.2), shards as `run-step`s on the backfill root in `biobox-bf-<n>` units of the slice, `STOP`, resume, the scan's own rate guard (§6), its own scratch. Test first: a stage scanned through the backfill root gives the byte-identical domain files and ledger of a build's scan, with and without copy sources in either root; a memory test on the 100x synthetic store (AGENTS §4.2) | `src/biobox/l1/domains.py`, `src/biobox/backfill.py`, `src/biobox/cli.py` (`bio-box backfill run` and `status`, `--side`), `tests/r2/test_b86c_backfill_scan.py` (new) |
| B-86d | M | Admission (§3.3): `bio-box backfill admit`, its checks, one `run-step` per stage-library on the data root; `release_train.sh` runs it on a first launch only, between steps 1b and 2, writing `$WORK/admitted.tsv`; `train_check.py` reports it; `stage_check.py` item 5 accepts an admitted record (§3.3). Test first: the train rehearsal over a fixture root with one complete and one incomplete backfill admits only the complete one, the release's tokens and manifest name the same files, earlier releases verify, a resume admits nothing | `src/biobox/backfill.py`, `src/biobox/cli.py`, `scripts/stress/build_stage_pod/release_train.sh`, `scripts/stress/build_stage_pod/train_check.py`, `scripts/stress/build_stage_pod/stage_check.py`, `tests/r1/test_c46_release_train.py` (migrated only as the card says), `tests/r2/test_b86d_admit.py` (new) |
| B-86e | H | With R-28: one Pfam version per release or two (§4.3), and the train's `--libraries` | a decision row; then `scripts/stress/build_stage_pod/release_train.sh` if the train passes `--libraries` |
| B-86f | L | OCI runbook: launching the backfill unit, `STOP` and relay of the backfill root before Terminate (§5) | `oracle-compute.md`, `RUNBOOK.md` |

B-86a and B-86b can land before R-28 is decided (they scan nothing); B-86c and B-86d need R-28's `39.0` entry in
`refdb.yaml` and its fixture checks (`DEC-108 (3)`).
