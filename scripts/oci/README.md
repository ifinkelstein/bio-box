# `scripts/oci/`: headless releases on the OCI instance

Card A-44. These scripts run a release on the OCI bare-metal instance (`oracle-compute.md`) without a person between
steps, and relay its tars to `tower` as they are written. They generalise the `r26.12.1` scripts that lived only on the
instance and in a session's scratchpad (`oci_r26121_pipeline_resume.sh`, `oci_r26121_train_rh_after_wave.sh`,
`tower_relay_r26121_v2.sh`, `oci_metrics.py`, `check_r26121_sums.py`; `oracle-compute.md` §1.2 records how they ran
and what went wrong).

| Script | Runs on | What it does |
|---|---|---|
| `r26122_pipeline.sh` | the instance, as a `systemd --user` unit | the `r26.12.2` chain: starts at `r26.12.1`'s `RELAY_READY`, checks the gates, promotes the templates (card A-29's ownership and promote), checks every input, rehearses the train; then waits for `r26.12.1`'s `RELAYED` and `tower`'s sums, checks `tower_verified`, retires `r26.12.1` (optional), rehearses every conf kind, builds the wave and the train, writes `RELAY_READY` (card A-44d) |
| `tower_relay.sh` | `tower`, detached | `watch`: pulls each stage's tar as it is written (`--bwlimit`), the rest with `3` streams at `RELAY_READY`, checks every sha256, writes `RELAYED`; `attest`: pushes `tower`'s verified sums of an earlier release to the chain |
| `oci_metrics.py` | the instance, started by the chain | a sample of CPU, memory, disk, network and units every `30 s`, and the stages' small records, under the pipeline's directory |
| `backfill_run.sh` | the instance, as the account (card B-86f) | the idle-capacity Pfam `39.0` backfill: checks, then the host controller (`biobox-bf-control`) and the driver in the backfill slice (`biobox-bf-1`); `stop` before Terminate (section "The backfill" below) |
| `oci_pytest_guard.sh` | the instance, from the tree `pod_pytest.sh --host oci` mirrors there | card C-102 (DEC-114): `launch` the test shards as detached units in the backfill slice; `check` refuses (exit `3`) while a build unit runs a step of more than one thread; `poll`/`watch` freeze the shards while one runs and thaw them after; `status` prints each shard's summary line |

## The chain, step by step

Each step writes `<step>.DONE` in `/tmp/if2453/c46/pipeline_r26_12_2/` (`$P`); a relaunch skips finished steps.

Order (card A-44d): `wait` (`RELAY_READY`), `tree`, `split_sums`, `metrics`, `gates`, `ownership`, `promote`, `inputs`,
`train_rh`, `wait_relayed` (+ `tower_verified`), `retire`, `wave`, `train`, `release_tar`, `relay_ready`. Why: only the
`tower_verified` gate and the retire of `r26.12.1` need `r26.12.1`'s relay finished; every step before them needs only
its `RELAY_READY` (its train and release tar done), so they run beside the relay of its release tar (about `1–2 h`,
*estimate*) instead of after it.

1. `wait`: `r26.12.1`'s `RELAY_READY` (`/tmp/if2453/c46/pipeline/RELAY_READY`); its `FAILED`, if any, is logged while
   waiting. A `wait.DONE` written by the earlier rule (`RELAYED` and the sums) stands: `wait_relayed` runs anyway.
2. `tree`: `/tmp/if2453/tree` copied to `$P/tree`. Everything after runs from the copy, and the promoted confs are
   written there; the source tree is never changed.
   `split_sums`: in that copy, each chain template's `SUM=` lines are replaced by its B-82 Part 2 split set's, read by
   stage from the sidecar `planning/measurements/2026-12-08_b82_split_sums.tsv` (`SPLIT_SUMS`; no part count is
   assumed, so a re-split only changes the sidecar), under a comment naming it; the originals are kept in
   `$P/templates_orig/`. The templates in the repository keep the unsplit sets' lines (their staging cards' tests pin
   them). Each split set must be at its template's `INPUTS` path (`/tmp/if2453/s2/inputs/<STAGE>/`): its
   `objects.json` names the parts there. Every later step (gates, ownership, confs, inputs check) uses these lines.
3. `metrics`: `oci_metrics.py` in unit `oci-r26122-metrics` until `$P/RELAYED`.
4. `gates`: `$P/GATES.json`, each gate's value, threshold and pass (table below), every gate but `tower_verified`
   (recorded as `pending`; card A-44d). One failed gate writes `FAILED`.
5. `ownership`: card A-29's `compute` (`a29_r26_11_5_chain.py`) in the image, with every stage of `r26.12.1`'s manifest
   as an owner and the `23` stages as the chain, reading each stage's `genomes.json`, `objects.json` and objects at its
   `INPUTS` path (no `/stor` path is needed). Read only; the report in `$P/promote/ownership.json`.
6. `promote`: the report must have no problem, no `EXPECT` discrepancy (a template line that differs from the counts
   found, or an owner without a line), and measured new bases within `20%` of `R26122_NEW_GBP`, from which the gates
   projected; then card A-29's `promote` writes each conf (`AFTER=` of the chain, the template's lines, the added
   `EXPECT` lines) and a note with the ownership table into `$P/tree`, with copies in `$P/promoted/` to commit to the
   repository afterwards.
7. `inputs`: every `SUM=` file of every promoted conf at its `INPUTS` path, read only, as `check_r26121_sums.py` did; a
   failure names the stage and says where else a file of that name matches (`SAG1`'s stop of `2026-12-09`).
8. `train_rh`: `release_train.sh rehearse`, alone on the host (beside a wave it is refused, `2026-12-08`).
9. `wait_relayed` (card A-44d): `r26.12.1`'s `RELAYED` and `tower`'s verified sums of `r26.12.1` at
   `$P/tower/SHA256SUMS.r26_12_1`, pushed by `tower_relay.sh attest` (below), looked for every `POLL_S`, at most
   `WAIT_PREV_S`; then the `tower_verified` gate, added to `GATES.json` beside the others (`pass` over all of them). A
   failed gate, or no `RELAYED` or sums in time, writes `FAILED`.
10. `retire` (card A-44c; only with `RETIRE_PREV=1`, default `0`, the PI's choice under DEC-98 (1)): `bio-box release
   retire --keep-latest 0` of `r26.12.1` in the image, exactly as the `r26.12.1` pipeline's `retire` step retired
   `r26.11.4` (`oracle-compute.md` §1.2): `--tar` the local `added_r26_12_1.tar` of `r26.12.1`'s `relay.sha256`,
   `--copy tower:/mnt/user/research-bulk/bio-box/root_backups/added_r26_12_1.tar`, both with the sha256 `tower`
   verified (they must agree), no `--profile`; only when `GATES.json`'s `tower_verified` gate passed. Output in
   `$P/retire.log`; a non-zero exit, or no `archived/release=r26.12.1.json` after, writes `FAILED`; then `bio-box
   releases` into `$P/releases_after_retire.txt`. Without it `r26.12.1` stays live, so every stage's `after` verifies
   it in full (B-85 spares only retired releases) and its release files stay on `/tmp`.
11. `wave`: `stage_wave.sh --rehearse-kinds` (card B-85): one full rehearsal per conf kind before the first stage, then
   the chain's stages, `T=72 CPUS=8 SCAN_JOBS=8 Q=72 MEM=460G SCRATCH_MAX_GB=1500`. Without B-85 in the tree the chain
   stops (`REQUIRE_REHEARSE_KINDS=0` lets each kind rehearse at its first stage instead). `RESUME_AT=<stage>
   FROM_MODE=<mode>` resumes a stopped wave.
12. `train`: `release_train.sh run --release r26.12.2`.
13. `release_tar`: `added_r26_12_2.tar` from the train's `root_added.tsv`; never over an existing file.
14. `relay_ready`: every tar's sha256 against its record, then `RELAY_READY`.

Stops: any failure writes `$P/FAILED` (time, step, reason) and exits; nothing is retried, no guard stop is lifted, and
the script never moves or removes `FAILED` (a person reads it and moves it aside, then relaunches). `oci_root/STOP`
stops the chain before the next step, or the wave at its next stage, with `$P/STOPPED` and no `FAILED`.

## Gates

The thresholds are variables at the top of `r26122_pipeline.sh`, with card A-44's proposals (DEC-111 approves them, the
spend cap being the credit left; the script's comments still say "proposed", pinned by an A-44 test); and the chain refuses to start without `GATES_APPROVED` (who approved them, when).

| Gate | Value | Threshold (proposed) | From |
|---|---|---|---|
| `train_done` | the first word of `train_r26_12_1/DONE` | `r26.12.1` | the train |
| `train_check` | `check/summary.json` `failed` | `[]` | `train_check.py` |
| `examples` | examples in `examples/summary.tsv`, rows `FAIL`, rows `missing` | `>= 2`, `0`, `0` | `release_examples.sh` |
| `no_guard_stop` | guard stop lines in the `24` stages' and the train's `driver.log` | `0` | DEC-64 |
| `tower_verified` | `relay.sha256` lines in `tower`'s `SHA256SUMS.r26_12_1` (step `wait_relayed`, card A-44d) | all | `tower_relay.sh attest` |
| `nr50_peak` | largest `peak_rss_bytes` of `r26.12.1`'s `cluster.nr50.*.prefilter*` records x (`r26.12.1` + `r26.12.2` new Gbp) / `r26.12.1` Gbp | `<= 430 GB` | run records |
| `disk` | the projected total use of `/tmp`: used now (`statvfs`) + the root's additions (`r26.12.1`'s stage tars x new-Gbp ratio + its release tar x total ratio) + one more copy of them as tars (`stage_tars`, and `release_tar`: `r26.12.2`'s own `added_r26_12_2.tar`) + the train's scratch peak x total ratio + the split inputs not yet on `/tmp`. With `TAR_DIR` or `TRAIN_TMP` on another filesystem, the same terms by filesystem | `<= 3.0 TB` for `/tmp`; `GATE_VOL_MAX_FRAC` (`0.85`) of its size for any other | backup records, guard records (cards A-44b, A-44c, C-106) |
| `cost` | (the wave's hours by stage: the sum over the chain's stages of `a + b` x its new Gbp, fitted per conf kind on the stages started after `SWAP_AFTER` + train hours x total ratio + one rehearsal and one full before per conf kind) x `$2.712/h` x `1.3` | `<=` the spend cap: `GATE_SPEND_MAX_USD` if given, else the credit left (`CREDIT_USD` less (now - `INSTANCE_START`) x price) | `r26.12.1`'s `wave.log`, markers and confs, its ownership record (DEC-111, cards A-44b, A-44c) |
| `inputs` | `SUM=` files of the `23` templates (with the split sets' lines) matching at `INPUTS` | all | B-82 Part 2's split sets |

`GATES.json` records every term of the `disk` sum and of the `cost` projection (the stages used and their wall hours
and new Gbp, which source the new Gbp came from, the rule), how the spend cap was got, and `r26.12.1`'s CPU-hours from the
metrics. Cost basis: each stage's time runs from its start line in the wave log to the next start or `STOPPED` line (the
last to `wave.DONE`), so the tree-swap idle, the `SAG1` stop and the stages built before B-83 and B-84 are left out;
after a `STOPPED` line the wave's next start line (`start (pid N): stages SAG1 ...`) starts the resumed stage's time
(card A-44c); a stage's new Gbp is the ownership record's `new_bases` when it has them, else its
`new_contigs / total_contigs` share of the conf's `INPUTS` bytes scaled to the release's new Gbp (*derived*).

By stage (card A-44c): `r26.12.1`'s post-swap stages cost `0.5–1.3 h` each whatever their size (*measured*,
2026-12-09, card A-44c), so hours per new Gbp (card A-44b) x `683` Gbp projected about `147 h` and `$519` with the
margin (*derived*, card A-44c) against about `$180` of credit left (*derived*, card A-44c). The gate now fits `wall_h = a + b x new Gbp` by least squares, per conf kind (the
`kind=` facts by which `stage_driver.sh` shares a rehearsal: depth, least contig length, gene-call mode, library,
CRISPR; from each stage's conf in the tree) and over all post-swap stages whose conf was read. A chain stage takes its
kind's fit when it has at least `3` stages, `a >= 0` and `b >= 0`, else the fit over all; the projection is the sum of
`a + b` x new Gbp over the `23` stages. A chain stage's new Gbp is the ownership step's `new_bases` when that step has
run, else its share of `R26122_NEW_GBP` by the bytes of its template's `SUM=` files at `INPUTS` (*derived*, labelled in
`GATES.json`). When no fit can be used (`wave_model: per_gbp`, for example no conf of `r26.12.1`'s stages in the tree),
the per-Gbp projection stands. No speed-up of `r26.12.2`'s settings is credited. `GATES.json` records each fit (stages,
`a`, `b`, residuals), each chain stage's kind, fit, new Gbp and hours, and both projections. Parameters (defaults
labelled in the script):
`SWAP_AFTER`, `CREDIT_USD`, `INSTANCE_START`, `R26121_WAVE_LOG`, `R26121_OWNERSHIP`, `R26121_REHEARSE_MIN`,
`R26121_BEFORE_MIN`; `GATE_NOW` and `GATE_TMP_USED_B` fix "now" and "used now" for tests.

## Launch

On the instance (`ubuntu@<OCI_IP>`), any time before `r26.12.1`'s `RELAY_READY` (card A-44d), once the PI has approved
the thresholds
and `/tmp/if2453/tree_r26122` holds the tree for `r26.12.2` (B-82 Part 2's templates, B-85, cards A-44b and A-44c).
The `r26.12.1` pipeline still runs from `/tmp/if2453/tree`, so the chain takes its own (`TREE_SRC`, card A-44c);
`RETIRE_PREV=1` only on the PI's word (DEC-98 (1)):

    systemd-run --user --unit=oci-r26122-chain --collect \
      -E GATES_APPROVED='PI <date>' -E TREE_SRC=/tmp/if2453/tree_r26122 \
      `# GATE_SPEND_MAX_USD unset: the credit left (DEC-111); add -E RETIRE_PREV=1 to retire r26.12.1` \
      -p StandardOutput=append:/tmp/if2453/c46/r26122_chain.log -p StandardError=append:/tmp/if2453/c46/r26122_chain.log \
      bash /tmp/if2453/tree_r26122/scripts/oci/r26122_pipeline.sh

On `tower`, once `r26.12.1`'s relay has written `RELAYED` (the attest refuses before), then the relay of `r26.12.2`
(it may start at once; it pulls each stage's tar as the wave writes it):

    bash tower_relay.sh attest 150.136.44.182 r26.12.1 /tmp/if2453/c46/pipeline /tmp/if2453/c46/pipeline_r26_12_2
    setsid nohup bash tower_relay.sh watch 150.136.44.182 r26.12.2 /tmp/if2453/c46/pipeline_r26_12_2 \
      /tmp/if2453/c46/train_r26_12_2 O4 GV2 HROM1 JGIUG1 ARC2 GHM1 SEGC1A SEGC1B PROMGE1 BBSAG1 LR3A LR3B \
      LR4WWA LR4WWB LR4WWC HOLOB1A HOLOB1B SYMPLNT1A SYMPLNT1B EXT2A EXT2B EXT2C PHG2 > /root/tower_relay_r26_12_2.log 2>&1 &

State: `ssh ubuntu@<OCI_IP> cat /tmp/if2453/c46/pipeline_r26_12_2/state` (`FAILED` or `STOPPED` beside it on a stop).

Not automatic: terminating the instance (no OCI credentials on the instance or `tower`), the announcement, the
worked-example records and the promoted confs in the repository.

## The backfill (card B-86f)

`backfill_run.sh` scans built stages of `/tmp/if2453/oci_root` with Pfam `39.0` into the backfill root (the profile's
`backfill_root`, `/tmp/if2453/bio-box/backfill/root`) on the cores the build leaves idle (DEC-109 (2), (4); design note
`planning/design/B-86_idle_backfill.md` §2, §5). Nothing it writes enters a release until a train admits it (card
B-86d), and the admission holds `39.0` while any annotated stage of the train's plan lacks a complete `39.0` scan
(DEC-109 (3)), so `r26.12.2` stays on `38.2` (DEC-119 (6)).

What `start` does, in order (each check refuses with exit `2`, or `75` on a `STOP` file, before anything starts):

1. In the image: the profile names `backfill_slice` and `backfill_mem_max`; the HMM file
   (`/tmp/if2453/runtime/pfam_39_0/Pfam-A.hmm.gz` by default) has the bytes, sha256 and model count of `refdb.yaml`'s
   `pfam 39.0` entry and reads as `bio-box backfill run` reads it (`domains.iter_hmms`, every model).
2. No `<root>/STOP`, no `<side>/STOP`.
3. No unit `oci-r26121-pipeline` or `c46-train-*` active: `r26.12.1`'s train tree counts the slice (DEC-120 (1)).
   `r26.12.2`'s train shares the prefix, so start the backfill before it or after it.
4. No unit other than `biobox-bf-*` in `biobox_backfill.slice` (its cgroup directory): the DEC-120 staging units run
   in the same slice, and the controller caps (`MemoryMax`), throttles (`CPUQuota`) and freezes the whole slice. Start
   the backfill once they have ended, and start no staging unit in the slice while it runs.
5. `biobox-bf-1` not active.
6. The controller, `python3 -I <tree>/src/biobox/backfill_gate.py control --slice biobox_backfill.slice --mem-max 32G
   --root /tmp/if2453/oci_root --side /tmp/if2453/bio-box/backfill/root --shard-threads 4 --jsonl <logs>/control.jsonl`,
   on the host in unit `biobox-bf-control` (outside the slice); a controller already active is kept.
7. Once that unit is active and still active `SETTLE_S` later, checks 2 to 5 again, then the driver in unit
   `biobox-bf-1` of the slice (`MemoryMax=32G`, `MemorySwapMax=0`, `OOMScoreAdjust=1000`, `Nice=19`, I/O class idle):
   `bio-box backfill run --profile <tree>/profiles/oci_bm_opt3.yaml --root /tmp/if2453/oci_root --side
   /tmp/if2453/bio-box/backfill/root --library pfam 39.0 <HMM> gathering --rate-factor 1.574 --cpus 4 --jobs 8` in the
   image. The order of stages is the driver's own queue (DEC-109 (2): stages annotated with `38.2` first, then
   `FIRST`, then the `called` stages, smallest first); `STAGES=S1,S2` narrows it.

It calls `systemctl` only to read (`is-active`, `list-units`) and starts only those two units: the chain's
(`oci-r26122-*`), `r26.12.1`'s (`oci-r26121-*`), the trains' (`c46-*`) and the stages' units are never stopped,
frozen or changed. Logs: `/tmp/if2453/bio-box/backfill/logs/` (`launch.log`, `control.log`, `control.jsonl`,
`driver.log`); the rate log `rate.jsonl` beside the root.

Settings (environment): `TREE` (default: the tree holding the script), `PROFILE`, `IMAGE`, `ROOT`, `HMM`, `REFDB`,
`RATE_FACTOR` (`1.574`: `stage.SCAN_RATE_FACTOR`, *measured*, R-28; explicit until R-30 makes it the default), `CPUS`
(`4`), `JOBS` (`8`: *estimate*, `36` physical cores less the controller's margin `2` less about `2` cores the wave
keeps busy on average, `4.3%` of `72` threads at `r26.12.1`, *measured*, divided by `4` threads; the controller's
`CPUQuota` bounds the slice in any case), `STAGES`, `FIRST`.

Launch, on the instance, from a tree holding B-86b to B-86g and R-29 (one copy for the backfill, so the chain's tree
copies are untouched):

    bash /tmp/if2453/tree_backfill/scripts/oci/backfill_run.sh check
    bash /tmp/if2453/tree_backfill/scripts/oci/backfill_run.sh start
    bash /tmp/if2453/tree_backfill/scripts/oci/backfill_run.sh status

Before Terminate (design §5): `backfill_run.sh stop` writes `<side>/STOP` and waits (at most `STOP_WAIT_S`, `7200 s`,
*estimate*: about two of `C5`'s longest shard, `3,467 s`, *measured*) until both units have ended: the driver launches
nothing more, running shards finish (run-step checks `<side>/STOP` before it publishes), and the controller exits by
itself (`75`) once the slice is empty. It stops no unit. Then the backfill root and its records go to `tower` (the
shards' scratch is not needed: a recorded shard whose run is lost is scanned again on the next host, card C-12):

    mkdir -p /tmp/if2453/backfill_relay
    tar -C /tmp/if2453/bio-box/backfill -cf /tmp/if2453/backfill_relay/backfill_pfam_39_0.tar root rate.jsonl logs
    sha256sum /tmp/if2453/backfill_relay/backfill_pfam_39_0.tar > /tmp/if2453/backfill_relay/backfill_pfam_39_0.tar.sha256

and on `tower`, `rsync` of `/tmp/if2453/backfill_relay/` into `bio-box/backfill_relay/`, then `sha256sum -c` there
before Terminate. Remove `<side>/STOP` by hand before the next `start`; admission is not affected by it (it obeys only
the data root's `STOP`).

Tests: `tests/r1/test_b86f_backfill_runbook.py` (stubbed `systemctl`, `systemd-run` and `singularity`, a fake cgroup
tree).
## Tests on the instance (card C-102)

While the instance is up, `OCI_HOST=ubuntu@<OCI_IP> sh scripts/pod_pytest.sh <ID> --host oci` runs the suite there
instead of on the pod (DEC-114): the tree goes to `/tmp/if2453/ci/<ID>`, `oci_pytest_guard.sh launch` starts the shards
in one unit (`biobox-pytest-<ID>`, in `biobox_backfill.slice`, `CPUWeight=idle`, `MemoryMax` the profile's
`backfill_mem_max` for all shards together; the slice, which other work shares, is left as it is) and a watcher unit (`biobox-pytest-<ID>-guard`) that freezes them while a build step of more than
one thread runs; `pod_pytest.sh --host oci --wait <ID>` (or `--status <ID>`) prints each shard's summary line from
`/tmp/if2453/ci-tmp/<ID>-<k>/out.log`. It refuses (exit `3`) beside a wide build step and (exit `4`) unless the test
image's sha256 is the recorded one. Build units: the stage and train units (`<stage>-<n>`, `<stage>-rh-<n>`, `c46-*`)
and this directory's pipelines and chains (`oci-*-pipeline`, `oci-*-chain`, `oci-*-train*`); a step's width is
`BIOBOX_THREADS`, or `--threads`/`--cpus`/`--cpu`/`--workers`/`--jobs` in an argv other than `build-stage`'s. The
image (on the instance since 2026-12-11), its sha256 and how to run a suite: `oracle-compute.md` §9.
`tests/r1/test_c102_pytest_hosts.py` tests both sides against stub `ssh`, `systemctl`, `systemd-run` and a fake
`/proc`.

## Dry run and tests

`DRY_RUN=1` writes every build and remote command to a log instead of running it (`$P/dryrun.log`; for the relay
`RELAY_WORK/dryrun.log`, with the instance's answers read from `DRY_REMOTE`); every check reads the files as they are.
A dry run refuses the instance's `/tmp/if2453` and `tower`'s data directory. `tests/r1/test_a44_oci_pipeline_scripts.py`
runs both on fixture state directories through each gate's pass and fail path and each stop, and `bash -n` on both.
