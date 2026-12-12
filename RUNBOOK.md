# Runbook: bio-box on the pod

Commands only. Each command in a `bash` block below was run on the pod on 2026-11-10; Appendix A
lists the last line each one printed. The rules behind the limits are in `AGENTS.md` section 7. If
a step here and a rule there disagree, the rule wins: stop and tell the PI.

Where a command runs:

- Everything runs on the pod host, in `bash`, except section 8 (`scripts/pod_pytest.sh`), which
  runs on the laptop and reaches the pod by `ssh`.
- `bio-box ...` inside the image is the function defined in section 0. A long job is started with
  `scripts/pod_run.sh`, which opens the memory-capped systemd unit on the host and runs
  `python -m biobox.cli ...` inside the image.
- Values like `S0`, `S1`, `rC6.1`, `rC6.2`, `c06-build` and `w13-search` are the fixture names used
  when the commands were tested. Replace them with your own stage, release and unit names.

The commands were tested on a small fixture build in a scratch data root with a scratch copy of
the host profile (sections 1 to 6 and 8 in `/tmp/if2453/c06`, card C-06; section 7 and the search
part of section 9 in `/tmp/if2453/w13`, card W-13). Where the real profile differs, the text says so. The real profile is
`profiles/wilkcomp02.yaml`; section 10 copies its values.

## 0. Set up the shell

Paste this once per shell. Lines marked `real:` give the value for a real build.

```bash
export TREE=/tmp/if2453/ci/C-06                      # real: the checkout that `git push pod` updated
export IMAGE="$HOME/bio-box/images/bio-box_faec1f4.sif"
export DIGEST=sha256:d67300aa1321b571fa8da79e74dfccdd87a8dca2e56518f324902efa6b9f098a
export PYTHONPATH_POD="$TREE/src"                    # the tree is newer than the image: its source is bound in (section 11)
export PROFILE=/tmp/if2453/c06/profile.yaml          # real: "$TREE/profiles/wilkcomp02.yaml"
export MEM=8G                                        # real: 750G (the profile's mem_scope)
export WORK=/tmp/if2453/c06                          # your scratch directory for inputs and outputs
export BBTMP=/tmp/if2453/c06/tmp                     # the profile's tmp (real: /tmp/if2453/bio-box)
export ROOT=/tmp/if2453/c06/root                     # the data root you build into
export DURABLE=/tmp/if2453/w28/one/bulk              # the profile's bulk (real: /stor/scratch/Wilke/if2453/all-the-data; card W-33)
SCOPE=(systemd-run --user --scope --quiet -p MemoryMax="$MEM" -p MemorySwapMax=0 ionice -c 3 nice -n 19)
SING=(singularity exec --cleanenv --env PYTHONPATH="$PYTHONPATH_POD" --env OMP_NUM_THREADS=2 --bind /tmp/if2453 --bind /sys/fs/cgroup:/sys/fs/cgroup:ro)
bio-box() { "${SCOPE[@]}" "${SING[@]}" "$IMAGE" python -m biobox.cli "$@"; }
biopy() { "${SCOPE[@]}" "${SING[@]}" "$IMAGE" python "$@"; }
```

`bio-box` and `biopy` run a short command in its own capped scope at idle I/O priority (`ionice -c 3`) and nice 19 (AGENTS 7.2). Do not
use them for a long job: use `scripts/pod_run.sh` (sections 2 and 7).

The image (card C-32). `bio-box_faec1f4.sif` is the runtime image built from `main` at `faec1f4`,
pulled by digest from `ghcr.io/ifinkelstein/bio-box@sha256:029aab5d8e6e5b28721a5454ee5f3a45031373ab818766f4dfc303e1e934deb4`
(Actions run 43523543525). `DIGEST` is the sha256 of the `.sif` file, which is what `pod_run.sh --digest`
compares (measured with `sha256sum` on the pod, 2026-11-13). Its test image, `bio-box-test_faec1f4.sif`,
runs the test suite (section 8). The image holds the locked Python environment (`uv.lock`: numpy,
matplotlib, zombi2 and the rest), MMseqs2 18.8cc5c, HMMER 3.4, Infernal 1.1.5, samtools 1.25, skani
0.4.0 and MinCED 0.4.2 (with OpenJDK 25.0.2, which MinCED runs on). Every tool and Python package other
than MinCED and its Java has the version it had in the image of `64f1bf0` (measured, card C-32,
`planning/measurements/2026-11-13_image_faec1f4.md`). Only the tree's `src` goes on the path: a
dependency directory put before it would shadow the locked packages. Both `.sif` files are in
`$HOME/bio-box/images/` and in `/tmp/if2453/images/`.

Before card C-32 the default was `bio-box_64f1bf0.sif` (card C-29; `DIGEST`
`sha256:cb7353f85316981be5268c2212100322b5fbf1086c32b07e2f9b47802b6afba3`), which has no MinCED. Until
card C-29 the pod ran everything in the test image `bio-box-test_74b3e05.sif` (built 2026-10-30;
sha256 `c30be58557d756095346308c58cc3098af4bbe66404f67ab87be3f64f147c898`), which has no numpy: the
dependency directory `/tmp/if2453/pilot_s1/pydeps` supplied numpy 2.5.4, the version `uv.lock` pins.
The 50 Gbp build (unit `r50-driver`) runs in that image until it is done: a release must not mix image
digests in its run records, so do not change its driver, its tree or its image while it runs (cards
C-29 and C-32 left it as it was). The next build takes the image of `faec1f4` in its driver
(`scripts/stress/build_stage_pod/r50_driver.sh` or its copy): set `IMAGE` and `DIGEST` to the two
values above, and `PYPATH` to `$TREE/src` alone, with no `pydeps` directory after it.

## 1. Before you start

1. Look for a `STOP` file. If this prints a path, do not start anything.

```bash
ls -d "$ROOT/STOP"
```

`No such file or directory` is the good answer.

2. Look for other compute. The night cap holds only while no other user computes (AGENTS 7.2).
`run-step` and `build-stage` check this by themselves (card C-28): other users' processes using more
than half a core together over 5 seconds mean the day cap at night. The load average does not tell:
our own build holds it near 42. This prints what they read now, and the threads a 4-thread launch
would get (read-only; it starts nothing):

```bash
biopy -m biobox.runstep --profile "$PROFILE" --threads 4
uptime
top -b -n 1 -o %CPU -w 120 > "$WORK/top.txt"
head -n 15 "$WORK/top.txt"
systemctl --user list-units --type=service --type=scope --no-pager
```

The first command prints a number (the allowance) and one line: the cap and why, other users' CPU,
system accounts' CPU (root and uids up to 999: daemons such as the virus scanner, never counted),
ours elsewhere (subtracted from the cap) and ours in this unit, over the 5 s window, and the load
average beside them. The unit list shows the units of this account. Other agents and the PI use the
same account, so a unit you did not start is not yours. Processes of other users are in `top`.

3. Check free space where the work goes.

```bash
df -h /tmp
```

4. Record the host and image. The `cgroup` block must show your cap (`8 GiB` here, `200 GiB` for
the real profile). `paths` shows the profile's `tmp`, `durable` and `bulk`; `missing` is normal
before the first build.

```bash
biopy -m biobox.doctor --profile "$PROFILE"
```

The card calls this `bio-box doctor`. There is no such subcommand; the command is the module
`biobox.doctor`.

## 2. Build a stage and a release with one command

`build-stage` runs inputs, ingest, gene calling, IGRs, tapes, one domain scan per `--library`,
clustering, tokens, postings, `contig_dim`, manifest and catalog. Each step is a `run-step`. The
two input files are JSON lists: `--genomes` (fields of `GenomeInput`, contig uids as hex) and
`--objects` (fields of `SourceObject`). `--library` takes a name, a version, an HMM file and a
cutoff, and repeats. `--depth` (`stored`, `called` or `annotated`; card C-38a, DEC-54) chooses how far
the stage is built: `stored` runs `inputs` and `ingest` only (refused with `--library`, `--ncrna-cm`,
`--crispr` or `--release`: a `stored` stage has no tapes and cannot enter a release); `called` adds
gene calling, optional default `--crispr`, IGRs and tapes (refused with `--library` or `--ncrna-cm`);
`annotated` adds the `--library` domain scans, optional `--ncrna-cm`, and the filtered CRISPR step when
`--crispr` and Pfam are given (refused without `--library`). When `--depth` is omitted it defaults to
`annotated` if a `--library` is given, else `called`. Omit `--release` to build the stage alone without
running the release steps; a stage built `--depth called` and later resumed with `--depth annotated
--library ...` produces the same files byte for byte as one built `annotated` at once. `--min-contig-len L`
(also on `bio-box stage ingest` and `make_inputs.py`; card C-38d, DEC-54) drops FASTA records shorter than `L`
bases at ingest before the held-contig check, refuses a `genome_input` that disagrees with `L` before anything
is written, and records the dropped records and bases under `below:<L>` with `n_bases_in` and `n_bases_rejected`
in the ingest ledger (omitted by default, leaving both base columns null). Appendix B makes
fixture inputs.

Launch it once, detached. Use a new unit name for every launch.

```bash
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --bind /tmp/if2453 --env PYTHONPATH="$PYTHONPATH_POD" c06-build build-stage --profile "$PROFILE" --root "$ROOT" --stage S0 --release rC6.1 --stages S0 --genomes "$WORK/inputs/genomes-S0.json" --objects "$WORK/inputs/objects-S0.json" --library test 1 "$WORK/inputs/lib.hmm" gathering
```

It returns at once and prints the log path. The memory cap, the thread cap and nice come from the
profile. `--digest` refuses to start if the image is not the one you named. Pass one more `--bind`
for every directory outside `/tmp/if2453` that the build reads.

Where the log is: `$BBTMP/logs/<unit>.log`, the profile's `tmp` plus `logs`.

Watch it while it runs:

```bash
systemctl --user status c06-build --no-pager
tail -n 3 "$BBTMP/logs/c06-build.log"
```

Each step prints one JSON line to the log as it ends. Every `run-step` and `build-stage` line starts
with a timestamp (local time and its UTC offset, for example `2026-11-10T07:21:57-06:00`) and is
written as it happens, so the last line of the log shows where the build is: the step that was last
`published` or `skipped`, or the shard that last ended.

How to tell it finished:

```bash
tail -n 3 "$BBTMP/logs/c06-build.log"
grep "steps done" "$BBTMP/logs/c06-build.log"
ls "$ROOT/runs/stage=S0"
```

- The last line is `pod_run: c06-build exited 0`. The number is the exit code. The line before it,
  `pod_run: c06-build usage MemoryPeak=<bytes> CPUUsageNSec=<ns>` (the two in the order systemd prints
  them; before card W-20 the line was always empty, and a real unit printed `pod_run: w20-usage usage
  MemoryPeak=426106880 CPUUsageNSec=4151944000`, measured on wilkcomp02, 2026-11-11), is what the unit cost (card W-18):
  CPU time in nanoseconds and the peak memory of the whole unit, read from `systemctl --user show` just
  before the unit ends, because `--collect` discards them afterwards. It is absent when systemd keeps no
  accounting for the unit.
- The log has a line ending in `build-stage: stage S0 and release rC6.1: all N steps done`, and a
  `run-step: ... published N files` line for each step that runs a command (the `features` slot is
  empty). `--library` is optional and repeats: N is 12 plus one per `--library` (derived from
  `plan` in `src/biobox/stage.py`, which prints `len(plan)`; measured, wilkcomp02, 2026-11-10: units
  `r10-S1-1` and `r10-P1-1`, which ran without `--library`, printed `all 12 steps done`).
  With one library, as in the commands here, the line is `all 13 steps done` and 12 steps run a command;
  with none it is `all 12 steps done` and 11 run a command. A scan that runs in shards adds plan, shard and
  merge steps, but the count in the line stays the same.
- `systemctl --user status` says `could not be found`: the unit has ended.
- `pod_run: c06-build received SIGTERM` just before the last line: the unit was stopped
  (`systemctl --user stop`, section 3). Relaunch to resume (section 4).
- A log whose last line is not `pod_run: ... exited`: the unit was killed without a chance to
  write it (SIGKILL, or a reboot). Go to section 4.

Exit codes: `0` done. `75` a `STOP` file (section 3). `2` refused before or at a step: read the
`build-stage:` or `run-step:` line in the log. Any other number is the failing step's own code, and
the log names the step. `128` plus a number means a signal was forwarded.

A second identical call starts no step command. Every step prints `skipped: run record and outputs
present`:

```bash
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --bind /tmp/if2453 --env PYTHONPATH="$PYTHONPATH_POD" c06-build-again build-stage --profile "$PROFILE" --root "$ROOT" --stage S0 --release rC6.1 --stages S0 --genomes "$WORK/inputs/genomes-S0.json" --objects "$WORK/inputs/objects-S0.json" --library test 1 "$WORK/inputs/lib.hmm" gathering
```

A second stage and a release over both stages: change `--stage` to `S1`, `--release` to `rC6.2`,
`--stages` to `S0,S1`, and the input files to the second stage's. The first release stays valid.

**Domain scans in shards.** A scan estimated above 80% of the profile's `cpu_min_per_process` runs
as a plan step, one step per shard and a merge step. The plan cuts the stage's proteins into shards
estimated at 80% of the budget at most; it depends only on the inputs and the budget. Several
shards run at once, each its own `run-step`:

- `--scan-cpus C`: threads per shard. Default 4.
- `--scan-jobs J`: shards at once. Default: the allowance when `build-stage` starts, divided by C,
  rounded down.
- The cap is the thread count `run-step` allows one process: 40 by day; 56 at night and at weekends (DEC-101),
  only while no other user computes (card C-28: other users' processes, not root's or a system
  account's, use more than half a core together over a 5 s window; a reading that fails gives 40).
- J × C above the cap when `build-stage` starts is refused before any step (exit 2). The
  message names J, C and the cap (`run-step allows`).
- The allowance of a launch is the cap less what ours elsewhere use now: every process of this
  account outside the build's own unit and process tree (a test suite, another agent's build, a
  search), to the nearest CPU. The build's own shards are not subtracted; `build-stage` counts them.
- The allowance is read again before each step and before each shard launch. A build started at
  night keeps to 40 threads once the day window opens: new launches start only while the shards in
  flight fit the allowance, so fewer run at once, and a launch at night whose budget could still run
  when the day window opens (300 CPU-minutes over C threads: 75 minutes for C = 4, so from 06:45 on a
  weekday, derived) already counts against 40. If one shard's C is above the allowance, the launch waits (the
  log says `holding it`) and starts when the hour, other users or ours elsewhere allow. The same
  holds for a step whose `--threads` is above the allowance, the default `--threads` (the smaller
  cap) included: it waits while ours elsewhere leave less than it.
- `build-stage` writes the allowance and the readings behind it in one line at its start and again
  whenever it changes; every `run-step` writes one such line before its command (`S0.genecall:
  allowance ...`). `run-step` refuses only `--threads` above the cap; above the allowance it runs
  and says so, since a fixed-size job of ours is not squeezed out (`build-stage` waits instead).
- The output is the same, byte for byte, for any J and C, and whenever the allowance changes.

The unit's CPU quota is `pod_run.sh --threads`, which defaults to the profile's night cap
(`max_threads_night`, 56), the most any hour allows. It is only a ceiling, fixed at launch:
`build-stage` holds the limit of the hour itself, before each step and before each shard launch.
This fixture launch runs two shards of one thread at once; the scratch profile allows 2 threads:

```bash
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --bind /tmp/if2453 --env PYTHONPATH="$PYTHONPATH_POD" --threads 2 c11-build build-stage --profile "$PROFILE" --root "$ROOT" --stage S0 --release rC6.1 --stages S0 --genomes "$WORK/inputs/genomes-S0.json" --objects "$WORK/inputs/objects-S0.json" --library test 1 "$WORK/inputs/lib.hmm" gathering --scan-jobs 2 --scan-cpus 1
```

For a real Pfam scan, with the real profile, do not take the whole cap. The cap (40 threads by day, 56 at
night and at weekends, DEC-101, section 10) is a total over everything of ours on the pod: your build, other
agents' builds and tests, searches, and the PI's work, all together (AGENTS 7.2). Since card C-28
`build-stage` subtracts what ours elsewhere use at each launch, but it cannot see what will start
after its shards are launched, and a shard runs about an hour (3,291 to 3,727 s at 4 threads,
measured, `planning/measurements/2026-11-11_mmseqs_profile_vs_hmmsearch.md`). Count the threads the other jobs of
ours use now (the first command of section 1, `systemctl --user list-units`, `top`) and what you will
start, and choose J so that all together stay at or under the cap:

```text
J = floor((cap - other threads) / C)       C = --scan-cpus, default 4; J at least 1
```

`cap` is the one for the hour (the allowance). `other threads` is what else of ours runs, and what you
will start during the build. A worked example (derived, from the formula; the 40 is the profile's
`max_threads_day`): by day, with cap 40, one other build that runs 16 threads and C = 4, J =
floor((40 - 16) / 4) = 6, so `--scan-jobs 6 --scan-cpus 4`, 24 threads, 40 in all. With nothing else
running, the same formula gives J = 10, which is the whole cap: leave a margin if anything may start
during the hours the scan runs. A smaller J only makes the scan take longer; the output is the same.

**Annotation rounds (card C-38f, DEC-54).** `bio-box annotate round` scans a list of proteins (for example the
neighbours of a search hit on a release containing `called` stages) with one domain library, filtering out any
protein whose `domain_state` in `--release` is already settled (`measured`, `inferred`, or `none`) and copying
rows already measured on disk by any stage or earlier round with equal HMM sha256, cutoff, Z and tool versions
(`domains.COMPARED`, card B-47b). The round id is content-derived (`r-<16 hex>` over library name/version, HMM
sha256, cutoff, Z and sorted filtered protein uids), so asking for the same round twice is a no-op and overlapping
rounds built in either order produce byte-identical `round_domains` and `round_coverage` files. With `--profile`
(or `$BIOBOX_PROFILE`), plan, shards and merge each run as a `run-step` under `runs/stage=<round_id>/`, each shard
within 80% of `cpu_min_per_process` (AGENTS §7.2):

```bash
bio-box annotate round --root "$ROOT" --release rN.1 \
  --library pfam 38.2 /stor/scratch/Wilke/if2453/all-the-data/l0/refdb/pfam/38.2/Pfam-A.hmm.gz gathering \
  --proteins "$WORK/tniq_window_proteins.txt" --profile "$PROFILE" --scan-jobs 1 --scan-cpus 1
```

`bio-box search hmm --annotate NAME VERSION HMM CUTOFF` collects the `not scanned` window proteins after the search
closes, writes them to `<out>/round_proteins.txt`, and runs the round when `--root` is writable or prints the exact
`bio-box annotate round` command without modifying `--root` when it is read-only (W-03). Measured on `wilkcomp02`
(2026-11-19, 1 CPU thread, scratch view over `rN.1` `called` for the TniQ ±10-gene window of 11,029 proteins /
3,704,126 residues, round `r-59dbafe2223f9970`): 24.86 CPU-min for the scan shard (25.00 CPU-min total including
plan 0.10 and merge 0.04; peak RSS 548.9 MiB), 15,673 domain rows (matching `rN.3`'s measured `l1_domains`
exactly), 3,096 zero-hit proteins, against 28.13 CPU-min *derived* from §3.8's formula (`7.18` per million residues
+ `1.533` per process; ratio 0.884).

**Gene calling in batches (card B-48; `--genecall-mode`, card B-67, DEC-71).** When the build reaches gene calling (no run record yet), it
estimates the step from the stage's inputs and says so in one line, `<stage>.genecall: N genomes ...
estimated at X CPU-minutes in one process`: every genome at the rate of the mode the code calls it in
(with `--genecall-mode default`, policy p2: viruses gv-meta; plasmids, and prokaryote genomes under 100 kb, meta; other prokaryotes single;
with `--genecall-mode gv-meta`, used on unbinned metagenome stages such as `LR1`.. and `SPX2`.. under DEC-71 so TAG/TGA-recoded jumbophage and CPR contigs are called with `pyrodigal-gv` meta models, every genome is called and priced as `gv-meta`, and `"genecall_mode": "gv-meta"` is recorded in `plan.json`, omitted on `default`;
with `--genecall-mode gv-meta-c25`, card B-69, the same and, where the `pyrodigal-gv` meta models call a contig in code 4, a test of its Trp codon use decides between code 4 and code 25 of the CPR, `UGA` read as Gly: `CODE25_*` in `src/biobox/l1/genecall.py`; `LR1.conf` uses it) and the
topology of each contig, per base the caller reads (a circular contig is read with up to 50 kb of its other
end on each side), times the step's overhead, plus a process's own 15 s (rates and sources in section 10).
A genome all of whose contigs another stage (or another genome of the stage) owns is not called; its skip is
in the ledger as before.

- Within 80% of `cpu_min_per_process`: one process, the same command and run record as before.
- Above it: the genomes, in `genome_uid` order, are cut into the fewest batches of equal estimated cost
  that each fit 80% of the budget (a genome is never split), and the line lists each batch's estimate and
  the merge's. Every piece is a `run-step` step of the stage with its run record (card B-50), as ingest's
  batches are. First `genecall.plan` publishes the plan as `l1/genecall_plan/stage=<S>/plan.json`. Then
  each batch is the step `genecall.batch-<j>`, its own `bio-box run-step` process with `--scan-cpus`
  workers, up to `--scan-jobs` at once within the allowance, `STOP` checked before each launch. A batch
  writes its rows into its plan's work directory,
  `$BBTMP/scratch/genecall/<stage>.<root key>/<plan key>/batch-<j>/`, and publishes only a small record,
  `l1/genecall_plan/stage=<S>/batch-<j>.json` (its genes, modes, skipped contigs, the digest of its
  genomes and its estimate), with its run record `runs/stage=<S>/genecall.batch-<j>.json` (CPU-minutes,
  wall time, peak memory, image and code). The records are a build's own and never in a manifest, as
  `l0seq/ingest_plan/` is. Then the merge runs as the step `genecall`: its files, ledger and printed result
  are those of the one-process call, byte for byte, so every later step reads it as before. The step's cost
  is the sum of the `cpu_min` of `genecall.plan`, every `genecall.batch-<j>` and `genecall`. The work
  directory is removed once the merge is published.
- Refused (exit 2) before any batch: a genome estimated over 80% of the budget alone, or a merge over it.
- Resume: a call after a kill or a `STOP` resumes the published plan and runs only the batches without a
  run record, then the merge; a stage with every batch recorded and no `genecall.json` runs only the merge.
  A batch killed by SIGKILL leaves a dot-named directory, which the next call removes. Lost scratch (a
  reboot): each recorded batch whose rows are gone is made again outside `run-step`
  (`genecall.batch-<j>.redo` in the log) and must reproduce its published record (counts and genome
  digest), else the build stops before the merge with exit 2 naming the batch: tell the PI.
- To see the plan without building (it writes the plan into the directory given, nothing into the root):

```bash
bio-box stage genecall plan --root "$ROOT" --stage S0 --seq-stages S0 --runs-tmp "$BBTMP/scratch" --batch-cpu-min 240
```

**Non-coding RNA (card E-07, DEC-28).** `--ncrna-cm <Rfam.cm.gz>` puts the ncRNA producer in the
`features` slot, as a step named `ncrna-<producer>`. The producer scans the model set `--ncrna-set`
(default `prok-2`, DEC-30, the frozen file `src/biobox/l1/rfam_sets/prok-2.tsv`: 770 Rfam 15.1 models,
`prok-1`'s 588 plus 182 long-tail models with a hit on measurement 0-08a's sample; `--ncrna-set prok-1`
still scans card E-07's set, and a stage scanned with it keeps its producer name): its
intergenic models on the stage's intergenic regions widened by 200 bases into the flanking genes, with
`cmsearch --notrunc`, and its whole-genome models (RNA inside coding sequence; 34 in `prok-2`, 23 in
`prok-1`) on whole contigs. It
fetches the set's models from the library with `cmfetch` into scratch. Overlapping hits of models in one
Rfam clan on one strand compete (card E-08): the best bit score wins, every hit stays in `l1_ncrna` with its
`clan` and `clan_winner`, and only winners become features on the tape (clan file
`src/biobox/l1/rfam_sets/Rfam-15.1.clanin`, pinned in `refdb.yaml` as `rfam_clanin`). The producer's name
carries the library, the set, the region rule and the clan rule, for example
`infernal-1.1.5-rfam-15.1-prok2-igr200nt-clan1` (`-prok1-` with `prok-1`), so a new set or rule is a new
step and a new tape version
(card E-07's producer, without `-clan1`, kept every hit on the tape). The IGR, tape, token and posting steps then get `--producers
<gene caller>,<ncRNA producer>`: the release's tapes are those of both producers. The gene-call files are
the same with or without `--ncrna-cm`. The step counts as one step in `all N steps done`.

- Threads: each `cmsearch` runs with `--scan-cpus` threads (default 4, at most `--threads`).
- Shards: a scan estimated above 80% of `cpu_min_per_process` runs as `ncrna-<p>.plan`, one
  `ncrna-<p>.shard-<k>` per shard and the merge, as a domain scan does. The estimate is the stage's
  genome bases at the set's rate (card E-09): 304.0 CPU-hours per 10 Gbp for `prok-1`, the slower of the
  two shards measured on the pod (derived in `planning/measurements/2026-11-11_ncrna_producer.md`; card
  E-08), times the set's cost relative to `prok-1`. `prok-2` costs 299.7 against 254.5 (derived in
  `planning/measurements/2026-11-12_rfam_sample.md`), so its rate is 358.0 (derived: 304.0 × 299.7 /
  254.5). A shard holds at most 111,734,541 genome bases with `prok-2` and 131,578,947 with `prok-1`, at
  300 CPU-minutes (derived: 0.8 × 300 × 1e10 / (rate × 60)). A set file that is not a frozen set is
  planned at the dearest frozen set's rate.
- Memory: each `cmsearch` is counted at 6.4 GiB per two threads (measured peak 6.4 GiB at `--cpu 2` on
  intergenic records, measurement 0-09c). Shards at once are at most the unit's `MemoryMax` divided by
  that, so a 16G unit runs two shards of two threads. A unit too small for one `cmsearch` is refused
  (exit 2, `above the memory cap`) before the scan; raise `pod_run.sh --mem` or lower `--scan-cpus`.
- A contig another stage owns is skipped and named in the ledger (`owned_by:<stage>`), as gene calling
  skips it (DEC-26).
- Its plan and shard records are in `l1/ncrna_scan/producer=<producer>/stage=<S>/` (card E-08; a stage
  planned by card E-07's code has them in `l1/domain_scan/library=<producer>/stage=<S>/`, where they are
  still read), the shards' runs in `$BBTMP/scratch/biobox-ncrna-scan/<plan>/`; a run lost from scratch is
  scanned again before the merge (`python -m biobox.l1.ncrna rescan`, log: `scanning it again`), as for a
  domain scan (section 4).
- The ledger's tool versions and the step's result name the gene-call version whose intergenic regions were
  scanned (`gene_call_version`).

The library must be the `refdb.yaml` file for the name to say `rfam-15.1`; another file is named by its
sha256, which the release's C-08 check reports as differing from the lock.

**CRISPR arrays (card E-12).** `--crispr` adds a step named `crispr-<producer>` after the `features`
slot: MinCED 0.4.2 (`biobox.l1.crispr`) on every contig the stage owns, with its default parameters given
explicitly (at least 3 repeats of 23 to 47 bases, spacers of 26 to 50, search window 8). The producer is
`minced-0.4.2-w8-nr3-r23x47-s26x50`. It writes one `feature` row of kind `crispr_array` per array (strand
+1: MinCED gives no orientation), one `l1_crispr` row per repeat and per spacer (with its bases), and a
ledger whose tool versions name MinCED, the JVM and the arguments. An array across the origin of a
circular contig is found once, with end past the contig's length. Off by default; the step counts as one
step in `all N steps done` (14 with one library). The arrays are not put on the tape: the IGR, tape, token
and posting steps get no `--producers` for it, so the tape version is the one without `--crispr`.

- Threads: `--scan-cpus` MinCED processes at once (default 4, at most `--threads`), each a JVM with a fixed
  512 MiB heap. The largest process of the step peaked at 338 to 531 MB on stages P1, P2 and S1, and four
  processes together at 1.6 to 1.9 GB (measured, wilkcomp02, 2026-11-13,
  `planning/measurements/2026-11-13_crispr_arrays.md`): a 16G unit is ample.
- Budget: no shards. The step is refused (exit 2, `refused before ...crispr-...`, `no shards`) when the
  bases MinCED scans (the stage's stored genome bases plus circular wrap flanks) at 168.1 CPU-seconds per
  Gbp (fitted over nine built stages, section 10) pass 80% of `cpu_min_per_process`: about 85.7 Gbp scanned
  (about 42 Gbp stored for circular plasmids like `PL1`, derived). Split such a stage.
- A contig another stage owns is skipped and named in the ledger (`owned_by:<stage>`), as gene calling
  skips it (DEC-26). The step reads sequences only, no gene calls.

**Two-repeat arrays beside Cas genes (card E-15, DEC-40).** With `--crispr` and a `--library` named
`pfam`, a second CRISPR step follows the last domain scan step: `crispr-<filtered producer>`, which runs
`bio-box stage crispr --near-cas --library pfam --library-version V`. The producer is
`minced-0.4.2-w8-nr2-r23x47-s26x50-cas1kb-caspfam1-pfam-38.2` for Pfam 38.2: MinCED at a minimum of 2 repeats,
a call kept only when it overlaps no array of the default producer, lies within 1,000 bases of a gene with a
Cas domain (one of the 31 Pfam families of `src/biobox/l1/cas_families/cas-pfam-1.tsv`, in the stage's Pfam
scan) and lies not wholly inside a called gene; the rules are stated in `src/biobox/l1/crispr.py`. Its files
are `feature` and `l1_crispr` rows under its own `producer=` partitions and its own ledger, whose rows say
for each contig the calls rejected by each rule (`overlaps_default`, `far_from_cas`, `inside_gene`) and name
MinCED, the JVM, the arguments, the gene-call version, the domain library, the family list, the filter and
the default producer. The default producer's files are read, never rewritten. With `--crispr` and no `pfam`
library only the default step runs, and the build says so in one line when it starts (`--crispr without a
--library named pfam: only the default CRISPR producer runs; ...`); the step counts in `all N steps done`
(15 with one `pfam` library and `--crispr`). Run alone, the step needs the default producer's files, the
stage's gene calls and its Pfam scan in the root, and refuses (exit 2) without any of them.

- Threads and memory: as the default step (`--scan-cpus` MinCED processes), plus one DuckDB connection of one
  thread capped at 2 GB for the filter (section 10).
- Budget: no shards. Its estimate is the default step's times `CRISPR_NEAR_CAS_COST` (section 10); refused as
  the default step is, above 80% of `cpu_min_per_process`.

**Label files of a stage built before card B-27 (card C-34).** Ingest writes a stage's `contig_label` table
(`l0seq/contig_label/stage=<S>/`) since card B-27. A stage ingested before has none (S1, P1 and P2 of the data root
until 2026-11-15), and lookups by accession read its `contig_occurrence` instead (card W-36). `bio-box stage labels`
gives such a stage its label files later, as new files: no step of `build-stage` runs it, so run it once per stage,
alone, as a `run-step` step named `labels`:

```bash
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --mem 8G --threads 2 --bind /tmp/if2453 --env PYTHONPATH="$PYTHONPATH_POD" c34-s1 run-step --profile "$PROFILE" --root "$ROOT" --stage S1 --step labels --threads 2 -- python -m biobox.cli stage labels --root "$ROOT" --stage S1 --cpus 2 --tmp "$BBTMP/scratch/S1.labels"
```

- What it writes: `l0seq/contig_label/stage=<S>/part-<k>.parquet` from the stage's own `contig_occurrence`, with
  ingest's code (`biobox.l0seq.store.write_labels`), so the bytes are those a re-ingest of the same objects writes
  (checked by sha256 on the fixture and on S1, card C-34), and the ledger `ledger/stage=<S>/step=labels` (per source
  object: records in, records that are their contig's first label row, the rest). Every record of the stage is
  labelled, a contig another stage owns included, as ingest labels it.
- It refuses (exit 2, `refused: ... the contig_label table of stage S already has ...`) a stage that has label files
  or the step's ledger, and a stage whose `contig_occurrence` holds another number of records than its ingest ledger
  counts. Under `run-step` a second call is a resume (exit 0, nothing run).
- Cost: seconds. On S1, P1 and P2 the step took 2.8 to 3.3 s of wall time in the rehearsal and 2.4 to 2.8 s in the
  data root, about 0.05 CPU-minutes and about 325 MiB at its peak (measured, wilkcomp02, 2026-11-15, the run records,
  `planning/measurements/2026-11-15_label_files_old_stages.md`); each unit, with `run-step`'s start-up and its 5 s CPU
  reading, about 23 s. `--cpus` sets DuckDB's threads; the files do not depend on it.
- A release published before the files existed does not list them, and `release verify` ignores them: a
  `contig_label` file of a stage is a release's concern only when its manifest lists a `contig_label` file of that
  stage (`catalog.STAGE_ADDED_TABLES`). Such a release reads exactly as before (its readers take the manifest's
  lists): `rM.2` still shows `partial(not S1,P1,P2)` in `bio-box releases`. A release defined afterwards over those
  stages lists the files and shows `contig_label yes`. A release that lists a stage's label files still fails on a
  missing, changed or extra one.

**Clustering's CPU budget (DEC-29).** Clustering in one process has no exemption from the 300
CPU-minute rule any more: DEC-25 exempted it until clustering was split, and card B-42 ended that once
the split clustering of `rN.1b` (2,053,075 proteins) equalled its published clusters row for row
(`planning/measurements/2026-11-12_split_clustering_rN1b.md`). A release whose clustering would pass
the budget clusters in parts (below), every process under 300 CPU-minutes. The one exemption left is
DEC-29's: a single clustering call that no number of parts fits runs as one process under the
profile's `cluster_cpu_min_max` (20000 in `profiles/wilkcomp02.yaml`, set by the PI; below). Every
other step keeps the 300-minute rule.

- `build-stage` estimates clustering's CPU-minutes in one process before it starts it, from the
  release's protein count: a power law through 284.10 CPU-minutes at 2,053,075 proteins and 2,195.91
  at 10,620,684 (measured, wilkcomp02, 2026-11-10, `rN.1b` and `rN.1`; the fit is derived and
  extrapolated above 10.6 M proteins). Above 80% of `cpu_min_per_process` (240 of 300; about 1.79 M
  proteins, derived: 2,053,075 × (240 / 284.10)^(1 / 1.244)) the release clusters in parts.
- When every stage of the release has its gene-call run record, the check is made before any step;
  otherwise just before the cluster step's command, once this call's stage is gene-called.
- In one process (only below 80% of the budget, so it is never refused in practice) an estimate over
  `cpu_min_per_process` is refused, exit 2, whatever `cluster_cpu_min_max` says; the log line starts
  `build-stage: refused`, names DEC-29 and says to cluster in parts (`--cluster-parts N`, or let
  `build-stage` choose). The cluster step's run record holds no `cpu_budget_reason`.
- In parts, with or without the key, the check does not use the release's one-process estimate: it
  checks each call the published cuts run as one process (DEC-29, below), against `cluster_cpu_min_max`,
  and refuses such a call when the profile has no key (cards B-45, B-42). A release over the budget
  whose calls all fit in parts is not refused, with or without the key.
- A release clustered in one process by the code of cards B-36 to B-41 with the key has
  `cpu_budget_reason: exempt: DEC-25` in its `cluster` record; nothing reads it.

**Clustering in parts (card B-41).** When clustering in one process is estimated above 80% of the
profile's `cpu_min_per_process` (240 CPU-minutes of 300), `build-stage` clusters the release in
parts, each step its own `run-step` under `runs/stage=<release>/`:

- `cluster.plan` (the proteins into MMseqs2's database), then one step per MMseqs2 module call that
  the two `cluster` workflow calls make (`cluster.<level>.<kk>.<module>`, 42 in all, with the step
  between and after them), then `cluster` (the tables) last, under the cluster step's own name.
- Each per-query call (`prefilter`, `align`, `rescorediagonal`) has a `.cut` step and, when cut into
  more than one part, one `.part-<p>` step per part before the call's own step, which joins them.
  Parts run several at once like scan shards, with `--scan-jobs` and `--scan-cpus`, within the hour's
  allowance. A part is estimated at 80% of the budget at most, from the call's measured share.
- `--cluster-parts N` cuts every per-query call into N parts whatever the estimate (for trials).
- The files are those of clustering in one process, byte for byte: tested on the fixture and a
  constructed set, and on the pod, where `rN.1b` (2,053,075 proteins) reclustered in parts by
  `build-stage` gave its published `cluster_member` and `cluster_member_aln` files with the same sha256,
  with the default cut and with three parts per call (card B-42,
  `planning/measurements/2026-11-12_split_clustering_rN1b.md`). The steps' records are in
  `l2/cluster_plan/release=<R>/`, never in a manifest.
- MMseqs2's databases are under `$BBTMP/scratch/biobox-cluster/<release>-<key>/`, and are removed when
  `cluster` publishes. At 2.05 M proteins they peaked at about 5.6 GB (measured, card B-42).
- The check above still comes first (in parts, call by call: above).

**A call that cannot be split runs as one process (DEC-29, card B-45).** The NR90 step's prefilter
(`cluster.nr90.11.prefilter`) and NR50 step 0 (`cluster.nr50.11.prefilter`) cannot search a shared index
in MMseqs2 18.8cc5c (card B-44), so each of their parts rebuilds the k-mer table of the whole target. From
about 68.3 M targets that table alone is 240 CPU-minutes a part (derived: 240 × 60 / 2.108e-4 CPU-seconds
per target), and no number of parts fits the budget: about 74 M proteins for the NR90 step and 108 M for
NR50 step 0 (derived, DEC-29). Then:

- With `cluster_cpu_min_max` in the profile, `build-stage` gives it to the plan
  (`release cluster plan --one-process-cpu-min-max`), which records it in its `cut`. The call's `.cut`
  step makes it one part, the workflow's own call, and its record holds `one_process` with the reason and
  the estimate (its work plus its own table). Above the cap the cut is refused, exit 2.
- Just before the call's step `build-stage` checks the estimate against the profile's cap again and
  refuses (exit 2, `refused before <release>.<call>`) above it or when the profile has no key. Its run
  record holds `cpu_budget_reason: exempt: DEC-29`, with `over_cpu_budget` true above 300 CPU-minutes.
- Without the key the cut refuses the call as before: `no number of parts fits it`, naming DEC-29.
- At 95 M proteins the NR90 step's prefilter as one process is about 3,945 CPU-minutes (derived: 3,629 of
  work and 316.4 for the table, the extrapolated model in `src/biobox/l2/cluster.py`), and the whole
  clustering in parts about 37,963 (derived, same place). Nothing that large has been measured.
- `release cluster plan` prints, under `one_process`, which calls may run as one process, from how many
  targets, and whether this release can reach that. `release cluster step --name <call>.cut` prints the
  cut's `one_process` when it is one.
- This ends when an MMseqs2 without the abort is pinned (card B-44).

**A release over the same proteins takes the earlier clustering (card B-49, DEC-45 (2)).** Before the
cluster step, `build-stage` looks for an earlier release of the root whose clustering in parts is finished
(all its plan records, and the run record of its step `cluster`) and whose plan record equals the one this
release's clustering would write, but for the release's name: the same stages in the same order, the same
`protein_seq` files by path and size, the same distinct protein uids (read from the files' uid column; a uid
is the hash of its sequence), the same MMseqs2, and the same cut (`--cluster-parts N`, or the default, and the
profile's `cluster_cpu_min_max`). Its clustering ledger must name today's MMseqs2 and pyarrow. When one is
found the log says `release <R1> has a finished clustering whose plan equals this release's` and the cluster
step is `bio-box release cluster reuse --from <R1>`, under the step name `cluster`: no MMseqs2 call; R1's
`cluster_member`, `cluster_member_aln` and `member_cluster` files are copied to the release's own
`release=<R2>` directories (each checked by sha256 against R1's run record; never a link; R1's files are
only read), R1's plan records are written again for R2, and `l2/cluster_plan/release=<R2>/cluster.reuse.json`
and the clustering ledger (rows `reused:<R1>:<hash>`) name the source. Tokens, postings and the rest then run
as for any release.
- Several releases qualify: the first by name is taken. A release clustered in one process records no plan,
  so it is never a source. A release over more stages than R1 (one stage added), or with one protein changed,
  takes nothing and is clustered.
- `--no-reuse` clusters the release anyway. A release whose own clustering has begun (a plan record or a
  table of its own) is finished as it began.
- By hand: `bio-box run-step --stage <R2> --step cluster -- python -m biobox.cli release cluster reuse
  --root R --release R2 --stages S1,... [--from R1] --parts 24 --one-process-cpu-min-max 20000.0 --tmp D`
  (the cut options must be R1's: `release cluster reuse` refuses, exit 2, naming the plan field that differs).
- The copies need the source's table bytes again in the root, and twice that while `run-step` publishes them
  from staging (about 10.6 GB and 21.2 GB for `rM.2`'s, derived from its run record's sizes).

A shard that fails stops new launches. Shards already running go on to their own end and publish if
no `STOP` file exists then, and `build-stage` exits with the failed shard's code. A `STOP` file is
different: a shard whose command ends while `STOP` exists publishes nothing (section 3). The next call
runs only the shards that have no run record, then the merge. While shards run, the log holds one
`run-step:` line per shard as it ends, in the order they end.

## 3. Pause with STOP, and resume

Pause: create the file in the data root.

```bash
touch "$ROOT/STOP"
```

- A new launch exits 75 and runs nothing. The log says `STOP exists; not starting`.
- A running build checks before each step and exits 75 at the next step boundary. During a scan
  in shards it checks before each shard launch, launches no more, and waits for the shards that run
  (`_launch` in `src/biobox/stage.py`: `launching no more shards, waiting for the N running`).
- A step that is running when the file appears finishes its command. `run-step` then publishes
  nothing, leaves its staging directory and exits 75. The log says `STOP appeared; not publishing`.
  The next call runs that step again from the start. A scan shard is such a step (each shard is its
  own `run-step`), so this is the one rule for shards too: a shard that ended before the file appeared
  is published and kept; a shard still running when the file appears runs its command to the end and
  publishes nothing (the check is after the command, in `run_step` of `src/biobox/runstep.py`), and
  `build-stage` launches no more and exits 75 once they have ended. Those shards run again from the
  start in the next call; the shards with a run record do not. A shard is cut to at most 80% of 300 CPU-minutes (240, derived: 300 × 0.8), so
  a `STOP` costs at most that much per running shard, as an upper bound from the plan, not measured.
- So a `STOP` inside a step costs that step's whole work, done twice. On the pod a `STOP` during
  stage S1a's gene calling cost 57.7 s and 4.98 CPU-minutes (measured, wilkcomp02, 2026-11-10,
  card C-10, the rerun's run record); during a release's clustering it would cost up to 1,575.2 s
  and 195.08 CPU-minutes (measured the same day, `rC.2.cluster` at 8 threads). To lose less, create
  `STOP` just after the log shows a `run-step: ... published` line. This is the rule, not a fault.

To stop at once, without waiting for the step, stop the unit. `run-step` forwards the SIGTERM to
the step and publishes nothing from it.

```bash
systemctl --user stop c06-build
```

The log of a stopped unit ends with `pod_run: c06-build received SIGTERM` and then
`pod_run: c06-build exited 143`. The code is the command's own: a search that is stopped records the
run as `stopped` and exits 1 (section 7).

Resume: remove the file, then launch the same build command again (section 2), with a new unit name.

```bash
rm "$ROOT/STOP"
```

Steps with a run record are skipped. The step that stopped runs again.

## 4. After a kill or a reboot

Relaunch the same command from section 2 with a new unit name. That is the whole recovery.

First check that the data root and `tmp` are still there. After a reboot `/tmp` may have been
cleared. If `$ROOT` was under `/tmp` and is gone, the build is gone with it. The search packs and
runs are under `tmp` too (`$BBTMP/packs`, `$BBTMP/search/$USER`, section 7): if they are gone,
build the pack again; the runs are lost. A search whose runner was killed reads as `failed` with
`runner exited without closing the run`; start it again.

```bash
ls -d "$ROOT" "$BBTMP"
```

What `run-step` leaves, and what it does at the next start:

| Left behind | When | What `run-step` does |
|---|---|---|
| `$BBTMP/staging/<stage>.<step>/` | the step was killed, failed or stopped | removes it and runs the step again |
| `$BBTMP/scratch/<stage>.<step>/` (a step's own scratch) | the step was killed, failed or stopped | `build-stage` removes it before that step's next attempt (log: `removing ..., left by an earlier attempt`), and removes it once the step succeeds. In C-10 a stopped clustering step left 1.2 GB there (measured, wilkcomp02, 2026-11-10) |
| a scan shard's run missing from `$BBTMP/scratch/biobox-domain-scan/<plan>/` (or, for the ncRNA scan, `biobox-ncrna-scan/<plan>/`) while its run record exists | scratch was cleared (a reboot) or damaged between the shards and the merge | `build-stage`, before the merge, scans exactly those shards again into scratch (log: `scanning it again`); the new run must have the sha256 the shard's published record holds, else the build stops naming the shard (tell the PI) |
| a clustering step's database missing from `$BBTMP/scratch/biobox-cluster/<release>-<key>/` while its record exists (card B-41) | scratch was cleared (a reboot) or damaged during clustering in parts | `build-stage`, before it goes on, makes exactly those steps again, in order (log: `making them again in order`); each must reproduce its published record, else the build stops naming the step (tell the PI) |
| `$ROOT/runs/stage=<S>/<step>.json` (run record) | the step finished | skips the step if every listed output is in the root with its recorded size |
| `$ROOT/runs/stage=<S>/<step>.publishing.json` (intent file) | killed while publishing | finishes the publish, or undoes it, then reruns (see below) |
| `$ROOT/.incoming/<stage>.<step>/` | killed while publishing | uses it to finish the publish, then removes it |
| `$ROOT/.incoming/` (empty) | a step was killed after removing its own directory there, or the root's filesystem cannot lock a directory (NFS) | nothing; the next step to publish removes it when it is empty and no other step is creating into it |

An intent file lists every output with its sha256. At the next start, an output that is in the
root with the listed sha256 is kept, and one still in `.incoming` is moved in. If every output is
then in place, `run-step` writes the run record and exits 0 without running the step. Otherwise it
deletes only the root files that match the intent's sha256, deletes the intent and runs the step
again. A root file at a listed path with another sha256 is not this step's: `run-step` exits 2,
names it and changes nothing. Do not touch such a file; tell the PI.

List the intent files:

```bash
find "$ROOT/runs" -name '*.publishing.json'
```

When a staging directory may be removed by hand: only when no unit of yours is running, only under
`$BBTMP/staging/`, and only for a step that has no intent file. `run-step` removes it itself at
the next start, so removing it is only to free space (section 9).

When it must not be removed: the staging directory, the `.incoming` directory and every root file
of a step that has an intent file and no run record. They are what the recovery reads. Leave them
and relaunch.

If a step failed with its own error (not a kill), the log names the staging directory it left
for inspection. Read what the step wrote, fix the cause, and relaunch.

## 5. Read a run record and the ledger

A run record is one JSON file per step: `$ROOT/runs/stage=<S>/<step>.json`. A release step is
under `stage=<release>`. `runs/` is not in the release manifest, because it holds times and host
names. Fields:

| Field | Meaning |
|---|---|
| `stage`, `step` | what ran |
| `argv` | the command, as started (after `nice`) |
| `threads`, `nice` | the thread count and nice value |
| `started_at` | UTC start time |
| `wall_s`, `cpu_min`, `peak_rss_bytes` | wall seconds, CPU-minutes, peak resident bytes of the step command |
| `mem_cap` | `how` is `inherited` (the unit's cap, with `memory_max_bytes`), `opened` or `none` |
| `exit_code`, `over_cpu_budget` | `over_cpu_budget` is true above the profile's `cpu_min_per_process` |
| `cpu_budget_reason` | only in the record of a clustering call run as one process in parts: `exempt: DEC-29` (section 2). Before card B-42 a release's `cluster` record clustered in one process with `cluster_cpu_min_max` in the profile held `exempt: DEC-25` |
| `image_digest`, `host` | the image sha256 that `pod_run.sh --digest` passed in, and the host |
| `outputs` | each published file: `path`, `bytes`, `sha256` |

A step that runs in pieces has a record per piece, each with its own `cpu_min`: ingest in batches
(`ingest.pass1-<k>`, `ingest.plan`, `ingest.batch-<j>`, `ingest`), a scan in shards
(`domains-<lib>-<ver>.plan`, `.shard-<k>`, the scan's own name), clustering in parts, and gene calling in
batches (card B-50): `genecall.plan`, `genecall.batch-<j>` and the merge `genecall`. Gene calling's cost
is the sum of those records' `cpu_min`. A batch's record lists one output,
`l1/genecall_plan/stage=<S>/batch-<j>.json`, which holds its genes, wrapping genes, modes, skipped
contigs, the digest of its genome uids, its estimate (`estimate_cpu_min`, from the plan) and the plan's
sha256; its rows were in scratch and are not in the root. A batch made again after a reboot
(`.redo` in the log) has no run record of its own: its published record stays the one of the first run.

These commands run `$WORK/rb.py`, a script file saved from Appendix B. It is a Python file and not a
`python -c` string, so a command survives one level of quoting, such as `ssh host 'bash -c "..."'`; a
`python -c` string with quotes inside it does not (`unexpected EOF`, found in card C-14).

One record:

```bash
biopy "$WORK/rb.py" record "$ROOT/runs/stage=S0/genecall.json"
```

Every record in the root, in start order:

```bash
biopy "$WORK/rb.py" records "$ROOT"
```

The ledger is a Parquet table, one file per step: `ledger/stage=<S>/step=<name>/part-0.parquet`,
and for clustering `ledger/release=<R>/step=cluster/part-0.parquet`. One row per (object, reason):
`object_key`, `object_kind`, `n_in`, `n_kept`, `n_merged`, `n_rejected`, `reason_code`,
`tool_versions_json` (the versions of the tools that shaped the output). `n_in`, `n_kept` and
`n_merged` repeat on every reason row of an object. `n_rejected` counts that row's reason only.
A release's catalog has the view `ledger`. Totals per step, with each object counted once:

```bash
biopy "$WORK/rb.py" ledger "$ROOT" rC6.2
```

Two checks. Balance (L-01): per object, `n_in = n_kept + n_merged + sum(n_rejected)`. Chain (L-03):
along each edge, the downstream `n_in` equals the upstream `n_kept`. Each returns a list of
problems; an empty list is a pass. The chain check needs a release whose stages are one stage.

```bash
biopy "$WORK/rb.py" checks "$ROOT" S0 rC6.1 ingest,genecall,domains-test-1,cluster
```

## 6. Verify a release

`release verify` re-reads every file the release's manifest lists and compares size and sha256. It
also reports any unlisted file in the release's scope. It writes nothing. It prints each problem,
then `release rC6.2: verified (...)` with the stages, the file count and the manifest hash. Exit 0
is a pass, 1 a failure (a missing manifest is one).

Files that a later step adds to the release's stages for a library, producer or step the release
does not use there are not its concern (card C-19): a Pfam scan of a stage after the release was
built does not fail it. A second part beside a file the release lists still does. After `built by:`,
`verify` prints one information line, `depths: ...` (`catalog.stage_depths`, card C-38a, DEC-54,
replacing card C-19's partial-library warning), naming each stage's depth derived from the manifest's
file list (`called`, or `annotated <libraries>`): a release may mix `called` and `annotated` stages
(never `stored`, which `release` and `build-stage` refuse with exit 2), and its family tokens cover the
annotated stages' genes. A release whose
manifest lists `contig_label` files for some of its stages only (stages ingested before card B-27) gets a
`warning:` line naming the stages without them (card W-36); the exit code is unchanged, and readers take those
stages' labels from their `contig_occurrence` (section 11). Label files that `bio-box stage labels` gives such a
stage later (card C-34, section 2) are not that release's concern: a `contig_label` file of a stage is checked only
by a release whose manifest lists a `contig_label` file of that stage, and for it a missing, changed or extra one
still fails. The warning stays, since the release's manifest is as it was.

```bash
bio-box release verify --root "$ROOT" --release rC6.2
```

With `--previous`, it also checks that the later release kept the earlier one's files: every file
of the earlier manifest, except the earlier release's own `release=` files, is in the later manifest
with the same sha256 (append-only, R-09). It then prints `append-only against rC6.1: ok`, or each
file as `removed` or `rewritten`.

```bash
bio-box release verify --root "$ROOT" --release rC6.2 --previous rC6.1
```

Open the catalog and read from it. The catalog is a DuckDB file that names the root it was built
from; it reads the root's Parquet files by the manifest's list.

```bash
biopy "$WORK/rb.py" catalog "$ROOT" rC6.2
```

An earlier release must still verify after a later one is built. Check `rC6.1` the same way:

```bash
bio-box release verify --root "$ROOT" --release rC6.1
```

**Before a release is announced: the worked examples** (AGENTS 5.7, card E-11). A release that verifies is not yet a
milestone. Before it is announced (in `STATUS.md`, `README.md` or `GUIDE.md` as the one to use, or copied to durable
storage as such), run every worked example under `examples/` on it with one command, read-only on the root, each
launch inside the account's thread cap (`examples/README.md` says what an example is and holds). It needs the
release's search pack in the profile's pack directory, and the examples' environment: `TREE`, `PROFILE`, `IMAGE` (with
matplotlib: the runtime image of section 0 has it), `DIGEST`, `ROOT`, and `OUT`, a new directory outside the root.
Look first, then start it as a unit of its own: on `rN.3` it took 56 min 55 s and 41.3 CPU-minutes at 2 threads,
at least 26 minutes of it waiting for room with the account near its day cap (*measured*, wilkcomp02, 2026-11-13;
the wait *derived* from the `waiting for room` lines; `planning/measurements/2026-11-13_release_examples_rN3.md`):

```bash
export OUT="$WORK/examples-rN.3"
bash "$TREE/scripts/release_examples.sh" --dry-run rN.3
systemd-run --user --unit ex-rN3 --collect --quiet -p MemoryMax=2G -p MemorySwapMax=0 -p IOSchedulingClass=idle -p StandardOutput=append:"$WORK/examples-rN3.log" -p StandardError=append:"$WORK/examples-rN3.log" --setenv=TREE="$TREE" --setenv=PROFILE="$PROFILE" --setenv=IMAGE="$IMAGE" --setenv=DIGEST="$DIGEST" --setenv=ROOT="$ROOT" --setenv=OUT="$OUT" --setenv=UNIT=ex-rN3 --setenv=USER="$USER" ionice -c 3 /usr/bin/nice -n 19 bash "$TREE/scripts/release_examples.sh" rN.3
tail -n 1 "$WORK/examples-rN3.log"
```

The last line says whether every invariant holds; `$OUT/summary.tsv` has one row per check (example, check, kind,
expected, observed, verdict), and the script exits 1 when any invariant fails or is missing. **A failed or missing
invariant stops the announcement**: report it with the example's row, its README's table of what that failure would
mean, and the step's log under `$OUT/<example>/logs/`. When every invariant holds, finish `$OUT/note.md` (a
measurement-note skeleton: the run's facts, per-example counts and CPU, every check, `TODO` where the reading goes)
into `planning/measurements/`, and copy each `$OUT/<example>/recorded_new.tsv` to
`examples/<example>/recorded/<release>.tsv` in the same commit. A recorded value that `differs` on a new release is
expected; on a rerun of the same release it means the code or the release changed.

The examples run at once (card A-39): at most `EX_JOBS` together (default: all of them; `EX_JOBS=1` runs them one
after another as before), and the CRISPR-Cas example runs its TniQ and Cas7f searches together, then its two
summaries together, then its first two flanks together. `THREADS` is the threads of all of them together: each of
`N` jobs running at once gets `THREADS / N` (integer division, at least `1`), so their CPU quotas stay within
`THREADS` and each launch's `room` check admits them together exactly when `THREADS` fits under the cap. `MEM` is
per unit and never divided (memory is capped per scope, AGENTS 7.2). Fewer threads do not slow a search: one is bound
by its single shard reader, `1.61` CPUs on average at `16` threads, and one shard took `33.3 s` at `1` search thread
against `49.1 s` at `16` (*measured*, wilkcomp02, 2026-12-03, `planning/measurements/2026-12-03_search_phase_profile.md`).
The split is printed on stderr (and, from the release train, in `driver.log`'s `examples:` line); `summary.tsv` and
`note.md` are the same whatever `EX_JOBS` is. Each search stages its own copy of the pack's target in `$OUT/work`
(`46.6 GB` written on `r26.11.4`, *measured*, same note) and removes it when it ends, so three searches at once hold
up to `~140 GB` of scratch together, against `~47 GB` one at a time (*derived*: `3 x 46.6`). A `STOP` file in the
root stops new launches; the running examples are waited for, then the script exits `2`.

## Building a stage

One driver builds every stage into the data root as a stage only (no release; card A-12):
`scripts/stress/build_stage_pod/stage_driver.sh STAGE MODE`, with `stage_est.py` (the conf, the estimates, the rate
guard, the completeness check, the rehearsal's fixture), `stage_check.py` (the check after the build) and
`stage_queue.sh STAGE` (every mode in order, unattended). It replaces the copy per stage (`c47_driver.sh`,
`c48c_v1_driver.sh` and the seven before them); those stay for the stages they built.

What differs between stages is in `scripts/stress/build_stage_pod/stages/<STAGE>.conf`, one `KEY=VALUE` per line,
`#` comments: `STAGE`; `NOTE` (the measurement note each value comes from, one or more); `INPUTS` (the staged inputs
directory); `SUM=<sha256> <file>` for `genomes.json`, `objects.json` and the FASTA objects, as the note recorded them;
`DEPTH` (`called` or `annotated`); `LIBRARY=pfam 38.2 <cutoff>` (annotated only; the driver knows Pfam 38.2's HMM file
and no other); `CRISPR=yes|no`; optionally `MIN_CONTIG_LEN`, `GENECALL_MODE=default|gv-meta|gv-meta-c25` (cards B-67 and B-69, DEC-71: passes `--genecall-mode <mode>` to `build-stage` and prices `estimate`/`rates` with `gv-meta` rates), `AFTER` (the stages this one waits for),
`JUDGE=<ingest|genecall> <CPU-minutes> <note>` (a figure the note says that step's records are judged against, beside
the code's own estimate, as the group `<step>.note`), `EXPECT=held_by <STAGE> <n> <note>` (the contigs of this stage
that an earlier stage holds, as the note counted them: `estimate` stops when the root says otherwise) and
`ACCEPTED=<step> <CPU-minutes> <estimate> <DEC-n>` (a record a decision row accepts, by name and value, a
`<step>.note` group included: only the PI or an H card adds one; a new stage has none). Nothing else is accepted, and
no value may hold a space where none belongs or a shell character; every note a line names must be a file of the tree
and every `DEC-n` a row of `planning/DECISIONS.md`. A stage whose note leaves a value open has no conf, and the driver
refuses it. Confs written by card A-12 (2026-11-21): `V2.conf` (S1, H1 and PL1 hold 64, 1,677 and 68 of its contigs,
its note §4) and `GV1.conf` (after `V2`; `V2` and `H1` hold 17,664 and 6 of its contigs, its note §3; its gene
calling also judged against 236 CPU-minutes, the note's figure). Confs written by card A-17 (2026-11-21): `G1.conf`
(annotated, Pfam 38.2 in full, CRISPR, by the orchestrator's decision in STATUS open item 22; `P2`, `P4` and `H1` hold
1, 6 and 1 of its contigs, `2026-11-18_globdb_inputs.md` §4.2) and `SPX1.conf` (called, `MIN_CONTIG_LEN=5000`, no
library, CRISPR, after `G1`, which then holds 12,052 of its contigs, `2026-11-20_spire_tranche_1.md` §5; no `JUDGE`
line). Confs written by card A-18 (2026-11-21, DEC-62): `C1.conf`, `C2.conf`, `C3.conf`, `C4.conf` and `C6.conf`
(annotated, Pfam 38.2 in full, CRISPR, no `AFTER` and no `JUDGE` line; `P1` to `P6` and `PL1` hold 1,045, 3,232,
2,261, 1,932 and 2,301 of their contigs respectively, `2026-11-21_a18_c_stage_confs.md` §1). Confs written by card C-52
(2026-11-22, DEC-63, DEC-65): `PL2.conf` and `PL3.conf`. Conf written by card C-61 (2026-11-23, DEC-71, DEC-65): `CG1.conf`
(called, no library, CRISPR, after `PL3`; 0 contigs held by `S1..SPX1, V2, PL2, PL3`, `2026-11-23_cg1_inputs.md`).

The modes, in the order `stage_queue.sh` runs them. Each exits with its own status, writes `<stage dir>/<mode>/DONE`
(holding the sha256 of the conf it was made for) only when it passed, after withdrawing its own marker and those of
the modes after it, and refuses without the markers of the modes before it or with a marker made for another conf. A
refusal writes `<mode>/REFUSED`, a failure `<mode>/FAILED`, a STOP file `<mode>/STOPPED` (exit 3). In the data root
(compared after `realpath`) the conf is the tree's own `stages/<STAGE>.conf`, `MEM` is at most 750G, and `TMP_MIN_GB`,
`START_MIN_GB` and `SCRATCH_MAX_GB` cannot be loosened.

| Mode | What it runs | What it refuses or stops on |
|---|---|---|
| `estimate` | `sha256sum -c` of the conf's sums in `INPUTS`; `stage_est.py before`: the code's estimates from the inputs (ingest as `build-stage` plans it, card A-17: `stage.ingest_cpu_min` with card B-61's terms, the bytes out of `.gz` objects and those in records under the least length, counted in the one read `stage.object_sizes` makes of the objects, written to `before.json` as `gz_bytes` and `below_bytes` when not 0; whether ingest runs in batches and, if so, its first-pass cut; gene calling and its batches, both CRISPR producers), bounded in memory but for `genomes.json`, read whole as the inputs step reads it. `rates` judges the ingest group against that figure, read from `before.json` | inputs that differ from the conf; a contig owned by a stage with no gene calls (a parked stage), or by two; a source object or genome build-stage would refuse; an `EXPECT` line that differs |
| `rehearse` | the fixture of Appendix B in scratch under the stage's directory: stage `E` and a release `rRH.1` over it in a scratch root (`E` with `cpu_min_per_process: 1`, so that its scan has the shard plan a source of copies needs, card B-47b), then a stage of the conf's depth, length, library and CRISPR choice through this driver's own `estimate` to `backup` (the backup into scratch), then a relaunch that must publish nothing; an earlier rehearsal's logs are moved to `rh-logs.<n>/` | any of those failing; returns at once when `rehearse/DONE` is there for this conf; a new rehearsal withdraws the markers of `run` and after |
| `before` | `release verify` of every release the root has a manifest for (`manifests/release=<R>.json`, read from the root at the time); the root's listing without the stage's own files; the sha256 of every other stage's files | an active build unit in the root; no published release; a verify that fails |
| `run` | `build-stage --profile <dir>/profile.yaml --root <root> --stage S --depth D [--min-contig-len N] [--genecall-mode gv-meta] --genomes ... --objects ... [--library pfam 38.2 <hmm> <cutoff>] [--crispr] --threads 6 --scan-cpus 4` through `pod_run.sh` in the image by digest, unit `<stage>-<n>`, after the inputs' sums again; the unit's `CPUQuota` is the profile's cap of the hour (`runstep.launch_cap`, by the profile's day window and weekday rule) less 2 for the driver's helpers, set again with `systemctl --user set-property --runtime` when the hour's cap changes; every 60 s `r50_watch.py` (a process at 280 CPU-minutes, `/tmp` under 200 GB, scratch over 100 GB), and at each new run record `stage_est.py rates` (DEC-43, DEC-53, DEC-64: a judged step over 1.50 of its estimate, or of a `JUDGE` figure, stops the unit; over 1.20 and at or under 1.50 it is listed under `recorded_over_20pct` and the build goes on); the unit counts as ended only on its exit line or a real inactive answer of systemd (a failed `systemctl` call is not an answer), and a trap stops it if the driver itself exits; at the end the unit's exit 0 and the stage complete at its depth (`stage.stage_incomplete`) | `run/FAILED` of an earlier launch; a missing or other conf's marker (`estimate`, `rehearse`, `before`), inputs that changed, a stage of `AFTER` without `backup/DONE`, an active build unit, `/tmp` under 205 GB, a thread count above the profile's; a guard (any exit but 0) stops the unit, waits to see it gone, and writes `run/FAILED`; a STOP that appears ends the build at a step boundary and the records published are judged before `run/STOPPED` |
| `after` | the listing and sha256 again; the same releases verified with the same manifest hashes; `bio-box releases` | a release added or gone since `before`, a hash that changed, a verify or listing that fails |
| `check` | `stage_check.py` on the two snapshots, each run's report kept in `check/<n>/`; writes `root_added.tsv` (every added file with size and sha256). A stage stores a contig when its `contig_index` holds the contig's default variant; a non-default row (new raw bytes of a contig another stage stores, as ingest writes them) is allowed and counted as `variants_of_contigs_held_by_other_stages`, while every contig of the index must have exactly one default variant among all stages and no `(contig_uid, raw_digest)` of another stage (card R-17) | any assertion of the check (it says which; with a library, a missing scan plan; with CRISPR, a producer whose record lists no ledger, or no feature file without a ledger that found no array; a record of 24 CPU-minutes or more that no estimate names); a list that differs from the one a backup was made from |
| `backup` | one tar of exactly the added files to `$BACKUP_DIR/added_<stage>.tar` (or, when under `TAR_FLOOR_BYTES` and `SMALL_BACKUP_DIR` names a non-`/stor` directory, to `$SMALL_BACKUP_DIR/added_<stage>.tar` if at least `SMALL_TAR_FLOOR_BYTES`): a dot-temporary name, `dd conv=fsync`, read back, sha256 equal, `mv -n`, a line in `backup.tsv` | a tar or dot-temporary file that exists (never overwritten); a file under 64 MiB onto `/stor`, or `SMALL_BACKUP_DIR` under `/stor` (AGENTS 7.3); a tar under `TAR_FLOOR_BYTES` with `SMALL_BACKUP_DIR` unset, or under `SMALL_TAR_FLOOR_BYTES`; a copy that fails or reads back different (the temporary file is left for a person) |

A stage run by itself (by hand, or by `stage_queue.sh` outside a wave) runs every row above in full. Inside a wave
(`STAGE_WAVE` set by `stage_wave.sh`, next section), `rehearse` may take another stage's rehearsal and `before` another
stage's verification, each only on equal recorded facts (card A-30, DEC-81 (3)); `after` always verifies in full.

The real backup directory is the default of `BACKUP_DIR`, `/stor/work/Wilke/if2453/all-the-data/root_backups`; the
rehearsal sets its own under its scratch directory. When `SMALL_BACKUP_DIR` is unset (the default), a stage whose tar
is under `TAR_FLOOR_BYTES` (`67108864` bytes, 64 MiB, AGENTS 7.3) fails in `backup` without writing to `/stor`. When
`SMALL_BACKUP_DIR` names a directory outside `/stor` (for example `/tmp/if2453/stages/root_backups_small`; `/stor` and
any path resolving under `/stor` are refused before `dd`, card R-25), a tar under `TAR_FLOOR_BYTES` and at least
`SMALL_TAR_FLOOR_BYTES` (default `10240` bytes, one 20-block GNU tar record, *derived*: `20 × 512`) is written to
`$SMALL_BACKUP_DIR/added_<stage>.tar` by the same dot-temporary `dd conv=fsync`, read-back sha256 and `mv -n` sequence
and recorded in `backup.tsv`, leaving `$BACKUP_DIR` untouched, while tars at or above `TAR_FLOOR_BYTES` still go to
`$BACKUP_DIR`; mirror every tar written to `SMALL_BACKUP_DIR` to `tower` with
`scripts/orchestrator/relay_to_tower.sh` ("Mirror to tower", DEC-66 `S-1`). A guard's stop is never lifted by the driver: `run` refuses while
`run/FAILED` is there; a person reads it, and if a decision row accepts the record, adds its `ACCEPTED` line to the
conf and moves `run/FAILED` aside (`run/FAILED.<unit>`). Any edit of a conf, a comment included, changes its sha256
and so withdraws every marker made for it: after that procedure the stage needs `estimate`, `rehearse` and `before`
again before `run` resumes (the queue runs them). A step that has no estimate in the code and reaches 24 CPU-minutes
fails the check (`not_judged_of_judged_size`). A `JUDGE` line names `ingest` or `genecall` only, and a figure under 24
is never judged (DEC-43) while it takes its step out of that list, so a note's figure of a few CPU-minutes for `igr`
or `tapes` gets no line (card A-17: `SPX1`'s note gives 5.2 and 7.6). Two figures for such a stage, from card A-12 (2026-11-21): no
built stage has run its ingest in batches (every stage directory of `$ROOT/runs` holds one `ingest.json` and no
`ingest.pass1-*` or `ingest.batch-*`, *measured*, `find /tmp/if2453/r10/root/runs -maxdepth 2 -name 'ingest*.json'`,
wilkcomp02), so `SPX1`'s will be the first ingest judged as one group of pieces, against the one-process estimate
(card A-17, from the code: the pieces are the one-process ingest's two passes cut across processes, `store.ingest_pass1`
the first pass, `ingest_batch` the second, `ingest_plan` and `ingest_merge` its decisions and tables, plus one more
sha256 of each object in its batch and a process start of about 0.07 CPU-minutes per piece, so the group is expected
within a few per cent of a one-process ingest, not at a multiple of it); and `estimate`'s reading of `SPX1`'s
`genomes.json` (2,829,368 genomes, 404,599,625 bytes, loaded whole as the inputs step loads it) peaked at 1,944.9 MiB
in 26.3 s (*measured*, wilkcomp02, 2026-11-21, `stage_est.write_genomes` in a 16G scope at 2 CPUs, unit `a12-mem`). The thread counts come from the profile: `--threads` and
`--scan-cpus` at most its smaller cap, the unit's quota the cap of the hour less the helpers' 2 (build-stage also holds
the cap of the hour inside, section 2); `T`, `CPUS` and `Q` may lower them. `systemctl --user set-property --runtime
<unit> CPUQuota=300%` lowered a running transient service of `pod_run.sh` from 400% (`CPUQuotaPerSecUSec` 4s to 3s,
the cgroup's `cpu.max` `300000 100000`; *measured*, wilkcomp02, 2026-11-21, unit `zx1-rh-e`).

Run a mode by hand in a small unit of its own, or the whole stage with the queue (it waits for the stages of `AFTER`
and for every build unit of ours in the root to end, stops at once on the stage's `run/FAILED`, then runs the seven
modes and stops at the first that fails or leaves no marker). Its log is `queue.out`, the driver's `driver.log`, both in `/tmp/if2453/stages/<stage>/`:

```bash
mkdir -p /tmp/if2453/stages/v2
systemd-run --user --unit=v2-drv-estimate --collect -p MemoryMax=4G -p MemorySwapMax=0 -p IOSchedulingClass=idle \
  ionice -c 3 nice -n 19 bash "$TREE/scripts/stress/build_stage_pod/stage_driver.sh" V2 estimate
systemd-run --user --unit=v2-queue --collect -p MemoryMax=4G -p MemorySwapMax=0 -p IOSchedulingClass=idle -p TimeoutStopSec=300 \
  -p StandardOutput=append:/tmp/if2453/stages/v2/queue.out -p StandardError=append:/tmp/if2453/stages/v2/queue.out \
  ionice -c 3 nice -n 19 bash "$TREE/scripts/stress/build_stage_pod/stage_queue.sh" V2
```

`TimeoutStopSec=300`: a stop of the queue (or of a driver's own unit) sends TERM, and the driver's trap then stops its
build unit and waits up to about 120 s to see it gone; systemd's default of 90 s would SIGKILL the driver first. A
SIGKILL of the driver or of the queue leaves the build unit running with no guard (no 280 CPU-minute stop, no rate
guard). See whether one runs with `systemctl --user list-units '<stage>-[0-9]*'` (for `V2`: `'v2-[0-9]*'`); if one
does and its driver does not, write a `STOP` file in the data root (build-stage ends at the next step boundary and
publishes nothing of the step it was in), then, if it must end at once, `systemctl --user stop <unit>`. If the user
bus stops answering, the driver gives up after 15 minutes without one readable answer about its unit and writes
`run/FAILED` saying the unit's state is unknown and that it may still be running: look as above.

To cut a release by itself when the stage has passed, `scripts/orchestrator/rel_wait.sh /tmp/if2453/stages/v2 <suite>`
waits for the unit `v2-queue` to end and for every marker of the stage's directory, and holds while a unit `v2-*` or
the build unit of any stage of `stages/*.conf` is active, looking again just before the dry run and just before the
run; `release_train.sh`'s own lock knows those units too.

## A wave of stages

A wave is several stages built one after another. Which stages, and in what order, is the argument list of one script
in the tree (card R-07, audit of 2026-11-25 section 2.1 (2): the first two waves were a loop typed into `systemd-run`,
and when the unit was collected the loop was nowhere):
`scripts/stress/build_stage_pod/stage_wave.sh [--resume-at STAGE --from-mode MODE] LOG STAGE...`. It runs
`stage_queue.sh STAGE` for each stage in the order given (the queue waits for the stages of `AFTER` and runs the seven
modes of "Building a stage"), writes one dated line to `LOG` at each start and end, and reads the data root's `STOP`
file before each stage. It launches nothing through systemd, and it keeps no guard of its own: the guards are the
driver's.

It ends the wave at once, with a non-zero status and one last line that names the stage, the mode and the status, on
any of these, and starts no later stage: a stage or mode that exits non-zero (the wave exits with that status); a stage
that exits 0 but has no `backup/DONE`, or a resumed mode that exits 0 and leaves no `DONE` (status 6); a `STOP` file of
the data root (status 3). A list with a name that is not a stage, a stage twice, no stage, or a `--resume-at` stage that
is not the first of the list is refused with status 2 before anything runs. The directories come from the variables of
the two stage scripts: `STAGE_BIN` (the directory of the scripts), `STAGES_HOME` (`/tmp/if2453/stages`) and
`STAGE_ROOT` (the data root, `/tmp/if2453/r10/root`, whose `STOP` is read).

Launch it in one unit of its own at `nice 19`, the log beside the stages' (the unit name is the wave's name; the stage
names after the log are the whole plan, so put them in a file of the tree or in the note that orders the wave):

```bash
systemd-run --user --unit=r26-11-4-wave-3 --collect -p MemoryMax=4G -p MemorySwapMax=0 -p IOSchedulingClass=idle -p TimeoutStopSec=300 \
  -p StandardOutput=append:/tmp/if2453/stages/r26-11-4-wave-3.out -p StandardError=append:/tmp/if2453/stages/r26-11-4-wave-3.out \
  ionice -c 3 nice -n 19 bash "$TREE/scripts/stress/build_stage_pod/stage_wave.sh" /tmp/if2453/stages/r26-11-4-wave-3.log PL2 PL3 CG1
```

When it stops, read in this order: the last line of the wave's log (stage, mode, status; `systemctl --user status
<unit>` shows the unit's exit status, the wave's own); then `/tmp/if2453/stages/<stage>/queue.out`, the stage's
`driver.log`, and the `FAILED`, `REFUSED` or `STOPPED` file in the mode's directory under `/tmp/if2453/stages/<stage>/`.
A `run/FAILED` stays a stop until a person moves it aside ("Building a stage"); a `STOP` in the data root is removed by
a person, after reading why it was written.

To resume, fix the cause, then launch the wave again from the stage that stopped. The stages already built are left out
of the list (their `backup/DONE` is there). If the stopped stage finished some modes (`ls /tmp/if2453/stages/<stage>/*/DONE`),
name the first mode without a marker: `--resume-at STAGE --from-mode MODE` runs `stage_driver.sh STAGE <mode>` for that
mode and each mode after it, needing each mode's `DONE` before the next, and then goes on to the rest of the list through
the queue. For `V2` stopped after `estimate`, `rehearse` and `before`, with `PL2` and `PL3` still to build:

```bash
systemd-run --user --unit=r26-11-4-wave-4 --collect -p MemoryMax=4G -p MemorySwapMax=0 -p IOSchedulingClass=idle -p TimeoutStopSec=300 \
  -p StandardOutput=append:/tmp/if2453/stages/r26-11-4-wave-4.out -p StandardError=append:/tmp/if2453/stages/r26-11-4-wave-4.out \
  ionice -c 3 nice -n 19 bash "$TREE/scripts/stress/build_stage_pod/stage_wave.sh" --resume-at V2 --from-mode run /tmp/if2453/stages/r26-11-4-wave-4.log V2 PL2 PL3
```

A mode run this way still refuses without the markers before it and with a marker made for another conf; the wave does
not lift that.

When a wave includes a curated replicon or organelle stage whose added files total under 64 MiB (for example `LPL1`,
whose `added_lpl1.tar` was `2,150,400` bytes, *measured*, `wilkcomp02`, 2026-11-28,
`/tmp/if2453/stages/lpl1/driver.log`; card R-25), pass `--setenv=SMALL_BACKUP_DIR=/tmp/if2453/stages/root_backups_small`
to `systemd-run`: the wave passes it to every queue and driver, stages at or above 64 MiB still write to `BACKUP_DIR` on
`/stor/work`, and stages under 64 MiB write `added_<stage>.tar` to `SMALL_BACKUP_DIR` without stopping the wave or
writing under 64 MiB onto `/stor` (AGENTS 7.3); mirror any tar in `SMALL_BACKUP_DIR` to `tower` ("Mirror to tower",
DEC-66 `S-1`).

### What the stages of one wave share (card A-30, DEC-81 (3))

Each wave makes itself a new name (`w` and 16 hex digits from `/dev/urandom`, in its start line; a `STAGE_WAVE` in the
environment is never taken) and passes it as `STAGE_WAVE` to every queue and driver it runs. Only stages run under the
same name share, and only these two checks; every comparison is of recorded facts, a share is logged in the stage's
`driver.log` with what was taken, from which stage and on which equality, and any difference, missing marker or value
that cannot be read runs the full check instead (the log says `not shared` and why):

- `rehearse`: the rehearsal of an earlier stage of the wave is taken when its `rehearse/DONE` says `rehearsal=full`
  and the facts it lists are byte-equal to this stage's: the wave's name; the tree (`realpath`); the code's sha256 (the
  sha256 of the sorted list of `sha256sum` lines of every file under `src/` and `tests/fixtures/micro_s0/` but
  `__pycache__` and `*.pyc`, every file directly in `scripts/stress/build_stage_pod/` (not `stages/`), and `scripts/pod_run.sh`,
  kept in `<stage>/tmp/code.sha256`); the image path and its digest; the profile's sha256; the conf's kind (`DEPTH`,
  `MIN_CONTIG_LEN`, `GENECALL_MODE`, `LIBNAME`, `LIBVER`, `LIBCUT`, `CRISPR`); and the rehearsal's limits (`RH_T`,
  `RH_Q`, `CPU_MAX`, `TMP_MIN_GB`, `START_MIN_GB`, `SCRATCH_MAX_GB`, `MEM`). The taking stage's `rehearse/DONE` holds
  its own conf's sha256 (what `run` checks), `rehearsal=shared from stage <S> (<path>)` and the same facts; a shared
  marker is never taken by a third stage. The code's sha256 is taken again at the end of a full rehearsal: if it
  changed, the marker serves its own stage only.
- `before`: in a wave the snapshot is taken first. The verification of the releases is then taken from the newest
  `<stage>/after/verified.share` or `<stage>/before/verified.share` of this wave (written only after a full
  verification, beside that mode's `listing.all.tsv`, `earlier.sha256` and `manifests.sha256`) when all of these hold:
  that mode's `DONE` is there for the conf the record names; the same root, tree, code sha256, image and digest; its
  `listing.all.tsv` and `earlier.sha256` still have the sha256 it recorded; this `before`'s `listing.all.tsv` (path,
  size and mtime of every file of the root) is byte-equal to it; every line of its `earlier.sha256` (the sha256 of
  every other stage's file) is in this `before`'s; no file of the root is newer than the record; the root has the
  same releases, each manifest with the sha256 recorded. Each `before/verify-<R>.log` then says `not verified here`,
  names the source and carries the manifest hash, which `after` compares as before.
- `after` always verifies every release in full; in a wave it writes the record the next stage's `before` reads.

Not shared, in a wave or not: the inputs' sums, `estimate`, every guard of `run` (280 CPU-minutes, the rate guard,
`/tmp`, scratch), `check`, `backup`, and `FAILED`, `REFUSED`, `STOPPED` and `STOP`. What a shared `before` no longer
proves: that a file outside the stages' partitions (a release's own `release=` files, an archived record) still has
its content when its name, size and mtime are unchanged since the earlier stage's `after`; the stages' files are
hashed again by every `before`.

A resumed wave is a new wave: its first stage rehearses and verifies in full. To turn every share off, launch the wave
with `STAGE_SHARE=0` (`systemd-run ... --setenv=STAGE_SHARE=0 ...`; the wave passes it to every stage); the start line then says `sharing off (STAGE_SHARE=0)` and each stage's log `share: off`. Any value but `1` turns it off.

## Cutting the next release

Releases are rolling (DEC-52, card C-46): a new release is cut whenever at least one stage has been
completed since the last release and no release or stage build is active. One driver,
`scripts/stress/build_stage_pod/release_train.sh` (with helpers `train_plan.py`, `train_est.py`,
`release_saturation.py`, `train_check.py`, and `r50_watch.py`), runs the whole release train from the pod host without a
per-release script.

The two selection rules:

1. **Name (DEC-52):** `r<YY>.<MM>.<n>` from the pod's date and every release already defined under
   `$ROOT/release_def/`, with `n` counted from 1 within the month (`r26.11.1`, `r26.11.2`,
   `r26.12.1`). An explicit `--release` that already exists in `release_def` or `manifests` (or
   `latest`) is refused with exit 2.
2. **Stages (DEC-52, DEC-54):** the latest defined release's stage list (`catalog.release_order`),
   in its exact recorded `release_def` order, followed by every other stage under `$ROOT/runs/stage=*`
   that is complete at its built depth (`called` or `annotated`), ordered by the timestamp of its
   `inputs.json` record. Completeness is checked by `biobox.stage.stage_incomplete` against
   `build-stage`'s own step list (never a copy of it). Any `stored`-only stage (DEC-54) or
   incomplete stage (missing step record, non-zero exit, size-mismatched output, or unfinished
   `.publishing.json` intent file) is named with its reason and left out, never waited for.

Always run `--dry-run` first. It binds the root read-only, writes nothing, and prints the next
release name, the ordered stage list, any excluded stages, one "Clustering:" line (the earlier
release whose clustering card B-49 will reuse, or the estimate and the cut), and the thread plan by the hour:

```bash
ROOT=/tmp/if2453/r10/root WORK=/tmp/if2453/c46/train_next TREE="$TREE" \
  bash "$TREE/scripts/stress/build_stage_pod/release_train.sh" --dry-run
```

What the dry run does not print (card R-16, found by reading `train_plan.py` `format_plan`, 2026-11-26): the
clustering method, and the cost of a hybrid method. Its "Clustering:" figure is `stage.cluster_cpu_min`, the cascade's
cost law applied to the protein count, whatever `CLUSTER_METHOD` is, so at 265 M proteins it prints a number of about
120,000 CPU-minutes (*derived* by the review of 2026-11-26, section 6.7) that the hybrid train does not run; do not
compare it with the 36,570 CPU-minutes the hybrid plan is priced at (DEC-77, *derived*). The method is passed to the
planner (`--cluster-method`) and is stored in `$WORK/plan.json` (key `cluster_method`); the hybrid estimate is
`$WORK/estimate/before.json` (key `cluster_method` again), which `run` writes after the plan and the verification of
the earlier releases, so it can be read only once the launch is under way. What the dry run does print and what to read
in it, before a launch:

- `Next release:` the name you expect (`r26.12.<n>` in December, DEC-81 (7)).
- `Stages (<k>):` the earlier release's stages in their recorded order, then the new ones; `<k>` is the number you
  expect. `Excluded stages: none`; any stage named there is left out of the release (stop and ask the PI).
- `Action:` a first launch (`cut`). Stop at `resume`, `refused` or `noop`: a `WORK` that is not fresh, a release left
  unfinished, or nothing new to cut.
- The `Clustering:` line: for a first release with a hybrid method no `REUSE`, and in `cut=` the keys `part_cpu_min`
  (240.0) and `one_process_cpu_min_max` (20000.0) and no `parts` key. A `parts` key means a forced count (below): stop.

If zero new stages are complete since the latest release, `release_train.sh run` exits cleanly
without cutting a duplicate release. Pass `--same-stages` to cut a release over the same stages after adding a feature
producer or library (DEC-52 (3)); clustering is then reused automatically via card B-49, and only when the new plan's
cut equals the earlier release's, so give `--parts` only if that release was cut with a forced count (`r26.11.3` was
not):

```bash
ROOT=/tmp/if2453/r10/root WORK=/tmp/if2453/c46/train_next TREE="$TREE" \
  bash "$TREE/scripts/stress/build_stage_pod/release_train.sh" --dry-run --same-stages
```

**No `--parts` for a release of real size (DEC-82 (5), (7)).** `--parts K` (or `PARTS=K`) is handed to `build-stage` as
`--cluster-parts K`, which forces K parts for every call in place of the part budget: the plan's cut then holds `parts`
and no `part_cpu_min` (`stage.py` `_cut_args`, lines 2429 and 2430; `l2/cluster.py` `_plan_cut`, line 1443). Both
exemptions read `part_cpu_min` and find none: DEC-29's one-process call is decided against it (`l2/cluster.py` lines
1785 to 1787, "A forced count is never DEC-29's case") and DEC-77's shared-index `createindex` is exempt only under it
(line 1719, which returns nothing without it). With `--parts 24` the 24 parts of NR50 step 1 would each rebuild the
k-mer table of about 95 M targets, about 330 CPU-minutes each (*derived* by the review, section 6.6), over the 280
CPU-minute guard, and the one-process `createindex` would be ended at 280 (*inferred* from the code by the same review). A
forced count is for fixtures and trials only (the rehearsal forces `--parts 2` on three small genomes); a value below 1
is refused. `r26.11.3` was launched without it, and so is every launch below.

**The order before a launch of the release train** (DEC-82 (4), (5), (6)):

1. The rehearsal with the method you will launch is in hand. For `hybrid-b1` it passed on `wilkcomp02` on 2026-11-26
   (*measured*: unit `train-rh-hybrid`, `WORK=/tmp/if2453/c46/rh_hybrid`, the lines "rehearsal: OK ..." and "checks: all
   pass"); it is run again only if the code changed since. Command, for the record:
   `WORK=/tmp/if2453/c46/rh_hybrid TREE="$TREE" CLUSTER_METHOD=hybrid-b1 bash "$TREE/scripts/stress/build_stage_pod/release_train.sh" rehearse`
   (small units of at most 4 threads and 8 GB; needs a quiet pod). It proves that a hybrid release is cut after a cascade
   one, verified, packed and reused; it never reaches DEC-29, DEC-77, pruning at size or the space guards.
2. A fresh `WORK`: a directory that does not exist (the dry run and the launch name the same one; a `WORK` that has a
   `plan.json` is a resume, above):

   ```bash
   test ! -e /tmp/if2453/c46/train_next
   ```

3. `--dry-run` with that `WORK` (the command above), read as listed there.
4. The space check. `/tmp` carries the scratch, the release files and the pack on one disk, and the pack build has no
   free-space guard (`release_train.sh` lines 824 to 835, run outside `r50_watch.py`), so a shortage there is `ENOSPC`
   and not a clean stop:

   ```bash
   df -B1G /tmp
   ```

   The review's figures for `r26.11.4` (`planning/measurements/2026-11-26_dec77_review.md` section 6.5), all its
   estimates and not measurements: scratch 230 to 280 GB above `TMP_MIN_GB=100`, so 330 to 380 GB free at the start
   (*estimate*); release files about 113 GB (*derived*: `r26.11.3`'s 43.7 GB times 2.59); the pack about 210 to 230 GB
   (*derived*: 89.0 GB times 2.39 to 2.59). The release files and the pack come after the clustering has pruned its
   scratch, so the scratch and those two need not be on disk together, but do not start where the free space is below
   the scratch figure, and the train itself refuses below `START_MIN_GB=250`. Free was 426 GiB at 13:20 on 2026-11-26
   (*measured*, `df -B1G`, by the review) before the stages still to build, which add perhaps 100 GB (*estimate*).
5. If the space is short, retire eligible rolling releases oldest first through `bio-box release retire` only, with the
   tar and `tower` checks of "Retiring an old release" (section 9), never a signed `rS` release (DEC-66, DEC-83,
   DEC-98 (1), card A-34); record each retirement in `STATUS.md` with the command, the tar and both sha256 values.
   `--keep-latest 1` (DEC-83 (3)) retires the second-newest rolling release before a release train while leaving the
   newest published release hot; `--keep-latest 0` (DEC-98 (1)) retires even the newest published rolling release during
   stage-build waves once its worked examples (`AGENTS.md` section 5.7) have passed and its `added_<release>.tar` is
   sha256-verified on both `/stor/work` and `tower` (`train_est.py` streams `removed_plan_files` from
   `archived/release=<R>.json`'s recorded tar via read-only `BACKUP_DIR` when calibrating the next train). Check
   `df -B1G /tmp` again.
6. Only then launch.

To cut the release on the pod, launch `release_train.sh run` in a small host-side driver unit. It
checks `$ROOT/STOP`, active build units, and `/tmp` free space; checks the search pack's part plan at
`PACK_PARTS` (default `48`) with the estimator that `pack build --parts` refuses with, over the plan's stages or, once
it is published, the release's manifest (card A-41: a planned process over 80% of the profile's
`cpu_min_per_process` stops the launch in its first minute, before any verify, with the refusal `pack build` would
give, which names the `--parts` that fits; relaunch with `PACK_PARTS` set to it); verifies every earlier release and
snapshots the root listing; estimates the release; runs the release steps through `build-stage` and
`run-step` inside the pinned runtime image by digest with the 280 CPU-minute process guard, free-space
and scratch guards, and the DEC-43 / DEC-53 / DEC-64 rate guard (steps estimated at 24 CPU-minutes or
more: over 1.50 of the estimate stops the unit at once; over 1.20 and at or under 1.50 is recorded under
`recorded_over_20pct` without stopping, as more than 20% under is; the ratio compared with 1.50 is the reported
three-decimal one); runs
`release verify` on the new release and every earlier release (checking unchanged manifest hashes);
builds the search pack in parts (card W-35), whose last process verifies it and writes `pack_verified.json`
(card W-19), and runs `pack verify` again only when that record does not name the pack id the build printed (card
A-41; the same holds for the copy published into the host profile's pack directory); runs `scripts/release_examples.sh`; runs `scripts/stress/build_stage_pod/release_saturation.py measure`
(card A-33, DEC-86 (1): complete-ORF NR50 family and strand-canonical syntenic adjacent NR50 pair
saturation curves, Good–Turing coverage `C_hat`, Chao1 richness, and `k >= 3` / `k >= 5` marginal yields
at up to 4 threads in a 16 GB read-only scope, writing `$WORK/saturation.json` and
`$WORK/saturation/saturation.txt`); and writes `$WORK/root_added.tsv` (size and sha256 of every file
added to the root, for the `/stor/work` durable tar backup) and `$WORK/announcement.md` (including the
concise saturation summary line via `train_check.py --saturation-summary`). It never deletes or moves
anything of an earlier release.

The release verifies, before and after the build, run at once (card A-41): at most `VERIFY_JOBS`, by default the live
thread allowance (`biobox.runstep`; without `--no-live-cpu`), else the profile's cap for the hour, divided by 2 (each
verify runs in a 200% scope), at least 1 and at most the number of releases. `$WORK/driver.log` gets one
`verify <release> (<root>): exit <n>: ...` line per release in the order of the releases once all have ended, and any
failure stops the launch as a serial verify did.

**The clustering method (DEC-77; cards B-71, B-72, A-27).** `release_train.sh` clusters with
`CLUSTER_METHOD` (or `--cluster-method`), whose default in the train is `hybrid-b1`: for NR90 the linclust step
of `mmseqs cluster` (its ten calls, with `--spaced-kmer-mode 1`, `--alignment-mode 3` and `--comp-bias-corr 0`;
not a plain `mmseqs linclust` call, DEC-78), then a two-step cascade (`-s 1,2`) for NR50. The other methods are `cascade` (the method of every release up to
`r26.11.3`, and the default of `bio-box build-stage --cluster-method` and `bio-box release cluster plan`),
`hybrid-a` and `linclust`. The method is in the plan (`PLAN_FORMAT = 2`, key `method`); a resumed train keeps
the method of its first launch, and a release never reuses the clustering of a release made with another
method. `--dry-run` does not print the method (card R-16, above); it is in `$WORK/plan.json` and `$WORK/estimate/before.json`
once `run` has started. With a hybrid method the finish is two steps
(`cluster.finish.nr90`, `cluster.finish.nr50`), and intermediates of MMseqs2 that no later step reads are
removed from the scratch as soon as the step after them is recorded (`clean_consumed`; the removals are
listed in `<work dir>/.pruned.json`). The train's guards default to `TMP_MIN_GB=100` and `START_MIN_GB=250`;
since card A-42 (DEC-103, amending DEC-77 (4)) an unset `SCRATCH_MAX_GB` is set when the build unit is launched to the
free space of `/tmp` plus the scratch already there (a resume's), less `TMP_MIN_GB`, and `driver.log` says it in a
`scratch guard:` line; an explicit value wins. A `cluster_uid` is made from a cluster's members and the level's parameters and does
not contain the method: a cluster whose members are the same keeps its `cluster_uid` across methods, and the
share of clusters whose members change with the method is measured in
`planning/measurements/2026-11-24_c38c_linclust_vs_cascade.md`. The first release train with a hybrid method
(`r26.11.4`) was held for the PI's review of the three cards (DEC-77 (5)); he signed it on 2026-11-26 (DEC-82), on the
conditions that the rehearsal has passed, the dry run shows what is listed above and `df` shows the space.

Launch, once the steps above are done. No `--parts`, and no thread settings: since card A-42 (DEC-103) the train takes
them from the host profile. `T` and `CPUS` (build-stage's `--threads` and `--scan-cpus`) default to `min(18, the
profile's smaller cap)`, 18 on `wilkcomp02` and on OCI, from the profile only, so a resume at another hour launches
the same command; do not pass 80 threads a part for clustering (the parts then pass 280 CPU-minutes, STATUS W1, W3).
`J` (`--scan-jobs`) is passed only when set: without it build-stage runs cluster parts as many at once as the
allowance admits at each launch (2 x 18 by day and 3 x 18 at night on `wilkcomp02`, less ours elsewhere; 4 x 18 on
OCI, *derived*: the cap // 18). `Q`, the build unit's CPU quota, defaults to the profile's larger cap (56; 72 on OCI),
and the pack's jobs and the examples' threads to the live allowance, else the hour's cap (DEC-103, amending DEC-75
(1)'s 16 by day and 24 at night). `r26.11.4` ran with the earlier defaults `T=18 J=2 CPUS=18 Q=40` (DEC-82 (5)). The
`WORK` is the one the dry run used; the log directory is made first because `systemd-run` does not make it:

```bash
mkdir -p /tmp/if2453/c46/train_next
```

```bash
systemd-run --user --unit=c46-driver-run --collect -p MemoryMax=4G -p MemorySwapMax=0 -p IOSchedulingClass=idle \
  -p StandardOutput=append:/tmp/if2453/c46/train_next/driver.out \
  -p StandardError=append:/tmp/if2453/c46/train_next/driver.out \
  ionice -c 3 nice -n 19 bash "$TREE/scripts/stress/build_stage_pod/release_train.sh" run \
  --root /tmp/if2453/r10/root --work /tmp/if2453/c46/train_next
```

Use another `--unit` name if `c46-driver-run` is still known to `systemctl --user`. To watch it: `systemctl --user status
c46-driver-run`; `tail -n 20 /tmp/if2453/c46/train_next/driver.log` (the driver's lines, with `FAILED:` on a stop);
`ls /tmp/if2453/c46/train_next/run/*/` for each unit's `rates.jsonl` and `guard.jsonl`; and in the first hours
`/tmp/if2453/c46/train_next/estimate/before.json` (the hybrid estimate and its method), the first `.cut` run records
and `scratch_peak`, which the dry run and the rehearsal cannot show (the review, section 7). `$WORK/DONE` is the success
marker. `df -B1G /tmp` shows the space as the clustering runs.

**After a guard stop.** When the rate guard stops the unit (`FAILED: rate guard >20% over estimate` in
`$WORK/driver.log`; each check's line is in `$WORK/run/<unit>/rates.jsonl`), the root is left at its last published
step and nothing is resumed until the PI decides. Report the records in `over_20pct` (step, CPU-minutes, estimate,
ratio) as an open item in `planning/tasks/STATUS.md`. A guard stop is lifted only by the PI's word, written as a
decision row in `planning/DECISIONS.md`; a general "continue" is not that word. If the PI accepts the records, the
orchestrator's one commit adds the row and an entry to `ACCEPTED` in `train_est.py` (card A-13):
`Accept("<release>", "<step pattern>", <greatest ratio>, "DEC-<n>")`, where the release is named exactly, the step
pattern is matched with `fnmatchcase` on the step's whole name (for example `cluster.nr50.20.align.part-*`), and the
greatest ratio is over 1.50 and at most 1.60 (DEC-55's, the largest the PI has accepted); since DEC-64 a step at or
under 1.50 goes on without an entry, and DEC-61's entry, made before it with a bound of 1.50, is kept as its record
(the one entry allowed that bound; it accepts nothing the rule does not already pass). The record is then
reported under `accepted_over_20pct` with the row's name, stays in `outside_20pct` for the measurement note, and does
not stop the train; any record above the bound still stops it, its row naming the entry under
`accepted_bound_exceeded`. Where two entries match one step, the tighter bound decides. A malformed table (a bound
outside that range, an empty or wildcard-only pattern, a decision not written `DEC-<n>`, a release and pattern named
twice) makes `rates` exit 3, so the train stops rather than run unguarded. No flag, shell variable or file adds an
entry; `tests/r1/test_a13_train_accepted.py` checks that every entry's row exists. Run
`train_est.py rates` by hand, read-only, as `release_train.sh` runs it, to see that the stopped release now exits 0,
then resume with the same `release_train.sh run` from a tree that carries the commit: the published steps are skipped.

Resuming (cards A-15, A-20). Rerun `release_train.sh run` with the same `WORK`, `ROOT`, profile and options (`--parts`, and
`T`, `J`, `CPUS` if the first launch set them; unset ones are taken from the first launch's `launch` line in
`driver.log`, card A-42) as the first launch, after `--dry-run` with the same ones says
`Action: resume <release> (<k> run records published; unit <n>)` and "the same as the first launch's". The train
treats a run as a resume when `$WORK/plan.json` names a release that (1) has run records (or a run-step intent) under
`runs/stage=<release>/` and no manifest, and the plan names it again with the same stages and earlier releases (or,
once the cluster step has written its `release_def`, names the next release with that one as the latest and nothing
new), or (2) already has its manifest published but `$WORK/DONE` does not record that release (for example after a
post-build failure in `pack`, `release_examples.sh` or `train_check.py`) and no new complete stage has appeared since
(if a new stage has appeared, the train refuses until that release is finished in `$WORK`). A resume keeps the first
launch's `before/listing.tsv`, `before/verify-*.log` and `estimate/before.json` (they
were taken before anything of the release was written: `root_added.tsv` is computed from that listing, and the rate
guard judges against that estimate), verifies every earlier release again into `$WORK/resume-<n>/` and fails unless
each manifest hash equals the first launch's (card A-41: not when the release's manifest is already published; the
verify after the build, into `$WORK/after/`, then checks every earlier release once against the first launch's hashes),
and launches the first launch's `build-stage` command, checked against
its `launch` line in `$WORK/driver.log`, with the same profile copy. On a resume, if a verified search pack
(`pack_verified.json`) already exists on disk for the release and `pack verify` passes, `pack build` is skipped. When
cutting into the real root (`ROOT == REAL_ROOT`), once the pack verifies under `$WORK/tmp/packs`, the train publishes
it into the host profile's pack directory (`<profile.tmp>/packs/release=<R>/<pack_id>`, via `cp -al` into a dot-temp
sibling and `mv -n`, never overwriting an existing pack), verifies it with `--profile "$REALPROF"`, and refreshes
`$WORK/after/releases.txt` with `--profile "$REALPROF"`. It refuses, launching nothing, when any of those
files is missing, when the command or the profile copy would differ, and when the plan names another release or other
stages while this `$WORK`'s release is unfinished (both are named); a fresh `$WORK` is refused while the root holds
run records of a release with no `release_def` and no manifest. The unit is `<prefix>-rel-<n>` and the pack
`<prefix>-pack-<n>`, numbered past every unit recorded under `$WORK/run/` and `$WORK/logs/`: `pod_run.sh` appends to a
unit's log, so a reused name would show the watch the old unit's exit line. The resumed unit's guard state is its own
`$WORK/run/<unit>/` (its `since`, `scratch_peak`, `rates.jsonl`, `guard.jsonl`); the scratch it measures is the same
`$WORK/tmp/scratch`, which a resume needs: the clustering's finished steps are read from there. A first launch that
published nothing is launched again as a first launch, under a new unit name.

### Release diversity figure (required at every release closeout)

At every release closeout, once the new release passes `release verify`, `c35_check.py`, and worked examples:

1. Update [`planning/measurements/release_diversity.json`](planning/measurements/release_diversity.json) (schema 3; card
   A-31's note `planning/measurements/2026-11-27_release_diversity.md` §7 says how): the release's stages move to
   `state: "released"`, its record gets `status: "released"` with `stored_bases`, `proteins`, `nr50`, `nr90`, each with
   its label and source; run `plot_release_diversity.py root --root /tmp/if2453/r10/root --out <audit.json>` read-only on
   the pod and copy its values into the `audit` section; add the stages' `c35_check.py` yields to `stage_novelty`.
2. On the pod, in the image, one thread, with the tree mirrored to `$TREE`: `python $TREE/scripts/plot_release_diversity.py
   fill`, then `check` (exit 0 with `checks: all pass`), then

```bash
python $TREE/scripts/plot_release_diversity.py render \
  --out $TREE/planning/measurements/<YYYY-MM-DD>_release_<REL>/source_diversity_<REL>
```

   and copy the `.png` and `.svg` back with `scp`. Nothing is rendered on the laptop (AGENTS §5.5).
3. Visually inspect the rendered `.png` for label clarity and zero overlaps, then link/embed it in
   `planning/measurements/<YYYY-MM-DD>_release_<REL>.md` and present it with the release announcement.
4. Update the saturation curve history and figure (card A-33, DEC-86 (1)): `release_train.sh` already wrote
   `$WORK/saturation/saturation.json` and `$WORK/saturation/stats.json`. On the pod, in the image, one thread,
   insert the release's labelled numbers into [`planning/measurements/release_saturation_history.json`](planning/measurements/release_saturation_history.json),
   verify every label, source, and derived formula (`checks: all pass`), and render the 4-panel saturation figure:

```bash
python $TREE/scripts/stress/build_stage_pod/release_saturation.py history \
  --data $TREE/planning/measurements/release_saturation_history.json \
  --add $WORK/saturation/saturation.json --stats $WORK/saturation/stats.json \
  --host wilkcomp02 --date <YYYY-MM-DD> \
  --command "release_saturation.py measure --root /tmp/if2453/r10/root --release <REL> --earlier <PREV>" \
  --set-collector --check
python $TREE/scripts/stress/build_stage_pod/release_saturation.py render \
  --data $TREE/planning/measurements/release_saturation_history.json \
  --out $TREE/planning/measurements/<YYYY-MM-DD>_release_<REL>/release_saturation_<REL>
```

   Copy the `.png`, `.svg`, and updated `release_saturation_history.json` back, visually inspect the `.png` for
   zero overlapping labels, and link it in the release measurement note alongside the diversity figure.

## Mirror to tower

The durable tars, and later source archives, get a second copy on the PI's NAS `tower` (card C-49; the design and
what may live there: `planning/design/C-49_tiers.md`). The pod cannot reach `tower`, so this runs **on the laptop**, at
home, and streams each file pod to laptop to `tower` with nothing landing on the laptop.
`scripts/orchestrator/relay_to_tower.sh` takes the source directory on the pod, the destination on `tower`, and a list
of `<path><TAB><sha256>` lines or a `SHA256SUMS` file. A file already in place on `tower` is skipped and never
overwritten; each copy goes to `.<name>.partial`, `tower` hashes the stream as it arrives, and the file is moved into
place only when that hash equals the list's and its size the pod's. It ends by writing or extending `SHA256SUMS` on
`tower` and exits 1 if any file failed. Nothing on the pod is written. Hosts and the key come from `BIOBOX_POD`,
`BIOBOX_POD_JUMP` (off campus, as section 8), `BIOBOX_TOWER` (default `root@tower`) and `BIOBOX_TOWER_IDENTITY`
(default the laptop's `~/.ssh/id_ed25519`); `--help` lists the rest.

Each backup tar is mirrored the day it is written, with the line of its sha256 (the release train's or the stage
driver's record). Look first, then run it under `caffeinate` so the laptop does not sleep:

```bash
export BIOBOX_POD_JUMP=if2453@wilkcomp03.ccbb.utexas.edu
printf '%s\t%s\n' added_r26_11_1.tar 34db81c42aee3f832620375cebaf79ded57b2bdc20a9103faec9b2b97b7a04a4 > "$HOME/relay_r26_11_1.tsv"
bash scripts/orchestrator/relay_to_tower.sh --dry-run /stor/work/Wilke/if2453/all-the-data/root_backups /mnt/user/research-bulk/bio-box/root_backups "$HOME/relay_r26_11_1.tsv"
caffeinate -i bash scripts/orchestrator/relay_to_tower.sh /stor/work/Wilke/if2453/all-the-data/root_backups /mnt/user/research-bulk/bio-box/root_backups "$HOME/relay_r26_11_1.tsv"
```

To check, read the log's last lines (`~/.local/state/bio-box/relay_to_tower.log` unless `--log` names another): `DONE:`
or `ENDED WITH FAILURES:`, and one `OK:` line per file with its bytes, seconds and MB/s. To check a file already on
`tower` again, run the same command with `--reverify`: it reads each file back on `tower` (about 10 MB/s per file,
measured while two copies ran, card C-49) and adds the ones that match to `SHA256SUMS`. After a stop or a failure run
the same command again: files in place are skipped, a `.partial` is removed and its file copied again from the start.

How long: one stream measured 9.70 MB/s (821,764,096 bytes in 84.75 s; laptop, 2026-11-20, card C-49), so about 2.9
hours per 100 GB (*derived*). Two streams shared the link at about 8.3 MB/s together (*derived* from the first
mirror's log), so `--streams` stays at 1. The first mirror, the root's seven tars (106,785,105,920 bytes), ran with
the script's predecessor (`scp -3`, then a read-back on `tower`; its log: `planning/measurements/2026-11-20_tower_relay.md`);
the script itself, hashing on arrival, has not yet been run on the real hosts (its tests run in section 8's image with
stub `ssh`: `tests/r1/test_relay_to_tower.py`), so record its first rate in that note.

## Idle-capacity backfill on OCI

On the OCI instance only (DEC-109 (5): never on the pod), `scripts/oci/backfill_run.sh` scans built stages with Pfam
`39.0` into the backfill root on the cores the build leaves idle: it checks the host and the HMM, starts the gate's
controller, then the driver in the backfill slice (card B-86f). What it checks, its units, `stop` before Terminate and
the relay of the backfill root: `oracle-compute.md` §8.5 and `scripts/oci/README.md` ("The backfill"). The driver it
starts, and the read-only view of its queue (run in the image, as section 0 sets it up):

```bash
bio-box backfill run --profile "$PROFILE" --root "$ROOT" --side "$SIDE" --library pfam 39.0 "$HMM" gathering --rate-factor 1.574 --cpus 4 --jobs 8
bio-box backfill status --profile "$PROFILE" --root "$ROOT" --side "$SIDE" --library pfam 39.0 --rate-factor 1.574
```

Do not run the driver by hand: outside a unit of the profile's `backfill_slice` it refuses, and without the controller
nothing keeps it off the build's cores. Start it with `bash scripts/oci/backfill_run.sh start` (after `check`).

## 7. Search

The search path writes nothing under the data root (card W-03): a user who can read a release may
not be able to write its root. The search pack and the runs live outside the data root, under the
profile's `tmp`:

- the pack of release `R`: `$BBTMP/packs/release=<R>/<pack id>/`, one per host (a pack is a cache
  of a release, shared by every user). `$BBTMP/packs` (real: `/tmp/if2453/bio-box/packs`) is the
  host's one pack directory (card W-22): `pack`, `search`, `nbr` and `releases` find a release's pack
  there with only `--profile`. Only a `pack build` that makes a pack writes into it, so it may be
  read-only for everyone but its builder: `pack verify`, a `pack build` that finds the pack already
  built, and every search write nothing there (their scratch goes to `$BBTMP/search/$USER/work`), and
  a `pack build` that cannot write it exits 2;
- the runs: `$BBTMP/search/$USER/runs/run=<run id>/`, one directory per user; each running run's
  pending record is `$BBTMP/search/$USER/runs/pending/run=<run id>.json`, removed when the run closes
  (card W-20; the closed run's own record, `run.parquet`, then answers `status` and `cancel`);
- the runs' work directories: `$BBTMP/search/$USER/work/<run id>/`, removed when the run closes.

Every `pack`, `search` and `nbr` command below passes `--profile "$PROFILE"`, which gives these
directories. `scripts/pod_run.sh` does not export `BIOBOX_PROFILE`, and the `bio-box` function of
section 0 does not either, so a command without `--profile` falls back to `/tmp/atd/packs` and
`/tmp/atd/search`, which are not ours. In place of `--profile`, name the directories: `--pack-dir`
(pack, run, hits, nbr), `--runs` (run, status, cancel, hits, nbr) and `--work` (run). A directory
under the data root is refused before anything is read.

Search commands that run for more than a moment go through `scripts/pod_run.sh`, so they run in a
capped unit.

**Pack.** Build the search pack of a release once. `--model` is `<library>-<version>=<HMM file>`,
once for each domain library of the release; it is optional, and a release with no domain library
(the 10 Gbp release `rN.1` has none) is built without it. A search seeded by an HMM file or by
sequences needs no model in the pack. A second build from the same inputs finds the pack
and changes nothing; a pack is never overwritten. A search whose pack is missing exits 2 and names
the `pack build` command. `pack verify` re-reads every file of the pack and writes nothing into the
pack directory; it sorts the release's protein uids in `$BBTMP/search/$USER/work/.verify-*`, removed
when it ends (card W-22).

```bash
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --bind /tmp/if2453 --env PYTHONPATH="$PYTHONPATH_POD" w13-pack pack build --root "$ROOT" --release rC6.1 --model test-1="$WORK/inputs/lib.hmm" --profile "$PROFILE"
bio-box pack verify --root "$ROOT" --release rC6.1 --profile "$PROFILE"
```

**A large release: the pack in parts** (card W-35). Before any work `pack build` prints its estimate in
one process (a line `release <R>: estimate ... CPU-minutes in one process for ... genome bases`), from
the release's genome bases and `protein_seq` rows at the rates in `src/biobox/search/pack.py`. Above 80%
of the profile's `cpu_min_per_process` (240 of 300) it is refused, exit 2, and the message names the
`--parts` that fits: `rN.3` (12,276,916,069 genome bases) fits one process at an estimate of 93.0
CPU-minutes, `rM.2` (52,132,698,276 bases) does not at 386.9 (the counts measured and the estimates
derived by `pack build` on wilkcomp02, 2026-11-14; `planning/measurements/2026-11-14_pack_build_in_parts.md`). With `--parts N` the build runs as separate processes, each estimated and
checked against the same 240 before any work: `unique` (all proteins), N ranges of contigs for each of
`igr` and `dark_orf`, then one last process that merges their sorted runs into the pack. The pack is the
one-process pack byte for byte (same pack id). At most `--jobs J` parts run at once, one thread each,
and each launch waits while the thread allowance of the hour (section 10) is smaller; every part runs
under the unit's memory cap at nice 19. Count J against the account's total cap.

```bash
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --mem 48G --threads 16 --bind /tmp/if2453 --env PYTHONPATH="$PYTHONPATH_POD" w35-pack pack build --root "$ROOT" --release rM.2 --model pfam-38.2="$PFAM" --profile "$PROFILE" --parts 8 --jobs 16
```

The log has one line per part as it ends (`part <name> done: ... CPU-minutes (estimate ...), wall ...,
peak RSS ...`). The parts' runs are in `$BBTMP/scratch/pack/release=<R>/<key>/` (`--work` names another
base, outside the data root and on the pack directory's file system); the pack directory sees only the
last process's rename. `STOP` in the data root stops launches between parts (exit 75). The same command
again runs only the parts without output, then the last process, and removes the work directory once the
pack is in place. A part stopped by a signal removes its own temporary directory; what a killed part
(SIGKILL) left, a dot-named `.<part>.tmp-*` or `.building-*` there, the next call removes. To give up on
a build in parts, remove `$BBTMP/scratch/pack/release=<R>/<key>/` by exact path when no `pack build` of
that release runs.

**Recipe.** A YAML file; its format is in the docstring of `src/biobox/search/recipe.py`. A recipe
without a positive control is refused. Appendix B writes a fixture recipe.

**Run.** Pass `--profile` so the run takes the profile's thread cap, nice and memory cap, and
refuses to start uncapped. `--cpus` and `--mem-gb` may only lower what the profile allows. Pass
`--wait`: the run then runs in the unit's main process, which keeps the unit alive until the run
closes.

```bash
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --bind /tmp/if2453 --env PYTHONPATH="$PYTHONPATH_POD" w13-search search run "$WORK/recipe.yaml" --root "$ROOT" --release rC6.1 --profile "$PROFILE" --wait
```

As soon as the run is pending, the log `$BBTMP/logs/w13-search.log` has the line
`search run: <run id> running; pending record <path>`. Set `RUN` to that run id. The log ends with
the run id and its status, then `pod_run: w13-search exited 0` (`exited 1` when the status is not
`ok`). To choose the id yourself, add `--run-id` and 32 hex digits.

`search run` without `--wait` inside a `pod_run.sh` unit is refused (exit 2); the log says to add
`--wait`. The reason is what `systemd-run --collect` starts: a transient service, which ends when
its main process exits, and systemd then stops every process left in the unit's cgroup
(`KillMode=control-group`, from `systemctl --user show -p KillMode <unit>`). A detached runner
cannot outlive the command that started it: before card W-13 such a run ended
`failed: runner exited without closing the run` (measured, wilkcomp02, 2026-11-10, card C-06).
`pod_run.sh` sets `BIOBOX_POD_UNIT` to the unit's name, and that is how `bio-box` knows it is in a
unit.

**Status.** `search status` reads the run's pending record while it runs and its record once it has
closed. Run it from any shell of this account:

```bash
systemctl --user status w13-search --no-pager
RUN=77e72f990d18af9b0e4420807244e2e3
bio-box search status "$RUN" --root "$ROOT" --profile "$PROFILE"
```

The status line is JSON. While the run runs it is `{"run_id": "...", "status": "running"}`. Once it
has closed, `status` is `ok`, `failed`, `stopped`, `oom`, `timeout` or `output_cap`, with `error`,
`rounds`, `final_round` and `stop_reason`. A runner that was killed without closing its run (SIGKILL,
a reboot) reads as `failed` with `runner exited without closing the run`.

**Cancel.** From any shell of this account:

```bash
bio-box search cancel "$RUN" --root "$ROOT" --profile "$PROFILE"
```

It sends SIGTERM to the run's runner (the process its pending record names, and only while that
process holds the run's lock). The runner ends the worker and records the run as `stopped` with the
error `cancelled`. It prints nothing and exits 0. For a run that has already closed it exits 0 and
says on stderr that the run is closed; a run id that never existed is refused (exit 2). The unit's
log then ends with `<run id>` and `stopped`, then `pod_run: <unit> exited 1`.

Stopping the unit does the same: `systemctl --user stop <unit>`. Its log then ends with
`pod_run: <unit> received SIGTERM` and `pod_run: <unit> exited 1`.

**Hits and neighbourhoods.** All of these read the release the run ran against.

```bash
bio-box search hits "$RUN" --root "$ROOT" --profile "$PROFILE"
bio-box search hits "$RUN" --root "$ROOT" --profile "$PROFILE" --format tsv --out "$WORK/hits.tsv"
bio-box search hits "$RUN" --root "$ROOT" --profile "$PROFILE" --format faa --out "$WORK/hits.faa"
bio-box nbr "$RUN" --root "$ROOT" --profile "$PROFILE" --window 5g --format tsv --out "$WORK/nbr"
bio-box nbr summarize "$RUN" --root "$ROOT" --profile "$PROFILE" --window 5g --by pfam,nr50
bio-box export proteins --root "$ROOT" --release rC6.1 --out "$WORK/proteins.faa"
```

`search hits` without `--format` prints the kept hits as a table (`--json` for JSON) and says on stderr
how many rows it shows of how many (`--top_n 0` shows all). `nbr summarize --by pfam,...` on a
release with no domain library says so on stderr and leaves the `pfam` level out. Strand is `+1` or
`-1` in every table, coordinates are 0-based and half-open, and the offsets of `neighbors.tsv` are
relative to the anchor's strand (card W-20; `search hmm` writes these and every column's meaning into
`README.txt`; `tier` is a column of `hits.tsv` only when the release has tiers, none has yet; its last two columns,
`stage` and `kind`, give each gene's build stage and its genome's kind, card W-23).
`--format tsv`
is one row per gene; `--format faa` is one record per protein, named by protein uid. `nbr ...
--format tsv --out DIR` writes one file per anchor locus. `nbr summarize` counts families and
clusters around the anchors. `export proteins` needs the release's manifest; it reads the root only
and takes no `--profile`. Every one of these given `--out` prints one stderr line per file it wrote,
`wrote PATH: N rows` (`sequences` for FASTA, `records` for JSON lines, `N tables, M rows` for a
directory of locus tables; card W-23).

**What a root holds, one sequence, and SQL** (card W-23). `releases` prints one line per release
of the root (a manifest or only a `release_def`): stages, depths (`catalog.stage_depths`, card C-38a),
genomes, contigs, distinct proteins, domain libraries, ncRNA producers, whether it has the lookup tables
of cards B-27 and B-39, and with `--profile` (or `--pack-dir`) its pack. `seq` prints proteins by uid (`--protein`, several, or
`--proteins-file`) or one stretch of a contig (`--contig` by accession or contig uid, `--strand -1`)
as FASTA, read by key, never by exporting the release. `sql` runs SELECT statements on the release's
catalog through `open_catalog` on a read-only connection (external access off, only the release's and
the runs' files readable; `COPY ... TO`, `CREATE`, `ATTACH`, `SET` and the like exit 2), with DuckDB's
temporary files in a scratch directory under the profile's `tmp`, and prints on stderr the row groups
each statement read; `--runs` (or the profile) attaches runs of the release.

```bash
bio-box releases --root "$ROOT" --profile "$PROFILE"
bio-box seq --root "$ROOT" --release rC6.1 --protein 0123456789abcdef0123456789abcdef
bio-box seq --root "$ROOT" --release rC6.1 --contig NC_001416.1:201..1000 --strand -1
bio-box sql --root "$ROOT" --release rC6.1 --profile "$PROFILE" -e "SELECT key, value FROM catalog_info"
```

**Anchors from a file, and finding a gene** (card W-18). `nbr` takes a long list of protein uids from a
file, one uid per line (blank lines and `#` lines are skipped), in place of the comma-separated
argument; `find` prints the genes an accession or a protein uid names, one row each: accession,
contig uid, start, end (0-based, end exclusive), strand, feature uid, protein uid, and the gene in both
coordinate forms (`span`, `genbank_span`). `ACC:START-END` (0-based, end exclusive) or `ACC:START..END`
(GenBank: 1-based, both ends included; card W-23) names one gene, as `search hmm --positive` does (it
uses the same lookup); any other spelling exits 2 and shows both forms. `--accession ACC` alone lists
every gene of that contig; `--protein UID` every gene that carries the protein.

```bash
bio-box nbr summarize --anchors-file "$WORK/anchors.txt" --root "$ROOT" --profile "$PROFILE" --release rC6.1 --window 5g --by pfam,nr50
bio-box find --root "$ROOT" --release rC6.1 --accession NC_001416.1:200-1000
bio-box find --root "$ROOT" --release rC6.1 --accession NC_001416.1:201..1000
bio-box find --root "$ROOT" --release rC6.1 --protein 0123456789abcdef0123456789abcdef
```

**One command.** `search hmm` (card W-07) does all of the above for an HMM file: it writes the recipe,
runs it, and writes the exports into `--out DIR`. `--bits` is the inclusion threshold;
`--neighbors N` the genes on each side (window `Ng`, default 5); `--model` picks one model of a file
that holds several. `--positive` is required: a protein the search must find, given as
`ACCESSION:START-END` (one gene, with the accession, start and end that `search hits --format tsv`
prints: 0-based, end exclusive), as `ACCESSION:START..END` (the same gene in GenBank's 1-based form) or
as a substring of its contig's header (case-sensitive). It must
name exactly one protein of the release; otherwise the command exits 2 and lists the genes that
matched, each as `ACCESSION:START-END`, so one can be given instead. `$POSITIVE` below is such a
gene. The run runs in the foreground, as `search run --wait`, so it may run in a `pod_run.sh` unit;
`search status` and `search cancel` work on it from another shell.

```bash
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --bind /tmp/if2453 --env PYTHONPATH="$PYTHONPATH_POD" w07-hmm search hmm --root "$ROOT" --release rC6.1 --profile "$PROFILE" --hmm "$WORK/inputs/lib.hmm" --model lam0 --bits 25 --neighbors 5 --positive "$POSITIVE" --out "$WORK/hmm"
```

`DIR` must be new or empty and outside the data root. It then holds `README.txt` (what each file and
column means), `recipe.yaml` (the recipe the
run ran; `search run DIR/recipe.yaml` runs it again), `hits.tsv` and `hits.faa` (as `search hits
--format tsv|faa`), `neighbors.tsv` (as `nbr summarize --format tsv`) and `loci/` (one table per
locus, as `nbr --format tsv`); each is written by that command, so the files are the same. The log
has a `wrote PATH: N ...` line for each of `hits.tsv`, `hits.faa`, `neighbors.tsv` and `loci/`, then
ends with the run id and `ok`, then one line per file. The run itself is in the runs directory, as
for `search run`. A release with no domain library (the 10 Gbp release `rN.1` has none) is
searched all the same: the neighbour summary is by `nr50,nr90` instead of `pfam,nr50`, and the log
says so in a line that begins `note`. A run that ends other than `ok` exits 1 and leaves only
`recipe.yaml` in `DIR`. When the release has no pack, the command exits 2 and prints the
`pack build` command to run; it does not build the pack.

**Multi-HMM panel search** (card W-39). `search panel` screens a multi-profile HMM panel (with optional
`--decoy-hmm` / `--decoy-library`, `--cutoffs-tsv`, `--stages`, and incremental `--carry-from`) in one
streaming pass per sub-step (`<= 200` CPU-min), writing `models.parquet`, `protein_hits.parquet`,
`orf_hits.parquet`, `loci_summary.parquet`, `loci/*.tsv`, `controls.tsv`, `coverage.json`, and `RUN`.
Saved panel directories mount read-only into `bio-box sql` via repeatable `--panel NAME=DIR`:

```bash
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --bind /tmp/if2453 --env PYTHONPATH="$PYTHONPATH_POD" w39-panel search panel --root "$ROOT" --release latest --profile "$PROFILE" --hmm "$WORK/anchors.hmm" --cutoff gathering --positive "$POSITIVE" --min-models 2 --max-gap-genes 10 --out "$WORK/panel" --cpus 4
bio-box sql --root "$ROOT" --release latest --profile "$PROFILE" --panel p="$WORK/panel" -e "SELECT count(*) FROM p_loci"
```

**Candidate-stage 3D structural follow-up** (card W-47). `search reseek` runs Reseek v3 (invoked strictly as an
isolated child process via `--reseek-bin`, `$BIOBOX_RESEEK_BIN`, or `PATH`, never downloaded at runtime) over
folded 3D query structures (`<protein_uid_hex>.{pdb,cif,mmcif,cal,bca}` or a manifest TSV, sequence-verified
against the release's `protein_seq` by default) and external `.bcb` target databases outside mutable `--root`,
splitting `(query_shard, db_key, model_standard)` tasks to at most `200` CPU-minutes each (calibrated to `3.90`
CPU-minutes/query in `fast` mode and `15.36` CPU-minutes/query in `sensitive` mode per `54,000,000` targets,
*derived* from Edgar 2026 Table 1: `61 * 64 / 1000` and `240 * 64 / 1000`), converting 1-based inclusive
coordinates to 0-based half-open `[qstart, qend)` / `[tstart, tend)`, projecting folded representative hits
across `NR50`/`NR90` cluster members and ORFs, and writing `queries.parquet`, `databases.parquet`,
`struct_hits.parquet`, `protein_hits.parquet`, `orf_hits.parquet`, `coverage.json`, and `RUN` (with
crash/STOP shard resume and `--carry-from`). Saved directories mount read-only into `bio-box sql` via
repeatable `--reseek NAME=DIR`:

```bash
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --bind /tmp/if2453 --env PYTHONPATH="$PYTHONPATH_POD" w47-reseek search reseek --root "$ROOT" --release latest --profile "$PROFILE" --structures "$WORK/folded_reps" --db afdb50="$WORK/dbs/afdb50.bcb" --mode sensitive --standard family,superfamily,fold --expand-cluster nr50 --out "$WORK/reseek" --cpus 4
bio-box sql --root "$ROOT" --release latest --profile "$PROFILE" --reseek st="$WORK/reseek" -e "SELECT count(*) FROM st_orf_hits"
```

**Post-hit Logan SRA contig expansion** (card W-48). `search logan` expands rare or truncated loci across
`Logan` SRA assemblies (`s3://logan-pub/`) in two modes: `--mode kmer` (queries pre-registered NCBI
Pebblescout `ncbi_pebblescout_api` with scrubbed `ACGTN`-only bytes, or reads `--runs-tsv` offline) and
`--mode hmm` (streams resumable `--start-byte` / `--max-compressed-bytes` HTTP `Range:` slices of
`logan50` + seekable zstd frames of `cluster-to-protein.tsv.zst`, `0` archive bytes persisted to `/tmp`).
It enforces `<= 4` concurrent HTTP requests, `User-Agent: curl/8.5.0`, and a 5-consecutive-refusal
(`403`/`429`/`503`) circuit breaker, applies `DEC-65` exact `20..1,000` bp DTR trimming, deduplicates
`contig_uid` against `--release`'s `contig_index` (`KeyLookup`), calls genes locally (`--genecall-mode
gv-meta|default`), writes `logan_runs.parquet`, `logan_contigs.parquet`, `contigs.fna.gz`,
`protein_hits.parquet`, `orf_hits.parquet`, `loci_summary.parquet`, `loci/*.tsv`, `coverage.json`, and
`RUN` (plus optional `--export-stage DIR` for `s2_check_inputs.py`), and mounts read-only views in
`bio-box sql` via repeatable `--logan NAME=DIR`:

```bash
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --bind /tmp/if2453 --env PYTHONPATH="$PYTHONPATH_POD" w48-logan search logan --root "$ROOT" --release latest --profile "$PROFILE" --mode hmm --hmm "$WORK/anchors.hmm" --cutoff gathering --start-byte 0 --max-compressed-bytes 536870912 --max-runs 100 --min-models 2 --out "$WORK/logan" --cpus 4
bio-box sql --root "$ROOT" --release latest --profile "$PROFILE" --logan lg="$WORK/logan" -e "SELECT count(*) FROM lg_contigs"
```

**Keep the results** (card W-28, DEC-33). The runs directory and every `--out` are on `/tmp`, which
a reboot may clear. `results` keeps a closed run under the profile's `bulk` area (DEC-42, card W-33),
in the results area `$DURABLE/results` (`$DURABLE` here is the profile's `bulk`; real:
`/stor/scratch/Wilke/if2453/all-the-data/results`; the profile's `durable` key is not read), with no file
under 64 MB on `/stor` (AGENTS 7.3) and nothing there overwritten or deleted (AGENTS 7.5). `bulk` itself
is made by the PI; `flush` makes the one directory `results` in it and nothing else outside it:

- `results archive RUN --with DIR ...` writes the run's directory (its record and tables) and each
  output named with `--with` (the `search hmm` DIR, the `nbr --format tsv` DIR, an `nbr flanks` DIR,
  a lone `hits.tsv`) as one tar, with one manifest line, into the spool `$BBTMP/results/spool/` on
  local disk. Since card W-29 an output directory written from a run holds a `RUN` file (the run id and
  the release), and `--under DIR` finds every such directory up to four levels below DIR, so naming each
  one is needed only for single files and for directories written before that card; a DIR whose `recipe.yaml` is not the run's recipe is another
  run's and is refused. The same run archived again is a no-op (exit 0, said on stderr); archived
  again with other files or outputs (DEC-42: a run may be archived again later) it is a second archive
  of the run, written beside the first, which is never changed; an archive is told apart by its sha256.
  The tar has sorted names, mtime 0, no
  owner, no host or path, and the run's own date (`submitted_at`) in its manifest line: the same run
  gives the same bytes on any host.
- `results flush` packs every spooled run into one bundle, `results-<first day>-<last day>-<hash>.tar`,
  and renames it into the results area only when it is at least `small_file_floor_bytes` (64 MiB);
  below that it writes nothing there, the runs stay spooled, and it says so on stderr (exit 0). Most
  runs are far smaller (the `rN.3` RNA polymerase run with its `search hmm` DIR is 12,492,800 bytes,
  measured below), so they wait in the spool until enough gather. `--below-floor` writes a smaller
  bundle; it breaks AGENTS 7.3 and needs the PI's agreement. A bundle is copied to a dot-named
  `.results-*.part-*` file there, read back, then renamed; a flush killed before the rename leaves
  that file, which no command reads and `results list` names: only the PI removes it.
- `results list` prints one line per kept archive, flushed or spooled, with where it is, from the
  manifests only (a bundle's first member); a run archived twice has two lines. `results get RUN --out DIR`
  restores the run into a new or empty DIR (`FILES.tsv`, `run/`, `outputs/<name>/`) and checks every
  file's sha256; a mismatch exits 1 and writes no DIR. A run with several archives: `get RUN` takes the
  one with the most files (then the most bytes, then the smallest sha256) and says so on stderr, naming
  all of them; `get RUN:SHA256PREFIX` takes the one whose sha256 starts so.

The image sees `bulk` only when it is bound, so these run through `pod_run.sh` with
`--bind "$DURABLE"` (the profile's `bulk`; the image cannot start when the bound directory is missing).
`archive` needs only the local spool, so it runs without `bulk`; `flush`, `list` and `get` exit 2 with
`the profile's bulk area ... does not exist` when `bulk` is missing.

```bash
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --mem 8G --threads 1 --bind /tmp/if2453 --bind "$DURABLE" --env PYTHONPATH="$PYTHONPATH_POD" w28-archive results archive "$RUN" --profile "$PROFILE" --with "$WORK/hmm" --with "$WORK/nbr"
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --mem 8G --threads 1 --bind /tmp/if2453 --bind "$DURABLE" --env PYTHONPATH="$PYTHONPATH_POD" w28-flush results flush --profile "$PROFILE"
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --mem 8G --threads 1 --bind /tmp/if2453 --bind "$DURABLE" --env PYTHONPATH="$PYTHONPATH_POD" w28-list results list --profile "$PROFILE"
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --mem 8G --threads 1 --bind /tmp/if2453 --bind "$DURABLE" --env PYTHONPATH="$PYTHONPATH_POD" w28-get results get "$RUN" --profile "$PROFILE" --out "$WORK/back"
tail -n 4 "$BBTMP/logs/w28-flush.log"
```

## 8. Run the test suite on the pod

Run these on the laptop, in the repository checkout. The script copies the working tree to the pod
(committed or not) and runs pytest there, in the image, in a 32 GB capped scope. `<name>` is a
label, usually the task ID.

```bash
sh scripts/pod_pytest.sh C-06 tests/r0/test_runbook.py
sh scripts/pod_pytest.sh C-06 --shards 8
```

The first runs one file. The second runs every test file in 8 processes and prints one summary line
per shard; it fails if any shard fails. Timing: two shards of 2 threads took 3,047 s and 4,761 s
(51 and 80 minutes) while a 32-thread build ran beside them (measured, wilkcomp02, 2026-11-13, card C-29).
The shard count must fit the account's thread cap (AGENTS section 7.2, a total over everything the account
runs), so 8 shards do not fit by day beside a build. An exit code 5 with `no tests
ran` only means the selection matched nothing.

Off campus the pod refuses SSH on port 22 (since the maintenance of 2026-11-17) and is reached through
`wilkcomp03`. Set `BIOBOX_POD_JUMP=if2453@wilkcomp03.ccbb.utexas.edu` (one `user@host`) and
`scripts/pod_pytest.sh`, `scripts/orchestrator/watch_until.sh` and `watch_ladder.sh` pass it as `-J` to every
`ssh` call and inside `rsync -e` (card A-09); on campus, leave it unset and nothing changes. A value with a
character other than letters, digits and `. _ @ : -` is refused with exit 2.

The image is the test image built from `main` at `faec1f4` (card C-32),
`$HOME/bio-box/images/bio-box-test_faec1f4.sif` (sha256 of the file
`70263973ed38dd782bc2d4e59dd3bc934f8f2769facd3c20c361b694cfc2ddf4`, pulled from
`ghcr.io/ifinkelstein/bio-box-test@sha256:aeb6d241e22c01971a530fb388f875aa9fbe84be62bc56e8da87e1dd6fcf7f08`),
with the tree's `src` alone on `PYTHONPATH` (section 0). Before card C-32 it was `bio-box-test_64f1bf0.sif`
(card C-29), which has the same Python packages and tools but no MinCED. `BIOBOX_POD_IMAGE` names another image and
`BIOBOX_POD_PYDEPS` adds directories after `src`, for an image that lacks a package; give neither
for the image above. A suite that must survive a dropped connection runs as detached units on the
pod: sync the tree with the first command above, then, on the pod,
`bash "$TREE/scripts/orchestrator/detached_suite.sh" <name> 2` (the script's header says how to
poll it).

The `peak-evidence` workflow (card A-10b) repeats the four C-16 memory-peak tests on Actions to see how often an OOM-killed search or step records a sampled peak (cards A-10, A-10a).
Dispatch it by hand: `gh workflow run peak-evidence.yml --ref <branch> -f repeats=60` (1 to 200). GitHub allows that only once the file is on the default branch; until then a push to a branch named `peak-evidence/<anything>` runs it with 60 iterations (`git push origin HEAD:refs/heads/peak-evidence/run-1`; the `ci` and `cross-host` workflows run on that push too).
It prints every iteration's `C16PeakEvidence` lines and totals, uploads the log, and fails the job if any iteration failed.

The image check. Before a new image is used, run its own suite on the pod: the source and tests
built into the image (`/opt/bio-box`), no `PYTHONPATH`, as the `image` workflow runs it on Actions
(`.github/workflows/image.yml`). Run on the pod, one suite at a time, after checking the thread cap
(section 1):

```bash
BIOBOX_POD_IMAGE=/tmp/if2453/images/bio-box-test_faec1f4.sif BIOBOX_PEER_MANIFEST=/tmp/if2453/ci-peer/right.json bash "$TREE/scripts/orchestrator/detached_suite.sh" --own image-faec1f4 2
systemctl --user is-active ci-image-faec1f4-0 ci-image-faec1f4-1
tail -n 1 /tmp/if2453/ci-tmp/image-faec1f4-detached/log.0 /tmp/if2453/ci-tmp/image-faec1f4-detached/log.1
```

Add the two summary lines and compare with the Actions run that built the image. For `faec1f4`:
Actions ran 2,028 passed, 25 skipped (measured, run 43523543525); the pod ran 2,030 passed, 23
skipped, no failure (measured, wilkcomp02, 2026-11-13, card C-32: shards of 842 passed, 7 skipped
in 93 min and 1,188 passed, 16 skipped in 57 min, beside the 50 Gbp build's Pfam scan). The two that
pass only here are, as for `64f1bf0`, `test_d05_cross_host_manifest_hash_equal`
(`tests/r3/test_cross_host.py`: the peer file was given, and the fixture's manifest hash was
`f6126b00d45e9284d2799c3a699c992c` on both hosts) and `test_c07_detects_the_real_cap_it_runs_under`
(`tests/r1/test_runstep_units.py`: it needs a cgroup memory cap, which a unit on the pod has and
`docker run` on Actions has not); both passed on the pod (JUnit files). That pair is derived: the
Actions log prints counts, not skip reasons. For `64f1bf0` (card C-29): Actions 1,720 passed, 22
skipped (run 43380434543); the pod 1,722 passed, 20 skipped, the same two the difference.
`BIOBOX_PEER_MANIFEST` is a file holding the `cross-host` workflow's manifest hash for the commit
(card D-04, `tests/r3/test_cross_host.py` says how to make it); without it that test skips.

The tree's suite in the new image. `plan/task-cards` with card C-32, in `bio-box-test_faec1f4.sif` (the new
default) with the tree's `src` alone on the path: shards of 854 passed, 11 skipped in 65 min and 1 failed, 1,192
passed, 11 skipped in 90 min (measured, wilkcomp02, 2026-11-13 22:03 to 23:33, card C-32, `detached_suite.sh` with 2
shards beside the 50 Gbp build's Pfam scan). The one failure is a wall-time bound under load:
`tests/r2/test_synthworld_fusions.py::test_micro_fusions_runtime_within_budget` took 6.85 s against its bound of
6.0 s; the same test passed in the image's own suite (5.53 s), and alone on the same tree in the new image and in
`bio-box-test_64f1bf0.sif` (4.96 s in each), with the same world digest each time (card C-32's measurement note): it
is the load, not the image. The 22 skips name what the pod lacks (the golden set,
Rfam, Pfam's HMM file, a real git, rsync in the image, a scope with an enforced `MemoryMax`).

For `64f1bf0` (card C-29): `plan/task-cards` with card C-29, in `bio-box-test_64f1bf0.sif`
with the tree's `src` alone on the path: 1,740 passed, 19 skipped, no failure; the same tree in
`bio-box-test_74b3e05.sif` with `/tmp/if2453/pilot_s1/pydeps` after `src`: 1,696 passed, 63
skipped (both measured, wilkcomp02, 2026-11-13, card C-29, `detached_suite.sh` with 2 shards). The
44 that skipped in the old image and pass in the new are the tests that need zombi2 (32), matplotlib
(8), samtools (3) or polars (1), none of which the old image has; no test changed outcome otherwise.
The old image's only Python package from the dependency directory was numpy 2.5.4, the version the
new image holds; every package in both has the same version in both.

## 9. Clean up /tmp safely

What is ours, all under `/tmp/if2453/`:

- `$BBTMP/staging/<stage>.<step>/`: leftovers of killed or failed steps.
- `$BBTMP/scratch/`: builder scratch: one directory per step, `<stage>.<step>/`, which
  `build-stage` removes itself (section 4), and the scan shards' runs in `biobox-domain-scan/` and
  `biobox-ncrna-scan/`, removed after the merge.
- `$BBTMP/logs/`: unit logs.
- `$BBTMP/packs/release=<R>/<pack id>/`: the search pack of a release (section 7). It is a cache of
  the release, shared by every user of the host: `pack build` makes it again from the release. Its
  `pack_verified.json` is the build's record that the pack verified (card W-19); a search reads it and
  writes nothing into the pack directory. A pack built before W-19 has none, and every search of it
  verifies it in full first (its log says so); `pack build` with the same inputs adds the record
  without building again.
- `$BBTMP/packs/release=<R>/.building-<pid>-<hex>/` and `.scratch-<pid>-<hex>/`: a pack build's
  temporary pack and its sort's scratch (the build's check of its new pack sorts there too). Each is
  removed by the command that made it, also when it is stopped by SIGTERM, SIGHUP or Ctrl-C; one is
  left only when that command was killed (SIGKILL, the OOM killer, a reboot). They are dot-named, so
  `ls` shows them only with `-a`. Remove one only when no `pack build` of that release is running
  (`ps -u "$USER" -o pid,args`), by exact path. Nothing else writes into `$BBTMP/packs` (card W-22).
- `$BBTMP/search/$USER/`: your searches (section 7). `runs/run=<run id>/` is a closed run's record
  and hits; `runs/pending/run=<run id>.json` is a running run's pending record, which the run
  removes when it closes (`.stderr` beside it is the runner's stderr of a run submitted outside a unit,
  and stays); `work/<run id>/` is a run's work directory, which the
  run removes when it closes. One is left only when the runner was killed (SIGKILL, a reboot).
- `$BBTMP/search/$USER/work/.verify-<pid>-<hex>/`: the scratch of a `pack verify`, or of the verify a
  `pack build` runs on a pack it finds already built (card W-22; before W-22 it was in the pack
  directory, `$BBTMP/packs/release=<R>/`, where one left by an older tree may still be). Removed by
  the command that made it; one is left only when that command was killed. Remove one only when no
  `pack verify` or `pack build` is running, by exact path.
- `$BBTMP/results/spool/` (card W-28, section 7): runs archived and not yet flushed, `<run id>.tar` and
  `<run id>.tsv` each, which `results flush` removes once their bundle is in the results area and read
  back. `.archive.tmp-*` and `.bundle.tmp-*` there are what a killed `results archive` or `results flush`
  left; remove one by exact path when no `results` command runs. `.lock` stays.
- `$TREE`, `$WORK` and `/tmp/if2453/ci-tmp/<name>-*`: your mirrored trees and pytest directories.

Never delete:

- anything under `/stor`, the results area's `.results-*.part-*` files included (ask the PI);
- a spooled run, `$BBTMP/results/spool/<run id>.tar` or `.tsv`, that `results list` shows only in the
  spool: it is the run's only archive;
- anything that is not yours: another user's files, another user's `$BBTMP/search/<user>/`, and
  another agent's directories under `/tmp/if2453/` (`c10`, `b24`, `ci/<other name>`, and so on);
- a staging directory, `.incoming` directory or root file of a step that has an intent file
  (`*.publishing.json`) and no run record (section 4);
- the pending record or work directory of a search whose `bio-box search status` says `running`,
  and a pack while any search runs;
- any file of a data root by hand: a root is append-only (except retiring an older release's large `release=` files through `bio-box release retire`, DEC-66 `S-4`, or cold-tiering a completed stage's `>= 64 MiB` heavy files through `bio-box stage tier`, DEC-98 (2), below). Never delete `archived/release=<R>.json` or `archived/stage=<S>.json` by hand. If a root is wrong, tell the PI.

### Retiring an old release

Under DEC-66 (`S-4`, card C-54), `--keep-latest` defaults to `2`, keeping the newest two rolling releases (`r<YY>.<MM>.<n>`) and any signed milestone release (`rS<k>.<n>`, which can never be retired) live on `/tmp`. Under DEC-83 (3), `--keep-latest 1` retires the second-newest rolling release before a release train; under DEC-98 (1) (card A-34), once a rolling release's worked examples (`AGENTS.md` section 5.7) have passed and its `added_<release>.tar` is sha256-verified on both `/stor/work` and `tower`, `--keep-latest 0` may retire even the newest published rolling release during stage-build waves (`--keep-latest < 0` is refused). A release whose durable backup `.tar` is verified on both `/stor/work` and `tower` is retired with `bio-box release retire`:

- It verifies the release in full (`verify_manifest`), then reads each local `--tar <PATH>=<SHA256>` once, as a stream (card R-04): the tar's sha256 must be the one given, and every file it is about to remove must be a regular-file member of the tars, named as `tar -C "$ROOT"` stores it (`l2/...` or `./l2/...`), with the manifest's size and sha256 (a plan file: its size and sha256 on disk), and no tar may hold it with other bytes. A release's files may be spread over several tars (`l1_and_records.tar`, `l2.tar`, `l3.tar`): give each with its own `--tar`. A tar of another release, a partial tar, or one with another version of a file is refused (`exit 2`) and nothing is written or removed. One pass over each tar gives both its sha256 and every member's, so a tar is read once.
- At least one `--copy <LOCATION>=<SHA256>` is required, and each sha256 must equal one of the `--tar`s'. The pod cannot reach `tower`, so read the sha256 from `tower`'s `SHA256SUMS` (on the laptop, as in "Mirror to tower") and type it: `bio-box` does not check the copy, and the record stores it as the operator's statement (`{"location": ..., "sha256": ..., "stated_by": "operator"}`). Records written before card R-04 hold each copy as one string and still verify.
- Only then it writes `archived/release=<R>.json` atomically and unlinks only the eight large `release=<R>` data tables (`cluster_member`, `cluster_member_aln`, `member_cluster`, `token_dict`, `tape_tokens`, `token_postings`, `contig_dim`, `genome_dim`) plus `l2/cluster_plan/release=<R>/*.json` (and `<profile.tmp>/packs/release=<R>/` when `--profile` is given). Run again on a retired release, with the same `--tar`s, it reads the tars again before removing any file left behind.
- Every stage's files and the release's `manifests/release=<R>.json`, `catalog/release=<R>.duckdb`, `release_def/release=<R>/`, `ledger/release=<R>/`, and `runs/stage=<R>/` stay on disk.
- `bio-box release verify --root "$ROOT" --release <R>` still exits 0 with the unchanged manifest hash (`verified (archived: <k> release files, stages ..., manifest hash <h>)`), `bio-box releases` shows `archived` in the `manifest` column, `--release latest` and clustering reuse (card B-49) skip it, and readers (`sql`, `find`, `seq`, `export`, `search`, `nbr`) exit 2 with the restore command.

On the laptop, read the copy's sha256 from `tower` (`BIOBOX_TOWER` as in "Mirror to tower"); it must be the line of the same tar the pod's `--tar` names:

```bash
ssh "${BIOBOX_TOWER:-root@tower}" grep "$TAR_NAME" /mnt/user/research-bulk/bio-box/root_backups/SHA256SUMS
```

Then on the pod (pass `--keep-latest 1` when retiring the second-newest rolling release before a release train under DEC-83 (3), or `--keep-latest 0` when retiring even the newest rolling release during stage-build waves under DEC-98 (1) after its worked examples and `/stor/work` + `tower` tar checks pass):

```bash
bio-box release retire --root "$ROOT" --release rM.2 --tar "$TAR_PATH=$TAR_SHA" --copy "tower:/mnt/user/research-bulk/bio-box/root_backups/$TAR_NAME=$TOWER_SHA" --profile "$PROFILE"
bio-box release verify --root "$ROOT" --release rM.2
bio-box release retire --root "$ROOT" --release r26.11.4 --keep-latest 0 --tar "$TAR_PATH=$TAR_SHA" --copy "tower:/mnt/user/research-bulk/bio-box/root_backups/$TAR_NAME=$TOWER_SHA" --profile "$PROFILE"
```

To restore a retired release, extract its files from the recorded tar(s) and remove its archive record, then verify again:

```bash
tar -C "$ROOT" -xf "$TAR_PATH"
rm "$ROOT/archived/release=rM.2.json"
bio-box release verify --root "$ROOT" --release rM.2
```

### Cold-tiering completed stages

Under DEC-98 (2) (card A-35), once a stage `S` is complete at depth `called` or `annotated` (no `.publishing.json` intent file in `runs/stage=<S>/` and `stage.stage_incomplete` empty) and its durable backup tar(s) on `/stor/work` and off-pod copies on `tower` are sha256-verified, `bio-box stage tier` moves only `>= 64 MiB` (`67108864` bytes, `small_file_floor_bytes`; `AGENTS.md` section 7.3) files of eligible heavy stage tables (`protein_seq`, `igr`, `feature`, `feature_protein`, `protein_occurrence`, `l1_domains`, `l1_crispr`, `l1_ncrna`, `contig_tapes`) and `seq_shards` `.fa.gz` shards (never `.fa.gz.fai` or `.fa.gz.gzi`) from `/tmp` onto `cold_stages` (`/stor/work/Wilke/if2453/all-the-data/cold_stages`):

- Small metadata and hot point-lookup indexes (`contig_index`, `seq_locator`, `contig_occurrence`, `contig_label`, `genome_input`, `l0_manifest`, `.fa.gz.fai`, `.fa.gz.gzi`, `domain_scan`, `ingest_plan`, `genecall_plan`, `ledger`, `runs`, `manifests`, `release_def`, `archived`) and any file `< 67108864` bytes stay hot on `/tmp`. Passing `--min-file-bytes` below `67108864` is refused (`exit 2`) whenever `cold_dir` lies under `/stor`.
- Repeatable `--tar <PATH>=<SHA256>` and repeatable `--copy <HOST:PATH>=<SHA256>` follow `R-04` multi-tar verification: every eligible file must be verified in the union of `--tar`s (regular file, exact size and sha256) and every `--tar` sha256 must have an independent off-pod `HOST:PATH` `--copy` statement before anything is copied or unlinked.
- Each eligible file is copied to `<cold_dir>/<rel_path>` via dot-temp + `fsync` and read back to verify exact size and sha256; `<root>/archived/stage=<S>.json` is written atomically; only then are `/tmp` originals unlinked and empty leaf directories pruned. Readers, builders, `release verify`, `stage_driver.sh`, `release_train.sh`, and `examples/_shared/launch.sh` resolve cold-tiered paths transparently (`pod_run.sh` binds `cold_stages` read-only `:ro` automatically unless explicitly bound read-write for `stage tier`), keeping canonical root-relative ordering and `manifest_hash` unchanged.
- `bio-box stage restore` copies a cold-tiered stage's files back to `<root>/<rel_path>` with sha256 verification (from `cold_stages`, falling back to `--tar`), leaves `<cold_dir>` untouched (`AGENTS.md` section 7.5), and removes `<root>/archived/stage=<S>.json`.

```bash
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --mem 16G --threads 2 --bind /tmp/if2453 --bind /stor/work/Wilke/if2453/all-the-data:/stor/work/Wilke/if2453/all-the-data --env PYTHONPATH="$PYTHONPATH_POD" a35-tier-v2 stage tier --root "$ROOT" --stage V2 --profile "$PROFILE" --tar "$TAR_PATH=$TAR_SHA" --copy "tower:/mnt/user/research-bulk/bio-box/root_backups/$TAR_NAME=$TOWER_SHA"
bio-box release verify --root "$ROOT" --release r26.11.4
bio-box stage restore --root "$ROOT" --stage V2 --profile "$PROFILE"
```

Before you remove anything, check that none of the units you launched is still running, and look
for intent files.

```bash
systemctl --user list-units --type=service --no-pager
find "$ROOT/runs" -name '*.publishing.json'
ls -l "$BBTMP/staging"
ls "$BBTMP/packs" "$BBTMP/search/$USER/runs" "$BBTMP/search/$USER/work"
```

Then remove leftovers one directory at a time, by exact path. Never use a glob and never `rm -rf`.

```bash
rm -r "$BBTMP/staging/S9.demo"
rm -r "$BBTMP/scratch/S9.demo"
rm -r "$BBTMP/search/$USER/work/3d96a70ba10c7f5cd895de3d838153ae"
```

Old logs: list first.

```bash
find "$BBTMP/logs" -name '*.log' -mtime +30
```

## 10. Limits

Copied from `profiles/wilkcomp02.yaml` (the profile) and `AGENTS.md` section 7 (AGENTS), each
with its source. `scripts/pod_run.sh` reads `mem_scope`, `max_threads_night` (the unit's CPU
quota), `nice_monolithic` and `tmp` from the profile; `run-step` and `build-stage` read the rest. The test `tests/r0/test_runbook.py` fails when
a profile value is missing from this table.

| Limit | Value | Source |
|---|---|---|
| Threads by day | 40 | profile `max_threads_day`; AGENTS 7.2 |
| Threads at night and weekends | 56, only when no other compute runs | profile `max_threads_night`; DEC-101; AGENTS 7.2 |
| Day window | 08:00 to 20:00, Monday to Friday | profile `day_start_hour` 8, `day_end_hour` 20. An estimate until the PI confirms it with the pod owner (AGENTS 7.2) |
| "Other compute" | other users' processes (uid above 999 and not ours; root's and system accounts' are daemons, never counted) above 0.5 of a core together, over a 5 s window (two reads of every `/proc/<pid>/stat`); a failed reading counts as busy. Estimates: other login users together used 0.01 cores and root's daemons about 0.3 (ps, wilkcomp02, 2026-11-13, measured); one single-threaded job uses 1. The load average is reported, not used: our own scan holds it near 42 | `OTHERS_BUSY_CPUS`, `CPU_WINDOW_S`, `SYSTEM_UID_MAX`, `measure_cpu` in `src/biobox/runstep.py`; card C-28 |
| Allowance of a launch | the cap (above) less ours elsewhere: this account's processes outside the build's unit (its cgroup) and process tree, to the nearest CPU, at least 0. At night a launch of T threads counts against the day cap when 300 / T minutes from now reach the day window | `allowance`, `launch_cap` in `src/biobox/runstep.py`; card C-28 |
| Memory per process or unit | 750G, swap 0 | profile `mem_scope`; DEC-73; AGENTS 7.2; `MemorySwapMax=0` in `scripts/pod_run.sh` |
| Memory cap required | true: `run-step` and the search runner refuse to start uncapped | profile `require_mem_cap` |
| Nice | 19 (monolithic and fan-out) | profile `nice_monolithic`, `nice_fanout`; DEC-74; AGENTS 7.2 |
| CPU-minutes per process | 300 | profile `cpu_min_per_process`; AGENTS 7.2 |
| CPU-minutes of one clustering call run as one process | 20000, estimated before launch; refused above it. The one exemption from the 300 (DEC-29): a call that no number of parts fits (the NR90 step's prefilter from about 74 M proteins, NR50 step 0 from about 108 M, derived). Set by the PI on 2026-11-10 for the 50 Gbp build: about nine times the 2,195.91 measured for 10,620,684 proteins (wilkcomp02, 2026-11-10). Without the key such a call is refused. Clustering in one process has no exemption since card B-42 (DEC-25's ended): above 80% of the budget a release clusters in parts | profile `cluster_cpu_min_max`; DEC-29 (narrowing DEC-25); `cluster_refusal`, `one_process_refusal` in `src/biobox/stage.py`; cards B-36, B-45, B-42 |
| A release's clustering taken from an earlier release | only when the earlier release's plan record equals this release's but for the name (stages, `protein_seq` files by path and size, protein uids, MMseqs2, cut) and its ledger names today's MMseqs2 and pyarrow; no MMseqs2 call, the step is copies in 8 MiB blocks (section 2). `--no-reuse` clusters instead | `reuse`, `reuse_source` in `src/biobox/l2/cluster.py`; `_reuse_source` in `src/biobox/stage.py`; DEC-45 (2); card B-49 |
| ncRNA scan shard size | `prok-2` (the default): 111,734,541 genome bases, 80% of `cpu_min_per_process` (300) at 358.0 CPU-hours per 10 Gbp (derived: 304.0 × 299.7 / 254.5, the set's cost relative to `prok-1` from `planning/measurements/2026-11-12_rfam_sample.md`). `prok-1`: 131,578,947 at 304.0, the slower of the two shards of card E-07's pod check (derived in `planning/measurements/2026-11-11_ncrna_producer.md`; the design note's 247.4 gave 161,681,487). Shards at once: at most the unit's `MemoryMax` / (6.4 GiB per two `cmsearch` threads) | `NCRNA_CPU_H_PER_10GBP`, `NCRNA_SET_COST`, `NCRNA_JOB_GIB` in `src/biobox/stage.py`; cards E-07, E-08, E-09 |
| CRISPR step | one process, `--scan-cpus` MinCED processes of a 512 MiB heap each; refused above 80% of `cpu_min_per_process` (300) at 168.1 CPU-seconds per Gbp scanned (stored genome bases plus `2 × min(100,000, contig_len)` per circular contig stored) plus 0.50 CPU-seconds per 1,000 stored contigs (85.7 Gbp scanned at 0 contigs, derived: `0.8 × 300 × 60 / 168.1`; 8.33 CPU-min per million contigs). The base rate: least-squares relative-error fit over nine built stages (`S1`, `P1` to `P6`, `H1`, `PL1`; 153.0 to 183.4 CPU-s per Gbp scanned, measured, wilkcomp02, 2026-11-15 to 16, `planning/measurements/2026-11-17_crispr_genecall_estimates.md`). The per-contig term: fitted on post-fix `G1` 1-in-20 and `SPX1` 1-in-40 scratch arms after O(1)-stage `SeqStore.get` (measured, wilkcomp02, 2026-11-22, `planning/measurements/2026-11-22_b66_seqstore_and_crispr_contigs.md`) | `CRISPR_CPU_S_PER_GBP`, `CRISPR_CPU_S_PER_K_CONTIGS`, `stage_contigs`, `crispr_flank_bases`, `crispr_refusal` in `src/biobox/stage.py`; `JAVA_HEAP` in `src/biobox/l1/crispr.py`; cards E-12, B-53, B-66 |
| CRISPR step of two-repeat arrays beside Cas genes | one process, as the CRISPR step, plus one DuckDB connection of one thread capped at `DUCK_MEMORY_LIMIT` for the filter; its estimate is the scanned-base term times 1.15 plus the same 0.50 CPU-seconds per 1,000 stored contigs (per-contig sequence/FASTA I/O is identical in both producers), refused above 80% of `cpu_min_per_process` (300): 74.5 Gbp scanned at 0 contigs (derived: `0.8 × 300 × 60 / (168.1 × 1.15)`). The factor: least-squares relative-error fit over the nine built stages' filtered CRISPR run records at 168.1 CPU-s per Gbp scanned (stage filtered-to-default ratios 1.08 to 1.20, measured, wilkcomp02, 2026-11-15 to 16, `planning/measurements/2026-11-17_crispr_genecall_estimates.md`); peak RSS of one process 1.02 GB on P2 (measured, 2026-11-14) | `CRISPR_NEAR_CAS_COST`, `CRISPR_CPU_S_PER_K_CONTIGS`, `crispr_refusal` in `src/biobox/stage.py`; `run_near_cas` in `src/biobox/l1/crispr.py`; cards E-15, B-53, B-66 |
| Gene-call step | one process when its estimate is at most 80% of `cpu_min_per_process` (300), else batches of whole genomes in `genome_uid` order, each estimated at most 240 CPU-minutes, its own run-step `genecall.batch-<j>` (card B-50; after the run-step `genecall.plan`) with `--scan-cpus` workers, at most `--scan-jobs` at once within the allowance, then the merge as the run-step `genecall`; each piece has its run record, and the step's cost is their sum; the rows stay in scratch, the root gains per batch one record in `l1/genecall_plan/` and one run record (370 to 393 bytes and 1,401 bytes on the fixture, measured, wilkcomp02, 2026-11-15, `ls -l` of a test root, card B-50); refused when one genome alone or the merge is over 240. Rates, CPU-seconds per Mbp read by the caller (a circular contig with its wrap flanks), the calls alone, one thread: single 0.7941 (stage P6), gv-meta 4.2019 linear (S1) and 4.3762 circular (778 circular virus genomes of stage V1, 34.56 Mbp contig, 88.40 Mbp read, 386.87 CPU-s, measured, wilkcomp02, 2026-11-16, card C-39; card B-53), meta 2.9450 linear and 4.4205 circular (PLSDB records of stage PL1); each measured on every 30th genome or contig (measured, wilkcomp02, 2026-11-15 to 16, cards B-48, C-26, C-39, B-53); circular single 1.5011 times linear (derived from meta mode's ratio; an estimate). The step is the calls times 1.23, the largest record-to-calls ratio of the eight built stages (derived from their run records), plus 15 s a process (estimate); the merge 15 s plus 5.5 µs a gene (derived from stage S1's merge, 0.432 CPU-minutes for 2,398,087 genes). Every built stage's record is within 0 to 16% under its estimate (S1 143.6 against 142.8, H1 169.2 against 146.1, P1 to P6 3% to 9%); S1 in 4 batches: 30.70 to 31.87 CPU-minutes a batch against 36.09 (measured, wilkcomp02, 2026-11-15). Stage PL1: 872.6 CPU-minutes in one process, 4 batches of 218.3 and a merge of 0.8 (derived, `b48_pl1_plan.py`) | `CALL_S_PER_MBP`, `STEP_OVERHEAD`, `PROCESS_S`, `PUBLISH_S_PER_GENE`, `cut_plan` in `src/biobox/l1/genecall.py`; `_genecall`, `genecall_refusal`, `_genecall_in_batches`, `_redo_lost_batches` in `src/biobox/stage.py`; `genecall_plan` in `src/biobox/registry/schemas.py`; cards B-48, B-50, B-53 |
| Scan shard size | 30,150,753 residues: 80% of `cpu_min_per_process` (300) at 7.96 CPU-minutes per million residues (derived: 300 × 0.8 / 7.96 × 10^6; the rate of the Pfam scan of stage P1 in card C-10, measured on wilkcomp02, 2026-11-10: 2,343.74 CPU-minutes for 294.5 M residues). The 80% leaves room for a scan 25% slower per residue (derived: 1 / 0.8) | `SHARD_MARGIN` and `SCAN_CPU_MIN_PER_M` in `src/biobox/stage.py`; cards C-11, C-13 |
| Scan shards at once | `--scan-jobs` J × `--scan-cpus` C at most the cap `run-step` allows when `build-stage` starts (40 by day, 56 at night when no other user computes); defaults C = 4, J = cap // C (10 by day, 14 at night, derived: 56 // 4). The cap is a total over everything of ours on the pod: `build-stage` subtracts what ours elsewhere use at each launch, not what starts later, so choose J = floor((cap - other threads) / C) (section 2). The allowance is read again before each step and before each shard launch; a launch that would pass it waits | `scan_slots` and `_launch` in `src/biobox/stage.py`; cards C-11, C-12, C-28 |
| Unit CPU quota | the night cap, 56: a ceiling fixed at launch; `build-stage` holds the limit of the hour | `scripts/pod_run.sh --threads`, profile `max_threads_night`; DEC-101; card C-12 |
| Smallest data file | 64 MiB (67108864 bytes), except tables the registry marks `small_ok` | profile `small_file_floor_bytes`; AGENTS 7.3 says 64 MB |
| Work directory | `/tmp/if2453/bio-box` | profile `tmp`; AGENTS 7.3 |
| Search pack build | one process when its estimate is at most 80% of `cpu_min_per_process` (300), else refused (exit 2) unless `--parts N`: then `unique`, N ranges of contigs for each of `igr` and `dark_orf` and a last process, each estimated and refused above the same 240 before any work, at most `--jobs` at once (one thread each) within the allowance of the hour. Rates (CPU-minutes): 0.25 per million `protein_seq` rows (unique), 0.70 and 5.45 per Gbp (igr, dark_orf), the last process 0.25 per million rows + 0.70 per Gbp + 2.6 per library, fitted to the parts of `rN.3` (measured, wilkcomp02, 2026-11-14, `planning/measurements/2026-11-14_pack_build_in_parts.md`) | `one_process_refusal`, `parts_refusal`, `build_in_parts` in `src/biobox/search/pack.py`; `SHARD_MARGIN` in `src/biobox/stage.py`; card W-35 |
| Search pack directory | `<tmp>/packs` (`/tmp/if2453/bio-box/packs`), the host's one, outside the data root; with `--profile`, else `--pack-dir`. Only a `pack build` that makes a pack writes into it: it may be read-only for all but its builder | profile `tmp`; `default_pack_base` in `src/biobox/search/runner.py`; cards W-03, W-22 |
| Search runs and work directories | `<tmp>/search/<user>/runs` and `<tmp>/search/<user>/work`, one per user, outside the data root; with `--profile`, else `--runs` and `--work` | profile `tmp`; `default_runs_dir`, `default_work_base` in `src/biobox/search/runner.py`; card W-03 |
| `search run` in a `pod_run.sh` unit | only with `--wait`; without it, refused (exit 2) | `BIOBOX_POD_UNIT` in `scripts/pod_run.sh` and `src/biobox/cli.py`; card W-13 |
| Durable directory (`durable`) | `/stor/work/Wilke/if2453/all-the-data`: never existed on the pod (2026-11-12); `results` does not read it (DEC-42) | profile `durable` |
| Cold-tiered stages (`cold_stages`) | `/stor/work/Wilke/if2453/all-the-data/cold_stages`: `>= 64 MiB` (`67108864` bytes) heavy files of completed stages moved off `/tmp` by `bio-box stage tier` after `--tar` and off-pod `tower` `--copy` sha256 verification, recorded in `archived/stage=<S>.json` and bound `:ro` by `scripts/pod_run.sh` (section 9) | profile `cold_stages`; DEC-98 (2); `tier_stage`, `restore_stage`, `resolve_stage_file` in `src/biobox/catalog.py`; card A-35 |
| Results area | `<bulk>/results` (`/stor/scratch/Wilke/if2453/all-the-data/results`), or `--results` inside `bulk` (decided on the resolved path and the file system's device, never the spelling); only bundles of at least `small_file_floor_bytes`, never overwritten or deleted; a run archived again with other outputs is a second archive; `--below-floor` only with the PI's agreement | profile `bulk`, `small_file_floor_bytes`; DEC-33, DEC-42; `biobox.search.results`; cards W-28, W-33 |
| Results spool | `<tmp>/results/spool` (`/tmp/if2453/bio-box/results/spool`), local disk: archived runs wait there until a flush reaches the floor | profile `tmp`; card W-28 |
| Bulk results | `/stor/scratch/Wilke/if2453/all-the-data` | profile `bulk` |
| Results reach the data root | one `rsync`, then an atomic rename | AGENTS 7.3 |
| `STOP` file in the data root | exit cleanly before each step | AGENTS 7.4 |
| Under `/stor` | never delete or overwrite | AGENTS 7.5 |
| Docker, network services | never | AGENTS 7.5 |
| Where code comes from | `git push pod` from the PI's laptop; never edit `~/bio-box` on the pod | AGENTS 7.6 |
| How to run | only through `bio-box run-step`, in the image pulled by digest | AGENTS 7.1 |
| Which pod runs are allowed | only a card marked **Pod: yes** | AGENTS 7 |

The scratch profile used for the tests in this file differs from the real one in these keys:
`max_threads_day` 2, `max_threads_night` 2, `mem_scope` 8G, `tmp`, `durable` and `bulk` under
`/tmp/if2453/c06`, `small_file_floor_bytes` 1000, and no `cluster_cpu_min_max` (so no DEC-29
exemption; the fixture's clustering is far under 300 CPU-minutes). Appendix B lists it.

## 11. Known limits today

| Limit | What happens | Card |
|---|---|---|
| Clustering's budget | above 80% of the budget a release's clustering runs in parts (card B-41, section 2); in one process there is no exemption (card B-42). In parts only a call run as one process is checked: refused over the profile's `cluster_cpu_min_max` (20000) or without the key, exit 2 (cards B-45, B-42). The one-process estimate that chooses parts is a fit by protein count, extrapolated above 10.6 M proteins. From about 74 M proteins a part of the NR90 step's prefilter would spend 240 CPU-minutes or more on its own k-mer table of the whole target (derived, section 2), so no part fits the budget; that call then runs as one process under `cluster_cpu_min_max` (DEC-29), or is refused without the key | B-36, B-37, B-41, B-45, B-42 |
| Ingest of a stage over about 73 Gbp | `build-stage` refuses before any step (exit 2): one ingest process stores about 4.1 Mbp/s (derived: 10^9 / (4.11 × 60), the rate of 4.11 CPU-minutes per Gbyte of FASTA not held by another stage fitted on the ingest records of nine stages, wilkcomp02, 2026-11-16, `planning/measurements/2026-11-16_ingest_estimate.md`), so it would pass 300 CPU-minutes. Split the stage into smaller stages. Card B-61 adds two terms the estimate and the first-pass cut price: 0.26 CPU-minutes more per Gbyte of FASTA out of `.gz` objects, and 0.14 per Gbyte in records under `--min-contig-len` (read and dropped, not stored), both fitted on the ingest arms of cards B-58 and B-61, wilkcomp02, 2026-11-21 (`planning/measurements/2026-11-21_ingest_terms.md`). With a least length `build-stage` counts the records' lengths in the read it makes of every `.gz` object anyway, before any step | B-30, B-52, B-61 |
| Shard size is Pfam's | shards are cut at 80% of the budget at Pfam's rate (7.96 CPU-minutes per million residues, measured in C-10). A library more than 1.25 times slower per residue than that (derived: 1 / 0.8; above 9.95 CPU-minutes per million residues, derived) passes 300 CPU-minutes per shard, and the run record says `over_cpu_budget`. Lower `--scan-cpus` does not help, since the budget counts CPU-minutes | C-11, C-13 |
| `pod_run.sh` CPU quota | the unit's quota is `--threads` of `pod_run.sh` (default the night cap, 56), fixed at launch, whatever `--scan-jobs` × `--scan-cpus` is. By day it is above the day cap: the day cap is held by `build-stage` and `run-step`, not by the quota. A `run-step` launched alone keeps the thread count it chose at its start until it ends (at most 300 CPU-minutes) | C-07, C-11, C-12 |
| What the allowance sees | each reading is 5 s of CPU by owner, taken once per launch: work of ours that starts after a shard is launched is subtracted only at the next launch (a shard runs about an hour), a process born and ended inside the window is not seen, and `run-step` does not refuse `--threads` above the allowance (only above the cap). So the total can pass the cap until the build's next launch; leave a margin (section 2). The reading costs 5 s of wall time per launch and per `run-step` | C-28 |
| The tree is newer than the image | the default images on the pod are built from `main` at `faec1f4` (2026-11-13, card C-32), which holds the locked environment and MinCED; `plan/task-cards` has cards since, so the tree's source is bound in with `PYTHONPATH`, with no dependency directory (section 0). A new image is checked with its own suite before use (section 8). The 50 Gbp build (`r50-driver`) keeps the old image `bio-box-test_74b3e05.sif` until it is done (section 0) | 0-02, C-29, C-32 |
| `rL.*` releases on `/stor` | they are in the pre-B-17 layout: current readers and `verify_manifest` may not read them. `rL.1` and `rL.2` also fail verification on one file, `l0/l0_manifest.parquet` | B-17, B-22 |
| Search packs and runs inside an old root | a root written before card W-03 may hold `search_pack/` and `search/` (the pack and runs were then written into the root). Nothing reads or writes them now; the manifest leaves them out (`catalog.EXCLUDED_TREES`). Build the pack again into the pack directory (section 7) | W-03, W-13 |
| No detached search in a unit | `search run` without `--wait` in a `pod_run.sh` unit is refused (exit 2): the unit would stop the detached runner when the command returns (section 7). Use `--wait`; `search status` and `search cancel` work on a `--wait` run from another shell | W-13 |
| `pod_run.sh` and the profile | `pod_run.sh --profile` sets the unit's limits only; it does not pass the profile to `bio-box` (no `BIOBOX_PROFILE` in the image). Give `bio-box` its own `--profile`, or the pack, runs and work directories (section 7) | W-03, W-13 |
| Older outputs are named by hand | An output directory written before card W-29 has no `RUN` file, and neither has a lone file such as `hits.tsv`: give those to `results archive` with `--with` (a DIR whose `recipe.yaml` is not the run's is refused). Directories written since are found with `--under`, and the run's record holds the user's command line (`limits_json`, key `command`) | W-28, W-29 |
| The bulk area is not there | `results flush`, `list` and `get` exit 2 when the profile's `bulk` (`/stor/scratch/Wilke/if2453/all-the-data`) does not exist; `archive` still spools. Since card W-33 (DEC-42) `results` does not use the profile's `durable` (`/stor/work/Wilke/if2453/all-the-data`, which has never existed). The image sees `bulk` only with `--bind` | W-28, W-33 |
| Spooled runs are on `/tmp` | until a flush reaches the 64 MiB floor, a run's archive is only in the spool on local disk, which a reboot may clear, as it clears the run itself | W-28 |
| `search hmm --positive` reads all contig labels | the accession or header of the positive control is looked up in every row group of `contig_label`: no table is sorted by accession, and a header substring cannot prune. The contig's genes are then read from its tape by contig uid, which prunes. Not measured on a large release | W-07 |
| Stages without label files | a release over stages ingested before card B-27 and after it (`rM.2`: S1, P1 and P2 have no `contig_label` files, P3 to P6 have them) reads the labels of the first from their `contig_occurrence`, which is sorted by source record, so a lookup by contig there scans every row group of those stages; the labelled stages still prune. `release verify` warns, naming the stages, and `bio-box releases` shows `partial(not S1,P1,P2)`. Before card W-36 the contigs of those stages had no accession, and `find --accession` refused them. Since 2026-11-15 S1, P1 and P2 have label files (`bio-box stage labels`, card C-34, section 2), so a release defined over them now is fully labelled; `rM.2` and the older releases do not list those files and read as before (limit unchanged for them), and `rM.1` (defined, no manifest) reads its stages' directories and shows `contig_label yes` | W-18, W-36, C-34 |

Found while writing this runbook, no card yet (reported to the PI):

- The card text says `bio-box doctor`; the command is `python -m biobox.doctor`.

## 12. Contact

Contact the PI.

## Appendix A. Commands run

Run on 2026-11-10 between 07:25 and 07:45 (pod local time), in `/tmp/if2453/c06`, with units named
`c06-*`, the scratch profile of Appendix B, and the image of section 0. "Last line" is the last line
the command printed. A command that prints nothing has `(no output)`. Variables were set as in
section 0.

Rows dated before 2026-11-13 ran in the image that section 0 named then, `bio-box-test_74b3e05.sif`,
with the dependency directory `/tmp/if2453/pilot_s1/pydeps` after the tree's `src`. The rows marked
C-29 were run on 2026-11-13 by card C-29 with the images of sections 0 and 8, the tree of the C-29
branch (`TREE=/tmp/if2453/ci/C-29`) and the real profile, in units named `c29-*` and `ci-*`. The rows
marked C-32 were run on 2026-11-13 between 20:25 and 23:50 (pod local time) by card C-32 with the images of
`faec1f4` (sections 0 and 8), the tree of the C-32 branch (`TREE=/tmp/if2453/ci/C-32`) and the real profile,
in units and scopes named `c32-*` and `ci-C-32-*`.

The rows of section 7, and the rows marked W-13, were run on 2026-11-10 between 15:35 and 15:42 (pod
local time) by card W-13, in `/tmp/if2453/w13` (`WORK`; `ROOT=$WORK/root`, `BBTMP=$WORK/tmp`,
`PROFILE=$WORK/profile.yaml`), with units named `w13-*`, the tree of the W-13 branch
(`TREE=/tmp/if2453/ci/W-13`) and the same image. Its scratch profile is Appendix B's with `tmp`,
`durable` and `bulk` under `/tmp/if2453/w13` and `max_threads_day` and `max_threads_night` 4. The
fixture of Appendix B was built there first, with the section 2 command as unit `w13-build` and
`--threads 4` (`pod_run: w13-build exited 0`). The two searches that were cancelled and stopped
used the runner's test hook `--fault timeout --wall-s 900` (its worker waits until it is stopped),
so that they ran long enough to be watched; `--fault` is not for real searches.

The rows marked W-28 were run on 2026-11-12 between 23:44 and 23:53 (pod local time) by card W-28, in
`/tmp/if2453/w28`, on the `rN.3` RNA polymerase run `599bea5d471c84759a0eec02e2ca9225` of card W-25 and
its outputs in `/tmp/if2453/w25` (bound read-only), with two scratch profiles: the real profile with
`tmp`, `durable` and `bulk` under `/tmp/if2453/w28/one` or `/tmp/if2453/w28/two`, and the real floor
(67108864). `DURABLE` was the scratch `durable`, never `/stor`. Each ran in a unit `w28-*` with
`MemoryMax=8G`, `CPUQuota=100%` and nice 19, through the script `/tmp/if2453/w28/run.sh` (the same
`singularity exec` as `pod_run.sh`, waiting for the unit), and `results list` once through
`pod_run.sh` as written in section 7.

The rows marked C-33 were run on 2026-11-15 between 01:29 and 02:08 (pod local time) by card C-33 part 1 with the
image of `faec1f4` (section 0), the tree of the C-33 branch (`TREE=/tmp/if2453/ci/C-33`), the real profile (the
rehearsal: a copy with its own `tmp`) and the real data root, through `scripts/stress/build_stage_pod/c33_driver.sh`
in units named `c33-*`.

The rows marked C-24 were run on 2026-11-15 between 07:29 and 14:37 (pod local time) by card C-24 with the image of
`faec1f4` (section 0), the tree of the C-24 branch (`TREE=/tmp/if2453/ci/C-24`), the real profile with its own `tmp`
(`/tmp/if2453/c24/tmp`; the rehearsal: Appendix B's profile at 4 threads) and the real data root, through
`scripts/stress/build_stage_pod/c24_driver.sh` in units named `c24-*`.

The rows marked C-26 were run between 2026-11-15 20:24 and 2026-11-16 10:33 (pod local time) by card C-26 part 2 with the image of `faec1f4`
(section 0), the tree of the C-26-2 branch (`TREE=/tmp/if2453/ci/C-26-2`), the real profile with its own `tmp`
(`/tmp/if2453/c26/tmp`; the rehearsal: a scratch profile with the real thread caps and `cpu_min_per_process: 1`, so that
gene calling runs in batches) and the real data root, through `scripts/stress/build_stage_pod/c26_driver.sh` in units
named `c26-*`.

The rows marked C-48c were run on 2026-11-20 between 08:35 and 17:08 (pod local time) by card C-48c part 1 (stage `V1`)
with the image of `faec1f4` (section 0), a copy of the `task/C-48c-1` tree at `6c36633` (`TREE=/tmp/if2453/c48c/tree`),
the real profile with its own `tmp` (`/tmp/if2453/c48c/tmp`; the rehearsal: a scratch profile with the real caps and
`cpu_min_per_process: 300`) and the real data root, through `scripts/stress/build_stage_pod/c48c_v1_driver.sh` in units
named `c48c-*` (`planning/measurements/2026-11-20_stage_V1.md`).

The rows marked A-12 were run on 2026-11-21 (pod local time) by card A-12 with the image of `faec1f4` (section 0), a copy
of the `task/A-12` tree (`TREE=/tmp/if2453/a12/tree`), the real profile (each rehearsal: a copy with its own `tmp`,
`durable` and `bulk` under the stage's scratch directory and `small_file_floor_bytes: 1000`), `STAGES_HOME=/tmp/if2453/a12/stages`,
through `scripts/stress/build_stage_pod/stage_driver.sh` in units named `v2-rh-*` and `zx1-rh-*`. Nothing was written in
the data root; each rehearsal's backup went to its own scratch directory. `ZX1` is a conf made for the rehearsal only
(`SPX1`'s shape: depth `called`, `MIN_CONTIG_LEN=5000`, no library, `CRISPR=yes`), not a stage; on the final tree it
was given through `STAGE_CONF` (only `rehearse` may take a conf that is not the tree's own) and each rehearsal unit
ran at a quota of 3 (`RH_Q=3`) beside the release train.

| Section | Command | Date run | Last line |
|---|---|---|---|
| 1 | `ls -d "$ROOT/STOP"` | 2026-11-10 | `ls: cannot access '/tmp/if2453/c06/root/STOP': No such file or directory` |
| 1 | `uptime` | 2026-11-10 | ` 07:26:38 up 11 days, 12:56,  7 users,  load average: 23.99, 23.10, 17.69` |
| 1 | `top -b -n 1 -o %CPU -w 120 > "$WORK/top.txt"` | 2026-11-10 | `(no output)` |
| 1 | `head -n 15 "$WORK/top.txt"` | 2026-11-10 | `2375504 if2453      39  19 8039140   1.2g  97688 R  18.8   0.1   1:50.74 python` |
| 1 | `systemctl --user list-units --type=service --type=scope --no-pager` | 2026-11-10 | `To show all installed unit files use 'systemctl list-unit-files'.` |
| 1 | `df -h /tmp` | 2026-11-10 | `/dev/sdc2       1.1T  165G  879G  16% /` |
| 1 | `biopy -m biobox.doctor --profile "$PROFILE"` | 2026-11-10 | `}` (the JSON shows `"cgroup_memory_max": "8 GiB"`) |
| 1 | C-29: `biopy -m biobox.doctor --profile "$PROFILE"` in `bio-box_64f1bf0.sif` | 2026-11-13 | `}` (the JSON shows `"cgroup_memory_max": "8 GiB"`, `mmseqs` `18.8cc5c`, `HMMER 3.4`, `INFERNAL 1.1.5`, `pyrodigal` `3.7.1`) |
| 2 | `pod_run.sh ... c06-build build-stage ...` | 2026-11-10 | `pod_run: log /tmp/if2453/c06/tmp/logs/c06-build.log; watch: systemctl --user status c06-build` (the first launch ran without `--digest`; the same command with `--digest` ran as `c06-rebuild`, below) |
| 2 | C-29: `pod_run.sh --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --mem 2G --threads 1 ... c29-digest --help` (section 0's new image and digest) | 2026-11-13 | `pod_run: c29-digest exited 0` (before it, `pod_run: image ... sha256:cb7353f8...afba3` at launch) |
| 2 | C-32: `pod_run.sh --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --mem 2G --threads 1 --log ... c32-digest --help` (section 0's image of `faec1f4` and its digest) | 2026-11-13 | `pod_run: c32-digest exited 0` (before it, at launch, `pod_run: image /stor/home/if2453/bio-box/images/bio-box_faec1f4.sif sha256:d67300aa...f098a`) |
| 2 | `systemctl --user status c06-build --no-pager` | 2026-11-10 | `└─2081436 /opt/bio-box/.venv/bin/python -m biobox.cli stage inputs --root /tmp/if2453/c06/root --gene-call-version pyrodigal-3.7.1-gv-0.3.2-p2 --stage S0 --genomes /tmp/if2453/c06/inputs/genomes-S0.json` |
| 2 | `tail -n 3 "$BBTMP/logs/c06-build.log"` | 2026-11-10 | `pod_run: c06-build exited 0` |
| 2 | `grep "steps done" "$BBTMP/logs/c06-build.log"` | 2026-11-10 | `build-stage: stage S0 and release rC6.1: all 13 steps done` (run on the `c06-rebuild` log) |
| 2 | `ls "$ROOT/runs/stage=S0"` | 2026-11-10 | `tapes.json` |
| 2 | second call, `pod_run.sh ... --digest "$DIGEST" ... c06-build-again build-stage ...` (and `c06-rebuild`) | 2026-11-10 | `pod_run: c06-rebuild exited 0` (every step `skipped: run record and outputs present`) |
| 2 | second stage and release, `... c06-s1g build-stage ... --stage S1 --release rC6.2 --stages S0,S1 ...` | 2026-11-10 | `pod_run: c06-s1g exited 0` |
| 2 | `pod_run.sh ... --threads 2 c11-build build-stage ... --scan-jobs 2 --scan-cpus 1` | not run with `pod_run.sh`; tested on the fixture | `tests/r2/test_build_stage.py` (card C-11) runs `build-stage --scan-jobs 2 --scan-cpus 2` on the fixture with the scan in 7 shards (2026-11-10). No real Pfam scan was run |
| 3 | `touch "$ROOT/STOP"`, then a launch | 2026-11-10 | `pod_run: c06-s1 exited 75` (log: `STOP exists; not starting stage S1`) |
| 3 | `touch "$ROOT/STOP"` while `S1.igr` ran (unit `c06-s1d`) | 2026-11-10 | `pod_run: c06-s1d exited 75` (log: `STOP appeared; not publishing S1.igr, staging left at ...`) |
| 3 | `rm "$ROOT/STOP"` | 2026-11-10 | `(no output)` |
| 3 | `systemctl --user stop c06-s1e` while `rC6.2.cluster` ran | 2026-11-10 | `(no output)`; log: `build-stage: rC6.2.cluster exited 143; stopping here; the next call resumes at this step`, the log's last line then (before card C-13 the wrapper wrote no exit line after a stop; its trap is tested by `tests/r1/test_pod_run.py`, and on the pod by W-13, next row) |
| 3 | W-13: `systemctl --user stop w13-stop` while a search ran in it (section 7) | 2026-11-10 | `(no output)`, exit 0; the log's last two lines: `pod_run: w13-stop received SIGTERM`, then `pod_run: w13-stop exited 1` |
| 4 | relaunch after the stop (unit `c06-s1g`) | 2026-11-10 | `pod_run: c06-s1g exited 0` |
| 4 | `ls -d "$ROOT" "$BBTMP"` | 2026-11-10 | `/tmp/if2453/c06/tmp` |
| 4 | `find "$ROOT/runs" -name '*.publishing.json'` | 2026-11-10 | `(no output)` |
| 5 | record one-liner (before card C-14: now `rb.py record`, same output; see Not yet tested) | 2026-11-10 | `{'stage': 'S0', 'step': 'genecall', 'wall_s': 3.446, 'cpu_min': 0.066808, 'peak_rss_bytes': 335257600, 'threads': 2, 'exit_code': 0, 'over_cpu_budget': False} inherited 5 outputs` |
| 5 | all records, DuckDB | 2026-11-10 | `  24 rows                                                         6 columns` |
| 5 | ledger totals, DuckDB | 2026-11-10 | `│ NULL    │ rC6.2   │ cluster             │       2 │   1707 │   1684 │       23 │          0 │` (then the table's bottom border) |
| 5 | balance and chain checks | 2026-11-10 | `chain (L-03): []` |
| 6 | verify `rC6.2` | 2026-11-10 | `rC6.2 stages ['S0', 'S1'] files 41 hash 5d2522bbd240fc3c9f40c397405ad4cb problems 0` (run as a python one-liner calling `catalog.verify_manifest`, before `bio-box release verify` existed) |
| 6 | `bio-box release verify --root "$ROOT" --release rC6.2`, and with `--previous rC6.1` | not run on the pod; tested on the fixture | `tests/r2/test_build_stage.py` (card C-13): exit 0 and `release ...: verified` on a built release, exit 1 naming the file on a damaged copy, and `append-only against ...: ok` or `... rewritten` |
| 6 | open the catalog of `rC6.2` | 2026-11-10 | `contigs 3` |
| 6 | verify `rC6.1` | 2026-11-10 | `rC6.1 stages ['S0'] files 25 hash 98fbb4855e3d7e997db13336c32b7864 problems 0` (the python one-liner, as above) |
| 7 | `pod_run.sh ... w13-pack pack build ... --profile "$PROFILE"` | 2026-11-10 | `pod_run: w13-pack exited 0` (the pack in `$BBTMP/packs/release=rC6.1/16f032d9f9785d4852e2192fd63996be`; nothing under `$ROOT`) |
| 7 | `bio-box pack verify --root "$ROOT" --release rC6.1 --profile "$PROFILE"` | 2026-11-10 | `pack rC6.1: verified` |
| 7 | `pod_run.sh ... w13-search search run ... --profile "$PROFILE" --wait` | 2026-11-10 | `pod_run: w13-search exited 0` (log, before it: `search run: 77e72f990d18af9b0e4420807244e2e3 running; pending record /tmp/if2453/w13/tmp/search/if2453/runs/pending/run=77e72f990d18af9b0e4420807244e2e3.json`, then the run id and `ok`) |
| 7 | `systemctl --user status w13-cancel --no-pager` while a search ran in it | 2026-11-10 | the unit's process tree (`sh`, `Singularity runtime parent`, the runner `python -m biobox.cli search run ...`, its worker); `systemctl --user show -p Type -p KillMode w13-cancel`: `Type=simple`, `KillMode=control-group` |
| 7 | `bio-box search status "$RUN" --root "$ROOT" --profile "$PROFILE"`, from another shell while unit `w13-cancel` ran the search `131313131313131313131313131313c1` | 2026-11-10 | `{"run_id": "131313131313131313131313131313c1", "status": "running"}` |
| 7 | `bio-box search status "$RUN" --root "$ROOT" --profile "$PROFILE"` of the `ok` run | 2026-11-10 | `{"run_id": "77e72f990d18af9b0e4420807244e2e3", "status": "ok", "error": null, "rounds": 1, "final_round": 1, "stop_reason": "max_rounds"}` |
| 7 | `bio-box search cancel "$RUN" --root "$ROOT" --profile "$PROFILE"`, from another shell, of the running `131313131313131313131313131313c1` | 2026-11-10 | `(no output)`, exit 0. The unit's log then ended `131313131313131313131313131313c1	stopped` and `pod_run: w13-cancel exited 1`; `search status` then: `{"run_id": "131313131313131313131313131313c1", "status": "stopped", "error": "cancelled", "rounds": null, "final_round": null, "stop_reason": null}` |
| 7 | `systemctl --user stop w13-stop` while it ran the search `13131313131313131313131313131351`, then `search status` | 2026-11-10 | `{"run_id": "13131313131313131313131313131351", "status": "stopped", "error": "cancelled", "rounds": null, "final_round": null, "stop_reason": null}`; the log ended `pod_run: w13-stop received SIGTERM`, `pod_run: w13-stop exited 1` |
| 7 | `pod_run.sh ... w13-nowait search run ... --profile "$PROFILE"` (no `--wait`) | 2026-11-10 | `pod_run: w13-nowait exited 2`; log, before it: ``refused: search run without --wait in the pod_run.sh unit w13-nowait: the unit ends when this command returns, and systemd stops the detached runner with it. Add --wait: the run then keeps the unit until it closes, and `bio-box search status` and `search cancel` work on it from another shell`` |
| 7 | `bio-box search hits "$RUN" --root "$ROOT" --profile "$PROFILE"` | 2026-11-10 | `protein	01563e192ab22a5931d55e224a2dbb07	2598.22509765625	2598.05859375	0.0	0	1132	1	keep` |
| 7 | `bio-box search hits ... --format tsv --out "$WORK/hits.tsv"` | 2026-11-10 | `(no output)`, exit 0 |
| 7 | `bio-box search hits ... --format faa --out "$WORK/hits.faa"` | 2026-11-10 | `(no output)`, exit 0 |
| 7 | `bio-box nbr "$RUN" ... --format tsv --out "$WORK/nbr"` | 2026-11-10 | `(no output)`, exit 0; one file `locus_NC_001416.1_1afb879accb6db3171514adc98a253cb.tsv` |
| 7 | `bio-box nbr summarize "$RUN" ... --by pfam,nr50` | 2026-11-10 | `nr50		true					0	0.0	0	0	genome_uid			` |
| 7 | `bio-box export proteins ... --out "$WORK/proteins.faa"` | 2026-11-10 | `(no output)`, exit 0 |
| 7 | `bio-box search cancel "$RUN" ...` of a run that has closed | not run on the pod by W-13; tested | `tests/r2/test_micro_s0_search.py` (card W-13): exit 0, and nothing is signalled. Card C-06 ran it on the pod before W-03 (`--root` alone, runner already gone): `(no output)`, exit 0 |
| 7 | `ls -d "$ROOT/search_pack" "$ROOT/search"` after every command above | 2026-11-10 | `ls: cannot access '/tmp/if2453/w13/root/search': No such file or directory` (and the same for `search_pack`): the search wrote nothing under the root |
| 7 | W-28: `results list --profile` the real profile | 2026-11-12 | `refused: the profile's durable storage /stor/work/Wilke/if2453/all-the-data does not exist (it is made by the PI, not by bio-box)`, exit 2 |
| 7 | W-28: `results archive "$RUN" ... --with` the `search hmm` DIR alone (profile `two`) | 2026-11-12 | `spool /tmp/if2453/w28/two/tmp/results/spool: 1 runs, 12492800 bytes; ...` (2,590 files) |
| 7 | W-28: `results flush` of that spool | 2026-11-12 | `results flush: the spool's 1 runs make a bundle of 12503040 bytes, under the floor of 67108864 bytes (...); nothing written to /tmp/if2453/w28/two/durable/results, the runs stay spooled. ...`, exit 0; the results area stayed empty |
| 7 | W-28: `results archive "$RUN" ...` with the `search hmm` DIR and the five `nbr flanks` DIRs (profile `one`) | 2026-11-12 | `spool ...: 1 runs, 164618240 bytes; ...` (14,264 files, sha256 `64cdbd66...7b77`, 9.6 s) |
| 7 | W-28: the same command again | 2026-11-12 | the same line; before it `results archive: run 599bea5d471c84759a0eec02e2ca9225 is already kept, sha256 64cdbd66...7b77, in .../spool/599bea5d471c84759a0eec02e2ca9225.tar; nothing written`, exit 0 |
| 7 | W-28: `results archive "$RUN" ...` with other outputs into profile `two`, which keeps the run already | 2026-11-12 | `refused: run 599bea5d471c84759a0eec02e2ca9225 is already archived in ... with sha256 9c305398...d7cf; this archive would be sha256 481bbb76...6fef (...). An archive is never overwritten`, exit 2 |
| 7 | W-28: `results flush --profile "$PROFILE"` (profile `one`, unit `w28-flush`) | 2026-11-12 | `/tmp/if2453/w28/one/durable/results/results-20261112-20261112-493d4af66eeb856b.tar	1 runs	164628480 bytes	sha256 5ae58462ba605c4289e08804eb03a605ad34f42a0a86db54d6606785026b379c` (7.8 s; `sha256sum` of the file printed the same) |
| 7 | W-28: `pod_run.sh ... w28-podrun-list results list --profile "$PROFILE"` (with `--bind "$DURABLE"`) | 2026-11-12 | `pod_run: w28-podrun-list exited 0` (before it, the run's line naming the bundle, and `spool ...: 0 runs, 0 bytes; ...`) |
| 7 | W-28: `results get "$RUN" --profile "$PROFILE" --out "$WORK/back"` (unit `w28-get`) | 2026-11-12 | the run's manifest line; before it `wrote /tmp/if2453/w28/back: 14264 files` (8.7 s). `diff -r` of `back/run` and each `back/outputs/<name>` against the originals: no difference |
| 8 | `sh scripts/pod_pytest.sh C-06 tests/r0 -k nothing_matches_this` (laptop) | 2026-11-10 | `140 deselected in 1.09s` (exit 5: nothing selected) |
| 8 | `sh scripts/pod_pytest.sh C-06 tests/r0/test_runbook.py` (laptop) | 2026-11-10 | `20 passed in 3.48s` |
| 8 | `sh scripts/pod_pytest.sh C-06 --shards 8` (laptop) | 2026-11-10 | `shard 7: 121 passed, 8 xfailed in 509.90s (0:08:29)` (eight shard lines, no failure; 1023 passed, 10 skipped, 8 xfailed in all) |
| 8 | C-29: the image check, `detached_suite.sh --own image-64f1bf0 2` (pod) | 2026-11-13 | the full suite ran through a script with the same units, binds and test split before `--own` was added to `detached_suite.sh`: shard lines `894 passed, 14 skipped, 59 warnings in 3195.94s (0:53:15)` and `828 passed, 6 skipped, 24 warnings in 4777.45s (1:19:37)`. `--own` itself, on a two-test selection (`-k 'test_the_runbook_has_commands or test_d05_cross_host_manifest_hash_equal'`): `1 passed, 907 deselected in 6.98s` and `1 passed, 1 skipped, 832 deselected, 1 warning in 12.34s` |
| 8 | C-29: `sh scripts/pod_pytest.sh C-29 tests/r0/test_runbook.py -k c29` (laptop) | 2026-11-13 | `5 failed, 2 passed, 38 deselected in 3.97s` (before the change, in the old image: the card's tests failing first) |
| 8 | C-29: `sh scripts/pod_pytest.sh C-29 tests/r0` (laptop; the new default image) | 2026-11-13 | `203 passed in 7.72s` |
| 2 | E-12: `pod_run.sh --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --bind /tmp/if2453 --bind /tmp/if2453/r10/root:/tmp/if2453/r10/root:ro --env PYTHONPATH="$PYTHONPATH_POD" --mem 16G --threads 4 e12-p1 run-step ... --stage P1 --step crispr-minced-0.4.2-w8-nr3-r23x47-s26x50 --threads 4 -- python -m biobox.cli stage crispr ... --cpus 4 ...` (image `bio-box_faec1f4.sif`, into a scratch view of the read-only root; units `e12-p2`, `e12-s1` the same for P2 and S1) | 2026-11-13 | `pod_run: e12-p1 exited 0` (before it, `run-step: P1.crispr-minced-0.4.2-w8-nr3-r23x47-s26x50 published 3 files`; P2 and S1 also exited 0) |
| 2 | E-15: `pod_run.sh --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --bind /tmp/if2453 --bind /tmp/if2453/r10/root:/tmp/if2453/r10/root:ro --env PYTHONPATH="$PYTHONPATH_POD" --mem 16G --threads 3 e15-near-p1 run-step ... --stage P1 --step crispr-minced-0.4.2-w8-nr2-r23x47-s26x50-cas1kb-caspfam1-pfam-38.2 --threads 3 -- python -m biobox.cli stage crispr --near-cas --library pfam --library-version 38.2 ... --cpus 3 ...` (image `bio-box_faec1f4.sif`, into a scratch view of the read-only root after the default step `e15-nr3-p1`; units `e15-near-p2`, `e15-near-s1` the same for P2 and S1) | 2026-11-14 | `pod_run: e15-near-p1 exited 0` (before it, `run-step: P1.crispr-minced-0.4.2-w8-nr2-r23x47-s26x50-cas1kb-caspfam1-pfam-38.2 published 3 files`; P2 and S1 also exited 0) |
| 2 | C-33 rehearsal: `scripts/stress/build_stage_pod/c33_driver.sh rehearse` (a scratch root `/tmp/if2453/c33/rehearsal` of symlinks, a scratch profile; units `c33-rh-nr3-s1`, `c33-rh-near-s1`: `pod_run.sh --profile ... --image "$IMAGE" --digest "$DIGEST" --mem 16G --threads 4 --bind /tmp/if2453 --env PYTHONPATH="$TREE/src" --log ... <unit> run-step ... --root /tmp/if2453/c33/rehearsal --stage S1 --step crispr-<producer> --threads 4 -- python -m biobox.cli stage crispr [--near-cas --library pfam --library-version 38.2] --root /tmp/if2453/c33/rehearsal --stage S1 --cpus 4 --tmp ... --seq-stages S1,P1,P2,P3,P4,P5,P6`) | 2026-11-15 | `rehearsal: OK` (before it, `rehearsal: S1 near: 3 files byte-identical to /tmp/if2453/e15/view`; both units `exited 0`) |
| 6 | C-33: `bio-box release verify --root "$ROOT" --release rM.2` and `--release rN.3` (the real root, bound read-only; before the first write and after the last) | 2026-11-15 | `release rN.3: verified (stages S1,P1,P2, 60 files, 34 artifacts, manifest hash eee598acd16324d1dd73349cfd6d931f)` both times (and `release rM.2: verified (..., 158 files, 154 artifacts, manifest hash 2239df7b92ec775058fb9c2ddae3609e)` both times) |
| 2 | C-34 rehearsal: `scripts/stress/build_stage_pod/c34_driver.sh rehearse` (a scratch root `/tmp/if2453/c34/rehearsal` of symlinks to S1's, P1's and P2's `contig_occurrence` and ingest ledgers, a scratch profile; units `c34-rh-s1`, `c34-rh-p1`, `c34-rh-p2`: `pod_run.sh --profile ... --image "$IMAGE" --digest "$DIGEST" --mem 8G --threads 2 --bind /tmp/if2453 --env PYTHONPATH="$TREE/src" --log ... <unit> run-step ... --root /tmp/if2453/c34/rehearsal --stage S1 --step labels --threads 2 -- python -m biobox.cli stage labels --root /tmp/if2453/c34/rehearsal --stage S1 --cpus 2 --tmp ...`), then `release verify` of the six releases on a view of the root with those files in place, by the code before the card and by the card's | 2026-11-15 | `rehearsal: OK` (before it, `release rM.2: verified (..., manifest hash 2239df7b92ec775058fb9c2ddae3609e)` with the card's code; the code before the card: 6 of 6 releases `not in manifest: l0seq/contig_label/stage=<S>/part-0.parquet`) |
| 2 | C-34 oracle: `c34_driver.sh oracle` (unit `c34-oracle-s1`: `pod_run.sh ... c34-oracle-s1 stage ingest --root /tmp/if2453/c34/oracle/root --stage S1 --objects /tmp/if2453/r10/inputs/S1/objects.json --tmp ...`, then `c34_oracle.py`) | 2026-11-15 | `oracle: same` (the label files' sha256 `a297d983…` equal) |
| 6 | C-34: `bio-box release verify --root "$ROOT" --release R` for `rN.1a`, `rN.1b`, `rN.1`, `rN.2`, `rN.3`, `rM.2` (the real root, bound read-only; before the first write and after the last) | 2026-11-15 | `release rM.2: verified (stages S1,P1,P2,P3,P4,P5,P6, 158 files, 154 artifacts, manifest hash 2239df7b92ec775058fb9c2ddae3609e)` both times, and the other five `verified` with their manifest hashes unchanged |
| 2 | C-34: `c34_driver.sh run`: the step command of the rehearsal with `--root /tmp/if2453/r10/root` and a copy of the real profile whose `tmp` is `/tmp/if2453/c34/tmp-real`, on S1, P1, P2, one unit at a time (units `c34-s1`, `c34-p1`, `c34-p2`; `planning/measurements/2026-11-15_label_files_old_stages.md`) | 2026-11-15 | `pod_run: c34-p2 exited 0` (each unit `exited 0` after `published 2 files`) |
| 2 | C-33: `c33_driver.sh run`: the step command of the rehearsal with `--root /tmp/if2453/r10/root` and the real profile, the default producer on S1, P1 to P6, then the filtered one, at most 5 units of 4 threads at once (units `c33-nr3-<s>-<n>`, `c33-near-<s>-<n>`; card C-33 part 1, `planning/measurements/2026-11-15_crispr_arrays_on_built_stages.md`) | 2026-11-15 | `pod_run: c33-near-p6-14 exited 0` (every one of the 14 units `exited 0` after `published 3 files`) |
| 2 | C-24 rehearsal: `c24_driver.sh rehearse` (the fixture in `/tmp/if2453/c24/rh/root`: stage S0 and `rC24.1` built whole, then unit `c24-rh-s1`: `pod_run.sh ... build-stage --profile ... --root ... --stage S1 --release rC24.3 --stages S0,S1,PLX --genomes ... --objects ... --library pfam 38.2 <Pfam-A.hmm.gz> gathering --crispr --threads 4` and one scan job of 4 threads, a release over a stage with no files) | 2026-11-15 | `pod_run: c24-rh-s1 exited 2` (before it, `build-stage: refused before rC24.3.cluster: release rC24.3: stage PLX has no gene-call run record (runs/stage=PLX/genecall.json), so its clustering cannot be estimated before launch (AGENTS §7.2)`, after the 8 stage steps); `release define --stages S0,S1,PLX`: `refused: stages ['PLX'] have no contig_index under /tmp/if2453/c24/rh/root: not ingested` |
| 6 | C-24: `bio-box release verify --root "$ROOT" --release R` for `rN.1a`, `rN.1b`, `rN.1`, `rN.2`, `rN.3`, `rM.2` (the real root, bound read-only; before the first write, after the stop and after the last write) | 2026-11-15 | `release rM.2: verified (stages S1,P1,P2,P3,P4,P5,P6, 158 files, 154 artifacts, manifest hash 2239df7b92ec775058fb9c2ddae3609e)` both times, and the other five `verified` with their manifest hashes unchanged |
| 2 | C-24: `c24_driver.sh run`: unit `c24-h1-1`, `pod_run.sh --profile ... --threads 40 --bind /tmp/if2453 --bind <Pfam dir>:ro ... build-stage --profile ... --root /tmp/if2453/r10/root --stage H1 --release rM.3 --stages S1,P1,P2,P3,P4,P5,P6,H1,PL1 --genomes ... --objects ... --library pfam 38.2 <Pfam-A.hmm.gz> gathering --crispr --threads 36`, 9 scan jobs of 4 threads; the full command is in `planning/measurements/2026-11-15_stage_H1.md`) | 2026-11-15 | `pod_run: c24-h1-1 exited 143`: stopped by the driver's rate guard after 9 of the scan's 14 shards were published (the guard judged a shard of 1,347 residues; DEC-43 then limited it to steps estimated at 24 CPU-minutes or more) |
| 2 | C-24: `c24_driver.sh run` again, unit `c24-h1-2`, the same `build-stage` command (a resume: every published step skipped) | 2026-11-15 | `pod_run: c24-h1-2 exited 2` (before it, `build-stage: refused before rM.3.cluster: release rM.3: stage PL1 has no gene-call run record (runs/stage=PL1/genecall.json), so its clustering cannot be estimated before launch (AGENTS §7.2)`, the expected end of a stage-only launch) |
| 2 | C-26 rehearsal: `c26_driver.sh rehearse` (a view `/tmp/if2453/c26/rh/root` of the data root with P1 and P2, their Pfam 38.2 scans and the tape version definitions linked; part 1's 315 PLSDB records as stage PLR; unit `c26-rh-1`: `pod_run.sh ... --threads 8 --mem 32G ... build-stage --profile ... --root ... --stage PLR --release rC26.3 --stages P1,P2,PLR --genomes ... --objects ... --library pfam 38.2 <Pfam-A.hmm.gz> gathering --crispr --threads 8`, two scan jobs of 4 threads, with `cpu_min_per_process: 1`, so that gene calling runs in 2 batches and the scan's plan copies 234 proteins' rows from P1 and P2; the driver writes `STOP` when the filtered CRISPR step publishes; then the same launch again, `c26-rh-2`) | 2026-11-15 | `rehearsal: OK` (before it, `pod_run: c26-rh-1 exited 75` after `run-step: /tmp/if2453/c26/rh/root/STOP exists; not starting rC26.3.cluster.plan`, and `c26_check.py exit 0: RESULT: all checks pass`; `c26-rh-2`: 8 steps `skipped: run record and outputs present`, the same refusal, exit 75, the view's listing unchanged) |
| 6 | C-26: `bio-box release verify --root "$ROOT" --release R` for `rN.1a`, `rN.1b`, `rN.1`, `rN.2`, `rN.3`, `rM.2` (the real root, bound read-only; before the first write and after the last) | 2026-11-15 | `release rM.2: verified (stages S1,P1,P2,P3,P4,P5,P6, 158 files, 154 artifacts, manifest hash 2239df7b92ec775058fb9c2ddae3609e)` before the build, and the other five `verified` with the manifest hashes of row C-24; after the stop and after the build (next rows) the same six lines |
| 2 | C-26: `c26_driver.sh run`: unit `c26-pl1-1`, `pod_run.sh --profile ... --threads 40 --mem 200G --bind /tmp/if2453 --bind <Pfam dir>:ro ... build-stage --profile ... --root /tmp/if2453/r10/root --stage PL1 --release rM.3 --stages S1,P1,P2,P3,P4,P5,P6,H1,PL1 --genomes ... --objects ... --library pfam 38.2 <Pfam-A.hmm.gz> gathering --crispr --threads 36`, 9 scan jobs of 4 threads (the full command is in `planning/measurements/2026-11-15_stage_PL1.md`) | 2026-11-15 | `pod_run: c26-pl1-1 exited 143`: stopped by the driver's rate guard after `inputs` and `ingest` were published (ingest 26.612 CPU-minutes against the estimate 33.267, 20.005% under; DEC-47 then accepted that one record) |
| 2 | C-26: `c26_driver.sh run` again (DEC-47 in the rate check), unit `c26-pl1-2`, the same `build-stage` command (a resume: `inputs` and `ingest` skipped; gene calling in 4 batch steps, the Pfam scan copying 216,270 proteins' rows from earlier stages and scanning the rest in 17 shards); the driver writes `STOP` when the filtered CRISPR step publishes | 2026-11-16 | `pod_run: c26-pl1-2 exited 75` (before it, `build-stage: /tmp/if2453/r10/root/STOP exists; stopping before rM.3.cluster.plan`, the expected end of the stage-only launch; the driver then removed its `STOP`) |
| 2 | C-35 rehearsal: `c35_driver.sh rehearse` (the fixture in `/tmp/if2453/c35/rh/root`: stage S0 and `rC35.0` built whole; S1's steps alone through release `rC35.gate` over `S0,S1,PLX`; then unit `c35-rh-1`: `pod_run.sh ... build-stage --profile ... --root ... --stage S1 --release rC35.rh --stages S0,S1 --genomes ... --objects ... --library pfam 38.2 <Pfam-A.hmm.gz> gathering --crispr --threads 4 --cluster-parts 2`, two scan jobs of 2 threads; its pack with `--parts 2 --jobs 2`, `release_examples.sh rC35.rh`, and the same launch again, `c35-rh-2`) | 2026-11-16 | `rehearsal: OK` (before it, `build-stage: stage S1 and release rC35.rh: all 15 steps done` with S1's 8 stage steps skipped and 32 clustering part records, `release rC35.rh: verified (stages S0,S1, 57 files, 7 artifacts, manifest hash b79a628d57bd13580c7704d143346e23)`, `pack rC35.rh: verified`, the release check `37 invariant(s) failed or missing` as the fixture holds no control, `c35-rh-2`: 14 steps skipped, 0 published, and `c35_check.py`: `checks: all pass`) |
| 6 | C-35: `bio-box release verify --root "$ROOT" --release R` for `rN.1a`, `rN.1b`, `rN.1`, `rN.2`, `rN.3`, `rM.2` (the real root, bound read-only; before the launch) | 2026-11-16 | `release rM.2: verified (stages S1,P1,P2,P3,P4,P5,P6, 158 files, 154 artifacts, manifest hash 2239df7b92ec775058fb9c2ddae3609e)`, and the other five `verified` with the manifest hashes of row C-24 |
| 2 | C-35: `c35_driver.sh run`: unit `c35-rel-1`, `pod_run.sh --profile ... --threads 40 --mem 200G --bind /tmp/if2453 --bind <Pfam dir>:ro ... build-stage --profile ... --root /tmp/if2453/r10/root --stage PL1 --release r26.11.1 --stages S1,P1,P2,P3,P4,P5,P6,H1,PL1 --genomes ... --objects ... --library pfam 38.2 <Pfam-A.hmm.gz> gathering --crispr --threads 18 --cluster-parts 24`, two scan jobs of 18 threads, which run the clustering parts (`planning/measurements/2026-11-16_release_r26.11.1.md`) | 2026-11-16 | `pod_run: c35-rel-1 exited 143`: stopped by the driver's rate guard after 143 release steps were published (`cluster.nr50.00.kmermatcher`, 19.307 CPU-minutes against the driver's estimate of 31.407); PL1's 8 stage steps `skipped` |
| 2 | C-35: `c35_driver.sh run` again (DEC-53 and DEC-55 in `c35_est.py`), unit `c35-rel-2`, the same `build-stage` command (a resume: PL1's 8 stage steps and the published clustering steps skipped; the rest of clustering, tokens, postings, dim, manifest and catalog published) | 2026-11-18 | `pod_run: c35-rel-2 exited 0`: `build-stage: stage PL1 and release r26.11.1: all 15 steps done` (`MemoryPeak=76676124672`, `CPUUsageNSec=164143188744000`; 449 run records, 15,312.59 CPU-minutes against 15,357.54 estimated) |
| 6 | C-35: `c35_driver.sh after`: `bio-box release verify --root "$ROOT" --release R` for `r26.11.1` and the six earlier releases `rN.1a`, `rN.1b`, `rN.1`, `rN.2`, `rN.3`, `rM.2` (root bound read-only), and `bio-box releases` | 2026-11-18 | `release r26.11.1: verified (stages S1,P1,P2,P3,P4,P5,P6,H1,PL1, 252 files, 160 artifacts, manifest hash 202b4cadaffeed5f5a0fa0cae7dedb06)`, all six earlier releases `verified` with unchanged manifest hashes; `bio-box releases` shows `r26.11.1` with `114629` genomes, `122626` contigs, `49102041` proteins, `contig_label yes` |
| 7 | C-35: `c35_driver.sh pack`: unit `c35-pack`, `pack build --root "$ROOT" --release r26.11.1 --model pfam-38.2="$PFAM" --profile "$PROFILE" --parts 10 --jobs 12`, then `bio-box pack verify --root "$ROOT" --release r26.11.1 --profile "$PROFILE"` | 2026-11-19 | `pod_run: c35-pack exited 0`: `pack f8ab9bd5c5a6c8858e60bf639323c457 written: 25 files, 29,293,903,636 bytes in shards and meta` (`MemoryPeak=51539607552`, `CPUUsageNSec=29931514854000`), `pack r26.11.1: verified` |
| 6 | C-35: `c35_driver.sh examples`: `THREADS=8 scripts/release_examples.sh r26.11.1` (root bound read-only), and `c35_driver.sh check` (`c35_check.py --dec27`) | 2026-11-19 | `release_examples.sh: r26.11.1: 2 examples, every invariant holds` (`39 ok`, `67 new`, both `[requires l1_crispr]` invariants `ok`); `c35_check.py`: `checks: all pass` (`930` new files, `20,907,311,935` bytes, `0` gone/changed/stray); durable backup `/stor/work/Wilke/if2453/all-the-data/root_backups/added_r26_11_1.tar` (`20,908,011,520` bytes, `930` members, sha256 `34db81c4…`, verified) |
| 6 | C-46 rehearsal: `WORK=/tmp/if2453/c46 bash scripts/stress/build_stage_pod/release_train.sh rehearse` (fixture in `/tmp/if2453/c46/rh/root`, real root bound read-only, `<= 4` threads: builds `S0`, `S1`, `r26.11.1`, complete `S2`, and `stored`-only `S3`; runs `--dry-run`, `run` cutting `r26.11.2` over `S0,S1,S2`, pack in 2 parts, `release_examples.sh`, `train_check.py`, then `--dry-run` and `--dry-run --same-stages`) | 2026-11-19 | `rehearsal: OK (r26.11.2 cut over S0,S1,S2; S3 excluded; r26.11.1 unchanged; pack verified; B-49 reuse verified)`: `release r26.11.2: verified (stages S0,S1,S2, 56 files, 10 artifacts, manifest hash e1124ff5e1bef40e4f4a5dffb0b8e3d9)`, `r26.11.1` hash `1d98a189639af04f395aa53450723623` unchanged, `pack r26.11.2: verified` (`96fd14a3daaae665b8713449e35ac439`), `root_added.tsv` (`200` files, `1,578,982` bytes, `0` gone/changed/stray), `announcement.md` written |
| 6 | C-46 real-root dry-run: `ROOT=/tmp/if2453/r10/root bash scripts/stress/build_stage_pod/release_train.sh --dry-run --date 2026-11-19` (and with `--same-stages --parts 24`; root bound read-only) | 2026-11-19 | `Next release: r26.11.2`, `Latest defined release: r26.11.1`, `Stages (9): S1,P1,P2,P3,P4,P5,P6,H1,PL1`, `New stages (0): (none)`, `Action: noop`; with `--same-stages --parts 24`: `Action: cut`, `Clustering: REUSE from r26.11.1 (card B-49; no MMseqs2 run; protein_seq rows: 49902840)` |
| 2 | C-48c rehearsal: `c48c_v1_driver.sh rehearse` (a view `/tmp/if2453/c48c/rh/root` of the data root with S1, P1 to P6, H1, PL1, their Pfam 38.2 scans and the tape version definitions linked, and C5's `l0seq` tables and runs; 184 V1 genomes as stage V1R; unit `c48c-rh-1`: `pod_run.sh ... --threads 4 --mem 32G ... build-stage --profile ... --root ... --stage V1R --depth annotated --genomes ... --objects ... --library pfam 38.2 <Pfam-A.hmm.gz> gathering --crispr --threads 4 --scan-cpus 4`; then the same launch again, `c48c-rh-2`) | 2026-11-20 | `rehearsal: OK` (before it, `build-stage: stage V1R (depth annotated): all 9 steps done`, `pod_run: c48c-rh-1 exited 0`, the scan plan copying 1,176 proteins' rows from earlier stages, `c48c_v1_check.py` `RESULT: all checks pass`; `c48c-rh-2`: every step skipped, the view's listing unchanged) |
| 6 | C-48c: `bio-box release verify --root "$ROOT" --release R` for `rN.1a`, `rN.1b`, `rN.1`, `rN.2`, `rN.3`, `rM.2`, `r26.11.1` (the real root, bound read-only; before the launch and after the build) | 2026-11-20 | `release r26.11.1: verified (stages S1,P1,P2,P3,P4,P5,P6,H1,PL1, 252 files, 160 artifacts, manifest hash 202b4cadaffeed5f5a0fa0cae7dedb06)` before and after, and the other six `verified` with the manifest hashes of rows C-26 and C-35 |
| 2 | C-48c: `c48c_v1_driver.sh run`: unit `c48c-v1-1`, `pod_run.sh --profile ... --threads 40 --mem 200G --bind /tmp/if2453 --bind <Pfam dir>:ro ... build-stage --profile ... --root /tmp/if2453/r10/root --stage V1 --depth annotated --genomes /tmp/if2453/s2/inputs/V1/genomes.json --objects /tmp/if2453/s2/inputs/V1/objects.json --library pfam 38.2 <Pfam-A.hmm.gz> gathering --crispr --threads 6 --scan-cpus 4` (no `--release`; the number of shards at once left to the hour's allowance; gene calling in 3 batch steps, the Pfam scan copying 174,655 proteins' rows and scanning the rest in 43 shards) | 2026-11-20 | `pod_run: c48c-v1-1 exited 0` (before it, `build-stage: stage V1 (depth annotated): all 9 steps done`; `MemoryPeak=13721849856`, `CPUUsageNSec=647901928220000`; 56 run records, 10,790.39 CPU-minutes, no guard stop) |
| 6 | C-48c: `c48c_v1_driver.sh check` (`c48c_v1_check.py`, the `before` and `after` snapshots) and `c48c_v1_driver.sh backup` | 2026-11-20 | `RESULT: all checks pass` (130 files added, 4,231,059,281 bytes, all under `stage=V1`); `backup: /stor/work/Wilke/if2453/all-the-data/root_backups/added_v1.tar written (130 files, 4231157760 bytes, sha256 0a285dc372435f201e17323d4cba13604d99aca163978b185488e7919148a4ec)` |
| 6 | C-48c real-root dry-run: `ROOT=/tmp/if2453/r10/root WORK=/tmp/if2453/c48c/train bash scripts/stress/build_stage_pod/release_train.sh --dry-run` (root bound read-only) | 2026-11-20 | `Next release: r26.11.2`, `Stages (10): S1,P1,P2,P3,P4,P5,P6,H1,PL1,V1`, `New stages (1): V1`, `Action: cut`, C5 excluded (`stored`), clustering 17,166.98 CPU-minutes in one process (*estimate*) from 55,445,574 `protein_seq` rows, in parts |
| 2 | C-47 rehearsal: `c47_driver.sh rehearse` (a view `/tmp/if2453/c47/rh/root` of the data root with S1, P1 to P6, H1, PL1, their Pfam 38.2 scans and the tape version definitions linked; 2 C5 genomes as stage C5R; unit `c47-rh-1`: `pod_run.sh ... --threads 4 --mem 32G ... build-stage --profile ... --root ... --stage C5R --depth annotated --genomes ... --objects ... --library pfam 38.2 <Pfam-A.hmm.gz> gathering --crispr --threads 4 --scan-cpus 4`; then the same launch again, `c47-rh-2`) | 2026-11-19 | `rehearsal: OK` (before it, `rehearsal: c47-rh-1 exit '0'`, the scan plan copying 1,986 proteins' rows from nine stages, `rehearsal: c47_check.py passed`; `c47-rh-2 skipped all steps and left view unchanged`) |
| 6 | C-47: `bio-box release verify --root "$ROOT" --release R` for `rN.1a`, `rN.1b`, `rN.1`, `rN.2`, `rN.3`, `rM.2`, `r26.11.1` (the real root, bound read-only; `c47_driver.sh before` on 2026-11-19, `rebefore` and `after` on 2026-11-20) | 2026-11-19, 2026-11-20 | `release r26.11.1: verified (stages S1,P1,P2,P3,P4,P5,P6,H1,PL1, 252 files, 160 artifacts, manifest hash 202b4cadaffeed5f5a0fa0cae7dedb06)` all three times, and the other six `verified` with the manifest hashes of rows C-26 and C-35 |
| 2 | C-47: `c47_driver.sh run`: unit `c47-c5-1`, `pod_run.sh --profile ... --threads 56 --mem 200G --bind /tmp/if2453 --bind <Pfam dir>:ro ... build-stage --profile ... --root /tmp/if2453/r10/root --stage C5 --depth annotated --genomes /tmp/if2453/s2/inputs/C5/genomes.json --objects /tmp/if2453/s2/inputs/C5/objects.json --library pfam 38.2 <Pfam-A.hmm.gz> gathering --crispr --threads 6 --scan-cpus 4` (no `--release`) | 2026-11-19 | `pod_run: c47-c5-1 exited 143`: stopped by the driver's rate guard after `inputs` and `ingest` were published (ingest 45.803 CPU-minutes against the estimate 38.057, ratio 1.204; DEC-56 then accepted that one record) |
| 2 | C-47: `c47_queue.sh` (unit `c47-queue`: waits for `V1`'s `after` snapshot, then `c47_driver.sh rebefore`, `run`, `after`, `check`, `backup`); `run` is unit `c47-c5-2`, the same `build-stage` command (a resume: `inputs` and `ingest` skipped; gene calling in one process, the Pfam scan copying 835,545 proteins' rows and scanning the rest in 39 shards) | 2026-11-20 | `pod_run: c47-c5-2 exited 0` (`MemoryPeak=15143919616`, `CPUUsageNSec=531590348495000`; 48 run records, 8,899.74 CPU-minutes); `rebefore: listing.with_c5.tsv 4652 files; removed 36 of stage=C5 (already published by c47-c5-1); listing.tsv 4616 files`; the first `check` exited 1 on a false positive (`genecall ledger earlier skips (2553) != stored_by (2550)`) while the driver exited 0, and `backup` ran: `backup: /stor/work/Wilke/if2453/all-the-data/root_backups/added_c5.tar written (5821644800 bytes, sha256 421a3bbde54b8b46c613a1007a969403851d6b3922b3c4844b8324a5ddfe12ae)` (`planning/measurements/2026-11-20_stage_C5.md` §7) |
| 6 | C-47: `CHECK_DIR=/tmp/if2453/c47/check2 c47_driver.sh check` (unit `c47-check2`; the corrected `c47_check.py`, the same `before` and `after` snapshots) and `tar -tf .../added_c5.tar` (unit `c47-tarcheck`) | 2026-11-20 | `check (/tmp/if2453/c47/check2): exit 0: RESULT: all checks pass`, `check: /tmp/if2453/c47/check2/root_added.tsv is byte-identical to /tmp/if2453/c47/root_added.tsv` (138 files, 5,821,546,544 bytes, all under `stage=C5`); the tar's 138 members equal that list in order |
| 6 | C-47 part 2: `CHECK_DIR=/tmp/if2453/c47/check2 EV_T=8 c47_driver.sh evalplan`, then `evalcluster` (units `c47-evalplan`, `c47-evalcluster`; each step a unit `c47-ev-NNN`: `pod_run.sh ... --threads 8 --mem 64G --bind /tmp/if2453 --bind "$ROOT:$ROOT:ro" ... release cluster plan|step|finish --root /tmp/if2453/r10/root --release c47eval5 --tmp /tmp/if2453/c47/eval/tmp --out /tmp/if2453/c47/eval/out`, the plan with `--stages C5 --part-cpu-min 240 --one-process-cpu-min-max 20000`; the root read-only, every output in the scratch output root) | 2026-11-20 | `{"action": "plan", ... "proteins": 3972512, "release_cpu_min": 645.912437}`; `evalcluster: the tables of c47eval5 are written under /tmp/if2453/c47/eval/out` (60 units, 248.29 CPU-minutes in all) |
| 6 | C-47 part 2: `c47_driver.sh evaluate` (unit `c47-evaluate`; `c47_nr90_pfam_eval.py eval` on the cluster tables and C5's full scan) | 2026-11-21 | `evaluate: exit 0: STOP_TRIGGERED: True` (missed 72,286 of 6,742,372 true pairs, 1.0721%; wrong 64,417 of 6,734,503 reported, 0.9565%: DEC-35 (6) stops; `planning/measurements/2026-11-20_c5_pfam_by_representatives.md`) |
| 6 | C-47 part 2: `c47_driver.sh breakdown` (unit `c47-breakdown`; `c47_nr90_pfam_eval.py breakdown ... --hmm <Pfam-A.hmm.gz>`: causes, margins over GA, identity and length bins, models, the sweep of 48 rules, the coordinate block with instances matched by position) | 2026-11-21 | `breakdown: exit 0: CONSISTENT_WITH_EVAL: True` |
| 8 | C-32: the image check, section 8's command with the units named `C-32` (`detached_suite.sh --own C-32 2`, `BIOBOX_POD_IMAGE=/tmp/if2453/images/bio-box-test_faec1f4.sif`, the peer file) (pod) | 2026-11-13 | shard lines `842 passed, 7 skipped, 25 warnings in 5571.68s (1:32:51)` and `1188 passed, 16 skipped, 68 warnings in 3438.38s (0:57:18)` |
| 8 | C-32: `BIOBOX_POD_CI=/tmp/if2453/c32/ci sh scripts/pod_pytest.sh C-32-red tests/r0/test_runbook.py -k c29` (laptop; before the change, in the old default image; another name so as not to share a base temp with the image check) | 2026-11-13 | `3 failed, 4 passed, 43 deselected in 3.99s` (the card's migrated tests failing first) |
| 8 | C-32: `sh scripts/pod_pytest.sh C-32 tests/r0` (laptop; the new default image) | 2026-11-13 | `208 passed in 5.52s` (the branch point in the old image: `208 passed in 10.08s`) |
| 8 | C-32: `BIOBOX_PEER_MANIFEST=/tmp/if2453/ci-peer/right.json bash "$TREE/scripts/orchestrator/detached_suite.sh" C-32 2` (pod; the tree's suite in the new default image) | 2026-11-13 | shard lines `854 passed, 11 skipped, 44 warnings in 3886.76s (1:04:46)` and `1 failed, 1192 passed, 11 skipped, 15 warnings in 5393.48s (1:29:53)` (the failure: a wall-time bound under load, section 8) |
| 8 | C-32: `sh scripts/pod_pytest.sh C-32 tests/r2/test_synthworld_fusions.py -k runtime_within_budget -rA` (laptop), in the new default image and with `BIOBOX_POD_IMAGE` the old test image | 2026-11-13 | `1 passed, 8 deselected in 177.79s (0:02:57)` and `1 passed, 8 deselected in 182.05s (0:03:02)` (4.96 s wall for the stage in each) |
| 9 | `rm -r` of a staging directory and a scratch directory | 2026-11-10 | `(no output)`, exit 0 each. The staging directory was an empty directory made for this test |
| 9 | W-13: `ls "$BBTMP/packs" "$BBTMP/search/$USER/runs" "$BBTMP/search/$USER/work"` | 2026-11-10 | `/tmp/if2453/w13/tmp/search/if2453/work:` (empty: every run had removed its work directory; `runs` held `pending` and the three runs of section 7, `packs` held `release=rC6.1`) |
| 9 | W-13: `rm -r "$BBTMP/search/$USER/work/3d96a70ba10c7f5cd895de3d838153ae"` | 2026-11-10 | `(no output)`, exit 0. An empty directory made for this test |
| 9 | `find "$BBTMP/logs" -name '*.log' -mtime +30` | 2026-11-10 | `(no output)` |
| Mirror to tower | C-49: the orchestrator's first mirror, on the laptop: `caffeinate -i bash relay_backups.sh` (the predecessor of `scripts/orchestrator/relay_to_tower.sh`: `scp -3`, two streams, then `sha256sum` read back on `tower` and `mv -n`; script, ssh config and log in the orchestrating session's scratch directory), the seven tars of `/stor/work/Wilke/if2453/all-the-data/root_backups` to `tower:/mnt/user/research-bulk/bio-box/root_backups` | 2026-11-20, from 10:40:59 | still running when read at 15:15: the log's last line `2026-11-20 13:35:12 added_r26_11_1.tar: try 1: copy started`; before it `l0seq.tar: OK: 28241715200 bytes in 6543 s` (13:21:26) and `l2.tar: OK: 27176785920 bytes in 6843 s` (13:35:11) (`planning/measurements/2026-11-20_tower_relay.md`) |
| 8 | C-49: `env BIOBOX_POD_JUMP=if2453@wilkcomp03.ccbb.utexas.edu BIOBOX_TREE=<worktree> sh scripts/pod_pytest.sh C-49 tests/r1/test_relay_to_tower.py` (laptop), before the script existed | 2026-11-20 | 33 failed (`bash: /tmp/if2453/ci/C-49/scripts/orchestrator/relay_to_tower.sh: No such file or directory`) |
| 8 | C-49: the same with `tests/r1/test_pod_pytest_jump.py tests/r0` added (laptop), with the script | 2026-11-20 | `287 passed in 25.32s` |
| Building a stage | A-12: `stage_driver.sh V2 rehearse` and `stage_driver.sh ZX1 rehearse` (units `v2-rh-drv`, `zx1-rh-drv`; tree `d772cb7` with stage E at `cpu_min_per_process: 1`; each: units `<stage>-rh-e`, `<stage>-rh-1`, `<stage>-rh-again`) | 2026-11-21 | `[V2 rehearse] stage driver: mode rehearse done` (04:33:57) and `[ZX1 rehearse] stage driver: mode rehearse done` (04:28:07); before each, `rehearse: mode <m> passed` for estimate, before, run, after, check and backup, and `the relaunch published nothing and left the scratch root unchanged` |
| Building a stage | A-12: the same on tree `529b6b0` (units `v2-rh-drv`, `zx1-rh-drv2`) | 2026-11-21 | `rehearse: mode run of the rehearsal's stage exited 1`: the rate guard stopped `v2-rh-1` and `zx1-rh-1` when `stage_est.py rates` exited 1 (`FileNotFoundError` under its `--tmp`, which nothing made once `held_bases` came from `before.json`); fixed in `1e0a55e`, with the test `test_rates_of_a_stage_called_in_one_process_with_a_scratch_directory_not_yet_made`. One `rates` call before it: `rates call: exit 0 in 4.7 s` (ZX1R, 2 records) |
| Building a stage | A-12, the final rehearsal: the same on tree `1e0a55e` (units `v2-rh-drv3`, `zx1-rh-drv3`; `RH_Q=3`, `CPUQuota=300%` each; `ZX1`'s conf given through `STAGE_CONF`) | 2026-11-21 | `[ZX1 rehearse] stage driver: mode rehearse done` (05:43:19.656) and `[V2 rehearse] stage driver: mode rehearse done` (05:50:38.825), each after estimate, before, run, after, check, backup and a relaunch that published nothing; one `rates` call on the fixture took 5.1 to 5.9 s (`rates call: exit 0 in 5.9 s`, 5.1, 5.6, 5.2 s in ZX1R's `run`; *measured*, wilkcomp02, 2026-11-21, the driver logs) |
| Building a stage | A-12: `systemctl --user set-property --runtime zx1-rh-e CPUQuota=300%` on a running service started by `pod_run.sh` (quota 400%) | 2026-11-21 | `(no output)`, exit 0; then `CPUQuotaPerSecUSec=3s` (was `4s`) and the cgroup's `cpu.max` `300000 100000` |
| Building a stage | A-12: `stage_est.write_genomes` on `/tmp/if2453/s2/inputs/SPX1/genomes.json` (unit `a12-mem`, `MemoryMax=16G`, `CPUQuota=200%`, read-only) | 2026-11-21 | `{"genomes": 2829368, "parts": 15, "file_bytes": 404599625, "wall_s": 26.3, "cpu_s": 24.9, "peak_rss_mib": 1944.9}` |
| Building a stage | A-12: `find /tmp/if2453/r10/root/runs -maxdepth 2 -name 'ingest*.json'` | 2026-11-21 | `stage=V1/ingest.json` (eleven lines, one `ingest.json` per stage, no `ingest.pass1-*` or `ingest.batch-*`: no built stage ingested in batches) |

## Appendix B. Rehearse on the fixture

The scratch profile `$WORK/profile.yaml`. It differs from the real profile only in the values that
section 10 lists.

```yaml
max_threads_day: 2
max_threads_night: 2
mem_scope: 8G
tmp: /tmp/if2453/c06/tmp
durable: /tmp/if2453/c06/durable
bulk: /tmp/if2453/c06/bulk
nice_monolithic: 19
nice_fanout: 15
day_start_hour: 8
day_end_hour: 20
cpu_min_per_process: 300
small_file_floor_bytes: 1000
require_mem_cap: true
```

Helper script `$WORK/rb.py`, used by sections 5 and 6 and below. Save it with an editor or `scp`; the
commands that use it then have no quotes inside quotes.

```python
"""Read run records, the ledger and the catalog: rb.py record|records|ledger|checks|catalog|recipe ARGS."""
import json
import sys
from pathlib import Path

from biobox import catalog, ledger


def open_cat(root, release):
    return catalog.open_catalog(Path(root) / "catalog" / f"release={release}.duckdb", threads=2)


def record(path):
    r = json.load(open(path))
    keys = ("stage", "step", "wall_s", "cpu_min", "peak_rss_bytes", "threads", "exit_code", "over_cpu_budget")
    print({k: r[k] for k in keys}, r["mem_cap"]["how"], len(r["outputs"]), "outputs")


def records(root):
    import duckdb
    con = duckdb.connect(config={"threads": 2})
    con.sql("SELECT stage, step, wall_s, cpu_min, peak_rss_bytes, mem_cap.how AS cap "
            "FROM read_json_auto(?, filename = true, union_by_name = true) "
            "WHERE filename NOT LIKE ? ORDER BY started_at",
            params=[root + "/runs/*/*.json", "%.publishing.json"]).show(max_width=200, max_rows=60)


def totals(root, release):
    open_cat(root, release).sql(
        "SELECT stage, release, step, count(*) AS objects, sum(n_in) AS n_in, sum(n_kept) AS n_kept, "
        "sum(n_merged) AS n_merged, sum(n_rejected) AS n_rejected FROM (SELECT stage, release, step, object_key, "
        "min(n_in) AS n_in, min(n_kept) AS n_kept, min(n_merged) AS n_merged, sum(n_rejected) AS n_rejected "
        "FROM ledger GROUP BY ALL) GROUP BY ALL ORDER BY ALL").show(max_width=250)


def checks(root, stage, release, steps):
    print("balance (L-01):", ledger.check_balance(Path(root), stage, steps.split(","), release))
    print("chain (L-03):", ledger.check_chain(Path(root), stage, release))


def info(root, release):
    con = open_cat(root, release)
    print(con.execute("SELECT key, value FROM catalog_info ORDER BY key").fetchall())
    print("contigs", con.execute("SELECT count(*) FROM contig_index").fetchone()[0])


def recipe(root, out):
    con = open_cat(root, "rC6.1")
    uid = con.execute("SELECT lower(hex(protein_uid)) FROM l1_domains ORDER BY 1 LIMIT 1").fetchone()[0]
    Path(out).write_text(f"recipe: fixture_phmmer\nwritten_against: rC6.1\nseed: [{{protein_uid: {uid}}}]\n"
                         f"target: unique\ntool: phmmer\niterations: {{max: 1, inclusion_bits: 25}}\n"
                         f"controls: {{positive: [{{protein_uid: {uid}}}]}}\n")
    print(uid)


COMMANDS = {"record": record, "records": records, "ledger": totals, "checks": checks, "catalog": info,
            "recipe": recipe}
COMMANDS[sys.argv[1]](*sys.argv[2:])
```

Fixture inputs: the genome and object lists for stages `S0` and `S1` and an HMM library, made with
the helpers of `tests/r2/test_builders_out.py`. Save this as `$WORK/prep.py`.

```python
"""Make the fixture inputs: genomes-S0.json, objects-S0.json and lib.hmm, in $WORK/inputs."""
import shutil
import sys
from pathlib import Path

tree, work = Path(sys.argv[1]), Path(sys.argv[2])
sys.path.insert(0, str(tree / "tests" / "r2"))
import test_builders_out as c08  # the helpers the tests use

w = c08.Work(work / "inputs")
w.prepare()
scratch_root = work / "libroot"
for step in c08.stage_steps("S0", w)[:3]:  # inputs, ingest, genecall: the proteins the HMMs are built from
    step.direct(scratch_root)
c08.write_library(scratch_root, w.lib)
shutil.rmtree(scratch_root)
print("inputs written under", w.base)
```

```bash
biopy "$WORK/prep.py" "$TREE" "$WORK"
```

Last line: `inputs written under /tmp/if2453/c06/inputs`. After the build of `rC6.1`, this writes a
fixture search recipe, `$WORK/recipe.yaml`, that searches for one library-hit protein and takes it
as its own positive control. It prints the protein uid.

```bash
biopy "$WORK/rb.py" recipe "$ROOT" "$WORK/recipe.yaml"
```

Last line: `01563e192ab22a5931d55e224a2dbb07`.

## Not yet tested

- `results flush` onto `/stor` (card W-28): the PI's step. It was run only into a scratch results
  area under `/tmp/if2453/w28`, at the real floor.

- `$WORK/rb.py` (Appendix B), which replaced the `python -c` one-liners of sections 5 and 6 and Appendix B in card C-14. It holds the same code, but was not run on the pod: C-14 may run only the test suite there. Run each of its commands once, and through `ssh`, and correct this line.
- Recovery from an intent file (a kill during publishing). It cannot be hit by hand at fixture
  size; `tests/r2/test_runstep_resume.py` kills a step at each publish point with an injected hook.
- A reboot. A kill by `systemctl --user stop` was tested; the machine was not rebooted.
- A hard kill of a unit (SIGKILL). `systemctl --user kill --signal=SIGKILL` printed
  `Failed to send signal SIGKILL to auxiliary processes: Invalid argument`, though the unit ended;
  it is not documented here.
- The night thread cap in a build. Until card C-28 the load average decided it, and our own scan
  held it above 8, so `run-step` used the day cap at every run. Card C-28 read the new measure on
  the pod once (`biopy -m biobox.runstep --profile "$PROFILE" --threads 4`, section 1; its numbers are
  in the card's report); no build has run with it yet.
- `sh scripts/pod_pytest.sh <name> --golden` (the golden ring needs the golden set on the pod).
- `git push pod`. Agents never push.
- Single release steps by hand (`bio-box release cluster ...`, `bio-box stage genecall ...`).
  Only `build-stage` ran them.
- A build at the real profile's 64 MiB floor and 200G cap, and a real Pfam scan (card C-10).
- Inputs outside `/tmp/if2453` (they need an extra `--bind`, section 2), and `--digest` refusing a
  wrong image (the script's `die` path was read, not run).
- Card C-13's changes in a real build unit: the timestamped log lines, the per-step scratch
  directories and `bio-box release verify` were tested in the test suite on the pod
  (`scripts/pod_pytest.sh`), not in a build launched with `pod_run.sh`. The exit line after
  `systemctl --user stop` was seen in a real unit by card W-13, in a search unit (section 3), not in
  a build unit.
- `search run` without `--wait` outside a `pod_run.sh` unit (a submitted, detached runner, for
  example from the `bio-box` function of section 0). It is tested in the test suite, not on the pod.
- `search hmm` (section 7) in a `pod_run.sh` unit, and on a real release. Card W-07 tested it in the
  test suite on the pod, on the fixture: its files equal those of the separate commands byte for
  byte, its recipe run again through `search run` gives the same hits, a fixture release without a
  domain library gives the summary by `nr50,nr90`, and its refusals (no positive control, one that
  matches no protein or several, no pack, `DIR` under the root or not empty) exit 2.
