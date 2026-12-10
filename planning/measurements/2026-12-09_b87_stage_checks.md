# Per-stage checks: the snapshot hashed in parallel, and after's taken from before (card B-87)

Card B-87 asks where a stage's checks spend their time on one core, for the snapshot (`before`, `after`) and the
estimate's input sums to hash with up to `N` processes, for a file unchanged since the wave's previous snapshot to take
its recorded sha256, and for a periodic full check. This note gives what changed (section 1), the fixture times
(section 2) and the projected saving for `r26.12.2` (section 3).

## 1. The change (`scripts/stress/build_stage_pod/stage_driver.sh`)

**Process count.** `HJ` = the profile's smaller thread cap less the helpers' `2` (at least `1`), lowered by
`HASH_JOBS`: `38` on `wilkcomp02.yaml` (`40` by day), `70` on `oci_bm_opt3.yaml` (`72`). It is read from the profile,
never from live load. `before` and `after` refuse to run while a build unit of the root is active, so the snapshot
does not run beside a build. The hash scope has `CPUQuota=HJ x 100%`, `nice 19`, `ionice -c 3`, as the old one did.

**Snapshot.** The listing and `earlier.files` are made as before. A standard-library helper (inline, run by the host's
`python3 -I`) splits the files to read into at most `4 x HJ` part lists, largest first into the lightest part.
`xargs -P HJ` runs one `sha256sum` per part, each writing its own output file. The helper then joins those lines in the
order of `earlier.files`. So `earlier.sha256` is the file one `sha256sum` over `earlier.files` writes, byte for byte,
whatever `HJ` is. The test checks this against an oracle written separately (hashlib over the root walk, formatted as
GNU `sha256sum` formats a line, with an escaped name) at `HJ = 1, 3, 16`.

**Input sums** (`estimate`, and `run`'s second check). Each line of `conf.sums` is a separate `sha256sum -c`, `HJ` at a
time. Their outputs are joined in the conf's order, so on success `SUMS.check` is the same file as before. A failure
still fails the mode and names the file. A stage has `3` or `4` input files, and one usually dominates (`LR2`'s
`lr2_compendia_r19.fna.gz`), so the wall time falls to that of the largest file, not to `1/HJ`.

**Reuse, in a wave only.** `before` writes `before/snapshot.rec` (wave, stage, mode, conf, root, `hashed=full`, the
sha256 of its `listing.all.tsv` and `earlier.sha256`, and its start in ns). `after` checks that record field by field,
and checks both files against their recorded sha256, as `verify_share` checks `verified.share`. If any of that fails,
`after` reads every file and logs why. Otherwise `after` takes a file's line from `before/earlier.sha256` when all of
these hold:
- the file's size and mtime string in `listing.all.tsv` equal `before`'s;
- its mtime is more than `2 s` older than `before`'s start (a file written in the same timestamp tick as the snapshot
  is read again, as git treats a "racily clean" entry);
- its line is not escaped (no backslash in its name).

Every other file is read. `STAGE_HASH_REUSE=0` turns reuse off alone; `STAGE_SHARE=0`, no wave, or a rehearsal's own
modes turn it off as they turn off the wave's other sharing.

**Periodic full check: every `before`, once per stage.** `before` never takes a sha256. A file changed with its size
and mtime forged equal between a stage's `before` and `after` is missed by that `after`, whose line for it is
`before`'s. The next stage's `before` reads it, so its `earlier.sha256` differs from the record. `verify_share` then
takes no verification from the wave, and every release is verified in full
(`test_b87_a_file_changed_with_size_and_mtime_forged_is_caught_by_the_next_before`). A longer period would let `before`
take sha256 from the previous `after` too. The tests of A-30 fix the period: their `stage-sha` case forges a file of
another stage between two stages and expects the next `before` to see it.

`verified.share` is unchanged. The test re-runs `after` with `STAGE_HASH_REUSE=0` on the same root and gets the same
`listing.all.tsv`, `earlier.sha256` and `verified.share`, byte for byte, and the next stage's `before` takes the
verification as before.

## 2. Fixture times (*measured*, wilkcomp02, 2026-12-09, `env BIOBOX_TREE=/tmp/biobox-wt/B-87 sh scripts/pod_pytest.sh B-87 tests/r1/test_b87_stage_checks_fast.py -q -s`)

`test_b87_measure_the_snapshot_before_and_after_on_a_fixture`: one stage in a wave over a root of `1,207,959,844` B of
other stages' files (`31` files, `24` of `48` MiB). "Old" is today's way (`HASH_JOBS=1`, `STAGE_HASH_REUSE=0`); "new" is
`HASH_JOBS=8` with reuse. The sha256 times are the driver log's own; the mode times are wall clock and include the stub
verifies.

| | `before` mode | its sha256 | `after` mode | its sha256 |
|---|---|---|---|---|
| old: 1 process, every file read | 6.09 s | 5.5 s (31 read) | 6.32 s | 5.6 s (31 read) |
| new: 8 processes, after takes from before | 1.64 s | 1.0 s (31 read) | 0.84 s | 0.3 s (30 taken, 1 read) |

The one file `after` read is the fixture's file with a backslash in its name. Both runs gave the same `earlier.sha256`
files. Where the time goes (step 1): the sha256 is `90%` of the old `before` and `89%` of the old `after` (*derived*:
5.5 / 6.09, 5.6 / 6.32); the rest (listing, stub verifies, the driver itself) is about `0.6` s a mode. With `8` processes the hash is `5.5x` faster (*derived*:
5.5 / 1.0) on the pod's shared disks. This is not a measure of OCI's NVMe at `70` processes.

## 3. Projected saving per `r26.12.2` stage (*derived* unless labelled)

Inputs:
- the one-process rate of `GRARE1`'s `after` snapshot, `218` GB in `222.6` s, about `0.98` GB/s (*measured*, OCI,
  2026-12-08, `planning/measurements/2026-12-08_b85_wave_overhead.md` §1);
- the root growing from `287` GiB to about `700` GiB over the wave (*estimate*, the orchestrating session's brief), a
  mean of about `494` GiB (`530` GB) a stage.

Today, a stage's two snapshots read the root twice on one core: `2 x 530 / 0.98` s = about `18.0` min a stage on
average, `25.6` min at the end of the wave (`2 x 751.6 / 0.98` s).

With this card:
- `before` reads the root with `70` processes. If OCI's NVMe scales as the pod did at `8` processes (`5.5x`, the lower
  bound used here), that is about `1.6` min (`530 / 0.98 / 5.5` s); it could be less if the disks allow more than
  `5.5x` (*estimate*).
- `after` reads only the files changed since `before`, outside the stage's own: about the listing time, under `0.2` min
  (*estimate*, from the fixture's `0.3` s plus a listing of `~6,000` files).

Saving: about `16` min a stage on average (`18.0 - 1.6 - 0.2`), about `6.2` h over `r26.12.2`'s `23` stages
(`23 x 16.2` min). That is on top of B-85's `8.6` min a stage, and only if `r26.12.1` is retired or B-85's record check
applies to it; otherwise its full verify is unchanged by this card. The input sums save at most the smaller files' time,
at most about `1` min a stage (*estimate*; one compressed FASTA dominates each stage).

## 4. Not in this card

- A full check every `k > 1` stages (so that `before` could take sha256 from the previous stage's `after`) would need
  A-30's `stage-sha` test to change; the PI decides whether once per stage is more than needed.
- The retired-release record check (B-85) and `stage_check.py` read the same `earlier.sha256`; neither changed.
