# A wave's fixed overhead per stage: `after`'s verification of retired releases, and rehearsals per conf kind (card B-85)

Card B-85 asks, first, what each stage of `r26.12.1`'s OCI wave pays in `after` for releases that are all retired, and
what `release verify` reads for a retired release; then for `after` to check a retired release against its archive
record, and for `stage_wave.sh --rehearse-kinds` to rehearse each conf kind once before the wave. This note gives the
measurement (section 1), the fixture times before and after the change (section 2) and the projected saving (section 3).

## 1. Step 1: what `after` spends on retired releases (*measured*, OCI `oci_bm_opt3`, 2026-12-08)

Source: `/tmp/if2453/stages/grare1/driver.log` and `/tmp/if2453/stages/grare2/driver.log` on the instance, read with one
`ssh ... grep -E '\[GRARE1 after\]|\[GRARE1 before\]|\[GRARE2 (after|before|rehearse)\]'` (read-only); the manifests
and archive records with one read-only `python3` over `/tmp/if2453/oci_root/{manifests,archived}/release=*.json`
(nothing written). Each part is the difference of two log timestamps (millisecond resolution).

`GRARE1`'s `after` (`19:40:36.714`–`19:53:33.514` UTC, **12.95 min**):

| Part | Time |
|---|---|
| snapshot (listing, sha256 of `5,390` files of other stages) | 222.6 s (3.71 min) |
| `release verify` of the `10` releases, one after another | **548.0 s (9.13 min)** |
| `bio-box releases` | 5.9 s |
| record for the wave, marker | 0.3 s |

The card's Why gives "`bio-box releases` over the `10` releases took `9.2` min"; the log shows that the `9.13` min is
the `release verify` loop and `bio-box releases` took `5.9` s (the total agrees within 1%). All `10` releases are
retired: every one of the ten `verify-<R>.log` lines reads `verified (archived: ...)`, and each has an
`archived/release=<R>.json`.

Per release (s): `r26.11.4` 248.6, `r26.11.3` 101.4, `r26.11.2` 53.5, `r26.11.1` 45.9, `rM.2` 40.8, `rN.2` 15.2, `rN.3`
14.9, `rN.1` 13.5, `rN.1b` 7.5, `rN.1a` 6.8.

What `release verify` reads for a retired release (`catalog.verify_manifest`): the record is checked against the
manifest, the files it removed are checked absent (not read; nor is any tar), and every other listed file is read
whole for its sha256. Those are almost all the stages' files, which every release lists again:

| Release | Listed files | Removed (record) | Read by verify | Of these under `stage=` | Bytes read | Not under `stage=` |
|---|---|---|---|---|---|---|
| `r26.11.4` | 1,318 | 108 | 1,210 | 1,206 | 218,191,061,419 | 4,122 B |
| `r26.11.3` | 715 | 49 | 666 | 662 | 91,177,194,748 | 3,983 B |
| `r26.11.2` | 490 | 36 | 454 | 450 | 55,349,010,457 | 3,964 B |
| `r26.11.1` | 412 | 34 | 378 | 374 | 45,296,640,284 | 3,484 B |
| `rM.2` | 312 | 34 | 278 | 274 | 40,391,773,200 | 3,456 B |
| `rN.1`, `rN.1a`, `rN.1b`, `rN.2`, `rN.3` | 86, 27, 44, 93, 94 | 6, 6, 6, 7, 8 | 80, 21, 38, 86, 86 | 76, 17, 34, 82, 82 | 30,437,794,834 together | 17,078 B together |

Over the ten: `480,843,474,942` B read, of which `36,087` B outside `stage=` partitions; the distinct files under
`stage=` are `1,206` (`218,191,057,297` B), each read `2.2` times on average (*derived*: 480.8 / 218.2 GB), and every
one of them is also hashed by `after`'s own snapshot (`earlier.sha256`, every file under another stage's `stage=`
partition) minutes earlier. Rate: `877` MB/s (*derived*: 480.84 GB / 548.0 s). So the retired releases are the whole
cost of the verify loop, and the cost is reading again bytes the snapshot has just hashed.

The same holds for the unshared `before` of the first stage: `GRARE1`'s `before` spent `511.6` s on the same ten
verifies (`17:36:13.671`–`17:44:45.267`) and `203.2` s on its snapshot (*measured*). `before` is outside this card's
files; see section 4.

Rehearsal (*measured*, same log): `GRARE2`'s rehearsal ran in full `19:56:33.295`–`20:21:41.485` (**25.14 min**), "not
shared: no full rehearsal of wave ... by another stage rests on the same facts", because `GRARE1`'s rehearsal (the `S0`
gate, `16:12`–`16:37`, 25 min, `oracle-compute.md` §1.2) was made before the wave and holds no wave's facts. Both
stages are of one conf kind (`DEPTH=called`, `CRISPR=yes`, no library, no gene-call mode, no least length).

## 2. The change, timed on fixtures (*measured*, wilkcomp02, 2026-12-08, `sh scripts/pod_pytest.sh B-85 tests/r1/test_b85_wave_overhead.py -q -s`)

`after` now verifies a live release in full, as before, and checks a retired one against its archive record:
`catalog.verify_manifest` runs on it unchanged (record against manifest, removed files absent, every other listed file
present with the manifest's size and sha256, no stray in its scope), in one process for all retired releases, and the
sha256 of a file that `after`'s snapshot hashed (size and mtime unchanged since) is taken from `earlier.sha256` rather
than read again; every other file is read. A tar is not read, as `release verify` never reads one (retire read each,
card R-04).

`test_b85_measure_after_and_before_on_a_fixture_of_retired_releases`: three releases over stages `S0`, `S0,S1`,
`S0,S1,S2`, all retired (`--keep-latest 0`), each stage with a `protein_seq` file of 96 MiB of letters;
`177,773,941` B of stage files on disk, `355,548,287` B listed by the three manifests. `before` still verifies every
release in full (its code is unchanged), so it stands for the old `after`:

| Mode on the fixture | Snapshot | Verification of the 3 retired releases | Mode |
|---|---|---|---|
| `before` (full `release verify`, the old `after`'s work) | 1.02 s | 8.67 s (3 processes) | 9.69 s |
| `after` (record check) | 1.32 s | 1.27 s (1 process) | 2.67 s |

The record check took `3`, `6`, `9` sha256 from the snapshot (the releases' stage files) and read `3` files each (the
three listed files outside any `stage=` partition).

`test_b85_rehearse_kinds_rehearses_each_kind_once_before_the_first_stage_and_every_stage_takes_it`: five stages of two
kinds with stub builds: the pre-pass rehearsed `ZZ1` (3 s) and `ZZ3` (4 s) in full and took the rehearsal for `ZZ2`,
`ZZ4`, `ZZ5` (each under 1 s, the wave log's second resolution); in the queue no stage rehearsed again; `9.21` s for
the whole wave. The stubbed times say only that a shared rehearsal costs seconds; a full one costs 25 min on OCI
(section 1).

## 3. Projected saving (*derived*)

Per stage, `after`: `548.0` s of verify is replaced by one record-check process, *estimate* at most `30` s on OCI (the
fixture's `1.27` s for three releases; OCI has ten manifests of up to `1,318` entries and a stray scan over `~5,900`
files). Saving per stage about `518` s (`8.6` min) (*derived*: 548.0 − 30), so `after` falls from `12.95` to about
`4.3` min. The snapshot (`3.71` min) stays, and grows as the wave adds stages.

- `r26.12.1`, `24` stages: `24 x 8.6` min = `3.5` h (*derived*). It does not apply to the wave already running.
- `r26.12.2`, `23` stages on `oci_bm_opt3`, with the same ten releases retired: `23 x 8.6` min = `3.3` h (*derived*). If
  `r26.12.1` is retired before that wave, its stages are checked from the snapshot too; if it stays live it is verified
  in full in every `after` (*estimate*: about `4`–`6` min a stage, from `r26.11.4`'s `248.6` s for `218` GB and a larger
  release).

Rehearsals: `r26.12.1`'s 24 confs are of four kinds (*derived* from `stages/<S>.conf`): called with CRISPR (14 stages,
first `GRARE1`), called with `GENECALL_MODE=gv-meta-c25` (`LR2`), annotated with Pfam 38.2 (7, first `GV1`), annotated
with Pfam and `gv-meta` (`EGV1`, `MIR2`). The running wave rehearses four in full mid-wave (`GRARE2`, `LR2`, `GV1`,
`EGV1`), one of them (`GRARE2`) a repeat of the `S0` gate. With `--rehearse-kinds` and the gate taken as the pre-pass's
first rehearsal, there are four full rehearsals in all, gate included: one fewer, about `25` min (*derived*, one
`25.14` min rehearsal). The other three are moved before the first stage, not removed: the pre-pass runs them one after
another, so the wall time they cost is the same. For `r26.12.2` the kinds are known only once its templates are
promoted; the saving is again one rehearsal when its first stage's kind would otherwise be rehearsed twice.

## 4. Not in this card

- `before` of a wave's first stage (and every unshared `before`) still verifies every release in full: `8.5` min once
  per wave on OCI (section 1). The same record check would apply there; `before` is not in this card's files.
- Rehearsing the kinds at the same time would use the idle host (a rehearsal runs at `RH_Q = 4` threads of `72`) and
  save about `25` min per kind after the first (*derived*); it changes the thread total the guards see, so it needs a
  card of its own.
