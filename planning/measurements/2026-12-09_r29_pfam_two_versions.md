# Card R-29: the code ready for a second Pfam version (`39.0` beside `38.2`)

Date: 2026-12-09. Card R-29 (DEC-108, DEC-109), from card R-28's report (`2026-12-08_r28_pfam_39.md`). DEC-109: one
Pfam version per release; `r26.12.1` and `r26.12.2` are `38.2`, `39.0` is first used for the rescan of every annotated
stage after `r26.12.2`, and `r26.12.3` is the first all-`39.0` release. **No build, stage conf, driver, train or lock
switches to `39.0` here**: the repository's lock (`provenance.locked_versions`) still names `38.2` (refdb.yaml's
first `pfam` entry; `tests/r1/test_e15_near_cas_units.py`'s `lk["pfam"] == "38.2"` holds), and every `38.2` estimate,
shard size and check is unchanged. Nothing was computed on the laptop; tests ran on wilkcomp02 through
`scripts/pod_pytest.sh`. Every number carries its label: *measured* (host, date, command), *derived* (formula and
inputs) or *estimate*.

## 1. The lock of a release (item 1)

`provenance.release_lock(manifest)`: the lock with each refdb.yaml library at the version the release's files name in
their `library=` partitions (`l1_domains`, `round_domains`, `round_coverage`; `provenance.release_libraries`).
`check_provenance` checks a release against it, so the near-Cas producer `...-cas1kb-caspfam1-pfam-39.0` passes in a
release whose domain files are `library=pfam-39.0` and fails ("differs from the lock (pfam 38.2)") in a `38.2` one,
and the reverse. A release that names two versions of one refdb.yaml library (DEC-109) or a version refdb.yaml does not
list (`pfam-37.0`) is a C-08 problem. A library refdb.yaml does not list (the tests' `test-1`, `synfam-1`) is left to
the lock as before. A release without domain files is checked against `locked_versions`, as before.

## 2. Estimates at the library version's rate (item 2)

| Quantity | `38.2` | `39.0` | Label |
|---|---:|---:|---|
| Scan rate factor against `stage.SCAN_CPU_MIN_PER_M` (`stage.SCAN_RATE_FACTOR`) | 1 | 1.574 | `39.0`: *measured*, card R-28, wilkcomp02, 2026-12-08 (`r28_scan.py`: 244.71 / 155.47 CPU-s that grow with the residues) |
| Scan, CPU-minutes per million residues (`stage.scan_cpu_min_per_m`) | 7.96 | 12.53 | `38.2`: *measured* (card C-10); `39.0`: *derived*, 7.96 x 1.574 = 12.529 |
| Residues per scan shard at `cpu_min_per_process` 300 (`stage.shard_residues`) | 30,150,753 | 19,155,497 | *derived*: int(300 x 0.8 x 1e6 / rate) |
| Pack, CPU-minutes to write and verify one library (`pack.models_cpu_min`) | 2.6 | 4.09 | `38.2`: card W-35 (*measured* rN.3 record, rounded up); `39.0`: *derived*, 2.6 x 1.574 |

Where the rate now applies (`stage.py`): whether a scan runs in shards (`_sharded`), the shard size the plan step is
given (`scan_steps`, an annotation round's default `--shard-residues`), and the estimates build-stage prints. In
`pack.py`: `Counts.models` (the `--model` names, `<name>-<version>`) gives each library its own rate in the last
process, the one-process estimate and the per-library model steps; a build in parts passes them. A library version
without a measured rate scans and packs at `38.2`'s rate (factor 1), as before. The pack's models step reads and
parses every model, which R-28 measured at 1.635 times `38.2`'s per scan process (its fixed cost, §5 of the R-28 note);
the card's 1.574 is used, 3.9% under that (*derived*: 1.635 / 1.574 = 1.039), inside DEC-64's 1.20 record band.

## 3. Search resolution (item 3)

`panel._resolve_library_path` keeps R-06's newest-version rule for a call without a release, a versioned name
(`pfam-38.2`) and a name the release's domain files do not name. A search of a release now passes the versions its
files name (`panel.release_library_versions`, from `l1_domains` and `round_domains`): `search panel`'s
`--library pfam` and `name@pfam:` panels (from the pack's models or the refdb directories), and `search logan`'s
`--library` and `--annotate-library pfam`, resolve plain `pfam` to the release's version only. When no file of that
version is found the search is refused (it never falls back to the newest), and a release naming two versions needs a
versioned name (DEC-109).

## 4. What this card did not do

- **The rate guard** (`scripts/stress/build_stage_pod/stage_est.py`, `rates`, lines 414-423) still estimates a scan's
  shards and one-process scan with `bs.scan_cpu_min(residues)`, `38.2`'s rate: a `39.0` stage built by the drivers
  would be judged at about 1.57 times its estimate and stopped (DEC-64, above 1.50). The file is not in R-29's list
  (AGENTS §1.4); passing `lib, ver` (both in scope there) to `bs.scan_cpu_min` is the change, needed before
  `r26.12.3`'s first `39.0` build. The B-86 backfill judges its own shards (`backfill._guard`, by `--rate-factor`).
- **The one-process pack estimate of `bio-box pack build`** (`cli.py`: `release_counts(..., libraries=len(paths))`)
  does not pass the `--model` names, so a `39.0` pack built in one process is estimated with `38.2`'s models rate
  (2.6 against 4.09 CPU-minutes, *derived*; `rN.3`'s one-process estimate was 93.0 CPU-minutes, card W-35).
  `release_train.sh`'s parts check builds `Counts` the same way. A build in parts (`pack._build_in_parts`) passes them.
- **Item 4** (`micro.yaml`'s `pfam_release` follows the file): a preset value cannot follow a file; the release is
  written by `src/biobox/synthworld/sequences.py` (`release=str(cfg["profiles"]["pfam_release"])`), which is not in
  R-29's list. Not done; reported.
- **Item 5** (the CRISPR example's `tniq_control_order` on `39.0`) is the PI's decision (R-28 note §3 and §6.1).

## 5. B-86c's `--rate-factor`

It can come from item 2's rate: `stage.scan_rate_factor(name, version)` is `1.574` for `pfam 39.0` and `1` for
`38.2`. `backfill.Scan.rate_factor` multiplies `stage.scan_cpu_min(residues)` and divides `stage.shard_residues(own)`;
both still return `38.2`'s rate when called without a library, as the backfill calls them, so its numbers are
unchanged and taking the default from `scan_rate_factor` gives the same estimates and shards (the two truncations of
`int(shard_residues(own) / f)` give 19,155,497 at 300 CPU-minutes, as `shard_residues(own, "pfam", "39.0")`,
*derived*). The default belongs in `cli._backfill` (today `run` refuses without `--rate-factor`), not in R-29's
files. If the backfill ever passes the library to `scan_cpu_min`, it must drop its own factor, or the rate is counted
twice.
