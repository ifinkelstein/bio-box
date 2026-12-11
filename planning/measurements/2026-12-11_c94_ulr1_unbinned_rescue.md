# Card C-94: unbinned long-read and vent contigs staged as `ULR1A` for `r26.12.2` (DEC-119, DEC-120)

- **Date and hosts:** 2026-12-11, the OCI instance (`biobox-bm-opt3-r26-12-1`, `ubuntu@150.136.44.182`), `tower`, and
  `wilkcomp02` (the pod, tests only). Every number carries a label (`AGENTS.md` §6): *measured* (on the named host,
  2026-12-11, by the command or file named), *derived* (formula and inputs), *published* or *estimate* (source).
  Times are UTC as the hosts log them (CST = UTC-6).
- **Decisions:** DEC-119 (2) (`ULR1A` unheld for `r26.12.2`; a cohort over about `40` Gbp is split), DEC-120 (staged
  on the instance, in the image, `contig_uid` dedup against the instance's root), DEC-60 (1) (contigs of `5,000` bp
  and more; MAGs whole), DEC-65 (exact `20..1,000` bp DTR trimmed on metagenome-assembled contigs; INSDC records as
  deposited), DEC-71 (1) (`gv-meta` calling for unbinned metagenomes; `gv-meta-c25` adds the code-25 rescue, card
  B-69), DEC-80 (3) (one `redistributable` value per stage), DEC-26 (first owner), DEC-27 (a contig written once).
- **Script:** `scripts/stress/build_stage_pod/c94_ulr1_unbinned_rescue.py` (`stage`, `measure`), commits `9288836`
  and `039774f` of `task/C-94`; tests `tests/r1/test_c94_ulr1_unbinned_rescue.py`. Template:
  `scripts/stress/build_stage_pod/stages/templates/ULR1A.conf`. The instance ran the same file (sha256
  `02363985c380af4ab0945f7ebc1f953e980c896f4145532044a8a20a5f9340ad` in `/tmp/if2453/c94tree` and in the worktree,
  *measured* `sha256sum`/`shasum -a 256`).
- **Read only:** the root `/tmp/if2453/oci_root` (bound read-only into the image), the `genomes.json` of `29` staged
  stages in `/tmp/if2453/s2/inputs/`, the inputs in `/tmp/if2453/incoming/{LR_ARC,DSV70,DSV70_NCBI,LR_COMPOST}/`.
  Written: `/tmp/if2453/s2/inputs/ULR1A/` (built under `/tmp/if2453/c94work/stage_work/ULR1A.partial` and renamed
  into place), `/tmp/if2453/c94work/`, `tower:/mnt/user/research-bulk/bio-box/sources/ULR1A/`. Nothing under `/stor`
  or another stage's directory was written.

## 1. Inputs

| Source (`sources.yaml`) | File on the instance | Bytes | Licence, `redistributable` | In `ULR1A` |
|---|---|---|---|---|
| `tower_lr_arc` | `LR_ARC/metaFlye_assembly.fasta` | `6,557,772,453` | CC BY 4.0, true | yes (unbinned) |
| `tower_lr_arc` | `LR_ARC/hifiasm-meta_assembly.fasta` | `11,656,071,951` | CC BY 4.0, true | yes (unbinned) |
| `tower_dsv70` | `DSV70/DSV70_assemblies.tar.gz` (`70` members) | `8,564,570,028` | CC0, true | yes (unbinned) |
| `tower_r26_11_6_ncbi_fna` | `DSV70_NCBI/assemblies/` (`2,937` `.fna.gz`) | `1,966,027,238` | INSDC (public), true | yes (MAGs whole) |
| `tower_lr_compost` | `LR_COMPOST/contigs.fasta.gz` | `17,140,020,923` | none recorded ("ONT-Open-Data" is the job list's name for the bucket's terms), **false** | **no** (DEC-80 (3); §4) |

Bytes *measured* (`ls -l` on the instance; equal to `sources.yaml`). Every input file was checked against `tower`'s
`SHA256SUMS` on the instance with `sha256sum -c` before staging: `LR_ARC` `6/6`, `DSV70` `4/4`, `DSV70_NCBI`
`2,937/2,937`, `LR_COMPOST` `4/4` OK, `rc=0` each, done `2026-12-11T21:01:29Z` (*measured*,
`/tmp/if2453/c94work/verify/*.log`). `JGI_LR532` (`redistributable: false`) is card C-100's, not this card's.

Header rules (*measured*, first headers): `hifiasm-meta` names end `l`/`c` (`s0.ctg000001l`), so `circular_rule:
hifiasm`; `metaFlye_assembly.fasta` has bare `>contig_N` names (no `assembly_info.txt` was published), so only an
exact DTR makes a `metaFlye` contig circular; the `DSV70` members are MEGAHIT-style `k127_*` contigs (`none`);
`LR_COMPOST` headers carry `circular=yes|no` (`circular_yes`).

## 2. Stage `ULR1A`

Unit `c94-stage` (`systemd-run --user --slice=biobox_backfill.slice`, `Nice=19`, `MemoryMax=64G`, `CPUQuota=200%`,
the image `bio-box_faec1f4.sif`), `2026-12-11T21:11:00Z` to `21:31:12Z`, `19.8` CPU-minutes, cgroup memory peak
`49.2` GB (page cache of the `29.9` GB spool included; python RSS `2.09` GB at pass 1) (*measured*, `journalctl`,
`ps`). DuckDB `2` threads, `16GB` limit, for the ownership join.

| Source | Records read | Bases read | Below `5,000` bp | `5..10` kb linear, no ITR | Candidates kept | DTR trimmed | ITR | Held, dropped | New contigs | New bp |
|---|---|---|---|---|---|---|---|---|---|---|
| `DSV70_NCBI` (MAGs) | `440,471` | `6,648,188,839` | — | — | `2,937` MAGs | — (untrimmed) | — | `505` MAGs, `691,805,251` bp | `399,583` (`2,432` MAGs) | `5,952,078,161` |
| `LR_ARC_HIFIASM` | `501,702` | `11,645,749,736` | `2,308` | `53,444` | `445,950` | `15` | `0` | `23,976`, `1,070,933,366` bp | `421,974` | `10,129,754,487` |
| `LR_ARC_METAFLYE` | `369,428` | `6,444,721,981` | `17,582` | `136,532` | `215,314` | `18` | `0` | `5,708`, `406,805,464` bp | `209,606` | `4,935,217,058` |
| `DSV70` | `4,678,161` | `27,683,464,493` | `3,281,596` | `855,784` | `351,788` (+ `188,938` binned, below) | `3,692` | `973` | `1`, `13,937` bp | `351,787` | `6,647,972,906` |
| **`ULR1A`** | | | | | | | | | **`1,382,950`** | **`27,665,022,612`** |

*Measured* (`/tmp/if2453/c94work/ulr1a_stage_report.json`, `per_source`); the total is the report's
`distinct_bp` = `net_new_bp` and equals the sum of the column (*derived*). Notes:

- **`985,799` genomes** (`983,367` one-contig `kind="prokaryote"` genomes, `assembly_quality="contig"`, and `2,432`
  MAGs, `"mag_mq"`), **`4,145` circular** (`DSV70` `3,686`, `hifiasm` `441`, `metaFlye` `18`), `1,382,950` distinct
  contigs; genetic code `11` in `genomes.json` (the code-25 rescue is the caller's, `GENECALL_MODE=gv-meta-c25`).
- `DSV70`: `188,938` contigs (`5,357,522,009` bp) of the `70` assemblies are exactly contigs of the `PRJNA1244896`
  MAGs staged first in the same stage (`binned_in_stage_mag`); they stay binned. `55` contigs repeat across the
  assemblies and are written once (`repeated_records.tsv`). DEC-65 classes of the `DSV70` candidates: `exact`
  `3,692`, `partial` `438`, `low_complexity` `4`, `none` `536,647`.
- `LR_ARC`: DEC-65 `exact` `15` + `18`, `long` `24` + `11`, `partial` `44` + `27`. `hifiasm` `c` flags give `441` of
  the `464` circular candidates. The two assemblies are of the same reads, so near-identical contigs of the two
  remain (only exact copies are deduplicated); see §6.
- No record had a gap or a non-IUPAC byte (`left_out.tsv` empty); `skipped_members.tsv` lists `DSV70_NCBI`'s
  `SHA256SUMS` and `SOURCE_URLS.tsv` only. All `70` members of the tar were read (*measured*, `records.tsv`).
- **One stage:** `27.665` Gbp new is under the `~40` Gbp of DEC-119 (2) and card B-82, so there is no `ULR1B` of the
  redistributable sources; over `1.5` Gbp, so `DEPTH=called`. The card's estimate was `~12–28` Gbp for all four
  sources (*estimate*, card C-94); the measured `27.665` Gbp of three of them is inside it.

## 3. Ownership: what earlier stages hold (DEC-26)

Card C-92's bounded DuckDB join (`c92._duck_ownership_from_parts`) of every candidate `contig_uid` against the root's
`contig_index` (`56` stages, `--root-stages auto`: `S1` … `GBRMGD`, every stage of `r26.12.1` included) and the
`genomes.json` of `25` `r26.12.2` stages staged before it: `O4 GV2 HROM1 JGIUG1 ARC2 GHM1 SEGC1A SEGC1B PROMGE1
BBSAG1 LR3A LR3B PHG2 SYMPLNT1A SYMPLNT1B EXT2A EXT2B EXT2C LR4WWC ET1 V4 ASG1 GTDB232A GTDB232B JGIEXTV1` (`81`
stages in all). `LR4WWA`, `LR4WWB`, `HOLOB1A`, `HOLOB1B` (plan A′, not in `r26.12.2`, DEC-119 (1)) were compared and
recorded only: `0` shared contigs (`later_records.tsv`).

| Owner | Unbinned contigs dropped | bp | Whole MAGs dropped |
|---|---|---|---|
| `LR3A` | `19,360` | `999,546,132` | — |
| `LR3B` | `10,324` | `478,192,698` | — |
| `ARC2` | `1` | `13,937` | `486` |
| `DPN1` | — | — | `19` |
| **all** | **`29,685`** | **`1,477,752,767`** | **`505` (`691,805,251` bp)** |

*Measured* (report `held_dropped_by`, `held_dropped_bp_by`; `records.tsv` outcomes `mag_all_contigs_held:<owner>`
counted per MAG). The `29,684` `LR3A`/`LR3B` contigs are the `LR_ARC` contigs of the `500` Arctic MAGs card C-90
staged: the subtraction of staged MAG contigs the card asks for. No kept MAG shares a contig with an earlier stage
(`shared_records.tsv` empty), so **`ULR1A` holds `0` contigs of any earlier stage** and its template has no
`EXPECT=held_by` line.

Not compared, because they were not staged when the run began at `21:11:00Z`: `BIOPHGB` (its `genomes.json` was still
arriving on the instance then) and `JGIEXTM1` (still `JGIEXTM1.tmp`). Both are `redistributable: false`. §5 records
their overlap with `ULR1A` measured afterwards.

## 4. Kept out: `LR_COMPOST` (DEC-80 (3))

`LR_COMPOST/contigs.fasta.gz` has no licence record (`sources.yaml`: "ONT-Open-Data is the job list's name for the
bucket's terms, not a licence"), so it is `redistributable: false` and may not share a stage with the three open
sources. It was measured, not staged (`c94_ulr1_unbinned_rescue.py measure`, the same floor, DEC-65 rule
`circular_yes` and join, owners as §3 plus `ULR1A`; unit `c94-measure`):

| Records read | Bases read | Below `5,000` bp | `5..10` kb linear, no ITR | Candidates | Circular | DTR trimmed | ITR | Held by `LR3A` | **New** |
|---|---|---|---|---|---|---|---|---|---|
| `1,878,075` | `59,872,932,425` | `24,758` | `447,054` (`3,777,858,994` bp) | `1,406,263` (`55,994,360,047` bp) | `15,468` | `205` | `195` | `60,912` (`20,464,996,568` bp) | **`1,345,351` contigs, `35,529,363,479` bp** |

*Measured* (`/tmp/if2453/c94work/lr_compost_measure_report.json`; unit `c94-measure`, `21:34:26Z` to `21:47:19Z`,
`12.9` CPU-minutes, `11.8` GB cgroup peak). The held contigs are the contigs of the `5,598` compost MAGs card C-90
staged in `LR3A`; `0` are in `ULR1A` or any other stage. **`35.529` Gbp would be new**: a stage of its own
(`ULR1B`, under `40` Gbp, so one stage), `redistributable: false`. The orchestrating session then asked for it
(2026-12-11, card header amended "C-94 ULR1B = LR_COMPOST"): staged as `ULR1B`, §9.

## 5. Checks

- **Tests** (card C-94, `tests/r1/test_c94_ulr1_unbinned_rescue.py`, `7` tests): failing first on the pod against
  the tree before the script (`076ddd2` plus the test file): `7 failed`, each `FileNotFoundError: ... No such file or
  directory: '/tmp/if2453/ci/C-94ff/scripts/stress/build_stage_pod/c94_ulr1_unbinned_rescue.py'`; on `task/C-94`:
  `7 passed` (*measured*, `scripts/pod_pytest.sh`, wilkcomp02).
- **`s2_check_inputs.py ULR1A genomes.json objects.json`** (full byte pass, in the image on the instance, unit
  `c94-check`): exit `0`, **`problems: []`**, `985,799` genomes, `1,383,097` genome input rows (`147` more than distinct
  contigs: contigs listed in more than one MAG, written once, DEC-27; *derived*), `4,145` circular rows, kinds `["prokaryote"]`, codes `[11]`, quality
  `["contig", "mag_mq"]`; byte pass `106` gzip objects, `1,382,950` records and contigs, `27,665,022,612` bases,
  `0` contigs in no object, `0` records not in genomes, `0` gap or non-IUPAC bytes, `542.2` CPU-s, `1,138,552,832` B
  peak RSS (*measured*, `/tmp/if2453/c94work/ulr1a_s2_check.json`).
- **`stage_est.py conf stages/templates/ULR1A.conf --stage ULR1A --tree <tree> --sums <file>`** (`python3 -I` in the
  image on the instance, the tree copy with this template and note): exit `0` (`DEPTH=called`,
  `GENECALL_MODE=gv-meta-c25`, `CRISPR=yes`, `AFTER=JGIEXTV1`, `108` sums written) (*measured*). `stage_est.py before`
  was not run: `ULR1A`'s prefix (`r26.12.2`'s chain) is not built in any root.
- **Overlap with stages staged after the run began** (record only, exact `contig_uid`, DuckDB on the two
  `genomes.json`, `/tmp/if2453/c94work/scripts/overlap.py` in the image, unit `c94-overlap`): `BIOPHGB` `1,277,271`
  contigs, **`0`** shared with `ULR1A`'s `1,382,950` (*measured*, `overlap_biophgb.json`). `JGIEXTM1` was still being
  staged (`JGIEXTM1.tmp`, card C-105) when this note was written and is not compared; the r26.12.2 chain's ownership
  step (card A-29) compares it wherever the chain puts it.
- **`r26_sync_sources_ledger.py verify`** (in the test image on wilkcomp02, the worktree mirrored by
  `pod_pytest.sh`): `OK: sources=242 url_forms=1100 conf_stages=77 remainders_checked=12`, exit `0`; with
  `--require-remainder ULR1A --require-remainder LR_COMPOST`: `OK: ... conf_stages=77 remainders_checked=2`, exit `0`
  (*measured*).

## 6. What is left, and an open point

- `ULR1A_left_for_later.tsv.gz` (`1,045,832` rows, `9,207,410` B, sha256
  `4f54a7280f691b6286c2e074ebece7667adf72ee1563c7685e84b57a032ecc32`, *measured*): **`1,045,760` linear contigs of
  `5,000..9,999` bp with no ITR** (`DSV70` `855,784` / `5,870,963,953` bp, `metaFlye` `136,532` / `1,032,212,163` bp,
  `hifiasm` `53,444` / `434,818,835` bp; `7,337,994,951` bp, *derived* sum), one row each, and `72` per-member rows
  counting the `3,301,486` records below `5,000` bp (`9,886,338,613` bp, *derived* sum of the `per_source` figures),
  which DEC-60 (1) puts outside the corpus. The `5..10` kb linear contigs are inside DEC-60 (1)'s floor and are the
  remainder a later `ULR` stage can take (CATALOG_GOAL §4.1).
- `LR_ARC`'s two assemblies are of the same reads (`metaFlye` and `hifiasm-meta`), and `ULR1A` keeps both: exact
  copies are removed (DEC-27) but near-identical contigs are not, so part of `LR_ARC`'s `15.065` Gbp is redundant
  (not measured). The orchestrating session's answer (2026-12-11): keep both; the catalog keeps near-duplicates.

## 7. Staged files (`/tmp/if2453/s2/inputs/ULR1A/`, the template's `INPUTS`)

`118` files, `10,000,668,406` B (*measured*, `du -sb`): `106` FASTA parts (`9,624,673,542` B: `23`
`ulr1a_dsv70_ncbi`, `57` `ulr1a_lr_arc`, `26` `ulr1a_dsv70`; each at most `2^28` decompressed bytes, card B-82,
`11,174,666..92,749,498` B compressed), `genomes.json` (`145,157,629` B, sha256 `62c68b6f…c143ce`), `objects.json`
(`38,611` B, sha256 `4a09f300…fe87`), `records.tsv` (`219,805,886` B), `held_dropped.tsv` (`1,759,625` B),
`repeated_records.tsv`, `left_out.tsv`, `skipped_members.tsv`, `shared_records.tsv`, `later_records.tsv`,
`ULR1A_left_for_later.tsv.gz`, `stage_report.json`, and `SHA256SUMS` (`117` lines, `11,266` B, sha256
`7ab0604fc1758f9d11801ef384b8e16ae2e3e333bfbd771cb8b0fa26506da95e`) (*measured*, `ls -l`, `sha256sum`). The `108`
`SUM=` lines of the template (`genomes.json`, `objects.json` and the parts) are also appended to the B-82 sidecar
`2026-12-08_b82_split_sums.tsv` as stage `ULR1A`: the stage is born split, and the r26.12.2 pipeline's `split_sums`
step needs a sidecar line set for every chain stage.

## 8. Mirror to `tower`

`tower` pulled the stage from the instance (`ssh root@tower rsync -a --bwlimit=12000 -e 'ssh -i
/root/.ssh/id_ed25519_oci' ubuntu@150.136.44.182:/tmp/if2453/s2/inputs/ULR1A/
/mnt/user/research-bulk/bio-box/sources/ULR1A/`, exit `0`), then `sha256sum -c SHA256SUMS` on `tower`: **`117` of
`117` OK, `0` failed**, `rc=0`; `118` files, `10,000,668,406` B, `SHA256SUMS` sha256
`7ab0604fc1758f9d11801ef384b8e16ae2e3e333bfbd771cb8b0fa26506da95e`, equal to the instance's (*measured*, `tower`,
2026-12-11).

## 9. Stage `ULR1B`: `LR_COMPOST` alone (`redistributable: false`)

Asked for by the orchestrating session after §4 (2026-12-11; card C-94's header amended "C-94 ULR1B = LR_COMPOST"):
the same rules as `ULR1A`, one source, `redistributable: false` (DEC-80 (3): no open source in it). Sources file
`/tmp/if2453/c94work/scripts/ulr1b_sources.json` (`tower_lr_compost`, group `ulr1b_lr_compost`, `circular_rule:
circular_yes`, licence recorded as the job list states it, no licence record). Unit `c94-stage-b` (same slice,
`Nice=19`, `MemoryMax=64G`, `CPUQuota=200%`, the image), `2026-12-11T22:43:36Z` to `23:05:25Z`, `21.7` CPU-minutes;
the cgroup memory peak reached the `64.0` GB limit (page cache of the spool and the input counted; `0` OOM events in
the unit's journal, exit `0`) (*measured*, `journalctl`).

Owners (`84` stages): the root's `56`, `ULR1A`'s `25` `r26.12.2` stages, and `ULR1A`, `JGIEXTM1`, `BIOPHGB` (the
orchestrating session's list); `LR4WWA`, `LR4WWB`, `HOLOB1A`, `HOLOB1B` recorded only (`0` shared). `DRYPHG1` and
`DRYPRO1` appeared in `/tmp/if2453/s2/inputs/` while this ran (no `genomes.json` in `DRYPHG1` yet) and are not owners;
the chain's ownership step compares them.

| | Records read | Candidates (`>= 10` kb, or `>= 5` kb circular/ITR) | Circular | DTR trimmed | ITR | Held, dropped | **New** |
|---|---|---|---|---|---|---|---|
| `LR_COMPOST` | `1,878,075` (`59,872,932,425` bp) | `1,406,263` (`55,994,360,047` bp) | `15,468` | `205` | `195` | `60,912` by `LR3A` (`20,464,996,568` bp) | **`1,345,351` contigs, `35,529,363,479` bp** |

*Measured* (`/tmp/if2453/c94work/ulr1b_stage_report.json`), equal to the §4 measurement. **`1,345,351` genomes**
(one-contig `kind="prokaryote"`, `"contig"`), **`13,749` circular** (of the `15,468` circular candidates, `1,719` were
among the held contigs, *derived*), `0` repeated records, `0` left out, `0` held by `ULR1A`, `JGIEXTM1` or `BIOPHGB`;
`35.529` Gbp is under `40` Gbp: one stage. DEC-65 classes: `exact` `205`, `partial` `605`, `long` `29`,
`unresolved` `2`, `none` `1,405,422`. `ULR1B_left_for_later.tsv.gz` (`447,055` rows, `4,213,936` B, sha256
`54b88275087e0530c3b81715917c622d4114c8f4fa93c2326fef7eba845c4d2e`): `447,054` linear `5..10` kb contigs without an ITR
(`3,777,858,994` bp) and `1` per-member row for the `24,758` records under `5` kb (`100,673,776` bp).

Files (`/tmp/if2453/s2/inputs/ULR1B/`): `147` files, `12,671,425,602` B (*measured*, `du -sb`): `135` parts
`ulr1b_lr_compost.part-*` (`12,325,622,106` B), `genomes.json` (`179,399,151` B, sha256 `0af3eb7d…a2f012`),
`objects.json` (`57,243` B, sha256 `52785b63…ec28f1f`), the record tables and `SHA256SUMS` (`146`
lines, sha256 `19037a8a290e7e5d47f23eaf02bec3adee96efbf16245ac45803bb8701dd84bd`). Template
`stages/templates/ULR1B.conf` (`DEPTH=called`, `GENECALL_MODE=gv-meta-c25`, `CRISPR=yes`,
`AFTER=ULR1A,JGIEXTM1,BIOPHGB`, `137` `SUM=` lines, also appended to the B-82 sidecar as stage `ULR1B`).

Checks:

- `s2_check_inputs.py ULR1B genomes.json objects.json` (in the image on the instance, unit `c94-check-b`):
  exit `0`, **`problems: []`**, `1,345,351` genomes and genome input rows, `13,749` circular rows, kinds
  `["prokaryote"]`, codes `[11]`, quality `["contig"]`; byte pass `135` gzip objects, `1,345,351` records and contigs,
  `35,529,363,479` bases, `0` contigs in no object, `630.0` CPU-s, `1,416,130,560` B peak RSS (*measured*,
  `/tmp/if2453/c94work/ulr1b_s2_check.json`).
- `stage_est.py conf stages/templates/ULR1B.conf --stage ULR1B --tree <tree> --sums <file>` (`python3 -I` in the
  image on the instance): exit `0` (`DEPTH=called`, `GENECALL_MODE=gv-meta-c25`, `CRISPR=yes`, `AFTER=ULR1A JGIEXTM1
  BIOPHGB`); its `137` sums are `137` lines of `SHA256SUMS` (*measured*, `grep -c -x -F -f`).
- Mirror: `tower` pulled `/tmp/if2453/s2/inputs/ULR1B/` into `tower:/mnt/user/research-bulk/bio-box/sources/ULR1B/`
  (`rsync -a --bwlimit=12000`, exit `0`), then `sha256sum -c SHA256SUMS` on `tower`: **`146` of `146` OK, `0`
  failed**, `rc=0`; `147` files, `12,671,425,602` B, `SHA256SUMS` sha256
  `19037a8a290e7e5d47f23eaf02bec3adee96efbf16245ac45803bb8701dd84bd`, equal to the instance's (*measured*, `tower`).
- `r26_sync_sources_ledger.py verify` (test image on wilkcomp02) with `ULR1B.conf`: `OK: sources=242 url_forms=1100
  conf_stages=78 remainders_checked=12`, exit `0` (*measured*).
- Tests (DEC-121, targeted): `tests/r1/test_c94_ulr1_unbinned_rescue.py`, `test_r26_sync_sources_ledger.py`,
  `test_stage_driver.py`, `test_a44_oci_pipeline_scripts.py` and `tests/r0` on the pod: `651` passed, `0` failed,
  errors or skips, exit `0` (*measured*, `pod_pytest.sh -rA`).
