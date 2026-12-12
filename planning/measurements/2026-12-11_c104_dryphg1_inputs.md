# Card C-104: the Dryad CC0 prophage and virome sets staged as `DRYPHG1`, the Dryad CC0 prokaryote genomes as `DRYPRO1`, for `r26.12.2` (DEC-119)

- **Date and hosts:** 2026-12-11, `wilkcomp02` (the pod) and `tower`. Times CST. Every number carries a label
  (`AGENTS.md` §6): *measured* (on the named host, 2026-12-11, by the command or file named), *derived* (formula and
  inputs), *published* or *estimate* (source).
- **Decisions:** DEC-119 (2) (`DRYPHG1` joins `r26.12.2`), DEC-92 (the `dryad_bonus_cc0_r26_12` harvest), DEC-65 (DTR
  trimming), DEC-26 (first owner), DEC-27 (a genome listed once), DEC-80 (3) (one licence class per stage: all
  `CC0-1.0`), DEC-89 (2).
- **Code:** `scripts/stress/build_stage_pod/c104_dryad_bonus_inputs.py` (`stage-dryphg1`, `stage-drypro1`); tests
  `tests/r1/test_c104_dryad_bonus_inputs.py`; templates `scripts/stress/build_stage_pod/stages/templates/DRYPHG1.conf`
  and `DRYPRO1.conf`.
- **Read only:** `tower:/mnt/user/research-bulk/bio-box/sources_incoming/DRYAD_BONUS/`, the pod data root
  `/tmp/if2453/r10/root` (contig index of `32` stages), the `genomes.json` of `50` staged stages (§4). Nothing on
  `/stor` or `tower` was overwritten or deleted.
- **Kinds are not mixed:** the card stages the two viral records as `DRYPHG1` and, "as a separate stage only if they
  are prokaryote genomes", the Kamchatka and shipworm records; both are prokaryote genomes (§1), so they are the
  separate stage `DRYPRO1` (its own template, a file the card's Files line does not name; the card's Do asks for it).

## 1. `DRYAD_BONUS` on `tower`: what each record holds

`tower`'s ten record directories hold `139` files (the `SHA256SUMS` line counts, *measured* `wc -l` on `tower`), as
`sources.yaml` `dryad_bonus_cc0_r26_12` records. Every file is `CC0-1.0` by its `SOURCE_URLS.tsv` line (Dryad API v2,
read at fetch on 2026-11-29). Four records are staged here:

| Record | Files | Bytes (`du -sb`) | What it is (member lists read on the pod) | Stage |
|---|---:|---:|---|---|
| `PROPHAGE_DB` (doi:10.5061/dryad.3n5tb2rs5) | 5 | 1,488,527,109 | `archaeal_host_prophages.tar.gz` (`11,942` one-record `.fna` members), `bacterial_host_prophages.tar.gz` (`323,608`), `unknown_host_prophages.tar.gz` (`21,226`): VIBRANT prophages of GTDB r207, NCBI RefSeq and SPIRE host genomes, `356,776` records, `4,658,730,200` bp (*measured*), equal to the README's `356,776` (*published*); `metadata.xlsx` (CheckV, geNomad, host metadata) and `README.md`, not sequence. The README's `prophage_proteins.faa.gz` was not fetched | `DRYPHG1` |
| `NM_SOIL_VIROMES` (doi:10.5061/dryad.h1893200p) | 25 | 158,863,917 | `23` FASTA, CheckV medium and high-quality viruses of `12` size-filtered soil viromes and `11` bulk metagenomes from three New Mexico ski areas (README), `3,594` records, `3,585` distinct
contigs of `158,379,834` bp (§2); `Dryad_Metadata.xlsx` and `README.md`, not sequence. The `*_Metagenome_*` files hold viruses found in bulk metagenomes, not cellular contigs (README), so they are viral too | `DRYPHG1` |
| `KAMCHATKA_THERMAL_MAGS` (doi:10.25338/B8N01R) | 38 | 52,850,992 | `36` MAGs (`ARK-01..16`, `ZAV-01..20`, one `.fna` each; `14` archaea and `22` bacteria by the authors' table) and two tables (`README_Kamchatka_MAG_Taxonomy_Supp_Table.csv`, lines ending in CR alone; `ManuscriptSupplementalTables.xlsx`) | `DRYPRO1` |
| `SHIPWORM_SYMBIONTS` (doi:10.5061/dryad.ksn02v7jd) | 5 | 120,262,645 | `Supplementary_data_files.zip`: `82` FASTA in `Isolates_and_MAGs_fasta/` (`78` symbiont isolate genomes, `4` MAGs), three `.xlsx` (CheckM of every FASTA, CheckM of the authors' MAGs, ANI/AF); three `.txt` tables and `README.md` beside it | `DRYPRO1` |

The other six records (`10,448,260,404` B, *derived*: sum of their `du -sb`) wait for a later stage (§8).

**Bytes to the pod.** `scripts/orchestrator/relay_to_pod.sh --streams 1` (`--dry-run` first), `tower`'s `SHA256SUMS`
of each record as the list, the pod hashing each stream as it wrote it: `73` of `73` files verified, `0` failed
(*measured*, relay log, 15:23 to 15:27 CST): `bacterial_host_prophages.tar.gz` (`1,317,911,326` B, `110` s,
`11.98` MB/s) and `metadata.xlsx` (`90,650,745` B) to `/stor/scratch/Wilke/if2453/bio-box-staging/DRYPHG1/dl/`,
`Supplementary_data_files.zip` (`120,237,524` B) to `/stor/scratch/Wilke/if2453/bio-box-staging/DRYPRO1/dl/`, the
other `70` files (each under `64 MiB`) to `/tmp/if2453/c104/dl/<record>/`.

## 2. Stage `DRYPHG1` (Prophage-DB + NM soil viromes, `kind="virus"`)

`stage-dryphg1` reads the three tarballs (by name) member by member, then the NM soil FASTA files (by name), and gives
every record DEC-65 by its origin (`dtr_policy`):

- a piece of a host contig (VIBRANT `<scaffold>_fragment_<n>`, CheckV `provirus`): linear, untrimmed
  (`partial_kept_linear`);
- a whole record of a public-database genome (Prophage-DB members `GTDB_*`, `NCBI_*` and `SPIRE_specI_*`, which are
  INSDC assemblies): kept as deposited, linear (`public_db_as_deposited`, DEC-65 (2));
- a whole metagenome-assembled record (`SPIRE_spire_mag_*` members, every NM soil record): DEC-65 (1) as `V4` had it
  (`c67_peony_lr_viromes.apply_dec65_metagenomic`): an exact, not low-complexity direct terminal repeat of
  `20..1,000` bp has its trailing copy trimmed and the record is staged circular; every other class linear,
  untrimmed.

Each distinct `contig_uid` is written once (the first record; Prophage-DB headers are prefixed with their member's
name, `<member>|<header>`, since SPIRE `k141_*` names repeat across MAGs), and listed as one `kind="virus"`, code
`11` (gv-meta picks each contig's table at gene calling), `assembly_quality="vOTU"` genome.

| Quantity | Value | Label |
|---|---:|---|
| Records read (Prophage-DB `356,776`; NM soil `3,594`) | 360,370 | *measured* |
| Records refused (not DNA or empty) | 0 | *measured* |
| Distinct contigs = genomes (archaeal `11,939`, bacterial `322,400`, unknown-host `21,226`, NM soil `3,585`) | 359,150 | *measured* |
| Repeated records listed once (DEC-27) | 1,220 | *measured* |
| Distinct bases | 4,810,398,196 (Prophage-DB object `4,652,018,362`; NM soil object `158,379,834`) | *measured* |
| Contig length, least / most | 1,000 / 546,527 bp | *measured* |
| DEC-65 classes over records | `public_db_as_deposited` 85,821; `partial_kept_linear` 78,265; `none` 193,727; `exact` 2,272; `partial` 281; `long` 3; `low_complexity` 1 | *measured* |
| By origin | GTDB 66,093 public + 37,741 partial; NCBI 2,097 + 6,123; SPIRE specI 17,631 + 11,726; SPIRE MAG 2,135 exact, 190,469 none, 196 partial, 1 low complexity, 22,564 partial-header; NM soil 137 exact, 3,258 none, 85 partial, 3 long, 111 provirus | *measured* |
| Circular genomes (exact DTR trimmed) / bases trimmed | 2,272 / 285,406 | *measured* |

*Measured*: `/tmp/if2453/c104/meta/DRYPHG1/stage_report.json`. The records read equal the README's `356,776`
prophages plus the `3,594` NM soil records (the census of the member lists, 15:28).

## 3. Stage `DRYPRO1` (Kamchatka MAGs + shipworm symbionts, `kind="prokaryote"`)

One genome per FASTA file (`36` Kamchatka, `82` shipworm), linear, whole as deposited (isolates intact, DEC-84 (2));
each contig written once (header `<genome>|<header>`), a contig in two genomes listed in both (DEC-27). The code is
card C-92's screen (`screen_prokaryote_code`: tables `11`, `4`, `25`, with the authors' taxonomy or CheckM lineage):
all `118` code `11` (`116` on the fast pass, `2` with the alternatives tested and `11` kept: `ARK-01`, `PMS-3231U`).
Quality by C-92's rule from the providers' CheckM (the Kamchatka table's `CheckM_Perecent_Complete` and
`CheckM_Percent_Contamination`; the zip's `CheckM_isolates_results.xlsx`, which lists all `82` FASTA): a MAG `mag_hq`
(`>= 90` / `<= 5`), `mag_mq` (`>= 50` / `<= 10`) or `scaffold`; an isolate `complete` when it is one record named
closed or rotated, else `contig`.

| Quantity | Value | Label |
|---|---:|---|
| Genomes (Kamchatka `36`, shipworm `82`: `78` isolates, `4` MAGs) | 118 | *measured* |
| Quality | `complete` 23, `contig` 55, `mag_hq` 14, `mag_mq` 19, `scaffold` 7 | *measured* |
| Records read / refused | 14,229 / 0 (`3` repeated inside a genome) | *measured* |
| Distinct contigs / bases | 13,318 / 434,296,108 | *measured* |
| Contigs listed in two or more genomes (DEC-27) | 713 | *measured* |
| Code conflicts (a contig in genomes of two codes) | 0 | *measured* |
| `r232_status.tsv` | all `118` `not_visible_to_accession_test` (no assembly accession in hand; the C-74 index's test reads assembly accessions) | *measured* |

*Measured*: `/tmp/if2453/c104/meta/DRYPRO1/stage_report.json` and `drypro1_metadata.tsv`. No genome was left out
(STAGING_WORKER_RULES: removals are only exact repeats, the code screen and `s2_check_inputs.py`). Two shipworm files
are one isolate assembled twice, `SR01922_scaffolds` and `SR01922_scaffolds_filtered` (`109` and `78` contigs): both
are staged, their shared contigs once; the card does not say to keep one, so the choice is left to the orchestrating
session (open question).

## 4. Ownership: what earlier stages hold (DEC-26)

Exact `contig_uid` (after DEC-65 trimming), first owner in build order, by card C-92's bounded DuckDB join
(`c92._duck_ownership_from_parts`, at most `4` threads, `8 GB`): the root's `32` stages (`S1, P1..P6, H1, PL1, C5,
V1, G1, SPX1`, then the `r26.11.4` chain `V2 .. GART2`), the `24` of `r26.12.1` and the `23` staged `r26.12.2` stages
`O4 .. PHG2` (card C-68's `owners.tsv`, the same set and order as card C-67's `V4`), then the `r26.12.2` stages staged
on the pod since: `V4` (`/tmp/if2453/s2/inputs/V4`), `ET1` (`/tmp/if2453/s2/inputs/ET1`) and `BIOPHGB`
(`/tmp/if2453/c93/meta/BIOPHGB`, card C-93, staged on the pod 2026-12-11 12:28 and not merged when this ran): `82`
stages. `DRYPRO1` was compared against the same `82` and `DRYPHG1`. Not in the set, because they are not on the pod:
`JGIEXTV1`/`JGIEXTM1` (C-105), `ULR1A` (C-94), `ASG1`, `GTDB232A/B`, `JLR1A..B` (staged on the OCI instance,
DEC-120); the chain card's ownership run (`r26122_pipeline.sh` step 5) recomputes it over the final chain.

**`DRYPHG1`:** `73,700` contigs / `817,946,449` bp held by `54` stages; **new: `285,450` contigs /
`3,992,451,747` bp (`3.992` Gbp)** (*measured*). Most held contigs are whole host scaffolds that VIBRANT called viral
(the `lytic` records of GTDB and SPIRE genomes), held by the prokaryote stages that hold those genomes:

| Owner | Contigs | Bases | Owner | Contigs | Bases |
|---|---:|---:|---|---:|---:|
| `GRARE1` | 32,533 | 233,006,289 | `GRARE2` | 2,129 | 14,668,853 |
| `GART1` | 9,911 | 64,209,611 | `GRARE3` | 2,013 | 12,685,419 |
| `V3` | 4,922 | 194,449,234 | `ARC2` | 1,887 | 19,178,800 |
| `SYMPLNT1A` | 3,643 | 36,815,654 | `SPX1` | 1,820 | 21,266,278 |
| `GART2` | 3,238 | 20,481,974 | `BIOPHGB` | 1,585 | 22,655,161 |
| `G1` | 3,192 | 26,605,344 | `MV1` | 1,573 | 56,960,517 |

and `42` more with fewer (`DPN1` 729, `LR2` 600, `HOLOB1A` 592, `SYMPLNT1B` 548, `EXT2B` 485, `V2` 388, `V4` 257,
`PHG2` 246, `V1` 214, `PL3` 192, `SAG1` 165, `JGIUG1` 123, `MV2` 75, `PL1` 74, `LR4WWC` 60, `HROM1` 50, `P4` 48, `PL2`
46, `LR3A` 45, `GHM1` 36, `HOLOB1B` 35, `P5` 35, `RMD1` 33, `P3` 32, `SAG3` 29, `SEGC1A` 27, `P2` 19, `SEGC1B` 15,
`EXT2A` 11, `EXT2C` 11, `MIR2` 6, `SAG2` 5, `H1` 4, `MVEUKV` 4, `S1` 4, `LR1` 3, `NX1` 2, `SYM1` 2, `C5` 1, `P1` 1,
`P6` 1, `SAT1` 1; the template's `EXPECT` lines and `stage_report.json` give every figure). Held contigs stay listed in
`genomes.json`; ingest stores and calls them once, in their first owner. `3.992` Gbp new is under the `40` Gbp of B-82
and DEC-119 (2), so one stage; over `1.5` Gbp, so `DEPTH=called`.

**`DRYPRO1`:** `1,789` contigs / `17,977,784` bp held (`ARC2` 1,008 / 5,392,194; `GRARE1` 773 / 2,987,432; `P5` 2 /
9,559,185; `GHM1` 3; `PL3` 2; `DRYPHG1` 1); **new: `11,529` contigs / `416,318,324` bp (`0.416` Gbp)** (*measured*).
Whole or nearly whole genomes already held: Kamchatka `ARK-12`, `ARK-14`, `ARK-15`, `ZAV-06` (part), `ZAV-18` by
`ARC2`, `ARK-16`, `ZAV-19` by `GRARE1` (GlobDB archaea), and the closed `Teredinibacter haidensis` Bs08 and
`T. purpureus` Bs12 chromosomes by `P5` (*measured*, `held_by_genome.py` over `records.tsv` and
`shared_records.tsv`). `0.416` Gbp new is under `1.5` Gbp, so `DEPTH=annotated` with the release's Pfam `38.2`.

## 5. Checks

- `s2_check_inputs.py DRYPHG1 genomes.json objects.json` in `/tmp/if2453/s2/inputs/DRYPHG1/` (full byte pass): exit
  `0`, `problems: []`, `359,150` genomes, `2,272` circular rows, kinds `["virus"]`, codes `[11]`, quality `["vOTU"]`,
  `gene_call_mode {"virus": "gv-meta"}`, `359,150` records, `4,810,398,196` bases, `0` non-IUPAC, `0` contigs in no
  object, `43.1` CPU-s, `526,430,208` B peak RSS (*measured*, `DRYPHG1_s2_check.json`).
- `s2_check_inputs.py DRYPRO1`: exit `0`, `problems: []`, `118` genomes, kinds `["prokaryote"]`, codes `[11]`,
  quality `complete, contig, mag_hq, mag_mq, scaffold`, `13,318` records, `434,296,108` bases, `11.4` CPU-s
  (*measured*, `DRYPRO1_s2_check.json`).
- B-82 split (`b82_split_objects.py <INPUTS> /tmp/if2453/c104/<STAGE>.split --target-bytes 268435456 --threads 1`):
  `DRYPHG1` `2` objects in, `19` out (the Prophage-DB object as `18` parts of `126,496,973..268,435,009` B of FASTA,
  `18,425..22,544` records each; the NM soil object of `158,466,395` B copied as it is); `DRYPRO1` `2` in, `3` out (the
  shipworm object as `2` parts; the Kamchatka object copied). `s2_check_inputs.py` on each split set (through a copy of
  its `objects.json` pointed at the split directory, written outside the set): exit `0`, `problems: []`, the same
  genome, record and base counts as the unsplit sets, `0` contigs in no object (`49.0` and `11.0` CPU-s; *measured*,
  `<STAGE>_split_s2_check.json`).
- `stage_est.py conf stages/templates/<STAGE>.conf --stage <STAGE> --tree <tree>` in the image: `DRYPHG1` exit `0`
  (`DEPTH=called`, `GENECALL_MODE=gv-meta`, `CRISPR=yes`, `AFTER=V4 BIOPHGB`); `DRYPRO1` exit `0`
  (`DEPTH=annotated`, `pfam 38.2 gathering`, `CRISPR=yes`, `AFTER=DRYPHG1`) (*measured*, `wilkcomp02`, 16:33).
  `stage_est.py before` was not run: the prefix (`r26.12.1`, `r26.12.2`) is not built in `/tmp/if2453/r10/root`.
- `scripts/orchestrator/r26_sync_sources_ledger.py verify`: exit `0`, `OK: sources=242 url_forms=1100 conf_stages=78
  remainders_checked=12` (*measured*, same run).

## 6. Staged files

### 6.1 `DRYPHG1` (`/tmp/if2453/s2/inputs/DRYPHG1/`, the template's `INPUTS`; `1,563,017,314` B)

| File | Bytes | sha256 |
|---|---:|---|
| `dryphg1_prophage_db.fna.gz` | 1,372,845,549 | `a164aa9b15ede0cfc75f2a6824f8e72d8f9d96fa364fd3186242abf0e875a0b9` (also on `/stor/scratch/Wilke/if2453/bio-box-staging/DRYPHG1/`) |
| `dryphg1_nm_soil_viromes.fna.gz` | 45,314,264 | `385cea1ba7f7e2dfa8eb7efbf642dfb41a2e64e98e9d138c920ccc973df25f2a` |
| `genomes.json` | 48,921,648 | `de776c9800d0f8601e6ade99ca2a53d96cd15ae8a2eff1d92fd9f807e8cf24c7` |
| `objects.json` | 736 | `62559871575f3b4fb01ef84275dd41cc2b3d8ea89d6a7b7e40d5ad70f1d440fc` |
| `objects_staging.json` | 757 | `724ddf2fa701eb7e252f32214d598bc85a229e81852788804d76894da98f1ff2` (names the `/stor` and `/tmp/if2453/c104/meta` copies) |
| `records.tsv` | 85,176,812 | `f97bf4d54e4c716c53a5536d83ff6a9d14967b2fdfadab0630ff07e3409a3e3f` (also on `/stor`) |
| `shared_records.tsv` | 10,002,260 | `8c560d5a8ad703fd0ba162c6a7407efdb07424037e2684dd731847edecbb0f9e` |
| `trims.tsv` | 454,167 | `1a8803193a7d6e449de8b768e55936bd1f92fee3071c368c325eeb02a69d3715` |
| `repeated_records.tsv` | 295,559 | `ae687d841b163dcc8f669687297b9b1d25f67ce3fb703c29a7958a72b629e29d` |
| `stage_report.json` | 5,349 | `c804fae945adea63847a984f088d8e4121aa6f58c17a7c1214a232f8a97c0c0b` |
| `skipped_members.tsv` | 149 | `ed61723566b14ff24b15a4c20974a2efc9d93ee29b5fa99ef6e7ddc9a730ae0d` |
| `DRYPHG1_left_for_later.tsv.gz` | 64 | `fce22571ad44afcf76d6b1f8bc6c16c7320aa0b24011d2dfbcbf8cce7730367c` (header only) |

### 6.2 `DRYPRO1` (`/tmp/if2453/s2/inputs/DRYPRO1/`; `134,666,322` B)

| File | Bytes | sha256 |
|---|---:|---|
| `drypro1_shipworm_symbionts.fna.gz` | 117,120,148 | `cd347e4c2fd557217d3d485ed80fae038331b149c60f8be4334f965f22262c43` (also on `/stor/scratch/Wilke/if2453/bio-box-staging/DRYPRO1/`) |
| `drypro1_kamchatka_thermal_mags.fna.gz` | 14,964,928 | `548f63ef24fe9e20eff7b33b03ca41ba013935876eeea43792faa408fd8cd2a0` |
| `genomes.json` | 524,822 | `29b3c922af17b0b8bfadd654cbf7b00c4edf6fbbc49f9a961bef9431d06fc448` |
| `objects.json` | 1,031 | `52b8211a463b28f954408284ec2c3013ce83975adb5e81d3ee788d0f99308429` |
| `objects_staging.json` | 678 | `5488e7a519f3f67eaa8753fe88d41a15f7757f669f6fa55ce1f634bbbdfc4284` |
| `records.tsv` | 1,940,236 | `dda33588f27ef34ecba7588a5a912a7af1a647bf39d9ad04ccc1d3d7aa304a35` |
| `drypro1_metadata.tsv` | 22,038 | `64e8a6268d116185cea28eadd1dfd9dff8d6b80a4cf2070fea0929f6a240ccd3` |
| `r232_status.tsv` | 10,340 | `5e8937d37d035658348189f0d08f9cbbfc5be0390e4163c4e3d3af26bb426dd9` |
| `shared_records.tsv` | 78,684 | `544743ba271bccdf6196044118d6c461d3b321af744a30f8e17f485e2b9f7912` |
| `repeated_records.tsv` | 310 | `1699869218cba822fe956a30da9e2e1cf4c2830a6f4a7177cb21a516ceb91ad4` |
| `stage_report.json` | 3,028 | `ab5bef591675b1ebddbad651062d9621255dd272c5c06f7eb4a559eed6e9c40a` |
| `skipped_members.tsv` | 389 | `998a1cde0f6db14e3a3765b935e7bcb42e64a0672dc8081753de08d3645855c6` |
| `DRYPRO1_left_for_later.tsv.gz` | 64 | `fce22571ad44afcf76d6b1f8bc6c16c7320aa0b24011d2dfbcbf8cce7730367c` (header only) |

*Measured* (`sha256sum` and `ls -l` on `wilkcomp02`; `<STAGE>_inputs.sha256` in `/tmp/if2453/c104/logs/`).

### 6.3 The B-82 split sets (`/tmp/if2453/c104/DRYPHG1.split/` `1,752,807,993` B; `/tmp/if2453/c104/DRYPRO1.split/` `150,666,454` B)

The same `genomes.json` and record tables as §6.1 and §6.2, a new `objects.json` naming the parts at the production
path `/tmp/if2453/s2/inputs/<STAGE>/`, and the parts; each set's `SHA256SUMS` lists every file but itself. The `SUM=`
lines (*measured*, printed by the split) are appended to `planning/measurements/2026-12-08_b82_split_sums.tsv` for
stages `DRYPHG1` (`21` lines: `genomes.json`, `objects.json` `69884c913292deffba2a1ea1ac53af6b26c3abbfe8214303fc55ea1c10576d7a`,
`dryphg1_prophage_db.part-00000..00017.fna.gz`, `dryphg1_nm_soil_viromes.fna.gz`) and `DRYPRO1` (`5` lines:
`genomes.json`, `objects.json` `60bdd6b68d67b575d917a7da5280cf61ffa4e317fdc8faf9470515a23cf5675c`,
`drypro1_kamchatka_thermal_mags.fna.gz`, `drypro1_shipworm_symbionts.part-00000..00001.fna.gz`).

## 7. Mirror to `tower`, and what the instance needs

`scripts/orchestrator/relay_to_tower.sh --streams 1`, one relay at a time (`--dry-run` first for `DRYPHG1` and
`DRYPRO1.split`), `tower` hashing each stream as it wrote it (*measured*, relay log and `sha256sum` on `tower`,
2026-12-11):

| `tower` directory | Files verified | Bytes (`du -sb`) | Time | `SHA256SUMS` sha256 |
|---|---:|---:|---|---|
| `/mnt/user/research-bulk/bio-box/sources/DRYPHG1/` | 12 of 12 | 1,563,018,341 | 16:17 to 16:20 (the FASTA `125` s, `10.98` MB/s) | `14cc8597d5cb90f899a51e70ed73b8dac7bf07666cbd598a47740bc4e322bd65` |
| `/mnt/user/research-bulk/bio-box/sources/DRYPHG1.split/` | 29 of 29 | 1,752,807,993 | 16:20 to 16:23 | `46d85ac583d0092645c8e27b9f6bd30292f9c53a2697d570082d1a1ac109f373` |
| `/mnt/user/research-bulk/bio-box/sources/DRYPRO1/` | 13 of 13 | 134,667,456 | 16:23 to 16:24 | `0f1b709aac163e2bb3c4df10e67194bddb9947c6fa0fc3cdc38a9749eb6b6388` |
| `/mnt/user/research-bulk/bio-box/sources/DRYPRO1.split/` | 14 of 14 | 150,666,454 | 16:24 to 16:25 | `f5444785f8ee8be9ddf100412e89b0f97ae186a0a6f16b1faf5ccc1ba8380804` |

`0` failed. For the instance (the orchestrating session copies): `sources/<STAGE>.split/` to
`/tmp/if2453/s2/inputs/<STAGE>/` (its `objects.json` names the parts there) with the `SUM=` lines of §6.3 in the B-82
sidecar; or `sources/<STAGE>/` as it is, which the template's own `SUM=` lines name. Both stages are
`redistributable: true` (`CC0-1.0`).

## 8. The other six `DRYAD_BONUS` records, for a later stage

All `CC0-1.0`, on `tower` only (not relayed, not staged); bytes `du -sb` on `tower`, file counts from their `SHA256SUMS`
(*measured*):

| Record | DOI | Files | Bytes | What `tower` holds |
|---|---|---:|---:|---|
| `WESTERN_ARCTIC_MAGS` | `10.5061/dryad.g4f4qrfxk` | 2 | 608,265,637 | `WesternAO_MAGs-contigs.zip`, `README.md` |
| `LAKEPULSE_MAGS` | `10.5061/dryad.zkh1893fs` | 2 | 643,066,946 | `LakePulse_MAGs-contigs.zip`, `README.md` |
| `STM_HG_MAGS` | `10.5061/dryad.9zw3r22mz` | 2 | 835,269,325 | `StMaurice_MAGs_contigs.tar.gz`, `README.md` |
| `METAHIPMER_98TB` | `10.5061/dryad.547d7wmhd` | 5 | 6,871,920,537 | `hmb_exa_contigs.fna.gz` (`6,867,314,581` B: by its name an assembly's contigs, not genomes; its README not read here), `hmb-all-virus.txt.gz`, `hmb-all-plasmid.txt.gz` (contig labels), `SupplementaryTable1.xlsx`, `README.md` |
| `DRINKING_WATER_MAGS` | `10.5061/dryad.qnk98sfhr` | 3 | 1,392,685,199 | `MAGs.zip`, `NamingConventions_Assemblies_MAGs.xlsx`, `README.txt` |
| `DUNG_BEETLE_MAGS` | `10.5061/dryad.4qrfj6qn8` | 52 | 97,052,760 | `Bacterial_Taxa.zip`, `Fungal_Taxa.zip` (eukaryote genomes by its name: card C-60), `21` per-taxon `.fa` and `.gff`, `summary_statistics.csv`, `README.md` |

By their names the five MAG sets are prokaryote genomes (a later stage like `DRYPRO1`, with its code screen and r232
status table) and `METAHIPMER_98TB` unbinned contigs (the DEC-71 (1) precedent: one-contig genomes, `>= 5 kb`,
`gv-meta`; its virus and plasmid label files could route contigs by kind). Their archives' member lists were not read
(only `tower`'s directory listings); the staging card for them reads them first.

## 9. Pod compute

All in `/stor/home/if2453/bio-box/images/bio-box-test_faec1f4.sif`, detached `systemd-run --user` units at
`nice -n 19`, `MemoryMax` scoped, `STOP` checked before each: `c104-peek` (the member census, one thread, about
`1` min), `c104-dryphg1` (15:40:18 to 16:07:20, `27` min wall; one busy Python thread while writing the FASTA, the
DuckDB join at up to `4` threads for about `3` min at the end; about `30` CPU-min, *estimate* from `systemctl status`
at `52` s wall showing `51.6` CPU-s), `c104-dryphg1-post` (assembly, `s2_check_inputs.py` `43.1` CPU-s, split,
split check `49.0` CPU-s; 16:07 to 16:14, one thread), `c104-drypro1` (16:07:47 to 16:15:42, `CPUQuota=300%`;
`6.3` CPU-min at `6` min wall, *measured* `systemctl status`, about `8` CPU-min in all, *estimate*),
`c104-drypro1-post` (16:15 to 16:17, one thread). At most `4` threads at once; no process near `300` CPU-minutes. Disk:
`1.56` GB in `/tmp/if2453/s2/inputs/DRYPHG1/`, `1.75` GB in `/tmp/if2453/c104/DRYPHG1.split/`, `0.13` and `0.15` GB for
`DRYPRO1` (*measured*, `du -sb`); the downloads, `1.53` GB on `/stor` and about `0.29` GB in `/tmp/if2453/c104/dl/`,
and the staged copies on `/stor` (the two large objects and `DRYPHG1`'s `records.tsv`), `1.58` GB (*derived*: sums of
the file sizes above).
