# Extremophile and archaeal cohorts for `r26.12.2`: `ARC2`, `GHM1`, and `SEGC1A` + `SEGC1B` (card C-88, DEC-80, DEC-88)

- **Date and hosts:** 2026-11-27 to 2026-11-28 CST, `wilkcomp02` (the pod) and `tower` (NAS source read, then mirror). Every number carries an explicit provenance label (`AGENTS.md` §6): *measured* (host, date, command/report), *derived* (formula and inputs), *estimate*, or *published*.
- **Script, tests, and templates:** `scripts/stress/build_stage_pod/c88_segc1_ghm1_arc2_inputs.py`; `tests/r1/test_c88_segc1_ghm1_arc2_inputs.py`; `scripts/stress/build_stage_pod/stages/templates/ARC2.conf`, `GHM1.conf`, `SEGC1A.conf`, and `SEGC1B.conf`.
- **Read only:** relayed `tower` incoming archives (§1), card C-74's index `/tmp/if2453/c74/index/`, card C-75's GlobDB r226 archaeal reference set (`/stor/scratch/Wilke/if2453/bio-box-staging/GRARE/globdb_r226_archaea.fna.gz` and `/tmp/if2453/c75/meta/archaea/archaea_list.tsv`), the 13 root stages `S1..SPX1` in `/tmp/if2453/r10/root/l0seq/contig_index`, the 19 `r26.11.4` stages `V2..GART2` in `/tmp/if2453/s2/inputs/`, and the 24 `r26.12.1` stages `GRARE1..GBRMGD` in `a29_r26_11_5_chain.STAGING_DIRS` (`56` prior stages total = `13 + 19 + 24`, *derived*; `29,150,919` owned contigs in `/tmp/if2453/c88/logs/owners_56.json`, *measured*, `wilkcomp02`, 2026-11-27). Nothing was written to `/tmp/if2453/r10/root`, `/tmp/if2453/s2/inputs/`, or `/stor/work`; nothing on `/stor` or `tower` was deleted or overwritten (`AGENTS.md` §7.5).
- **Written:** raw archives `>= 64 MiB` (`67,108,864` B) and staged BGZF FASTAs / `records.tsv` `>= 64 MiB` under `/stor/scratch/Wilke/if2453/bio-box-staging/{ARC2,GHM1,SEGC1,SEGC1A,SEGC1B}/` (`AGENTS.md` §7.3); smaller raw files (`< 64 MiB`) under `/tmp/if2453/c88/dl/{ARC2,GHM1}/`; staged metadata (`genomes.json`, `objects.json`, `objects_staging.json`, `r232_status.tsv`, `genetic_codes.tsv`, `repeated_records.tsv`, `shared_records.tsv`, `later_records.tsv`, `left_out.tsv`, `skipped_records.tsv`, small FASTAs `< 64 MiB`, and `SEGC_left_for_later.tsv.gz`) under `/tmp/if2453/c88/meta/{ARC2,GHM1,SEGC1A,SEGC1B}/`; logs and ANI reports under `/tmp/if2453/c88/logs/`; mirrored gently (`--streams 1`) to `tower:/mnt/user/research-bulk/bio-box/sources/{ARC2,GHM1,SEGC1A,SEGC1B}/`.

---

## 1. Incoming archives on `tower`, relay to `wilkcomp02`, and member census

All incoming relays ran sequentially (`--streams 1`, `--dry-run` first, after checking `pgrep -af 'relay_to_pod|relay_to_tower'` and `uptime` on `tower`, `DEC-88 (1)`) via `scripts/orchestrator/relay_to_pod.sh`, using each `tower` directory's `SHA256SUMS` (*measured*, `tower` and `wilkcomp02`, 2026-11-27):

| Cohort | Source directory on `tower` | Relayed file(s) | Bytes (*measured*) | Pod destination | sha256 (*measured*) | Skipped on `tower` (not relayed) & reason |
|---|---|---|---:|---|---|---|
| `ARC2` | `sources_incoming/ARC1` | `fna.zip` | 13,035,961,232 | `/stor/scratch/Wilke/if2453/bio-box-staging/ARC2/dl/` | `a6d1816ab8fa3c9c4264b6a0bc8772721a8dbc10dbdd334cb0765545f95fc8f5` | `faa.zip` (`7,507,510,554` B, *measured*): predicted proteins, not nucleotide contigs |
| `ARC2` | `sources_incoming/ARC1` | `ArchaeaHQv2-Supp_tables.xlsx`, `Archaea_HQ-16S.fasta` | 21,981,182 (`14,193,971 + 7,787,211`, *derived*) | `/tmp/if2453/c88/dl/ARC2/ARC1/` | `46166d2ef0aff3e547e1f2cc715bd01d6a2a70284f4bfb4c0b0f98e07a476698`, `5a86906dc92f82b3883f3b67001466a648a0eae290574e52ca2cdb2f1ae74c81` | none (`Archaea_HQ-16S.fasta` recorded in `left_out.tsv`: single-gene 16S rRNA sub-slices) |
| `ARC2` | `sources_incoming/batch5_proks/ASG2` | 20 `.fna` files (`19` Atabeyarchaeota iMGEs + `Ata-2_virus_2829_Opia.fna`), `Annotations.txt`, `geNomad-output.zip` | 2,713,816 (*derived* sum of 22 files) | `/tmp/if2453/c88/dl/ARC2/ASG2/` | 22 lines matching `tower` `SHA256SUMS` (e.g. `Ata-2_virus_2829_Opia.fna` `94a26caddc7529236935c1b7188bbfc45c94e04beedac910554739f6ac6fb67f`) | `phylogenome_files.rar` (`115,049,259` B, `434` marker MSAs/trees, *measured* via `7z l` on `tower`): alignments/trees, not genome contigs |
| `ARC2` | `sources_incoming/AVGD` | `Archaeal-viruses.fasta`, `Archaeal_genomes.zip`, `detecting_archaeal-viruses.sh` | 11,481,028 (*derived* sum of 3 files) | `/tmp/if2453/c88/dl/ARC2/AVGD/` | `32ffb91cfca7bd452c1c57a9f1cd1d7a4dd863a17e7df69e138001904812725a`, `46ae3139d40f34a591c042edddd6c4879e4a1aedc917efa95f7f716ddc2ad88c`, `2b6738129c8e30f94de5a21c8318a5964a3d9615f06878784794691b6c824af0` | none (`detecting_archaeal-viruses.sh` recorded in `left_out.tsv`) |
| `ARC2` | `sources_incoming/batch5_phages/METHANOGEN_V` | `animal_gut_MAGs.zip`, `viruses_of_methanoges_v1.2.fna`, `plasmids_of_methanogens_v1.1.fna`, `CRISPRdb_methanogens.fa` | 53,267,650 (*derived* sum of 4 files) | `/tmp/if2453/c88/dl/ARC2/METHANOGEN_V/` | `4362eabe001f91d7be08a51bfe71df1539e6eaabb4b0a8eed3065fad27893ab1`, `636fb7a2c2dd9b8a7d951a3845bb773e5a0b026acf170da6b3fc23c295805acb`, `312cfeb1c50f6a41cde03a2830b0de9c5d3ec158eba1cbddf40a5e43a9397a63`, `851903d8433ab2d04e81d882636f60db742ae8c0128087067c420dcb648df6e7` | none (`CRISPRdb_methanogens.fa` recorded in `left_out.tsv`: short CRISPR spacers) |
| `GHM1` | `sources_incoming/GHM1_VHM1` | `ALL-MAGs.tar.gz` | 13,603,865,182 | `/stor/scratch/Wilke/if2453/bio-box-staging/GHM1/dl/` | `73c8f7b841fdea72f1976df52bc76e04b8af36e2f4cd28c33350dd75fb0de296` | none (note: `GHM1_VHM1` holds `ALL-MAGs.tar.gz`, `ALL-MAG-summary.xlsx`, and `README.txt` only — `0` VHM viral FASTAs were released in the deposit, matching `sources.yaml` `R-11`) |
| `GHM1` | `sources_incoming/GHM1_VHM1` | `ALL-MAG-summary.xlsx`, `README.txt` | 2,005,409 (`2,004,673 + 736`, *derived*) | `/tmp/if2453/c88/dl/GHM1/GHM1_VHM1/` | `ccc02bca8f1a45d68e4af2d8577904ae1d59effc017c3c51b26cb067e95ec3c2`, `b7219415e54a76fa3f8dafd2bdefdd2f87631ac0be5d325d2ffb5e808a407ea8` | none |
| `GHM1` | `sources_incoming/batch6_extremes/WUS_HS1` | `Data_06_-_MAGs.tar` | 672,670,720 | `/stor/scratch/Wilke/if2453/bio-box-staging/GHM1/dl/` | `729cdab645fba716c652048210e99451e4f8f78d9e973e88de5eddd9211b0864` | none |
| `GHM1` | `sources_incoming/batch6_extremes/WUS_HS1` | `Data_01_-_Sample_metadata.tsv`, `Data_07_-_MAG_metadata.tsv`, `Data_09_-_SGB_members.tsv` | 485,876 (*derived* sum of 3 files) | `/tmp/if2453/c88/dl/GHM1/WUS_HS1/` | `8dc11ab08a4c53e800038f3ab87958b085267417aa7ced06ce0b78a9985f1c37`, `fd667ac8afe505a894dfe0e621b64c63f44cb7e6a40ce695f86f54196d60825f`, `a63144bed03b89ec8a2485bfacc66236fff96d8d3f9be404d4182f74f96c7b64` | none |
| `SEGC1` | `sources_incoming/SEGC1` | `01.MAG.tar.xz` | 36,358,612,512 | `/stor/scratch/Wilke/if2453/bio-box-staging/SEGC1/dl/` | `bfebdd5c749ac2bda97e0ea490b4e3bf6ef7f8a7f7c207dfdfc44fd110bd81f3` | `02.BGC_final.tar.xz` (`970,947,092` B, `162,855` `.gbk` files, *measured* via `tar -tJf` on `tower`): antiSMASH biosynthetic gene cluster sub-slices already inside the parent `01.MAG.tar.xz` contigs |

### Streaming archive census (`c88_segc1_ghm1_arc2_inputs.py census`, *measured*, `wilkcomp02`, 2026-11-27..28)

- **`ARC1/fna.zip`** (`/tmp/if2453/c88/logs/arc2_arc1_census.json`): `25,584` `dna` members (`compression: none`), `3,696,848` records, `42,260,924,826` bp (`0` non-IUPAC bytes, `0` empty records).
- **`ASG2` directory**: `19` Atabeyarchaeota integrative MGE `.fna` files (`prokaryote`, `contig`, `254,391` bp) + `1` archaeal virus `Ata-2_virus_2829_Opia.fna` (`virus`, `vOTU`) + `2` non-genome tool/table files (`Annotations.txt`, `geNomad-output.zip`, recorded in `left_out.tsv`).
- **`AVGD`** (`/tmp/if2453/c88/logs/arc2_avgd_*_census.json`): `Archaeal_genomes.zip` holds `19` `dna` host assemblies (`364` records, `31,437,058` bp); `Archaeal-viruses.fasta` holds `1` `dna` file (`31` viral records, `1,539,472` bp); `detecting_archaeal-viruses.sh` (`left_out.tsv`).
- **`METHANOGEN_V`** (`/tmp/if2453/c88/logs/arc2_meth_*_census.json`): `animal_gut_MAGs.zip` holds `19` `dna` MAGs (`1,546` records, `31,548,658` bp) and `5` macOS AppleDouble `._*` forks (`binary`, `left_out.tsv`); `viruses_of_methanoges_v1.2.fna` holds `282` viral records (`11,276,785` bp); `plasmids_of_methanogens_v1.1.fna` holds `205` plasmid records (`2,851,610` bp); `CRISPRdb_methanogens.fa` holds short CRISPR spacers (`left_out.tsv`).
- **`GHM1_VHM1/ALL-MAGs.tar.gz`** (`/tmp/if2453/c88/logs/ghm1_mags_census.json`): `17,800` `dna` MAGs (`compression: none`), `5,198,302` records, `44,136,358,490` bp. All `17,800` MAG stems match `ALL-MAG-summary.xlsx` (`19,195` summary rows; `7,885` `ANI0.95` OTU representatives marked with leading `*`, *measured*). Note on card text: `TASKS.md` cited the study's total figures (`12,188` MAGs + `57,550` vOTUs); the released `GHM1_VHM1` archive holds `17,800` thermophilic prokaryotic MAGs and `0` viral sequences (`sources.yaml` `R-11` already documented this).
- **`WUS_HS1/Data_06_-_MAGs.tar`** (`/tmp/if2453/c88/logs/ghm1_wus_census.json`): `780` gzip-compressed `dna` MAGs (`110,629` records, `2,165,549,720` bp) + `780` macOS AppleDouble `._*` resource forks (`binary`, `0` bp, recorded in `left_out.tsv`).
- **`SEGC1/01.MAG.tar.xz`** (`/tmp/if2453/c88/logs/segc1_census.json`, unit `c88-segc1-census.service`, `VmHWM` `444,228` kB = `433.8 MiB`, *measured*): `54,661` `dna` MAGs (`compression: none`, matching the card's `54,661` to the genome), `19,835,738` records, `140,997,683,150` bp (`141.00 Gbp`, *derived*), of which `137,240,239,857` bp (`137.24 Gbp`, *measured* in `segc1_plan_preview.json`) are net new after all `56` prior stages + `ARC2` + `GHM1`.

---

## 2. Cohort staging summaries (`ARC2`, `GHM1`, `SEGC1A`, `SEGC1B`)

Per `DEC-80` and `STAGING_WORKER_RULES.md`, no genome is excluded on `GTDB R232` or `GlobDB r232` membership (`r232_status.tsv` records membership via `/tmp/if2453/c74/index/`), genetic codes (`11`, `4`, `25`) are screened per prokaryotic genome with transitive connected-component Union-Find unification across shared contigs (`DEC-27`), and `skani` (`>= 96%` ANI over `>= 50%` aligned fraction of the larger genome, `--threads 4`) is recorded without cutting. Because `SEGC1`'s `137.24 Gbp` net new exceeds two `<= 40 Gbp` stages, `plan_segc1_split` deterministically stages `SEGC1A` and `SEGC1B` at `<= 38 Gbp` (`38,000,000,000` bp) net new each (ordered by `(r232_priority, genome_uid, genome_id)`) and writes the remaining `24,406` MAGs (`63,283,762,671` total bp, `61,243,986,477` marginal net-new bp) to `SEGC_left_for_later.tsv.gz` (`1,004,833` B, sha256 `a6c6ea4752637924bb55c6ea6ab23e68b3d595a39e5e0007b0b0322faf821923`) so `0` of `54,661` MAGs are lost (`DEC-59`).

| Metric (*measured*, `arc2_stage.json`, `ghm1_stage.json`, `segc1_stage.json`) | `ARC2` | `GHM1` | `SEGC1A` | `SEGC1B` |
|---|---:|---:|---:|---:|
| Genomes read | 26,130 | 18,580 | 15,026 | 15,229 |
| Exact internal `DEC-27` repeated genomes (`repeated_records.tsv`) | 114 | 22 | 2 | 4 |
| **Distinct genomes staged (`genomes.json`)** | **26,016** | **18,558** | **15,024** | **15,225** |
| Realm breakdown (`genomes_read`) | `prokaryote` 25,641; `virus` 293; `plasmid` 196 (`30` viral/plasmid records sharing `contig_uid` with prokaryote genomes skipped in `skipped_records.tsv`) | `prokaryote` 18,580 | `prokaryote` 15,026 | `prokaryote` 15,229 |
| Assembly quality (`genomes_read`) | `mag_hq` 10,573; `mag_mq` 15,049; `contig` 19; `vOTU` 293; `plasmid` 196 | `mag_hq` 9,688; `mag_mq` 8,892 | `mag_mq` 15,026 | `mag_mq` 15,229 |
| Prokaryote genetic codes (`code_conflicts` unified) | `11`: 25,641 (`0` conflicts) | `11`: 18,557; `25`: 23 (`2` conflicts) | `11`: 14,997; `4`: 29 (`5` conflicts) | `11`: 15,205; `4`: 24 (`0` conflicts) |
| Total FASTA records / total bp | 3,699,266 / 42,338,406,491 | 5,308,931 / 46,301,908,210 | 5,449,955 / 38,698,539,269 | 5,476,552 / 39,015,381,210 |
| Distinct contigs / distinct bp | 3,649,583 / 41,814,730,503 | 5,086,575 / 44,554,643,255 | 5,404,123 / 38,389,239,147 | 5,429,141 / 38,695,922,714 |
| Held by `56` prior stages `S1..GBRMGD` (contigs / bp) | 403,400 / 5,138,121,630 | 15,243 / 165,234,026 | 1,826 / 18,421,390 | 1,877 / 14,302,078 |
| **Net new after `S1..GBRMGD` (contigs / bp)** | **3,246,183 / 36,676,608,873 (`36.677 Gbp`)** | **5,071,332 / 44,389,409,229 (`44.389 Gbp`)** | **5,402,297 / 38,370,817,757 (`38.371 Gbp`)** | **5,427,264 / 38,681,620,636 (`38.682 Gbp`)** |
| Held by earlier C-88 stages (`later_records.tsv`, contigs / bp) | 0 / 0 | `ARC2`: 13,998 / 276,020,929 | `ARC2`: 978 / 14,179,680; `GHM1`: 41,062 / 356,665,205 | `ARC2`: 1,734 / 24,106,514; `GHM1`: 46,867 / 425,609,541; `SEGC1A`: 29,900 / 235,624,073 |
| **Marginal net new in C-88 order (contigs / bp)** | **3,246,183 / 36,676,608,873 (`36.677 Gbp`)** | **5,057,334 / 44,113,388,300 (`44.113 Gbp`)** | **5,360,257 / 37,999,972,872 (`38.000 Gbp`)** | **5,348,763 / 37,996,280,508 (`37.996 Gbp`)** |
| `r232_status.tsv` counts | `in_gtdb_and_globdb_r232` 8,319 (`14.612 Gbp`); `in_gtdb_r232` 9,009 (`14.066 Gbp`); `in_globdb_r232` 4 (`10.2 Mbp`); `not_in_r232` 8,253 (`13.575 Gbp`); `not_visible` 545 (`75.9 Mbp`) | `not_in_r232` 780 (`2,165,549,720` bp, all `780` `WUS_HS1` GenBank MAGs); `not_visible` 17,800 (`44,136,358,490` bp, `GHM` SRA/bin IDs) | `not_visible` 15,026 (`38,698,539,269` bp, `SEMGC_MAG_*` IDs) | `not_visible` 15,229 (`39,015,381,210` bp, `SEMGC_MAG_*` IDs) |
| Non-genome members recorded in `left_out.tsv` | 13 (`5` AppleDouble forks, `3` tool/annotation files, `2` scripts, `1` table, `1` 16S FASTA, `1` CRISPR spacer FASTA) | 780 (`780` AppleDouble `._*` forks in `Data_06_-_MAGs.tar`) | 0 | 0 |
| `s2_check_inputs.py` (with full byte pass) | `exit 0`, `problems: []` | `exit 0`, `problems: []` | `exit 0`, `problems: []` | `exit 0`, `problems: []` |

Across all four C-88 stages combined, net-new genomic span after `S1..GBRMGD` (`56` stages) and internal cross-cohort deduplication is **`156,786,250,553` bp (`156.786 Gbp`, *derived*: `36,676,608,873 + 44,113,388,300 + 37,999,972,872 + 37,996,280,508`)** across **`74,823` distinct staged genomes** (*derived*: `26,016 + 18,558 + 15,024 + 15,225`), with an additional **`61,243,986,477` marginal net-new bp (`61.244 Gbp`)** across `24,406` MAGs indexed in `SEGC_left_for_later.tsv.gz`.

### Exact `contig_uid` ownership breakdown (`EXPECT=held_by`, *measured*, `wilkcomp02`, 2026-11-27..28)

- **`ARC2`** (`403,400` contigs, `5,138,121,630` bp across `35` stages): `DPN1` `92545` (`1,201,677,685` bp), `ECE1` `1780`, `G1` `229425` (`1,976,725,505` bp), `GART1` `1`, `GART2` `408`, `GRARE1` `29367` (`202,443,865` bp), `GRARE2` `9`, `H1` `2`, `LR1` `799`, `MGE1` `4`, `MIR2` `1`, `MV1` `92`, `MV2` `19`, `MVEUKV` `2`, `NX1` `1400`, `P1` `20`, `P2` `191`, `P3` `219`, `P4` `138`, `P5` `229`, `P6` `126`, `PL1` `13`, `PL2` `6`, `PL3` `144`, `RMD1` `4100`, `S1` `8`, `SAG1` `919`, `SAG2` `83`, `SAT1` `1`, `SPX1` `142`, `SYM1` `4`, `V1` `11`, `V2` `34`, `V3` `1`, `WET1` `41157` (`272,080,939` bp).
- **`GHM1`** (`15,243` contigs, `165,234,026` bp across `11` stages): `DPN1` `24`, `G1` `862`, `GART1` `4859`, `GART2` `786`, `GRARE1` `2163`, `GRARE2` `1073`, `GRARE3` `754`, `MGE1` `2`, `PL3` `1`, `SPX1` `4715`, `V3` `4`.
- **`SEGC1A`** (`1,826` contigs, `18,421,390` bp across `10` stages): `DPN1` `54`, `G1` `81`, `GART1` `530`, `GART2` `194`, `GRARE1` `180`, `GRARE2` `88`, `GRARE3` `354`, `PL3` `2`, `SPX1` `324`, `V3` `19`.
- **`SEGC1B`** (`1,877` contigs, `14,302,078` bp across `11` stages): `DPN1` `43`, `G1` `68`, `GART1` `524`, `GART2` `173`, `GRARE1` `341`, `GRARE2` `115`, `GRARE3` `414`, `MGE1` `1`, `PL3` `1`, `SPX1` `183`, `V3` `14`.

---

## 3. `skani` `>= 96%` ANI / `>= 50%` AF against `r26.12.1` prokaryote stages & `r226` archaea (recorded, none cut)

`c88_segc1_ghm1_arc2_inputs.py ani` (`--threads 4`, streaming `<= 2.5 GB` `.fna` sketch batches with immediate `.fna` cleanup so `/tmp` stayed `>= 280 GiB` free throughout, *measured*, `/tmp/if2453/c88/logs/{arc2,ghm1,segc1a,segc1b}_ani.json`):

| Reference group | Ref genomes (*measured*) | `ARC2` meet (best) | `GHM1` meet (best) | `SEGC1A` meet (best) | `SEGC1B` meet (best) |
|---|---:|---:|---:|---:|---:|
| `GRARE1` | 4,779 | 770 (502) | 754 (725) | 206 (198) | 243 (229) |
| `GRARE2` | 3,806 | 2 (2) | 346 (346) | 120 (120) | 140 (140) |
| `GRARE3` | 3,638 | 0 (0) | 359 (359) | 186 (186) | 187 (186) |
| `DPN1` (`category=dpann`) | 1,840 | 2,599 (2,082) | 69 (63) | 261 (183) | 268 (192) |
| `NX1` (`kind=prokaryote`) | 893 | 13 (6) | 42 (36) | 7 (7) | 12 (12) |
| `WET1` | 4,164 | 410 (317) | 13 (13) | 23 (20) | 23 (20) |
| `RMD1` | 13,549 | 156 (130) | 51 (39) | 28 (22) | 39 (35) |
| `GBRMGD` | 5,283 | 547 (297) | 1 (1) | 8 (7) | 5 (5) |
| `r226_archaea` (`C-75`) | 14,839 | 20,181 (17,214) | 2,270 (1,985) | 1,386 (1,146) | 1,448 (1,200) |
| **Any (`>= 96%` ANI, `>= 50%` AF)** | — | **20,550 / 25,513 (`80.5%`, *derived*)** | **3,567 / 18,552 (`19.2%`, *derived*)** | **1,889 / 15,022 (`12.6%`, *derived*)** | **2,019 / 15,218 (`13.3%`, *derived*)** |
| **Novel `< 96%` ANI prokaryote queries** | — | **4,963 (`19.5%`, *derived*, + `293` viruses + `196` plasmids)** | **14,985 (`80.8%`, *derived*)** | **13,133 (`87.4%`, *derived*)** | **13,199 (`86.7%`, *derived*)** |

---

## 4. Staged files, SHA-256 digests (`SUM=`), and `tower` mirrors

Every file written under `/stor/scratch/Wilke/if2453/bio-box-staging/` exceeds `64 MiB` (`67,108,864` B; smallest staged `/stor` file is `ARC2/records.tsv` at `426,211,040` B, *measured*). Every stage was mirrored sequentially (`--streams 1`, `--dry-run` first) via `scripts/orchestrator/relay_to_tower.sh` with `0` failures (*measured*, `tower`, 2026-11-27..28):

### 4.1 `ARC2` (`tower:/mnt/user/research-bulk/bio-box/sources/ARC2/SHA256SUMS`, `15` verified lines)

| File | Pod directory | Bytes (*measured*) | sha256 (*measured*) |
|---|---|---:|---|
| `arc2_arc1.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/ARC2/` | 13,299,706,204 | `2a98d68fed51e9e48654bc48bed67df0c3f14a2ce7decc02fc81f3842d3b3483` |
| `records.tsv` | `/stor/scratch/Wilke/if2453/bio-box-staging/ARC2/` | 426,211,040 | `198ff9e1adda422ad4da316d77f8216c4e232471e5592789796ba5776cab4477` |
| `arc2_asg2.fna.gz` | `/tmp/if2453/c88/meta/ARC2/` | 90,723 | `7b857cb2c43b33887036afe78ad65cbc0b193aa951a7d0b8555f837218154ff7` |
| `arc2_avgd.fna.gz` | `/tmp/if2453/c88/meta/ARC2/` | 9,997,987 | `411dc9b6322fbb23ba744051837720d6822d09881235045e0a1802009e0fce9d` |
| `arc2_methanogen_v.fna.gz` | `/tmp/if2453/c88/meta/ARC2/` | 13,635,783 | `9f8339dbb8c2016b997f983cc087dac8ab0a3364465e67f768e304d78861d4ad` |
| `genomes.json` | `/tmp/if2453/c88/meta/ARC2/` | 135,388,063 | `801b7b0315156c69c1aeabe5186952c2deb0ce812a4d56e9a00beac3e1e29a7d` |
| `objects.json` | `/tmp/if2453/c88/meta/ARC2/` | 1,678 | `34b51ac60a9ffc49aea32563300cf5792b22c2d058cde0710201feebf1795cec` |
| `objects_staging.json` | `/tmp/if2453/c88/meta/ARC2/` | 1,696 | `55aba6867ee6bd3e5d64b76147f129339d9748b6fa14983e06c43a8f7f733e53` |
| `genetic_codes.tsv` | `/tmp/if2453/c88/meta/ARC2/` | 7,101,212 | `ae8636a82f48ba39f6bd1d73105e31d43e88abeb0455df257897a3fe9193b6af` |
| `r232_status.tsv` | `/tmp/if2453/c88/meta/ARC2/` | 8,362,390 | `b71185e616576a846c45903cab99166c5704d68512d160eec2025828c1b7128a` |
| `repeated_records.tsv` | `/tmp/if2453/c88/meta/ARC2/` | 13,679 | `ba32fcff45930c0134a49c98a3db22ec29fb6e9cf5aa99e712b2b6f38d5887ab` |
| `shared_records.tsv` | `/tmp/if2453/c88/meta/ARC2/` | 38,401,434 | `1da09fc0f549034f862a8e29988bd25eb8d155de66c6fe904e83a8cc855fb97a` |
| `later_records.tsv` | `/tmp/if2453/c88/meta/ARC2/` | 55 | `ba2f1dbd71ed4260b0ec24d03d968ba0c6251afbeeb9efb134735ed1064d05f4` |
| `left_out.tsv` | `/tmp/if2453/c88/meta/ARC2/` | 1,395 | `43c92ffbec28b94f553687193c90928b0f25179511b2afccbf64ef36001a3451` |
| `skipped_records.tsv` | `/tmp/if2453/c88/meta/ARC2/` | 3,359 | `af9ff4a23263233ed82f1655a9008ab6308a2fde46098fc0c9ca6ff471f61190` |

### 4.2 `GHM1` (`tower:/mnt/user/research-bulk/bio-box/sources/GHM1/SHA256SUMS`, `13` verified lines)

| File | Pod directory | Bytes (*measured*) | sha256 (*measured*) |
|---|---|---:|---|
| `ghm1_mags.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/GHM1/` | 13,666,905,876 | `fef9a596636d3939759a43c6dc39906973406d4546223cfdd729136852aa73ac` |
| `ghm1_wus_hs1.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/GHM1/` | 673,000,844 | `3c7f9933a134205002a8400ebcb1cb6f484b10f25df99934929f512bb9dfb4b8` |
| `records.tsv` | `/stor/scratch/Wilke/if2453/bio-box-staging/GHM1/` | 489,013,641 | `121614b0401e3dca297962779997dac99c147e3ceb9e30a871df4af15504a4d5` |
| `genomes.json` | `/tmp/if2453/c88/meta/GHM1/` | 193,029,534 | `a66c05c4bfc55d0bf244eeb746459fd62a03c19fd7bdce4400e64e1c663e7c8a` |
| `objects.json` | `/tmp/if2453/c88/meta/GHM1/` | 850 | `ec998ba82b10b29ad641faa5715867b487a954f86dd7d45b87f8e058d4010130` |
| `objects_staging.json` | `/tmp/if2453/c88/meta/GHM1/` | 892 | `129e8a272ba63f950f3e54c330bac5f7d1c8f778ffabb991d8f8b2818b1fd319` |
| `genetic_codes.tsv` | `/tmp/if2453/c88/meta/GHM1/` | 3,591,297 | `9970adc0c04d50204fe1e2b51115739ce84b1cd6abaf769ff6261e4a2934a89f` |
| `r232_status.tsv` | `/tmp/if2453/c88/meta/GHM1/` | 3,496,616 | `acacf9b889d85ea07ea9c552884ec47056ffccf5bc487f2fc68593b62b4f97a2` |
| `repeated_records.tsv` | `/tmp/if2453/c88/meta/GHM1/` | 1,678 | `29378806208e6758112dd759238663b39acbadeef657f88d7f9062c9dd4cd415` |
| `shared_records.tsv` | `/tmp/if2453/c88/meta/GHM1/` | 1,127,452 | `b8a4c054d7361e1d3dfe904f2d7d07471de48b631cd7eeb13c3a67b6b60130fb` |
| `later_records.tsv` | `/tmp/if2453/c88/meta/GHM1/` | 1,042,902 | `e877983bdc5a935111b0da6eb147b822fcfca63d8824a10fd64953cb1b326933` |
| `left_out.tsv` | `/tmp/if2453/c88/meta/GHM1/` | 77,356 | `27f13c17ffce5dedc3ef7d678f613ab86255eb5feb5215be01ca454223cd0b66` |
| `skipped_records.tsv` | `/tmp/if2453/c88/meta/GHM1/` | 43 | `ba8c2491da0b392fcb7e8b6ff402125e60614c9b9d52cad0c61bd4c1d7f14490` |

### 4.3 `SEGC1A` (`tower:/mnt/user/research-bulk/bio-box/sources/SEGC1A/SHA256SUMS`, `13` verified lines)

| File | Pod directory | Bytes (*measured*) | sha256 (*measured*) |
|---|---|---:|---|
| `segc1a_mags.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/SEGC1A/` | 11,992,883,315 | `caba5978039b6af50ae2ae9f0cb10876b15a708bd251c899436d10085f46787e` |
| `records.tsv` | `/stor/scratch/Wilke/if2453/bio-box-staging/SEGC1A/` | 505,166,213 | `3e6945b43dee17827529c079e7537d12769bfeb2972fae220000d5c3c60b85fe` |
| `genomes.json` | `/tmp/if2453/c88/meta/SEGC1A/` | 197,793,643 | `30a5f1580e4a2b4c97819cd70438c5233fdb06d41cb1605e5962f7fb79458026` |
| `objects.json` | `/tmp/if2453/c88/meta/SEGC1A/` | 408 | `2dced1bd4dab0ea6080397042bd5d9720217004fee78dbf6b44672f04a437e58` |
| `objects_staging.json` | `/tmp/if2453/c88/meta/SEGC1A/` | 429 | `535a917a83f3a0f7554eac085444fedc0ca35bcc61fe43ad232459393e0f0320` |
| `SEGC_left_for_later.tsv.gz` | `/tmp/if2453/c88/meta/` and `/tmp/if2453/c88/meta/SEGC1A/` | 1,004,833 | `a6c6ea4752637924bb55c6ea6ab23e68b3d595a39e5e0007b0b0322faf821923` |
| `genetic_codes.tsv` | `/tmp/if2453/c88/meta/SEGC1A/` | 1,352,878 | `779f08e892f3bf9e4e7fc9f4f3902b5b087ee90a1ff26dd2d5089bc75bf5dbfe` |
| `r232_status.tsv` | `/tmp/if2453/c88/meta/SEGC1A/` | 1,108,695 | `3e9df47df170e0180fcab0bc57f73399445abacd295b4a84690d4c5ea756b757` |
| `repeated_records.tsv` | `/tmp/if2453/c88/meta/SEGC1A/` | 184 | `45fc5e3b8f43dfc6192d6b5b55627ddb8dcefc27fc561083002f6b4688cc92ba` |
| `shared_records.tsv` | `/tmp/if2453/c88/meta/SEGC1A/` | 140,545 | `2d76ed30da79ff3bdf3ab15c187918746df4977a6a003b2c1753907700952187` |
| `later_records.tsv` | `/tmp/if2453/c88/meta/SEGC1A/` | 3,048,388 | `4109353c28876d74e6229aacd311d4580fe3951e267cb4b036cd5eee45547db9` |
| `left_out.tsv` | `/tmp/if2453/c88/meta/SEGC1A/` | 33 | `4ad9c0ef6fa328dd54a1a79b7720ec0e031daaa22c48567e1490df6d84a07efc` |
| `skipped_records.tsv` | `/tmp/if2453/c88/meta/SEGC1A/` | 43 | `ba8c2491da0b392fcb7e8b6ff402125e60614c9b9d52cad0c61bd4c1d7f14490` |

### 4.4 `SEGC1B` (`tower:/mnt/user/research-bulk/bio-box/sources/SEGC1B/SHA256SUMS`, `12` verified lines)

| File | Pod directory | Bytes (*measured*) | sha256 (*measured*) |
|---|---|---:|---|
| `segc1b_mags.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/SEGC1B/` | 12,089,203,351 | `1ec9a0c92a6bbbc0e8cd8e8ab66ed22494b4a3f6298292799c9d0bc68e3c3e03` |
| `records.tsv` | `/stor/scratch/Wilke/if2453/bio-box-staging/SEGC1B/` | 507,637,562 | `502a883a4756fdde40eb3bfbdd63b6227cbed81208d4012972248a80d3014219` |
| `genomes.json` | `/tmp/if2453/c88/meta/SEGC1B/` | 198,774,087 | `1a838e9c0b042febaa132b765853d30206163ee2f1c8dbe8dd302eb52a0abce9` |
| `objects.json` | `/tmp/if2453/c88/meta/SEGC1B/` | 408 | `cfb873ccf32e9c69b897613988ccbc9da42a3c7901d9b78e5d6d6e6a7b1d8887` |
| `objects_staging.json` | `/tmp/if2453/c88/meta/SEGC1B/` | 429 | `4d74962f68c461e6e11784d393e9a4bd9f3e069d61c9ba09b41feabfa90963ac` |
| `genetic_codes.tsv` | `/tmp/if2453/c88/meta/SEGC1B/` | 1,371,450 | `2e6e96389865d02656f3a77135d9b5ae66033d347ca09708fef20936f39293a3` |
| `r232_status.tsv` | `/tmp/if2453/c88/meta/SEGC1B/` | 1,123,729 | `9e1592ff641d193c1fd38849283ed1ec19e2105eb317dd55507122efb25f9543` |
| `repeated_records.tsv` | `/tmp/if2453/c88/meta/SEGC1B/` | 327 | `d9c7ba9e81f71fc688eb5c2bea5af53d02807bd5b4ddf3ba86e7687b67c89afe` |
| `shared_records.tsv` | `/tmp/if2453/c88/meta/SEGC1B/` | 138,891 | `6f608a40957559d2ed757cdc5e0d6d2eaedf2887285b0321229854c62ccc90fc` |
| `later_records.tsv` | `/tmp/if2453/c88/meta/SEGC1B/` | 8,255,948 | `1ad85f570b0ddfcaafc832c2193020b8bc0c399d6ba144d2bf305fe0181b4262` |
| `left_out.tsv` | `/tmp/if2453/c88/meta/SEGC1B/` | 33 | `4ad9c0ef6fa328dd54a1a79b7720ec0e031daaa22c48567e1490df6d84a07efc` |
| `skipped_records.tsv` | `/tmp/if2453/c88/meta/SEGC1B/` | 43 | `ba8c2491da0b392fcb7e8b6ff402125e60614c9b9d52cad0c61bd4c1d7f14490` |

---

## 5. Pod compute used (`wilkcomp02`, 2026-11-27..28)

All units ran detached via `systemd-run --user` at `nice -n 19`, `CPUQuota=400%` (`<= 4` threads), `MemorySwapMax=0`, `IOSchedulingClass=idle`, inside `/stor/home/if2453/bio-box/images/bio-box_faec1f4.sif`, strictly `1` `c88-*` unit at a time, with `<= 1` other `c7*`/`c8*` unit active, zero `STOP` files, and zero overlap with `MV1.genecall` or `V3.genecall` (`c88-segc1.service` waited until all 14 `V3.genecall` batches published at `18:56 CST` on `2026-11-28`):

| Unit | Work | `CPUUsageNSec` (*measured*) | Total CPU-min (*derived*, `÷ 6e10`) | Peak RSS / cgroup (*measured*) | Single-process bound |
|---|---|---:|---:|---|---|
| `c88-owners.service` | 56-stage ownership Parquet (`29,150,919` contigs) | — | `< 6` (*estimate* from `~3 min` wall × 2 DuckDB threads) | `MemoryMax=24G` | `< 6` CPU-min |
| `c88-arc2.service` | `ARC2` census + stage + `s2_check_inputs` + 9 `skani` runs | `44,843,981,871,000` | `747.4` | cgroup `24.0 GiB` (page cache) | recycled workers (`max_tasks_per_child=250`) + separate `skani` calls (max `1,509.1` CPU-s = `25.2` CPU-min) |
| `c88-ghm1-census.service` | `GHM1` + `WUS_HS1` streaming census | — | `< 10` (*estimate* from `9 min` wall × 1 thread) | `MemoryMax=24G` | `< 10` CPU-min |
| `c88-ghm1.service` + `c88-ghm1-finish.service` | `GHM1` stage + transitive code reconciliation + `s2_check_inputs` + 9 `skani` runs + `.sketch` cache | `5,692,577,100,000` (`finish` unit) | `94.9` (`finish` unit; stage unit `~280` across parent + recycled workers, *estimate*) | `4.5 GiB` during `s2_check_inputs`; `19.6 GiB` cgroup during `skani` | parent `< 90` CPU-min; recycled workers |
| `c88-segc1-census.service` | `01.MAG.tar.xz` (`36.36 GB`) streaming census + Parquet + split preview | `3,798,569,682,000` | `63.3` | `VmHWM` **`433.8 MiB`** (`444,228` kB, `/proc/3774225/status`) | `63.3` CPU-min (`< 280`) |
| `c88-segc1.service` | `SEGC1A` + `SEGC1B` stage + `SEGC_left_for_later.tsv.gz` + `s2_check_inputs` (`SEGC1A`, `SEGC1B`) + 18 cached `skani` runs | `48,157,678,515,000` | `802.6` | `VmHWM` **`5.95 GiB`** (`6,241,032` kB, `/proc/3741437/status`); `VmRSS` `2.19–2.76 GiB` | parent `51.4` CPU-min at `58%` (`~89` CPU-min total, *derived*, `< 280`); workers recycled every `250` genomes |

All `/tmp/if2453/c88/work` and `<ani_dir>/work` scratch directories were removed upon completion; `0` `c88-*` units remain active.

---

## 6. Tests (`AGENTS.md` §5.1)

`tests/r1/test_c88_segc1_ghm1_arc2_inputs.py` tests every invariant against independent oracles under both normal `PATH` and tools-hidden `PATH=/usr/bin:/bin`:
1. **Failing-first run (`wilkcomp02`, 2026-11-27):** `31 failed, 1 skipped` (`FileNotFoundError: .../scripts/stress/build_stage_pod/c88_segc1_ghm1_arc2_inputs.py` on `test_open_member_detects_magic_bytes_independent_of_name[normal-path]`).
2. **Coverage:** magic-byte detection (`none`, `gzip`, `bzip2`, `xz`, `zstd`, `rar`); streaming `.tar.xz`, `.tar.gz`, `.zip`, and standalone `.fa.gz` census (rejecting corrupt archives, skipping `.faa` proteins, alignments with gaps, `.gbk` BGC slices, AppleDouble `._*` forks, and tables); block FASTA reader vs `biobox.fasta.iter_records` across block sizes `5, 7, 64, 4 MiB`; 56-stage first-owner Parquet index; `ARC2` multi-source staging across codes `11, 4, 25`, prokaryote/virus/plasmid realms, `DEC-27` repeats, `16S`/spacer filtering, byte determinism across `workers=1` and `workers=2`, and `s2_check_inputs.py`; `GHM1` staging, `ARC2` later-holder tracking, and transitive 3-genome shared-contig genetic-code Union-Find resolution; `SEGC1` single-stage, two-stage split (`SEGC1A` + `SEGC1B`), and `SEGC_left_for_later.tsv.gz` zero-loss deferral; bounded-batch `skani` wrapper with `.sketch` caching and immediate `.fna` cleanup; and `stage_est.read_conf` validation of committed `ARC2.conf`, `GHM1.conf`, `SEGC1A.conf`, and `SEGC1B.conf` against this note.
