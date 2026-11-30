# Staging `tower`-landed `r26.12.2` cohorts `HOLOB1` (`HOLOB1A`, `HOLOB1B`) and `SYMPLNT1` (`SYMPLNT1A`, `SYMPLNT1B`) on `wilkcomp02` (card C-91, DEC-59, DEC-60, DEC-65, DEC-69, DEC-80, DEC-84 (2), DEC-88, DEC-95)

- **Date and hosts:** 2026-11-28 and 2026-11-29, `wilkcomp02` and `tower`. Every number carries a label (`AGENTS.md` §6): *measured* (on the named host, 2026-11-28 or 2026-11-29, by the command or file named), *derived* (formula and inputs), or *estimate* (source). Release names follow `DEC-95` (`r26.12.1` and `r26.12.2`).
- **Script, tests, and templates:** `scripts/stress/build_stage_pod/c91_holob1_symplnt1_inputs.py` (`census`, `derep-mags`, `holob1-stage`, `symplnt1-stage`, `stage-ani`); `tests/r1/test_c91_holob1_symplnt1_inputs.py`; templates `scripts/stress/build_stage_pod/stages/templates/{HOLOB1A,HOLOB1B,SYMPLNT1A,SYMPLNT1B}.conf`.
- **Read only:** `tower:/mnt/user/research-bulk/bio-box/sources_incoming/` across `18` directories (`HOLOB1`: `batch5_proks/EHI1`, `batch6_symbionts/WRGM1`, `batch6b_ncbi/MARSUPIAL1`, `batch6b_ncbi/TERMITE1`, `MACA1`, `batch6_symbionts/WILDBOAR1`, `batch6_longread_sags/AWIGEN2_AFR`, `batch6_longread_sags/RPGUTDB`, `batch6_longread_sags/FELMGDB_CULT`, `batch6_longread_sags/HIBC`, `batch5_proks/MBGG_TIT`; `SYMPLNT1`: `batch6b_plant/CRBC_ISO`, `DTOL1`, `batch5_proks/SYM3`, `CFMD1`, `PLNT1`, `batch6_symbionts/PROT_FUNG_SYM1`, `batch6b_ncbi/AZOAMIC_SYM`), the pod data root `/tmp/if2453/r10/root` (`13` stages `S1..SPX1`), `/tmp/if2453/s2/inputs/` (`19` `r26.11.4` stages `V2..GART2`), the `24` staged `r26.12.1` stages (`GRARE1..GBRMGD`), the `10` prior staged `r26.12.2` stages (`O4, GV2, HROM1, JGIUG1, PROMGE1, BBSAG1, ARC2, GHM1, SEGC1A, SEGC1B`), and card `C-74`'s index `/tmp/if2453/c74/index/`. Nothing was written to `/tmp/if2453/r10/root`, `/tmp/if2453/s2/inputs/`, or `tower`'s `sources_incoming/`; nothing on `/stor` or `tower` was deleted or overwritten.
- **Written (`AGENTS.md` §7.3 `64 MiB` floor strictly enforced):** raw downloads and staged FASTA / `records.tsv` objects `>= 67,108,864` B (`64 MiB`) under `/stor/scratch/Wilke/if2453/bio-box-staging/{HOLOB1A,HOLOB1B,SYMPLNT1A,SYMPLNT1B}/` (`9` staged files on `/stor`, smallest `SYMPLNT1A/records.tsv` at `110,042,178` B, *measured* via `holob1_stage_report.json` and `symplnt1_stage_report.json`); `< 64 MiB` stage metadata and `*_left_for_later.tsv.gz` tables under `/tmp/if2453/c91/meta/{HOLOB1A,HOLOB1B,SYMPLNT1A,SYMPLNT1B}/`; mirrored gently (`--streams 1`, `--dry-run` first, sequential when `pgrep -fl relay_to_` on `tower` was empty) to `tower:/mnt/user/research-bulk/bio-box/sources/{HOLOB1A,HOLOB1B,SYMPLNT1A,SYMPLNT1B}/`. Unpacked `/tmp/if2453/c91/{dl,work}` scratch was removed immediately after each stage finished.

---

## 1. Gentle single-stream raw relay from `tower` to `wilkcomp02` (`DEC-88 (1)`)

Before every `relay_to_pod.sh` invocation, verified `0` active `relay_to_*` streams on local, `tower`, and `wilkcomp02` (*measured*), checked `tower` load (`uptime`), ran `scripts/orchestrator/relay_to_pod.sh --dry-run --streams 1` first, and relayed strictly `--streams 1` one manifest at a time (routing files `>= 67,108,864` B to `/stor/scratch/Wilke/if2453/bio-box-staging/<COHORT>/dl/` and files `< 67,108,864` B to `/tmp/if2453/c91/dl/<COHORT>/`):
- **`HOLOB1` (`11` source directories, `9,187` non-checksum files):** **`39,306,060,651` B** (`39.306 GB`, *derived* sum of `10` `/stor` archives `33,554,608,315` B + `9,177` `/tmp` files `5,751,452,336` B; *measured*, `wilkcomp02`, 2026-11-29, `relay_holob1_stor.log` and `relay_holob1_tmp.log`), `9,187` verified, `0` failed.
- **`SYMPLNT1` (`7` source directories, `6,166` non-checksum files relayed + `1` non-DNA HUMAnN archive omitted):** **`32,728,169,023` B** (`32.728 GB`, *derived* sum of `4` `/stor` archives `25,156,665,362` B + `6,162` `/tmp` files `7,571,503,661` B; *measured*, `wilkcomp02`, 2026-11-29, `relay_symplnt1_stor.log` and `relay_symplnt1_tmp.log`), `6,166` verified, `0` failed. Pure pathway/gene-family profile tarball `CFMD1/cFMD_humann.tar.gz` (`1,418,741,688` B, sha256 `bf17f90715abc342c35ac83b4a2f3ddee3a40e4708cb443f11d59067cb570df7`, *measured* from `tower:/mnt/user/research-bulk/bio-box/sources_incoming/CFMD1/SHA256SUMS`, `0` DNA sequences) was omitted from relay per `STAGING_WORKER_RULES.md` and recorded in `SYMPLNT1A/skipped_members.tsv` (`unrelayed_humann_functional_profiles_not_dna`).

---

## 2. Raw archive census & species-level MAG dereplication (`DEC-59`, `STAGING_WORKER_RULES.md`)

Inspected every relayed archive and flatfile on `wilkcomp02` by magic bytes (`gzip`, `bzip2`, `xz`, `zip`, `tar`, `fasta`), member paths, Prodigal `-d` `.ffn` signatures, and IUPAC nucleotide alphabet (`c91_holob1_symplnt1_inputs.py census` -> `all_census_summary.json`, *measured*, `wilkcomp02`, 2026-11-29):

| Cohort / subcohort | Raw contents (*measured*, `all_census_summary.json`) | What enters staging vs deferred / left out / skipped |
|---|---|---|
| `HOLOB1` / `EHI1` | `ehi_data_release_1_mags.tar.gz` (`13,371,922,774` B): `17,666` per-sample wildlife MAGs (`4,876,656` records, `47,180,759,079` bp) + `17,666` `._*` macOS forks; `EHI_data_release_1-1.0.3.zip` (`18,203,467` B, `47` metadata/table entries, `0` DNA) | **`3,988` `skani >= 95%` species reps (`10,273,301,286` bp) staged** in `HOLOB1A`; **`13,678` conspecific strains deferred** in `HOLOB1_left_for_later.tsv.gz` (`DEC-59`); `17,666` `._*` forks + metadata zip in `skipped_members.tsv` |
| `HOLOB1` / `WRGM1` | `wgs.tar.gz` (`348,107,092` B: `281` ruminant isolates, `17,075` records, `1,127,379,013` bp) + `metagenome.gz` (`11,044,114,039` B: `16,856` ruminant MAGs, `3,127,859` records, `35,602,356,802` bp) | **All `281` cultured isolates + `5,911` `skani >= 95%` MAG species reps (`12,651,320,702` bp) staged** across `HOLOB1A` (`1,742`) and `HOLOB1B` (`4,449` distinct of `4,450` input); **`10,944` conspecific MAGs deferred** in `HOLOB1_left_for_later.tsv.gz`; **`1` `> 20 Mbp` eukaryotic host scaffold (`SRR13490894.bin.15`, `22,209,303` bp) excluded to `left_out.tsv` (`C-60`)** |
| `HOLOB1` / `MARSUPIAL1` | `6,853` INSDC `.fna.gz` marsupial gut MAGs (`4,299,638,095` B, `1,346,819` records, `14,365,306,472` bp) | **All `6,853` staged** (`3,441` in `HOLOB1A`, `3,412` in `HOLOB1B`) |
| `HOLOB1` / `TERMITE1` | `2,312` INSDC `.fna.gz` termite gut & miniature CPR/endosymbiont MAGs (`1,410,933,201` B, `472,194` records, `4,758,152,229` bp; `195,807` contigs `< 5 kb` totaling `706,417,312` bp) | **All `2,312` staged whole without `< 5 kb` cuts (`DEC-60 (1)`)** (`2,293` in `HOLOB1A` [`2,252` code `11`, `33` code `4`, `8` code `25`], `19` in `HOLOB1B`) |
| `HOLOB1` / `MACA1` | `all.MAGs.tar.gz` (`4,808,741,144` B: `3,272` primate MAGs, `281,165` records, `15,375,122,411` bp + `memberships.tsv` + `gtdbtk.bac120.summary.tsv`) | **`2,073` `memberships.tsv` species reps staged** in `HOLOB1B` (`2,069` distinct after `4` `DEC-27` exact repeats); **`1,199` conspecific strains deferred** in `HOLOB1_left_for_later.tsv.gz` (`DEC-59`) |
| `HOLOB1` / `WILDBOAR1` | `02.SGB_collection.zip` (`606,921,521` B: `968` wild-boar SGBs, `221,918` records, `2,085,495,342` bp) + `Metadata_wbfm.xlsx` | **All `968` SGBs staged** (`87` in `HOLOB1A`, `881` in `HOLOB1B`) |
| `HOLOB1` / `AWIGEN2_AFR` | `representative_mags.tar.gz` (`1,841,146,597` B: `2,613` MAGs, `445,544` records, `5,880,402,812` bp) + `representative_phages.tar.gz` (`578,845,525` B: `44,509` phage vOTUs, `2,001,257,043` bp + `1` `._*` fork) + `mq_hq_phage_table.tar.gz` (`2,345,206` B, `0` DNA) | **All `2,613` MAGs (`kind="prokaryote"`) + `44,122` phage vOTUs (`kind="virus"`, `8,526` `DEC-65` DTR trims) staged** (`29,729` in `HOLOB1A`, `17,006` in `HOLOB1B`); **`387` phage records sharing `contig_uid` with a prokaryote skipped** in `HOLOB1A/skipped_records.tsv` (`0` cross-realm `contig_uid` collisions) |
| `HOLOB1` / `RPGUTDB` | `Figshare_254_representative_MAG_genomes.zip` (`193,290,724` B: `254` red-panda MAGs, `45,210` records, `636,285,168` bp) | **All `254` staged** in `HOLOB1B` (`253` code `11`, `1` code `4`) |
| `HOLOB1` / `FELMGDB_CULT` | `felMGDB_species_genomes.tar.gz` (`376,344,464` B: `514` feline isolates, `75,500` records, `1,265,216,929` bp) | **All `514` staged** in `HOLOB1A` (`514` code `11`) |
| `HOLOB1` / `HIBC` | `HiBC_Genome_sequences_20240620.zip` (`385,174,435` B: `340` combined gut isolates, `37,290` records, `1,278,272,938` bp) + `HiBC_Plasmids_sequences_20240620.zip` (`964,648` B: `155` plasmid files, `266` records, `3,100,082` bp) | **All `340` isolates (`kind="prokaryote"`) + `3` non-duplicate plasmids (`kind="plasmid"`) staged** (`329` in `HOLOB1A`, `14` in `HOLOB1B`); `263` plasmid records already inside `*.combined.fa.gz` recorded in `skipped_records.tsv` |
| `HOLOB1` / `MBGG_TIT` | `MAGs_sequences_v1.0.0.tar.gz` (`16,197,362` B: `18` great-tit gut MAGs, `9,772` records, `51,044,634` bp + `20` `._*` forks) | **All `18` staged** (`11` in `HOLOB1A`, `7` in `HOLOB1B`) |
| `SYMPLNT1` / `CRBC_ISO` | `CRBC_genome.tar.gz` (`9,036,919,322` B: `6,699` crop root bacterial isolates, `1,417,247` records, `31,890,676,853` bp) + `CRVC_genome.fna.gz` (`121,093,420` B: `9,736` root phage vOTUs, `421,504,624` bp) + `2` `.xlsx` metadata files | **All `6,699` bacterial isolates (`kind="prokaryote"`, `6,698` code `11`, `1` code `4`) + `8,659` distinct phage vOTUs (`9,397` input minus `738` `DEC-27` exact repeats; `kind="virus"`, `737` `DEC-65` DTR trims, `8,592` circular) staged** in `SYMPLNT1B` (`symplnt1b_crbc_iso.fna.gz`, `redistributable: false`); **`339` prophage/phage records sharing `contig_uid` with a bacterial genome skipped** in `SYMPLNT1A/skipped_records.tsv`; `2` `.xlsx` files in `skipped_members.tsv` |
| `SYMPLNT1` / `DTOL1` | `5,692` INSDC `.fna.gz` Darwin Tree of Life cobiont assemblies (`7,034,691,056` B, `45,695` records, `24,073,853,426` bp) | **`5,690` distinct (`5,692` input, `2` `DEC-27` exact repeats) staged** in `SYMPLNT1A` (`5,675` code `11`, `13` code `4`, `4` code `25`, `redistributable: true`) |
| `SYMPLNT1` / `SYM3` | `symgs_catalog_release1_fna.tar.gz` (`6,190,500,688` B: `14,070` symbiont genomes = `6,910` INSDC `GCA_*/GCF_*` `493,817` records `10,046,578,439` bp + `7,160` JGI `IMGM*/IMG*` `391,581` records `10,068,457,834` bp; `259,056` contigs `< 5 kb` totaling `684,069,657` bp) | **All `14,070` staged whole without `< 5 kb` cuts (`DEC-60 (1)`), split by provenance (`DEC-80 (2)-(3)`)**: `6,910` INSDC genomes in `SYMPLNT1A` (`symplnt1a_open.fna.gz`, `redistributable: true`; `6,670` code `11`, `171` code `4`, `69` code `25`) and `7,160` JGI IMG genomes in `SYMPLNT1B` (`symplnt1b_sym3_jgi.fna.gz`, `redistributable: false`; `7,051` code `11`, `95` code `4`, `14` code `25`) |
| `SYMPLNT1` / `CFMD1` | `cFMD_mags.tar.gz` (`9,808,151,932` B: `10,112` `cFMD_mags_prok` `2,417,709` records `22,467,811,761` bp + `787` `cFMD_mags_euk` `1,259,682` records `11,466,448,005` bp) + omitted `cFMD_humann.tar.gz` (`1,418,741,688` B, `0` DNA) | **`1,011` `skani >= 95%` prokaryotic species reps (`2,754,528,780` bp) staged** in `SYMPLNT1A` (`redistributable: true`); **`9,101` conspecific strains (`19,713,282,981` bp) deferred** in `SYMPLNT1_left_for_later.tsv.gz` (`DEC-59`); **`787` `cFMD_mags_euk` fungal/yeast MAGs excluded to `left_out.tsv` (`C-60`)**; `cFMD_humann.tar.gz` in `skipped_members.tsv` |
| `SYMPLNT1` / `PLNT1` | `423` INSDC `.fna.gz` plant-microbiome MAGs (`403,545,667` B, `292,606` records, `1,364,663,067` bp; `221,166` contigs `< 5 kb` totaling `552,764,698` bp) | **All `423` staged** in `SYMPLNT1A` (`423` code `11`, `redistributable: true`) |
| `SYMPLNT1` / `PROT_FUNG_SYM1` | `39` protist/endofungal bacterial `.fasta` MAGs (`128,825,226` B, `10,719` records, `126,327,922` bp; `8,058` contigs `< 5 kb` totaling `12,762,171` bp) | **All `39` staged whole without `< 5 kb` cuts (`DEC-60 (1)`)** in `SYMPLNT1A` (`39` code `11`, `redistributable: true`) |
| `SYMPLNT1` / `AZOAMIC_SYM` | `3` INSDC `.fna.gz` miniature ciliate endosymbiont chromosomes (`281,857` B, `3` records, `1,011,055` bp: *Ca.* Azoamicus ciliaticola, *Ca.* Azoamicus viridis, *Ca.* Azambacteria) | **All `3` staged whole (`DEC-60 (1)`)** in `SYMPLNT1A` (`3` code `11`, `redistributable: true`) |

**Species-level MAG dereplication details (`c91_holob1_symplnt1_inputs.py derep-mags`, `DEC-59`):**
- **`HOLOB1` (`EHI1` + `WRGM1/metagenome.gz`, `holob1_derep.json`):** `34,521` prokaryotic per-sample MAGs (`82,760,906,578` bp *derived*) sketched in bounded `5,000`-genome batches and clustered at `skani triangle -E --min-af 50` `>= 95.0%` ANI (`1,339.8` CPU-s `skani`, *measured*), ranking representatives deterministically by MIMAG HQ status, `completeness - 5 * contamination`, contig `N50`, fewest contigs, total bp, and ID -> **`9,899` species representatives kept (`22,924,621,988` bp *derived*: `3,988` `EHI1` + `5,911` `WRGM1`)** and **`24,622` conspecific strains deferred** (`13,678` `EHI1` + `10,944` `WRGM1`), combined with `MACA1`'s `1,199` `memberships.tsv` non-representatives for **`25,821` total rows (`65,431,471,233` bp) in `HOLOB1_left_for_later.tsv.gz`** (`0` lost, *measured*, `holob1_stage_report.json`).
- **`SYMPLNT1` (`CFMD1/cFMD_mags_prok`, `cfmd1_derep.json`):** `10,112` fermented-food per-sample prokaryotic MAGs (`22,467,811,761` bp) clustered at `skani >= 95.0%` ANI / `>= 50.0%` AF (`2,436.6` CPU-s `skani`, *measured`) -> **`1,011` species representatives kept (`2,754,528,780` bp)** and **`9,101` conspecific strains (`19,713,282,981` bp) recorded in `SYMPLNT1_left_for_later.tsv.gz`** (`0` lost, *measured*, `symplnt1_stage_report.json`).

---

## 3. Stages `HOLOB1A` and `HOLOB1B`: Non-human holobiont cohorts (`DEC-59`, `DEC-60`, `DEC-65`, `DEC-69`, `DEC-80 (3)`, `DEC-84 (2)`, `DEC-88`)

Net-new bases across the `70,250` qualifying `HOLOB1` genomes after exact `contig_uid` deduplication against the `66`-stage prefix (`S1..SEGC1B`) measure **`65,799,541,437` bp (`65.800 Gbp > 40 Gbp`)**, deterministically split into two `<= 40 Gbp` net-new stages (`HOLOB1A`: `32,899,770,687` bp; `HOLOB1B`: `32,899,770,750` bp; *measured*, `holob1_stage_report.json`). All `11` subcohorts carry open CC-BY / CC0 / INSDC provenance (`redistributable: true` under `DEC-80 (3)`).

| Metric | `HOLOB1A` | `HOLOB1B` | Label & source |
|---|---:|---:|---|
| Input genomes / `DEC-27` exact repeats | 42,134 / 0 | 28,116 / 5 (`MACA1` 4, `WRGM1` 1) | *measured* (`wilkcomp02`, 2026-11-29, `holob1_stage_report.json`) |
| Distinct genomes (`genomes.json`) | **42,134** (`13,916` `prokaryote`, `28,215` `virus`, `3` `plasmid`; `27,698` circular) | **28,111** (`12,204` `prokaryote`, `15,907` `virus`; `15,634` circular) | *measured* (`holob1_stage_report.json`) |
| Subcohort distinct genome counts | `AWIGEN2_AFR` 29,729; `EHI1` 3,988; `MARSUPIAL1` 3,441; `TERMITE1` 2,293; `WRGM1` 1,742; `FELMGDB_CULT` 514; `HIBC` 329; `WILDBOAR1` 87; `MBGG_TIT` 11 | `AWIGEN2_AFR` 17,006; `WRGM1` 4,449; `MARSUPIAL1` 3,412; `MACA1` 2,069; `WILDBOAR1` 881; `RPGUTDB` 254; `TERMITE1` 19; `HIBC` 14; `MBGG_TIT` 7 | *measured* (`holob1_stage_report.json`) |
| Prokaryote genetic codes (`genetic_codes.tsv`, `0` shared-contig conflicts) | `11`: 13,848; `4`: 59 (`TERMITE1` 33, `EHI1` 25, `WRGM1` 1); `25`: 9 (`TERMITE1` 8, `EHI1` 1) | `11`: 12,185; `4`: 24 (`WRGM1` 22, `AWIGEN2_AFR` 1, `RPGUTDB` 1) (across `12,209` input) | *measured* (`holob1_stage_report.json`) |
| `DEC-65` exact `20..1,000` bp DTR trims (`trims.tsv`) | 5,867 | 2,659 (`8,596` raw exact DTRs, `781` `partial` & `14` `low_complexity` kept linear) | *measured* (`holob1_stage_report.json`) |
| Deferred / left out / skipped | `25,821` conspecific in `HOLOB1_left_for_later.tsv.gz`; `1` `WRGM1` `> 20 Mbp` euk scaffold in `left_out.tsv`; `650` cross-realm/dup contigs in `skipped_records.tsv`; `17,696` `skipped_members.tsv` | `0` (`recorded in HOLOB1A`) | *measured* (`holob1_stage_report.json`) |
| `r232_status.tsv` counts (none cut) | `not_visible`: 36,400; `not_in_r232`: 3,961; `in_gtdb_and_globdb_r232`: 1,673; `in_gtdb_r232`: 100 | `not_visible`: 24,685; `not_in_r232`: 3,412; `in_gtdb_r232`: 10; `in_gtdb_and_globdb_r232`: 9 | *measured* (`holob1_stage_report.json`) |
| `skani >= 96%` ANI / `>= 50%` AF hits (`ani_hits.tsv`, recorded not cut per `DEC-84 (2)`) | **58 of 42,134** (`42,131` sketched; `RMD1` 34, `NX1` 14, `SYM1` 9, `SYM2` 1, `GBRMGD` 0; `3,975.2` CPU-s *derived*) | **82 of 28,111** (`28,111` sketched; `RMD1` 61, `NX1` 10, `SYM1` 5, `SYM2` 5, `GBRMGD` 1; `2,581.6` CPU-s *derived*) | *measured* (`HOLOB1A_ani_report.json`, `HOLOB1B_ani_report.json`) |
| `genome_input` rows / shared contigs | 3,103,379 / 1,572 | 1,855,497 / 1,793 | *measured* (`holob1_stage_report.json`) |
| Distinct contigs / distinct bases | 3,101,632 / 33,132,895,238 bp | 1,853,351 / 32,908,037,054 bp | *measured* (`holob1_stage_report.json`) |
| Held by earlier stages (`S1..SEGC1B` / `S1..HOLOB1A`, exact `contig_uid`) | **18,149 contigs, 233,124,551 bp** (*derived*): `ARC2` 10,530 (`150,324,903` bp), `JGIUG1` 7,232 (`75,637,662`), `MV1` 132 (`4,408,518`), `GRARE1` 85 (`695,105`), `BBSAG1` 67 (`171,352`), `PL3` 58 (`1,092,361`), `MV2` 15 (`481,042`), `GART1` 11 (`47,724`), `MGE1` 8 (`10,604`), `V2` 6 (`226,094`), `PL2` 2 (`4,126`), `HROM1` 1 (`21,392`), `LRP1` 1 (`2,848`), `PL1` 1 (`820`) | **1,288 contigs, 8,266,304 bp** (*derived*): `ARC2` 763 (`4,742,452` bp), `HOLOB1A` 397 (`2,662,919`), `GRARE3` 70 (`348,901`), `GRARE2` 24 (`93,192`), `PL2` 12 (`18,056`), `GART2` 6 (`67,408`), `BBSAG1` 4 (`7,431`), `V3` 4 (`155,371`), `MV1` 3 (`159,429`), `MGE1` 2 (`2,709`), `GHM1` 1 (`1,031`), `PL1` 1 (`820`), `SPX1` 1 (`6,585`) | *measured* (`holob1_stage_report.json`) |
| **Net-new contigs / net-new bases** | **3,083,483 contigs / 32,899,770,687 bp** (`32.900 Gbp <= 40 Gbp`, `DEPTH=called`, `CRISPR=yes`) | **1,852,063 contigs / 32,899,770,750 bp** (`32.900 Gbp <= 40 Gbp`, `DEPTH=called`, `CRISPR=yes`) | *measured* (`holob1_stage_report.json`) |
| `s2_check_inputs.py` (full byte pass) | `exit: 0`, `problems: []`, `kinds: ["plasmid", "prokaryote", "virus"]`, `codes: [4, 11, 25]` | `exit: 0`, `problems: []`, `kinds: ["prokaryote", "virus"]`, `codes: [4, 11]` | *measured* (`holob1_stage_report.json`) |

---

## 4. Stages `SYMPLNT1A` and `SYMPLNT1B`: Plant, invertebrate, ciliate, and fermented-food symbiont & rhizosphere cohorts (`DEC-59`, `DEC-60`, `DEC-65`, `DEC-69`, `DEC-80 (2)-(3)`, `DEC-84 (2)`, `DEC-88`)

Net-new bases across the `37,334` qualifying `SYMPLNT1` genomes after exact `contig_uid` deduplication against the `68`-stage prefix (`S1..HOLOB1B`) measure **`71,393,746,252` bp (`71.394 Gbp > 40 Gbp`)**, cleanly partitioned along the `DEC-80 (2)-(3)` `redistributable` boundary into two `<= 40 Gbp` net-new stages:
- **`SYMPLNT1A` (`redistributable: true`, `symplnt1a_open.fna.gz`):** all `6` open-licence / INSDC prokaryotic cohorts (`SYM3` `6,910` `GCA_*/GCF_*` INSDC genomes, `DTOL1` `5,690` distinct cobionts, `CFMD1` `1,011` `skani >= 95%` prokaryotic species reps, `PLNT1` `423` MAGs, `PROT_FUNG_SYM1` `39` protist/endofungal MAGs, `AZOAMIC_SYM` `3` miniature ciliate endosymbiont chromosomes) = **`31,840,999,529` net-new bp (`31.841 Gbp <= 40 Gbp`)**.
- **`SYMPLNT1B` (`redistributable: false`, `symplnt1b_crbc_iso.fna.gz` + `symplnt1b_sym3_jgi.fna.gz`):** `CRBC_ISO` (`6,699` crop root bacterial isolates `kind="prokaryote"` + `8,659` distinct root phage vOTUs `kind="virus"`, CNCB `PRJCA036386` without provider open-licence metadata) and `SYM3` JGI IMG subset (`7,160` `IMGM*`/`IMG*` bins) = **`39,552,746,723` net-new bp (`39.553 Gbp <= 40 Gbp`)**.
- **Miniature endosymbiont `< 5 kb` contig preservation (`DEC-60 (1)`):** zero minimum contig length cut is applied anywhere (`SYM3`: `259,056` contigs `< 5 kb` totaling `684,069,657` bp; `PROT_FUNG_SYM1`: `8,058` contigs `< 5 kb` totaling `12,762,171` bp; `AZOAMIC_SYM`: `3` complete ~290–380 kb chromosomes totaling `1,011,055` bp; *measured* from `records.tsv`). `3` shared-contig genetic-code conflicts across `SYMPLNT1` (`code_conflicts: 3`) resolved transitively under `DEC-27`.

| Metric | `SYMPLNT1A` | `SYMPLNT1B` | Label & source |
|---|---:|---:|---|
| Input genomes / `DEC-27` exact repeats | 14,078 / 2 (`DTOL1` 2) | 23,256 / 738 (`CRBC_ISO` phages 738) | *measured* (`wilkcomp02`, 2026-11-29, `symplnt1_stage_report.json`) |
| Distinct genomes (`genomes.json`) | **14,076** (`14,076` `prokaryote`, `0` circular) | **22,518** (`13,859` `prokaryote`, `8,659` `virus`; `8,592` circular) | *measured* (`symplnt1_stage_report.json`) |
| Subcohort distinct genome counts | `SYM3` (INSDC) 6,910; `DTOL1` 5,690; `CFMD1` 1,011; `PLNT1` 423; `PROT_FUNG_SYM1` 39; `AZOAMIC_SYM` 3 | `CRBC_ISO` 15,358 (`6,699` bacterial isolates + `8,659` phage vOTUs); `SYM3` (JGI IMG) 7,160 | *measured* (`symplnt1_stage_report.json`) |
| Prokaryote genetic codes (`genetic_codes.tsv`, `3` shared-contig conflicts resolved) | `11`: 13,821; `4`: 184 (`SYM3` 171, `DTOL1` 13); `25`: 73 (`SYM3` 69, `DTOL1` 4) (across `14,078` input) | `11`: 13,749; `4`: 96 (`SYM3` 95, `CRBC_ISO` 1); `25`: 14 (`SYM3` 14) | *measured* (`symplnt1_stage_report.json`) |
| `DEC-65` exact `20..1,000` bp DTR trims (`trims.tsv`) | 0 | 737 (`838` raw exact DTRs before `DEC-27` repeat collapse; `108` `partial` & `2` `long` kept linear) | *measured* (`symplnt1_stage_report.json`) |
| Deferred / left out / skipped | `9,101` `CFMD1` conspecific in `SYMPLNT1_left_for_later.tsv.gz`; `787` `cFMD_mags_euk` fungal/yeast MAGs in `left_out.tsv` (`C-60`); `339` `CRVC` cross-realm contigs in `skipped_records.tsv`; `3` entries (`cFMD_humann.tar.gz` + `2` `CRBC_ISO` `.xlsx`) in `skipped_members.tsv` | `0` (`recorded in SYMPLNT1A`) | *measured* (`symplnt1_stage_report.json`) |
| `r232_status.tsv` counts (none cut) | `in_gtdb_and_globdb_r232`: 10,760; `in_gtdb_r232`: 1,461; `not_visible`: 1,050; `not_in_r232`: 806; `in_globdb_r232`: 1 | `not_visible`: 23,256 | *measured* (`symplnt1_stage_report.json`) |
| `skani >= 96%` ANI / `>= 50%` AF hits (`ani_hits.tsv`, recorded not cut per `DEC-84 (2)`) | **1,144 of 14,076** (`14,076` sketched; `RMD1` 1,059, `SYM1` 41, `GBRMGD` 17, `NX1` 15, `SYM2` 12; `901.4` CPU-s *derived*) | **251 of 22,518** (`22,515` sketched; `NX1` 147, `SYM1` 46, `RMD1` 25, `SYM2` 21, `GBRMGD` 12; `1,256.9` CPU-s *derived*, cached reference sketches) | *measured* (`SYMPLNT1A_ani_report.json`, `SYMPLNT1B_ani_report.json`) |
| `genome_input` rows / shared contigs | 1,068,758 / 225 | 1,817,485 / 11,809 | *measured* (`symplnt1_stage_report.json`) |
| Distinct contigs / distinct bases | 1,068,525 / 38,354,504,280 bp | 1,801,023 / 40,923,202,763 bp | *measured* (`symplnt1_stage_report.json`) |
| Held by earlier stages (`S1..HOLOB1B` / `S1..SYMPLNT1A`, exact `contig_uid`) | **76,382 contigs, 6,513,504,751 bp** (*derived* across `36` stages): `DPN1` 47,604 (`648,127,295` bp), `ARC2` 13,173 (`370,319,803`), `P3` 5,844 (`3,173,336,704`), `G1` 1,650 (`15,902,670`), `P2` 1,583 (`935,224,027`), `SAG1` 1,547 (`36,789,375`), `JGIUG1` 1,419 (`15,165,546`), `HOLOB1A` 1,273 (`21,164,123`), `P6` 557 (`570,852,434`), `PL3` 281 (`21,085,626`), `LR2` 197 (`58,977,368`), `P1` 178 (`122,491,379`), `NX1` 173 (`2,146,545`), `PL2` 124 (`4,456,736`), `P4` 120 (`226,739,886`), `C5` 111 (`70,008,927`), `GART2` 105 (`1,667,865`), `P5` 90 (`194,451,864`), `RMD1` 55 (`9,891,922`), `SEGC1A` 47 (`294,356`), `MV1` 45 (`1,899,530`), `HROM1` 44 (`1,659,375`), `SEGC1B` 38 (`283,522`), `GHM1` 22 (`127,080`), `V1` 20 (`899,462`), `PROMGE1` 18 (`470,960`), `SPX1` 14 (`101,438`), `SYM1` 13 (`6,617,195`), `HOLOB1B` 8 (`54,829`), `PL1` 8 (`1,312,194`), `V2` 7 (`209,126`), `MV2` 5 (`173,212`), `MVEUKV` 4 (`61,089`), `GRARE2` 2 (`97,747`), `H1` 2 (`423,420`), `V3` 1 (`20,121`) | **52,450 contigs, 1,370,456,040 bp** (*derived* across `38` stages): `JGIUG1` 29,673 (`729,578,311` bp), `GART1` 4,387 (`24,513,811`), `GART2` 4,038 (`77,123,121`), `DPN1` 3,979 (`59,878,760`), `HOLOB1A` 3,850 (`34,279,839`), `ARC2` 1,252 (`22,850,644`), `PL3` 957 (`86,363,502`), `G1` 897 (`24,903,247`), `GRARE2` 807 (`12,223,037`), `SAG3` 635 (`11,415,691`), `SAG1` 393 (`6,109,642`), `MV1` 367 (`13,948,594`), `PL2` 295 (`2,845,403`), `GRARE3` 208 (`2,385,292`), `GRARE1` 185 (`4,265,201`), `V2` 158 (`8,187,063`), `P3` 58 (`87,380,205`), `P4` 51 (`83,119,676`), `HOLOB1B` 46 (`518,855`), `PROMGE1` 42 (`1,051,379`), `PL1` 40 (`1,315,194`), `P2` 31 (`39,060,428`), `MV2` 21 (`794,662`), `SYMPLNT1A` 19 (`179,536`), `P6` 18 (`13,938,535`), `P5` 8 (`14,681,725`), `GHM1` 6 (`35,077`), `SPX1` 6 (`69,346`), `MGE1` 5 (`8,963`), `MIR2` 5 (`45,314`), `MVEUKV` 5 (`47,583`), `GV2` 2 (`108,488`), `C5` 1 (`5,008,525`), `H1` 1 (`200,726`), `O4` 1 (`1,021,616`), `P1` 1 (`820,453`), `SAG2` 1 (`7,840`), `SYM1` 1 (`170,756`) | *measured* (`symplnt1_stage_report.json`) |
| **Net-new contigs / net-new bases** | **992,143 contigs / 31,840,999,529 bp** (`31.841 Gbp <= 40 Gbp`, `DEPTH=called`, `CRISPR=yes`) | **1,748,573 contigs / 39,552,746,723 bp** (`39.553 Gbp <= 40 Gbp`, `DEPTH=called`, `CRISPR=yes`) | *measured* (`symplnt1_stage_report.json`) |
| `s2_check_inputs.py` (full byte pass) | `exit: 0`, `problems: []`, `kinds: ["prokaryote"]`, `codes: [4, 11, 25]` | `exit: 0`, `problems: []`, `kinds: ["prokaryote", "virus"]`, `codes: [4, 11, 25]` | *measured* (`symplnt1_stage_report.json`) |

---

## 5. Staged files (`wilkcomp02` and `tower` mirror)

Every staged file on `/stor/scratch/Wilke/if2453/bio-box-staging/{HOLOB1A,HOLOB1B,SYMPLNT1A,SYMPLNT1B}/` is `>= 67,108,864` B (`AGENTS.md` §7.3; smallest is `SYMPLNT1A/records.tsv` at `110,042,178` B, *measured*). All byte counts and SHA-256 digests below are *measured* (`ids.sha256_file` and `sha256sum` on `wilkcomp02`, 2026-11-29).

### 5.1 `HOLOB1A` (`17` files, `10,832,617,792` B *derived*)

| File | Pod directory | Bytes (*measured*) | sha256 (*measured*) |
|---|---|---:|---|
| `holob1a_genomes.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/HOLOB1A/` | 10,391,227,214 | `f29447ca2198715ead37f5f1d7beb843aeb57d972edf35d2075e83232b3ef919` |
| `records.tsv` | `/stor/scratch/Wilke/if2453/bio-box-staging/HOLOB1A/` | 312,832,457 | `7b90725fa63456efe228c3af719af18e769cf2a012de28422283c3ab1f1b90fe` |
| `genomes.json` | `/tmp/if2453/c91/meta/HOLOB1A/` | 117,091,743 | `c9ab15687faf57cd48f8a2d0bd4613e0ef42453a53b180ee0dee504a917f73d7` |
| `r232_status.tsv` | `/tmp/if2453/c91/meta/HOLOB1A/` | 5,026,814 | `15113001a8c126f8e967fe9325be3b1cf291e6dab61540bd1319d6aeadef368d` |
| `genetic_codes.tsv` | `/tmp/if2453/c91/meta/HOLOB1A/` | 1,950,619 | `31a0f3ed6915cfb165563914d55c19491fe55fce621fb68cf37c6875a984fa6e` |
| `shared_records.tsv` | `/tmp/if2453/c91/meta/HOLOB1A/` | 1,300,781 | `43a62659e16933d6385b5597540a093722c925e4b3cfe3508c621e4c22170e1e` |
| `trims.tsv` | `/tmp/if2453/c91/meta/HOLOB1A/` | 1,183,789 | `2e67de8ddcfe68f1f3fe2638e95791be5fddb4dddf25a16f264dcaf0c328e870` |
| `skipped_members.tsv` | `/tmp/if2453/c91/meta/HOLOB1A/` | 1,168,584 | `0f929d00f2481a4b776c398d6643aed2cacb3b06180758fd76c157836cbe12e9` |
| `HOLOB1_left_for_later.tsv.gz` | `/tmp/if2453/c91/meta/HOLOB1A/` | 740,317 | `6a27dc00f74cddc362480fac90c3325d46a677d781376a8fd955d54c4764c4d1` |
| `skipped_records.tsv` | `/tmp/if2453/c91/meta/HOLOB1A/` | 89,027 | `7242072459ad9eafb81fc3dcdc1588f3254ef021605fab657cf80d73f81730cb` |
| `ani_hits.tsv` | `/tmp/if2453/c91/meta/HOLOB1A/` | 3,500 | `081cf1a0a7ea8cb1a52ff1c50777492ec0967ed2bb28dee9232853cbe96cb626` |
| `objects_staging.json` | `/tmp/if2453/c91/meta/HOLOB1A/` | 970 | `2d132bdc62776ec8858d370b05f34171882cd6279edfd431d5f3e0eb00c5a13d` |
| `objects.json` | `/tmp/if2453/c91/meta/HOLOB1A/` | 949 | `b2a100394eeeb7370ad29ef6a15644b1214bf205f5525380e549cab58ac402c2` |
| `ani_summary.json` | `/tmp/if2453/c91/meta/HOLOB1A/` | 783 | `4ef95fe8a17e072c7e5b2a6d874a0257f1063586b6d2f24c04dfe47c60d8363d` |
| `left_out.tsv` | `/tmp/if2453/c91/meta/HOLOB1A/` | 151 | `c9071ca6174d15b60f8729321ef41e6f32a248df14bb6111e6badce26f666288` |
| `later_records.tsv` | `/tmp/if2453/c91/meta/HOLOB1A/` | 55 | `ba2f1dbd71ed4260b0ec24d03d968ba0c6251afbeeb9efb134735ed1064d05f4` |
| `repeated_records.tsv` | `/tmp/if2453/c91/meta/HOLOB1A/` | 39 | `d109495ee76e4643c181eae183c452c9a84560f97a79bbe22d6630780368c565` |

### 5.2 `HOLOB1B` (`16` files, `10,624,644,607` B *derived*)

| File | Pod directory | Bytes (*measured*) | sha256 (*measured*) |
|---|---|---:|---|
| `holob1b_genomes.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/HOLOB1B/` | 10,358,937,213 | `854984023c62f1f7023c53ed3fec2ae87c49ef7c3c15a3a9fa33425085ff3d3f` |
| `records.tsv` | `/stor/scratch/Wilke/if2453/bio-box-staging/HOLOB1B/` | 190,209,995 | `bbe722c3dce36188de55954ef4163a5811fef037b2d953f23d763481bd222d58` |
| `genomes.json` | `/tmp/if2453/c91/meta/HOLOB1B/` | 70,289,938 | `aefb5cd9d8d5b3073217c64f74445ded79836ad9914b5e0a53ac6a68154ce919` |
| `r232_status.tsv` | `/tmp/if2453/c91/meta/HOLOB1B/` | 3,119,277 | `4c389581cd254d0751db67a876c04f8aedd286b63c1fba8ef75fd84ebdf50dba` |
| `genetic_codes.tsv` | `/tmp/if2453/c91/meta/HOLOB1B/` | 1,446,825 | `4dd9ac810a191a3df763b18c42183ea15d22389b4436b4fa111daacf446d8239` |
| `trims.tsv` | `/tmp/if2453/c91/meta/HOLOB1B/` | 536,473 | `a22cabe1c9650e18b2c9fdc51e8e4b3a8f1b60656048e3e7d9b266586191ace6` |
| `shared_records.tsv` | `/tmp/if2453/c91/meta/HOLOB1B/` | 96,437 | `98dd365f6cd3446f886323c5d00e10f51cd67ef3b29928e167d511552fed796c` |
| `ani_hits.tsv` | `/tmp/if2453/c91/meta/HOLOB1B/` | 5,133 | `0bbfb3b7aa24ee1f7998b76873365ccd98080458d8215b59eb67e6ccd466dc2f` |
| `objects_staging.json` | `/tmp/if2453/c91/meta/HOLOB1B/` | 970 | `310a4659de3b3f048de105dedf533024162a07eb946eeb2e30e8221ac8f8b16e` |
| `objects.json` | `/tmp/if2453/c91/meta/HOLOB1B/` | 949 | `a381da4093968cfa6cbf28cc03482f1d296e8c9d23f280d45b3de89bafe48b8e` |
| `ani_summary.json` | `/tmp/if2453/c91/meta/HOLOB1B/` | 798 | `9d26d2a9603fb071e1da1a541c90e23d7c072e3633b4185e804eb759bfd3222a` |
| `repeated_records.tsv` | `/tmp/if2453/c91/meta/HOLOB1B/` | 430 | `12b28e5fb20b69d53f1a2d819290dd7e09187bc8e2252dea2d8cb13b91c02573` |
| `later_records.tsv` | `/tmp/if2453/c91/meta/HOLOB1B/` | 55 | `ba2f1dbd71ed4260b0ec24d03d968ba0c6251afbeeb9efb134735ed1064d05f4` |
| `skipped_records.tsv` | `/tmp/if2453/c91/meta/HOLOB1B/` | 40 | `e2544c4afac327302c4b86b51b7ebe6a8320ff1b94ce1ff6b678d601129605eb` |
| `left_out.tsv` | `/tmp/if2453/c91/meta/HOLOB1B/` | 37 | `e47d9ae2bff2674c8c9b3398476f9496dc451647d79455392640532d102882ca` |
| `skipped_members.tsv` | `/tmp/if2453/c91/meta/HOLOB1B/` | 37 | `194dda73414c3ce014dcc4639bb7995476a518f6e432b95113f33fd7b984bbf9` |

### 5.3 `SYMPLNT1A` (`17` files, `12,037,370,697` B *derived*)

| File | Pod directory | Bytes (*measured*) | sha256 (*measured*) |
|---|---|---:|---|
| `symplnt1a_open.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/SYMPLNT1A/` | 11,877,962,730 | `3eef33fb9be110e42a0f2f419f79843f78c9677c5ce9d84129d8c8703f6afb9e` |
| `records.tsv` | `/stor/scratch/Wilke/if2453/bio-box-staging/SYMPLNT1A/` | 110,042,178 | `945be561b846ed4e08abb5b4a28509cbd325f875574e147b813e69f2c6598c64` |
| `genomes.json` | `/tmp/if2453/c91/meta/SYMPLNT1A/` | 39,989,476 | `4e68336d6372a211fdc1fd15e95df9d4bdfdc1880fdb7cf42aca50823f3685b5` |
| `shared_records.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1A/` | 5,187,539 | `3430795481161c47958ef116b6dab13ea5c7fff8dadb4a0f3298a2d53b6fe323` |
| `r232_status.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1A/` | 2,175,562 | `b78a31831b820a6ec81d7c350e363e538829dcc69da3f82d4ccc23e3026ce252` |
| `genetic_codes.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1A/` | 1,517,238 | `2bbce923897b81a65d8b73cfb93e8c08bbe2e6754d5da155c1e3a2e0e201ccbb` |
| `SYMPLNT1_left_for_later.tsv.gz` | `/tmp/if2453/c91/meta/SYMPLNT1A/` | 246,499 | `c64d8e0fa62255ab8a559d3e02b87ee8decae547744b82e457725a1e7acc71f5` |
| `left_out.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1A/` | 135,457 | `e03bf47a1be8b7a82a5b864a210d39a947af7801043fb21542589c2dd9de3685` |
| `ani_hits.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1A/` | 77,309 | `9890ac3c627bbe098ed93b8e37bb8e4f10b66490e2f574d2b5c9def8a0495ab8` |
| `skipped_records.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1A/` | 33,601 | `22be567c82ec4c25bc623b51f84763305633fc6986498b9d86edde39a8d65389` |
| `objects_staging.json` | `/tmp/if2453/c91/meta/SYMPLNT1A/` | 835 | `66e79d83c2c4474f67b758ca7671dc8b47e70dbc0affc8f292c2c90ec5a2aec7` |
| `objects.json` | `/tmp/if2453/c91/meta/SYMPLNT1A/` | 814 | `b9b5723b4dfdd4c88d9f1a7c9a1fc11acc4ab51cc04cac317ccd19a39f749b54` |
| `ani_summary.json` | `/tmp/if2453/c91/meta/SYMPLNT1A/` | 806 | `c82a9321620e1cc56251b33b750ae255e862f391f137609b6da141f69a0a35d1` |
| `skipped_members.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1A/` | 313 | `3c7f29ebb93f1ff621f5de9c168a985337bf10e5ada8537c478dba975aba34b2` |
| `repeated_records.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1A/` | 183 | `35fd00a74dd328b1d6e4c279a91546ce1921d4dc784a84bc46fea2426e23bbaa` |
| `trims.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1A/` | 102 | `3b6006a823ad5d30eb7116c77f3fd53d5430acfb2e9ca0df4a7dd97a8baab1dd` |
| `later_records.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1A/` | 55 | `ba2f1dbd71ed4260b0ec24d03d968ba0c6251afbeeb9efb134735ed1064d05f4` |

### 5.4 `SYMPLNT1B` (`17` files, `12,664,078,272` B *derived*)

| File | Pod directory | Bytes (*measured*) | sha256 (*measured*) |
|---|---|---:|---|
| `symplnt1b_crbc_iso.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/SYMPLNT1B/` | 9,268,144,560 | `dea1fcdc7e25e533a496058f5c067b4b2c0bea788b23a4b78d3ae72729bc0dc4` |
| `symplnt1b_sym3_jgi.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/SYMPLNT1B/` | 3,140,208,196 | `ab2bf2ae92709ebf4b527bceb15a6299f2db611bd42c7a5c446e9e3de69f1b86` |
| `records.tsv` | `/stor/scratch/Wilke/if2453/bio-box-staging/SYMPLNT1B/` | 180,472,382 | `ab8a29433a913a580be1a29f20b6555974cb468214ed1f916540aa089e205758` |
| `genomes.json` | `/tmp/if2453/c91/meta/SYMPLNT1B/` | 68,104,807 | `c9891790c38989ac3c5c8aa5e9652639bd0e005a80d25bb63e3f145aacccd257` |
| `shared_records.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1B/` | 3,888,780 | `5ddddbb22456be9aea593bcf6039de326886cc483243c566f516c2844b18a815` |
| `r232_status.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1B/` | 1,816,475 | `c881df664f3dfb3840970c7ec8fd28968a2a9720a33eaad304dbc0a20dda3b52` |
| `genetic_codes.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1B/` | 1,293,669 | `e5b988068f3d66c4ce7e8a79b95101306cad761a966f257de655aa610ed18835` |
| `trims.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1B/` | 86,081 | `debeaf01bfbf11e834209a61df4e916ef6ed0a6dbb17bae621bebb604d0a71db` |
| `repeated_records.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1B/` | 46,533 | `3e6fe55c46dac5c1f5ae93cedb0f8c5138c8a020a23e7705ea8c394b6c7559bd` |
| `ani_hits.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1B/` | 13,356 | `f0b6533f5ab36bcd24eefb3b546b9f9175d2da044758b3b8b4d7889274e7658c` |
| `objects_staging.json` | `/tmp/if2453/c91/meta/SYMPLNT1B/` | 1,180 | `495ec7af3b22d0dcfd50d54a0f9649edbd6a1edb0db5dfae6153660820cd8156` |
| `objects.json` | `/tmp/if2453/c91/meta/SYMPLNT1B/` | 1,138 | `02f7d061b900d5a87c52e33ca4863f4cb1ea2a9d4fab57b2991bb793c95616ae` |
| `ani_summary.json` | `/tmp/if2453/c91/meta/SYMPLNT1B/` | 946 | `02c0be85092cf12edb24e4e846800c8edc37133e46d68c87c75b489fbeb0a64a` |
| `later_records.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1B/` | 55 | `ba2f1dbd71ed4260b0ec24d03d968ba0c6251afbeeb9efb134735ed1064d05f4` |
| `skipped_records.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1B/` | 40 | `e2544c4afac327302c4b86b51b7ebe6a8320ff1b94ce1ff6b678d601129605eb` |
| `left_out.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1B/` | 37 | `e47d9ae2bff2674c8c9b3398476f9496dc451647d79455392640532d102882ca` |
| `skipped_members.tsv` | `/tmp/if2453/c91/meta/SYMPLNT1B/` | 37 | `194dda73414c3ce014dcc4639bb7995476a518f6e432b95113f33fd7b984bbf9` |

### 5.5 Mirror to `tower` (`DEC-88 (1)`)

Mirrored sequentially (`scripts/orchestrator/relay_to_tower.sh --dry-run --streams 1` then `--streams 1`, strictly one stream at a time after checking `0` active `relay_to_*` streams and `tower` load) to `tower:/mnt/user/research-bulk/bio-box/sources/{HOLOB1A,HOLOB1B,SYMPLNT1A,SYMPLNT1B}/`:
- `sources/HOLOB1A/SHA256SUMS`: **`17` verified lines** (`10,832,617,792` B *derived*, `0` failed; *measured*, `tower`, 2026-11-29).
- `sources/HOLOB1B/SHA256SUMS`: **`16` verified lines** (`10,624,644,607` B *derived*, `0` failed; *measured*, `tower`, 2026-11-29).
- `sources/SYMPLNT1A/SHA256SUMS`: **`17` verified lines** (`12,037,370,697` B *derived*, `0` failed; *measured*, `tower`, 2026-11-29).
- `sources/SYMPLNT1B/SHA256SUMS`: **`17` verified lines** (`12,664,078,272` B *derived*, `0` failed; *measured*, `tower`, 2026-11-29).

---

## 6. Summary across all four `r26.12.2` stages

| Stage | Genomes | Distinct contigs | Distinct bp | Net-new bp (after 66..69 stages) | Depth & kinds | r232 / ANI status | Deferred / left out / skipped |
|---|---:|---:|---:|---:|---|---|---|
| `HOLOB1A` | 42,134 | 3,101,632 | 33,132,895,238 | 32,899,770,687 | `called`, `prokaryote` (`11/4/25`), `virus` (`gv-meta`), `plasmid` | `1,773` in R232, `3,961` `not_in_r232`, `36,400` `not_visible`; `58` `skani >= 96%` hits | `25,821` conspecific in `HOLOB1_left_for_later.tsv.gz`; `1` euk `> 20 Mbp` in `left_out.tsv`; `650` realm/dup contigs skipped |
| `HOLOB1B` | 28,111 | 1,853,351 | 32,908,037,054 | 32,899,770,750 | `called`, `prokaryote` (`11/4`), `virus` (`gv-meta`) | `19` in R232, `3,412` `not_in_r232`, `24,685` `not_visible`; `82` `skani >= 96%` hits | `5` `DEC-27` exact repeats |
| `SYMPLNT1A` | 14,076 | 1,068,525 | 38,354,504,280 | 31,840,999,529 | `called`, `prokaryote` (`11/4/25`, `redistributable: true`) | `12,222` in R232, `806` `not_in_r232`, `1,050` `not_visible`; `1,144` `skani >= 96%` hits | `9,101` `CFMD1` conspecific in `SYMPLNT1_left_for_later.tsv.gz`; `787` `cFMD_mags_euk` in `left_out.tsv`; `339` `CRVC` realm-dup contigs skipped; `2` `DEC-27` repeats |
| `SYMPLNT1B` | 22,518 | 1,801,023 | 40,923,202,763 | 39,552,746,723 | `called`, `prokaryote` (`11/4/25`), `virus` (`gv-meta`), `redistributable: false` | `23,256` `not_visible`; `251` `skani >= 96%` hits | `738` `DEC-27` exact repeats |
| **Total** (*derived*) | **106,839** | **7,824,531** (per-stage sum; `7,824,028` cohort-pair sum) | **145,318,639,335** (per-stage sum) | **137,193,287,689** (`137.193 Gbp`) | | | `34,922` conspecific deferred; `788` euk excluded to `C-60`; `989` realm/dup contigs skipped; `745` `DEC-27` repeats |

---

## 7. Pod compute & verification gates

All pod work ran at `nice -n 19` inside `/stor/home/if2453/bio-box/images/bio-box-test_faec1f4.sif` (`MemoryMax=32G`, `MemorySwapMax=0`, `CPUQuota=400%`–`800%`), verifying `/tmp/if2453/r10/root/STOP` and `/tmp/if2453/s2/STOP` absence and `<= 1` other active `c*` staging unit before every launch:
- `c91-holob1-census` & `c91-symplnt1-census`: streaming magic-byte and IUPAC nucleotide census across all `18` directories (`357,396 KB` = `349 MiB` and `349,236 KB` = `341 MiB` peak RSS, *measured* via `/usr/bin/time -v`).
- `c91-holob1-derep` & `c91-cfmd1-derep`: bounded `5,000`-genome batch `skani sketch` + `skani triangle -E --min-af 50` species dereplication (`2,976.4` CPU-s = `49.6` CPU-min, `11,339,892 KB` = `10.81 GiB` peak RSS for `34,521` `EHI1`+`WRGM1` MAGs; `3,954.9` CPU-s = `65.9` CPU-min, `3,146,280 KB` = `3.00 GiB` peak RSS for `10,112` `CFMD1` MAGs; *measured* via `/usr/bin/time -v`).
- `c91-holob1-stage` & `c91-symplnt1-stage`: bounded disk-spooled staging with `posix_fadvise(POSIX_FADV_DONTNEED)` cache eviction, recycled `pyrodigal` genetic-code screening workers (`max_tasks_per_child=250`), and full `s2_check_inputs.py` byte verification (`5,513,460 KB` = `5.26 GiB` peak RSS across `70,250` `HOLOB1` genomes; `2,804,156 KB` = `2.67 GiB` peak RSS across `37,334` `SYMPLNT1` genomes; *measured* via `/usr/bin/time -v`).
- `c91-holob1-ani` & `c91-symplnt1-ani`: pre-sketched query genomes + cached reference stage sketches (`NX1`, `RMD1`, `GBRMGD`, `SYM1`, `SYM2`; `9,685,220 KB` = `9.24 GiB` peak RSS on `HOLOB1`, `10,505,524 KB` = `10.02 GiB` peak RSS on `SYMPLNT1`; *measured* via `/usr/bin/time -v`).
- `stage_est.py conf` on `HOLOB1A.conf`, `HOLOB1B.conf`, `SYMPLNT1A.conf`, and `SYMPLNT1B.conf`: all four exit `0` (*measured*).
- `tests/r1/test_c91_holob1_symplnt1_inputs.py`, `tests/r1/test_r232_index.py`, and `tests/r0` on `wilkcomp02`: `test_c91_holob1_symplnt1_inputs.py` failed first (`FileNotFoundError` before `c91_holob1_symplnt1_inputs.py` existed), then passed 100% under both normal `PATH` and `PATH=/usr/bin:/bin` (*measured*).
