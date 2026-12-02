# Staging `tower`-landed `r26.12.2` cohorts `EXT2` (`EXT2A`, `EXT2B`, `EXT2C`) and `PHG2` on `wilkcomp02` (card C-92, DEC-59, DEC-60, DEC-65, DEC-79..DEC-84, DEC-88, DEC-95, DEC-98)

- **Date and hosts:** 2026-12-01, `wilkcomp02` and `tower`. Every number carries a label (`AGENTS.md` §6): *measured* (on the named host, 2026-12-01, by the command or file named), *derived* (formula and inputs), or *estimate* (source). Release names follow `DEC-95` (`r26.12.1`, `r26.12.2`, `r26.12.3`).
- **Script, tests, and templates:** `scripts/stress/build_stage_pod/c92_ext2_phg2_inputs.py` (`census`, `derep-mags`, `derep-ext2`, `ext2-stage`, `phg2-stage`, `stage-ani`); `tests/r1/test_c92_ext2_phg2_inputs.py`; templates `scripts/stress/build_stage_pod/stages/templates/{EXT2A,EXT2B,EXT2C,PHG2}.conf`.
- **Read only:** `tower:/mnt/user/research-bulk/bio-box/sources_incoming/` across `35` directories (`EXT2` `20` directories: `batch5_proks/ACIDO_SPG`, `NX2_CAVE`, `MOS1`, `GFS1`, `OIL1`, `batch5_proks/DESERT_MCMURDO`, `batch5_proks/DESERT_MONASH`, `batch5_proks/DESERT_QAIDAM`, `GXM1`, `batch6b_ncbi/CAVE_AERO1`, `NX2_EXTREME`, `batch6_extremes/PALEO_CALC1`, `NGOM1`, `SODA1`, `batch6_extremes/CCZ1`, `batch6_extremes/KERM1`, `batch6b_ncbi/AMD_CPRV1`, `FLHC1`, `batch5_proks/SUBSURF_WT29A`, `ATAC1`; `PHG2` `15` directories: `batch5_phages/TYMEFLIES_V`, `RV1`, `TSV1`, `batch5_phages/GSVC`, `batch5_phages/HOVD`, `GSV1`, `DSV1`, `batch5_phages/CGVD`, `batch6_symbionts/WRGV1`, `batch6_extremes/PF_VLP1`, `batch5_phages/GHV`, `batch6_extremes/OILV1`, `batch6_euk_viruses/MOPUP_MICRO`, `batch6_extremes/PALEO_HELIUS`, `batch7_cngb/GPB_PHAGE`), the pod data root `/tmp/if2453/r10/root` (`13` stages `S1..SPX1`), `/tmp/if2453/s2/inputs/` (`19` `r26.11.4` stages `V2..GART2`), the `24` staged `r26.12.1` stages (`GRARE1..GBRMGD`), the `19` prior staged `r26.12.2` stages (`O4, GV2, HROM1, JGIUG1, PROMGE1, BBSAG1, ARC2, GHM1, SEGC1A, SEGC1B, LR3A, LR3B, LR4WWA, LR4WWB, LR4WWC, HOLOB1A, HOLOB1B, SYMPLNT1A, SYMPLNT1B`), and card `C-74`'s index `/tmp/if2453/c74/index/`. Nothing was written to `/tmp/if2453/r10/root`, `/tmp/if2453/s2/inputs/`, or `tower`'s `sources_incoming/`; nothing on `/stor` or `tower` was deleted or overwritten.
- **Written (`AGENTS.md` §7.3 `64 MiB` floor strictly enforced):** raw downloads and staged FASTA / `records.tsv` / `r232_status.tsv` objects `>= 67,108,864` B (`64 MiB`) under `/stor/scratch/Wilke/if2453/bio-box-staging/{EXT2A,EXT2B,EXT2C,PHG2}/` (`13` staged files on `/stor`, smallest `PHG2/r232_status.tsv` at `196,528,674` B, *measured* via `ext2_stage_report.json` and `phg2_stage_report.json`); `< 64 MiB` stage metadata and `*_left_for_later.tsv.gz` tables under `/tmp/if2453/c92/meta/{EXT2A,EXT2B,EXT2C,PHG2}/`; mirrored gently (`--streams 1`, `--dry-run` first, sequential when `pgrep -fl relay_to_` locally and `.partial` writes on `tower` were empty) to `tower:/mnt/user/research-bulk/bio-box/sources/{EXT2A,EXT2B,EXT2C,PHG2}/`. Unpacked `/tmp/if2453/c92/{dl,work*}` scratch was removed immediately after each stage finished.

---

## 1. Gentle single-stream raw relay from `tower` to `wilkcomp02` (`DEC-88 (1)`)

Before every `relay_to_pod.sh` invocation, verified `0` active `relay_to_*` streams locally, on `tower`, and on `wilkcomp02` (*measured*), checked `tower` load (`uptime`), ran `scripts/orchestrator/relay_to_pod.sh --dry-run --streams 1` first, and relayed strictly `--streams 1` one manifest at a time (routing files `>= 67,108,864` B to `/stor/scratch/Wilke/if2453/bio-box-staging/<COHORT>/dl/` and files `< 67,108,864` B to `/tmp/if2453/c92/dl/<COHORT>/`):
- **`EXT2` (`19` relayed source directories, `7,658` DNA/genome-metadata files):** **`38,868,204,510` B** (`38.868 GB`, *derived* sum of `14` `/stor` archives `31,427,853,027` B + `7,644` `/tmp` files `7,440,351,483` B; *measured*, `wilkcomp02`, 2026-12-01, `relay_ext2_stor.log` and `relay_ext2_tmp.log`), `7,658` verified, `0` failed. `5` non-DNA annotation/script spreadsheets (`5,486,940` B *derived*: `ACIDO_SPG/Phyllospongia_foliascens_metagenome_bins.csv` `4,335` B, `NX2_CAVE/BGC.xlsx` `751,413` B, `NX2_CAVE/ARG.xlsx` `3,923,223` B, `NX2_CAVE/DRAM.xlsx` `769,163` B, `SODA1/Scripts_for_sequence_analysis.docx` `38,806` B) were omitted from relay per `STAGING_WORKER_RULES.md` and recorded in `EXT2A/skipped_members.tsv`; `DESERT_MCMURDO/MAGs_candidate_species.rar` (`2,630,165,072` B RAR5 archive, sha256 `f6e355cd75f0894112245baca226e008e987341c9e2cf5e481ee6268411a36e4`, `2,279` candidate-species MAGs = `8,991,672,457` uncompressed bp *measured* via RAR5 header census on `tower`) was omitted from relay and recorded in `EXT2A/left_out.tsv` (`rar5_archive_no_extractor_in_image`, matching `C-88`).
- **`PHG2` (`15` source directories, `132` DNA/virome-metadata files):** **`27,671,337,926` B** (`27.671 GB`, *derived* sum of `17` `/stor` archives `27,518,983,744` B + `115` `/tmp` files `152,354,182` B; *measured*, `wilkcomp02`, 2026-12-01, `relay_phg2_stor.log` and `relay_phg2_tmp.log`), `132` verified, `0` failed. `7` non-DNA abundance/supplementary/protein files (`114,651,616` B *derived*: `TSV1/vOTU-abundance-profile.txt` `64,531,775` B, `DSV1/Supplementary_Table_1.xlsx` `77,242` B, `DSV1/Supplementary_Table_2.xlsx` `1,416,675` B, `DSV1/Supplementary_table_3.xlsx` `511,232` B, `DSV1/DSVv1_publicDB_novelty_10422_matched.csv` `1,725,756` B, `MOPUP_MICRO/All_databases_input.fasta` `19,382,169` B protein AA FASTA, and `MOPUP_MICRO/wastewater_plasmids_input.fasta` `27,006,767` B protein AA FASTA) were omitted from relay and recorded in `PHG2/skipped_members.tsv`.

---

## 2. Raw archive census, magic-byte routing, & `skani >= 95%` species dereplication (`DEC-59`, `DEC-80 (3)`, `DEC-84`, `STAGING_WORKER_RULES.md`)

Inspected every relayed archive and flatfile on `wilkcomp02` by magic bytes (`gzip`, `bzip2`, `xz`, `zip`, `tar` including v7/ustar POSIX `.tar` misnamed `.tar.zst`, `rar`, `fasta`), nested archive streams (`.zip` -> `.tar.gz` in `MOS1`), Prodigal `.ffn` / protein `.faa` signatures, and IUPAC nucleotide alphabet (`c92_ext2_phg2_inputs.py census` -> `ext2_stor_census.json`, `ext2_rem_census.json`, `phg2_census.json`, *measured*, `wilkcomp02`, 2026-12-01):

| Cohort / subcohort | Raw contents (*measured* census) | What enters staging vs deferred / left out / skipped |
|---|---|---|
| `EXT2` / `ACIDO_SPG` | `acido.mags.tar.gz` (`6,593,654,193` B): `6,169` pre-dereplicated `dRep` Acidobacteriota species reps (`25,405,367,108` bp) + `metadata.tsv` (`JGI` `3,132`, `NCBI` `1,638`, `mOTUs-db` `1,278`, `Sponge` `121`) | **`6,130` distinct species reps staged** (`39` `DEC-27` exact repeats; `3,599` `EXT2A`, `1,805` `EXT2B`, `726` `EXT2C`), split per `DEC-80 (3)`: `NCBI` + `Sponge` (`redistributable: true`) vs `JGI` + `mOTUs-db` (`redistributable: false`) |
| `EXT2` / `NX2_CAVE` | `MAGs_HQ.tar.zst` (`3,795,251,200` B) + `MAGs_MQ.tar.zst` (`2,455,203,840` B): uncompressed POSIX `ustar` `.tar` archives misnamed `.tar.zst` (`1,979` cave MAGs, `6,139,179,165` bp) + `CheckM2.xlsx` + `Classcification.xlsx` | **Magic-byte tar reader streamed all `1,979` MAGs -> `1,877` `skani >= 95%` species reps staged** (`86` `EXT2A`, `1,791` `EXT2C`, `redistributable: true`); **`102` conspecific MAGs deferred** in `EXT2_left_for_later.tsv.gz` |
| `EXT2` / `MOS1` | `jgi_havoc_pilot_mags_zipped.zip` (`2,732,487,679` B): nested `.zip -> .tar.gz` (`2,450` JGI IMG `33000*` Arctic sea-ice bins + `mbin_datafile_*.txt` + `.faa`/`.gff` members) | **`13` `> 20 Mb` eukaryotic bins (`327,794,374` bp) excluded to `left_out.tsv` (`C-60`)**; **`918` distinct `skani >= 95%` species reps (`919` kept, `1` `DEC-27` repeat) staged** in `EXT2A` (`redistributable: false`); **`1,518` conspecific bins deferred** |
| `EXT2` / `GFS1` | `3,387` INSDC `.fna.gz` glacier-fed stream assemblies (`3,270,562,658` B, `PRJNA781406`) + `MANIFEST_PRJNA781406.tsv` | **`32` eukaryotic / `> 20 Mb` assemblies (`739,624,992` bp) excluded to `left_out.tsv` (`C-60`)**; **`2,847` `skani >= 95%` species reps staged** in `EXT2B` (`redistributable: true`); **`508` conspecific bins deferred** |
| `EXT2` / `OIL1` | `rename_bins.zip` (`3,005,400,261` B: `3,057` oil-reservoir MAGs, `8,926,184,129` bp) | **`3,040` `skani >= 95%` species reps staged** in `EXT2C` (`redistributable: true`); **`17` conspecific bins deferred** |
| `EXT2` / `DESERT_MCMURDO` | `MAGs_candidate_species.rar` (`2,630,165,072` B RAR5 archive on `tower`, `2,279` species reps, `8,991,672,457` bp) + `Supplementary_Data_1.xlsx` | **Recorded in `EXT2A/left_out.tsv` (`rar5_archive_no_extractor_in_image`)** matching `C-88` (`0` RAR5 extractor in locked image) |
| `EXT2` / `DESERT_MONASH` | `All_2226_MAGs.tar.gz` (`2,175,388,167` B: `2,226` polar/hot desert MAGs, `7,484,548,274` bp) | **`2,058` `skani >= 95%` species reps staged** (`305` `EXT2A`, `702` `EXT2B`, `1,051` `EXT2C`, `redistributable: true`); **`168` conspecific bins deferred** |
| `EXT2` / `DESERT_QAIDAM` | `1773mMAGs.zip` (`1,778,512,350` B: `1,773` prokaryotic MAGs) + `2060vMAGs.zip` (`28,995,274` B: `2,060` viral vMAGs) | **`1,439` `skani >= 95%` prokaryotic species reps (`kind="prokaryote"`) + `1,887` non-conflicting vMAGs (`kind="virus"`, `173` cross-realm prophage skips) = `3,326` staged** (`2,223` `EXT2A`, `518` `EXT2B`, `585` `EXT2C`, `redistributable: true`); **`334` mMAGs deferred** |
| `EXT2` / `GXM1` | `2965_drep99_MAGs.tar.gz` (`3,174,562,649` B: `2,965` cold-seep `drep99` MAGs) | **`1,863` `skani >= 95%` species reps staged** (`609` `EXT2A`, `90` `EXT2B`, `1,164` `EXT2C`, `redistributable: true`); **`1,102` strain-level `95–99%` ANI bins deferred** |
| `EXT2` / `CAVE_AERO1` | `1,457` INSDC `.fna.gz` cave aerobiome MAGs (`1,615,834,791` B, `PRJNA1048116`) | **`958` `skani >= 95%` species reps staged** in `EXT2B` (`redistributable: true`); **`499` conspecific bins deferred** |
| `EXT2` / `NX2_EXTREME` | `1217_MAGs.zip` (`812,681,226` B: `1,217` Red Sea Hatiba Mons vent MAGs) + `GTDB_*.tsv` | **`1,132` `skani >= 95%` species reps staged** (`529` `EXT2A`, `102` `EXT2B`, `501` `EXT2C`, `redistributable: false`); **`85` conspecific bins deferred** |
| `EXT2` / `PALEO_CALC1` | `459` `.fa.gz` ancient dental-calculus MAGs (`275,921,491` B) | **`163` `skani >= 95%` species reps staged** (`19` `EXT2A`, `82` `EXT2B`, `62` `EXT2C`, `redistributable: true`); **`296` conspecific bins deferred** |
| `EXT2` / `NGOM1` | `1,313` INSDC `.fna.gz` northern Gulf of Mexico hypoxic-zone MAGs (`695,551,583` B, `PRJNA1171802`) | **`310` `skani >= 95%` species reps staged** in `EXT2B` (`redistributable: true`); **`1,003` conspecific bins deferred** |
| `EXT2` / `SODA1` | `959` INSDC `.fna.gz` soda-lake Haloarchaea/bacterial MAGs (`872,331,568` B, `PRJNA857294`) | **`716` `skani >= 95%` species reps staged** in `EXT2B` (`redistributable: true`); **`243` conspecific bins deferred** |
| `EXT2` / `CCZ1` | `CCZ_MAGs.tar.gz` (`273,465,672` B: `484` abyssal polymetallic-nodule MAGs) + `CCZV.fa` (`157,140,860` B: `11,742` viral contigs) | **`406` `skani >= 95%` MAG reps (`kind="prokaryote"`) + all `11,742` `CCZV` viral contigs (`kind="virus"`) = `12,148` staged** (`298` `EXT2A`, `108` `EXT2B`, `11,742` `EXT2C`, `redistributable: true`); **`78` conspecific MAGs deferred** |
| `EXT2` / `KERM1` | `mags.zip` (`218,325,380` B: `300` Kermadec Trench hadal MAGs) + `all_virus.zip` (`446,358,766` B: `238,086` hadal viral contigs) | **`280` `skani >= 95%` MAG reps (`kind="prokaryote"`) + `237,235` distinct non-conflicting viral contigs (`kind="virus"`, `818` cross-realm skips, `33` `DEC-27` repeats) = `237,515` staged** (`237,504` `EXT2A`, `11` `EXT2B`, `redistributable: true`); **`20` MAGs deferred** |
| `EXT2` / `AMD_CPRV1` | `GCA_016276955.3_genomic.fna.gz` (`144,619,432` B, `PRJNA648034` unbinned `viral metagenome`: `15,026` contigs `>= 5 kb` + `6` contigs `< 5 kb`) | **`15,000` non-conflicting `>= 5 kb` viral contigs (`kind="virus"`, `26` cross-realm skips) staged** in `EXT2B` (`redistributable: true`); **`6` `< 5 kb` unbinned contigs (`22,800` bp) in `left_out.tsv` (`DEC-60`)** |
| `EXT2` / `FLHC1` | `HAGs_vHAGs_madorio-Jul25_freshwater.fasta` (`50,910,367` B: concatenated `74` `\|BIN*` prokaryotic HAGs + `35` `\|VIRAL_*` viral HAGs) | **`72` `skani >= 95%` prokaryotic HAGs (`kind="prokaryote"`) + `35` viral HAGs (`kind="virus"`, `1` code-15 hit) = `107` staged** (`66` `EXT2A`, `6` `EXT2B`, `35` `EXT2C`, `redistributable: false`); **`2` conspecific HAGs deferred** |
| `EXT2` / `SUBSURF_WT29A` | `14` `.fa` deep-subsurface fracture-fluid MAGs (`31,843,098` B) | **`13` `skani >= 95%` species reps staged** in `EXT2C` (`redistributable: true`); **`1` conspecific bin deferred** |
| `EXT2` / `ATAC1` | `47` INSDC `.fna.gz` Atacama hyperarid MAGs (`61,452,324` B, `PRJEB60556`) | **`34` `skani >= 95%` species reps staged** in `EXT2B` (`redistributable: true`); **`13` conspecific bins deferred** |
| `EXT2` & `PHG2` / `TSV1` | `uk_peatland_genomes.tar.gz` (`1,246,657,224` B: `935` `genomes/MAGs/` + `2,281` `genomes/vMAGs/` + `6,435` `._*` forks) + `Soil_Prophage_Genomes.tar.gz` (`1,105,638,091` B: `90,992` prophage genomes) + `TPLV_hq.fasta` (`201,158,342` B: `43,100` peatland vOTUs) | **Mixed archive split cleanly by realm:** `460` `skani >= 95%` `genomes/MAGs/` species reps routed to `EXT2` (`TSV1_UK_PEATLAND`, `150` `EXT2A`, `218` `EXT2B`, `92` `EXT2C`; `475` conspecific deferred) and all `2,281` `genomes/vMAGs/` + `90,992` soil prophages + `43,100` `TPLV` (`136,023` distinct after `350` `DEC-27` repeats) routed to `PHG2` (`redistributable: false`) |
| `PHG2` / `TYMEFLIES_V` | `TYMEFLIES_vMAGs_and_related_properties.tgz` (`10,515,738,372` B: `1,307,400` longitudinal Lake Mendota vMAG `.fasta` + `.ffn`/`.faa` + `Species_level_vOTUs_cluster.txt`) | **`749,679` distinct `Species_level_vOTUs_cluster.txt` species-level vOTU reps (`749,694` cluster reps minus `15` `DEC-27` exact repeats) staged** in `PHG2` (`redistributable: true`); **`557,706` longitudinal conspecific vMAGs deferred** in `PHG2_left_for_later.tsv.gz` (`DEC-59`) |
| `PHG2` / `RV1` | `RVD.fa` (`2,924,491,173` B: `397,180` rumen virome vOTUs) + `RVD_checkv_res.tsv` | **`397,174` distinct vOTUs (`6` `DEC-27` repeats; `6,245` `\|\|0_partial` headers kept untrimmed linear per `DEC-65`) staged** in `PHG2` (`redistributable: false`) |
| `PHG2` / `GSVC` | `glacier_surface_viruses_catalogue.tar.gz` (`3,796,872,305` B: `224,572` cryosphere viral contigs) | **All `224,572` staged** in `PHG2` (`redistributable: true`; `34` of `40` sampled jumbophages use genetic code `15`) |
| `PHG2` / `DSV1` | `78577_Hydrothermal_Vent_Viral_Genomes.fasta.gz` (`501,115,969` B) + `PRJNA925892` vRhyme bins (`5,646` bins) | **`84,114` distinct viral genomes (`109` `DEC-27` repeats) staged** in `PHG2` (`redistributable: false`; `9` sampled megaphages trigger code-25 LLR rescue `1,322`–`10,363` and `11` use code `15`) |
| `PHG2` / `GSV1` | `35846_b8b9149f2f59ff950549b5c89b8b35e2.tar` (`960,593,920` B: `616,935` soil contigs in `GSVA_all_soil_viruses_1.fna.gz` + `49,649`-row `GSVA_soil_viruses_genome_metadata_2.tsv.gz` QA/QC allowlist + `.faa.gz`) | **`49,586` distinct QA/QC-verified soil viral genomes (`49,649` minus `63` `DEC-27` repeats) staged** in `PHG2` (`CC0`, `redistributable: true`); **`567,285` unverified contigs deferred** in `PHG2_left_for_later.tsv.gz`; **`1` non-IUPAC `'X'` record (`2001200001.a:2001311628`, `1,026` bp) in `left_out.tsv` (`DEC-84 (1)`)** |
| `PHG2` / `CGVD` | `CGVD.gz` (`925,180,295` B: gzipped FASTA without `.fa` suffix, `39,380` gut/environmental phages) | **All `39,380` staged** via magic-byte gzip FASTA reader (`redistributable: true`) |
| `PHG2` / `HOVD` | `HOVD_vOTUs.fna` (`1,106,331,148` B: `24,523` hadal ocean vOTUs) | **`24,519` distinct (`4` `DEC-27` repeats) staged** in `PHG2` (`redistributable: true`) |
| `PHG2` / `WRGV1` | `WRGV_vOTUs.fna` (`698,175,903` B: `16,854` wildlife/ruminant gut vOTUs) | **All `16,854` staged** in `PHG2` (`redistributable: true`) |
| `PHG2` / `GHV` | `GHV.fasta` (`438,243,039` B: `10,705` groundwater/karst phages) | **All `10,705` staged** in `PHG2` (`redistributable: true`) |
| `PHG2` / `PF_VLP1` | `PF_VLP_vOTUs.fasta` (`307,611,012` B: `9,963` permafrost VLP vOTUs) | **All `9,963` staged** in `PHG2` (`redistributable: true`) |
| `PHG2` / `MOPUP_MICRO` | `micro20261027_genomes.fasta` (`20,899,586` B: `4,041` Microviricetes ssDNA genomes) + `2` unrelayed protein `.fasta` files | **`3,925` distinct (`116` `DEC-27` repeats) staged** in `PHG2` (`redistributable: false`) |
| `PHG2` / `OILV1` | `Oil_viral_contigs.fasta` (`157,574,117` B: `3,886` oil-reservoir vOTUs) | **All `3,886` staged** in `PHG2` (`redistributable: true`) |
| `PHG2` / `PALEO_HELIUS` | `Heliusvirales.fna` (`49,211,741` B: `1,032` ancient/gut *Heliusvirales* genomes) | **`1,022` distinct (`10` `DEC-27` repeats) staged** in `PHG2` (`redistributable: false`) |
| `PHG2` / `GPB_PHAGE` | `102` CNGB `.fa.gz` public phage assemblies (`8,225,523` B, `CNP0004979`) | **`101` distinct (`1` `DEC-27` repeat; INSDC/CNGB untrimmed header-circular policy per `DEC-65`) staged** in `PHG2` (`redistributable: false`) |

---

## 3. Stages `EXT2A`, `EXT2B`, and `EXT2C`: Extreme-niche prokaryotic & co-binned viral cohorts (`DEC-59`, `DEC-60`, `DEC-65`, `DEC-80 (3)`, `DEC-84 (2)`, `DEC-88`, `DEC-95`)

Post-`skani` net-new bases across the `290,615` distinct `EXT2` genomes after exact `contig_uid` deduplication against the `75`-stage prefix (`S1..SYMPLNT1B`) measure **`81,912,234,741` bp (`81.912 Gbp > 80.0 Gbp`)**, deterministically balanced into three `<= 40 Gbp` net-new slices (`EXT2A`: `27,305,468,762` bp; `EXT2B`: `27,304,853,212` bp; `EXT2C`: `27,301,912,767` bp; *measured*, `ext2_stage_report.json`). Within every slice, `redistributable: true` (`ext2{a,b,c}_open.fna.gz`) and `redistributable: false` (`ext2{a,b,c}_restricted.fna.gz`) genomes are separated into distinct BGZF FASTA objects (`DEC-80 (3)`). `1` shared-contig genetic-code conflict (`GCA_043728765.1` and `GCA_043772005.1`, codes `11` vs `25` -> `25`) was resolved transitively under `DEC-27`.

| Metric | `EXT2A` | `EXT2B` | `EXT2C` | Label & source |
|---|---:|---:|---:|---|
| Distinct genomes (`genomes.json`) | **246,306** (`7,638` `prokaryote`, `238,668` `virus`; `160` circular) | **23,507** (`8,335` `prokaryote`, `15,172` `virus`; `192` circular) | **20,802** (`8,743` `prokaryote`, `12,059` `virus`; `804` circular) | *measured* (`wilkcomp02`, 2026-12-01, `ext2_stage_report.json`) |
| Subcohort distinct genome counts | `KERM1` 237,504; `ACIDO_SPG` 3,599; `DESERT_QAIDAM` 2,223; `MOS1` 918; `GXM1` 609; `NX2_EXTREME` 529; `DESERT_MONASH` 305; `CCZ1` 298; `TSV1_UK_PEATLAND` 150; `NX2_CAVE` 86; `FLHC1` 66; `PALEO_CALC1` 19 | `AMD_CPRV1` 15,000; `GFS1` 2,847; `ACIDO_SPG` 1,805; `CAVE_AERO1` 958; `SODA1` 716; `DESERT_MONASH` 702; `DESERT_QAIDAM` 518; `NGOM1` 310; `TSV1_UK_PEATLAND` 218; `CCZ1` 108; `NX2_EXTREME` 102; `GXM1` 90; `PALEO_CALC1` 82; `ATAC1` 34; `KERM1` 11; `FLHC1` 6 | `CCZ1` 11,742; `OIL1` 3,040; `NX2_CAVE` 1,791; `GXM1` 1,164; `DESERT_MONASH` 1,051; `ACIDO_SPG` 726; `DESERT_QAIDAM` 585; `NX2_EXTREME` 501; `TSV1_UK_PEATLAND` 92; `PALEO_CALC1` 62; `FLHC1` 35; `SUBSURF_WT29A` 13 | *measured* (`ext2_stage_report.json`) |
| Prokaryote genetic codes (`genetic_codes.tsv`) | `11`: 7,632; `25`: 5; `4`: 1 | `11`: 8,298; `25`: 36; `4`: 1 | `11`: 8,739; `25`: 3; `4`: 1 | *measured* (`ext2_stage_report.json`) |
| `DEC-65` exact `20..1,000` bp DTR trims (`dtr_trims.tsv`) | 1,157 (`1,159` raw before `DEC-27` repeats; `5` `> 1,000` bp kept linear) | 0 (`recorded in EXT2A`) | 0 (`recorded in EXT2A`) | *measured* (`ext2_stage_report.json`) |
| Deferred / left out / skipped | `6,464` conspecific in `EXT2_left_for_later.tsv.gz`; `47` in `left_out.tsv` (`32` `GFS1` euk/`>20 Mb`, `13` `MOS1` `>20 Mb`, `1` `AMD_CPRV1` `<5 kb` rollup, `1` `DESERT_MCMURDO` RAR5); `1,065` cross-realm viral skips in `skipped_records.tsv`; `28,788` in `skipped_members.tsv` | `0` (`recorded in EXT2A`) | `0` (`recorded in EXT2A`) | *measured* (`ext2_stage_report.json`) |
| `r232_status.tsv` counts (none cut) | `not_visible`: 246,306 | `not_in_r232`: 17,718; `in_both_gtdb_and_globdb_r232`: 3,192; `not_visible`: 2,043; `in_gtdb_r232_only`: 553; `in_globdb_r232_only`: 1 | `not_visible`: 20,802 | *measured* (`ext2_stage_report.json`) |
| `skani >= 96%` ANI / `>= 50%` AF hits (`ani_hits.tsv`, recorded not cut per `DEC-84 (2)`) | **578 of 7,638 prokaryotes** (`SEGC1B` 170, `SEGC1A` 152, `ARC2` 148, `GHM1` 65, `RMD1` 30, `WET1` 7, `SAG3` 3, `GBRMGD` 2, `NX1` 1) | **516 of 8,335 prokaryotes** (`SEGC1A` 138, `SEGC1B` 134, `ARC2` 89, `RMD1` 86, `GHM1` 37, `WET1` 15, `NX1` 12, `GBRMGD` 5) | **758 of 8,743 prokaryotes** (`ARC2` 265, `RMD1` 165, `GHM1` 119, `SEGC1A` 90, `SEGC1B` 85, `WET1` 25, `SAG3` 4, `GBRMGD` 3, `NX1` 2) | *measured* (`ext2_ani_all.json`) |
| `genome_input` rows | 2,877,364 | 4,328,291 | 3,168,058 | *measured* (`ext2_stage_report.json`) |
| Distinct contigs / distinct bases | 2,877,230 / 27,690,798,008 bp | 4,325,577 / 29,602,060,840 bp | 3,167,635 / 28,240,185,067 bp | *measured* (`ext2_stage_report.json`) |
| Held by earlier stages (exact `contig_uid`) | **26,727 contigs, 385,329,246 bp** (*derived* across `24` stages: `ARC2` 9,460, `JGIUG1` 8,372, `RMD1` 6,813, `LR3A` 783, `SYMPLNT1B` 357, `PL3` 332, `PROMGE1` 177, `LR2` 158, `MV1` 82, `GART1` 74, `GHM1` 36, `MV2` 13, `V2` 13, `DPN1` 12, `P2` 11, `SPX1` 7, `GRARE1` 6, `HOLOB1A` 5, `P3` 4, `P5` 4, `GRARE3` 3, `P4` 2, `SEGC1A` 2, `SEGC1B` 1) | **312,778 contigs, 2,297,207,628 bp** (*derived* across `34` stages: `GART1` 161,990, `GRARE3` 57,033, `RMD1` 30,049, `GART2` 29,305, `ARC2` 14,266, `GRARE2` 14,056, `HOLOB1A` 2,620, `G1` 699, `LR3A` 676, `LR2` 672, `P3` 417, `NX1` 288, `SEGC1B` 169, `HROM1` 153, `SYMPLNT1A` 98, `P2` 70, `GHM1` 67, `SEGC1A` 51, `SYM1` 15, `MV1` 14, `PL3` 11, `EXT2A` 10, `P6` 10, `JGIUG1` 9, `P4` 6, `PROMGE1` 5, `MV2` 4, `P5` 4, `PL2` 3, `LR1` 2, `SPX1` 2, `V2` 2, `DPN1` 1, `V3` 1) | **73,928 contigs, 938,272,300 bp** (*derived* across `23` stages: `RMD1` 54,808, `ARC2` 15,891, `SPX1` 960, `LR3A` 924, `GRARE2` 473, `GART1` 342, `GRARE3` 166, `DPN1` 136, `HROM1` 91, `EXT2B` 67, `GRARE1` 26, `G1` 22, `SYMPLNT1A` 5, `JGIUG1` 4, `V3` 4, `EXT2A` 2, `MGE1` 1, `MV1` 1, `MV2` 1, `PL3` 1, `SEGC1A` 1, `SEGC1B` 1, `SYMPLNT1B` 1) | *measured* (`ext2_stage_report.json`) |
| **Net-new contigs / net-new bases** | **2,850,503 contigs / 27,305,468,762 bp** (`27.305 Gbp <= 40 Gbp`, `DEPTH=called`, `CRISPR=yes`) | **4,012,799 contigs / 27,304,853,212 bp** (`27.305 Gbp <= 40 Gbp`, `DEPTH=called`, `CRISPR=yes`) | **3,093,707 contigs / 27,301,912,767 bp** (`27.302 Gbp <= 40 Gbp`, `DEPTH=called`, `CRISPR=yes`) | *measured* (`ext2_stage_report.json`) |
| `s2_check_inputs.py` (full byte pass) | `exit: 0`, `problems: []`, `kinds: ["prokaryote", "virus"]`, `codes: [4, 11, 25]` | `exit: 0`, `problems: []`, `kinds: ["prokaryote", "virus"]`, `codes: [4, 11, 25]` | `exit: 0`, `problems: []`, `kinds: ["prokaryote", "virus"]`, `codes: [4, 11, 25]` | *measured* (`ext2_stage_report.json`) |

---

## 4. Stage `PHG2`: Environmental DNA phage & virome cohorts (`DEC-59`, `DEC-60`, `DEC-65`, `DEC-80 (3)`, `DEC-84 (1)`, `DEC-88`, `DEC-95`)

Net-new bases across the `1,751,503` distinct `PHG2` viral genomes after exact `contig_uid` deduplication against the `78`-stage prefix (`S1..EXT2C`) measure **`32,783,645,711` bp (`32.784 Gbp <= 40 Gbp`)**, fitting cleanly in a single stage `PHG2.conf` (`DEPTH=called`, `GENECALL_MODE=gv-meta`, `CRISPR=yes`; *measured*, `phg2_stage_report.json`):
- **Input / `DEC-27` exact repeats / distinct genomes:** `1,752,177` qualifying input viral genomes, `674` `DEC-27` exact repeats (`TSV1` 350, `MOPUP_MICRO` 116, `DSV1` 109, `GSV1` 63, `TYMEFLIES_V` 15, `PALEO_HELIUS` 10, `RV1` 6, `HOVD` 4, `GPB_PHAGE` 1) -> **`1,751,503` distinct `kind="virus"` genomes** (`TYMEFLIES_V` 749,679; `RV1` 397,174; `GSVC` 224,572; `TSV1` 136,023; `DSV1` 84,114; `GSV1` 49,586; `CGVD` 39,380; `HOVD` 24,519; `WRGV1` 16,854; `GHV` 10,705; `PF_VLP1` 9,963; `MOPUP_MICRO` 3,925; `OILV1` 3,886; `PALEO_HELIUS` 1,022; `GPB_PHAGE` 101; *measured*).
- **`DEC-65` DTR & circularity breakdown:** `96,187` exact `20..1,000` bp DTR trims (`96,143` distinct circular genomes), `6,245` `||0_partial` viral contigs kept untrimmed linear, `137` `> 1,000` bp terminal repeats kept untrimmed linear, `59` low-complexity (`< 3` bases) repeats kept untrimmed linear, `102` public `GPB_PHAGE` assemblies kept untrimmed, `720,432` multi-contig vMAG bins kept untrimmed, and `1,433,797` linear single-contig vOTUs (*measured*, `phg2_stage_report.json`).
- **Viral genetic-code screen (`600` longest/jumbophage genomes across all `15` subcohorts, `40` per subcohort):** `535` code `11`, `56` code `15` (`GSVC` 34, `DSV1` 11, `RV1` 7, `CGVD` 2, `HOVD` 1, `WRGV1` 1), and `9` code `25` (`DSV1` `PRJNA925892` hydrothermal-vent vRhyme megaphages `520 kb`–`3.46 Mb` with `LLR_25` `1,322.4`–`10,363.5`, *measured*). `GENECALL_MODE=gv-meta` handles all four tables (`11, 4, 15` via `pyrodigal-gv` plus automatic code-25 LLR rescue in `biobox.l1.genecall`).
- **Contigs & earlier-stage ownership (`S1..EXT2C`):** `2,256,285` `genome_input` rows, `2,255,081` distinct contigs (`34,832,434,887` bp), **`57,140` contigs (`2,048,789,176` bp) held by `37` earlier stages** (`MV1` 30,048 [`1,088,854,381` bp], `V2` 12,336 [`538,284,978`], `MV2` 3,419 [`127,106,276`], `V3` 2,627 [`81,394,960`], `MVEUKV` 1,218 [`12,375,106`], `MIR2` 1,055 [`12,158,519`], `GV1` 1,041 [`16,405,337`], `V1` 963 [`33,564,388`], `S1` 754 [`5,764,756`], `HOLOB1B` 634 [`29,098,547`], `SAT1` 556 [`4,840,213`], `ARC2` 518 [`3,567,274`], `JGIUG1` 375 [`4,042,713`], `MGE2` 372 [`10,276,656`], `HOLOB1A` 291 [`12,993,574`], `H1` 222 [`56,862,374`], `PL3` 107 [`1,114,609`], `EXT2A` 87 [`1,242,684`], `SYMPLNT1B` 86 [`2,216,549`], `EXT2B` 78 [`1,283,247`], `PROMGE1` 69 [`2,053,398`], `RMD1` 41 [`477,599`], `LR3A` 40 [`461,765`], `DPN1` 36 [`171,809`], `EXT2C` 34 [`559,313`], `GART1` 33 [`447,973`], `G1` 17 [`219,044`], `GRARE1` 16 [`189,401`], `SEGC1B` 16 [`70,357`], `GRARE3` 11 [`211,549`], `SEGC1A` 11 [`106,672`], `SPX1` 8 [`102,767`], `GRARE2` 7 [`70,672`], `SYMPLNT1A` 7 [`110,941`], `GART2` 5 [`32,659`], `GV2` 1 [`8,048`], `P2` 1 [`48,068`]), leaving **`2,197,941` net-new contigs and `32,783,645,711` net-new bp (`32.784 Gbp`)**.
- **`s2_check_inputs.py`:** `exit: 0`, `problems: []`, `kinds: ["virus"]`, `gene_call_mode: {"virus": "gv-meta"}` (*measured*).

---

## 5. Staged files (`wilkcomp02` and `tower` mirror)

Every staged file on `/stor/scratch/Wilke/if2453/bio-box-staging/{EXT2A,EXT2B,EXT2C,PHG2}/` (`13` files total) is `>= 67,108,864` B (`AGENTS.md` §7.3; smallest is `PHG2/r232_status.tsv` at `196,528,674` B = `187.4 MiB`, *measured*). All byte counts and SHA-256 digests below are *measured* (`sha256sum` on `wilkcomp02` and `tower`, 2026-12-01).

### 5.1 `EXT2A` (`15` files, `9,156,983,493` B *derived*)

| File | Pod directory | Bytes (*measured*) | sha256 (*measured*) |
|---|---|---:|---|
| `ext2a_restricted.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/EXT2A/` | 6,306,190,595 | `b78390a3781184844ed16460f3c9072ad77060ae07ac2a9883a8ce9e7c2bcf3c` |
| `ext2a_open.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/EXT2A/` | 2,378,213,037 | `b0030c056a1f588ddec7296cfb71a45f5c64f89cbf47d8f075574c3e208219eb` |
| `records.tsv` | `/stor/scratch/Wilke/if2453/bio-box-staging/EXT2A/` | 300,146,539 | `4e5138d28bcf7df68d4577b1791cbabd90eabab33c6e55342a53071865fe3e70` |
| `genomes.json` | `/tmp/if2453/c92/meta/EXT2A/` | 141,818,990 | `c819859aca47ec72d7595657e71196ebb3d0abebe0a6206493efdbd28b40e312` |
| `r232_status.tsv` | `/tmp/if2453/c92/meta/EXT2A/` | 24,434,550 | `bc2c0ee54728292666a536aeb4ad6423550db23808f63749e15d7eddd7e744ae` |
| `skipped_members.tsv` | `/tmp/if2453/c92/meta/EXT2A/` | 4,498,808 | `dc0fcd9d385482098a6e62a56944fbc9941cd7374c474f52fb49141b30be7274` |
| `genetic_codes.tsv` | `/tmp/if2453/c92/meta/EXT2A/` | 1,076,721 | `48fdd3eb6fe28e666b028b0dbf0ec587341c4b69fca89060294a8e40ab6d49b6` |
| `EXT2_left_for_later.tsv.gz` | `/tmp/if2453/c92/meta/EXT2A/` | 228,844 | `8821e3e2e71edc532c2c0e7dae6aa56d4fa5ea2d10a14208e584b4f9433db117` |
| `dtr_trims.tsv` | `/tmp/if2453/c92/meta/EXT2A/` | 220,903 | `69356cb24eac4f649e4031f943af486716d6a0105389fe976355c73066f9f79c` |
| `skipped_records.tsv` | `/tmp/if2453/c92/meta/EXT2A/` | 109,657 | `3b8e092c2e14877ebc6dd8761cc55e9cd1d36293762ab873c0611b4d7c3ee4e6` |
| `ani_hits.tsv` | `/tmp/if2453/c92/meta/EXT2A/` | 34,104 | `f0430d1496c1794fa3b24606d20e966bf76c0e444917e80a1b0c8ed474464ec9` |
| `left_out.tsv` | `/tmp/if2453/c92/meta/EXT2A/` | 5,722 | `755c265402bf4a713a47daf88068b776f4c8e090f3016910e60d3cd4861bf805` |
| `objects_staging.json` | `/tmp/if2453/c92/meta/EXT2A/` | 1,896 | `1442f48caf932fcf8da77590c622a9935ea9d18ca026e3e8e473f5f892ef2ae9` |
| `objects.json` | `/tmp/if2453/c92/meta/EXT2A/` | 1,854 | `ac8b791b9f65b6e1436d43ff7e2af5d28ac4937ff8b45be253ea0380b59c58c4` |
| `ani_summary.json` | `/tmp/if2453/c92/meta/EXT2A/` | 1,273 | `0c0e38f04b9ea8d265bfbc56cf0fc793a97fbc0e575a1ff636e53ab0a5a68305` |

### 5.2 `EXT2B` (`14` files, `9,833,178,294` B *derived*)

| File | Pod directory | Bytes (*measured*) | sha256 (*measured*) |
|---|---|---:|---|
| `ext2b_open.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/EXT2B/` | 8,549,181,009 | `ade3ffc77c2e7ad67e126b727166ec7f8b15f1e2b5334839c17b27e9640506e7` |
| `ext2b_restricted.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/EXT2B/` | 644,030,088 | `eabc51b6ff9a34a59b748e00d82e37e48054a31a38a15ed121447ee71b12d58b` |
| `records.tsv` | `/stor/scratch/Wilke/if2453/bio-box-staging/EXT2B/` | 463,733,654 | `74b0760a451dbb6a61994be30b51f73d4d2277f596eb5d6a4ff237f793fb7963` |
| `genomes.json` | `/tmp/if2453/c92/meta/EXT2B/` | 171,674,122 | `1d92bd78b4b4e3028a0f48eb1cf7d7240851467ea0db099d9eefefdbca899ca0` |
| `r232_status.tsv` | `/tmp/if2453/c92/meta/EXT2B/` | 3,454,566 | `d3de214687d747feb389e6999fcef80f83c47f666455f9a9b44fdc2ddde4ef25` |
| `genetic_codes.tsv` | `/tmp/if2453/c92/meta/EXT2B/` | 1,064,442 | `31a851e54672cd0a5e81b80691b28d46b221e0274b57cc3fe53830ae6e4feb65` |
| `ani_hits.tsv` | `/tmp/if2453/c92/meta/EXT2B/` | 34,940 | `5625e84dcf74ba18df9139a4d0338d5e68436c09d6b939ae10af97f22b6dd0c2` |
| `objects_staging.json` | `/tmp/if2453/c92/meta/EXT2B/` | 1,896 | `ee6e7c381058fb110edbbfee6827c1fe41686bdaf26d472261a5d7d22110afc6` |
| `objects.json` | `/tmp/if2453/c92/meta/EXT2B/` | 1,854 | `4e176ee81fc8c19d9ddecbd63e325dc225e7233ce200eef5aa0ce93f988ffaff` |
| `ani_summary.json` | `/tmp/if2453/c92/meta/EXT2B/` | 1,514 | `0b7aa5660c7ae7d598d75f01aa02382d6fedf26d51588aeab6461a74b605c9f0` |
| `dtr_trims.tsv` | `/tmp/if2453/c92/meta/EXT2B/` | 95 | `d9fb415bd30636f72bb76bcf02aafec4a2f9833d962764015b4631d19f5ae1ab` |
| `skipped_records.tsv` | `/tmp/if2453/c92/meta/EXT2B/` | 40 | `e2544c4afac327302c4b86b51b7ebe6a8320ff1b94ce1ff6b678d601129605eb` |
| `left_out.tsv` | `/tmp/if2453/c92/meta/EXT2B/` | 37 | `e47d9ae2bff2674c8c9b3398476f9496dc451647d79455392640532d102882ca` |
| `skipped_members.tsv` | `/tmp/if2453/c92/meta/EXT2B/` | 37 | `194dda73414c3ce014dcc4639bb7995476a518f6e432b95113f33fd7b984bbf9` |

### 5.3 `EXT2C` (`14` files, `9,230,446,079` B *derived*)

| File | Pod directory | Bytes (*measured*) | sha256 (*measured*) |
|---|---|---:|---|
| `ext2c_open.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/EXT2C/` | 7,224,315,023 | `108e20373797d767bfa471d5809de732d9ceac69cf21a53c498e16816e4d49ff` |
| `ext2c_restricted.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/EXT2C/` | 1,539,202,070 | `d55bc3471e60cbe9db51dbc5da2b48e47bf038dc6365b5d39c34b376574e4778` |
| `records.tsv` | `/stor/scratch/Wilke/if2453/bio-box-staging/EXT2C/` | 337,148,477 | `f3dbed1890ac83908a144308ecc54c0883f4eae2ce6e63b7379306fa04e57ea3` |
| `genomes.json` | `/tmp/if2453/c92/meta/EXT2C/` | 126,128,791 | `0ec9cb003f81ba8505d425cb14018d4379f981a7424200f4872dc9bb0c6a3fff` |
| `r232_status.tsv` | `/tmp/if2453/c92/meta/EXT2C/` | 2,730,781 | `4df000c905459b8abe59893331ca63d9758232f93ca26c7181058e051c2960b3` |
| `genetic_codes.tsv` | `/tmp/if2453/c92/meta/EXT2C/` | 864,286 | `8adf05295eec915658d168b95ad74c605dffb0e52eff27db0d0ed99d4b3d58eb` |
| `ani_hits.tsv` | `/tmp/if2453/c92/meta/EXT2C/` | 51,161 | `eb08c80ebbed056e6be0e95660be4f20e19f8ae729a34122acc0b2c6a5b2e0fe` |
| `objects_staging.json` | `/tmp/if2453/c92/meta/EXT2C/` | 1,896 | `05c8522d1a9586a51fe1b40629ce5b86afe8ca1f10e0098509e9a3cd40357aa0` |
| `objects.json` | `/tmp/if2453/c92/meta/EXT2C/` | 1,854 | `081c70535424b55334f991dc3122661499f02993e65a8f50b8f9b34102760bb4` |
| `ani_summary.json` | `/tmp/if2453/c92/meta/EXT2C/` | 1,531 | `081b60d7d93e6d271b4d078769bb2491f03c4d845d6deb6d6127bfb80639e480` |
| `dtr_trims.tsv` | `/tmp/if2453/c92/meta/EXT2C/` | 95 | `d9fb415bd30636f72bb76bcf02aafec4a2f9833d962764015b4631d19f5ae1ab` |
| `skipped_records.tsv` | `/tmp/if2453/c92/meta/EXT2C/` | 40 | `e2544c4afac327302c4b86b51b7ebe6a8320ff1b94ce1ff6b678d601129605eb` |
| `left_out.tsv` | `/tmp/if2453/c92/meta/EXT2C/` | 37 | `e47d9ae2bff2674c8c9b3398476f9496dc451647d79455392640532d102882ca` |
| `skipped_members.tsv` | `/tmp/if2453/c92/meta/EXT2C/` | 37 | `194dda73414c3ce014dcc4639bb7995476a518f6e432b95113f33fd7b984bbf9` |

### 5.4 `PHG2` (`13` files, `11,384,772,844` B *derived*)

| File | Pod directory | Bytes (*measured*) | sha256 (*measured*) |
|---|---|---:|---|
| `phg2_open.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/PHG2/` | 7,207,051,079 | `8c0e20bb5156162bfee41f5a57e9239c8e3eef2b77fc5795a472c6143c1bb3e1` |
| `phg2_restricted.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/PHG2/` | 3,402,863,154 | `46333261af3a343c61bbf137431458520d406bd94fbfb2b201a5ba9464fee3c3` |
| `records.tsv` | `/stor/scratch/Wilke/if2453/bio-box-staging/PHG2/` | 244,007,149 | `4972aecbb6e75c29b33b311c13d5581d81b60a9549b65a921314112b4d2b4e68` |
| `r232_status.tsv` | `/stor/scratch/Wilke/if2453/bio-box-staging/PHG2/` | 196,528,674 | `7cc3706583a98915bd3c625d47f42b587c7be8fc832aa81be7db552d0de1e85f` |
| `genomes.json` | `/tmp/if2453/c92/meta/PHG2/` | 302,309,627 | `b071d4a7c7cc4d3679e226549061650a243e9deacb1b99521606f349c3b88e21` |
| `PHG2_left_for_later.tsv.gz` | `/tmp/if2453/c92/meta/PHG2/` | 17,996,937 | `5a998e9f53df77437fe59df152f19c8d48c69bfa795b65d4853f81e5a85f67ee` |
| `dtr_trims.tsv` | `/tmp/if2453/c92/meta/PHG2/` | 14,008,422 | `6a593e6f99b2dd4f1f191f6f34e1ad46038298309439e6dcdecb1f68f8ca57b3` |
| `skipped_members.tsv` | `/tmp/if2453/c92/meta/PHG2/` | 4,170 | `6ef822b37166fd783beeca60e3ec1340233c41e5c77f7572eebcbe47361b272a` |
| `objects_staging.json` | `/tmp/if2453/c92/meta/PHG2/` | 1,657 | `f7e9e82ff424376d01b1bfc5392c20ea4b3219a6e28f6d0a9485612da4471c3c` |
| `objects.json` | `/tmp/if2453/c92/meta/PHG2/` | 1,615 | `7a3929ed35c76fb591d838cc9f4688430c7ee919205576ea498c9f90e190deec` |
| `left_out.tsv` | `/tmp/if2453/c92/meta/PHG2/` | 218 | `95f1479c18f1b045404f1bd1c50ae8e98afed7be683977057f635500ade99c19` |
| `genetic_codes.tsv` | `/tmp/if2453/c92/meta/PHG2/` | 102 | `630f2154fea63cc0aafa8bf6a9769b7f3154bbf26bbfef9498d0e4cddf264fd5` |
| `skipped_records.tsv` | `/tmp/if2453/c92/meta/PHG2/` | 40 | `e2544c4afac327302c4b86b51b7ebe6a8320ff1b94ce1ff6b678d601129605eb` |

### 5.5 Mirror to `tower` (`DEC-88 (1)`)

Mirrored sequentially (`scripts/orchestrator/relay_to_tower.sh --dry-run --streams 1` then `--streams 1`, strictly one stream at a time after checking `0` active `relay_to_*` / `.partial` writes and `tower` load) to `tower:/mnt/user/research-bulk/bio-box/sources/{EXT2A,EXT2B,EXT2C,PHG2}/`:
- `sources/EXT2A/SHA256SUMS`: **`15` verified lines** (`9,156,983,493` B *derived*, `0` failed; sha256 `47dce483fbe813ad730ba3be76947aa4914261dff25aa2caad95a4eb0a391c58`, *measured*, `tower`, 2026-12-01, `sha256sum /mnt/user/research-bulk/bio-box/sources/EXT2A/SHA256SUMS`).
- `sources/EXT2B/SHA256SUMS`: **`14` verified lines** (`9,833,178,294` B *derived*, `0` failed; sha256 `bcc5d3113adc835db1733c8d2b10fa2714cc75313aaa6e3e28f94bc28f8bd77d`, *measured*, `tower`, 2026-12-01, `sha256sum /mnt/user/research-bulk/bio-box/sources/EXT2B/SHA256SUMS`).
- `sources/EXT2C/SHA256SUMS`: **`14` verified lines** (`9,230,446,079` B *derived*, `0` failed; sha256 `9a4f23374270c26967346ac796ff8d63c53ae2c1d258c8c0f5ce317595631b47`, *measured*, `tower`, 2026-12-01, `sha256sum /mnt/user/research-bulk/bio-box/sources/EXT2C/SHA256SUMS`).
- `sources/PHG2/SHA256SUMS`: **`13` verified lines** (`11,384,772,844` B *derived*, `0` failed; sha256 `6f31b1741ee30aa36a69cf59e6fc4492242824aa8f70eb17907b4b4d2d8658a6`, *measured*, `tower`, 2026-12-01, `sha256sum /mnt/user/research-bulk/bio-box/sources/PHG2/SHA256SUMS`).

---

## 6. Summary across all four `r26.12.2` stages

| Stage | Genomes | Distinct contigs | Distinct bp | Net-new bp (after 75..78 stages) | Depth & kinds | r232 / ANI status | Deferred / left out / skipped |
|---|---:|---:|---:|---:|---|---|---|
| `EXT2A` | 246,306 | 2,877,230 | 27,690,798,008 | 27,305,468,762 | `called`, `prokaryote` (`11/4/25`), `virus` (`gv-meta`) | `246,306` `not_visible`; `578` `skani >= 96%` hits | `6,464` conspecific in `EXT2_left_for_later.tsv.gz`; `47` in `left_out.tsv` (`45` euk/`>20 Mb`, `1` `<5 kb` unbinned, `1` RAR5); `1,065` realm skips |
| `EXT2B` | 23,507 | 4,325,577 | 29,602,060,840 | 27,304,853,212 | `called`, `prokaryote` (`11/4/25`), `virus` (`gv-meta`) | `3,746` in R232, `17,718` `not_in_r232`, `2,043` `not_visible`; `516` `skani >= 96%` hits | `73` cohort `DEC-27` exact repeats |
| `EXT2C` | 20,802 | 3,167,635 | 28,240,185,067 | 27,301,912,767 | `called`, `prokaryote` (`11/4/25`), `virus` (`gv-meta`) | `20,802` `not_visible`; `758` `skani >= 96%` hits | |
| `PHG2` | 1,751,503 | 2,255,081 | 34,832,434,887 | 32,783,645,711 | `called`, `virus` (`GENECALL_MODE=gv-meta`, `11/4/15/25`) | `1,751,503` `not_visible` (`virus`) | `1,124,991` (`557,706` `TYMEFLIES_V` + `567,285` `GSV1`) in `PHG2_left_for_later.tsv.gz`; `1` `GSV1` `'X'` in `left_out.tsv`; `674` `DEC-27` repeats |
| **Total** (*derived*) | **2,042,118** | **12,625,523** (per-stage sum; `12,154,950` net-new) | **120,365,478,802** (per-stage sum) | **114,695,880,452** (`114.696 Gbp`) | | | `1,131,455` conspecific/unverified deferred; `48` left out; `1,065` cross-realm contigs skipped; `747` `DEC-27` repeats |

---

## 7. Pod compute & verification gates

All pod work ran at `nice -n 19` inside `/stor/home/if2453/bio-box/images/bio-box-test_faec1f4.sif` (`MemoryMax=32G`, `MemorySwapMax=0`, `CPUQuota=400%`, strictly `<= 4` threads and `<= 1` `c92-*` unit at a time alongside `r26.11.4` release-train cutting), checking `/tmp/if2453/r10/root/STOP` and `/tmp/if2453/c92/STOP` absence before every launch:
- `c92-ext2-derep`: bounded `2,500`-genome batch `skani sketch` + `skani triangle -E --min-af 50` across `25,051` candidate prokaryotic MAGs (`412.9` CPU-s `skani triangle`, *measured*, `ext2_derep_summary.json`).
- `c92-ext2-stage` & `c92-phg2-stage`: bounded disk-spooled staging (`records.spool` with `posix_fadvise(POSIX_FADV_DONTNEED)` eviction), parallel deterministic `BgzfStreamWriter` (`65,280`-byte BGZF blocks across recycled `max_tasks_per_child=400` workers so every OS process stayed well under `100` CPU-min, `<< 300` CPU-min cap; `8,382,040 KB` = `7.99 GiB` RSS on `EXT2`, `6,283,368 KB` = `5.99 GiB` RSS on `PHG2`, *measured* via `ps`), and full `s2_check_inputs.py` byte verification (`exit: 0`, `problems: []` on all `4` stages).
- `c92-ext2-ani` & `c92-patch-nx1`: `skani >= 96%` ANI / `>= 50%` AF screening of all `24,716` staged prokaryotic genomes against `9` reference stages (`NX1`, `SAG3`, `WET1`, `RMD1`, `GBRMGD`, `ARC2`, `GHM1`, `SEGC1A`, `SEGC1B`; *measured*, `ext2_ani_all.json`).
- `stage_est.py conf` on `EXT2A.conf`, `EXT2B.conf`, `EXT2C.conf`, and `PHG2.conf`: all four exit `0` (*measured*).
- `tests/r1/test_c92_ext2_phg2_inputs.py`, `tests/r1/test_r27_december_release_names.py`, `tests/r1/test_r232_index.py`, and `tests/r0` on `wilkcomp02`: `test_c92_ext2_phg2_inputs.py` failed first (`FileNotFoundError` before `c92_ext2_phg2_inputs.py` existed), then passed 100% under both normal `PATH` and `PATH=/usr/bin:/bin` (*measured*).
