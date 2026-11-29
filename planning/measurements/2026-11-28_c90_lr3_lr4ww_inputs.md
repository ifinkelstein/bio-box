# Staging `tower`-landed `r26.12.2` long-read environmental (`LR3A`, `LR3B`) and wastewater (`LR4WWA`, `LR4WWB`, `LR4WWC`) cohorts on `wilkcomp02` (card C-90, DEC-59, DEC-60 (1), DEC-65, DEC-70, DEC-80, DEC-84 (2), DEC-88, DEC-95)

- **Date and hosts:** 2026-11-28 and 2026-11-29, `wilkcomp02` and `tower`. Every number carries a label (`AGENTS.md` §6): *measured* (on the named host, 2026-11-28 or 2026-11-29, by the command or file named), *derived* (formula and inputs), or *estimate* (source). Release names follow `DEC-95` (`2026-11-29`: `r26.12.1` for the `24`-stage `GRARE1..GBRMGD` cohort and `r26.12.2` for this cohort).
- **Script, tests, and templates:** `scripts/stress/build_stage_pod/c90_lr3_lr4ww_inputs.py` (`census`, `lr3-stage`, `midas-reps`, `lr2-containment`, `lr4ww-stage`, `stage-ani`); `tests/r1/test_c90_lr3_lr4ww_inputs.py`; templates `scripts/stress/build_stage_pod/stages/templates/{LR3A,LR3B,LR4WWA,LR4WWB,LR4WWC}.conf`.
- **Read only:** `tower:/mnt/user/research-bulk/bio-box/sources_incoming/{batch5_proks/EMERGE,LR_COMPOST,LR_ARC,LR_REVIO,batch6_longread_sags/{RHIZO_HIFI,WWB_HIC},SOIL_TBP_ONT,SCHONBUCH_ONT,MLW_CMAG,BBMO_HIFI,EMCG_MAR,MIDAS_LR,MFD_LR,WWV1,batch6b_ncbi/WWB_HIC}/`, `/tmp/if2453/c66/LR2/EMERGE_v2_novel_for_LR3.tsv.gz` (`16,099` novel Stordalen Mire MAG rows, *measured*), the pod data root `/tmp/if2453/r10/root` (`13` stages `S1..SPX1`), `/tmp/if2453/s2/inputs/` (`19` `r26.11.4` stages `V2..GART2`), the `24` staged `r26.12.1` stages (`GRARE1..GBRMGD`), the `6` merged `r26.12.2` prior stages (`O4`, `GV2`, `HROM1` under `/tmp/if2453/c86/meta/`, `JGIUG1` under `/tmp/if2453/c87/meta/`, `PROMGE1`, `BBSAG1` under `/tmp/if2453/c89/meta/`), card `C-74`'s index `/tmp/if2453/c74/index/`, and card `C-75`'s archaeal references (`/stor/scratch/Wilke/if2453/bio-box-staging/GRARE/globdb_r226_archaea.fna.gz`, `/tmp/if2453/c75/meta/archaea/archaea_list.tsv`). Nothing was written to `/tmp/if2453/r10/root`, `/tmp/if2453/s2/inputs/`, or `tower`'s `sources_incoming/`; nothing on `/stor` or `tower` was deleted or overwritten.
- **Written (`AGENTS.md` §7.3 `64 MiB` floor strictly enforced):** raw downloads and staged FASTA / `records.tsv` files `>= 67,108,864` B (`64 MiB`) under `/stor/scratch/Wilke/if2453/bio-box-staging/{LR3A,LR3B,LR4WWA,LR4WWB,LR4WWC}/` (`8` staged files on `/stor`, smallest `158,130,616` B on `LR3A/records.tsv`, *measured* via `lr3_stage_report.json` and `lr4ww_stage_report.json`); metadata files `< 64 MiB` (plus stage `genomes.json` files) under `/tmp/if2453/c90/meta/{LR3A,LR3B,LR4WWA,LR4WWB,LR4WWC}/`; mirrored gently (`--streams 1`, `--dry-run` first, sequential when `pgrep -fl relay_to_` was empty) to `tower:/mnt/user/research-bulk/bio-box/sources/{LR3A,LR3B,LR4WWA,LR4WWB,LR4WWC}/`. All temporary `/tmp/if2453/c90/{dl,work}` scratch was removed immediately after each stage and ANI check completed (`206 GiB` free on `/tmp/if2453`, *measured*, `df -h /tmp/if2453`).

---

## 1. Orchestrating-session scoping decisions (`DEC-59`, `DEC-70`, `DEC-88`) & gentle single-stream relay

Before relaying raw archives, read-only `tower` inspection (`stat`, `head`, `SHA256SUMS`) showed that raw DNA across `LR3` (`~135 Gbp` *estimate* before filtering) and `LR4WW` (`~133 Gbp` *estimate* before species-rep selection) exceeded single `40 Gbp` stages by `> 20%`, and `53,713,435,375` B (`53.713 GB`, *derived*) of `tower` files were verified non-genome tables/proteomes or redundant raw co-assemblies of already-binned samples. On 2026-11-29 (`01:16Z`), the **orchestrating session** (not the PI), acting under `DEC-59`, `DEC-70`, and `DEC-88`, resolved all three scoping choices:

1. **`LR3` (`Option A1` -> `LR3A.conf` + `LR3B.conf`, `<= 40 Gbp` each):** stage `100%` of all `9` genuine long-read HiFi/ONT MAG/SAG/isolate cohorts (`LR_COMPOST` `5,598` MQ/HQ ONT MAGs, `RHIZO_HIFI` `4,032` ANI95 species reps, `SCHONBUCH_ONT` `837` MAGs, `MLW_CMAG` `986` cMAGs + `47` circular-contig assemblies, `SOIL_TBP_ONT` `563` contiguous ONT MAGs + `31` soil isolate FASTAs skipping antiSMASH `338_NRPS_assemblies.zip`, `LR_REVIO` `447` LR + `141` SR MAGs, `LR_ARC` `500` MAGs, `EMCG_MAR` keeping `vSAGs.zip` `kind="virus"` vs prokaryote `cSAGs.zip`/`emSAGs.zip`, and `BBMO_HIFI` `30` HiFi MAGs) **plus** all novel HQ and long-read MQ `EMERGE` MAGs (`5,887` MAGs staged from `EMERGE_v2_novel_for_LR3.tsv.gz`: `5,883` MIMAG HQ [`completeness >= 90.0`, `contamination < 5.0`] + `4` PacBio/long-read MQ; `10,212` short-read Illumina MQ `EMERGE` MAGs and `2,473` non-rep `RHIZO_HIFI` strain MAGs recorded in `LR3_left_for_later.tsv.gz`; redundant unbinned co-assemblies `LR_COMPOST/contigs.fasta.gz` and `LR_ARC` `metaFlye_assembly.fasta` / `hifiasm-meta_assembly.fasta` recorded in `left_out.tsv` and `skipped_members.tsv`).
2. **`LR4WW` (`LR4WWA.conf` + `LR4WWB.conf` + `LR4WWC.conf`, `<= 40 Gbp` each):** select `1` best HQ representative per `95%`-ANI species within each `gtdb_genus` of `MIDAS_LR` (`3,868` species reps staged across `277` genera, `6,103` non-rep conspecific HQ strain MAGs recorded in `LR4WW_left_for_later.tsv.gz`), keep all `15,640` species-dereplicated `MFD_LR` long-read MAGs (`0` `skani >= 99.5%` ANI / `>= 95%` query AF containment duplicates against `LR2` + `MIDAS_LR` reps, *measured*), stage `WWV1` DNA (`AS_MAGs.fa` grouped by `<Sample>_bin_<N>` as `kind="prokaryote"` + `AS_vOTUs.fa` as `kind="virus"`, holding all `21,015` `WVDB_v1.0.fasta` RNA viral records in `left_out.tsv` for card `C-50`), and stage `WWB_HIC` (`525` `PRJNA974210` proximity-guided MAGs kept whole + `>= 5,000 bp` contigs of the `27` unbinned `PRJNA1295499` HiFi wastewater metagenomes under `DEC-60 (1)`).
3. **Relay optimization (`DEC-88`):** omit the `18` verified non-genome files and deferred raw co-assemblies (`9` in `LR3` totaling `35,862,395,278` B + `9` in `LR4WW` totaling `17,851,040,097` B = `53,713,435,375` B *derived*) from `relay_to_pod.sh` manifests and record their exact `tower` filenames, byte sizes, SHA-256 digests, and reasons in `unrelayed_{lr3,lr4ww}.tsv` -> `skipped_members.tsv` / `left_out.tsv`.

Before every `relay_to_pod.sh` call, verified `pgrep -fl relay_to_` (`0` active relays, *measured*), ran `--dry-run --streams 1` first, and relayed strictly `--streams 1` (`>= 67,108,864` B to `/stor/scratch/Wilke/if2453/bio-box-staging/<STAGE>/dl/`, `< 67,108,864` B to `/tmp/if2453/c90/dl/<STAGE>/`):
- **`LR3` (`14` relay lists, `49` files):** `60,992,223,286` B (`60.992 GB`, *derived* sum; *measured*, `wilkcomp02`, 2026-11-28), `49` verified, `0` failed (`16.36–25.55 MB/s`, *measured*).
- **`LR4WW` (`8` relay lists, `561` files):** `50,633,688,735` B (`50.634 GB`, *derived* sum; *measured*, `wilkcomp02`, 2026-11-28), `561` verified, `0` failed (`19.62–21.45 MB/s`, *measured*).

---

## 2. Raw archive census & cohort verification (`STAGING_WORKER_RULES.md`)

Inspected every relayed archive and flatfile on `wilkcomp02` by magic bytes (`gzip`, `zip`, `tar`, `fasta`, `text`), member paths, macOS `__MACOSX`/`._*` forks, and IUPAC nucleotide alphabet (`c90_lr3_lr4ww_inputs.py census` -> `/tmp/if2453/c90/meta/{lr3_census.json,lr4ww_census.json}`, *measured*, `wilkcomp02`, 2026-11-28 and 2026-11-29):

| Cohort / subcohort | Raw contents (*measured*) | What enters staging vs deferred / left out / skipped |
|---|---|---|
| `LR3` / `EMERGE` | `Emerge_MAGs_v2.tar.gz` (`41,784,272,395` B, `gzip` tar): `36,419` DNA `.fna` members (`11,910,009` records, `134,237,772,852` bp = `134.238 Gbp` *derived*, `0` non-IUPAC), `6` directories, `7` non-FASTA entries; `EMERGE_v2_novel_for_LR3.tsv.gz` lists `16,099` novel MAGs (`5,883` MIMAG HQ [`completeness >= 90.0`, `contamination < 5.0`] + `4` long-read MQ + `10,212` Illumina MQ); `metadata_MAGs_v2_EMERGE.tsv` (`61,080,286` B on `tower`) | **`5,887` novel HQ + long-read MQ MAGs ingested** (`5,598` unique after `289` exact `DEC-27` repeats within `EMERGE`); **`10,212` Illumina MQ novel MAGs recorded in `LR3_left_for_later.tsv.gz`** (`emerge_v2_illumina_mq_deferred`); `20,320` non-allow-listed `LR2`-redundant MAGs skipped; `metadata_MAGs_v2_EMERGE.tsv` + `7` tar non-FASTA entries recorded in `skipped_members.tsv` |
| `LR3` / `LR_COMPOST` | `genomes_MQplus.tar.gz` (`6,138,174,422` B): `5,598` ONT MAGs (`60,912` DNA records, `20,464,999,177` bp); `checkm2.quality_report.tsv` (`9,451` rows = `5,598` MQ/HQ + `3,853` LQ); `gtdbtk_r220.summary.tsv`; `contigs.fasta.gz` (`17,140,020,923` B on `tower`) | **all `5,598` MQ/HQ ONT MAGs staged** in `lr3a_compost.fna.gz` (`redistributable: false` under `DEC-80 (3)`); **`3,853` LQ bins** (`lr_compost_low_quality_excluded`) and **`contigs.fasta.gz`** (`lr_compost_redundant_unbinned_coassembly_deferred`) recorded in `left_out.tsv` |
| `LR3` / `LR_ARC` | `MAGs_sequences.zip` (`446,157,591` B): `500` HiFi/ONT MAGs (`31,688` DNA records, `1,495,538,257` bp); on `tower`: `metaFlye_assembly.fasta` (`6,557,772,453` B), `hifiasm-meta_assembly.fasta` (`11,656,071,951` B), `2` `.xlsx` + `1` `.docx` | **all `500` MAGs staged** (`336` in `LR3A`, `164` in `LR3B`); `2` redundant co-assemblies recorded in `left_out.tsv` and `skipped_members.tsv`; `3` `.xlsx`/`.docx` files recorded in `skipped_members.tsv` |
| `LR3` / `LR_REVIO` | `447_LR_MAGs.tar.gz` (`461,232,685` B: `447` MAGs, `1,148` records, `1,315,244,335` bp) + `141_SR_MAGs.tar.gz` (`177,684,625` B: `141` MAGs, `42,882` records, `501,335,226` bp) | **all `588` MAGs (`447` LR + `141` SR) staged** in `LR3B` |
| `LR3` / `RHIZO_HIFI` | `2-03_bacterial_MAGs_6505_by_sample.tar.gz` (`7,732,536,056` B: `6,505` HiFi MAGs, `71,656` records, `25,222,831,060` bp) + `4-03_ani95_representative_metadata.tsv` (`4,032` ANI95 species reps) + `2-02_mag_metadata.tsv` (`6,505` rows) | **all `4,032` ANI95 species-rep HiFi MAGs staged** in `LR3B`; **`2,473` non-rep conspecific strain MAGs recorded in `LR3_left_for_later.tsv.gz`** (`rhizo_hifi_nonrep_strain`) |
| `LR3` / `SOIL_TBP_ONT` | `563_contiguous_metagenomic_genomes.tar.gz` (`744,074,135` B: `563` single-contig ONT MAGs, `2,442,943,992` bp) + `genomes_of_30_isolates.tar.gz` (`55,390,227` B: `31` isolate `.fna` files, `38` records, `180,631,569` bp); on `tower`: `338_NRPS_assemblies.zip` (`441,415,013` B antiSMASH HTML/GBK) | **all `594` DNA assemblies (`563` contiguous MAGs + `31` isolate assemblies) staged** in `LR3B`; antiSMASH `338_NRPS_assemblies.zip` recorded in `skipped_members.tsv` (`antismash_bgc_html_gbk_not_whole_genome`) |
| `LR3` / `SCHONBUCH_ONT` | `MAGs.zip` (`1,635,060,683` B): `837` forest-soil ONT MAGs (`55,974` records, `5,133,367,640` bp) + `Ultra_Deep_Soil_MAGs.xlsx` (`90,961` B on `tower`) | **all `837` ONT MAGs staged** in `LR3B`; `.xlsx` recorded in `skipped_members.tsv` |
| `LR3` / `MLW_CMAG` | `fasta_986_cMAGs_.taz.gz` (`890,469,751` B: `986` cMAGs, `2,887,313,212` bp + `911` `._*` macOS forks) + `Hsap_circ_contigs_47_assemblies.tar` (`871,080,359` B, `gzip`-compressed tar caught by `magic_format`: `47` files, `4,884` circular contigs, `2,841,337,548` bp) + `Table_S8_MAG_list.csv` + `Table_S30_virus_contig_metadata.csv` | **`5,030` distinct circular cMAGs & contigs staged** in `LR3B` after collapsing `840` exact `DEC-27` duplicates between `fasta_986_cMAGs_.taz.gz` and `Hsap_circ_contigs_47_assemblies.tar` (`1,210` standalone viral circular contigs typed `kind="virus"` via `Table_S30`, `3,820` `kind="prokaryote"`); `911` `macosx` entries + `2` CSVs recorded in `skipped_members.tsv` |
| `LR3` / `BBMO_HIFI` | `30` `.fa` files (`65,163,999` B *derived*, `63,914,984` bp across `122` records) | **all `30` marine HiFi MAGs staged** in `LR3B` (`8` closed circular) |
| `LR3` / `EMCG_MAR` | `cSAGs.zip` (`66,528,901` B: `260` SAGs, `13,721` records, `229,384,068` bp + `260` `macosx`), `emSAGs.zip` (`27,071,396` B: `2,037` SAGs, `20,493` records, `86,153,959` bp + `2,037` `macosx`), `vSAGs.zip` (`4,569,614` B: `190` viral SAGs, `1,409` records, `15,257,528` bp + `190` `macosx`) | **all `2,487` marine SAGs staged** in `LR3B` (`2,297` `cSAG`/`emSAG` `kind="prokaryote"` + `190` `vSAG` `kind="virus"`, `0` exact repeats); `2,487` `macosx` entries recorded in `skipped_members.tsv` |
| `LR4WW` / `MIDAS_LR` | `midas_core_genera_hqmag.tar.gz` (`13,639,211,486` B): `9,971` HQ MAGs (`128,825` records, `44,369,230,395` bp = `44.369 Gbp` *derived*) + `midas_core_genera_hqmag_summary.tsv` (`277` genera); on `tower`: `midas_core_genera_hqmag_proteins.faa` (`14,812,267,401` B) + `2` KEGG TSVs (`2,469,495,538` B *derived*) | **`3,868` `95%`-ANI species-rep HQ MAGs staged** in `LR4WWA` (`select_midas_species_reps`, `skani triangle -E -t 8 --min-af 50` within multi-species genera); **`6,103` non-rep conspecific HQ strain MAGs recorded in `LR4WW_left_for_later.tsv.gz`**; `.faa` + `3` TSVs recorded in `skipped_members.tsv` |
| `LR4WW` / `MFD_LR` | `MFD-LR-drep.tar.gz` (`20,792,044,056` B): `15,640` Danish habitat species-rep ONT/HiFi MAGs (`482,703` records, `67,535,600,025` bp = `67.536 Gbp` *derived*; `2.13%` above `C-84`'s `15,314` *estimate*, well within `20%`) | **`lr2-containment` (`skani dist` vs `47,930` `LR2` + `MIDAS_LR` reps, `1,688.5` CPU-s *measured*) found `0` `>= 99.5%` ANI & `>= 95%` query AF containment duplicates** (`43` `>= 96%` ANI matches recorded in `lr4ww_containment/ani96_hits.tsv`); **all `15,640` MAGs staged** (`3,765` in `LR4WWA`, `7,958` in `LR4WWB`, `3,917` in `LR4WWC`) |
| `LR4WW` / `WWV1` | `AS_MAGs.fa` (`12,034,337,742` B: `1,714,679` records across `3,925` `<Sample>_bin_<N>` prokaryotic MAGs, `11,592,034,798` bp), `AS_vOTUs.fa` (`1,043,217,624` B: `85,114` DNA viral vOTUs, `1,007,215,942` bp), `WVDB_v1.0.fasta` (`98,081,755` B: `21,015` RNA viral records, `95,727,254` bp) + `WVDB_v1.0_annotations.tsv` (`20,671` `Riboviria` + `344` minor/unclassified); on `tower`: `AS_vPCs.fa` (`412,048,649` B AA), `RdRp_ABC_v1.faa` (`82,903,713` B), `RdRp_CAB_v1.faa` (`929,147` B), `2` `.xlsx` | **`3,925` `AS_MAGs` (`kind="prokaryote"`) and `85,011` unique `AS_vOTUs` (`kind="virus"`, after `103` exact `DEC-27` repeats) staged** in `LR4WWC`; **all `21,015` `WVDB_v1.0.fasta` records held in `left_out.tsv` (`wwv1_rna_virus_for_c50`)** for card `C-50`; `3` protein FASTAs + `3` tables recorded in `skipped_members.tsv` |
| `LR4WW` / `WWB_HIC` | `552` INSDC `.fna.gz` assemblies (`3,115,982,175` B *derived* across `18` `>= 64 MiB` + `534` `< 64 MiB` files): `MANIFEST_WWB_HIC_PRJNA974210.tsv` (`525` proximity-guided wastewater MAGs) + `MANIFEST_WWB_HIC_PRJNA1295499.tsv` (`27` unbinned HiFi wastewater metagenomes, `3,300,345` total contigs *derived*); on `tower`: `ALL_CITIES_anonymized.csv` (`69,713,703` B) | **all `525` `PRJNA974210` MAGs kept whole** (`DEC-60 (1)`) + **`207,498` unique `>= 5,000 bp` contigs** (`219,248` ingested minus `11,750` exact `DEC-27` repeats across replicate runs such as `GCA_054403615.1` / `GCA_054403635.1`) from `PRJNA1295499` staged in `LR4WWC`; **`3,080,572` `< 5,000 bp` unbinned metagenome contigs (`5,479,575,005` bp) dropped under `DEC-60 (1)`** and summarized in `left_out.tsv`; CSV recorded in `skipped_members.tsv` |

---

## 3. Stages `LR3A` and `LR3B`: Long-read environmental, compost, permafrost, soil, and marine SAG cohorts (`DEC-65`, `DEC-80 (3)`, `DEC-84 (2)`, `DEC-88`)

**Rules (`stage_lr3` & `stage_ani`):**
- Non-INSDC single-contig circular/DTR candidates apply `DEC-65 (1)`/`(3)` (`20..1,000` bp exact DTR trimmed once and marked circular: `180` `exact` DTRs [`177` in unique kept genomes removing `50,742` bp *derived*: `8` / `2,609` bp in `LR3A`, `169` / `48,133` bp in `LR3B`], `994` `partial`, `342` `long` kept linear, *measured*, `lr3_stage_report.json`).
- Cohort-wide exact `genome_uid` deduplication (`DEC-27`) collapsed `1,129` exact duplicate genomes (`289` within `EMERGE` + `840` between `MLW_CMAG` `fasta_986_cMAGs_.taz.gz` and `Hsap_circ_contigs_47_assemblies.tar`), leaving **`25,294` unique genomes** (`58,529,420,432` distinct bp, **`58,428,302,872` net-new bp = `58.428 Gbp`** after the `62`-stage prefix `S1..BBSAG1`, *measured*).
- Packed deterministically into two balanced `<= 40 Gbp` slices: **`LR3A` (`29,217,510,190` net-new bp = `29.218 Gbp`)** and **`LR3B` (`29,210,792,682` net-new bp = `29.211 Gbp`)**, separating `LR_COMPOST` (`lr3a_compost.fna.gz`, `redistributable: false` under `DEC-80 (3)`) from the `9` open CC-BY / CC0 cohorts (`lr3a_open.fna.gz`, `lr3b_open.fna.gz`, `redistributable: true`).
- Prokaryotic genetic-code screening (`11, 4, 25`) across all `23,894` unique prokaryotic genomes (`0` shared-contig call-input conflicts) detected **`107` code `25`** (*Patescibacteria* / *Gracilibacteria* / *Absconditabacteria*: `2` in `LR_COMPOST`, `95` in `MLW_CMAG`, `8` in `LR_REVIO`, `2` in `EMCG_MAR`) and **`32` code `4`** (*Mycoplasmatota* / recoded lineages: `1` in `LR_COMPOST`, `26` in `MLW_CMAG`, `5` in `EMCG_MAR`). All `1,400` viral genomes in `LR3B` (`190` `EMCG_MAR` `vSAGs` + `1,210` `MLW_CMAG` standalone circular viruses) carry `kind="virus"` (`gv-meta`).

| Metric | `LR3A` | `LR3B` | `LR3` Total (*derived*) | Source & label |
|---|---:|---:|---:|---|
| Distinct genomes (`genomes.json`) | **11,532** (`EMERGE` 5,598; `LR_COMPOST` 5,598; `LR_ARC` 336) | **13,762** (`MLW_CMAG` 5,030; `RHIZO_HIFI` 4,032; `EMCG_MAR` 2,487; `SCHONBUCH_ONT` 837; `SOIL_TBP_ONT` 594; `LR_REVIO` 588; `LR_ARC` 164; `BBMO_HIFI` 30) | **25,294** (`1,129` exact repeats in `repeated_records.tsv`) | *measured* (`lr3_stage_report.json`) |
| Genomes by `kind` / circular | `prokaryote`: 11,532 (`3,683` circular) | `prokaryote`: 12,362; `virus`: 1,400 (`7,946` circular) | `prokaryote`: 23,894; `virus`: 1,400 (`11,629` circular) | *measured* (`lr3_stage_report.json`) |
| `genome_input` rows / shared contigs | 1,448,112 (`233,491` shared) | 197,322 (`18` shared) | 1,645,434 | *measured* (`lr3_stage_report.json`) |
| Genetic codes (`genetic_codes.tsv`) | `11`: 11,529; `25`: 2; `4`: 1 | `11`: 13,626; `25`: 105; `4`: 31 | `11`: 25,155; `25`: 107; `4`: 32 | *measured* (`lr3_stage_report.json`) |
| `r232_status.tsv` counts (none cut) | `not_visible`: 11,532 | `not_visible`: 13,762 | `not_visible`: 25,294 (`JCAVYB*` WGS masters are not `GCA_`/`GCF_` assembly accessions) | *measured* (`lr3_stage_report.json`) |
| `skani >= 96%` ANI / `>= 50%` AF (`ani_hits.tsv`, recorded per `DEC-84 (2)`) | **733** of `9,899` sketched (`LR2` 715, `r226_archaea` 14, `WET1` 3, `NX1` 1; `1,587.6` CPU-s) | **842** of `12,362` sketched (`LR2` 683, `LR3A` 53, `SAG3` 33, `WET1` 27, `SAG2` 25, `NX1` 12, `SAG1` 7, `GBRMGD` 2; `5,073.0` CPU-s incl. `ref_cache` build) | **1,575** matches recorded (`0` removed) | *measured* (`LR3A_ani_report.json`, `LR3B_ani_report.json`) |
| Distinct contigs / distinct bp | 555,507 / 29,318,627,750 | 197,303 / 29,210,792,682 | 752,810 / 58,529,420,432 | *measured* (`lr3_stage_report.json`) |
| Held across 62 / 63 earlier stages (`EXPECT=held_by`, exact `contig_uid`) | **4,354 contigs, 101,117,560 bp** (`G1` 3 [`174,824` bp], `SPX1` 44 [`1,628,178`], `V2` 1 [`51,481`], `PL3` 60 [`1,403,804`], `MV1` 8 [`232,674`], `GART1` 122 [`2,112,493`], `GART2` 117 [`2,702,067`], `GRARE2` 27 [`887,602`], `GRARE3` 203 [`3,069,123`], `LR2` 19 [`103,658`], `MIR2` 1 [`15,362`], `MV2` 1 [`39,609`], `JGIUG1` 3,744 [`88,642,088`], `PROMGE1` 4 [`54,597`]) | **0 contigs, 0 bp** | **4,354 contigs, 101,117,560 bp** | *measured* (`lr3_stage_report.json`) |
| **Net-new contigs / net-new bases** | **551,153 / 29,217,510,190 bp** (`29.218 Gbp`) | **197,303 / 29,210,792,682 bp** (`29.211 Gbp`) | **748,456 / 58,428,302,872 bp** (`58.428 Gbp`) | *measured* (`lr3_stage_report.json`) |
| `s2_check_inputs.py` (full byte pass) | `exit: 0`, `problems: []` | `exit: 0`, `problems: []` | `100%` clean | *measured* (`lr3_stage_report.json`) |

---

## 4. Stages `LR4WWA`, `LR4WWB`, and `LR4WWC`: Global wastewater & Danish long-read MAGs, vOTUs, and Hi-C / HiFi assemblies (`DEC-60 (1)`, `DEC-65`, `DEC-80 (3)`, `DEC-84 (2)`, `DEC-88`)

**Rules (`select_midas_species_reps`, `lr2_containment_check`, `stage_lr4ww`, & `stage_ani`):**
- `MIDAS_LR` intra-genus `skani triangle -E -t 8 --min-af 50` clustering (`95%` ANI single-linkage within each of `277` genera, ranking cluster winners by quality, closed `.bin.c.` topology, N50, bp, `genus_representative_mag_id`, and ID) selected **`3,868` species representatives** (`6,103` conspecific strains recorded in `LR4WW_left_for_later.tsv.gz`).
- `lr2-containment` (`15,640` `MFD_LR` queries vs `47,930` `LR2` + `MIDAS_LR` references) measured **`0` `>= 99.5%` ANI / `>= 95%` query AF containment duplicates** (`43` `>= 96%` ANI species-level overlaps recorded in `lr4ww_containment/ani96_hits.tsv`), so all `15,640` `MFD_LR` MAGs were kept.
- `DEC-65 (1)`/`(3)` trimmed `1,760` `exact` DTRs (`236,949` bp removed across unique genomes: `4` / `363` bp in `LR4WWA`, `2` / `286` bp in `LR4WWB`, `1,754` / `236,300` bp in `LR4WWC` — predominantly complete circular `AS_vOTUs.fa` phage genomes; `172` `partial` and `2` `long` kept linear); INSDC `WWB_HIC` assemblies kept verbatim sequence bytes (`DEC-65 (2)`).
- Cohort-wide `DEC-27` deduplication collapsed `11,853` exact `genome_uid` repeats (`103` in `AS_vOTUs.fa` + `11,750` identical `>= 5 kb` contigs across replicate `PRJNA1295499` runs), and `_reconcile_shared_call_inputs` reconciled `2,773` shared-contig call-input conflicts across co-occurring wastewater contigs, yielding **`316,467` unique genomes** (`102,422,400,029` distinct bp, **`101,032,345,540` net-new bp = `101.032 Gbp`** after the `64`-stage prefix `S1..LR3B`), split evenly into **`LR4WWA` (`33.678 Gbp`)**, **`LR4WWB` (`33.678 Gbp`)**, and **`LR4WWC` (`33.676 Gbp`)** (`redistributable: true` across all `4` CC-BY / INSDC subcohorts).

| Metric | `LR4WWA` | `LR4WWB` | `LR4WWC` | `LR4WW` Total (*derived*) | Source & label |
|---|---:|---:|---:|---:|---|
| Distinct genomes (`genomes.json`) | **7,633** (`MIDAS_LR` 3,868; `MFD_LR` 3,765) | **7,958** (`MFD_LR` 7,958) | **300,876** (`WWB_HIC` 208,023 [`525` MAGs + `207,498` `>=5 kb` metag contigs]; `WWV1` 88,936 [`3,925` `AS_MAG` + `85,011` `vOTU`]; `MFD_LR` 3,917) | **316,467** (`11,853` exact repeats in `repeated_records.tsv`) | *measured* (`lr4ww_stage_report.json`) |
| Genomes by `kind` / circular | `prokaryote`: 7,633 (`359` circular) | `prokaryote`: 7,958 (`150` circular) | `prokaryote`: 215,865; `virus`: 85,011 (`1,821` circular) | `prokaryote`: 231,456; `virus`: 85,011 (`2,330` circular) | *measured* (`lr4ww_stage_report.json`) |
| `genome_input` rows / shared contigs | 154,953 (`0` shared) | 244,033 (`0` shared; `2` within-genome repeats collapsed) | 2,160,823 (`6,025` shared) | 2,559,809 | *measured* (`lr4ww_stage_report.json`) |
| Genetic codes (`genetic_codes.tsv`) | `11`: 7,633 | `11`: 7,955; `25`: 3 | `11`: 300,840; `25`: 35; `4`: 1 | `11`: 316,428; `25`: 38; `4`: 1 | *measured* (`lr4ww_stage_report.json`) |
| `r232_status.tsv` counts (none cut) | `not_visible`: 7,633 | `not_visible`: 7,958 | `in_gtdb_and_globdb_r232`: 258; `in_gtdb_r232`: 186; `not_in_r232`: 207,579 (`81` `PRJNA974210` MAGs + `207,498` `PRJNA1295499` contigs); `not_visible`: 92,853 | `in_gtdb_and_globdb_r232`: 258; `in_gtdb_r232`: 186; `not_in_r232`: 207,579; `not_visible`: 108,444 | *measured* (`lr4ww_stage_report.json`) |
| `skani >= 96%` ANI / `>= 50%` AF (`ani_hits.tsv`, recorded per `DEC-84 (2)`) | **714** of `7,633` (`LR2` 434, `LR3B` 162, `LR3A` 85, `WET1` 31, `DPN1` 2; `1,374.9` CPU-s) | **249** of `7,958` (`LR3A` 152, `LR3B` 57, `LR2` 19, `WET1` 12, `LR4WWA` 7, `NX1` 2; `1,782.2` CPU-s) | **926** of `8,334` MAGs sketched (`LR4WWA` 420, `LR2` 226, `LR3B` 132, `LR3A` 112, `WET1` 30, `LR4WWB` 5, `NX1` 1; `4,607.9` CPU-s) | **1,889** matches recorded (`0` removed) | *measured* (`LR4WW{A,B,C}_ani_report.json`) |
| Distinct contigs / distinct bp | 154,953 / 34,057,634,176 | 244,033 / 34,596,371,124 | 2,154,794 / 33,768,394,729 | 2,553,780 / 102,422,400,029 | *measured* (`lr4ww_stage_report.json`) |
| Held across 64 / 65 / 66 earlier stages (`EXPECT=held_by`, exact `contig_uid`) | **9,613 contigs, 379,543,841 bp** (`SYM1` 4 [`3,494,270` bp], `LR1` 9,584 [`374,344,668`], `DPN1` 6 [`1,131,612`], `PROMGE1` 19 [`573,291`]) | **4,356 contigs, 918,310,834 bp** (`SYM1` 3 [`2,701,487` bp], `LR1` 4,299 [`913,551,086`], `PROMGE1` 54 [`2,058,261`]) | **6,382 contigs, 92,199,814 bp** (`G1` 3 [`6,284` bp], `MV1` 1 [`24,370`], `V3` 75 [`3,212,930`], `LR1` 1,099 [`48,123,835`], `GART1` 4,078 [`30,811,749`], `GART2` 714 [`5,671,022`], `GRARE1` 81 [`653,164`], `GRARE2` 254 [`1,701,985`], `GRARE3` 53 [`259,370`], `PROMGE1` 24 [`1,735,105`]) | **20,351 contigs, 1,390,054,489 bp** | *measured* (`lr4ww_stage_report.json`) |
| **Net-new contigs / net-new bases** | **145,340 / 33,678,090,335 bp** (`33.678 Gbp`) | **239,677 / 33,678,060,290 bp** (`33.678 Gbp`) | **2,148,412 / 33,676,194,915 bp** (`33.676 Gbp`) | **2,533,429 / 101,032,345,540 bp** (`101.032 Gbp`) | *measured* (`lr4ww_stage_report.json`) |
| `s2_check_inputs.py` (full byte pass) | `exit: 0`, `problems: []` | `exit: 0`, `problems: []` | `exit: 0`, `problems: []` | `100%` clean | *measured* (`lr4ww_stage_report.json`) |

---

## 5. Staged files (`wilkcomp02` and `tower` mirror)

Every staged file written under `/stor/scratch/Wilke/if2453/bio-box-staging/{LR3A,LR3B,LR4WWA,LR4WWB,LR4WWC}/` is `>= 67,108,864` B (`AGENTS.md` §7.3; smallest is `LR3A/records.tsv` at `158,130,616` B, *measured*). All byte counts and SHA-256 digests below are *measured* (`wilkcomp02`, 2026-11-29, `lr3_stage_report.json`, `lr4ww_stage_report.json`, and `sha256sum` on `ani_hits.tsv` / `ani_summary.json`).

### 5.1 `LR3A` (`17` files, `13,972,496,794` B *derived*)

| File | Pod directory | Bytes (*measured*) | sha256 (*measured*) |
|---|---|---:|---|
| `lr3a_compost.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/LR3A/` | 6,224,904,378 | `8c2170cddb02827a01ef61c5755aaf767a39c3397464dc88c433210b55013450` |
| `lr3a_open.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/LR3A/` | 7,528,172,353 | `12128e349667fa55becb90f7cc5beaf48f01790808bd7954e4764144b6c45e2e` |
| `records.tsv` | `/stor/scratch/Wilke/if2453/bio-box-staging/LR3A/` | 158,130,616 | `db3fb7c69e8b45cf573b5867b63fe698f4fa432aef2481ae0a72d4d2cd32cfe0` |
| `genomes.json` | `/tmp/if2453/c90/meta/LR3A/` | 55,483,349 | `9b4b2652c0e416c59aa8ce02582a1f38c072c3e6b48def161143824efe1a62af` |
| `objects.json` | `/tmp/if2453/c90/meta/LR3A/` | 1,592 | `1f04a8fe7037fd23efad6aa03cc0d187a13a1926861971a38d930e530508ca97` |
| `objects_staging.json` | `/tmp/if2453/c90/meta/LR3A/` | 1,634 | `0abc327916321d2f6d4ba58282cb16adca58c1a323bcfc36852335722d18a4b1` |
| `genetic_codes.tsv` | `/tmp/if2453/c90/meta/LR3A/` | 2,206,624 | `22e77a1872dc0627bbb8255dea7150caeaabc1dc79c315f4ec58b37dd2bab6e0` |
| `r232_status.tsv` | `/tmp/if2453/c90/meta/LR3A/` | 2,107,732 | `fcf161116c3d330a3502c5b6fd4783193d786f26ae9eb2461c0cff1ebee98cc7` |
| `LR3_left_for_later.tsv.gz` | `/tmp/if2453/c90/meta/LR3A/` | 355,466 | `9ce4de33d11145fe133ef753633bf7ddc80cc37d1ea10d11e2db4b81164813f8` |
| `shared_records.tsv` | `/tmp/if2453/c90/meta/LR3A/` | 353,647 | `927866d14ae2513525a97c2c17ec7d38d0e4a06dc96b88ed973696cce6b7cf4b` |
| `left_out.tsv` | `/tmp/if2453/c90/meta/LR3A/` | 345,943 | `a5841ac4446c284615a30e2391941fe2695011363bb440b976c4ce82ec1bf379` |
| `skipped_members.tsv` | `/tmp/if2453/c90/meta/LR3A/` | 280,032 | `70fa79cc8573c6b74052e18559fdb79341233a65d25803a79027c4523f481c53` |
| `repeated_records.tsv` | `/tmp/if2453/c90/meta/LR3A/` | 95,189 | `0a7127703d5e046c6ebf48796de9f344569a426111ee274318c18ab7ff2a5624` |
| `ani_hits.tsv` | `/tmp/if2453/c90/meta/LR3A/` | 55,698 | `e0c8a62a685f8babbf96ecf10a32c49e9880e3db202715b1fb7b463c5176ffb8` |
| `ani_summary.json` | `/tmp/if2453/c90/meta/LR3A/` | 1,399 | `e9935425db2e0fe30009a7e380fca0ca87ad0d3e48e69d91403260452773b530` |
| `trims.tsv` | `/tmp/if2453/c90/meta/LR3A/` | 1,087 | `261cacf47c8cfa4ac680a76f6b0e899f47ee8ce6675270c04f24cec9ac229fae` |
| `later_records.tsv` | `/tmp/if2453/c90/meta/LR3A/` | 55 | `ba2f1dbd71ed4260b0ec24d03d968ba0c6251afbeeb9efb134735ed1064d05f4` |

### 5.2 `LR3B` (`15` files, `9,162,425,817` B *derived*)

| File | Pod directory | Bytes (*measured*) | sha256 (*measured*) |
|---|---|---:|---|
| `lr3b_open.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/LR3B/` | 9,127,106,301 | `0eb1b9992fa7d78ca5aea9549a58100f09666fe8534d9b60f48d1491a30822c8` |
| `records.tsv` | `/tmp/if2453/c90/meta/LR3B/` (`< 64 MiB`) | 21,416,195 | `82d7c261c692f52a33180a75a8228d692e7f69312f0ad3c8f863b02982e3789f` |
| `genomes.json` | `/tmp/if2453/c90/meta/LR3B/` | 10,343,089 | `1cdaefe84f80184c6cd9e86c1241fb37309ce84962180e318e03e642828a461f` |
| `genetic_codes.tsv` | `/tmp/if2453/c90/meta/LR3B/` | 1,836,601 | `dccb9e7a8bfb6b2b6b7577a6641d6f9738edb6b391de280dc447dcef8bcb36a3` |
| `r232_status.tsv` | `/tmp/if2453/c90/meta/LR3B/` | 1,641,013 | `a6f48b6160dfd121c86dba59dd9b078ace4589c99b65f44f39df2f4e0b2f6b61` |
| `ani_hits.tsv` | `/tmp/if2453/c90/meta/LR3B/` | 56,543 | `d62c0f50426c81ff3eb9da93f824b0b686ad05fd12b4832a0fd9ba721d36a063` |
| `trims.tsv` | `/tmp/if2453/c90/meta/LR3B/` | 21,696 | `7de56121ac54229c82bb06ee4188138bdf1546fd1573de5d17fb138072300a0b` |
| `ani_summary.json` | `/tmp/if2453/c90/meta/LR3B/` | 2,004 | `8bcd8b59a6df3fdbaa94a3257408ef2e1824cb254ff54ac11c312318e27d64cc` |
| `objects_staging.json` | `/tmp/if2453/c90/meta/LR3B/` | 1,082 | `42382cfc051f505adc417f284fe59ae25b1d865353a88502481d114d6dd648d3` |
| `objects.json` | `/tmp/if2453/c90/meta/LR3B/` | 1,061 | `28c1d59fe94b9ef3e577804272299ed9575023f6ace780875dc330641a2a8684` |
| `shared_records.tsv` | `/tmp/if2453/c90/meta/LR3B/` | 60 | `45d2b7bc910a65fe91a4e3623653345589dae4ffa7a7a4499641e13d5cea1b06` |
| `later_records.tsv` | `/tmp/if2453/c90/meta/LR3B/` | 55 | `ba2f1dbd71ed4260b0ec24d03d968ba0c6251afbeeb9efb134735ed1064d05f4` |
| `left_out.tsv` | `/tmp/if2453/c90/meta/LR3B/` | 41 | `6028777806dbe4ad08f0faffbbd949b26c8702f849f1b08c9b7658070f96d383` |
| `repeated_records.tsv` | `/tmp/if2453/c90/meta/LR3B/` | 39 | `d109495ee76e4643c181eae183c452c9a84560f97a79bbe22d6630780368c565` |
| `skipped_members.tsv` | `/tmp/if2453/c90/meta/LR3B/` | 37 | `194dda73414c3ce014dcc4639bb7995476a518f6e432b95113f33fd7b984bbf9` |

### 5.3 `LR4WWA` (`16` files, `10,645,599,296` B *derived*)

| File | Pod directory | Bytes (*measured*) | sha256 (*measured*) |
|---|---|---:|---|
| `lr4wwa_genomes.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/LR4WWA/` | 10,617,792,976 | `d0afd028cf6203576777a1c70a38e930f75c37a91f2e3fef2a3cb354cefce1a4` |
| `records.tsv` | `/tmp/if2453/c90/meta/LR4WWA/` (`< 64 MiB`) | 16,091,218 | `001f5467e63895bda719eddda55c5f731884abeea1b4a2ed1c694a23e1f72e23` |
| `genomes.json` | `/tmp/if2453/c90/meta/LR4WWA/` | 6,407,963 | `0aaf823a999a57e680ed7f64d17461a5d2e173d648d0bc57c8d6064523899822` |
| `left_out.tsv` | `/tmp/if2453/c90/meta/LR4WWA/` | 1,736,804 | `38291c833759c35a13e24dc80c100083a09520eabaf94e19309d64e843562900` |
| `repeated_records.tsv` | `/tmp/if2453/c90/meta/LR4WWA/` | 1,280,130 | `ac3efcb38a930251bccef1b22c876d3cc7043c429f45f00f694b78fcac815ad3` |
| `genetic_codes.tsv` | `/tmp/if2453/c90/meta/LR4WWA/` | 808,014 | `d4f42a4dbce6b081e765437a2b0021932fd013d9dde872543c7097c08fda4045` |
| `shared_records.tsv` | `/tmp/if2453/c90/meta/LR4WWA/` | 680,077 | `c35666a772fea970fdeb12df4ef839bcd94707dbdd30c5b92948b44ab4e44cae` |
| `r232_status.tsv` | `/tmp/if2453/c90/meta/LR4WWA/` | 644,044 | `19c8a60216df828925d828aca2d02c278c7d63be2aea041275920b7fa1961821` |
| `LR4WW_left_for_later.tsv.gz` | `/tmp/if2453/c90/meta/LR4WWA/` | 104,333 | `6ef52d5db59aa26c9ba88a546afcd4440794fa0d1a2cdef8fbab9d19cce5feb2` |
| `ani_hits.tsv` | `/tmp/if2453/c90/meta/LR4WWA/` | 48,416 | `a32457363cb7340fd78c3393ab5052b76a4324915cfe946bfca958e7d237684c` |
| `ani_summary.json` | `/tmp/if2453/c90/meta/LR4WWA/` | 1,433 | `25970846bd7ac59ae144d160a79923a28455fb61f036f764db0f0353910290d3` |
| `skipped_members.tsv` | `/tmp/if2453/c90/meta/LR4WWA/` | 1,387 | `324a59eb6c17ae86f809cc3a64dab523cc21cb9bbda79fae788fa525c91ccaff` |
| `objects_staging.json` | `/tmp/if2453/c90/meta/LR4WWA/` | 910 | `2f8a2b04b85a4e41c2aa6f2a6c007afc146bac0a55c127f5bc31d9348bcdda5e` |
| `objects.json` | `/tmp/if2453/c90/meta/LR4WWA/` | 889 | `0a6c5f8ded459e0b8c3414d4044202d0a8efc2fc53a4a36e790352bf6155c799` |
| `trims.tsv` | `/tmp/if2453/c90/meta/LR4WWA/` | 647 | `80841445f551b0efd97047687a09d1b207a0a152221c397bcd25614174b93f69` |
| `later_records.tsv` | `/tmp/if2453/c90/meta/LR4WWA/` | 55 | `ba2f1dbd71ed4260b0ec24d03d968ba0c6251afbeeb9efb134735ed1064d05f4` |

### 5.4 `LR4WWB` (`15` files, `10,837,217,388` B *derived*)

| File | Pod directory | Bytes (*measured*) | sha256 (*measured*) |
|---|---|---:|---|
| `lr4wwb_genomes.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/LR4WWB/` | 10,800,663,786 | `e18685ff1653e71009a03ba3e6dd5cff362fcd4cccac9f788a994a7a3f278879` |
| `records.tsv` | `/tmp/if2453/c90/meta/LR4WWB/` (`< 64 MiB`) | 25,160,730 | `350709cdc356e320cbe6e35ed8639ed4f8aa6c00ab3f9571266cba71500b99a8` |
| `genomes.json` | `/tmp/if2453/c90/meta/LR4WWB/` | 9,642,094 | `2dcad07983b975002ccf93fc96592fdb67eca6c8635dd5b017702fceebdfbd30` |
| `genetic_codes.tsv` | `/tmp/if2453/c90/meta/LR4WWB/` | 815,241 | `2201a9285196c390f6fecf1c88836edb70436f728c69ba4c590966c52f760d8d` |
| `r232_status.tsv` | `/tmp/if2453/c90/meta/LR4WWB/` | 606,912 | `6f53b176cf956a0799ba030f551ca1b716b6c07023030989a6919e80abcc31ee` |
| `shared_records.tsv` | `/tmp/if2453/c90/meta/LR4WWB/` | 309,551 | `5de0af8c0d5745c6597684097b2f82d9fcbecd6fa1759b029e75967b2960bfae` |
| `ani_hits.tsv` | `/tmp/if2453/c90/meta/LR4WWB/` | 15,163 | `5704309bb197758bbde82e1626fcf5d618b7b044e18cd721b23b3762b9e446b8` |
| `ani_summary.json` | `/tmp/if2453/c90/meta/LR4WWB/` | 1,586 | `edb6bb5ff45252ed66550039df729cb0cb5def5730a39630a494a1994ebd0154` |
| `objects_staging.json` | `/tmp/if2453/c90/meta/LR4WWB/` | 910 | `fbf2d4e9437826c2809bee20ddbeac6e0c50f463fae4bc5da8c1b329bbb48081` |
| `objects.json` | `/tmp/if2453/c90/meta/LR4WWB/` | 889 | `29f2cbc8f629c4e84bd3e5ec0498bef0439adbf6abe04b34e0e271cd114477cd` |
| `trims.tsv` | `/tmp/if2453/c90/meta/LR4WWB/` | 354 | `a7ceb34d458aa66a1b03318377d3a2fd97b45f62a663ef42579454dd4d4c7b74` |
| `later_records.tsv` | `/tmp/if2453/c90/meta/LR4WWB/` | 55 | `ba2f1dbd71ed4260b0ec24d03d968ba0c6251afbeeb9efb134735ed1064d05f4` |
| `left_out.tsv` | `/tmp/if2453/c90/meta/LR4WWB/` | 41 | `6028777806dbe4ad08f0faffbbd949b26c8702f849f1b08c9b7658070f96d383` |
| `repeated_records.tsv` | `/tmp/if2453/c90/meta/LR4WWB/` | 39 | `d109495ee76e4643c181eae183c452c9a84560f97a79bbe22d6630780368c565` |
| `skipped_members.tsv` | `/tmp/if2453/c90/meta/LR4WWB/` | 37 | `194dda73414c3ce014dcc4639bb7995476a518f6e432b95113f33fd7b984bbf9` |

### 5.5 `LR4WWC` (`15` files, `10,960,399,571` B *derived*)

| File | Pod directory | Bytes (*measured*) | sha256 (*measured*) |
|---|---|---:|---|
| `lr4wwc_genomes.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/LR4WWC/` | 10,559,882,520 | `1895741037e21aaf9e2c8f24380af0584b40bbe063cf287a09b916d765f4f4ea` |
| `records.tsv` | `/stor/scratch/Wilke/if2453/bio-box-staging/LR4WWC/` | 226,920,572 | `168cc616d7f386e25534580f62290bbab9746b7ddd97e9c4f9be38f0ec53e6db` |
| `genomes.json` | `/tmp/if2453/c90/meta/LR4WWC/` | 109,623,860 | `ff8dea266b4637b581b2377ee64f4093e882dc90e66487e9f4bc5021a6a2c6d6` |
| `r232_status.tsv` | `/tmp/if2453/c90/meta/LR4WWC/` | 33,765,750 | `ca07986f4994bd07e40d9dc9a16130d16287a056e823221a3924139e45d371d2` |
| `genetic_codes.tsv` | `/tmp/if2453/c90/meta/LR4WWC/` | 29,425,034 | `65a94bb3d4382b0554315d470c258b19946e32dab72a0adf2120e751a108c693` |
| `shared_records.tsv` | `/tmp/if2453/c90/meta/LR4WWC/` | 467,781 | `74b99f1f228d6ed0746856a5d0cec385583ea15491fdf6a191951cabb8a51a89` |
| `trims.tsv` | `/tmp/if2453/c90/meta/LR4WWC/` | 250,122 | `aea01bf3bf1962831002de912b4c9bc545926d5f02fba7002bc0aff4b7b993dd` |
| `ani_hits.tsv` | `/tmp/if2453/c90/meta/LR4WWC/` | 60,207 | `823454bbe87e5a85c119e213dd2f6cd4211276119c6c6ad8368e611c4e0429fa` |
| `ani_summary.json` | `/tmp/if2453/c90/meta/LR4WWC/` | 1,754 | `9db0f125af0c6c3e6b5261aa16296014e24b17acdd5d347a6a14892683bd72f7` |
| `objects_staging.json` | `/tmp/if2453/c90/meta/LR4WWC/` | 910 | `453ebd3fcd4f949857ef76a4c1f7cd27e5ada0fc44cb3d8c1254321e94989555` |
| `objects.json` | `/tmp/if2453/c90/meta/LR4WWC/` | 889 | `4638fa786f76ca14f1b1b5d377a493056ca110461b618780e111c43b2354fc2a` |
| `later_records.tsv` | `/tmp/if2453/c90/meta/LR4WWC/` | 55 | `ba2f1dbd71ed4260b0ec24d03d968ba0c6251afbeeb9efb134735ed1064d05f4` |
| `left_out.tsv` | `/tmp/if2453/c90/meta/LR4WWC/` | 41 | `6028777806dbe4ad08f0faffbbd949b26c8702f849f1b08c9b7658070f96d383` |
| `repeated_records.tsv` | `/tmp/if2453/c90/meta/LR4WWC/` | 39 | `d109495ee76e4643c181eae183c452c9a84560f97a79bbe22d6630780368c565` |
| `skipped_members.tsv` | `/tmp/if2453/c90/meta/LR4WWC/` | 37 | `194dda73414c3ce014dcc4639bb7995476a518f6e432b95113f33fd7b984bbf9` |

### 5.6 Mirror to `tower` (`DEC-88 (1)`)

Mirrored sequentially (`scripts/orchestrator/relay_to_tower.sh --dry-run --streams 1` then `--streams 1`, strictly one stream at a time after checking `pgrep -fl relay_to_` and `ssh root@tower uptime`) to `tower:/mnt/user/research-bulk/bio-box/sources/{LR3A,LR3B,LR4WWA,LR4WWB,LR4WWC}/`:
- `sources/LR3A/SHA256SUMS`: `17` verified lines (`13,972,496,794` B *derived*, `0` failed; *measured*, `tower`, 2026-11-29).
- `sources/LR3B/SHA256SUMS`: `15` verified lines (`9,162,425,817` B *derived*, `0` failed; *measured*, `tower`, 2026-11-29).
- `sources/LR4WWA/SHA256SUMS`: `16` verified lines (`10,645,599,296` B *derived*, `0` failed; *measured*, `tower`, 2026-11-29).
- `sources/LR4WWB/SHA256SUMS`: `15` verified lines (`10,837,217,388` B *derived*, `0` failed; *measured*, `tower`, 2026-11-29).
- `sources/LR4WWC/SHA256SUMS`: `15` verified lines (`10,960,399,571` B *derived*, `0` failed; *measured*, `tower`, 2026-11-29).

---

## 6. Summary across all five stages

| Stage | Genomes | Distinct contigs | Distinct bp | Net-new bp (after 62..66 stages) | Depth & mode | r232 / ANI status | Deferred / left out / skipped |
|---|---:|---:|---:|---:|---|---|---|
| `LR3A` | 11,532 | 555,507 | 29,318,627,750 | 29,217,510,190 | `called`, `default` (`prokaryote` `11/25/4`) | `11,532` `not_visible`; `733` `skani >= 96%` hits recorded (none cut) | `10,212` `EMERGE` Illumina MQ + `2,473` `RHIZO_HIFI` non-rep in `LR3_left_for_later.tsv.gz`; `3,853` `LR_COMPOST` LQ + `3` co-assemblies in `left_out.tsv`; `1,129` exact repeats |
| `LR3B` | 13,762 | 197,303 | 29,210,792,682 | 29,210,792,682 | `called`, `default` (`prokaryote` `11/25/4`, `virus` `gv-meta`) | `13,762` `not_visible`; `842` `skani >= 96%` hits recorded (none cut) | antiSMASH `338_NRPS_assemblies.zip` + `3,398` `macosx` entries skipped |
| `LR4WWA` | 7,633 | 154,953 | 34,057,634,176 | 33,678,090,335 | `called`, `default` (`prokaryote` `11`) | `7,633` `not_visible`; `714` `skani >= 96%` hits recorded (none cut) | `6,103` `MIDAS_LR` non-rep HQ strains in `LR4WW_left_for_later.tsv.gz`; `21,015` `WVDB` RNA records (`C-50`) + `3,080,572` `< 5 kb` `PRJNA1295499` contigs in `left_out.tsv`; `11,853` exact repeats |
| `LR4WWB` | 7,958 | 244,033 | 34,596,371,124 | 33,678,060,290 | `called`, `default` (`prokaryote` `11/25`) | `7,958` `not_visible`; `249` `skani >= 96%` hits recorded (none cut) | `0` `>= 99.5%` containment cuts against `LR2` + `MIDAS_LR` |
| `LR4WWC` | 300,876 | 2,154,794 | 33,768,394,729 | 33,676,194,915 | `called`, `default` (`prokaryote` `11/25/4`, `virus` `gv-meta`) | `258` GTDB+GlobDB, `186` GTDB, `207,579` `not_in_r232`, `92,853` `not_visible`; `926` `skani >= 96%` hits recorded | `4` `.faa`/proteome files (`15.31 GB`) + KEGG/CSV/XLSX tables skipped |
| **Total** (*derived*) | **341,761** | **3,306,590** | **160,951,820,461** | **159,460,648,412** | | | |

---

## 7. Pod compute & verification gates

All pod work ran at `nice -n 19` inside `/stor/home/if2453/bio-box/images/bio-box-test_faec1f4.sif` (`MemoryMax=32G`, `MemorySwapMax=0`, `CPUQuota=400%` for census/staging and `800%` for `skani`), verifying `/tmp/if2453/r10/root/STOP` and `/tmp/if2453/s2/STOP` absence, `<= 2` total active `c*` staging units (`1` `c90-*` unit at a time), and `MV1`/`V3` not in `genecall` before every launch:
- `c90-lr4ww-prep-ani`: `midas-reps` (`467.4` s wall, `8` threads) + `lr2-containment` (`1,688.5` CPU-s = `28.1` CPU-min *derived*, *measured*).
- `c90-lr3-stage`: `lr3` census + `lr3-stage` (`25,294` unique genomes; main Python `43.9` CPU-min and `777 MiB` RSS during emission via recycled `max_tasks_per_child=500` worker pool and `posix_fadvise` spool cache eviction, *measured* via `ps`).
- `c90-lr3-ani`: `LR3A` (`1,587.6` CPU-s = `26.5` CPU-min *derived*) and `LR3B` (`5,073.0` CPU-s = `84.6` CPU-min *derived* including shared reference sketch cache build, *measured*).
- `c90-lr4ww-stage`: `lr4ww` census + `lr4ww-stage` (`316,467` unique genomes, `97.52 GiB` spooled; main Python `52.1` CPU-min and `3.06 GiB` RSS at emission start, *measured* via `ps`).
- `c90-lr4ww-ani`: `LR4WWA` (`1,374.9` CPU-s = `22.9` CPU-min *derived*), `LR4WWB` (`1,782.2` CPU-s = `29.7` CPU-min *derived*), and `LR4WWC` (`4,607.9` CPU-s = `76.8` CPU-min *derived*, *measured*).
- `stage_est.py conf` on `LR3A.conf`, `LR3B.conf`, `LR4WWA.conf`, `LR4WWB.conf`, and `LR4WWC.conf`: all `5` exit `0` (*measured*).
- `tests/r1/test_c90_lr3_lr4ww_inputs.py`, `tests/r1/test_r232_index.py`, and `tests/r0` on `wilkcomp02`: failed first (`FileNotFoundError` before `c90_lr3_lr4ww_inputs.py` existed), then passed 100% under both normal `PATH` and `PATH=/usr/bin:/bin` (*measured*).
