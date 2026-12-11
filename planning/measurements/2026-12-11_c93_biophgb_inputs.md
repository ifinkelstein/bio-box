# Staging the Biosino NODE virus cohort `BIOPHGB` on `wilkcomp02` (card C-93 as amended 2026-12-11, DEC-119)

- **Date and hosts:** 2026-12-11, `tower` (read only), `wilkcomp02` (staging) and the laptop (relays only). Every number
  carries a label (`AGENTS.md` §6): *measured* (host, 2026-12-11, the command or file named), *derived* (formula and
  inputs) or *estimate*. Times are CST.
- **Scope:** the amendment's eleven virus sets only. `BIOCPR1` and `BIOVENT1` (the prokaryote archives of Bucket B:
  `PBGD.tar.gz`, `VentProkGenome.tar.gz`, `all_MAGs.fa`, `De_novo_Vibrio_assemblies.tar.gz`) and the unclustered
  `PRE_viral_contigs.fasta` were not relayed or staged. `BIOSINO_DSRRNA` (RNA virome) is not in the list.
- **Script, tests, template:** `scripts/stress/build_stage_pod/c93_biosino_bucket_b_inputs.py` (`census`,
  `biophgb-stage`; reading, DEC-65 DTR policy, gv-meta code screen, `contig_uid` ownership and the 40 Gbp split are card
  C-92's `c92_ext2_phg2_inputs.py`, imported unchanged); `tests/r1/test_c93_biosino_bucket_b_inputs.py`;
  `scripts/stress/build_stage_pod/stages/templates/BIOPHGB.conf`.

## 1. The sets, verified on `tower` before the relay

Each file was checked with `sha256sum -c SHA256SUMS` in its own directory on `tower` (`nice 19`, `ionice -c 3`), all
`OK` (*measured*, `tower`, 2026-12-11 about 09:55). No file of the list was missing on `tower`, so nothing was fetched.
The directory-level `SHA256SUMS` hash as `sources.yaml` records them (*measured*, `sha256sum`): `BIOSINO_BUCKET_B`
`d8224f7e…bad647`, `BIOSINO_GDSV2` `874ed021…68d2514`, `BIOSINO_CPR1` `473f7e25…a344a0`.

| Set (subcohort) | `tower` path under `sources_incoming/` | File | Bytes (*measured*) | Records / bases (*measured*, census) | NODE id |
|---|---|---|---:|---:|---|
| `GDSV2` | `BIOSINO_GDSV2/` | `*.check.fasta` (`156` per-sample files) | 1,182,559,360 | 588,538 / 1,173,431,636 | `OEP003844` |
| `PPGD` | `BIOSINO_CPR1/` | `PPGD.tar.gz` (one member, `PtP_database.fna`) | 105,026,821 | 18,876 / 340,956,057 | `OEZ00021651`, `OED01357887` |
| `VENTVIR` | `BIOSINO_BUCKET_B/VENT_VIR_VOTUS/` | `VentVirGenome.tar.gz` (`405` per-run `*_submit_NODE_vOTU_id.fna`) | 899,429,756 | 392,166 / 2,894,019,745 | `OEZ00021625`, `OED01357885` |
| `TBPGD` | `BIOSINO_BUCKET_B/TBPGD_TRANSPOSABLE_PHAGES/` | `TBPGD.fna` | 660,323,121 | 18,449 / 658,389,737 | `OEP00003495`, `OED00803654` |
| `AMD` | `BIOSINO_BUCKET_B/AMD_VIROME/` | `vOTU_5000bp.fna.gz` | 412,582,108 | 72,210 / 1,332,687,117 | `OEZ00008166`, `OED00652594` |
| `OVPIN` | `BIOSINO_BUCKET_B/OVPIN_OCEAN_VIR/` | `combined_OVPIN_viral_contigs_20260828_gscore0.95.fna.gz` | 372,945,370 | 114,737 / 1,200,286,694 | `OEZ00023141`, `OED01391023` |
| `PRE` | `BIOSINO_BUCKET_B/PRE_PEARL_ESTUARY_VIR/` | `PRE_viral_contigs_95-80.fna` | 650,531,160 | 56,289 / 638,414,671 | `OEZ00007907`, `OED00628430` |
| `GGV` | `BIOSINO_BUCKET_B/GGV_GUT_VOTUS/` | `GGV_vOTUs_10840.fna` | 242,024,369 | 10,840 / 237,801,114 | `OEZ00009593`, `OED00768801` |
| `CYANOPHAGE_VOTU` | `BIOSINO_BONUS/CYANOPHAGE_VOTU/` | `cyanophage_vOTU.fasta` | 89,198,030 | 2,416 / 87,572,292 | `OEZ00023104`, `OED01375095` |
| `OCEAN_LYSOGENY_VIR` | `BIOSINO_BONUS/OCEAN_LYSOGENY_VIR/` | `4supfile_merged_combined_auto_curated_20220225.fna.gz` | 70,808,322 | 12,918 / 245,593,394 | `OEP00003431`, `OED00790271` |
| `PIRAB_VIBRIO_PHAGE` | `BIOSINO_BONUS/PIRAB_VIBRIO_PHAGE/` | `PirAB+_Vibrio_phage.fna.gz` | 122,075,955 | 17,058 / 421,385,453 | `OEZ00021877`, `OED01313257` |
| **Total** | | `166` files | **4,807,504,372** (*derived*, sum) | **1,304,497 / 9,230,537,910** (*derived*, sum) | |

Census: `c93_biosino_bucket_b_inputs.py census` on the relayed copies (unit `c93-biophgb-census`, *measured*,
`/tmp/if2453/c93/census.json`): every file and member is DNA FASTA (`by_alphabet` `dna` only; one directory entry in the
tar). Every set is a catalogue in which one record is one viral genome (vOTU, viral contig, excised provirus or phage
genome); the per-run members of `VentVirGenome.tar.gz` (`35` to `15,731` records each) are per-run vOTU lists, not bins,
so they were read record by record too.

## 2. Relay to the pod (single stream)

`scripts/orchestrator/relay_to_pod.sh --streams 1`, `--dry-run` first, run only while no other `relay_to_*` ran on
the laptop (another agent's relay of `ET1` was waited out). Files of 64 MiB and more to
`/stor/scratch/Wilke/if2453/bio-box-staging/BIOPHGB/dl/<tower dir>/`, the `155` smaller `GDSV2` files to
`/tmp/if2453/c93/dl/BIOSINO_GDSV2/` (*measured*, relay log, 10:03 to 10:13): Bucket B `6` files `3,237,835,884` B,
Bonus `3` files `282,082,307` B, `PPGD.tar.gz` `105,026,821` B, `26C_77.check.fasta` `68,203,147` B, the small `GDSV2`
files `1,114,356,213` B; `166` verified (each stream's sha256 equal to `tower`'s record), `0` failed, about `11.4` to
`12.4` MB/s per file.

## 3. Staging rules applied

- **Selection:** only the file (or glob) the amendment names in each directory (`BIOPHGB_SOURCES`); any other file is
  recorded in `skipped_members.tsv` as `not_in_c93_selection` (none was relayed, so the table is empty).
- **One object per set:** `biophgb_<set>.fna.gz`, so the stage has `11` source objects (card B-82's batched ingest
  splits only between objects); every object `redistributable: false` (DEC-80 (3): Biosino NODE terms, no open licence
  stated on the NODE records), `license` `Biosino NODE terms of use (...)`, `retrieved_at` the `date_utc` of `tower`'s
  `SOURCE_URLS.tsv`.
- **DEC-65:** metagenome-assembled records get the exact `20..1,000` bp DTR trim (circular) or stay linear; headers
  with `||<n>_partial` stay linear and whole. Two sets hold public-database records, staged as deposited (DEC-65 (2)):
  `53` `TBP_<n> Refseq <accession>` phage genomes in `TBPGD` and `218` `refcyanophage_genomes_<GenBank accession>`
  reference genomes in `CYANOPHAGE_VOTU` (*measured*, `grep -c` on the relayed files; `53 + 218 = 271`, *derived*),
  and the stage's DEC-65 tally counts `271` `insdc_linear` (*measured*).
- **Dedup:** exact `contig_uid` ownership against, in build order, the pod root's `contig_index` (`S1..SPX1` and the
  `19` `r26.11.4` stages `V2..GART2`, `/tmp/if2453/r10/root`), the `24` `r26.12.1` stages, the `19` earlier `r26.12.2`
  stages (`O4..SYMPLNT1B`) and C-92's `EXT2A`, `EXT2B`, `EXT2C`, `PHG2` (`default_owner_dirs()`; their `genomes.json` on
  the pod). The DEC-119 stages not yet staged when this ran (`ET1`, `V4`, `DRYPHG1`, `JGIEXTV1`, `ULR1A`, `ASG1`,
  `GTDB232A/B`) are not in the list; a contig they share with `BIOPHGB` is resolved at ingest by build order.
- **r232 status:** recorded, nothing removed (STAGING_WORKER_RULES).
- **Split:** a stage over `40,000,000,000` bp net new would be cut into `BIOPHGBA`, `BIOPHGBB`, ... (C-92's packer); it
  was not needed.

## 4. Stage `BIOPHGB`

Unit `c93-biophgb-stage` (image `bio-box-test_faec1f4.sif`, `nice 19`, `ionice -c 3`, `MemoryMax=32G`,
`CPUQuota=400%`, `--threads 4 --workers 3`), 11:01 to about 12:33 CST (*measured*, `systemctl --user is-active`
every 3 min), report `/tmp/if2453/c93/biophgb_stage_report.json`. All numbers in this table *measured* from that report.

| Metric | Value |
|---|---:|
| Viral genomes read | 1,304,497 |
| DEC-27 exact repeats (counted against the set of the later copy) | 27,226 (`OVPIN` 7,602; `PIRAB_VIBRIO_PHAGE` 6,941; `TBPGD` 4,111; `GDSV2` 2,982; `OCEAN_LYSOGENY_VIR` 2,285; `PPGD` 2,229; `VENTVIR` 942; `CYANOPHAGE_VOTU` 119; `PRE` 10; `GGV` 5) |
| **Distinct viral genomes** (`kind="virus"`, one contig each) | **1,277,271** (`GDSV2` 585,556; `VENTVIR` 391,224; `OVPIN` 107,135; `AMD` 72,210; `PRE` 56,279; `PPGD` 16,647; `TBPGD` 14,338; `GGV` 10,835; `OCEAN_LYSOGENY_VIR` 10,633; `PIRAB_VIBRIO_PHAGE` 10,117; `CYANOPHAGE_VOTU` 2,297) |
| DEC-65 outcomes (records) | 172,302 exact DTR trims (circular); 3,054 `partial` kept linear; 393 repeats `> 1,000` bp kept linear; 12 low-complexity kept linear; 15 header-circular without DTR; 271 public records as deposited; 1,128,450 linear |
| Circular genomes | 169,436 |
| Distinct contigs / bases | 1,277,271 / 8,564,962,615 bp |
| Held by earlier stages | 8,333 contigs / 271,954,251 bp in `45` stages (largest: `ARC2` 1,688; `MV1` 1,395; `GART2` 1,035; `V2` 987; `PHG2` 774; `V1` 463; `S1` 300; the rest in the template's `EXPECT` lines) |
| **Net new** | **1,268,938 contigs / 8,293,008,364 bp (8.293 Gbp, `<= 40` Gbp: one stage)** |
| Left out / skipped records / skipped members | 0 / 0 / 0 |
| gv-meta code screen (`<= 40` longest genomes per set, 411 sampled) | 406 code 11, 4 code 15 (`TBPGD` 2, `OVPIN` 1, `PPGD` 1), 1 code 25 (`CYANOPHAGE_VOTU`, an IMG/VR UViG of `205,544` bp, LLR `8.022`) |
| r232 status (`r232_status.tsv`) | 1,268,724 `not_visible_to_accession_test`; 1,882 `in_gtdb_r232_only` and 6,665 `accession_not_in_r232`, all `PIRAB_VIBRIO_PHAGE` proviruses named by their host assembly (`GCA_...`); none removed |
| `s2_check_inputs.py` | exit `0`, `problems: []`, `kinds: ["virus"]`, `codes: [11]`, `gene_call_mode: {"virus": "gv-meta"}` |

Template `BIOPHGB.conf`: `DEPTH=called` (net new `> 1.5` Gbp), `GENECALL_MODE=gv-meta`, `CRISPR=yes`, `AFTER=PHG2`
(preliminary; the `r26.12.2` chain card fixes the order), `INPUTS=/tmp/if2453/s2/inputs/BIOPHGB`, `45` `EXPECT=held_by`
lines. `stage_est.py conf ... --tree` exits `0` (section 6).

## 5. Staged files and the `tower` mirror

`/stor` holds only files of 64 MiB and more (AGENTS §7.3); the two set objects under 64 MiB sit with the metadata.
Bytes and sha256 *measured* by the staging script (`_sha256_file`) and checked again by the relay's stream hash on
`tower`.

| File | Pod directory | Bytes | sha256 |
|---|---|---:|---|
| `biophgb_ventvir.fna.gz` | `/stor/scratch/Wilke/if2453/bio-box-staging/BIOPHGB/` | 893,437,493 | `8fb7e6f5c08df4aeb7f9295c7e3da4fac8fe4a3ff9b8d4c73fb58faf88c7dbb3` |
| `biophgb_amd.fna.gz` | same | 419,545,126 | `fb82cf444630f10558b3791ab2d883d588034e70b4fc1b5e4ea884bc6f835d49` |
| `biophgb_gdsv2.fna.gz` | same | 337,163,132 | `d2c404e50fd774ba3da42c33470704e01d7b757fc58cf1fa607481f5f25686af` |
| `biophgb_ovpin.fna.gz` | same | 318,060,304 | `0b13c8af99da9ab0cb36cfc18382571a2483cf2213c76584386c2bb24bfc1636` |
| `biophgb_pre.fna.gz` | same | 200,442,962 | `a03eb43a8a4c2842077d7d8402e62885517a5d2dd7d9ff110c898ea5eb4e1437` |
| `biophgb_tbpgd.fna.gz` | same | 148,769,555 | `7993f79e9fe1b2c7d5a6b8ffc6b59d8445313095cad0bdead070abe3b00335d9` |
| `biophgb_ppgd.fna.gz` | same | 84,779,391 | `a84c2367ac35ec6f9e6f0d4d3fae92928fea579400b63a3e13877288d8b08d07` |
| `biophgb_pirab_vibrio_phage.fna.gz` | same | 76,682,760 | `0face681627efdf934f15b98d53a9f7062fca42d9cffb1e3db5e2e2c3636bae1` |
| `biophgb_ggv.fna.gz` | same | 74,579,838 | `ec7895f308333970bd6daa34e66b507ea6a35e316321ec25be93503f5df9e126` |
| `r232_status.tsv` | same | 132,990,531 | `658ca48844df11b02d8b19f797121361f7d55d9ab61bdc93e432cbb99e14a07d` |
| `records.tsv` | same | 127,790,822 | `69ef33c88f37d0debd27a871cc37d8a0672503513a81c40198930c8c5c9626ff` |
| `genomes.json` | `/tmp/if2453/c93/meta/BIOPHGB/` | 210,371,840 | `fcc0abb90c4f66b378024cca4e4bbf35abaf84ffedc7d3bbe461ec4b2fc401b2` |
| `biophgb_ocean_lysogeny_vir.fna.gz` | same | 57,239,151 | `1f0c75e04eae667dd961426b45fef0dfd840608801618f41b629226998958486` |
| `biophgb_cyanophage_votu.fna.gz` | same | 25,901,308 | `4ca810c5ef01fb92fe8e013e15962c1c98daf74c78fae34ec8465e88d6ed7d9b` |
| `dtr_trims.tsv` | same | 20,367,933 | `fbfa394374ddc9fb2017eb1a072a6cef2057a6ff706018d0af8f9d3981d95c51` |
| `objects_staging.json` | same | 5,530 | `4e3752cbcfe9f91e200962de8b389f7b2d9d3108aba2b8f4e193d2e002976bef` |
| `objects.json` | same | 5,343 | `d1907719d35082307b3f9eaefc066f30a55f4689859d5ba351675798fe1c3bb1` |
| `genetic_codes.tsv` | same | 102 | `630f2154fea63cc0aafa8bf6a9769b7f3154bbf26bbfef9498d0e4cddf264fd5` |
| `skipped_records.tsv` | same | 40 | `e2544c4afac327302c4b86b51b7ebe6a8320ff1b94ce1ff6b678d601129605eb` |
| `left_out.tsv` | same | 37 | `e47d9ae2bff2674c8c9b3398476f9496dc451647d79455392640532d102882ca` |
| `skipped_members.tsv` | same | 37 | `194dda73414c3ce014dcc4639bb7995476a518f6e432b95113f33fd7b984bbf9` |
| **21 files** | | **3,128,133,235** (*derived*, sum) | |

Mirror: `scripts/orchestrator/relay_to_tower.sh --streams 1` (`--dry-run` first), the `/stor` files then the
`/tmp/if2453/c93/meta/BIOPHGB/` files, into `tower:/mnt/user/research-bulk/bio-box/sources/BIOPHGB/` (*measured*,
mirror log, 12:34 to 12:40): `11` then `10` files verified by the stream hash, `0` failed, about `11` MB/s. Then on
`tower` `sha256sum -c SHA256SUMS`: `21` lines `OK`, no other file in the directory; `SHA256SUMS` sha256
`fb31cc4da70de62290bf7ff26546ac6ce6834466f161f759ea3c9bdbd1553efa` (*measured*, `tower`, 2026-12-11).

The `SUM=` lines of `BIOPHGB.conf` name `genomes.json`, `objects.json` and the `11` objects; `objects.json` gives each
object's path as `/tmp/if2453/s2/inputs/BIOPHGB/<name>`, so the orchestrating session copies all `21` files (or at
least those `13` and `records.tsv`) into one directory `INPUTS` on the instance.

## 6. Checks

All *measured* on `wilkcomp02`, 2026-12-11, in the image:
- `tests/r1/test_c93_biosino_bucket_b_inputs.py` failed first (`FileNotFoundError` for the missing script, `8 failed,
  2 skipped`); the public-record assertions added after the census failed first too (`assert ... in uids`); then
  `8 passed, 2 skipped` (normal and tools-hidden `PATH`; the template test skipped before the template existed). With
  `tests/r1/test_r232_index.py`, `tests/r1/test_r26_sync_sources_ledger.py`,
  `tests/r1/test_r27_december_release_names.py` and `tests/r0` after the template and this note: `305 passed`.
- `s2_check_inputs.py BIOPHGB genomes.json objects_staging.json`: exit `0`, `problems: []` (in the staging report).
- `stage_est.py conf stages/templates/BIOPHGB.conf --stage BIOPHGB --tree <tree>`: exit `0`
  (`DEPTH=called`, `GENECALL_MODE=gv-meta`, `CRISPR=yes`, `AFTER=PHG2`).
- `scripts/orchestrator/r26_sync_sources_ledger.py verify`: `OK: sources=242 url_forms=1100 conf_stages=76
  remainders_checked=12`, exit `0`.
- `/stor` files of this card are all `>= 67,108,864` B (smallest `biophgb_ggv.fna.gz`, `74,579,838` B).

## 7. Pod compute

`c93-biophgb-census` (one process) and `c93-biophgb-stage` (at most four processes under `CPUQuota=400%`), each started
only while at most one other staging unit (`c67-*`, `c68-*`) ran (the slot was waited for twice: 10:13 to 10:33, and
again before the 11:01 start); `STOP` files checked by both scripts. `/tmp/if2453/c93/{dl,work}` removed after the mirror
(*measured*: `/tmp/if2453/c93` now `434,548,137` B, the metadata, census and report). The relayed raw copies under
`/stor/scratch/Wilke/if2453/bio-box-staging/BIOPHGB/dl/` (`3,693,148,159` B, *measured*, `du -sb`) stay: nothing under
`/stor` is deleted (AGENTS §7.5).
