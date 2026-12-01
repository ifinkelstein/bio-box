# Planning, Decisions, Design Notes, and Measurements (`planning/`)

This directory holds the **live governance, catalog roadmap, active architecture designs, task queue, and empirical measurement records** of `bio-box`. For the repository-wide entrypoint, see [`../DOCS.md`](../DOCS.md).

## 1. Authority & Live State

| File | Role |
|---|---|
| [`DECISIONS.md`](DECISIONS.md) | **Highest authority (`DEC-01`..`DEC-98`)**: append-only record of PI and tier-`H` architectural, operational, and catalog-scope decisions |
| [`CATALOG_GOAL.md`](CATALOG_GOAL.md) | **Corpus goal, build order, and deferred-data register (`DEC-59`, `DEC-60`, `DEC-69`, `DEC-79`..`DEC-98`)**: what is built, what is staged on disk, what selection filters left for later, and which external/niche/Tier-D sources are queued |
| [`tasks/STATUS.md`](tasks/STATUS.md) | **Live operational status**: active release/stage builds on `wilkcomp02`, merged card table, and open PI items |
| [`tasks/TASKS.md`](tasks/TASKS.md) | **Task cards (`A-*`, `B-*`, `C-*`, `D-*`, `E-*`, `F-*`, `W-*`)**: self-contained specifications for code, staging, measurement, and design work |

## 2. Architecture, Search, Sizing & Source Surveys

| Path | Role |
|---|---|
| [`data_layer_and_tests.md`](data_layer_and_tests.md) | L0–L5 table responsibilities, sequence store contracts, and plan test IDs (`C-`, `L-`, `R-`, `Q-`, `A-`, `D-`, `G-`, `K-`) |
| [`search/SEARCH_PLAN.md`](search/SEARCH_PLAN.md) | Custom-HMM search, search packs, locus neighbourhoods, tiers `ST0`–`ST5`, and `S-*` test contracts (supporting round notes in `search/01_*.md`..`07_*.md`) |
| [`tests/TEST_ARCHITECTURE.md`](tests/TEST_ARCHITECTURE.md) | Operation registry (`O-*`), failure modes (`F-*`), metamorphic relations (`MR-*`), synthetic/null worlds, and test rings `R0`–`R5` |
| [`sources_and_sizing.md`](sources_and_sizing.md) | `wilkcomp02` resource envelope, sequence-store byte rates, and stage sizing formulas |
| [`sources_metagenomic_survey.md`](sources_metagenomic_survey.md) | Survey of metagenomic MAG, viral, plasmid, and assembly collections |
| [`sources_from_s41467-026-79223-z.md`](sources_from_s41467-026-79223-z.md) | Cross-check of microbial/metagenomic databases named in recent literature against `bio-box` scope |
| [`footprint_request.md`](footprint_request.md), [`preflight_gaps.md`](preflight_gaps.md) | Shared-server footprint request and initial pre-mortem gap checklist |

## 3. Focused Design Notes (`planning/design/`)

| Design Note | Topic |
|---|---|
| [`design/C-38_import_depths.md`](design/C-38_import_depths.md) | Three stage import depths (`stored`, `called`, `annotated`), `--min-contig-len`, `domain_state`, and on-hit annotation rounds (`DEC-54`) |
| [`design/C-49_tiers.md`](design/C-49_tiers.md) | Storage tiers across `wilkcomp02` `/tmp`, `/stor/work`, and the `tower` NAS (`DEC-66`, `DEC-83`, `bio-box release retire`) |
| [`design/A-35_cold_stage_tiering.md`](design/A-35_cold_stage_tiering.md) | Cold-tiering completed stages' `>= 64 MiB` files onto pod `/stor/work` (mirrored to `tower`) via `archived/stage=<S>.json` (`DEC-98 (2)`, card `A-35`) |
| [`design/C-48b_sample_env_dim.md`](design/C-48b_sample_env_dim.md) | Joining GOLD, IMG/M, SPIRE, ENA, and GlobDB environmental/biome metadata into DuckDB dimension tables |
| [`design/B-37_split_clustering.md`](design/B-37_split_clustering.md) | Splitting MMseqs2 NR90/NR50 clustering into bounded `< 300` CPU-minute part processes (`DEC-29`, `DEC-38`) |
| [`design/hybrid_linclust_nr90_cascade_nr50.md`](design/hybrid_linclust_nr90_cascade_nr50.md) | Hybrid `linclust NR90 + cascade NR50` (`hybrid-b1`) clustering architecture and `r26.11.4` / `r26.12.1+` scaling envelope (`DEC-77`, `DEC-82`) |
| [`design/A-28_bare_metal_compute.md`](design/A-28_bare_metal_compute.md) | External bare-metal & UT TACC `nvdimm` burst compute evaluation and sync boundary for `r26.12.1+` (`A-28`) |
| [`design/B-47_inferred_domains.md`](design/B-47_inferred_domains.md) | Representative-based Pfam domain projection vs full scans and cross-stage measured-row copying (`DEC-35`, `DEC-62`) |
| [`design/C-21_shared_contigs.md`](design/C-21_shared_contigs.md) | First-stage contig ownership and multi-genome contig membership (`DEC-26`, `DEC-27`) |
| [`design/0-08_ncrna_models.md`](design/0-08_ncrna_models.md) | Curated Rfam 15.1 `prok-2` (`770` models) intergenic ncRNA scanning with clan competition (`DEC-28`, `DEC-30`) |
| [`design/F-01_pair_stats.md`](design/F-01_pair_stats.md) | Streaming genomic neighbourhood pair statistics (`l4_pair_stats`) and enrichment calibration (`F-01`) |
| [`design/W-25_flanks.md`](design/W-25_flanks.md), [`design/W-25_flank_tools_review.md`](design/W-25_flank_tools_review.md) | `bio-box nbr flanks` locus context grouping, UPGMA trees, and synteny figures |
| [`design/C-50_rna_viruses.md`](design/C-50_rna_viruses.md) | Tier-`H` design proposal for RNA viruses, Obelisks, and viroid-like circular RNAs (`C-50`, `DEC-60 (2)`, `DEC-69`) |
| [`design/C-60_microbial_eukaryotes.md`](design/C-60_microbial_eukaryotes.md) | Tier-`H` design proposal for microbial eukaryotes, intron-aware calling, and giant-virus hosts (`C-60`, `DEC-69`) |
| [`design/pLM_remote_system_search.md`](design/pLM_remote_system_search.md) | Design plan for protein language model (pLM) remote homology and multi-gene defense-system search |
| [`design/W-38a_bakeoff_protocol.md`](design/W-38a_bakeoff_protocol.md) | `W-38a` GPU pLM & `3Di` remote-homology bake-off gate protocol on `wilkcomp03` (`SD-21`) |
| [`design/pLM_literature_and_citations.md`](design/pLM_literature_and_citations.md) | Verified bibliography, `PMCID`/`PMID`/`DOI`/`OpenAlex` registry (`pLM_literature_and_citations.json`), pipeline mechanics, and OpenAlex forward-citation map for pLM/gLM/`3Di`/residue-alignment discovery (`W-38f`, `DEC-90`) |
| [`design/recbcd_like_defense_discovery.md`](design/recbcd_like_defense_discovery.md) | Dissection of `Cerberus` (`CerABC`) and `Orthrus` (`OrtABC`) RecBCD/AdnAB-like defense regulators, verified PubMed/PMC/OpenAlex registry (`recbcd_like_defense_literature.json`), Koonin/Makarova/Aravind modular seed-and-walk & `NOGD` discovery plan, and testable bioinformatic hypotheses for `r26.12.2+` (`W-44a`, `DEC-94`) |
| [`design/tier_d_mechanism_mge_roadmap.md`](design/tier_d_mechanism_mge_roadmap.md) | Deferred **Tier D (`Mechanism, Unbinned-MGE & Multi-Modal Layer`, `DEC-97`)** roadmap (`ULR1`, `W-45` `PHROGs v4`/Defense/`BFVD`/`FitnessBrowser`, `B-76` host–MGE graph, `C-95` `LGDEF1` `logan50` super-bait with `W-40` single-subunit RNAPs, `B-77` `gv-dual`, `C-96` `EUK_MGE1`, `C-97` surgical niches, `C-50`/`C-60a` fast-paths, and explicit anti-targets) |
| [`design/storage_decisions_draft.md`](design/storage_decisions_draft.md) | Working draft that led to `DEC-65`..`DEC-67` |

*(Tier-`H` design proposals [`design/C-50_rna_viruses.md`](design/C-50_rna_viruses.md), [`design/C-60_microbial_eukaryotes.md`](design/C-60_microbial_eukaryotes.md), [`design/F-01_pair_stats.md`](design/F-01_pair_stats.md), [`design/A-28_bare_metal_compute.md`](design/A-28_bare_metal_compute.md), and [`design/W-38a_bakeoff_protocol.md`](design/W-38a_bakeoff_protocol.md) await PI sign-off in [`tasks/TASKS.md`](tasks/TASKS.md).)*

## 4. Empirical Measurements (`planning/measurements/`)

- Browse **[`measurements/README.md`](measurements/README.md)** for the complete topical index of stage builds, rolling releases, benchmarks, and scaling studies.
