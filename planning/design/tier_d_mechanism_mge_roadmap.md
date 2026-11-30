# Tier D Roadmap: Mechanism, Unbinned-MGE & Multi-Modal Layer (`DEC-97`)

- **Date:** `2026-11-29`
- **Authority:** `DEC-97` (`planning/DECISIONS.md`), `DEC-50`, `DEC-59`, `DEC-60`, `DEC-69`, `DEC-70`, `DEC-71`, `DEC-80`, `DEC-86`, `DEC-91`, `DEC-94`, `DEC-96`, `AGENTS.md` §6 & §8.
- **Execution Status:** **DEFERRED (`DEC-97 (6)`)** — all Tier D downloads, code additions, and stagings are recorded for planning and **explicitly held until after the active `r26.11.4` -> `r26.12.1` -> `r26.12.2+` release train / when the PI gives the word to start**. Item `2` (`B-76`) carries an additional hold ("defer for now"), and Item `3` (`C-95` / `LGDEF1`) is additionally gated on the PI confirming his final custom HMM list before streaming `logan50`.

---

## 1. Why Tier D Pivots from Bulk MAGs to Mechanism & Unbinned MGEs

Across built `r26.11.3` (`119.90 Gbp` across `13` stages, *measured*, `2026-11-24_release_r26.11.3.md`), actively clustering `r26.11.4` (`287.03 Gbp` across `32` stages, *measured*, `STATUS.md` `H8`), staged `r26.12.1` (`438.24 Gbp` across `56` stages, *derived*, `CATALOG_GOAL.md`), staged `r26.12.2+` templates `C-86..C-91` (**`1,006.58 Gbp` across `75` stages**, *derived* sum of *measured* stage reports), and landed/streaming `tower` + pod reserves (`C-85`, `C-92`, `JGI_LR532`, `JGI_BONUS_POST2024`, `EEMC1`, `PEONY_PIGEON3`, `DRYAD_BONUS`, `BIOSINO`, `C-50`, `C-60`), `bio-box` already spans **`~2.08–2.22 Tbp` (*estimate*)** across `240` registered entries in `sources.yaml` (*measured*).

Three empirical laws measured inside `bio-box` explain why Tier D must reject further bulk MAG/isolate piles and instead target **unbinned mobile replicons, petabase-baited operons, dual-code/modified-base phages, intron-light eukaryotic transposons, surgical extreme niches, and `0-Gbp` functional/linkage sidecars**:

1. **Conspecific chromosomes are saturated; unbinned & viral replicons are not (`A-33`):** In `planning/measurements/2026-11-27_release_saturation.md`, conspecific GTDB strain stage `C5` yielded **`6,660.4` multi-genome (`k >= 3`) complete-ORF NR50 clusters/Gbp (*measured*, `wilkcomp02`, `2026-11-27`)** — **`8.45x` lower (*derived*: `56,295.0 / 6,660.4`)** than diverse species reps (`P1`: `56,295.0/Gbp`) and **`32.9x` lower (*derived*: `54,016.2 / 1,641.4`)** on brand-new `k >= 3` families (`1,641.4/Gbp`), whereas phages (`V1`: `59,491.3/Gbp`; `H1`: `91,829.8/Gbp`), uncultured archaea (`P6`: `41,458.5/Gbp`), and unbinned `>= 5 kb` environmental contigs (`SPX1`: `41,384.6/Gbp`) remain steep (*measured*).
2. **Operon synteny is `2.53x` further from saturation than single protein families (`A-33`):** At `119.90 Gbp` (`r26.11.3`), Good–Turing sample coverage for single complete-ORF NR50 families is **`C_hat = 87.57%` (`12.43%` singletons; `Chao1 = 53.19M`; *measured*)**, whereas **adjacent syntenic NR50 pair coverage is only `C_hat_pairs = 68.55%` (`31.45%` singletons — `2.53x` higher [*derived*: `31.45 / 12.43`]; `Chao1 = 167.82M`; *measured*)**. Multi-gene neighborhood diversity — not core chromosomal ORFs — is the binding bottleneck for defense, RNA-guided nuclease, RT, and polymerase system discovery.
3. **MAG binners discard `94–97%` of assembled bases and `~80–90%` of mobile defense/transposon loci (`C-42`):** In the `990`-sample SPIRE audit (`planning/measurements/2026-11-18_spire_pilot.md`), MQ/HQ MAG binning retained only **`2.96%` (terrestrial) to `5.73%` (aquatic) of assembled bases (*measured*)** — throwing away **`89.70%` (`3,057 / 3,408`, *measured*) of `TniQ` transposon loci, `75.0%` (`9 / 12`, *measured*) of CRISPR-associated `CAST` (`I-F3`, `I-B`, `V-K`) operons, and `80.0%` (`20 / 25`, *measured*) of minimal-Cas loci**, while `100%` (`12 / 12`, *measured*) of those unbinned `CAST` operons sat intact on `>= 5 kb` contigs. Yet only **`3 / 75` (`4.0%`, *derived*)** of built/staged `.conf` stages (`SPX1`, `LR1`, `LGRT1`) currently target unbinned primary metagenomic contigs.

---

## 2. Reconciled Baseline Inventory (`Tiers A–C`: `r26.11.3` through `r26.12.5+`)

| Wave / Horizon | Stages / Cohorts | Cum. Stages | Net New DNA (`Gbp`) | Cum. DNA (`Gbp`) | Status (`2026-11-29`) |
|---|---|---:|---:|---:|---|
| **1. Live `r26.11.3`** | `S1, P1..P6, H1, PL1, C5, V1, G1, SPX1` (`13` stages, *measured*) | `13` (*measured*) | `119.90` (*measured*) | **`119.90`** (*measured*) | Live searchable milestone (`102.34M` distinct proteins, `22.16M` NR50, *measured*). |
| **2. Cutting `r26.11.4`** | `V2..GART2` (`19` stages, *measured*) | `32` (*derived*) | `+167.14` (*measured*) | **`287.03`** (*measured*) | `19/19` stages built & backed up on `/stor` + `tower`; `245.08M` distinct proteins clustering (`hybrid-b1`). |
| **3. Staged `r26.12.1`** | `GRARE1..GBRMGD` (`24` stages, *measured*) | `56` (*derived*) | `+151.20` (*derived*) | **`438.24`** (*derived*) | `100%` staged on pod (`220.67 GB` *measured*) + mirrored to `tower`; `~400–430M` distinct proteins (*estimate*). |
| **4. Staged `r26.12.2..3` (`C-86..C-91`)** | `O4, GV2, HROM1, JGIUG1, ARC2, GHM1, SEGC1A/B, PROMGE1, BBSAG1, LR3A/B, LR4WWA..C, HOLOB1A/B, SYMPLNT1A/B` (`19` stages, *measured*) | **`75`** (*derived*) | **`+568.34`** (*derived*) | **`1,006.58`** (*derived*) | Deduped against `S1..GBRMGD`, `.conf` templates merged on `plan/task-cards`, mirrored to `tower`. |
| **5A. Landed/Streaming Unstaged Reserves (`r26.12.4..5`)** | `C-92` `EXT2`/`PHG2` (`~55 Gbp` *estimate*); `C-85` Stream 2 (`333.55 GB` *measured* landed: `GlobDB r232` delta, `GTDB R232` delta, `MGnify` non-human, `DSV70`, `ASG1`); `JGI_LR532` (`157.71 GB` *measured*); `JGI_BONUS_POST2024` (`153.46 GB` *measured*); `EEMC1` (`~60–110 Gbp` *estimate*); `PEONY_PIGEON3` (`17.17 GB`); `DRYAD_BONUS` (`12.27 GB`); `BIOSINO` HTTPS (`3.77 GB`) + Bucket B (`20.19 GB` *derived*); pod `JGIUG`/`SEGC` remainders (`~180–250 Gbp` *estimate*) | `+20–30` (*estimate*) | **`+~890–1,020`** (*estimate*) | **`~1.90–2.03 Tbp`** (*estimate*) | Landed on `tower`/`wilkcomp02` or streaming (`EEMC1`, `JGI_BONUS_POST2024`). |
| **5B. Gated `C-50` & `C-60` + `SPX2+`** | `C-50` RNA/cccRNA (`22.89 GB` on `tower`); `C-60` microbial eukaryotes (`26.57 GB` on `tower` + `IMG-UMAG` `14.44 Gbp` + `SMAGs`/`TOPAZ`); `SPIRE SPX2+` | `+8–14` (*estimate*) | **`+~160–250`** (*estimate*) | **`~2.08–2.22 Tbp`** (*estimate*) | Capability-gated (`C-50`, `C-60`) or post-`GlobDB r232` (`SPX2+`). |

---

## 3. Approved Tier D Scope & Deferral Rules (`DEC-97`)

On `2026-11-29` (`22:49 CST`), reviewing the Tier D survey, the PI approved Tier D with the following exact five-part scope and global deferral (`"don't execute this stuff now, defer until later"`):

### Pillar 1 — Zero-Download Quick Wins Already on `tower` / `/stor` (`C-94` + `W-45`) — **APPROVED (Deferred Execution)**
1. **Card `C-94` (`ULR1A` / `ULR1B` — Unbinned Long-Read & Extreme Vent Co-Assembly Rescue, `~12–28 Gbp` *estimate*, `0 GB` external download):**
   - `C-90` and `C-85` staged MAG bins while marking **`201.62 GB` (*derived*)** of primary long-read/vent co-assemblies already on `tower` as `skipped`:
     - `sources_incoming/LR_COMPOST/contigs.fasta.gz` (`17.14 GB` *measured*, thermophilic compost ONT co-assembly);
     - `sources_incoming/LR_ARC/` (`metaFlye` `13.45 GB` + `hifiasm-meta` `4.76 GB` = `18.21 GB` *measured*, Arctic permafrost/tundra HiFi+ONT co-assemblies);
     - `sources_incoming/DSV70/DSV70_assemblies.tar.gz` (`8.56 GB` *measured*, `70` deep-sea hydrothermal vent metagenome assemblies, also rescuing the `4,485` unsubmitted `DSV70` bins);
     - `sources_incoming/JGI_LR532/` (`157.71 GB` raw FASTA across `172` PacBio/ONT metagenomes *measured*, `DEC-89`).
   - Subtracting every `contig_uid` already owned by staged MAGs (`S1..SYMPLNT1B` + `DSV70_NCBI`) and retaining contigs `>= 10 kb` (`>= 5 kb` if circular/DTR/ITR or viral/plasmid hallmark-positive) recovers intact unbinned plasmids, active lytic jumbo phages, Borgs, and `CAST`/defense islands at `DEPTH=called` (`GENECALL_MODE=gv-meta-c25`).
2. **Card `W-45` (`refdb.yaml` Tier-D Expansion & Release-Rep Functional/Structural/Fitness Sidecar, `0.0 Gbp` sequence stages):**
   - **Full `PHROGs v4` (`38,880` families, `0` bytes download):** `refdb.yaml` (`phrogs_rnap`, `W-40`) already downloaded and SHA-256-verified `MSA_phrogs.tar.gz` (`54,225,574` B *measured*, `CC BY 4.0`, Zenodo `23342382`) and `phrog_annot_v4.tsv` (`3,831,481` B *measured*). Running deterministic `hmmbuild --seed 42` across all `38,880` MSAs resolves `pending: phrogs` (`refdb.yaml` lines 238–243) immediately.
   - **Full Defense, Anti-Defense & Modified-Base HMMs:** Promote full `DefenseFinder v3.1.0+`/`AntiDefenseFinder` (`>290` systems) and `PADLOC v2.0.0+` **already on `/stor/scratch/Wilke/if2453/fragdef/db/`**, and pin **`dbAPIS`** (`92` anti-prokaryotic immune system HMMs, *NAR* `2024`, `doi:10.1093/nar/gkad932`, *published*), **`AcrDB` + `Aca` HTH anti-CRISPR regulator beacons** (`doi:10.1093/nar/gkaa986`), **`TADB 3.0`** (`doi:10.1093/nar/gkad964`), and **`~20` modified-base phage biosynthesis HMMs** (`PurZ`, `DpoZ`, `DatZ`/`YfbR`, `DpdA1–4`, `QueC/D/E`, `Mom`, `Tet`/`5hmU`).
   - **Viral `3Di` Structural Folds (`BFVD` + `Viro3D`):** Register `BFVD v1` (`351,242` viral structures, `10 GB` tarball **already on `/stor`**) / `BFVD v3` (`5,776,417` viral structures, `bfvd.foldseek.com`, *published*) and `Viro3D` (`>85,000` ICTV structures, `doi:10.1038/s44320-025-00147-9`, *published*) for `Foldseek` dark-ORF annotation.
   - **Experimental Mutant Fitness (`FitnessBrowser` `feba.db`):** Map LBNL's `7,552` RB-TnSeq mutant-fitness experiments across `46` bacteria + `2` archaea (`doi:10.1038/s41586-018-0124-0`, `fit.genomics.lbl.gov`, *published*) onto `NR90`/`NR50` clusters (`essentiality`, `dna_damage_fitness_min`, `phage_stress`).
   - **Zero-Rebuild Architecture:** Scan the expanded HMM bundle **once per release against `NR90` representative proteins** (`< 90 min` at `40` cores *estimate*) and write a release-partitioned sidecar Parquet, requiring **`0` rewrites or re-scans of immutable L1 stages** (`AGENTS.md` §3.10).

### Pillar 2 — Planetary Spacerome & `metaHi-C` Host–MGE Linkage Graph (`B-76`) — **RECORDED, DEFERRED FURTHER ("record but defer for now")**
- **Card `B-76` (`mge_host_links` sidecar, `0.0 Gbp` sequence stages — lowest priority within Tier D per PI item `2`):**
  - Cross-search internal `l1_crispr` spacers (`MinCED` arrays across `75+` stages) + DOE JGI **`SpacerDB`** (`794.1M` raw / `~41M` unique matched spacers, Camargo *et al.* *Nat. Microbiol.* `2026`, `doi:10.1038/s41564-026-02480-7`, *published*) + physical `metaHi-C` contacts (`WWB_HIC/ALL_CITIES_anonymized.csv`, `69.7 MB` *measured* **already on `tower`**, matching `LR4WWC`) against viral/plasmid/MGE contigs (`mmseqs search --search-type 3`), recording host `genome_uid`/taxonomy, `5'`/`3'` PAM flanks, and self-targeting prophages.
  - **Status:** Recorded in `TASKS.md` and `CATALOG_GOAL.md` as **explicitly deferred behind the rest of Tier D** until the PI calls for it.

### Pillar 3 — `LGDEF1` Multi-Panel Petabase Super-Bait Over All `2.89B` `Logan v1.1` Contigs (`C-95`) — **APPROVED WITH SINGLE-SUBUNIT RNAPs INCLUDED; HELD FOR PI FINAL HMM ADDITIONS**
- **Card `C-95` (`LGDEF1`, `~15–35 Gbp` *estimate* at `>= 5 kb`):**
  - `LGRT1` (`C-64`) streamed just `0.9681%` (`2.447 / 252.71 GiB`, *measured*) of `logan50_c1.0_nonhuman_complete.fa.zst` in `19.93` CPU-min (*measured*) and yielded **`100.0%` (`378 / 378`, *measured*) net-new contigs** (`0` overlap with `27` stages).
  - Rather than streaming `logan50` separately for `LGRT2` (`C-64`), `LGNRNAP1` (`C-68`), and `LGCER1` (`W-44` `DEC-96`), **`C-95` unifies all petabase baiting into a single shared pass** (`~2,059` decompression CPU-min *derived* + `pyhmmer` across `< 300` CPU-min shard workers) over `100%` of `logan50` (`>= 5 kb` contigs, `>= 3` genes), **explicitly including**:
    1. **Single-subunit & single-polypeptide viral/organellar/phage RNA polymerases (`W-40` `ssrnap` super-panel — mandatory per PI item `3`):** `phrogs_rnap` (`6` palm-fold viral RNAPs), `vogdb_rnap` (`7` VOG models), `ssrnap_custom_seeds` (`seeds_palm.hmm` `N4_RNAP2_gp15/gp16`, `mito_invertron_rpo`, `psychro_autographi_rnap`, `basal_protist_rpot` + `seeds_dpbb.hmm` `crass_vrnap_dpbb`, `yono_dpbb`, `pgkl2_orf6/7_dpbb`), and Pfam/NCBIfam T7/ mitochondrial/chloroplast `RNA_pol` profiles (superseding `C-68`'s standalone `LGNRNAP1`);
    2. **`W-44` `Cerberus` / `Orthrus` / NOGD RecBCD-like repair-guards** (`CerC`, `OrtC`, `CerB`, `OrtB`, `Subtilase-ATPase`; fulfilling `DEC-96` Channel 0A);
    3. **`W-39` rare prokaryotic reverse transcriptases** (`ART-RT`, `UG`/`DRT`/`Abi`, retrons, `DGR`, `G2L`; superseding `LGRT2` and resolving the `696,795` deferred `LGRT1` hits + `764` large runs);
    4. **Class 2 RNA-guided systems & `OMEGA` ancestors** (`Cas9`, `Cas12`, `Cas13`, `IscB`, `IsrB`, rare `TnpB` clades, `Fanzor1`/`Fanzor2`, `Cas1`/`Cas4` Casposons);
    5. **`CAST` CRISPR-associated transposons** (`TniQ`, `TnsA/B/C`, `Cas12k`);
    6. **Prokaryotic/eukaryotic immune signaling & effectors** (short `pAgo`, `SIR2`, `TIR`, `SAVED`/`CARF`, `cGAS`/CD-NTase, viperins, gasdermins);
    7. **Phage anti-defenses & modified-base enzymes** (`AntiDefenseFinder`, `dbAPIS`, `Aca` HTH regulators, `PurZ`, `DpoZ`, `DpdA1–4`);
    8. **Open slot for additional PI-supplied HMMs:** **DO NOT launch `C-95`'s `logan50` scan until checking back with the PI for any additional custom HMM families he wishes to bundle into the one-pass bait panel (`DEC-97 (3)`).**

### Pillar 4 — Regio-Specific Dual-Code Phage Caller (`B-77`) & Autonomous Eukaryotic Giant Transposons (`C-96`) — **APPROVED (Deferred Execution)**
1. **Card `B-77` (`gv-dual` Regio-Specific Phage Gene Caller + `VDUAL1` Recoded & Modified-Base Viromes, `~3–8 Gbp` *estimate*):**
   - `pyrodigal-gv` in `src/biobox/l1/genecall.py` enforces **one genetic code (`11`, `4`, or `15`) per contig**. On regio-specifically recoded jumbo, Lak, and crAss phages (Borges *et al.* *Nat. Microbiol.* `2022`, `doi:10.1038/s41564-022-01128-6`), late structural blocks reassign `TAG`/`TGA` (`code 15`/`4`/`25`) while early anti-defense/regulator blocks use standard `code 11` — causing whole-contig `code 15`/`4` calling to read through early `TAG`/`TGA` stops and eclipse downstream `60–110 aa` anti-CRISPR/anti-defense ORFs.
   - Adds `gv-dual` (`2`-state regio-specific switch over `code 11` vs `code 15`/`4`/`25` runs) and stages `VDUAL1` combining regio-re-called recoded megaphages (preserving L1 stage immutability per `AGENTS.md` §3.10) with `metaGPA`/polymerase-selected **`2-aminoadenine` (`dZ` / `PurZ` / `DpoZ`)** and **`7-deazaguanine` (`DpdA1–4`)** modified-DNA viromes (`PRJNA627083`, `PRJNA940979`, Zhou/Sleiman/Pezo *Science* `2021`).
2. **Card `C-96` (`EUK_MGE1` — Intron-Light Autonomous Eukaryotic Giant Transposons, `~4–15 Gbp` derep *estimate*, zero `C-60` blocker):**
   - Unpacks **`starbase`** (`sources_incoming/EUK_STAR/starbase_v0.1.0-pre.sqlite`, **`5,493` fungal `Starship` `20–700 kb` giant transposons** in `382.24 MB` *measured* **already on `tower`**), fetches/stages `CC BY 4.0` **`STARSHIP_PLUS`** (`figshare:30417202`) & **`CAULIMO_EVE`** (`figshare:29646311`) (lifting their `R-11` batch-6 hold per `DEC-97 (4)`), filters CC0 **`Dfam 3.9` + open `Repbase`** to autonomous `>= 2.5 kb` protein-coding TEs (`Fanzor1`/`Fanzor2`, `Polintons`/`Mavericks`, `TERATORN` `180 kb` herpesvirus–*piggyBac* fusions, `Penelope` GIY-YIG+RT+ribozyme elements, `DIRS`), and adds `95%`-ANI dereplicated **`EUK-DSDNA-EVE`** (`zenodo:20336193`, `781,111` loci *published*, after 1-click Zenodo access request).

### Pillar 5 — Surgical Niche & Unbinned Grabs (`C-97`) + `C-50` & `C-60a` Fast-Paths — **APPROVED (Deferred Execution)**
1. **Card `C-97` (`EXT3` / `SYM4` / `ULR2` — Surgical Biological, Geochemical & Unbinned Long-Read Grabs, `~25–55 Gbp` *estimate*):**
   - Pre-registers all new URLs in `sources.yaml` (`DEC-50`, `AGENTS.md` §8) and fetches gently onto `tower` (when unheld):
     - **Chemically extreme unbinned sponge, bryozoan & tunicate holobionts (`D1.1`):** global HMA sponge metagenomes (`PRJEB51534`, `1,077` samples, Busch *et al.* `2022`), *Theonella* polyploid *Ca. Entotheonella* replicons + `pEnto` megaplasmids (`PRJNA222758`, Wilson *et al.* `2014` — rejected by CheckM contamination filters!), *Bugula*/*Endobugula* (`PRJNA322179`), *Lissoclinum*/*Endolissoclinum*/*Prochloron* (`PRJNA174587`), and *Trichoplax*/ctenophore cobionts;
     - **Insect, vector & chemosynthetic endosymbionts (`D1.2`):** **`iSymBase`** (`3,648` HQ insect symbionts, `2026`, *published*), attine ant *Pseudonocardia*/*Streptomyces* conflict microbiomes, hard/soft tick & tsetse DNA holobionts (*Midichloria*, *Coxiella*-like, *Sodalis* prophages), and unbinned *Bathymodiolus* / *Riftia* / *Olavius algarvensis* (`5` transposase-rich symbionts) chemosynthetic metagenomes;
     - **Radiolytic subsurface, serpentinizing springs, cryosphere time-capsules, *Myxococcota* & Biosino Bucket B (`D1.3`):** **`SUBSURF1`** (`zenodo.22053915`), Witwatersrand/TauTona (`PRJNA689616` *Desulforudis*), Kidd Creek (`PRJNA563685`), Sanford `DMMO` (`PRJNA531276`), IODP basement (`Exp 357`/`370`), hyperalkaline `pH 12` serpentinizing springs (The Cedars `PRJNA351917`, Cabeço de Vide, Voltri, Hakuba Happo), **`Guliya` `41-kyr` glacier virome** (`1,705` vOTUs, `PRJNA1079263`), **`Kap København` `2-Myr` Early Pleistocene assemblies** (`PRJEB55522`), **`MYXO1`** (`154` `9–16 Mbp` predatory *Myxococcota*), curated *Adnaviria*/Asgard archaeal viruses, and Biosino Bucket B (`TBPGD` `660 MB` Transposable Phages, `C-93`);
     - **High-N50 unbinned soil ONT & top-4 `SPIRE` unbinned biomes (`D2.2`):** unbinned `>= 10 kb` contigs from **Microflora Danica `PRJEB58634`** (`125` Danish soil/bog/sediment ONT R10.4 primary assemblies = `254.7 Gbp` raw *measured* in `C-56`, subtracting `MFD_LR` MAGs & `MFD_PLAS` circular plasmids) plus `>= 10 kb` unbinned contigs from `C-42`'s `4` steepest `SPIRE` habitats (`aquatic:briny water` `696k` NR50/Gbp, `terrestrial:subsurface` `648k/Gbp`, `aquatic:benthic` `593k/Gbp`, `host-associated:plant host` `568k/Gbp`, *measured*).
2. **Cards `C-50` & `C-60a` (Zero-Download Fast-Paths for `41+ GB` Already on `tower`):**
   - **`C-50` (`Obelisks`, `Ambiviruses`, `ViroidDB`, `RVMT`, `LucaProt` — `22.89 GB` *measured* on `tower` + `DSR-RNA`):** implement `cDNA` (`U -> T`) normalization, circular wrap-around ORF calling on `< 5 kb` `cccRNAs`, and pinned `RdRp`/`Oblins`/hammerhead-ribozyme HMM+CM models (`planning/design/C-50_rna_viruses.md`).
   - **`C-60a` (`DEPTH=annotated` Multi-Exon GFF3 CDS Splicer Wave 1 — `~19 GB` *measured* on `tower`):** implement the spliced GFF3 CDS extractor + multi-exon coordinate representation first to ingest **`1,541` (*derived*: `1,154` `EUK_Y1000` Saccharomycotina yeasts + `387` `EUK_VEUPATH_*` amoebae, kinetoplastids, apicomplexans, oomycetes, microsporidia, and basal fungi)** already sitting with curated GFF3s on `tower`, without waiting for heavyweight *de novo* `Augustus`/`Helixer` nuclear gene prediction.

---

## 4. Explicit Anti-Targets (Excluded from Tier D under `DEC-97 (6)`)

| Excluded Dataset | Published Scale | Quantitative Reason for Rejection (`A-33`, `C-42`, `DEC-69`, `DEC-70`) |
|---|---:|---|
| **`AllTheBacteria v0.2+`** (`2.44M` clinical isolates) | `~9–10 Tbp` (*estimate*) | `>85%` (*published*) clonal clinical *Salmonella*, *E. coli*, *S. aureus*, *M. tuberculosis*, *K. pneumoniae*; `32.9x` lower brand-new family yield/Gbp (`A-33`) and severe clonal linkage disequilibrium skewing synteny p-values. |
| **Non-Rep Human Gut MAG Piles** (`mOTUs` `2.83M`, `UHGG` non-reps, `C1..C4/C6`) | `~7–8 Tbp` (*estimate*) | Species reps are already in `S1`, `G1`, `GlobDB r232`, `LR2`, `BBSAG1`, and `HROM1`, while MAG binners already discarded the unbinned plasmids/phages (`C-42`). |
| **Contig-Less Single-ORF / Protein Catalogs** (`OMG` `1.254 TB`, `OMD2` `157 GB`, `NX2_CSMC` `18 GB`, `MGnify Proteins`, `ESM Atlas`) | `>4B` isolated ORFs (*published*) | Zero synteny (`0` neighbor slots, `0` IGRs, `0` CRISPR arrays). Violates `DEC-69`. Precomputed `3Di` viral structures enter `refdb.yaml` (`W-45`), never as stage rows. |
| **Unbaited Bulk `Logan v1.1`** (`27.3M` SRA runs) | `~0.90 Pbp` (*published*) | `~2,000x` (*derived*) larger than `r26.12.1`; `C-95` (`LGDEF1`) captures its intact `>= 5 kb` rare operons in `< 0.005%` (`~15–35 Gbp` *estimate*) of the bases. |
| **Bilaterian Animal mtDNAs (`O2_left_for_later`) & Bulk Plant/Vertebrate Nuclear Genomes** | `15,801` mtDNAs + `>5 Tbp` nuclear | Same `13` OXPHOS subunits (`~0` new families) or `70–90%` repetitive intron bloat; `C-96` (`EUK_MGE1`) extracts autonomous transposon/defense cargo in `< 1%` of the bases. |

---

## 5. Summary Table of Deferred Tier D Cards (`planning/tasks/TASKS.md`)

| Card | Tier | Pillar | Gate / Deferral Condition (`DEC-97`) | Net DNA / Disk Impact |
|---|:-:|---|---|---:|
| **`C-94`** | **L** | `ULR1A/B` zero-download unbinned long-read & vent rescue | Deferred behind active `r26.11.4`..`r26.12.2+` train | `0 GB` fetch; **`+12–28 Gbp`** (*estimate*) |
| **`W-45`** | **M** | `refdb` Tier-D (`PHROGs v4` `38,880` HMMs + Defense/Anti-Defense + `BFVD` `3Di` + `FitnessBrowser`) on `NR90` reps | Deferred behind active release train | **`0.0 Gbp`**; `~15–25 GB` sidecar (*estimate*) |
| **`B-77`** | **M** | `gv-dual` regio-specific phage caller + `VDUAL1` recoded & `dZ`/`7-deazaguanine` viromes | Deferred behind active release train | **`+3–8 Gbp`** (*estimate*) |
| **`C-96`** | **M** | `EUK_MGE1` intron-light eukaryotic `Starships`, `Fanzor`/`Polinton`/`Penelope` TEs & `EUK-DSDNA-EVE` | Deferred behind active release train (`0` `C-60` blocker) | **`+4–15 Gbp`** (*estimate*) |
| **`C-97`** | **L** | `EXT3`/`SYM4`/`ULR2` surgical sponge, `iSymBase`, radiolytic mine, `Guliya` `41-kyr`, `PRJEB58634` ONT & top-4 `SPIRE` | Deferred until `tower` queue clears & PI unholds Tier D | **`+25–55 Gbp`** (*estimate*) |
| **`C-50` + `C-60a`** | **M** | Landed `Obelisk`/`Ambivirus`/`cccRNA` (`22.89 GB`) + `1,541` GFF3-spliced `Y1000+`/`VEuPathDB` microbial eukaryotes | Deferred behind active release train | `0 GB` Wave-1 fetch; **`+25–40 Gbp`** (*estimate*) |
| **`C-95`** | **M** | `LGDEF1` `100%` `logan50` multi-panel super-bait (**incl. `W-40` single-subunit RNAPs**) | **Deferred + GATED on PI confirming final custom HMM list before scan** | **`+15–35 Gbp`** (*estimate*) |
| **`B-76`** | **M** | `mge_host_links` planetary `CRISPR` spacerome + `WWB_HIC` host–MGE graph | **Recorded, explicitly deferred further ("defer for now")** | **`0.0 Gbp`**; `~6–18 GB` Parquet (*estimate*) |
