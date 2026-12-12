# Stage `JGIEXTV1` and `JGIEXTM1` (JGI post-2024 extremophile and virome metagenomes) on the OCI instance for `r26.12.2` (card C-105, DEC-92, DEC-119, DEC-120)

- **Date and hosts:** 2026-12-11, the OCI instance (`biobox-bm-opt3-r26-12-1`, `ubuntu@150.136.44.182`), `tower` and
  `wilkcomp02` (tests and the ledger check only). Every number is *measured* on the named host on 2026-12-11 by the
  command or file named, *derived* (formula and inputs given), or *estimate* (AGENTS §6). Times UTC (CST = UTC-6).
- **Card as amended 2026-12-11:** the `153` assemblies are `26` soil viromes and `127` bulk cellular metagenomes, so
  kinds are not mixed: `JGIEXTV1` = the viromes (`kind=virus`, `gv-meta`, DEC-65 trimming, `DEPTH=called`);
  `JGIEXTM1` = the bulk metagenomes as single-contig prokaryote genomes, `GENECALL_MODE=gv-meta` (DEC-71 (1), as
  `SPX1`, `LR1`, `JLR1`), `CRISPR=yes`. Both `redistributable: false` (JGI Data Utilization Policy, DEC-80 (3)), both
  contigs `>= 5 kb`.
- **Code:** `scripts/stress/build_stage_pod/c105_jgi_extreme_virome_inputs.py` (`verify`, `select`, `stage`); tests
  `tests/r1/test_c105_jgi_extreme_virome_inputs.py`; templates
  `scripts/stress/build_stage_pod/stages/templates/JGIEXTV1.conf` and `JGIEXTM1.conf`. On the instance the tree copy
  is `/tmp/if2453/c105tree` (the scripts' sha256 equal to the branch's, *measured* `sha256sum`), the work directory
  `/tmp/if2453/c105work`; every step ran in the image `bio-box_faec1f4.sif` in a detached unit of
  `biobox_backfill.slice` at `nice 19`, `MemoryMax=64G`, `CPUQuota=200%`, `--workers 2 --threads 2` (DEC-120 (1): at
  most 2 threads while `RELAY_READY` is absent).

## 1. Inputs

`tower:/mnt/user/research-bulk/bio-box/sources_incoming/JGI_BONUS_POST2024/` (`sources.yaml`
`jgi_portal_post2024_bonus_r26_12`), copied to the instance's `/tmp/if2453/incoming/JGI_BONUS_POST2024/` by the
DEC-120 relay (STATUS.md). On the instance: `153` zips, `SHA256SUMS` of `153` lines with sha256
`7698f3a30c2cd87be2d11857deed570336c161556b014583be7668e22372d7f4` (the value `sources.yaml` records); `sha256sum -c`
gave `153` `OK`, `0` failures (*measured*, `c105work/logs/verify.log`, 20:09). Each zip holds one FASTA member and a
`Download_*_File_Manifest.csv`; the member's md5 equals the manifest's for all `153` (*measured*, census, and again
while staging). Members: `153,456,662,101` B of FASTA (*measured*, sum of member sizes; equal to the `153.46 GB` of the
fetch record), `191,281,225` records, `147,491,861,849` bp (*measured*, census `census/census.json`).

### 1.1 Census (*measured*, `c105_summary.py` over `census.json` and the IMG/M metadata `census_img_m_meta.tsv`)

| Class (by the JGI Genome/Metagenome Name) | Study (IMG/M) | Assemblies | bp | Contigs `>= 5 kb` | bp `>= 5 kb` |
|---|---|---:|---:|---:|---:|
| virome | Hopland pasture soil, CA (`H2O` and `H218O` treatments) | 14 | 9,041,670,508 | 126,091 | 1,666,182,849 |
| virome | IAREC grassland soil, WA (`SM14xx_vDNA`, `VI_1..3`) | 8 | 625,464,738 | 5,775 | 109,129,120 |
| virome | Tijnje peat soil, NL (killed/live viruses) | 2 | 4,698,926,236 | 66,934 | 749,950,393 |
| virome | Lyon soil microcosm, FR (two versions of one assembly) | 2 | 5,437,192 | 54 | 659,378 |
| metagenome | Lake Neusiedl-Seewinkel saline-alkaline lakes, AT | 36 | 89,848,673,704 | 1,431,520 | 14,215,181,669 |
| metagenome | Great Boiling Spring hot-spring sediment, NV | 30 | 4,759,680,313 | 102,843 | 1,159,295,934 |
| metagenome | Methane-rich environments (oil wells TX, shale gas BC; all `covtest` subsamples) | 24 | 2,375,127,115 | 48,387 | 675,969,438 |
| metagenome | Canadian Arctic permafrost | 23 | 21,106,594,821 | 280,180 | 2,980,259,713 |
| metagenome | Yellowstone hot springs (three studies) | 6 | 2,208,252,660 | 49,303 | 593,744,797 |
| metagenome | MONet soils, US | 3 | 11,183,912,949 | 114,245 | 1,135,103,546 |
| metagenome | CRREL permafrost tunnel, AK | 2 | 391,694,564 | 4,929 | 54,986,483 |
| metagenome | IAREC grassland soil, WA (bulk) | 2 | 333,286,671 | 3,808 | 58,549,437 |
| metagenome | Supraglacial, Antarctica and Canada | 1 | 913,140,378 | 8,886 | 80,516,250 |
| **all viromes** | | **26** | 14,371,498,674 | 198,854 | 2,525,921,740 |
| **all metagenomes** | | **127** | 133,120,363,175 | 2,044,101 | 20,953,607,267 |

(The Yellowstone row is the sum of the census's three Yellowstone studies: `1 + 2 + 3` assemblies.) A name is a virome
when it matches `viral`/`virus`, a `vDNA` library or the IAREC `VI_n` set (`virome_by_name`); "Environmental" does not
match. No record is non-IUPAC in either class.

### 1.2 Assemblies left out (the selection, `select.json`, *measured*)

| OID | Short name | Kind | Reason |
|---|---|---|---|
| `3300068083` | `Soivir21_15_3_30` | virus | earlier version of `3300082997` (`MGVirv2`, "MG Viral_T21_15_3_30(v2)"): identical member md5, the later OID kept |

**`covtest` subsamples.** The set holds `24` `covtest` assemblies, `12` samples (`6` Texas oil wells, `6` British
Columbia shale-gas wells) each assembled from a `2 Gb` and a `4 Gb` read subsample, and **no full assembly of any of
those `12` samples**. The card leaves a `covtest` assembly out only when the full assembly of its sample is in the set,
so all `24` are staged (`2 Gb`: `18,753` contigs / `258,036,174` bp `>= 5 kb`; `4 Gb`: `29,634` / `417,933,264` bp;
*measured*, census). The `2 Gb` and `4 Gb` assemblies of one sample share reads, so their contigs overlap in content
though rarely exactly (exact `contig_uid` repeats are written once, §3). See the open question in the card report.

Of `13_LS_MG(v2)` (`3300082057`) only the `v2` assembly is in the set.

## 2. `JGIEXTV1` (the viromes)

A detached unit running `c105work/scripts/run.sh V` (20:47 to 20:57, file times of `logs/`): `stage --stage JGIEXTV1
--kind virus`, then `s2_check_inputs.py`.

1. `25` assemblies staged (the `26` viromes less `3300068083`); every record of `>= 5 kb` read, IUPAC checked;
2. DEC-65 (1) on each (card C-78's `dec65`): an exact `20..1,000` bp terminal repeat trimmed once and the contig marked
   circular;
3. one-contig `kind="virus"` genomes, genetic code `11` in `genomes.json` (`gv-meta` calls codes `11`, `4` and `15`
   per gene), `assembly_quality="contig"`;
4. a contig in two assemblies is written once (DEC-27);
5. exact `contig_uid` ownership by card C-92's bounded DuckDB join against the `56` root stages of the instance's
   root `/tmp/if2453/oci_root` (`S1..GBRMGD`, `root_stages.txt`) and the `23` staged `r26.12.2` stages `O4, GV2,
   HROM1, JGIUG1, ARC2, GHM1, SEGC1A, SEGC1B, PROMGE1, BBSAG1, LR3A, LR3B, PHG2, SYMPLNT1A, SYMPLNT1B, EXT2A, EXT2B,
   EXT2C, LR4WWC, ET1, ASG1, GTDB232A, GTDB232B` (`LR4WWA`, `LR4WWB`, `HOLOB1A`, `HOLOB1B` stay for plan A′, DEC-119
   (1)); a held contig is staged and counted held.

### 2.1 The stage (*measured*, `stage_report.json`, `s2_check_inputs.py`)

| Metric | Value |
|---|---:|
| Assemblies staged / left out | 25 / 1 |
| Records read / bases read | 19,915,967 / 14,368,780,078 |
| Records `< 5 kb` (left out, `left_out.tsv`) | 19,717,140 (11,843,188,027 bp) |
| Records under `5 kb` after a DTR trim | 6 |
| Exact DTR trims (circular) / repeats over `1,000` bp kept linear | 1,225 / 2 |
| Exact repeats across assemblies (written once) | 477 |
| **Distinct contigs = genomes** | **198,344** (1,183 circular) |
| Distinct bases | 2,500,684,257 |
| Held by earlier stages | 3,108 contigs, 146,593,912 bp (`MV1` 2,781 / 135,190,306; `MV2` 325 / 11,351,014; `MVEUKV` 2 / 52,592) |
| **Net-new contigs / bases** | **195,236 / 2,354,090,345 bp (2.354 Gbp)** |
| Objects | 10 (`jgiextv1.part-00000..00009.fna.gz`, each at most `2^28` B of FASTA) |
| `s2_check_inputs.py JGIEXTV1` (full byte pass) | `problems: []`, `kinds: ["virus"]`, `codes: [11]`, `gene_call_mode: {virus: gv-meta}`, `198,344` genomes, `1,183` circular rows |

Depth: `2.354` Gbp new is above the `1.5` Gbp line, so `DEPTH=called`; `GENECALL_MODE=gv-meta`; `CRISPR=yes`.

## 3. `JGIEXTM1` (the bulk metagenomes)

Unit `c105-stage-m` (20:57:57 to 21:58:18, `systemctl`/`journalctl`; `run.sh M`): `stage --stage JGIEXTM1 --kind
prokaryote`, owners as §2 step 5 plus `JGIEXTV1`, then `s2_check_inputs.py`. Steps 1, 3 (`kind="prokaryote"`), 4 and
5 of §2; no DEC-65 trimming (every contig linear and whole, DEC-71 (1)).

### 3.1 The stage (*measured*, `stage_report.json`, `s2_check_inputs.py`)

| Metric | Value |
|---|---:|
| Assemblies staged / left out | 127 / 0 |
| Records read / bases read | 171,359,886 / 133,120,363,175 |
| Records `< 5 kb` (left out, `left_out.tsv`, one row per assembly) | 169,315,785 (112,166,755,908 bp) |
| Non-IUPAC records | 0 |
| Exact repeats across assemblies (written once) | 9,255 |
| **Distinct contigs = genomes** | **2,034,846** (none circular) |
| Distinct bases | 20,847,819,286 |
| Held by earlier stages | 578 contigs, 16,522,554 bp: `MV1` 188 / 5,702,171; `PL3` 121 / 2,230,488; `SYMPLNT1B` 86 / 1,702,782; `JGIUG1` 50 / 2,289,719; `V2` 43 / 2,083,528; `JGIEXTV1` 28 / 911,972; `MVEUKV` 22 / 237,162; `MV2` 19 / 705,364; `MIR2` 18 / 233,378; `H1` 2 / 418,673; `EXT2C` 1 / 7,317 |
| **Net-new contigs / bases** | **2,034,268 / 20,831,296,732 bp (20.831 Gbp)** |
| Objects | 79 (`jgiextm1.part-00000..00078.fna.gz`, each at most `2^28` B of FASTA) |
| `s2_check_inputs.py JGIEXTM1` (full byte pass) | `problems: []`, `kinds: ["prokaryote"]`, `codes: [11]`, `2,034,846` genomes, `0` circular rows, `0` contigs in no object; `358.6` s, peak RSS `2.02` GB |

`20.831` Gbp new is under the `40` Gbp of a single stage (B-82; DEC-119 (2)), so `JGIEXTM1` is one stage of `79`
B-82-sized objects. Depth: `DEPTH=called`; `GENECALL_MODE=gv-meta` (DEC-71 (1)); `CRISPR=yes`.

The amendment's census figures (`20.832` and `2.371` Gbp new, *measured* by the census pass with `21` of the
`r26.12.2` stages) agree with the staged `20.831` and `2.354` Gbp to under `0.01%` and `0.7%` (*derived*: the census's
distinct bp less held bp by class in `census/owners.json`, `20,847,482,817 - 15,610,582` and
`2,500,451,362 - 129,415,744`, against `stage_report.json`). The stage runs compared two more owners (`GTDB232A`,
`GTDB232B`) and, for `JGIEXTM1`, `JGIEXTV1`; and a DTR-trimmed virome contig takes the `contig_uid` of its trimmed
sequence, which is the likely reason (not checked contig by contig) that `JGIEXTV1` found more of its contigs in `MV1`
than the census did (`2,781` against `2,488`).

Unit resources (*measured*, `systemctl`): `110.5` CPU-minutes for the whole unit (staging, ownership join and the
check; each process under the `300` CPU-minute limit); cgroup memory peak `64.0` GB, which is the page cache of the
zips read under `MemoryMax=64G` (anonymous memory `1.35` GB at 21:20, `memory.stat`; each Python process about
`1.3` GB RSS).

### 3.2 Overlap with `r26.12.2` stages staged after these (*measured*, unit `c105-later-owners`, about 21:59)

`V4` (C-67 part 2) and `BIOPHGB` (C-93) were staged on the instance after the two runs began, so neither run compared
them. The same bounded join (`c105work/scripts/later_owners.py`, `records.tsv` against their `genomes.json`, `V4`
first): `JGIEXTV1` shares `1` contig (`16,068` bp) with `V4`, `JGIEXTM1` shares `3` contigs (`31,656` bp) with
`BIOPHGB`. Net new is unchanged to the stated precision whichever order the chain card fixes; the build's own
`contig_uid` dedup handles them.

## 4. Files and checksums

Each stage directory also holds `stage_report.json`, `records.tsv` (one row per staged record: `OID:record`, OID,
`contig_uid`, length, circular, bases trimmed, DTR class, object), `assemblies.tsv`, `left_out.tsv`,
`repeated_records.tsv`, `shared_records.tsv`, `dtr_trims.tsv` and `SHA256SUMS` (every file of the directory).
`objects.json` names the objects under `/tmp/if2453/s2/inputs/<STAGE>/`, `redistributable: false`,
`source_name: jgi_portal_post2024_bonus_r26_12`, `retrieved_at: 2026-11-30T09:01:26Z`.

| Stage | Files | Bytes | Objects (bytes) | `SHA256SUMS` lines | sha256 of `SHA256SUMS` |
|---|---:|---:|---:|---:|---|
| `JGIEXTV1` | 20 | 808,895,377 | 10 (760,698,641) | 19 | `ebc247eab8fc5f32f4e9fa27f324cf98a79277a1f12878dca3fdbcd53f8cddc5` |
| `JGIEXTM1` | 89 | 6,851,072,566 | 79 (6,347,332,681) | 88 | `b963d473f0c53acc19224b3414fa39578f2660180ab0fd56e688b79507c5a18e` |

(*measured*, `du -sb`, `ls`, `sha256sum` on the instance.)

**JGIEXTV1** (`/tmp/if2453/s2/inputs/JGIEXTV1/`; the conf's `SUM=` lines, in order):

| File | Bytes | sha256 |
|---|---:|---|
| `genomes.json` | 25,626,600 | `1a0c14f3420d4de7a3adc9767907601c591991adc5f1dd31b6920ceb28f7b69e` |
| `objects.json` | 4,163 | `8d27de80b1dcff3e1546fcc37f96af5823f408d064e83dcbcf0de08207e14883` |
| `jgiextv1.part-00000.fna.gz` | 80,477,183 | `4e20d50895e1e1fcdf6da82b4741dd2e54582506ffbdd58d908648900cbeb85f` |
| `jgiextv1.part-00001.fna.gz` | 80,507,138 | `25c98fd877f333fab93d1b96f0f96a7f2461f09b8d56baa740ca9e4bf5f2c72e` |
| `jgiextv1.part-00002.fna.gz` | 80,705,186 | `95a729930d5dcc2ecf4742631ff31336271d3fa1874bab0f96cc0e4d872940f2` |
| `jgiextv1.part-00003.fna.gz` | 80,494,035 | `9de777c18619168be37e04232f1889459205334d6fc8e4a6357ba7a9e2a0ff1c` |
| `jgiextv1.part-00004.fna.gz` | 80,787,693 | `3badd49260e867b139f3930535e1c8432773978691c5a61e1080f8009b6e163e` |
| `jgiextv1.part-00005.fna.gz` | 80,477,078 | `1cf52c7bcf9923f0cee0da30d0485d3e38b6689a27c6ceb547d9b6f274f4b680` |
| `jgiextv1.part-00006.fna.gz` | 80,302,133 | `b851fd1c3b860506ca979ae8b1f514a4da554eb2d61e66ce760859420e228840` |
| `jgiextv1.part-00007.fna.gz` | 80,510,263 | `79a096674e5b1ae97f60e9de501504f537e8c9eb8b4a0208ffac5bc97bd0ffe8` |
| `jgiextv1.part-00008.fna.gz` | 79,944,145 | `ae4cb7da39d4fb2bf44072b93c326869ec52eb80ae1a79ff006243f1ecba775f` |
| `jgiextv1.part-00009.fna.gz` | 36,493,787 | `49db75387789793dcc17275c22aa29f875a99571e9ba2303120003979e76ddb7` |

**JGIEXTM1** (`/tmp/if2453/s2/inputs/JGIEXTM1/`; the conf's `SUM=` lines, in order):

| File | Bytes | sha256 |
|---|---:|---|
| `genomes.json` | 272,669,366 | `205e75ea9697784d63d50ab0e760218aa50aba7b1a7f3f377eb2e4a58dc65ef5` |
| `objects.json` | 32,867 | `29d8c7945f6339f44d9c6128fb93bfc510cfe6b2d1d02f2a8fe98d9a966fcbfd` |
| `jgiextm1.part-00000.fna.gz` | 80,979,631 | `17546f67e5c0c97ed3eb68f8fc4f58c1aa99d021c8e1b5d1a935f7d1cadef8e8` |
| `jgiextm1.part-00001.fna.gz` | 81,069,133 | `9926e3fa296a51780f4100eb5b0189f0796fb4249f806c2ee48780e73c9ef3e9` |
| `jgiextm1.part-00002.fna.gz` | 80,979,106 | `67b7a5047f739f4f58a48aec12660bb368c6e9ff41763103fabd966f8b774fcb` |
| `jgiextm1.part-00003.fna.gz` | 80,696,901 | `02301800d39859af33fb213bb94fbd429e2c07f8c4c0caca8b03053e979341f8` |
| `jgiextm1.part-00004.fna.gz` | 80,743,589 | `f11d160e5e4e1d6e7530aefce6d4a8e17f5c87d7948a41022dc509d4d113841e` |
| `jgiextm1.part-00005.fna.gz` | 80,714,165 | `e1de52c0220fc87f9a1b70c3254bdb3ea27c3f274710639f0e878dbc4f67a7cf` |
| `jgiextm1.part-00006.fna.gz` | 80,786,801 | `0af5790fe6eab1ac82cf175f635e516614dfec1f69a52c43d6f1d5d6a0354744` |
| `jgiextm1.part-00007.fna.gz` | 80,849,169 | `78fcd0da4eb1a9113bbc948de0eadf99da328bae46017ef1989623a615d50b0b` |
| `jgiextm1.part-00008.fna.gz` | 80,439,820 | `c49e6f3c70b2d1b583f2ee1b83c1017c4dc7973c807a3f89ea49db6dc806a585` |
| `jgiextm1.part-00009.fna.gz` | 79,909,800 | `d6131f989f91dd05469e8be7c679c70e519b0f8405a5e665f4a8666ba61f3132` |
| `jgiextm1.part-00010.fna.gz` | 79,885,249 | `3f511a6767530eb9948b077b066d8e0a6fd76f86c317ac8afe626ba4990bb0c6` |
| `jgiextm1.part-00011.fna.gz` | 79,830,207 | `3342fedcc94dc6b59a8423e02449237a4a8ff7a795cba46d46ba61b37cc8de8d` |
| `jgiextm1.part-00012.fna.gz` | 80,419,644 | `4f7bb7fd2cb005ec0466ed542eda65e6e61ff3625233b8e103dac2a10ebadb56` |
| `jgiextm1.part-00013.fna.gz` | 80,737,895 | `071dfc71fd6f2949a769611e65e17ef9b79dac421a6cf214a24f6502d88a47a3` |
| `jgiextm1.part-00014.fna.gz` | 80,809,236 | `58a0408b1b29df905ab3b0fc3d03ed9570736cffef996e24300f693dd32de008` |
| `jgiextm1.part-00015.fna.gz` | 80,558,010 | `e16252685c05c9020bb6126958183b49de9935cadf6b652d4cf2a130e734af66` |
| `jgiextm1.part-00016.fna.gz` | 80,894,059 | `df49de05722a8c4d1cd1bd0a24b1a97e83af5beca6a0a0c3132fb5f4317de8bc` |
| `jgiextm1.part-00017.fna.gz` | 80,542,040 | `d39182ab5718d2b8e267bf0ae14e1f2bbf15fb9520ab210b6f8b5898a65c381a` |
| `jgiextm1.part-00018.fna.gz` | 80,851,351 | `50d3141ca5311d54449762482aa4b930dda9eb604e4be6a36889083c74ea9b27` |
| `jgiextm1.part-00019.fna.gz` | 80,725,610 | `5ab3f085c9d4bde4c3bf267e8228843ccdbe3c72391e5325c655a4711d0653a4` |
| `jgiextm1.part-00020.fna.gz` | 80,410,049 | `3cb6dcae72c95d8541f114bce96c1d4b7e506e160d6743f00b558c1eac2cfb75` |
| `jgiextm1.part-00021.fna.gz` | 80,675,433 | `61f516775511552a6d3a3213aba63d98fef3569c3aaff6be0e541869a75ba2f6` |
| `jgiextm1.part-00022.fna.gz` | 80,691,179 | `11d41442cdc6b5c06affcecc264ccc8e89d75abf40963e2a757bd8fae1a1dc2b` |
| `jgiextm1.part-00023.fna.gz` | 80,233,430 | `5051cff602c1c078ad700598aa0780ee392df98c0c96739e3ef914ec535162e1` |
| `jgiextm1.part-00024.fna.gz` | 80,472,246 | `9186e35e3e86a5eef2a97e23955818388887c553f741e0711f307ab2a0663ddf` |
| `jgiextm1.part-00025.fna.gz` | 80,488,411 | `2716e3fdce7016de14f2ebac586a34396c446774e2f7f4ab24dd48e69e8d054c` |
| `jgiextm1.part-00026.fna.gz` | 80,872,249 | `c18022d5e4bc74bb09db8786bafae117c4c99b82507756298c8145a963437948` |
| `jgiextm1.part-00027.fna.gz` | 80,270,541 | `3af113b37e021babacb94142efa5a9d5e1eb19d82cacc81e810610e79e90ffc5` |
| `jgiextm1.part-00028.fna.gz` | 80,384,562 | `3f5b84914a65cd51a3eefd89467892c749cd8b12a4468b893a72a638efe1fc45` |
| `jgiextm1.part-00029.fna.gz` | 79,536,237 | `ea83ea970c7470ae9b5e69efa565ab63999682639ff9f79cca02231666d98764` |
| `jgiextm1.part-00030.fna.gz` | 79,848,144 | `68bc3b94532fcda90b7043d68ce6db3b4beee3fd47f144157dcbe09991ea249b` |
| `jgiextm1.part-00031.fna.gz` | 80,031,241 | `a9c6064ed88b5a0ca53610af687519564f6f33bb6e680a08d5fef629c173c509` |
| `jgiextm1.part-00032.fna.gz` | 80,125,957 | `6cc5efac93dc5397acc936b67dc795ee4f2d14670cad48463de72aae4b2bc751` |
| `jgiextm1.part-00033.fna.gz` | 79,686,995 | `752a09a62a88f37233e867b6dd546346ee8ed0360ee6ae9e9df73215fc45030e` |
| `jgiextm1.part-00034.fna.gz` | 79,891,360 | `29614a9bc7bed8ad1323622e30b9b8a234e052c164e96fcbd6787d0ca6a6d261` |
| `jgiextm1.part-00035.fna.gz` | 79,842,907 | `20c1e0b6af98400d15fbb746ce7bc7fc28d3d5b2a3023c3a6a8fd2623719fa70` |
| `jgiextm1.part-00036.fna.gz` | 80,058,405 | `20024591467b34ba34079f9ca03271368732024a893c4bfb9ab33fcf710572ac` |
| `jgiextm1.part-00037.fna.gz` | 80,519,974 | `ae87ee183f57db689b853a07be7515c6cb7d63513a749eb96088327c9b7ba749` |
| `jgiextm1.part-00038.fna.gz` | 80,439,136 | `b38e3a5eb8caf27af95f0fc6a717a3c5bf690ae6b12546df5eebf8b2713f6a29` |
| `jgiextm1.part-00039.fna.gz` | 79,441,912 | `9abcd4a2577f4ee78e0ce2826b194b3e7709c67a94d9e93d38e7b546d2049d39` |
| `jgiextm1.part-00040.fna.gz` | 79,662,890 | `8dac0f03d39e62c68ce95b29fa5b640d2ab14e86aa943223686661e6044ed424` |
| `jgiextm1.part-00041.fna.gz` | 80,315,199 | `6a4bc0a809b8f6b5fd9055d4932e175adbba00f349dbbeb4df930b048f847d3e` |
| `jgiextm1.part-00042.fna.gz` | 80,853,279 | `c82e6f1f4b298a7add053e25678052b4fccecdfe4a645653ddd891313b64d311` |
| `jgiextm1.part-00043.fna.gz` | 79,707,018 | `2d82be476d5f93a6e4d467c33f412e912bcaa5e8f1245d4a16b7d308d4a3f85e` |
| `jgiextm1.part-00044.fna.gz` | 79,726,392 | `912fa988d42f0870ae1206f7769961685f64f64f7bd39765a1e95746851717be` |
| `jgiextm1.part-00045.fna.gz` | 79,925,874 | `b85664d8616ae97470ffb8aaa7aee8fe88e2dfcac415751633615ad05ad77f36` |
| `jgiextm1.part-00046.fna.gz` | 80,251,952 | `9c4787746ed9670be4c97f25e7b210626e1d861599cb1acc3c2b112ea792dee3` |
| `jgiextm1.part-00047.fna.gz` | 79,863,746 | `7e0e7bd9f44c2d32ae16f1b2fe4f1c41045eae35292f2c2a83886a3e0e7ad46e` |
| `jgiextm1.part-00048.fna.gz` | 79,625,672 | `13e6519ea89d3760b17a137fb12d0a742e638058da84081368378524cf1eac5c` |
| `jgiextm1.part-00049.fna.gz` | 79,773,578 | `f226921407ebb3f1f35ab0dc77063e941140f9b36ef4812b0262af89967236d6` |
| `jgiextm1.part-00050.fna.gz` | 79,878,017 | `3e3487a6a8cddcc15beae88d041379f509189a70514c083b0751af1331c341c7` |
| `jgiextm1.part-00051.fna.gz` | 80,105,083 | `bccb34aa0bc6fd45e5f1779a9858158e75a640fbceaedbec7d8679e35512ef7a` |
| `jgiextm1.part-00052.fna.gz` | 80,327,807 | `8ac131c2fa9b4bfb62ce9dcb3720613212b387d7cf53cc7d8be0312c65671524` |
| `jgiextm1.part-00053.fna.gz` | 80,339,308 | `5cfec40a6bedc27f9b906693aef838a2d95931d1ae20a59c28434cbe6eab5559` |
| `jgiextm1.part-00054.fna.gz` | 80,646,448 | `57ca93d0b684b7029948ca68b1d23de980f7cb09624c27e4b6c307bf26dfd8a7` |
| `jgiextm1.part-00055.fna.gz` | 81,005,758 | `bef7c62fbfa46e7bd441f853f8404e0df10f555898474b6fa15ce75109748642` |
| `jgiextm1.part-00056.fna.gz` | 80,536,577 | `ed5414c983bc3240815e8b548c0fae48c020f0dd601c821513ab4d43d3c389aa` |
| `jgiextm1.part-00057.fna.gz` | 80,696,271 | `b821c9e7807925178893c4ebc5863d88632a0919df2ace1d8d9eccc47f372a4e` |
| `jgiextm1.part-00058.fna.gz` | 80,859,898 | `c51ea1c4bdafa4712a2e44441e0c9060abe300560360233fe6ccc99c5a96f633` |
| `jgiextm1.part-00059.fna.gz` | 80,716,826 | `ef61a5ffcda9025305e68859d48c7d66157556eb0aa981acc0724dd346ec42d9` |
| `jgiextm1.part-00060.fna.gz` | 80,884,880 | `32091d3cbe1e3414680559c9f0ef8f9264bb901b99b1d989f70433c09a4f87bf` |
| `jgiextm1.part-00061.fna.gz` | 81,226,253 | `3feb7af7f5fb8b95365c8f9860428e14aa9efad89fdc1cdfbb4ba5535dc1b5fa` |
| `jgiextm1.part-00062.fna.gz` | 81,028,960 | `d6a60f7517e34894ab5131e2a1d29f68b10fad16e017d2cf952e0f7591f9a17e` |
| `jgiextm1.part-00063.fna.gz` | 81,269,314 | `13c66f5b96f3b6df3f7d5c8b5d064c895b5bf3321110d9c3adaa3b9463d74ba8` |
| `jgiextm1.part-00064.fna.gz` | 81,176,733 | `d55512128889d2d83044055383bfcf6a07af5b8eab58e3cea23725d7ba44d6fc` |
| `jgiextm1.part-00065.fna.gz` | 80,930,327 | `44137c515befabc543ba11575e7c26d92d0cedb10dd35583f1b6e5751c5e470d` |
| `jgiextm1.part-00066.fna.gz` | 80,846,254 | `4bba1fba0288dd9b4b5963971666c12c10c2e5b44c8cb0c910474e427b14a49a` |
| `jgiextm1.part-00067.fna.gz` | 80,956,209 | `6296d6a9dffaf0540f8f22a0cdb9f2a1c333d437bd0784712952c91834091d1f` |
| `jgiextm1.part-00068.fna.gz` | 81,012,404 | `85b643debbc084bc1c28c0c99c9bd6494efcd4e2c727b26bf26984f5875f17b2` |
| `jgiextm1.part-00069.fna.gz` | 81,212,819 | `c2b7c5ee8a25b706b9a600d6ef65772ca340afde34adb124cf28b1c7a1226b8e` |
| `jgiextm1.part-00070.fna.gz` | 80,729,018 | `59360dfc39ca90a55e7a80015b61c504b92abf560104a8229c8a89360abed69b` |
| `jgiextm1.part-00071.fna.gz` | 81,010,318 | `a3485628a942bc6bde4f38bb691ade4b9ea490ad41c06356e1010c1549042c0d` |
| `jgiextm1.part-00072.fna.gz` | 81,027,482 | `a37e40bf24df7950bb3681fc34b674eecb19b364684e7cd3772dc93be67740ce` |
| `jgiextm1.part-00073.fna.gz` | 81,041,124 | `47bb7d781c87ba1ab7907b818810ef61857ca9d5b093955cf42fa804e6e6da33` |
| `jgiextm1.part-00074.fna.gz` | 81,064,231 | `d100fe270666e3b8c69c296fda47085e2f9e0a6080b6abb17fb54d8ba293e860` |
| `jgiextm1.part-00075.fna.gz` | 80,711,969 | `0de8b5939c769ae6169d91352ffc61a6db05884fcf43080d438136dddeb1dcfd` |
| `jgiextm1.part-00076.fna.gz` | 80,907,308 | `b3c47c4c2826b3cce9e889ee01844e53f69da8136ec51dd634c734f8a6d5af69` |
| `jgiextm1.part-00077.fna.gz` | 80,750,669 | `2e02d171b471d4b19a08f11feaf7d53a0e9aa14ab758a87f206666ac687b0387` |
| `jgiextm1.part-00078.fna.gz` | 68,387,032 | `74fc82ac46261bcf263e6543b4d595c645ecb0efb984fd54fbb7db6e1f40e0f1` |

## 5. Checks and the mirror

- `sha256sum -c SHA256SUMS` in each stage directory on the instance: all `OK` (*measured*, 21:20 for `JGIEXTV1`,
  21:59 for `JGIEXTM1`); the conf's `SUM=` lines (`stage_est.py conf --sums`) checked against the files: all `OK`.
- `stage_est.py conf stages/templates/<STAGE>.conf --stage <STAGE> --tree /tmp/if2453/c105tree` in the image, for
  both: exit `0` (`DEPTH=called`, `GENECALL_MODE=gv-meta`, `CRISPR=yes`, `AFTER=PHG2` and `AFTER=JGIEXTV1`;
  *measured*, OCI, about 22:00).
- `s2_check_inputs.py`: `problems: []` for both (§2.1, §3.1).
- `scripts/orchestrator/r26_sync_sources_ledger.py verify` in the test image on `wilkcomp02` (the card's tree as
  `pod_pytest.sh` mirrors it): exit `0`, `OK: sources=242 url_forms=1100 conf_stages=77 remainders_checked=12`; with
  `--require-remainder JGIEXTV1 --require-remainder JGIEXTM1`: exit `0` (*measured*, about 22:01).
- Mirror: `tower` pulls from the instance (`rsync -a --bwlimit=12000`, key `id_ed25519_oci`) into
  `tower:/mnt/user/research-bulk/bio-box/sources/JGIEXTV1/` (by this card's first worker after 20:57; checked
  21:21) and `.../JGIEXTM1/` (21:59 to 22:09, `6,851,072,566` B in `89`
  files); `sha256sum -c SHA256SUMS` on `tower`: all `OK` for both (21:21 and 22:10), and `tower`'s `SHA256SUMS` files
  hash to the instance's (`ebc247ea…` and `b963d473…`, §4) (*measured*).

## 6. What is left out (registered in `planning/CATALOG_GOAL.md` §4.1)

- `189,032,925` records under `5 kb`, `124,009,943,935` bp (*derived*: `19,717,140 + 169,315,785` records,
  `11,843,188,027 + 112,166,755,908` bp), listed per assembly in each stage's `left_out.tsv`; `6` virome contigs under
  `5 kb` after a DTR trim (`JGIEXTV1/left_out.tsv`).
- `3300068083` (earlier version of `3300082997`).
- Not left out, but worth a decision: the `24` `covtest` assemblies (§1.2) are `2 Gb` and `4 Gb` read subsamples of
  `12` samples with no full assembly here; both of each pair are staged as the card's rule says. Keeping only the
  `4 Gb` one would drop `0.258` Gbp of `>= 5 kb` contigs that largely repeat its content (*measured* sizes, §1.2;
  the content overlap is an *estimate*, not measured).

