# B-82 part 1: staged FASTA split into many objects; ingest batched on a wide host

Card B-82 (part 1, steps 1-5), 2026-12-08. Code: `scripts/stress/build_stage_pod/b82_split_objects.py`, the profile
field `ingest_batch_above_cpu_min` (`src/biobox/profile.py`, `stage._batched`, `stage._pass1_bytes`), set to `10` in
`profiles/oci_bm_opt3.yaml`. Tests: `tests/r1/test_b82_split_objects.py`, `tests/r2/test_b82_ingest_wide_host.py`.
Part 2 (splitting the `23` `r26.12.2` sets and their `SUM=` lines) is not done here.

## 1. What the split does

`b82_split_objects.py SRC_DIR DST_DIR --target-bytes N [--threads T]` copies a staged input directory and writes
every FASTA object of more than `N` decompressed bytes as `<name>.part-<k>.fna.gz` objects:

- records are found as `biobox.fasta.iter_records` finds them (a record starts at a line beginning `>`) and keyed by
  `ids.contig_uid`; a cut falls only where no genome of `genomes.json` has records on both sides (genomes that share a
  contig, DEC-27, are joined; records of a contig in no genome are joined by contig_uid). The uncuttable blocks are
  packed in order into objects of at most `N` bytes; a larger block is an object of its own;
- the new objects decompressed and concatenated in `objects.json`'s order are the original bytes exactly;
- `objects.json` lists the parts at the original's place with every other field unchanged (the `path` keeps its
  directory part, so a production path such as `/tmp/if2453/s2/inputs/<STAGE>/x.fna.gz` stays one); `genomes.json`
  names no object, so it is copied as it is, as is every other file; `SHA256SUMS` and the conf's `SUM=` lines
  (`genomes.json`, `objects.json`, the objects) are written;
- gzip level `6`, `mtime 0`, no file name: a second run, at any `--threads`, gives the same bytes; a directory already
  split (or with no object over `N`) is left unchanged.

## 2. Same stage either way (step 3)

The fixture (`tests/r1/test_b82_split_objects.py::make_stage`): one `.fna.gz` object of `14` records, `11` genomes
(lambda, T4, M. genitalium, a three-contig genome interleaved with two others, two genomes sharing a contig, five
small ones), `916,213` bytes of FASTA; split at `60,000` bytes into `6` objects. Built to depth `called` (inputs,
ingest, gene calls, IGRs, tapes) three ways, `shard_bases 150,000`: **A** the original directory, ingest in one
process; **C** the split directory, one process (no field); **B** the split directory with the field at `0`, ingest as
`4` pass-1 shards, a plan, `4` batches and a merge.

- **B equals C byte for byte**, every published file through the tapes (card B-30's property, here at depth called).
- **A against C**: these files differ, and only these (*measured*, wilkcomp02, 2026-12-08, the test's `B82-DIFFER`
  line): `l0/l0_manifest` (the objects: their names, sha256s, sizes), `l0seq/contig_occurrence` (each record's
  `l0_object_sha256` and `record_ordinal`), `l0seq/contig_label` (each contig's first record by object and ordinal),
  `l0seq/seq_shards/shard-*.fa.gz` with `.fai` and `.gzi` (`1` shard from one object against `4` from the batches of
  the parts) and `l0seq/seq_locator` (each sequence's shard), and the ingest ledger (one row per object).
- **The same**: `contig_index` (contig_uid, raw_digest, length, default variant: the file is byte-identical), every
  stored sequence read back through `SeqStore` under its contig_uid, every record's contig_uid, raw_digest, accession
  and header, `seq_locator`'s digests and lengths, the gene calls (`protein_occurrence`: `902` genes, feature_uid and
  coordinates; byte-identical), IGRs and tapes. No contig, sequence, contig_uid or feature_uid differs.

So a stage not yet built takes its split directory as its input; its object-keyed tables then name the parts. One case
the split could change and the fixture does not hold: a contig whose case variants (same contig_uid, other raw bytes)
lie in two different source objects takes as default variant the one of the lowest object sha256 (`store._write_tables`,
schema doc of `contig_index`), and the parts have other sha256s. Within one object the split keeps every record of a
contig_uid in one part and in order, so the default is unchanged there. The staging scripts write each contig once per
set (for example `c92_ext2_phg2_inputs.py`'s `written_uid_in_slice`); part 2 should still check the `contig_index` of
the first stage built from a split set.

## 3. The profile field (step 4)

`ingest_batch_above_cpu_min` (int, optional). Absent or null: today's rule and cut, byte for byte (every profile but
`oci_bm_opt3`, `wilkcomp02` included; `test_b82_every_profile_but_the_oci_one_keeps_todays_ingest_rule` over a wave of
seven stage sizes against the pre-B-82 formula written out). Set: ingest is batched when its one-process estimate is
over it (as well as over `SHARD_MARGIN x cpu_min_per_process`), and `pass1_bytes` is

    max(1, min(cut at the margin (as before), max(ceil(bytes on disk / min(max_threads_day, max_threads_night)), floor)))

- **floor**: the bytes of file priced (at the stage's average cost per byte, as card B-61 prices a pass-1 byte) at the
  batched path's fixed costs, plan + merge = `0.254 + 0.876 = 1.130` CPU-min (*measured*, SPX1,
  `2026-11-23_stage_SPX1/steps.tsv`): no pass-1 process does less work than the path adds. For gzip FASTA without a
  least length at `4.37` CPU-min per `1e9` B (*derived*: `4.11 + 0.26`) that is `258.6 MB` of FASTA, about `79 MB` of
  file at `3.28` bytes of FASTA per byte on disk (*derived*, PHG2's ratio: `34,832,434,887 / 10,609,914,233`).
- **the cap**: `min(max_threads_day, max_threads_night)` = `72` on `oci_bm_opt3`, a pure function of the profile (never
  of the hour), as the card asks ("about as many one-thread processes as the step's allowance").
- **`10` on `oci_bm_opt3`** (*derived*): the batched path's serial part is the plan and the merge (`13.3 s + 46.7 s`
  wall, *measured* SPX1) and one batch of up to `2^30` new bases (`0.07 + 0.98 x 2^30 x 4.37 / 1e9 = 4.67` CPU-min,
  *derived*; SPX1's `40` batches `5.2` mean and `11.0` at most, *measured*, but they also read `221 Gbp` of records under
  its least length). Below `10` CPU-min a stage holds about `2.3 Gbp` (*derived*: `10 / 4.37`), two batches; the
  batched wall (`~5.8` min, *derived* below) is then not much under the one-process wall.

### `--target-bytes`: `268,435,456` (`2^28`) (*derived*)

Batches are capped by `shard_bases` (`2^30`, LY-04), and a batch is a run of whole objects in sha256 order
(`store._batches`), so a stage has about `new bases / 2^30` batches only if its objects are small beside `2^30`:

1. batches stay near `2^30`: a batch closes only when the next object does not fit, so it holds more than
   `2^30 - 2^28` = `75%` of `2^30` new bases at worst; parts are packed to just under `2^28` bytes, about
   `0.98 x 2^28` bases each (each byte of FASTA is at most one base; `~0.98` with 60-80-column lines and headers,
   *derived*), so four fit and a batch is typically `~98%` full;
2. objects >= batches: a stage of `F` bytes of FASTA has `>= F / 2^28` objects and `~F / 2^30` batches, four times as
   many objects as batches;
3. pass-1 width: a stage reaches `72` pass-1 shards when it has `>= 72` objects, `F >= 72 x 2^28 = 19.3 GB`; every
   `r26.12.2` stage over `10` CPU-min but GV2 and HROM1 is over `27 GB` (table below), so its pass 1 runs `72` wide;
4. the object count stays modest: `708 Gbp / 2^28 / 0.98` = `~2,690` objects for all `23` stages (*derived*), one
   `l0_manifest` row and one ledger row each.

## 4. Fixture timings (step 5)

*Measured*, wilkcomp02, 2026-12-08, in the test image, `tests/r2/test_b82_ingest_wide_host.py` (`B82-MEASURE`): the
ingest step(s) of the fixture's three builds; wall from the end of `inputs` to the end of `ingest` (the build's hook),
CPU-min the sum of the run records.

| build | ingest records | pass-1 shards | batches | CPU-min | wall (s) |
|---|---:|---:|---:|---:|---:|
| A: one object, one process | 1 | 0 | 0 | 0.0465 | 7.06 |
| C: split (6 objects), one process | 1 | 0 | 0 | 0.0551 | 3.22 |
| B: split, batched (field 0) | 10 | 4 | 4 | 0.4202 | 10.26 |

The fixture is under `1 MB`: every number is start-up cost (about `0.04` CPU-min and `2-3 s` per process; A's wall
includes the first build's cold start), so the batched path costs `~9x` the CPU here and is slower. This is why the
field has a threshold and the cut a floor; the gain is at stage scale (below), where the fixed costs are measured on
SPX1, not here.

## 5. Projected ingest of `r26.12.2` on `oci_bm_opt3` (*derived*)

Inputs per stage from the templates and their notes (total bp of the stage's contigs as its bytes of FASTA, an
*estimate* `~1.5%` low for headers and line ends; held bases; all objects `.gz`; no least length). One process:
`stage.ingest_cpu_min(F, held, gz_bytes=F)`, CPU-min = wall at one thread. Split at `2^28` and batched (field `10`):
pass 1 at `0.252` CPU-min per `1e9` B read (*measured* SPX1: `64.807` CPU-min over `256,948,810,775` B; an *estimate*
for stages without its short records), `min(objects, 72)` at once; plan `13.3 s`; `ceil(new / (0.98 x 2^30))` batches
of `4.67` CPU-min each, one wave (`<= 72`); merge `46.7 s`. Stage ingests stay serial (part 2 of the card's later work).

| stage | FASTA bytes | one process (min) | objects | batches | split + batched (min) |
|---|---:|---:|---:|---:|---:|
| O4 | 544,499,955 | 1.8 | 3 | 1 | 1.8 (one process: under 10) |
| GV2 | 3,155,057,728 | 10.2 | 12 | 3 | 5.8 |
| HROM1 | 5,883,730,291 | 24.8 | 23 | 6 | 5.8 |
| JGIUG1 | 34,657,341,931 | 150.7 | 132 | 33 | 5.9 |
| ARC2 | 41,814,730,503 | 161.7 | 159 | 35 | 5.9 |
| GHM1 | 44,554,643,255 | 194.1 | 170 | 43 | 5.9 |
| SEGC1A | 38,389,239,147 | 167.8 | 146 | 37 | 5.9 |
| SEGC1B | 38,695,922,714 | 169.1 | 148 | 37 | 5.9 |
| PROMGE1 | 33,663,421,208 | 141.0 | 128 | 31 | 5.9 |
| BBSAG1 | 39,968,467,080 | 174.7 | 152 | 38 | 5.9 |
| LR3A | 29,318,627,750 | 127.8 | 112 | 28 | 5.8 |
| LR3B | 29,210,792,682 | 127.7 | 112 | 28 | 5.8 |
| LR4WWA | 34,057,634,176 | 147.3 | 130 | 33 | 5.9 |
| LR4WWB | 34,596,371,124 | 147.5 | 132 | 33 | 5.9 |
| LR4WWC | 33,768,394,729 | 147.3 | 129 | 33 | 5.9 |
| HOLOB1A | 33,132,895,238 | 143.9 | 126 | 32 | 5.9 |
| HOLOB1B | 32,908,037,054 | 143.8 | 126 | 32 | 5.9 |
| SYMPLNT1A | 38,354,504,280 | 140.9 | 146 | 31 | 5.9 |
| SYMPLNT1B | 40,923,202,763 | 173.3 | 156 | 38 | 5.9 |
| EXT2A | 27,690,798,008 | 119.5 | 106 | 26 | 5.8 |
| EXT2B | 29,602,060,840 | 120.0 | 113 | 26 | 5.8 |
| EXT2C | 28,240,185,067 | 119.6 | 108 | 26 | 5.8 |
| PHG2 | 34,832,434,887 | 143.9 | 133 | 32 | 5.9 |
| **23 stages** | **707,962,992,410** | **2,998 (50.0 h)** | | | **131 (2.2 h)** |

The card's `~47 h` (`~683 Gbp` at `4.11`) and this `50.0 h` differ by `6%` (the gzip term and `708` against `683` Gbp).
The batched wall is set by one batch (`4.67` CPU-min at the fitted rate), so the chain's floor moves from `~50 h` to
`~2.2 h` of ingest, if OCI's per-thread speed is the pod's (*estimate*; not measured on OCI).

What the projection does not cover:

- **The rate guard.** `stage_est.py rates` judges every `ingest*` record of a stage against the one-process estimate.
  Batched, pass 1 reads everything once more (`~0.25` CPU-min per `1e9` B, `~6%` of `4.37`) and each of `~105`
  processes pays `~0.07` to start (`~7` CPU-min on a `35 Gbp` stage, `~5%`): about `1.10-1.20` of the estimate
  (*estimate*; SPX1 batched `1.121`, *measured*). Over `1.20` is recorded, not stopped (DEC-64).
- **`stage_est.py before`** decides `ingest_in_batches` (and so `ingest_pass1_bytes`) by the old comparison with the
  margin only; it does not know the field. That changes only its report, not the build (not in this card's files).
- **The split itself** (part 2): two reads and one gzip write per object, one process per object (`--threads` over
  objects); not measured at scale here.

## 6. Part 2: stopped after the first sets (2026-12-08)

Part 2 started on the PI's word (2026-12-08) and was **stopped by its worker** under AGENTS §1.7 and §9: on the
`r26.12.2` sets the split leaves nearly all of a stage in one object, so the object counts of §5 (*derived*: `12` to
`170` per stage) are missed by far more than `20%`, and the batched ingest of §3-§5 would not run. No template's `SUM=`
lines were changed.

**Run** (*measured*, wilkcomp02, 2026-12-08, `15:25`-`15:58` CST): the sources were the pod's copies (big objects in
`/stor/scratch/Wilke/if2453/bio-box-staging/<STAGE>/`, the rest in `/tmp/if2453/c*/meta/<STAGE>/`), each set checked
with `sha256sum -c` against tower's `sources/<STAGE>/SHA256SUMS` (all `23` sets present on the pod, all `9` checked
before the stop passed). Eight one-process lanes, `nice 19`, idle I/O, one `systemd-run` unit (`MemoryMax=64G`):
`12,568` CPU-s in its first `26.5` min (`~7.9` cores). The split writes `~3.6 MB` of FASTA per CPU-second at gzip level
`6` (HROM1: one `2^28` part every `~75 s`; O4 `432 MB` in `120` CPU-s), so the `23` sets would take `~55` CPU-hours
(*derived*: `708 GB / 3.6 MB/s`) and the tower relay `~9 h` at the `7.4 MB/s` measured for O4.

**Done and checked**: O4 and GV2 (`s2_check_inputs.py` `problems: []`; decompressed parts concatenated equal each source
object, sha256 and length; `objects.json` as expected; `SHA256SUMS`; for O4 `stage_est.py conf --tree` exit `0` and
`sha256sum -c` of its `SUM=` lines; no contig_uid in two source objects). Both mirrored to `tower:sources/<STAGE>.split/`
and verified there (`sha256sum -c`, no other file). Neither gains anything: O4 `2` parts (`15.4 MB`, `416.8 MB` of
FASTA), GV2 `2` parts (`3,370,098,391` and `17,952,631` bytes: `99.5%` in one).

**What the split did on the others before the stop** (one part growing past `0.8-1.4 GB` compressed, `2^28` bytes of
FASTA being `~80 MB`): GHM1, SEGC1A, SEGC1B, SYMPLNT1A, ARC2 (`arc2_arc1`), PHG2 (`phg2_restricted`). Only HROM1 cut
as §3 assumed (`15` parts of `~80 MB` when stopped).

**Why** (*measured*, `why_blocks.py` over the cut of `b82_split_objects.py` itself, pod scratch): a cut needs a point
that no genome component straddles, and in these files one component spans almost every record:

- **GV2** (`742,653` records, `10,284` genomes, `8,878` components): single genomes whose records lie at both ends of
  the file. The same MAG came from two cohorts (`GV_POLAR_2026` near record `1,635`, `GV_POLAR_MARINE_...` near record
  `742,462`; for example `PAT_oce4_5m_gi-107`, by the headers at those records), so (inferred from the headers, not
  traced in the staging script) one genome's contig_uids have records at both places (DEC-27 exact repeats); `398` components are not contiguous, the widest spans `740,827` records.
- **SEGC1A** (`5,449,955` records, `15,024` genomes, `13,373` components): genomes that share contigs (`24,566`
  contigs in two or more genomes, DEC-27) are joined; the largest component holds `484` genomes and `107,451` records
  from record `11,495` to `5,445,751`. The cut is `3` objects: `10.9 MB`, `39.27 GB`, `14.2 MB` of FASTA.

So the rule of step 1 ("cut only between genomes ... two genomes that share a contig stay together"), with records of
one contig kept in one object, cannot cut these sets. Ways forward, for the orchestrating session and the PI (not
chosen here): (a) let a cut fall inside a genome component when the stage's tables allow it (what ingest needs of a
genome's records being in one object is the question; Part 1's §2 found only object-keyed tables differ); (b) reorder
records so each component's records are contiguous (the concatenated bytes then differ from the source; contig bytes
and uids do not); (c) re-stage the sets with each component's records written together. The pod outputs
of the stopped sets were removed; O4 and GV2 remain at `/tmp/if2453/b82p2/<STAGE>/`.

### 6.1 The amended run: cut between contig_uids, gzip level 1 (2026-12-08)

The PI chose the first way forward with gzip level `1` (2026-12-08, "2. do as recommend"; the card's "Part 2 amended").
`b82_split_objects.py` now cuts between records of different contig_uids (every record of one contig_uid, case
variants included, in one object and in order; a genome's contigs may sit in several objects) and writes gzip level
`1`. Tests: the fixture gains a case variant; the cut is checked against a brute-force packing; the stage built from
the split, with a genome over several objects and a shared contig (DEC-27), has the same `genome_input`,
`contig_index`, sequences and feature_uids as the one built from the original (`tests/r1/test_b82_split_objects.py`,
`tests/r2/test_b82_ingest_wide_host.py`).

**Run** (*measured*, wilkcomp02, 2026-12-08, `16:32`-`21:43` CST; eight one-process lanes at most, `nice 19`, idle
I/O, units `b82p2-gv2`, `b82p2-split2`, `b82p2-split3`, `MemoryMax=64G`). Sources: the pod copies, each set checked
first with `sha256sum -c` against tower's `sources/<STAGE>/SHA256SUMS`. One stale copy: JGIUG1's `records.tsv` on
`/stor/scratch/Wilke/if2453/bio-box-staging/JGIUG1/` (sha256 `2bd4a8af...`, written 2026-11-27 21:52) differs from
tower's; the copy in `/tmp/if2453/c87/meta/JGIUG1/` (`5e34bc75...`, 22:21) equals it and was used (`records.tsv` is no
`SUM=` input; `/stor` untouched). Speed: gzip level `1` writes `~23 MB` of FASTA per CPU-second (GV2: `3,388,051,022`
B in `146.6` CPU-s; level `6` was `~3.6`). All steps of all `23` sets (source check, split, `SHA256SUMS`, the
concatenation check, `s2_check_inputs.py`, the case check): `81,450` CPU-s, `22.6` CPU-h (sum of the steps' `time`).

Per set (*measured*; FASTA bytes decompressed; `largest` = the largest new object's share of the set's FASTA). Every
set: concatenation check (decompressed parts equal each source object, sha256 and length; `objects.json` as
expected), `s2_check_inputs.py` `problems: []`, `stage_est.py conf --tree` exit `0` with the new `SUM=` lines and
`sha256sum -c` of them in the split set, and no contig_uid with differing raw bytes in two source objects.

| stage | objects before | after | FASTA bytes | largest | on disk (gzip 1) |
|---|---:|---:|---:|---:|---:|
| O4 | 2 | 3 | 569,006,559 | 0.732 | 181,753,115 |
| GV2 | 1 | 2 | 3,388,051,022 | 0.995 | 1,150,214,751 |
| HROM1 | 2 | 17 | 5,995,672,067 | 0.408 | 2,064,823,220 |
| JGIUG1 | 1 | 3 | 36,291,087,871 | 0.999 | 12,628,500,686 |
| ARC2 | 4 | 8 | 43,552,865,146 | 0.980 | 14,888,556,358 |
| GHM1 | 2 | 6 | 47,042,862,119 | 0.953 | 16,138,009,790 |
| SEGC1A | 1 | 3 | 39,297,994,799 | 0.999 | 13,481,469,573 |
| SEGC1B | 1 | 3 | 39,619,356,465 | 0.999 | 13,590,567,741 |
| PROMGE1 | 2 | 128 | 34,636,028,349 | 0.019 | 12,052,764,646 |
| BBSAG1 | 2 | 8 | 44,631,733,941 | 0.901 | 15,347,245,354 |
| LR3A | 2 | 84 | 45,040,923,262 | 0.516 | 15,437,190,901 |
| LR3B | 1 | 112 | 29,738,725,947 | 0.014 | 10,285,512,106 |
| LR4WWA | 1 | 130 | 34,738,689,030 | 0.008 | 11,984,320,569 |
| LR4WWB | 1 | 132 | 35,293,297,572 | 0.008 | 12,183,851,165 |
| LR4WWC | 1 | 100 | 34,549,118,272 | 0.207 | 11,896,710,693 |
| HOLOB1A | 1 | 3 | 33,893,944,881 | 0.999 | 11,633,965,683 |
| HOLOB1B | 1 | 48 | 33,623,354,085 | 0.270 | 11,600,564,450 |
| SYMPLNT1A | 1 | 4 | 39,000,168,638 | 0.985 | 13,375,386,858 |
| SYMPLNT1B | 2 | 27 | 42,593,022,596 | 0.744 | 14,064,844,640 |
| EXT2A | 2 | 107 | 28,246,273,608 | 0.010 | 9,733,152,176 |
| EXT2B | 2 | 113 | 30,177,737,845 | 0.009 | 10,327,518,887 |
| EXT2C | 2 | 108 | 28,768,143,390 | 0.009 | 9,851,955,920 |
| PHG2 | 2 | 132 | 35,253,698,365 | 0.008 | 11,915,730,463 |

**Twelve sets keep more than half of their FASTA in one object**: O4, GV2, JGIUG1, ARC2, GHM1, SEGC1A, SEGC1B,
BBSAG1, LR3A, HOLOB1A, SYMPLNT1A, SYMPLNT1B. The cause is the same in each (*measured*, `why_uid.py`: every record's
contig_uid by the splitter's own reader): records of one contig_uid lie far apart in the object, so no cut can fall
between them. Per object (records; distinct contig_uids; contig_uids with more than one record; of them, with records
more than `1,000` records apart; the widest span in records):

| object | records | uids | repeated | > 1,000 apart | widest span |
|---|---:|---:|---:|---:|---:|
| `o4_ncbi_organelles` | 10,332 | 8,270 | 474 | 51 | 7,446 |
| `gv2_giant_viruses` | 742,653 | 689,523 | 35,233 | 33,210 | 740,752 |
| `jgiug1_genomes` | 2,938,090 | 2,890,974 | 39,245 | 33,014 | 2,740,947 |
| `arc2_arc1` | 3,696,848 | 3,647,188 | 46,439 | 41,792 | 3,481,032 |
| `ghm1_mags` | 5,198,302 | 4,975,971 | 220,606 | 220,605 | 5,151,350 |
| `segc1a_mags` | 5,449,955 | 5,404,123 | 24,639 | 23,522 | 5,254,463 |
| `segc1b_mags` | 5,476,552 | 5,429,141 | 25,894 | 23,443 | 5,329,750 |
| `bbsag1_sags_mags` | 10,084,444 | 9,731,500 | 133,673 | 132,102 | 5,414,846 |
| `lr3a_open` | 1,387,200 | 494,595 | 233,491 | 213,244 | 1,250,452 |
| `holob1a_genomes` | 3,103,922 | 3,101,632 | 2,115 | 1,209 | 2,380,769 |
| `symplnt1a_open` | 1,068,763 | 1,068,525 | 229 | 185 | 1,002,121 |
| `symplnt1b_crbc_iso` | 1,426,644 | 1,409,470 | 12,341 | 9,433 | 1,194,567 |

These are repeats of one contig_uid in a set (DEC-27 keeps exact repeats); in GV2 the headers show the same MAG staged
under two cohorts at both ends of the file; for the others the staging scripts were not traced. Keeping every record of a
contig_uid in one object (so its default case variant cannot move between objects) then joins most of the file.
Where the raw bytes of the repeats are equal (no case variant: the case check found none across source objects; within
an object it was not counted), letting them fall in different objects would cut these sets; that changes the cut rule
again and is put to the PI by the orchestrating session (not done here). The other eleven sets cut as §3 assumed.

**Tower**: each split set mirrored to `tower:sources/<STAGE>.split/` (files unchanged from `sources/<STAGE>/` copied on
tower; new objects and `objects.json` relayed single-stream by `scripts/orchestrator/relay_to_tower.sh --streams 1`,
`15-23 MB/s`), the split's own `SHA256SUMS` put in place and `sha256sum -c` run on tower over every file. The Part 1
`O4.split` and `GV2.split` were removed first. The pod cannot reach tower, so the relay runs from the laptop, as the
script requires.

At `22:57` CST: `12` sets in place on tower (`O4 GV2 HROM1 PROMGE1 LR4WWA LR4WWB LR4WWC HOLOB1B EXT2B PHG2 SYMPLNT1B
ARC2`), `11` of them verified (`sha256sum -c` exit `0`, no other file), ARC2's check running; the other `11` relaying.

**Templates and the staging cards' tests.** With the new `SUM=` lines the whole suite (`--shards 8`, wilkcomp02,
2026-12-08) fails `12` tests of earlier staging cards that pin each template to its staging note or to its original
object names: `tests/r1/test_c86_o4_gv2_hrom1_inputs.py::test_templates_pass_stage_est_conf_and_match_measurement_note`
(`6`), `tests/r1/test_c87_jgi_ug_inputs.py::test_committed_jgiug1_template_passes_stage_est` (`2`),
`tests/r1/test_c88_segc1_ghm1_arc2_inputs.py::test_committed_c88_templates_pass_stage_est` (`2`),
`tests/r1/test_c89_promge1_bbsag1_inputs.py::test_templates_pass_stage_est_conf_and_match_measurement_note` (`2`).
They are outside this card's Files (AGENTS §2, §9): held for the orchestrating session.

### 6.2 DEC-110: identical copies of a contig may be cut apart (2026-12-09)

The PI (DEC-110, 2026-12-09): the splitter may cut between records of one contig_uid whose raw bytes are identical;
records whose raw bytes differ (case variants) stay in one object, in order. `b82_split_objects.py` keys a record by
its contig_uid when that contig has records of differing raw bytes in the object (a 16-byte blake2b of the raw
sequence as ingest reads it), else by the record itself. The templates keep their original `SUM=` lines; the split
sets' lines are in `planning/measurements/2026-12-08_b82_split_sums.tsv`, whose rows for the `12` sets below were
replaced.

**Tests** (`tests/r1/test_b82_split_objects.py`, `tests/r2/test_b82_ingest_wide_host.py`): the fixture gains an
identical copy of `s1` at the far end of its object (another header). Migrated (DEC-110 authorises it):
`test_b82_records_of_one_contig_stay_together_and_a_genome_may_spread` is now
`test_b82_case_variants_stay_together_identical_copies_and_genomes_may_spread` (its brute-force blocks keyed as DEC-110
keys them; the copy of `s1` in another object than the first; `x3` and its variant still together and in order). The
stage built from the split holds the same `contig_index`, sequences, contig_uids, `genome_input` and gene feature_uids
and coordinates as the one built from the original, only the object-keyed tables differing as in §2.

**Which record labels a repeated contig** (`contig_label`; `store._label_batches` takes each contig's record of least
`(l0_object_sha256, record_ordinal)`): built from the original, the first record of the one object (`s1 b82 fixture`);
built from the split, the first copy in the object of least sha256 among those holding it, here the far copy
(`s1r b82 fixture`, in `stage.part-00006.fna.gz`; *measured*, the test's `B82-LABEL` line, wilkcomp02, 2026-12-09).
Deterministic either way (the same objects give the same sha256s); the test checks it against `hashlib` over the
objects. Record counts per contig (`n_records`) are equal.

**Run** (*measured*, wilkcomp02, 2026-12-08 `23:09` to 2026-12-09 `03:06` CST; unit `b82p2-split4`, eight
one-process lanes, `nice 19`, idle I/O, `MemoryMax=64G`; then `b82p2-post`, `b82p2-conf2`): the `12` sets re-split
from the same verified sources. Every set: source check against tower's `SHA256SUMS`, concatenation check,
`s2_check_inputs.py` `problems: []`, `stage_est.py conf --tree` exit `0` on the template with the new `SUM=` lines
(copies in `/tmp/if2453/b82p2/_confs/`; the templates unchanged) and `sha256sum -c` of them; and, new for DEC-110,
the case check run over the new objects themselves: `0` contig_uids with differing raw bytes in two objects of any of
the `12` split sets (identical copies in two objects: from `11` in O4 to `219,542` in GHM1). Steps of the `12` sets:
`47,047` CPU-s (`13.1` CPU-h).

| stage | objects before | after | FASTA bytes | largest | on disk (gzip 1) |
|---|---:|---:|---:|---:|---:|
| O4 | 2 | 3 | 569,006,559 | 0.472 | 181,752,783 |
| GV2 | 1 | 5 | 3,388,051,022 | 0.805 | 1,150,216,269 |
| JGIUG1 | 1 | 4 | 36,291,087,871 | 0.988 | 12,628,503,090 |
| ARC2 | 4 | 166 | 43,552,865,146 | 0.006 | 14,888,579,271 |
| GHM1 | 2 | 177 | 47,042,862,119 | 0.006 | 16,138,032,298 |
| SEGC1A | 1 | 147 | 39,297,994,799 | 0.007 | 13,481,481,720 |
| SEGC1B | 1 | 148 | 39,619,356,465 | 0.007 | 13,590,579,708 |
| BBSAG1 | 2 | 167 | 44,631,733,941 | 0.006 | 15,347,254,369 |
| LR3A | 2 | 157 | 45,040,923,262 | 0.080 | 15,437,206,117 |
| HOLOB1A | 1 | 127 | 33,893,944,881 | 0.008 | 11,633,978,411 |
| SYMPLNT1A | 1 | 146 | 39,000,168,638 | 0.007 | 13,375,397,430 |
| SYMPLNT1B | 2 | 160 | 42,593,022,596 | 0.006 | 14,064,854,738 |

**Two sets keep more than half of their FASTA in one object**: GV2 (`0.805`) and JGIUG1 (`0.988`). The cause
(*measured*, `why_var.py`, the splitter's reader): case variants far apart, which DEC-110 keeps together. GV2: `1,755`
contig_uids have records of differing raw bytes, all of them more than `1,000` records apart (widest `702,357`
records, `GVMAG-M-3300015360-128` near record `26,461` and its other-case copy near `728,818`). JGIUG1: `2,599`, all
more than `1,000` apart (widest `2,740,947` records, the contigs of IMG genome `2773857697`
(`Methanomassiliicoccaceae Th196P4bin34`) near record `103,344` and again near `2,844,291`). The other ten cut as §3
assumed. Cutting these two further would need case variants in different objects, whose default variant could then
move (`store._write_tables`): not done (DEC-110 keeps them together).

**Tower** (*measured*, 2026-12-09 `06:01` CST): all `23` split sets in `tower:sources/<STAGE>.split/`, each
`sha256sum -c` of its own `SHA256SUMS` exit `0` with no other file: the eleven sets of §6.1 as mirrored then, and the
`12` of this section mirrored anew after their earlier `.split` directories were removed (relayed single-stream from
the laptop by `scripts/orchestrator/relay_to_tower.sh --streams 1`; the pod cannot reach tower). The whole suite on this
branch (`--shards 8`, wilkcomp02, 2026-12-09): every shard passed.
