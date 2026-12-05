# Searching a release with your own HMM

For a scientist who wants hits and gene neighbourhoods, not operations. State as of 2026-11-11 (keeping results:
2026-11-12; the worked examples in `examples/`: 2026-11-13; the 50 Gbp release `rM.2`: 2026-11-15; the 59.88 Gbp
rolling release `r26.11.1`: 2026-11-19; the 74.16 Gbp rolling release `r26.11.2`: 2026-11-22; the 119.90 Gbp rolling
release `r26.11.3`: 2026-11-25; the 287.03 Gbp rolling release `r26.11.4`: 2026-12-04); releases,
paths and costs will change. The operator's version of every command is `RUNBOOK.md` (sections 0, 7, 10, 11).
Numbers carry a label: *measured* (with the file it comes from) or *derived* (with the formula).

## 1. What this is

A release is a fixed snapshot of a set of genomes: genes called, identical proteins stored once, proteins
clustered at 90% and 50% identity (NR90, NR50) and, in some releases, Pfam domains; once built it never changes.
A search runs your profile HMM (HMMER3 `hmmsearch`, through pyhmmer) against every distinct protein of one
release and keeps the proteins at or above your bit-score cutoff. It will not run without a positive control, a
protein you know it must find, and it also searches a shuffled copy of your model, which must find nothing. For
every gene that carries a hit protein it reads the genes on either side, in contig order. You get a hit table, the
hit sequences, one table per hit locus, and counts of which clusters (and Pfam families) sit next to your hits.

What exists, on the pod `wilkcomp02`, in the data root `/tmp/if2453/r10/root` (a search pack is a read-only copy
of a release's proteins laid out for searching, one per release, shared; the pod's packs belong in one place, the
host profile's pack directory `/tmp/if2453/bio-box/packs`, card W-22):

| Release | Contents | Search pack |
|---|---|---|
| `rN.1` | 27,258 phage genomes and 2,497 complete prokaryote genomes; 12,048,866 genes; 10,620,684 distinct proteins; NR50 2,966,200 and NR90 8,278,537 clusters; no Pfam (*measured*, `planning/tasks/STATUS.md`, "10 Gbp rebuild"; `planning/measurements/2026-11-10_trial_search_rN1.md`) | yes; until the operator copies it into the profile's pack directory, in `/tmp/if2453/w19/packs` (section 2) |
| `rN.2` | the same genomes with Pfam 38.2 domains | none yet: ask the operator for one (RUNBOOK section 7, `pack build`; a release too large for one process under the CPU budget, such as the 50 Gbp `rM.2`, is built with `pack build --parts N`, card W-35, and gives the same pack) |
| `rN.3` | the same genomes with Pfam 38.2, built by the current code (card C-17): the one to use for the 10 Gbp set; the worked commands of this guide were run on it; archived under DEC-66 (2026-11-22) | removed from `/tmp` with the release's large files (DEC-66); reproducible with `pack build` after a restore from the backup tar |
| `rM.2` | the 50 Gbp set (superseded as `--release latest` by `r26.11.1` on 2026-11-19; archived under DEC-66 on 2026-11-22): the genomes of `rN.3` and 9,469 more complete prokaryote genomes (stages `P3` to `P6`; *derived*: 39,224 less 29,755), 39,224 genomes in all; 45,815,843 distinct proteins; NR50 8,192,065 and NR90 31,183,876 clusters; Pfam 38.2 on every stage (*measured*, `planning/tasks/STATUS.md` handoff of 2026-11-14). Both worked examples hold on it (*measured*, `planning/measurements/2026-11-14_release_examples_rM2.md`). A search costs about four times what it costs on `rN.3` (the RNA polymerase search 40.9 CPU-minutes, *measured*, the same note). Two limits: it holds no CRISPR arrays; and its stages `S1`, `P1` and `P2` have no label table in its manifest, so a command that looks a contig up by accession prints one `note:` line and scans those stages (a few seconds; card W-36) | removed from `/tmp` under DEC-66 (it was pack `26e10f05401faeefb78769e83f7f6cb4`, 25.8 GB, built in parts, card W-35; reproducible with `pack build` after a restore) |
| `r26.11.1` | the 59.88 Gbp nine-stage rolling release (`S1`, `P1` to `P6`, `H1` huge phages, `PL1` PLSDB plasmids; superseded as `--release latest` by `r26.11.2` on 2026-11-22; retired under DEC-66 on 2026-11-25): 114,629 genomes, 122,626 contigs (7,046 shared across genomes), 57,086,886 genes, 49,102,041 distinct proteins, NR50 9,291,312 and NR90 33,117,773 clusters, Pfam 38.2, both CRISPR array producers (16,067 default 3-repeat and 493 filtered 2-repeat near-Cas arrays) and `contig_label` on every stage (*measured*, `planning/measurements/2026-11-16_release_r26.11.1.md`). Both worked examples hold on it, all 39 invariants including the CRISPR array checks; the RNA polymerase example took 53.5 CPU-minutes (*derived*, the same note) | removed from `/tmp` on 2026-11-25 under DEC-66 (it was pack `f8ab9bd5c5a6c8858e60bf639323c457`, 29.29 GB, built in 10 parts, *measured*, `planning/measurements/2026-11-16_release_r26.11.1.md`; the release's files are in `added_r26_11_1.tar` on `/stor/work` and `tower`) |
| `r26.11.2` | the 74.16 Gbp eleven-stage rolling release (`S1`, `P1` to `P6`, `H1` huge phages, `PL1` PLSDB plasmids, `C5` complete prokaryote strains, `V1` UHGV gut viruses; superseded as `--release latest` by `r26.11.3` on 2026-11-25; retired under DEC-83 on 2026-11-29): 285,014 genomes, 293,637 contigs (9,593 shared across genomes), 72,927,956 genes, 57,780,176 distinct proteins, NR50 10,091,519 and NR90 35,475,280 clusters, Pfam 38.2, both CRISPR array producers (18,553 default 3-repeat and 589 filtered 2-repeat near-Cas arrays) and `contig_label` on every stage (*measured*, `planning/measurements/2026-11-21_release_r26.11.2.md`). Both worked examples hold on it, all 39 invariants including the CRISPR array checks; the RNA polymerase example took 64.0 CPU-minutes (*derived*, the same note) | removed from `/tmp` on 2026-11-29 under DEC-83 (it was pack `02dec8312fff239cfed68b255e02f60e`, 36.01 GB, built in 10 parts, *measured*, `planning/measurements/2026-11-21_release_r26.11.2.md`; the release's files are in `added_r26_11_2.tar` on `/stor/work` and `tower`) |
| `r26.11.3` | the 119.90 Gbp (*derived*) thirteen-stage rolling release (`S1`, `P1` to `P6`, `H1`, `PL1`, `C5`, `V1`, `G1` GlobDB archaea, `SPX1` SPIRE unbinned `>= 5 kb` metagenomes at `--depth called`), the one to use from 2026-11-25 to 2026-12-04 (superseded as `--release latest` by `r26.11.4`; still in place, searchable with `--release r26.11.3`): 3,121,518 genomes, 4,338,167 contigs (21,710 shared across genomes), 119,876,311 genes, 102,337,875 distinct proteins, NR50 22,155,373 and NR90 71,208,987 clusters, Pfam 38.2 on 12 `annotated` stages (`SPX1` `called`), 25,659 default 3-repeat and 716 filtered 2-repeat near-Cas CRISPR arrays, and `contig_label` on all 13 stages (*measured*, `planning/measurements/2026-11-24_release_r26.11.3.md`). Both worked examples hold on it, all 39 invariants including the CRISPR array checks; the RNA polymerase example took 127.2 CPU-minutes (*derived*, the same note) | yes, in the profile's pack directory, found with `--profile` alone (pack `2c94c11d5ddacf0e1f0dc8a2724ae1a6`, 89.01 GB, built in 16 parts, *measured*, `planning/measurements/2026-11-24_release_r26.11.3.md`) |
| `r26.11.4` | the 287.03 Gbp thirty-two-stage rolling release (the thirteen stages of `r26.11.3`, then IMG/VR (`V2`), plasmids (`PL2`, `PL3`), Chinese gut viruses (`CG1`), mobile elements (`MGE1`, `MGE2`), satellites and small viruses (`SAT1`), Borgs and megaplasmids (`ECE1`), organelles (`O1`, `O2`), linear plasmids (`LPL1`), endosymbionts (`SYM1`), long-read viromes (`LRV1`), Logan RT contigs (`LGRT1`), MetaVR and VIRE viruses (`MV1`, `V3`), long-read metagenome contigs (`LR1`) and GlobDB uncultured bacteria (`GART1`, `GART2`)), since 2026-12-04 **the one to use** (and what `--release latest` resolves to): 6,719,966 genomes, 14,472,187 contigs, 310,002,845 genes, 245,081,508 distinct proteins, NR50 60,321,927 and NR90 172,244,440 clusters (`hybrid-b1` clustering, DEC-82), Pfam 38.2 on 24 `annotated` stages (`SPX1`, `CG1`, `LGRT1`, `MV1`, `V3`, `LR1`, `GART1`, `GART2` `called`: their proteins have no Pfam rows, though a search still finds them), and `contig_label` on all 32 stages (*measured*, `planning/measurements/2026-12-01_release_r26.11.4.md`). Both worked examples hold on it, all 39 invariants (the CRISPR-Cas example after a rerun with card `W-54`, DEC-105); the RNA polymerase example took 399.8 CPU-minutes at 16 threads (*derived*, the same note): budget about three times `r26.11.3`'s per search | yes, in the profile's pack directory, found with `--profile` alone (pack `070749574f91514300d859e886a6f41a`, 228.21 GB, built in 32 parts, *measured*, `planning/measurements/2026-12-01_release_r26.11.4.md`) |

## 2. Before you start

- Everything runs on the pod, in `bash`, inside the project's container image. Paste the block of RUNBOOK
  section 0 once per shell, with every value marked `real:`. It defines `bio-box` (one short command in its own
  memory-capped scope) and `$TREE`, `$IMAGE`, `$DIGEST`, `$PYTHONPATH_POD`, `$PROFILE`, `$BBTMP`.
- `$TREE` is a current checkout on the pod (`main` is kept current with `plan/task-cards` via pull request under
  DEC-99; `~/bio-box` on the pod updates only when the PI runs `git push pod`, so ask the operator which mirrored tree
  is current).
- The pod is shared: a search goes through `scripts/pod_run.sh` with at most a few threads (4 below). The 40
  threads by day and 56 at night are a total over everything we run (RUNBOOK section 10).

Then your own directories; keep every file you pass under `/tmp/if2453`, which is bound into the image.

```bash
export ROOT=/tmp/if2453/r10/root
export WORK=/tmp/if2453/pi-search
mkdir -p "$WORK"
cp /tmp/if2453/trial2/work/RNA_pol.hmm "$WORK/"   # Pfam PF00940, T7-like RNA polymerase: the worked example
```

Where the search pack is: the commands below pass `--profile "$PROFILE"` and so find a release's pack in the
profile's pack directory, `/tmp/if2453/bio-box/packs` (`$BBTMP/packs`; card W-22); you never name it. Until the
operator has copied `rN.1`'s pack there (as of 2026-11-12 it is in `/tmp/if2453/w19/packs`), add `--pack-dir
/tmp/if2453/w19/packs` to each `releases`, `search` and `nbr` command; without it a search says `no search pack
of release rN.1 in the pack directory /tmp/if2453/bio-box/packs` and exits 2, and `releases` shows `-` for the
pack. The pack directory may be read-only for you: a search writes nothing into it.

The table in section 1 will age; `releases` lists what the root holds now, one line per release: its stages,
genomes, contigs and distinct proteins, its domain libraries (Pfam or none), whether it has the lookup tables of
the current code (`member_cluster`, `contig_label`, `domain_family_tokens`; `no` means slower lookups, section 8;
`partial(not S1,...)` names the stages without the table),
and the search pack it has in the profile's pack directory (card W-23):

```bash
bio-box releases --root "$ROOT" --profile "$PROFILE"
```

In place of a release's name, every command below also takes `--release latest` (card W-37): the newest release
that has a manifest, and for `search hmm` and `search run` the newest that also has a verified search pack. The
command prints on stderr which release that is and writes its real name into every output and run record; the
last column of `releases`, `latest`, marks it (`read`, `search`, or both).

## 3. Choose a positive control

A positive control is one protein of the release that your model must find; if the run misses it, the run ends
`failed` (`positive control not recovered`) with no tables, so a wrong cutoff or model shows up as a failure, not a
short list. Pick a protein whose family you trust and that scores well above the cutoff.

You name it by one gene, in either of two forms. GenBank's, copied from a record: `ACCESSION:START..END`, 1-based
with both ends included, so T7 gene 1 (GenBank `NC_001604`, 3171..5822) is `NC_001604:3171..5822`. Or bio-box's
own, which every table it writes uses: `ACCESSION:START-END`, 0-based and half-open (`START` is the GenBank start
minus 1, `END` the GenBank end), so the same gene is `NC_001604:3170-5822`. Two dots or one dash decide which;
anything else (`3171.-5822`, `3171...5822`) is refused with both spellings of what you may have meant. Find it with
`find`:

```bash
bio-box find --root "$ROOT" --release rN.1 --accession NC_001604
bio-box find --root "$ROOT" --release rN.1 --accession NC_001604:3171..5822
bio-box find --root "$ROOT" --release rN.1 --protein 2eef240afefddcd2c8ac7660eb50e384
```

Columns: accession, contig_uid, start, end, strand, feature_uid, protein_uid, then the gene in both forms, `span`
(`NC_001604:3170-5822`) and `genbank_span` (`NC_001604:3171..5822`). The first lists the 49 genes of the T7 genome;
the second the one gene, with its protein uid; the third every gene that carries that protein (33, in 33 T7
isolates). Each took about 4 s on `rN.1` and printed an expected `note: ... slow path` line (*measured*,
`planning/measurements/2026-11-11_trial_search_rN1_second.md` section 1, with the 0-based form; section 8 below).

`--positive` also accepts text from a contig's header (case-sensitive), such as `'Enterobacteria phage T7'`. On a
real release that text names many contigs and every gene on them, so the command stops with exit 2 and lists up to
20 matching genes, each as `ACCESSION:START-END(strand)`, the same as `ACCESSION:START..END`, protein uid and
header. Copy one gene from that list.

## 4. Run a search

One command, in a capped unit (`pi-rnap` is the unit's name; use a new name for every launch):

```bash
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --mem 32G --threads 4 --bind /tmp/if2453 --bind /tmp/if2453/r10:/tmp/if2453/r10:ro --env PYTHONPATH="$PYTHONPATH_POD" pi-rnap search hmm --root "$ROOT" --release rN.1 --profile "$PROFILE" --hmm "$WORK/RNA_pol.hmm" --bits 30 --neighbors 5 --positive NC_001604:3170-5822 --out "$WORK/rnap" --cpus 4 --mem-gb 30
```

Before `pi-rnap` are the unit's limits: 32 GB of memory, 4 CPUs, the image, and the release bound read-only so
nothing can write into it. After it, the search:

| Flag | Meaning |
|---|---|
| `--root`, `--release` | the data root, and the release in it to search |
| `--profile` | the host profile: thread and memory caps, where runs are kept, and the pack directory where the release's search pack is (`/tmp/if2453/bio-box/packs`) |
| `--hmm` | your HMM file (HMMER3 format) |
| `--model` | the model to use, by name or accession, when the file holds several |
| `--bits` | inclusion cutoff, in bits, on the full-sequence score (E-value cutoffs are refused) |
| `--neighbors` | genes on each side of each hit in the neighbour tables (default 5) |
| `--positive` | the positive control, `ACCESSION:START..END` (GenBank), `ACCESSION:START-END` or header text (section 3) |
| `--out` | a new or empty directory, outside the data root, for the results |
| `--cpus`, `--mem-gb` | search threads, and its memory limit in GB; never above the profile's caps |
| `--library`, `--threads` | the domain library for `pfam_architecture` when there are several; export threads (default 4) |
| `--runs`, `--work`, `--pack-dir` | where runs and their scratch go, and where the pack is, if not where the profile says (section 2) |
| `--cpu-min`, `--wall-s` | limits of the search itself (defaults 300 CPU-minutes, 6 hours) |

For multi-HMM panels (multiple subunits, subtype profiles, outgroup decoys, and circular-aware co-occurring system calling), use `bio-box search panel` (card W-39) and mount its Parquet outputs in DuckDB with `bio-box sql --panel NAME=DIR`:

```bash
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --mem 32G --threads 4 --bind /tmp/if2453 --bind /tmp/if2453/r10:/tmp/if2453/r10:ro --env PYTHONPATH="$PYTHONPATH_POD" pi-panel search panel --root "$ROOT" --release latest --profile "$PROFILE" --hmm "$WORK/anchors.hmm" --cutoff gathering --positive NZ_AP026781.1:426340-427525 --min-models 2 --max-gap-genes 10 --out "$WORK/panel_out" --cpus 4
bio-box sql --root "$ROOT" --release latest --panel p="$WORK/panel_out" -e "SELECT contig_accession, models_ordered, span_bp FROM p_loci ORDER BY contig_accession"
```

For candidate-stage 3D structural homology follow-up on folded `protein_uid`s or `NR50`/`NR90` representatives (`.pdb`, `.cif`, `.cal`, `.bca`, or a manifest TSV) against external Reseek `.bcb` databases (`AFDB50`, `BFVD`, `PDB100`), use `bio-box search reseek` (card W-47) and mount its Parquet outputs in DuckDB with `bio-box sql --reseek NAME=DIR`:

```bash
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --mem 16G --threads 4 --bind /tmp/if2453 --bind /tmp/if2453/r10:/tmp/if2453/r10:ro --env PYTHONPATH="$PYTHONPATH_POD" pi-reseek search reseek --root "$ROOT" --release latest --profile "$PROFILE" --structures "$WORK/folded_reps" --db afdb50="$WORK/dbs/afdb50.bcb" --mode sensitive --standard family,superfamily,fold --expand-cluster nr50 --out "$WORK/reseek_out" --cpus 4
bio-box sql --root "$ROOT" --release latest --reseek st="$WORK/reseek_out" -e "SELECT contig_accession, model_standard, target_id, ts, pvalue, lddt, dali_score FROM st_orf_hits ORDER BY pvalue LIMIT 20"
```

When a rare hit is a singleton or truncated at a short metagenomic contig edge, expand it across `Logan` SRA assemblies (`s3://logan-pub/`) with `bio-box search logan` (card W-48) — either by nucleotide $k$-mer discovery (`--mode kmer` via NCBI Pebblescout or offline `--runs-tsv`) or streaming `logan50` byte-range HMM slices (`--mode hmm`) — deduplicating contigs against `--release` by `contig_uid`, trimming `DEC-65` terminal repeats, calling full neighborhoods locally, and mounting results in SQL with `bio-box sql --logan NAME=DIR`:

```bash
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --mem 32G --threads 4 --bind /tmp/if2453 --bind /tmp/if2453/r10:/tmp/if2453/r10:ro --env PYTHONPATH="$PYTHONPATH_POD" pi-logan search logan --root "$ROOT" --release latest --profile "$PROFILE" --mode kmer --contig NZ_AP026781.1:426340-427525 --hmm "$WORK/anchors.hmm" --cutoff gathering --max-runs 100 --min-models 2 --out "$WORK/logan_out" --cpus 4
bio-box sql --root "$ROOT" --release latest --logan lg="$WORK/logan_out" -e "SELECT logan_contig_id, contig_len, is_circular, models_hit FROM lg_contigs ORDER BY contig_len DESC LIMIT 20"
```

The worked example is this exact search, kept as a directory that reruns it and checks its answer on every
milestone release: `examples/rnap/` (card E-11; `examples/README.md` explains the examples). Its README holds the
numbers this guide used to hold twice: how many proteins and genes it finds in phages and prokaryotes, the control's
score, its agreement with `hmmsearch` run by hand, its neighbours, its flank groups and its cost, each measured on
`rN.3` and recorded per release in `examples/rnap/recorded/`.

Cost with the current code, 4 CPUs on a loaded pod: 244.6 s for the whole command, 9.53 CPU-minutes, the search
process at most 1.78 GiB and the unit 4.57 GB including file cache (*measured*,
`planning/measurements/2026-11-11_search_memory_rN1.md`, addendum W-21). Memory no longer grows with the
release (card W-19). A pack without a verification record is checked in full first, about 130 s more (same
file, section 4).

The log is `$BBTMP/logs/pi-rnap.log`. About 6 s after launch it has a line `search run: <run id> running`
(*measured*, same file); that id names the run. Watch and stop:

```bash
tail -n 5 "$BBTMP/logs/pi-rnap.log"
grep "search run:" "$BBTMP/logs/pi-rnap.log"
RUN=87021d87e0f41e453c14d35763d51d17   # the id from your own log line; this one is the trial's
bio-box search status "$RUN" --root "$ROOT" --profile "$PROFILE"
bio-box search cancel "$RUN" --root "$ROOT" --profile "$PROFILE"
```

`status` prints `"status": "running"`, then `ok` or another status (`failed`, `stopped`, `oom`, `timeout`) with
the reason. `cancel` (or `systemctl --user stop pi-rnap`) ends the run `stopped`. A finished log has one line per
output file with what it holds (`wrote .../hits.tsv: 2581 rows`, `.../hits.faa: 1957 sequences`, `.../loci: 2581
tables, ... rows`; every command given `--out` prints such a line), then the run id and `ok`, one line per file, and
`pod_run: pi-rnap exited 0`. `exited 2`: refused before the search (positive
control, missing pack, `--out` not empty; the log says which). `exited 1`: the run ended other than `ok`, and
`--out` holds only `recipe.yaml`.

## 5. What comes out

In `--out` (`$WORK/rnap`); the run itself (its record and raw hits) stays in
`$BBTMP/search/$USER/runs/run=<run id>/`:

| File | What it is for |
|---|---|
| `README.txt` | every file and column below, written by the command itself |
| `recipe.yaml` | the exact search, to run again or change (section 7) |
| `hits.tsv` | one row per gene that carries a hit protein (more rows than proteins: identical proteins are stored once) |
| `hits.faa` | one sequence per hit protein, named by protein uid |
| `neighbors.tsv` | which clusters (and Pfam families) sit near the hits, counted over all hit loci |
| `loci/` | one table per hit gene and its neighbours: `locus_<accession>_<feature_uid>.tsv` |

Conventions in every file. Coordinates (`start`, `end`) are 0-based and half-open: the first base is 0 and `end` is
the first base after the gene, so a gene is `end - start` bases long. Strand is `+1` or `-1`. On a circular contig
a gene across the origin has `end` greater than the contig length. Every id is 32 hex digits. A `feature_uid`
names one gene; an `ordinal` (a gene's position in its contig's gene list) is valid only inside its `tape_version`,
so use `feature_uid` to name a gene.

`hits.tsv`, the columns you will use:

| Column | Meaning |
|---|---|
| `accession`, `header` | the contig's source record (the first, when identical sequences were merged) |
| `start`, `end`, `strand`, `contig_len`, `length` | the gene; the contig's length in bases; the protein's in amino acids |
| `seq_bitscore` | full-sequence score in bits, one decimal |
| `seq_evalue_zref` | E-value at a fixed reference database size of 10^8 sequences, so it compares across releases; at this release's 10,620,684 proteins the E-value would be about 0.106 times it (*derived*: 10,620,684 / 10^8) |
| `pfam_architecture` | Pfam domains along the protein, joined by `+`, a repeated domain written once; `-` when scanned with no hit (`none`), and `?` when `not scanned` (a stage at depth `called`, or a release without Pfam such as `rN.1`) |
| `domain_state` | how the protein's Pfam state is known in this release: `measured`, `inferred`, `none` (in an annotated stage, no hit) or `not scanned` |
| `protein_uid` | the protein; identical sequences share it |
| `nr90`, `nr50`, `nr50_rep` | the protein's clusters at 90% and 50% identity (ids of this release only, not comparable across releases), and the NR50 representative's protein uid (its sequence: section 7) |
| `dist_to_contig_end_bp` | 0: the gene caller marked the gene partial at a contig end (it runs off it); otherwise the distance to the nearer end; the contig length for a circular contig |
| `n_records` | how many input records carried this identical contig sequence; not a hit count |
| `genome_uid`, `contig_uid`, `feature_uid`, `ordinal`, `tape_version` | the genome, the contig and the gene |
| `stage`, `kind` | the build stage the gene comes from (on `rN.*`: `S1` phages, `P1` and `P2` prokaryotes) and its genome's kind (`virus`, `prokaryote`, `plasmid`), so hits split by source with a filter on one column |
| `n_genomes`, `genome_uids` | how many genomes of the release carry the gene's contig, and which (comma-separated); 1 and the one genome unless the contig is shared, for example an identical plasmid in several isolates (card C-21c). `genome_uid` stays the contig's one representative genome |

A locus table (`loci/*.tsv`): line 1 the contig header, line 2 facts (`anchor_feature_uid`, `anchor_protein_uid`,
`censored=true` when a contig end cut the window), then one row per gene. `offset` counts genes from the hit in
coordinate order (lower coordinates negative); `offset_rel` counts along the hit's own strand (positive is
downstream of the hit), so on a `-1` hit the two have opposite signs. `hit_seq_bitscore` is filled when that
neighbour is itself a hit; `delta_bp` is the gap to the hit in bases (no sign); `crosses_origin` marks a gene across
the origin.

**CRISPR arrays beside a locus** (card E-14). On a release that holds CRISPR arrays (the MinCED step of card E-12;
no release holds them yet, 2026-11-14), every locus table ends with an array section after its gene rows: a line
`# crispr_arrays<TAB>window_start=..<TAB>window_end=..`, a column line, and one row per array within the window (a
locus with none has the two lines alone). Arrays are not genes: they have no `offset` or `ordinal` and never count
toward a gene window, so the gene rows are the same with or without them. The window in bases is, for `--window
10g`, from the first base of the farthest gene the table shows upstream to the last base of the farthest one
downstream (a gene across the origin of a circular contig counted on the hit's side), and for `--window 5kb`, from
5,000 bases before the hit to 5,000 after it. An array is listed when at least one of its bases lies in that span.

| Column | Meaning |
|---|---|
| `kind` | `crispr_array` |
| `feature_uid`, `producer` | the array, and the producer that called it: `minced-0.4.2-w8-nr3-r23x47-s26x50` (MinCED, at least 3 repeats, every contig), or `minced-0.4.2-w8-nr2-r23x47-s26x50-cas1kb-caspfam1-pfam-38.2` (card E-15: MinCED at 2 repeats, kept only within 1 kb of a gene with a Cas domain in the Pfam scan, outside genes and away from every 3-repeat array; the short arrays of minimal CRISPR-Cas systems). A release may hold both; an array is called by one of them only |
| `start`, `end`, `strand` | the array on the contig, 0-based half-open; strand `+1` always (MinCED does not say which way an array is transcribed) |
| `n_repeats`, `n_spacers`, `repeat` | its repeats and spacers, and its commonest repeat sequence |
| `delta_bp` | the gap to the hit in bases, negative when the array overlaps the hit |
| `side_rel` | `1` downstream of the hit along the hit's strand, `-1` upstream, `0` overlapping it |
| `partial` | `true` when part of the array lies outside the window |
| `crosses_origin` | `true` when the array is reached across the origin of a circular contig |

On such a release `neighbors.tsv` also ends with one more table (section 6) and `README.txt` with a paragraph on
these rows. On a release without arrays every file is exactly as before. The `--json` records of `nbr` and `nbr
summarize` carry no arrays.

### Keeping your results

`--out` and the run are on the pod's `/tmp`, which a reboot may clear. `results` keeps a finished run on the pod's
permanent storage (card W-28, DEC-33; RUNBOOK section 7, *Keep the results*). `results archive` packs the run and
its output directories into one archive in a waiting area on `/tmp`. Every directory `search hmm`, `nbr --out DIR` and
`nbr flanks --out DIR` write holds a small file `RUN` (card W-29: two lines, `run<TAB>ID` and `release<TAB>R`, no path
or date), so `--under DIR` finds them: every directory in DIR, or up to 4 levels below it, whose `RUN` names this run
(repeat `--under` for more places). `--with PATH` still names an output by hand: needed for a `hits.tsv` written alone,
for outputs written before card W-29 (they have no `RUN`), and for a directory outside every `--under`. A directory
whose `RUN` names another run, or a `search hmm` directory whose `recipe.yaml` is another run's, is refused. The run's
record keeps the command you typed (`command` in its `limits_json`; its `argv` is the worker's). The same directories
give the same archive however they were given. The permanent storage takes only files of
at least 64 MiB (AGENTS 7.3), so the operator's `results flush` moves waiting runs there together once they add up
to that. A run alone is usually smaller: the worked example's run with its `search hmm` directory is 12,492,800
bytes, with its five `nbr flanks` directories 164,618,240 (*measured*, RUNBOOK Appendix A, card W-28). Until a
flush, a run waits on `/tmp`: copy what you need now to your laptop. `results list` says where each kept run is;
`results get` brings one back into a new directory, every file checked against its sha256. Archiving the same run
again changes nothing; archiving it later with further outputs (DEC-42) makes a second archive of the run beside
the first, which is never changed. `results list` shows both; `results get RUN` takes the one with the most files
and says which on stderr, and `results get RUN:SHA256PREFIX` (or `results get RUN --sha256 PREFIX`) takes another. The results are kept under the
pod's bulk area, in `/stor/scratch/Wilke/if2453/all-the-data/results` (card W-33, DEC-42).

```bash
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --mem 8G --threads 1 --bind /tmp/if2453 --bind /stor/scratch/Wilke/if2453/all-the-data --env PYTHONPATH="$PYTHONPATH_POD" pi-keep results archive "$RUN" --profile "$PROFILE" --under "$WORK"
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --mem 8G --threads 1 --bind /tmp/if2453 --bind /stor/scratch/Wilke/if2453/all-the-data --env PYTHONPATH="$PYTHONPATH_POD" pi-list results list --profile "$PROFILE"
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --mem 8G --threads 1 --bind /tmp/if2453 --bind /stor/scratch/Wilke/if2453/all-the-data --env PYTHONPATH="$PYTHONPATH_POD" pi-get results get "$RUN" --profile "$PROFILE" --out "$WORK/rnap_back"
```

Each writes its lines to `$BBTMP/logs/<unit>.log`. `archive` ends with the archive's line (run id, release, the
run's date, status, sha256, size, files, outputs, where) and how much is waiting; `get` restores `run/` (the run's
record and tables), `outputs/<name>/` and `FILES.tsv` (every file's size and sha256).

## 6. Reading neighbourhoods

A locus is one hit gene with its window; the hit is not its own neighbour. `neighbors.tsv` starts with
`# key<TAB>value` totals (loci, contigs, loci cut by a contig end, neighbour genes; the example's are in
`examples/rnap/README.md`), then one table per level (`pfam`, `nr50`, `nr90`), 50 rows at most.

| Column | Meaning |
|---|---|
| `key` | the cluster's uid at the `nr50` and `nr90` levels, the Pfam family at the `pfam` level |
| `rep_uid`, `rep_length` | the cluster's representative protein and its length |
| `model_name` | on a release with Pfam, the domain name most members carry; empty otherwise |
| `n_loci`, `share_of_loci` | hit loci with at least one such neighbour, and the share of all loci |
| `n_neighbors` | (locus, neighbour gene) pairs; a gene in the windows of two hits counts twice |
| `n_genomes` | genomes with such a neighbour |
| `offsets`, `modal_offset` | `offset:count` pairs and the commonest offset, along the hit's strand (as `offset_rel`, though the name lacks `_rel`) |
| `same_strand_share` | the share of those neighbours on the hit's strand |
| `unannotated` | `true` on the row of neighbours with no cluster or family at that level |

On a release with CRISPR arrays (card E-14; section 5) one more table follows the levels, one row per array producer:
`kind` (`crispr_array`), `producer`, `n_loci` (all hit loci), `n_loci_with_array` (loci with at least one array within
the window in bases), `share_of_loci`, `n_loci_partial_only` (loci whose only arrays there run out of the window) and
`n_arrays` (distinct arrays within some window). The tables before it do not change.

Read rows by `n_loci`, then `modal_offset`: a cluster or family that sits at one offset in nearly all its loci is a
conserved neighbour (the example's top rows, with their offsets, are in `examples/rnap/README.md`). On `rN.1` (no
Pfam) a cluster is only an id. To name one, look up its representative: `bio-box find --protein <rep_uid>` gives an
accession and coordinates, and `bio-box seq --protein <rep_uid>` the sequence (section 7). On `rN.2` and `rN.3` the
neighbours carry Pfam names: in T7's own locus the gene at -1 is T7's protein kinase (gene 0.7, `Phage_T7_kinase`)
and the one at +3 its DNA ligase (gene 1.3), which the example checks on every release.

These are counts, not significance: no enrichment statistic exists yet, and identical genomes count separately
(T7 gp1 alone is in 33 genomes). Look at one locus:

```bash
ls "$WORK"/rnap/loci/locus_NC_001604_*
column -t -s $'\t' "$WORK/rnap/loci/locus_NC_001604_39f9ef263e234b012d2671634468546e.tsv"
```

Arrays beside a locus need a release that holds them. Release `r26.11.1` is the first release to list both CRISPR
producers on every stage (default three-repeat MinCED and card E-15's filtered two-repeat producer beside Cas genes).
The complete type I-F system of the CRISPR example's control genome (its Cas7f,
`NZ_AP026781.1:687857-688841`), 10 genes on each side:

```bash
bio-box nbr 07ba31e0f0e5ffcc30388139b5ec30e4 --root "$ROOT" --release r26.11.1 --profile "$PROFILE" --window 10g --format tsv --out "$WORK/r26_cas7f"
```

Its table (`locus_NZ_AP026781.1_099ffda89602165c6368d6a601339856.tsv`) ends with the window `676009` to `697441` and
the two arrays of the system, one on each side: 27 repeats at 679543-681134 (`side_rel -1`, 6,723 bases before the
Cas7f) and 21 repeats at 689534-690762 (`side_rel 1`, 693 bases after it), both with the repeat
`CTTCACTGCCGAGTAGGCAGCTTAGAAA` (*measured*, wilkcomp02, 2026-11-19). The same command for the TniQ of the Tn7-like
element (`28e32e6533f7f55e5bca64f44c89b426`) now shows its one-spacer, two-repeat array at 422557-422647 (`side_rel 1`,
3,693 bases from TniQ, repeat `TTATTATCAGCTACCTATTCGGCAGTTCAC`), called by the filtered producer
`minced-0.4.2-w8-nr2-r23x47-s26x50-cas1kb-caspfam1-pfam-38.2` (*measured*, wilkcomp02, 2026-11-19).

### Which loci share a context: `nbr flanks`

`nbr flanks` groups a run's loci by what flanks them (card W-25; method in `planning/design/W-25_flanks.md`). Each
flanking gene becomes a token: its NR50 cluster (`--level nr50`, the default), NR90 cluster or Pfam architecture
(`--level pfam`), with its side and its strand relative to the hit; a gene without one is a token of its own, so
unannotated genes never make two loci look alike. Loci are grouped by the hit protein's own NR90 cluster
(`--group-by anchor-nr50` or `none` for wider groups); loci with identical flanks collapse into one leaf; each group
gets two distance matrices, a UPGMA tree and context types (the tree cut at `--cut`, default 0.5):

```bash
bio-box nbr flanks "$RUN" --root "$ROOT" --profile "$PROFILE" --window 5g --level nr50 --out "$WORK/rnap_flanks"
```

| File | What it is for |
|---|---|
| `context_types.tsv` | one row per hit locus (named by the hit gene's `feature_uid`): its `group`, `context_type`, stage, kind, genomes, and `cut_up`/`cut_down` when a contig end cut the window |
| `conservation.tsv` | per group, context type and neighbour: `share_of_loci`, `modal_offset` (along the hit's strand), `same_strand_share`, `n_genomes`; read it as `neighbors.tsv` per context type |
| `groups.tsv` | the run's settings as `# key` lines, then per group its loci, leaves and number of context types; `sampled=true` when a group had more than `--max-loci` leaves (2,000) and only the first 2,000 by name went into the tree |
| `groups/<group>/` | `distance_j.tsv` (1 − shared share of tokens), `distance_a.tsv` (1 − shared share of adjacent token pairs: it also sees a changed gene order), `positions.tsv` (positions compared), `tree.nwk`, `leaves.tsv` (each leaf's tokens and loci) |

`--distance a` builds the tree on the order-aware distance instead; `--export gff` adds one GFF3 per locus for
outside viewers. A locus cut by a contig end is compared only over the genes both loci have on that side. On `rN.3`
the RNA polymerase run's groups, context types and cost are in `examples/rnap/README.md`, which runs this command
with `--figure`. On phages use `nr50`: at `pfam` most phage genes have no domain, each is its own token, and nearly
every locus becomes its own type (*measured*, `planning/measurements/2026-11-12_flanks_rN3.md`).

`--figure` adds a synteny figure per group, `groups/<group>/figure.svg` and `figure.pdf` (card W-27). Each figure has
one row per leaf in tree order, with the UPGMA tree at the left and the cut drawn as a dashed line. A row draws the
leaf's first locus to scale, centred on the hit (black), with upstream on the left along the hit's strand; arrows
point the way each gene runs relative to the hit. A family has the same colour in every group of the run. Families
found in fewer than 10% of a group's loci are grey, and genes with no id at the level are white. A `//` marks a linear
contig's end that cuts the window. The legend names each coloured family (at `nr50`, its cluster uid prefix and its
genes' commonest Pfam architecture) with the share of loci that hold it.

At `nr50` and `nr90` two colour rules are on by default when the release has a domain library (DEC-41, card W-32). The
command decides that from the release's manifest, not from the directories: some file of `l1_domains` must be listed
there (with `--library L`, one of library `L`). First, `--colour-weight anchor-nr90` counts loci whose hits share an
NR90 cluster as one toward the 10%, so 42 near-identical phage copies no longer take every colour. Second,
`--colour-fallback pfam` gives a gene whose cluster is rare the colour of its Pfam architecture when that architecture
reaches 10%. A species' own cluster of a Cas protein, for example, then shows as "Pfam Cas_Csy4". It also keeps one
colour per family: a common cluster whose genes carry that architecture is drawn in the same Pfam colour in every
group, and the legend lists the architecture, not the cluster. On the CRISPR example's 157 Cas7f loci in one group
this colours 37 of the 39 Cas genes of the Tn7-like loci, where the unweighted colours left them all grey (*measured*,
`planning/measurements/2026-11-13_flanks_context_types.md`). `--colour-weight locus --colour-fallback none` draws the
old colours. Without a manifest that lists a library, and always at `pfam`, those old colours are the defaults, and
`--figure` says so in one `note:` line on stderr (not at `pfam`). The tables never depend on these options; the figure's
title and `README.txt` say which colours were used. `--auto-cut N` cuts each group's tree into at most N context types
instead of `--cut` (coarse: on mobile elements it cuts near 1, where a type means loci that share something); there is
no `--auto-cut gap`. Columns at the right give the locus
accession, the loci collapsed into the leaf, the context type, genome kind, stage, taxonomy (`-`: the release has
none) and the hit's NR90 cluster. A figure shows at most `--figure-rows` rows (default 60). For a larger group it
shows the largest leaf of each context type, then the largest remaining leaves, restricts the tree to those, and says
so in its title. The same inputs give the same bytes; neither file holds a date. A figure costs about half a second
per group (*measured*, `planning/measurements/2026-11-12_flanks_rN3.md`); the T7-like group's figure is in
`examples/rnap/figures/`. The command needs matplotlib, which `uv.lock` pins; where it cannot be imported, `--figure`
is refused before anything is written.

## 7. Going further with the separate commands

`search hmm` is these commands in a row; each can be run alone on a finished run, with its own window or format.
A higher cutoff needs no new run: filter `seq_bitscore` in `hits.tsv`. A lower one does. Copy the recipe, change
`inclusion_bits`, and run it (a new unit name; `--wait` is required inside a unit):

```bash
cp "$WORK/rnap/recipe.yaml" "$WORK/rnap25.yaml"
sed -i 's/inclusion_bits: 30.0/inclusion_bits: 25.0/' "$WORK/rnap25.yaml"
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --mem 32G --threads 4 --bind /tmp/if2453 --bind /tmp/if2453/r10:/tmp/if2453/r10:ro --env PYTHONPATH="$PYTHONPATH_POD" pi-rnap25 search run "$WORK/rnap25.yaml" --root "$ROOT" --release rN.1 --profile "$PROFILE" --cpus 4 --mem-gb 30 --wait
```

Then, with `RUN` set to the new run id from `$BBTMP/logs/pi-rnap25.log`, the tables, the hit sequences, and the
neighbours with a wider window (`10g` is 10 genes on each side; `5kb` is 5,000 bases):

```bash
bio-box search hits "$RUN" --root "$ROOT" --profile "$PROFILE" --format tsv --out "$WORK/rnap25_hits.tsv"
bio-box search hits "$RUN" --root "$ROOT" --profile "$PROFILE" --format faa --out "$WORK/rnap25_hits.faa"
bio-box nbr summarize "$RUN" --root "$ROOT" --profile "$PROFILE" --window 10g --by nr50,nr90 --out "$WORK/rnap25_neighbors_10g.tsv"
bio-box nbr "$RUN" --root "$ROOT" --profile "$PROFILE" --window 10g --format tsv --out "$WORK/rnap25_loci_10g"
```

Each took 6 to 13 s and at most 1.3 GB of memory on `rN.1` (*measured*, second trial file, section 2). On a
release with Pfam use `--by pfam,nr50`. `nbr summarize --top 0` lists every cluster, not 50.

Below: one protein's sequence and its genes (`seq` reads the protein by its uid: it takes several uids, or
`--proteins-file` with one per line, and `--out FILE`); a stretch of a contig, by accession in either coordinate
form, or by contig uid, `--strand -1` for the reverse complement (an end past the contig's length crosses the
origin of a circular contig); every protein of the release as FASTA named by protein uid, which you need only to
search all of them with another tool (88.2 s, 3.7 GB, 2.28 GB of memory on `rN.1`, *measured*,
`planning/measurements/2026-11-10_trial_search_rN1.md`); and a check that the release is intact (it re-reads every
file; about 60 s on `rN.1`, *measured*, the same file).

```bash
REP=2eef240afefddcd2c8ac7660eb50e384   # T7 gp1 here; put a rep_uid from neighbors.tsv or nr50_rep from hits.tsv
bio-box seq --root "$ROOT" --release rN.1 --protein "$REP"
bio-box find --root "$ROOT" --release rN.1 --protein "$REP"
bio-box seq --root "$ROOT" --release rN.1 --contig NC_001604:3171..5822
bio-box seq --root "$ROOT" --release rN.1 --contig NC_001604:3171..5822 --strand -1 --out "$WORK/t7_gene1_rc.fna"
bio-box export proteins --root "$ROOT" --release rN.1 --out "$WORK/proteins.faa"
bio-box release verify --root "$ROOT" --release rN.1
```

A FASTA header from `seq` names the uid and the release, and for a stretch of contig its accession, `start` and
`end` (0-based, half-open), `strand` and the contig's length. Any other question about the release (how many hits
per genome, which genes sit on a contig, what a cluster holds) is a SELECT on its catalog with `bio-box sql`; the
agent guide (`AGENT_GUIDE.md` section 5) lists the tables and gives examples. It runs nothing that writes, and
says on stderr how much of each table each statement read:

```bash
bio-box sql --root "$ROOT" --release rN.1 -e "SELECT key, value FROM catalog_info ORDER BY key"
```

The worked examples are in `examples/` (`examples/README.md`): the RNA polymerase search of this guide
(`examples/rnap/`), and CRISPR-Cas systems carried by Tn7-like transposons (Peters et al. 2017) with TniQ and Cas7f
as anchors, the same commands and a comparison with the paper (`examples/crispr_cas_neighbourhoods/README.md`). Each
runs as one command and checks its answer; both are rerun on every milestone release.

## 8. Limits and rough edges today

- The active data root lives on the pod's local disk (`/tmp/if2453/r10/root`), with verified `.tar` backups of the
  stages and releases through `r26.11.3` on durable storage (`/stor/work/Wilke/if2453/all-the-data/root_backups/`,
  mirrored to `tower`, `STATUS.md` handoff; `r26.11.4`'s release tar: `added_r26_11_4.tar` on `/stor/work` and `tower`, `104,552,407,040` B, sha256 `1f44b1a9…f3fc` read back on both (*measured*, 2026-12-04)). Your own
  search results can be kept (section 5, *Keeping your results*) under the pod's bulk area.
- `r26.11.4` (`--release latest`) and `r26.11.3` have verified search packs in the profile's pack directory
  (`/tmp/if2453/bio-box/packs`, card W-22), found with `--profile` alone; `r26.11.2` (retired on 2026-11-29),
  `r26.11.1` (retired on 2026-11-25) and the older releases `rN.1a`..`rM.2` are archived (`DEC-66`, `DEC-83`): their
  large `release=` files and packs are off `/tmp`, and a command on one of them names the backup tar to restore from.
- `r26.11.4` and `r26.11.3` have `member_cluster`, `contig_label`, `domain_family_tokens` and CRISPR
  arrays on every stage (`S1`, `P1` to `P6`, `H1`, `PL1`, `C5`, `V1`, plus `G1` `annotated` and `SPX1` `called` in
  `r26.11.3`, plus the nineteen stages of the `r26.11.4` wave), so lookups prune and
  print no slow-path note. Older releases lack some lookup tables: `rN.1` and `rN.2` were built before card B-27, so
  cluster and contig-name lookups read whole tables and print a `note: ... slow path` line; `rN.3` has the cluster
  lookup table but prints the note for contig names; `rM.2` has `contig_label` for stages `P3` to `P6` only
  (`partial(not S1,P1,P2)`, card W-36).
- Looking up `--positive`, `find --accession` or `seq --contig ACCESSION` reads every contig name of the release:
  0.03 to 0.05 s on `rN.3`, inside a command that takes 2.1 to 2.7 s, nearly all of it start-up (*measured*,
  `planning/measurements/2026-11-12_positive_lookup_rN3.md`, card W-15); `seq --contig` with a contig uid does not.
- Clusters have no names or products; on a release without Pfam a neighbour is only an id (no card yet).
- NR50 and NR90 ids change between releases when a cluster gains a member (PI card 0-07).
- A contig whose identical sequence appears in two genomes of different build stages belongs to the first genome
  that brought it, with that genome's gene calls (DEC-26; card C-21).
- No non-coding RNA genes are in any release yet: neighbours are protein-coding genes only (card E-07, PI card 0-08).
- No statistics for neighbour enrichment: counts are counts, not significance, and redundant genomes are not
  down-weighted (cards F-01 to F-03).
- `release verify` on `rN.1` exited 1, naming Pfam files added later for `rN.2`; `rN.1` itself is unchanged. Seen
  with the code that built it; whether current code still does it is card C-19.

## 9. Where to ask, and the operator documentation

Ask the operator who runs the builds for a pack, a release, or a current `$TREE`; a failure is worth a task card
in `planning/tasks/TASKS.md`. The operator's documents: `RUNBOOK.md` (every command, the limits, recovery and
clean-up), `AGENTS.md` section 7 (rules for the shared pod), `planning/tasks/STATUS.md` (what exists now), and the
`README.txt` that each search writes beside its results.
