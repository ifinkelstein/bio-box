"""`bio-box build-stage`: a stage and its release as a fixed list of `run-step` steps (card C-04).

    bio-box build-stage --profile P --root R --stage S --release REL [--stages S0,S1]
        --genomes genomes.json --objects objects.json [--library NAME VERSION HMM CUTOFF ...]
        [--tmp D] [--threads N] [--scan-jobs J] [--scan-cpus C] [--cluster-parts N] [--gene-call-version V]
        [--ncrna-cm Rfam.cm.gz [--ncrna-set prok-2]] [--crispr]

No workflow engine: the list `steps` returns and the run records `run-step` writes. Each step is
`runstep.run_step` running `python -m biobox.cli stage ...` or `python -m biobox.cli release ...`
with `--out` left to `$BIOBOX_STAGING` (card C-08), in this order:

    inputs, ingest, genecall (or its batches and merge, card B-48), features, [crispr-<producer>], igr, tapes,
    domains-<lib>-<ver> (one per --library),
    [crispr-<filtered producer> (one per --library named pfam)], cluster, tokens, postings, dim, manifest, catalog

`features` is the slot for feature producers other than the gene caller. Without `--ncrna-cm` it has no
command and is passed over. With `--ncrna-cm F` (card E-07) it is the ncRNA producer
(`biobox.l1.ncrna`, model set `--ncrna-set`, default `prok-2`, DEC-30), a step named `ncrna-<producer>`, and the
IGR, tape, token and posting steps are given both producers (`--producers <gene caller>,<ncRNA
producer>`), which makes a tape version of its own by design; the gene-call files are the same with or
without it. The ncRNA scan runs with `--cpus` C (`--scan-cpus`, default `DEFAULT_SCAN_CPUS`, at most
`--threads`). A domain or ncRNA scan over the CPU budget runs as several steps (below). The stage
steps are recorded under `runs/stage=<S>/`, the release steps under `runs/stage=<REL>/`.

CRISPR arrays (card E-12). With `--crispr` a step named `crispr-<producer>` follows the `features` slot: the MinCED
producer (`biobox.l1.crispr`), `--cpus` C MinCED processes at once (`--scan-cpus`, default `DEFAULT_SCAN_CPUS`, at
most `--threads`), given `--seq-stages` when it starts, as gene calling is (DEC-26). Its producer is not passed to
the IGR, tape, token and posting steps: the arrays are features and `l1_crispr` rows, not tape slots, and the tape
version is the one without `--crispr` (the C-08 check does not know the producer's name yet; module docstring of
`biobox.l1.crispr`). It reads only sequences. Its estimate, made when the build reaches it and its record does not
exist, is the bases MinCED scans — the stage's stored genome bases (`stage_bases`) plus the circular wrap-flank bases
around its circular contigs (`crispr_flank_bases`, card B-53) — at `CRISPR_CPU_S_PER_GBP`; above `SHARD_MARGIN` of the
budget the step is refused (exit 2), since it has no shards: at the fitted rate that is about 85.7 Gbp scanned
(constant below).

The CRISPR steps' own process count, and the default step beside gene calling (card B-84). A profile that sets
`crispr_cpus` gives both CRISPR steps that many MinCED processes (`crispr_cpus`, at most `--threads`) in place of
`--scan-cpus`. With it set, and when gene calling and the default CRISPR step both have no run record (or an intent
file), the step is within its budget and its processes are fewer than `--threads`, the default CRISPR step starts
when the build reaches gene calling (ingest is published: it reads only sequences), held until `--threads` fit the
allowance, as its own `bio-box run-step` process; gene calling takes the other threads (its `--workers` and its
run-step's threads, and every launch of its batches is counted against the allowance less the CRISPR step's threads
while it runs). The CRISPR step's slot after `features` waits for it and returns its code, so `igr` and every later
step (and a `features` step with a command) start after both; its run record, files and bytes are those of the step
run in its slot. A profile without `crispr_cpus` builds as before the card.

Two-repeat arrays beside Cas genes (card E-15, DEC-40). With `--crispr` and a `--library` named `pfam`, a second
CRISPR step follows the last domain scan step: `crispr-<filtered producer>` (`stage crispr --near-cas --library pfam
--library-version V`, `crispr.run_near_cas`), the producer of MinCED's calls at 2 repeats kept only beside a Cas gene of
that Pfam scan (rules in `biobox.l1.crispr`), with the same `--cpus` and `--seq-stages` as the default step, which runs
before it as above. It reads the default producer's arrays, the stage's gene calls and its Pfam scan, so it can run only
after all three. With `--crispr` and no `pfam` library only the default producer runs, and the build says so in one line
when it starts. Its estimate is the default step's times `CRISPR_NEAR_CAS_COST` (constant below), refused (exit 2) above
`SHARD_MARGIN` of the budget for the same reason.

Label files of a stage ingested before card B-27 (card C-34). Ingest writes the stage's `contig_label` table since
card B-27, so no step of this list writes it. A stage ingested before has none; `bio-box stage labels --stage S`
(`biobox.l0seq.store.write_labels`) writes it later from the stage's own `contig_occurrence`, the same files a
re-ingest would write, as one `run-step` step named `labels` (`run-step --stage S --step labels -- python -m
biobox.cli stage labels --root R --stage S`), outside this list: it refuses a stage that has label files, and a
release published before the files existed ignores them (`catalog.STAGE_ADDED_TABLES`). It holds no table in
memory (one DuckDB sort under `DUCK_MEMORY_LIMIT`) and takes seconds per stage: no estimate is made for it.

Contigs shared across stages (card C-20, DEC-26). Ingest stores a sequence once, in the first stage that sees
it, and that stage owns the contig's genes, IGRs and tape. When gene calling starts, `build-stage` adds
`--seq-stages` naming the stage and every other stage of the root (`with_seq_stages`), so a genome that holds
a contig stored by an earlier stage is still read and trained whole; gene calling skips that contig and
records the skip. Before the release's clustering (after its CPU estimate, below), `dim.owner_problem` refuses
(exit 2) a release that lists a stage without the stage that owns one of its contigs, naming that stage.

Rows measured in another stage (card B-47b, DEC-35 (2)). When a scan step's record does not exist, `_sharded` asks
`domains.sources` whether another stage on disk measured proteins with the same scan (its completed domain step with a
shard plan, the same HMM file sha256, cutoff, Z and tool versions). If one did, the scan runs in shards whatever its
size, since only a plan records what is copied: the plan step is given `--seq-stages` (the stage, then every other
stage on disk, as gene calling is), leaves out the proteins measured there and cuts its shards from the residues left;
the build then says the copied proteins and the scan's estimate from the residues it will scan; the merge copies the
measured rows, and the stage's files are a full scan's, byte for byte. With no such stage the scan runs as before.

The step list and every argument are a pure function of the command line and the profile (the `--seq-stages` of the
gene-call step and of a scan's plan step, added when they start, are the exceptions). Paths
are made absolute. The thread count is `--threads`, else the smaller of the profile's day and
night caps, which `run-step` accepts at any hour; it is given to `run-step` (`BIOBOX_THREADS`), to
gene calling (`--workers`), to the scans (`--cpus`) and to MMseqs2 (`--threads`). Scratch is
`--tmp`, else `<profile tmp>/scratch`. Each step that takes a `--tmp` gets its own directory there,
`<scratch>/<stage or release>.<step>` (card C-13): before each attempt of the step (no run record, or
an intent file) build-stage removes what an earlier attempt left in it, and once the step exits 0 it
removes the directory. A killed builder never cleans its scratch (C-10: 1.2 GB after one stopped
clustering step, *measured*). The scan shards, their rescans and the merge share `<scratch>` itself:
the shards' runs there are the merge's input (below). The release steps take the release's stages from its
`release_def`: `--stages` is passed to the builder release steps only when it is given. On first
use it defines the release (the cluster step writes the definition), and later the steps verify it.

Before any step (exit 2, nothing run): a bad name; `--stage` not among the release's stages; no
`--stages` and no `release_def`; `--stages` that disagree with the `release_def`; a source object
whose own ingest estimate exceeds the profile's `cpu_min_per_process` (one process reads each object
whole, also in batches, card B-30); and `--scan-jobs` × `--scan-cpus`, or `--threads`, above the threads `run-step` allows at
the start of the call (`runstep.choose_threads`: the profile's cap for the hour and weekday, the day
cap at night while other users compute, card C-28; the account's own other work is not subtracted
here: launches wait for it, below). The ingest estimate is skipped when ingest's run record exists. Then
clustering's estimate, when every stage of the release has a gene-call run record and the cluster step
none (below). Before each step: a `STOP` file in the root exits 75, as `run-step` does.

Clustering's budget (cards B-36, B-42; DEC-29). The release's clustering in one process is estimated from the
rows of the release's `protein_seq` files (`cluster_cpu_min`, `release_proteins`): before any step when every
stage is gene-called, else (a stage of this call is not yet) just before the cluster step's command. Above
`SHARD_MARGIN` of the budget the release clusters in parts (below), so in one process it is within the budget;
should it ever be over `cpu_min_per_process` there, it is refused (exit 2), naming DEC-29 and the way to cluster in
parts, whatever `cluster_cpu_min_max` says. DEC-25's exemption of the one-process clustering step ended with card
B-42 (clustering in parts reproduced `rN.1b` byte for byte, planning/measurements/2026-11-12_split_clustering_rN1b.md);
the one exemption left is DEC-29's, for a call that no number of parts fits (below), under the profile's
`cluster_cpu_min_max`. Every other step keeps the 300 CPU-minute rule. A `STOP` that appears while a step
runs lets the step's command finish; `run-step` then publishes nothing of it and exits 75, so the next
call runs that step again from the start (the documented rule of card C-02; its cost in C-10: S1a's
gene calling, 57.7 s and 4.98 CPU-minutes, ran twice, *measured*).

The hour (cards C-12, C-28). A build can run past the start of the day window, so the allowance is not
decided once: it is read again (`clock`, `cpu`, `runstep.allowance`) before each step that has
no run record and before each scan shard launch. The allowance of a launch of T threads is the cap less
what the account's processes outside this build use now (`runstep.CpuUse.own_other`, to the nearest
CPU: a test suite, another agent's build, a search), at least 0; the build's own processes (its cgroup,
the `pod_run.sh` unit, and its process tree) are not subtracted, since the shards in flight are counted
here. The cap is the day cap in the day window; at night when other users compute or the reading
failed; and at night for a launch whose budget (`cpu_min_per_process` / T minutes) could run into the
day window, so that work started at night under the night cap is not running above the day cap when
the window opens (card C-12's re-read alone let shards started at 07:59 run on at 56). Work is started
only while it fits: a step only while its `--threads` is at most the allowance, a shard only while the
shards in flight and it, at `--scan-cpus` each, are at most the allowance. Work already running
finishes. When the allowance has shrunk below `--scan-jobs` × `--scan-cpus`, fewer shards run at once;
below one shard's `--scan-cpus` (or a step's `--threads`), the launch is held: build-stage waits on the
shards it runs, or for `RECHECK_S` seconds when none runs, then checks again (and checks `STOP`). Since
card C-28 the default `--threads` (the smaller cap) is held too while the account's other processes
leave less than it. The allowance is said at the start and again whenever it changes, one line each
with the readings. `run-step` itself checks its threads against the cap when it starts. The output bytes
depend on none of this.

A scan in shards (cards B-24, C-11). Residues are known only after gene calling, so a scan step's
estimate is made when the build reaches it and its record does not exist. When it exceeds
`SHARD_MARGIN` of the budget (or a shard plan for it is already published), the scan runs as steps
of its own: `domains-<lib>-<ver>.plan` (`bio-box stage domains plan`, shards of at most
`shard_residues(profile, lib, ver)` residues: what fits `SHARD_MARGIN` of the budget at `SCAN_CPU_MIN_PER_M` times
the library version's `SCAN_RATE_FACTOR`, card R-29; the estimate of the scan is at the same rate),
then `domains-<lib>-<ver>.shard-<k>` for each shard (`... shard --shard K --cpus C`), then the merge
(`... merge`) under the scan step's own name, so its run record is the scan's. The plan depends on
the inputs, the budget and the margin only, never on J or C, and the merged files are those of the
scan in one process, byte for byte. The shards' scratch runs live under the scratch directory and
are removed after the merge.

Ingest in batches (card B-30). Ingest's estimate in one process (card B-52, `ingest_cpu_min`) is made when the
build reaches the step, from the stage's bytes of FASTA less the bases of the contigs its `genome_input` lists that
another stage on disk already holds (`held_bases`; ingest reads those and stores nothing of them), and is said in
one line. When it exceeds `SHARD_MARGIN` of the budget (or a pass-1 record of the stage is already published),
ingest runs as steps of its own (`ingest_steps`, `biobox.l0seq.store`): `ingest.pass1-<k>` for each pass-1 shard
(the objects by name, cut at `pass1_bytes`: what fits the margin at `INGEST_CPU_MIN`, every byte counted as
stored), `ingest.plan`, `ingest.batch-<j>` for each batch of the plan (one shard each, DEC-21), then the merge
under the step name `ingest`. Each is a one-thread `run-step`; the pass-1 and batch steps run up to J × C at once within the allowance, as scan
shards do. The files are those of ingest in one process, byte for byte; the pass-1 and plan records
(`l0seq/ingest_plan/`) are a build's own, never in a manifest. Each of these steps has its own scratch
directory (`--tmp`, cleaned as above); the pass-1 runs and the decision table they hand on live in
`<scratch>` itself (`--runs-tmp`), are made again when lost, before the plan and before the batches
(`_rescan_lost_ingest`, as below), and are removed after the merge.

Gene calling in batches (card B-48, `biobox.l1.genecall`). When the build reaches the gene-call step and its record
does not exist (or its intent file does), the step is estimated from the stage's inputs (`genecall.plan`: each
genome's contigs from `genome_input` and `contig_index`, the mode the code calls it in and each contig's topology, at
the measured rates there; a genome all of whose contigs another stage or genome owns is not called) and the estimate is
said in one line. Within `SHARD_MARGIN` of the budget the step runs in one process exactly as before (the same argv,
the same record). Above it the genomes, in genome_uid order, are cut into the fewest batches of equal estimated cost
that each fit the margin, or (card B-88) into `--scan-jobs` J batches when that is more and each still fits, never
below 5 CPU-minutes a batch on average (`genecall_fill`; never by C or the hour), the plan is written into its work directory under the scratch
directory (`<scratch>/genecall/<stage>.<root key>/<plan key>/`). Card B-50: every piece is then a run-step of the
stage with its run record in `runs/stage=<S>/`, as ingest's batches are. First `genecall.plan` (`bio-box stage genecall
plan --plan P`) publishes that plan file as the record `l1/genecall_plan/stage=<S>/plan.json` (after checking it against
`genome_input`); a call that finds it published resumes it and never plans again. Then each batch is the step
`genecall.batch-<j>`, its own `bio-box run-step` process (`_batch_process`, `--scan-cpus` workers): it writes its rows
only into that work directory (a temporary directory renamed into place) and stages one small record,
`l1/genecall_plan/stage=<S>/batch-<j>.json` (its counts and genome digest, `genecall.batch_record`), which run-step
publishes; up to `--scan-jobs` at once within the allowance, `STOP` before each launch, a failed batch stops the
launches; a batch with a run record is passed over, one whose output alone is in scratch publishes it without calling
again, and what a killed one left is removed first. The rows stay in scratch; the records are a build's own, never in a
manifest (`genecall_plan`, as `ingest_plan`). Before the merge, a recorded batch whose output is lost from scratch is
made again outside run-step (`_redo_lost_batches`, `--check-record`) and must reproduce its published record. Then the
merge (`... merge`) is the run-step named `genecall`: its files, ledger and printed result are those of the one-process
call, byte for byte, so its record reads as the step's for every later step and for `release_proteins`. The work
directory is removed once it is published. Refused (exit 2) before any batch: a genome alone over the margin (a genome
is never split: single mode trains on all its contigs) or a merge over it.

Clustering in parts (card B-41, `biobox.l2.cluster`). When the release's clustering in one process is
estimated over `SHARD_MARGIN` of the budget (`cluster_cpu_min`), or `--cluster-parts N` forces it, or a
plan of it is already published, the cluster step runs as steps of its own (`_cluster_in_parts`):
`cluster.plan` (the FASTA and `createdb`), then one step per module call of the fixed list
(`l2cluster.calls()`), a per-query call as `<call>.cut` and, when cut into more than one part,
`<call>.part-<p>` for each part (run with C threads each within the allowance, as scan shards: up to J at
once when `--scan-jobs` gives J, else as many as the allowance admits at each launch, card A-42, so a build
started by day fills the night's cap) and the join under the call's own name; then `cluster` (`release
cluster finish`: the tables) under the cluster step's own name, so its run record is the clustering's. Parts are cut at
`SHARD_MARGIN` of the budget from the call's measured share (or into N), never from J, C or the hour;
the files are those of clustering in one process, byte for byte; the records (`l2/cluster_plan/`) are
a build's own, never in a manifest. The MMseqs2 databases live in `<scratch>/biobox-cluster/`; a join's
parts are removed once it is published, the work directory once the tables are. A call that finds the
plan published first makes again every published step whose outputs are not in scratch, in order
(`_redo_lost_cluster`, `bio-box release cluster redo`), each of which must reproduce its record.

The threads of clustering in parts (card B-91). Parts run several at once: a call's `<call>.part-<p>` at C threads
each, and a level's finish in buckets (card B-78b: its tsv and aln steps and its phase parts) at one thread each, as
before. Every other step runs alone: each module call run whole or as the join of its parts (the linclust steps,
`rescorediagonal`, `align`, `clust`, `createsubdb`, `filterdb`, `mergeclusters`, `cluster.rep90`, `cluster.merge`,
the member alignments), a call run as one process under DEC-29, each per-query call's `<call>.cut` (the shared
index's `createindex`), each level's finish (`cluster.finish.<level>`, whole or the gather of its buckets) and the final
`cluster`. Without the profile's `cluster_serial_threads` (the pod's profile) such a step gets `--threads`, as before
the card. With it, a step not yet published gets `cluster_serial_threads` threads (`kmermatcher` at most
`KMERMATCHER_THREAD_KNEE`, where its estimate is flat), at most the allowance read as it starts, never fewer than
`--threads` (`cluster_serial_threads`); the count is its `--threads` (MMseqs2's) and its run-step's, so its run record
says it. The plan step, a redo of a lost step and a release clustered in one process keep `--threads`, and so does
every `prefilter` call, run whole (DEC-29's one process included) or as the join of its parts (card B-91b, DEC-115:
its peak memory rises with threads); its `.cut` does not. Nothing of
this is on build-stage's command line, every estimate and cut is made without it, and MMseqs2 runs with explicit
`--threads` and `--shuffle 0`: the files and the `cluster_plan` records are the same at any count (tested).

The two levels' finishes (card B-96, DEC-117). After the last call (the member alignments) each level is finished:
`cluster.finish.nr90`, then `cluster.finish.nr50` (DEC-77 (4): NR90's intermediates are freed before NR50's finish,
for the pod's scratch cap), each whole or in its card B-78b steps. With the profile's `cluster_finish_concurrent`
(OCI's) both levels' sequences run at the same time, each in its own order in a thread of its own, every step at the
threads it has without the key (a level's last step reads the allowance less the other level's steps in flight); a
step of one level starts only when its threads fit the allowance beside the other level's in flight, else it is held
(`_Flight`), and a step a level runs whole is its own `bio-box run-step` process, as the parts are. Each level prunes
only its own intermediates; the inputs both read (`db`, `db_h`, `prot.parquet`) go with the work directory, after
`cluster`. A failed step, an exception or `STOP` in one level stops the other's launches; a resume runs the steps
without a record and first makes again whatever is lost, whatever either level's state. The files and records are
those of the sequential order (tested). Both bucket counts are read before either level starts, so a refusal leaves
neither half done. Without the key (the pod's profile) the order is DEC-77 (4)'s, as before the card.

Postings in parts (card B-79a, `biobox.l3.postings`). When the postings step has no run record and its one-process
estimate over the release's tape slots (`postings.cpu_min`) is above `postings.PART_TARGET_CPU_MIN`, or `Build`'s
`postings_parts` forces it, or its plan is already published, the step runs as steps of its own (`postings_steps`,
each `python -m biobox.l3.postings ...`): `postings.plan`, then `postings.explode-<k>` per contig range and
`postings.family-<r>` per protein range, then `postings.sort-<q>` per bucket group, each single-threaded and run up
to J × C at once within the allowance, as ingest's batches are, then the merge under the step name `postings`, so its
run record is the step's. The files are those of postings in one process, byte for byte; the records
(`l3/postings_plan/`) are a build's own, never in a manifest. A published part whose runs are lost from scratch is
made again to its record before a later phase needs it (`_redo_lost_postings`).

Tokens in parts (card B-79b, `biobox.l3.tokens`), as postings: when the tokens step has no run record and its
one-process estimate over the release's tape slots (`tokens.cpu_min`) is above `tokens.PART_TARGET_CPU_MIN`, or
`Build`'s `tokens_parts` forces it, or its plan is already published, the step runs as steps of its own
(`tokens_steps`, each `python -m biobox.l3.tokens ...`): `tokens.plan`, then `tokens.route-<g>`, `tokens.join-<r>`,
`tokens.number-<q>`, then `tokens.slot-<r>` beside `tokens.dict-<d>`, then `tokens.write-<w>`, each single-threaded
and run up to J × C at once within the allowance, then the merge under the step name `tokens`. The files are those of
tokens in one process, byte for byte; the records (`l3/tokens_plan/`) are a build's own, never in a manifest. A
published part whose runs are lost from scratch is made again to its record before a later phase needs it
(`_redo_lost_tokens`).

An earlier release's clustering (card B-49, DEC-45 (2); `biobox.l2.cluster` "Reuse"). Before the cluster step,
when it has no run record and the release has no cluster plan record or table of its own, build-stage compares the
plan this build's clustering would write (`cluster_cut`, the stages' `protein_seq` files by path and size, then their
protein uids) with the plan of every earlier release of the root that finished its clustering in parts; when one is
equal but for the release's name, the cluster step is `release cluster reuse --from <it>` (`reuse_step`, the first
such release by name): no clustering call, the tables copied, its records rewritten for the release, under the step
name `cluster`. Otherwise, and always with `--no-reuse`, the release is clustered as below.

One process for a call that cannot be split (card B-45, DEC-29). A prefilter whose parts each rebuild the
target's k-mer table (no shared index with `--diag-score 0`, card B-44) cannot be cut once that table alone
fills the part budget. With the profile's `cluster_cpu_min_max`, which the plan step is given as
`--one-process-cpu-min-max` and records in its cut, such a call's cut makes it one part, the workflow's own
call, and refuses it when its estimate (work plus table) is over that cap; without the key the cut refuses it.
Before the call's step is launched its estimate is checked against the profile again (`one_process_refusal`,
exit 2 above the cap or without the key), and the step runs with `budget_reason` `exempt: DEC-29`. The
release-level check above still comes first: in one process the release's estimate against the budget; in parts
(cards B-45, B-42), with or without the key, each call the published cuts run as one process, as before its launch
(`one_process_refusal`), and never the release's estimate in one process, so a release over the budget whose calls
all split under it is not refused. A call cut later is checked by its cut and again before its launch.

Lost scratch (card C-12). A reboot clears `/tmp`; a shard's run record then still exists while its
run in scratch is gone, so `run-step` would never scan it again and the merge would refuse. Before
the merge, every shard's run is checked against its published record (`domains.run_problem`: missing,
another sha256, or a record without one), and exactly those shards are scanned again into scratch
(`python -m biobox.l1.domains rescan`, each its own process under the cap and nice of a run-step,
run like the shards: up to J at once within the allowance, `STOP` before each launch). The records
stay as published: a rescan must reproduce its record's sha256, and one that does not stops the
build before the merge with an error naming the shard.

The ncRNA scan in shards (card E-07). Its estimate is the stage's genome bases (the `contig_len` of the
default variants in the stage's `contig_index`, listed in ingest's run record) at the set's `ncrna_rate`
(`NCRNA_CPU_H_PER_10GBP`, prok-1's, times the set's `NCRNA_SET_COST`, card E-09);
over `SHARD_MARGIN` of the budget (or with its plan published) it runs as `ncrna-<p>.plan` (`bio-box stage
ncrna plan`, shards of at most `ncrna_shard_bases(profile, set)` genome bases), `ncrna-<p>.shard-<k>` and the merge
under the step's own name, exactly as a domain scan does, with the same pool, hours, STOP and lost-scratch
rescans (`python -m biobox.l1.ncrna rescan`). The pool has one more term, memory: each `cmsearch` holds up to
`ncrna_job_bytes(C)`, so at most `cap // ncrna_job_bytes(C)` shards run at once under the memory cap this
process runs in (the `pod_run.sh` unit's, `runstep.detect_cap`); a cap below one shard is refused (exit 2)
before the scan starts. The shards and the one-process step are given `--seq-stages` (every stage on disk) when
they start, as gene calling is, so a contig another stage owns is skipped and recorded (DEC-26).

Up to J shards run at once (`--scan-jobs`, default: the allowance at the start // C; fewer while
the allowance of the hour is smaller, above), each its own `bio-box
run-step` process (`python -m biobox.cli run-step --threads C -- ...`, `--scan-cpus`, default
`DEFAULT_SCAN_CPUS` or the allowance if smaller), started in this process's group, so a Ctrl-C or the
unit's stop reaches it and run-step forwards it to its step. Each launch is a thread that waits on
its process; build-stage waits on those threads and never polls. In shard order: a shard whose run
record exists (and no intent file) is passed over; before each launch a `STOP` file stops launches;
a shard that exits non-zero stops launches. Shards already running finish and publish either way,
then the call returns the failed shard's code (of the lowest shard when several fail), else 75 for
`STOP`. The next call runs only the shards without a run record, then the merge.

Concurrent run-steps into one root are safe because each has its own step name, so its own staging
directory, `.incoming/<stage>.<step>/`, intent file and run record; the shard records are distinct
files of a `small_ok` artifact (the size check does not group them) and the shards write no ledger.
The one directory they share, `<root>/.incoming`, `run-step` itself creates and removes safely beside
other steps (card C-12, `runstep._remove_leftovers`); build-stage keeps nothing there.

The first step that does not exit 0 ends the build with its exit code. `run-step` gives every step
kill-and-resume (cards C-02, C-03), so the next call skips each step whose run record and outputs
exist and resumes at the step that stopped. A second call after a complete build starts no
command. `build-stage` runs inside the memory-capped unit that `scripts/pod_run.sh` opens on the
host, and every step's `run-step` inherits that cap. It never calls `pod_run.sh` and never polls a
unit.
"""

from __future__ import annotations

import contextlib
import dataclasses
import fcntl
import gzip
import hashlib
import json
import math
import os
import queue
import shutil
import subprocess
import sys
import tempfile
import threading
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import duckdb
import pyarrow.compute as pc
import pyarrow.parquet as pq
import yaml

from biobox import catalog, dim, ids, io, runstep
from biobox.l0seq import store
from biobox.l1 import crispr, domains, genecall, ncrna
from biobox.l1.genecall import GENE_CALL_VERSION
from biobox.l2 import cluster as l2cluster
from biobox.l3 import postings, tokens
from biobox.profile import Profile
from biobox.registry.schemas import table

# Ingest (card B-52, DEC-47 (2)): INGEST_CPU_MIN per INGEST_BP bytes of decompressed FASTA that the stage does not
# find already held, plus INGEST_FIXED_CPU_MIN (`ingest_cpu_min`). The bytes held are the bases of the contigs the
# stage's `genome_input` lists that another stage's `contig_index` on disk holds as a default variant
# (`held_bases`): ingest reads them, hashes them and stores nothing of them (DEC-26). Both are known before the step
# starts. The cost follows what is stored more than what is read: after hashing, 0.84 CPU-minutes per Gbp read plus
# 3.41 per Gbp stored hold all nine records within 6.2% (derived, same note), but what is stored is known only then.
# Fitted on the ingest run records of the nine stages of the data root (*measured*, wilkcomp02, 2026-11-10 to 16,
# runs/stage=<S>/ingest.json, read with what each stage read and the root held before it on 2026-11-16,
# planning/measurements/2026-11-16_ingest_estimate.md): CPU-minutes less 0.07 per Gbyte not held, 3.52 (S1), 4.41
# (P1), 3.94 to 4.35 (P2 to P6), 4.16 (H1), 4.25 (PL1). The rate is the least-squares fit of the relative error over
# the nine, 4.110 (derived there): every record within 20% of its estimate, eight within 10% (from P1 7.2% over to
# S1 14.2% under, whose FASTA repeats 6,818 of its 34,076 records, read but not stored, which only hashing finds).
# Before card B-52 the rate was 42.9 CPU-minutes per 9,596,180,328 bytes of any FASTA read (the import ladder's P2,
# measured 2026-11-10), which put PL1 20.005% under its estimate (DEC-47) and S1 21.1% under (derived).
# A caller that knows nothing of the root (`_refusal`'s one object, a batch's bases read, a pass-1 shard) counts every
# byte as stored: a pass-1 shard stores nothing (its estimate errs high) and a batch at most what it reads (its
# estimate is at most the fit's error under its cost: 7.2%, so a batch estimated at the margin stays in the budget).
# Card B-61: a pass-1 shard is priced at the stage's average cost per byte with the two terms below, still as though
# every byte not under the least length were stored.
INGEST_CPU_MIN = 4.11
INGEST_BP = 1_000_000_000
# Card B-61 (planning/measurements/2026-11-21_ingest_terms.md): two more terms, each 0 for a stage of plain FASTA
# without a least contig length, so the estimate of every stage built so far but C5 is the same to the byte.
# Both were fitted together, the stored rate and the start-up cost held at card B-52's, by least squares of the
# relative error over 14 arms (12 degrees of freedom left): card B-58's C5 arms (gz, plain, few, view, held A and B,
# scale) and `spx5000`, card B-61's five SPX1 groups with --min-contig-len 5000 and its sample of G1 (each a
# `build-stage --depth stored` in a scratch root, the mean of three or more interleaved runs, wilkcomp02, 2026-11-21,
# scripts/stress/b58_ingest_arms.py). Every arm of the fit is within 5.9% of its estimate when left out of the fit
# (*derived*, same note).
# INGEST_BELOW_CPU_MIN: per INGEST_BP bytes of FASTA in records under `--min-contig-len` (card C-38d), which ingest
# reads twice (both passes), hashes once and drops, and which are not counted as stored. Fitted 0.131; 0.113 to
# 0.138 with one arm left out; the top, rounded up, since an estimate too low stops a build.
INGEST_BELOW_CPU_MIN = 0.14
# INGEST_GZ_CPU_MIN: more per INGEST_BP bytes of FASTA read out of `.gz` objects (zlib, in both reading passes of
# `store.ingest`). Fitted 0.258; 0.252 to 0.259 with one arm left out; C5's own gz-against-plain arms give 0.261
# unpaired and 0.164 paired by run (*derived*); at 0.164 the arm in which every contig is held (held B, which reads
# and decompresses everything and stores nothing) is 1.33 times its estimate, at 0.26 1.00. Not fitted on C5.
INGEST_GZ_CPU_MIN = 0.26
# Measured, wilkcomp02, 2026-11-10 (card C-10, planning/measurements/2026-11-10_build_stage_pod.md): the
# fixed start-up cost of a step, 0.07 CPU-minutes for stage S1a's `inputs` step, which does almost no
# work. Added to every ingest estimate (card C-13). Without it the estimate of S1a's ingest (63,357,113
# bytes) was 0.28 CPU-minutes against 0.36 measured; with it 0.35 (derived), and P1's (1,029,384,352
# bytes) 4.67 against 4.44 measured (derived; both at the rate before card B-52). Card B-52 fitted the rate above
# to the records less this cost.
INGEST_FIXED_CPU_MIN = 0.07
# Measured, wilkcomp02, 2026-11-10: the Pfam scan of stage P1 in the first build with build-stage (card
# C-10, same file: the stage's 918,765 proteins, 294,516,869 residues, in 19 shard processes) took
# 2,343.74 CPU-minutes, 7.96 per million residues (derived: 2,343.74 / 294.52). The import ladder's scan
# of the 918,525 proteins new in P1 had measured 7.30 (2,149.9 CPU-minutes, planning/measurements/
# 2026-11-10_import_ladder/README.md); the larger rate is used (card C-13). Applied to every library. It is
# an estimate for libraries other than Pfam.
SCAN_CPU_MIN_PER_M = 7.96
# A library version's scan cost per residue against the rate above, which is Pfam 38.2's (card R-29, DEC-108, DEC-109).
# Pfam 39.0: 1.574, measured (card R-28, wilkcomp02, 2026-12-08, `r28_scan.py`, planning/measurements/
# 2026-12-08_r28_pfam_39.md §5): the CPU time that grows with the residues (a full scan less a one-protein scan, both
# libraries interleaved, three repetitions) of the micro-S0 fixture's 854 proteins, 244.71 CPU-s with 39.0 against
# 155.47 with 38.2 (derived: 244.71 / 155.47 = 1.574; per repetition 1.594, 1.526, 1.605). So 39.0 scans at 12.53
# CPU-minutes per million residues (derived: 7.96 x 1.574), shards are cut to that rate and a 39.0 scan is estimated
# at it. A library version not listed scans at the rate above (factor 1), as before this card.
SCAN_RATE_FACTOR: dict[tuple[str, str], float] = {("pfam", "38.2"): 1.0, ("pfam", "39.0"): 1.574}
# Clustering (cards B-36, B-42). Measured, wilkcomp02, 2026-11-10, the clustering run records of the 10 Gbp
# rebuild, 16 threads each (branch build/r10, planning/measurements/2026-11-10_rebuild_10gbp.md, "Per-step numbers,
# phase 1"): `rN.1b` 284.10 CPU-minutes for 2,053,075 proteins and `rN.1` 2,195.91 for 10,620,684. The estimate is
# the power law through those two points (derived):
#     cpu_min(n) = 284.10 × (n / 2,053,075) ** b,   b = ln(2,195.91 / 284.10) / ln(10,620,684 / 2,053,075) = 1.244
# It is exact at both. The third measured point, `rN.1a` (84.75 CPU-minutes for 1,134,550 proteins, phages only, whose
# proteins are shorter), it overestimates by about 60% (derived: 135.8 against 84.75): the safe side for a refusal.
# Above 10.6 M proteins it is extrapolated: no clustering that large has been measured. n is the rows of the release's
# `protein_seq` files, which counts a protein shared by two stages twice (10,634,028 rows for 10,620,684 proteins in
# `rN.1`, measured), so it errs high as well.
CLUSTER_CPU_MIN_LO, CLUSTER_PROTEINS_LO = 284.10, 2_053_075
CLUSTER_CPU_MIN_HI, CLUSTER_PROTEINS_HI = 2195.91, 10_620_684
CLUSTER_EXPONENT = math.log(CLUSTER_CPU_MIN_HI / CLUSTER_CPU_MIN_LO) / math.log(CLUSTER_PROTEINS_HI / CLUSTER_PROTEINS_LO)
# This is the release's estimate for whether clustering runs in parts and for the check of clustering in one process
# (`cluster_refusal`; no exemption there since card B-42). The parts' own cut uses
# the per-call model of `biobox.l2.cluster.call_cpu_min` (card C-22), fitted on the per-call records of the clustering of
# `rN.3` (10.6 M proteins) and `rC.1b` (2.05 M); `tests/r1/test_cluster_call_estimates.py` asserts that the two agree within 20% at both
# measured sizes (the calls and the one-process rest sum to -1.0% and -3.1% of this estimate at 10.6 M and 2.05 M
# proteins, derived). Above 10.6 M both are extrapolations; at 50 M the per-call work (15,772 CPU-minutes, derived)
# is 4.6% above this estimate (15,079).
# The reason the run record of a clustering call run as one process because no number of parts fits it gives (card
# B-45, DEC-29: `biobox.l2.cluster._one_process_doc`). Since card B-42 it is clustering's only reason: the one-process
# clustering step no longer gets DEC-25's `exempt: DEC-25`.
DEC29_EXEMPT = "exempt: DEC-29"
DEC77_EXEMPT = "exempt: DEC-77"
# Scan shards are planned to fill 80% of the CPU-minute budget, not all of it (card C-11): the rate above
# is Pfam's on wilkcomp02, so a shard sized to the whole budget passes it whenever a library is slower
# than Pfam or the host is loaded, and a process over the budget breaks AGENTS §7.2. The margin covers a
# scan up to 25% slower per residue than the rate above (derived: 1 / 0.8 = 1.25; 9.95 CPU-minutes per
# million residues, derived: 7.96 × 1.25) before a shard passes the budget. The same margin decides
# whether a scan is sharded at all.
SHARD_MARGIN = 0.8
# Threads per scan shard when --scan-cpus is not given (or the allowance, if smaller). A default, not a
# measured optimum: the allowance is filled by running more shards at once, not by more threads each.
DEFAULT_SCAN_CPUS = 4
# Seconds between checks of the allowance while a launch is held for it and nothing runs to wait on (card C-12). The
# allowance changes at the edges of the day window and with the load average, so a minute's delay is small beside a
# step or a shard. Not measured; never below a second (no tighter polling).
RECHECK_S = 60.0
# The ncRNA scan (cards E-07, E-08, DEC-28): 304.0 CPU-hours per 10 Gbp, the slower of the two shards of card E-07's
# pod check (*derived* there: shard 1's CPU-seconds / its bases × 1e10 / 3,600, from run records *measured* on
# wilkcomp02, 2026-11-11, planning/measurements/2026-11-11_ncrna_producer.md; shard 0 ran at 206.6, both together at
# 254.5; the design note's per-model derivation gave 247.4). Per-base cost follows the genomes' intergenic records, so
# the slower measured rate is used (card E-08): a shard cut at SHARD_MARGIN of the budget at this rate uses 240 of
# 300 CPU-minutes when it runs at the slower rate, where at 247.4 it would have used 295 (derived: 240 × 304.0 /
# 247.4). Shard size: 131,578,947 genome bases at 300 CPU-minutes (derived: 0.8 × 300 × 1e10 / (304.0 × 60)).
NCRNA_CPU_H_PER_10GBP = 304.0
# The planning rate is that of the set the build scans (card E-09, DEC-30): rate(set) = NCRNA_CPU_H_PER_10GBP x
# NCRNA_SET_COST[set], each frozen set's cost per base relative to prok-1's, whose rate above was measured. prok-2:
# 299.7 against 254.5 CPU-hours per 10 Gbp (*derived* in planning/measurements/2026-11-12_rfam_sample.md item 6, from
# the per-model CPU lines of measurement 0-09c scaled to prok-1's measured 254.5), so 1.178 and 358.0 CPU-hours per
# 10 Gbp (derived: 304.0 x 299.7 / 254.5); a prok-2 shard is 111,734,541 genome bases at 300 CPU-minutes (derived: 0.8
# x 300 x 1e10 / (358.0 x 60)), where a shard cut at prok-1's rate would use 283 CPU-minutes (derived: 240 x 1.178).
# A set file that is no frozen set has no derived cost: it is planned at the dearest frozen set's rate.
NCRNA_SET_COST = {"prok-1": 1.0, "prok-2": 299.7 / 254.5}
# Peak RSS of one `cmsearch --cpu 2` on intergenic records, 6.4 GiB at most (*measured*, wilkcomp02, 2026-11-11,
# measurement 0-09c, full library; 4.8 GiB on whole genomes). A shard of C threads is counted at 6.4 GiB per two
# threads (derived; an over-estimate, since card E-01 measured 12.3 GiB at --cpu 8 on whole genomes, not 25.6).
NCRNA_JOB_GIB, NCRNA_JOB_THREADS = 6.4, 2
# The CRISPR step (cards E-12, B-53): 168.1 CPU-seconds per Gbp of bases MinCED scans (`stage_bases` +
# `crispr_flank_bases`: each circular contig of length n stored by the stage is written with `2 * min(CIRC_FLANK, n)`
# wrap-flank bases in `crispr._Scan.contig`). Fitted on the default CRISPR run records of the nine stages of the data
# root (*measured*, wilkcomp02, 2026-11-15 to 16, `runs/stage=<S>/crispr-minced-0.4.2-w8-nr3-r23x47-s26x50.json`, read
# on 2026-11-17 in `planning/measurements/2026-11-17_crispr_genecall_estimates.md`): stages S1, P1 to P6 and H1 store no
# circular contigs, while PL1 stores 61,647 contigs (5,924,552,875 bp), 56,548 of them circular (5,453,091,032 bp),
# adding 6,205,263,778 wrap-flank bases (12,129,816,653 scanned bp). CPU-seconds per Gbp scanned: 183.4 (S1), 182.1
# (P1), 165.6 (P2), 176.1 (P3), 165.9 (P4), 165.6 (P5), 168.3 (P6), 162.4 (H1), 153.0 (PL1, where `store.get`
# decompresses the 5.92 Gbp once and `extended` copies the 6.21 Gbp flanks in memory; *derived*). Least-squares fit of
# the relative error over the nine records: 168.14, rounded to 168.1 (*derived*, `b53_fit.py`): all nine within 10%
# (PL1 9.0% under to S1 9.1% over). Before card B-53 the rate was 182.0 per stored Gbp (stage P1's scratch run,
# *measured* 2026-11-13), which put PL1 72.2% over (30.938 against 17.971 CPU-minutes, *derived*). The step has no
# shards: it is refused above SHARD_MARGIN of the 300 CPU-minute budget, 85.7 Gbp scanned (*derived*:
# 0.8 * 300 * 60 / 168.1 = 85.66).
CRISPR_CPU_S_PER_GBP = 168.1
# The filtered CRISPR step (cards E-15, B-53): its cost over the default step's at `CRISPR_CPU_S_PER_GBP`. Least-squares
# fit of the relative error over the nine built stages' filtered run records (*measured*, wilkcomp02, 2026-11-15 to 16,
# `runs/stage=<S>/crispr-minced-0.4.2-w8-nr2-r23x47-s26x50-cas1kb-caspfam1-pfam-38.2.json`, same note): 1.152, rounded
# to 1.15 (*derived*; stage ratios filtered / default: S1 1.08, P1 1.10, P2 1.20, P3 1.14, P4 1.18, P5 1.18, P6 1.17,
# H1 1.19, PL1 1.15). All nine filtered records are within 10% of `crispr_cpu_min(bases, flank, near_cas=True)` (PL1
# 9.1% under to P2 3.1% over; refused above 74.5 Gbp scanned, *derived*: 0.8 * 300 * 60 / (168.1 * 1.15) = 74.49).
CRISPR_NEAR_CAS_COST = 1.15
# Per-stored-contig CRISPR cost (card B-66, `planning/measurements/2026-11-22_b66_seqstore_and_crispr_contigs.md`):
# 0.50 CPU-seconds per 1,000 stored contigs (8.333 CPU-min per million contigs) added after O(1)-stage `SeqStore.get`
# (which cut 12-stage `SeqStore.get` from 1.488 to 0.563 ms/contig, *measured*, wilkcomp02, 2026-11-22). Fitted on
# post-fix end-to-end `crispr.run` and `crispr.run_near_cas` (`cpus=4`, `b66_crispr_contig_arms.py`, wilkcomp02,
# 2026-11-22): G1 1-in-20 (61,361 contigs, 510.04 Mbp, 12 stages: 121.072 s default -> 0.576 s/k-contigs residual;
# 128.034 s near-Cas -> 0.480 s/k-contigs residual) and SPX1 1-in-40 (49,153 contigs, 730.72 Mbp, 13 stages: 138.896 s
# -> 0.327 s/k-contigs residual). Not multiplied by `CRISPR_NEAR_CAS_COST` because per-contig sequence/FASTA I/O is
# identical in both producers (confirmed by G1 near-Cas -1.0% vs -4.4% and V1 near-Cas -8.6% vs -9.4%). Keeps all 10
# non-C5 complete stages (`S1..V1`, 20 records) within 10.3%, G1 within 4.0%, and SPX1 within 5.8%.
CRISPR_CPU_S_PER_K_CONTIGS = 0.50
CUTOFFS = ("gathering", "trusted", "noise", "none")
DEPTHS = ("stored", "called", "annotated")  # card C-38a (DEC-54): stage depth chosen at build
_READ = 1 << 20  # bytes per read when decompressing an input to count it

Hook = Callable[[str], None]
Runner = Callable[..., int]  # runstep.run_step's signature


@dataclass(frozen=True)
class Library:
    """One domain library to scan: its name and version (the `library=<name>-<version>` partition),
    its HMM file and the bit-score cutoff to apply."""
    name: str
    version: str
    hmm: Path
    cutoff: str


@dataclass(frozen=True)
class Build:
    """The command line of one `build-stage` call."""
    root: Path
    stage: str
    genomes: Path
    objects: Path
    release: str | None = None  # None: build the stage only, cut no release (card C-38a)
    stages: tuple[str, ...] | None = None  # None: the release's release_def names them
    libraries: tuple[Library, ...] = ()
    tmp: Path | None = None  # None: <profile tmp>/scratch
    threads: int | None = None  # None: min(max_threads_day, max_threads_night)
    gene_call_version: str = GENE_CALL_VERSION
    scan_jobs: int | None = None  # J, scan shards at once; None: the allowance // C (`scan_slots`)
    scan_cpus: int | None = None  # C, threads per scan shard; None: DEFAULT_SCAN_CPUS, or the allowance if smaller
    shard_bases: int | None = None  # ingest's batch size (`--shard-bases`); None: the store's default (card B-30)
    cluster_parts: int | None = None  # clustering in parts, every per-query call in this many (card B-41); None: auto
    ncrna_cm: Path | None = None  # the Rfam library of the ncRNA producer in the `features` slot (card E-07); None: none
    ncrna_set: str = ncrna.DEFAULT_SET  # its model set: a frozen set's name or a set file
    crispr: bool = False  # the CRISPR array producer as a step after the features slot (card E-12)
    reuse: bool = True  # card B-49: the cluster step takes an earlier release's clustering of the same proteins
    depth: str | None = None  # stored, called or annotated (card C-38a, DEC-54); None: annotated with --library, else called
    min_contig_len: int | None = None  # card C-38d (DEC-54): least contig length at ingest; None: keep all records
    genecall_mode: str = genecall.DEFAULT_GENECALL_MODE  # card B-67 (DEC-71): default (policy p2) or gv-meta
    cluster_method: str = l2cluster.DEFAULT_CLUSTERING_MODE  # card B-71 (DEC-77): cascade, hybrid-a, hybrid-b1, linclust
    postings_parts: int | None = None  # card B-79a: postings in this many parts; None: by the estimate
    tokens_parts: int | None = None  # card B-79b: tokens in this many parts; None: by the estimate
    # card B-97 (DEC-116 (2)): the clustering plan records it, and NR50 step 0, run as one process (DEC-29), takes the
    # fixed target split its cut sets from its target residues; clustering in parts only (`release cluster plan`)
    nr50_prefilter_split: bool = False


@dataclass(frozen=True)
class Step:
    run_stage: str  # run-step's --stage: the stage, or the release for a release step
    name: str  # run-step's --step
    argv: tuple[str, ...] | None  # the bio-box arguments; None for an empty slot
    # "ingest", "scan", "ncrna", "crispr", "crispr-cas" or "cluster": the CPU-minute estimate before it
    check: str | None = None
    module: str = "biobox.cli"  # what `python -m` runs: the bio-box CLI, or biobox.l1.domains for a rescan
    scratch: str | None = None  # the step's own scratch directory (its --tmp, card C-13), or None


def threads_of(prof: Profile, b: Build) -> int:
    return b.threads if b.threads is not None else min(prof.max_threads_day, prof.max_threads_night)


def cluster_serial_want(prof: Profile, name: str) -> int | None:
    """The threads clustering step `name`, run alone, asks for (card B-91): the profile's `cluster_serial_threads`,
    `kmermatcher` at most `KMERMATCHER_THREAD_KNEE` (its estimate is flat up to there); None without the key, and
    None for a `prefilter` call, run whole (DEC-29's one process included) or as its join (card B-91b: its memory
    rises with threads, so it keeps `--threads`; its `.cut` keeps the key)."""
    want = prof.cluster_serial_threads
    if want is None or name.endswith(".prefilter"):
        return None
    return min(want, l2cluster.KMERMATCHER_THREAD_KNEE) if name.endswith(".kmermatcher") else want


def cluster_serial_threads(prof: Profile, b: Build, name: str, allowance: int) -> int:
    """The threads of clustering step `name` that runs alone, given the allowance now (card B-91): `--threads`
    without the profile's `cluster_serial_threads`; with it, what the step asks for (`cluster_serial_want`) up to the
    allowance, never below `--threads` (below it the step is held at `--threads`, as before the card)."""
    n = threads_of(prof, b)
    want = cluster_serial_want(prof, name)
    return n if want is None else max(n, min(want, allowance))


def scan_allowance(prof: Profile, now: datetime, use: runstep.CpuUse) -> int:
    """The cap `run-step` holds one process to at local time `now` with this CPU reading (`runstep.choose_threads`:
    the hour's cap, the day cap at night while other users compute): what `--scan-jobs` × `--scan-cpus` and
    `--threads` are checked against when the build starts. Each launch then gets less while the account's other
    processes use CPU (`runstep.allowance`, card C-28)."""
    return runstep.choose_threads(prof, now, use)


def scan_slots(b: Build, allowance: int) -> tuple[int, int]:
    """(J, C): scan shards at once and threads per shard. C is `--scan-cpus`, else `DEFAULT_SCAN_CPUS` or
    the allowance if smaller; J is `--scan-jobs`, else allowance // C, so one call uses the allowance and
    no more. Not checked here (`_refusal` does)."""
    cpus = b.scan_cpus if b.scan_cpus is not None else min(DEFAULT_SCAN_CPUS, allowance)
    jobs = b.scan_jobs if b.scan_jobs is not None else (allowance // cpus if cpus > 0 else 0)
    return jobs, cpus


def scratch_of(prof: Profile, b: Build) -> Path:
    return (Path(b.tmp) if b.tmp is not None else Path(prof.tmp) / "scratch").resolve()


def scan_name(lib: Library) -> str:
    return f"domains-{lib.name}-{lib.version}"


def ncrna_set_arg(b: Build) -> str:
    """`--ncrna-set` as the steps pass it: a set file given by path, made absolute; else the frozen set's name."""
    p = Path(b.ncrna_set)
    return str(p.resolve()) if p.is_file() else b.ncrna_set


def ncrna_name(b: Build) -> str:
    """The ncRNA step's name, `ncrna-<producer>`: a new producer (library, set or region rule) is a new step."""
    return f"ncrna-{ncrna.producer(Path(b.ncrna_cm), ncrna_set_arg(b))}"


def ncrna_cpus(prof: Profile, b: Build) -> int:
    """cmsearch threads of the ncRNA scan: `--scan-cpus`, else `DEFAULT_SCAN_CPUS`, at most `--threads`."""
    return min(threads_of(prof, b), b.scan_cpus if b.scan_cpus is not None else DEFAULT_SCAN_CPUS)


def crispr_name() -> str:
    """The CRISPR step's name, `crispr-<producer>`: a new MinCED version or parameter set is a new step."""
    return f"crispr-{crispr.producer()}"


def crispr_near_name(lib: Library) -> str:
    """The filtered CRISPR step's name, `crispr-<filtered producer>` (card E-15): its Pfam library's version is in it."""
    return f"crispr-{crispr.near_cas_producer(lib.version)}"


def cas_libraries(b: Build) -> tuple[Library, ...]:
    """The `--library` entries the filtered CRISPR producer reads: those named `crispr.CAS_LIBRARY` (pfam)."""
    return tuple(lib for lib in b.libraries if lib.name == crispr.CAS_LIBRARY)


def crispr_cpus(prof: Profile, b: Build) -> int:
    """MinCED processes at once in the CRISPR steps: the profile's `crispr_cpus` when it sets one (card B-84), else
    `--scan-cpus`, else `DEFAULT_SCAN_CPUS`; at most `--threads`. ValueError for a profile value below 1."""
    if prof.crispr_cpus is not None:
        if isinstance(prof.crispr_cpus, bool) or not isinstance(prof.crispr_cpus, int) or prof.crispr_cpus < 1:
            raise ValueError(f"the profile's crispr_cpus {prof.crispr_cpus!r}: give at least 1 (card B-84)")
        return min(threads_of(prof, b), prof.crispr_cpus)
    return min(threads_of(prof, b), b.scan_cpus if b.scan_cpus is not None else DEFAULT_SCAN_CPUS)


def crispr_cpu_min(bases: int, flank_bases: int = 0, *, contigs: int = 0, near_cas: bool = False) -> float:
    """CPU-minutes of a CRISPR step over `bases` stored genome bases and `flank_bases` circular wrap-flank bases
    (`crispr_flank_bases`, card B-53) at `CRISPR_CPU_S_PER_GBP` (times `CRISPR_NEAR_CAS_COST` when `near_cas` is True),
    plus `contigs` stored contigs at `CRISPR_CPU_S_PER_K_CONTIGS` (card B-66; per-contig I/O is identical in both
    producers, so not multiplied by `CRISPR_NEAR_CAS_COST`). With `contigs=0` this is bit-identical to card B-53."""
    rate = CRISPR_CPU_S_PER_GBP * (CRISPR_NEAR_CAS_COST if near_cas else 1.0)
    est = (bases + flank_bases) * rate / 1e9 / 60
    if contigs:
        est += contigs * CRISPR_CPU_S_PER_K_CONTIGS / 1000 / 60
    return est


def depth_of(b: Build) -> str:
    """The stage depth of `b` (card C-38a, DEC-54): `--depth` when given, else `annotated` when a `--library` is
    given, else `called` (preserving pre-C-38a behavior when `--depth` is omitted)."""
    if b.depth is not None:
        if b.depth not in DEPTHS:
            raise ValueError(f"--depth {b.depth!r}: expected one of {', '.join(DEPTHS)}")
        return b.depth
    return "annotated" if b.libraries else "called"


def _check_depth_options(b: Build) -> str:
    """Validate `--depth`, `--min-contig-len`, `--genecall-mode`, `--cluster-method`, and option combinations before
    any step runs (cards C-38a, C-38d, B-67, B-71)."""
    store._check_min_contig_len(b.min_contig_len)
    genecall._check_genecall_mode(b.genecall_mode)
    l2cluster._check_mode(b.cluster_method)
    depth = depth_of(b)
    if depth == "stored":
        if b.libraries or b.ncrna_cm is not None or b.crispr:
            raise ValueError(
                "--depth stored stops after ingest: drop --library, --ncrna-cm and --crispr"
            )
        if b.genecall_mode != genecall.DEFAULT_GENECALL_MODE:
            raise ValueError("--depth stored stops after ingest: drop --genecall-mode")
        if (b.release is not None or b.stages is not None or b.cluster_parts is not None
                or b.cluster_method != l2cluster.DEFAULT_CLUSTERING_MODE):
            raise ValueError(
                "--depth stored stops after ingest (no tapes): a release cannot be built over a stored stage "
                "(DEC-54); drop --release, --stages, --cluster-parts and --cluster-method"
            )
    elif depth == "called":
        if b.libraries or b.ncrna_cm is not None:
            raise ValueError(
                "--depth called builds a stage without domain or ncRNA scans: drop --library and --ncrna-cm, "
                "or give --depth annotated"
            )
    elif not b.libraries:
        raise ValueError("--depth annotated needs at least one --library")
    if b.release is None and (b.stages is not None or b.cluster_parts is not None
                              or b.cluster_method != l2cluster.DEFAULT_CLUSTERING_MODE):
        raise ValueError("--stages, --cluster-parts and --cluster-method belong to a release: give --release")
    if b.release is None and b.nr50_prefilter_split:  # card B-97
        raise ValueError("--nr50-prefilter-split belongs to a release's clustering: give --release")
    return depth


def steps(prof: Profile, b: Build) -> list[Step]:
    """The fixed list of steps for `b` at its depth (module docstring; card C-38a, DEC-54)."""
    depth = _check_depth_options(b)
    root, n, tmp = str(Path(b.root).resolve()), str(threads_of(prof, b)), str(scratch_of(prof, b))
    common = ("--root", root, "--gene-call-version", b.gene_call_version)
    stages = () if b.stages is None else ("--stages", ",".join(b.stages))
    prods: tuple[str, ...] = ()
    features = Step(b.stage, "features", None)  # other feature producers: none
    if b.ncrna_cm is not None:
        name = ncrna_name(b)
        prods = ("--producers", f"{b.gene_call_version},{name.removeprefix('ncrna-')}")

    def st(sub: str, *extra: str) -> tuple[str, ...]:
        return ("stage", sub, *common, "--stage", b.stage, *extra)

    def rl(sub: str, *extra: str) -> tuple[str, ...]:
        return ("release", sub, *common, "--release", b.release, *extra)

    def own(run_stage: str, name: str, argv: Callable[[str], tuple[str, ...]], **kw) -> Step:
        """A step given its own scratch directory, `<scratch>/<run stage>.<step>`, as `--tmp` (card C-13)."""
        mine = str(Path(tmp) / f"{run_stage}.{name}")
        return Step(run_stage, name, argv(mine), scratch=mine, **kw)

    s, r = b.stage, b.release
    stored_steps = [
        Step(s, "inputs", st("inputs", "--genomes", str(Path(b.genomes).resolve()))),
        own(s, "ingest", lambda t: st("ingest", "--objects", str(Path(b.objects).resolve()), "--tmp", t,
                                      *_shard_bases(b), *_min_contig_len(b)), check="ingest"),
    ]
    if depth == "stored":
        return stored_steps
    if b.ncrna_cm is not None:
        features = own(s, name, lambda t: st("ncrna", "--cm", str(Path(b.ncrna_cm).resolve()), "--ncrna-set",
                                                      ncrna_set_arg(b), "--cpus", str(ncrna_cpus(prof, b)), "--tmp", t),
                       check="ncrna")
    arrays = ([own(s, crispr_name(), lambda t: st("crispr", "--cpus", str(crispr_cpus(prof, b)), "--tmp", t),
                   check="crispr")] if b.crispr else [])
    near = [own(s, crispr_near_name(lib), lambda t, lib=lib: st(
        "crispr", "--near-cas", "--library", lib.name, "--library-version", lib.version,
        "--cpus", str(crispr_cpus(prof, b)), "--tmp", t), check="crispr-cas")
        for lib in (cas_libraries(b) if (depth == "annotated" and b.crispr) else ())]  # card E-15: after Pfam scan
    gc_mode = () if b.genecall_mode == genecall.DEFAULT_GENECALL_MODE else ("--genecall-mode", b.genecall_mode)
    stage_plan = [
        *stored_steps,
        own(s, "genecall", lambda t: st("genecall", "--tmp", t, "--workers", n, *gc_mode)),
        features,
        *arrays,
        own(s, "igr", lambda t: st("igr", "--tmp", t, *prods)),
        own(s, "tapes", lambda t: st("tapes", "--tmp", t, *prods)),
        *([Step(s, scan_name(lib), st("domains", "--library", lib.name, "--library-version", lib.version,
                                      "--hmm", str(Path(lib.hmm).resolve()), "--cutoff", lib.cutoff, "--cpus", n),
                check="scan") for lib in b.libraries] if depth == "annotated" else []),
        *near,
    ]
    if r is None:
        return stage_plan
    cm = () if b.cluster_method == l2cluster.DEFAULT_CLUSTERING_MODE else ("--cluster-method", b.cluster_method)
    return [
        *stage_plan,
        own(r, "cluster", lambda t: rl("cluster", *stages, "--tmp", t, "--threads", n, *cm), check="cluster"),
        own(r, "tokens", lambda t: rl("tokens", *stages, "--tmp", t, *prods)),
        own(r, "postings", lambda t: rl("postings", *stages, "--tmp", t, *prods)),
        own(r, "dim", lambda t: rl("dim", *stages, "--tmp", t)),
        Step(r, "manifest", rl("manifest")),
        Step(r, "catalog", rl("catalog")),
    ]


_DUMMY_PROFILE = Profile(
    max_threads_day=1, max_threads_night=1, mem_scope="1G", tmp="/tmp", durable="/tmp", bulk="/tmp",
    nice_monolithic=0, nice_fanout=0, day_start_hour=8, day_end_hour=20,
    cpu_min_per_process=300, small_file_floor_bytes=1000,
)


def _as_libraries(libraries: Sequence[Library | tuple[str, str]]) -> tuple[Library, ...]:
    out = []
    for lib in libraries:
        if isinstance(lib, Library):
            out.append(lib)
        else:
            name, ver = lib
            out.append(Library(name, ver, Path(f"{name}-{ver}.hmm"), "gathering"))
    return tuple(out)


def stage_steps(stage: str, *, depth: str = "called", prof: Profile | None = None, root: Path = Path("."),
                libraries: Sequence[Library | tuple[str, str]] = (), crispr: bool = False,
                ncrna_cm: Path | None = None, ncrna_set: str = ncrna.DEFAULT_SET,
                gene_call_version: str = GENE_CALL_VERSION) -> list[Step]:
    """The runnable stage steps of `stage` at `depth` (`stored`, `called` or `annotated`), taken directly from
    `steps` (never a copy of it) for the release train's completeness check (cards C-38a, C-46)."""
    b = Build(root=Path(root), stage=stage, release=None, genomes=Path("genomes.json"),
              objects=Path("objects.json"), depth=depth, libraries=_as_libraries(libraries),
              crispr=crispr, ncrna_cm=ncrna_cm, ncrna_set=ncrna_set, gene_call_version=gene_call_version)
    return [s for s in steps(_DUMMY_PROFILE if prof is None else prof, b)
            if s.run_stage == stage and s.argv is not None]


def stage_incomplete(root: Path, stage: str, depth: str, *, prof: Profile | None = None,
                     libraries: Sequence[Library | tuple[str, str]] = (), crispr: bool = False,
                     ncrna_cm: Path | None = None, ncrna_set: str = ncrna.DEFAULT_SET,
                     gene_call_version: str = GENE_CALL_VERSION) -> list[str]:
    """Why `stage` under `root` is not complete at `depth` (cards C-38a, C-46), or `[]` when every stage step of
    `depth` (`stage_steps`) has a successful run record, its recorded outputs exist at their recorded sizes, and
    `runs/stage=<stage>/` holds no `.publishing.json` intent file."""
    root = Path(root)
    plan = stage_steps(stage, depth=depth, prof=prof, root=root, libraries=libraries, crispr=crispr,
                       ncrna_cm=ncrna_cm, ncrna_set=ncrna_set, gene_call_version=gene_call_version)
    problems: list[str] = []
    runs_dir = root / "runs" / f"stage={stage}"
    if runs_dir.is_dir():
        for p in sorted(runs_dir.glob("*.publishing.json")):
            problems.append(f"{p.name}: unfinished publish intent")
    for s in plan:
        rec_path = _record(root, s)
        if not rec_path.is_file():
            problems.append(f"{s.name}: no run record ({rec_path.relative_to(root)})")
            continue
        rec = json.loads(rec_path.read_text())
        if rec.get("exit_code") != 0:
            problems.append(f"{s.name}: exit_code {rec.get('exit_code')}")
            continue
        for o in rec.get("outputs", ()):
            out_p = catalog.resolve_stage_file(root, o["path"])
            if not out_p.is_file() or out_p.stat().st_size != o["bytes"]:
                problems.append(f"{s.name}: missing or size-mismatched output {o['path']}")
    return problems


def stage_complete(root: Path, stage: str, depth: str, **kw) -> bool:
    """Whether `stage` under `root` is complete at `depth` (`stored`, `called` or `annotated`; cards C-38a, C-46)."""
    return not stage_incomplete(root, stage, depth, **kw)


def _say(msg: str) -> None:
    runstep.log("build-stage", msg)  # stderr, timestamped, flushed (card C-13)


def _record(root: Path, step: Step) -> Path:
    return root / "runs" / f"stage={step.run_stage}" / f"{step.name}.json"


def fasta_bytes(path: Path) -> int:
    """Bytes of FASTA in `path`, decompressed when its name ends in `.gz` (as `fasta` opens it),
    counted while streaming."""
    path = Path(path)
    if not str(path).endswith(".gz"):
        return path.stat().st_size
    total = 0
    with gzip.open(path, "rb") as fh:
        while chunk := fh.read(_READ):
            total += len(chunk)
    return total


def fasta_counts(path: Path, min_contig_len: int) -> tuple[int, int]:
    """(bytes of FASTA in `path`, bytes of FASTA in its records of fewer than `min_contig_len` bases), decompressed
    when its name ends in `.gz`, in one streaming read of `_READ` bytes at a time (card B-61): what `fasta_bytes`
    reads anyway, plus the records' lengths. A record is a `>` at the start of a line up to the next one; its bytes
    are its header line and its sequence lines, newlines included; its bases are the bytes of its sequence lines
    other than LF and CR. `fasta.iter_records` also drops lines that are only spaces or tabs: here they count as
    bases, so a record can only be counted as longer than ingest finds it (kept, not dropped), and the estimate errs
    high. Bytes before the first header belong to no record. Nothing but counters is held."""
    path = Path(path)
    total = below = 0
    rec = -1  # bytes of the record being read; -1 before the first header
    nonbase = 0  # of those, its header line and the LF and CR of its sequence lines
    in_header = False
    line_start = True  # the byte before the chunk ends a line (the file starts at a line start)
    with (gzip.open(path, "rb") if str(path).endswith(".gz") else open(path, "rb")) as fh:
        while chunk := fh.read(_READ):
            n = len(chunk)
            total += n
            cr = b"\r" in chunk
            starts = [0] if line_start and chunk[0] == 62 else []  # 62: '>'
            p = chunk.find(b"\n>")
            while p >= 0:
                starts.append(p + 1)
                p = chunk.find(b"\n>", p + 1)
            starts.append(n)
            a = 0
            for s in starts:
                if s > a and rec >= 0:  # bytes [a, s) belong to the record being read
                    rec += s - a
                    if in_header:
                        h = chunk.find(b"\n", a, s)
                        if h < 0:
                            nonbase += s - a
                            a = s
                        else:
                            nonbase += h + 1 - a
                            in_header = False
                            a = h + 1
                    if a < s:
                        nonbase += chunk.count(b"\n", a, s) + (chunk.count(b"\r", a, s) if cr else 0)
                if s < n:  # a record starts at s
                    if rec >= 0 and rec - nonbase < min_contig_len:
                        below += rec
                    rec, nonbase, in_header = 0, 0, True
                a = s
            line_start = chunk[-1] == 10  # 10: LF
    if rec >= 0 and rec - nonbase < min_contig_len:
        below += rec
    return total, below


def input_bytes(objects: Path) -> int:
    """Bytes of FASTA that the source objects of `--objects` hold. A relative path is taken from the
    directory of the file, as `bio-box stage ingest` takes it."""
    objects = Path(objects)
    total = 0
    for o in json.loads(objects.read_text()):
        p = Path(o["path"])
        total += fasta_bytes(p if p.is_absolute() else objects.parent / p)
    return total


_SIZES: dict[tuple, list[tuple[Path, int, int]]] = {}  # object_sizes, by the objects' paths, sizes and mtimes
_BELOW: dict[tuple, list[int]] = {}  # below_bytes, by the same key and the least contig length


def _object_key(objects: Path) -> tuple[list[Path], tuple]:
    objects = Path(objects)
    paths = []
    for o in json.loads(objects.read_text()):
        p = Path(o["path"])
        paths.append(p if p.is_absolute() else objects.parent / p)
    return paths, tuple((str(p), p.stat().st_size, p.stat().st_mtime_ns) for p in paths)


def object_sizes(objects: Path, min_contig_len: int | None = None) -> list[tuple[Path, int, int]]:
    """(path, bytes on disk, bytes of FASTA) of each source object of `--objects`, in the file's order (paths as
    `input_bytes` takes them). Decompressing is the cost, so a result is kept for the call's objects while none
    of them changes size or mtime (the refusal and the batch decision read it in one call). With `min_contig_len`
    (card B-61) the same read also counts each object's bytes in records under it (`fasta_counts`), kept for
    `below_bytes`, so a stage built with a least length is read once, not twice."""
    paths, key = _object_key(objects)
    if len(_SIZES) > 8 or len(_BELOW) > 8:
        _SIZES.clear()
        _BELOW.clear()
    if min_contig_len is not None and (key, min_contig_len) not in _BELOW:
        counts = [fasta_counts(p, min_contig_len) for p in paths]
        _SIZES[key] = [(p, p.stat().st_size, f) for p, (f, _) in zip(paths, counts)]
        _BELOW[(key, min_contig_len)] = [b for _, b in counts]
    if key not in _SIZES:
        _SIZES[key] = [(p, p.stat().st_size, fasta_bytes(p)) for p in paths]
    return _SIZES[key]


def below_bytes(objects: Path, min_contig_len: int | None) -> int:
    """Bytes of FASTA in the records of the source objects of `--objects` shorter than `min_contig_len` bases: what
    ingest reads and drops (card C-38d, DEC-54) and stores nothing of (card B-61). 0 without a least length. Known
    before ingest: counted in the read `object_sizes` makes of every object (a pass that already runs for `.gz`
    objects; for plain ones, a read of each file, since their size needs none)."""
    if min_contig_len is None:
        return 0
    _, key = _object_key(objects)
    object_sizes(objects, min_contig_len)
    return sum(_BELOW[(key, min_contig_len)])


def gz_bytes(sizes: list[tuple[Path, int, int]]) -> int:
    """Bytes of FASTA in the `.gz` objects of `object_sizes`' list (decompressed as `fasta` opens them)."""
    return sum(f for p, _, f in sizes if str(p).endswith(".gz"))


def ingest_cpu_min(n_bytes: int, held_bases: int = 0, *, gz_bytes: int = 0, below_bytes: int = 0) -> float:
    """CPU-minutes of an ingest process that reads `n_bytes` bytes of FASTA, at the rates above the constants:
    `held_bases` of its bases another stage already holds (card B-52; the stored rate was fitted with them at 0),
    `below_bytes` of its bytes are records under the least contig length, read and dropped (card B-61), and
    `gz_bytes` of its bytes come out of `.gz` objects (card B-61). The rest is stored. Without the keywords the
    estimate is card B-52's, byte for byte; without `held_bases` too, every byte is counted as stored."""
    stored = max(0, n_bytes - held_bases - below_bytes)
    est = INGEST_FIXED_CPU_MIN + stored * INGEST_CPU_MIN / INGEST_BP
    if below_bytes:
        est += below_bytes * INGEST_BELOW_CPU_MIN / INGEST_BP
    if gz_bytes:
        est += gz_bytes * INGEST_GZ_CPU_MIN / INGEST_BP
    return est


def _ingest_rate() -> str:
    """How the messages that quote the ingest estimate name it."""
    return (f"{INGEST_CPU_MIN:g} CPU-min per {INGEST_BP:,} bytes of FASTA stored (not held by another stage), plus "
            f"{INGEST_FIXED_CPU_MIN:g} CPU-min to start; fitted on the ingest records of nine stages, wilkcomp02, "
            f"2026-11-16, card B-52; {INGEST_BELOW_CPU_MIN:g} per {INGEST_BP:,} bytes in records under the least "
            f"contig length and {INGEST_GZ_CPU_MIN:g} more per {INGEST_BP:,} bytes out of .gz objects, card B-61")


def held_bases(root: Path, stage: str, tmp: Path | None = None) -> int:
    """Bases of the contigs `stage`'s `genome_input` lists that another stage's `contig_index` on disk holds as a
    default variant (DEC-26): what the stage's ingest reads and does not store again (card B-52). Each contig is
    counted once, however many genomes or records list it. The inputs step publishes `genome_input` before ingest
    starts, and the `contig_index` files are those ingest's own anti-join reads (`store.index_files`), so this is
    known before the step; 0 when the stage has no `genome_input` yet. One DuckDB query on one thread, spilling under
    `tmp`."""
    root = Path(root)
    gi = io.part_files(root / table("genome_input").location / f"stage={stage}")
    ci = [f for f in store.index_files(root) if f.parent.name != f"stage={stage}"]
    if not gi or not ci:
        return 0
    if tmp is not None:
        Path(tmp).mkdir(parents=True, exist_ok=True)
    d = Path(tempfile.mkdtemp(prefix="biobox-ingest-held-", dir=tmp))
    sql = (f"WITH gi AS (SELECT DISTINCT contig_uid FROM read_parquet({genecall._sql_files(gi)}, "
           "hive_partitioning = false)), "
           f"ci AS (SELECT contig_uid, max(contig_len) AS n FROM read_parquet({genecall._sql_files(ci)}, "
           "hive_partitioning = false) WHERE is_default_variant GROUP BY contig_uid) "
           "SELECT coalesce(sum(n), 0)::BIGINT FROM gi JOIN ci USING (contig_uid)")
    con = duckdb.connect(config={"threads": 1, "memory_limit": io.duck_memory_limit(genecall.DUCK_MEMORY_LIMIT),
                                 "temp_directory": str(d)})
    try:
        (held,), = con.execute(sql).fetchall()
        return int(held)
    finally:
        con.close()
        shutil.rmtree(d, ignore_errors=True)


def _shard_bases(b: Build) -> tuple[str, ...]:
    return () if b.shard_bases is None else ("--shard-bases", str(b.shard_bases))


def _min_contig_len(b: Build) -> tuple[str, ...]:
    return () if b.min_contig_len is None else ("--min-contig-len", str(b.min_contig_len))


def stage_residues(root: Path, stage: str, gene_call_version: str) -> int:
    """Residues of the distinct proteins of `stage`, which is what a domain scan reads. They are
    summed from the `length` column of the `protein_seq` files listed in the gene-call step's run
    record (an explicit list, AGENTS §3.9), one row group at a time."""
    rec = json.loads((Path(root) / "runs" / f"stage={stage}" / "genecall.json").read_text())
    prefix = f"l0seq/protein_seq/gene_call_version={gene_call_version}/stage={stage}/"
    total = 0
    for o in rec["outputs"]:
        if not o["path"].startswith(prefix):
            continue
        pf = pq.ParquetFile(catalog.resolve_stage_file(Path(root), o["path"]))
        for i in range(pf.num_row_groups):
            total += pc.sum(pf.read_row_group(i, columns=["length"]).column("length")).as_py() or 0
    return total


def scan_rate_factor(library: str | None = None, version: str | None = None) -> float:
    """The scan cost per residue of `library` at `version` against `SCAN_CPU_MIN_PER_M` (`SCAN_RATE_FACTOR`, card
    R-29); 1 for a library version without a measured rate, or none given."""
    return SCAN_RATE_FACTOR.get((library, version), 1.0)


def scan_cpu_min_per_m(library: str | None = None, version: str | None = None) -> float:
    """CPU-minutes per million residues of a scan with `library` at `version` (Pfam 38.2's rate without them)."""
    f = scan_rate_factor(library, version)
    return SCAN_CPU_MIN_PER_M if f == 1.0 else SCAN_CPU_MIN_PER_M * f


def scan_cpu_min(residues: int, library: str | None = None, version: str | None = None) -> float:
    """CPU-minutes of a scan of `residues` residues with `library` at `version` (card R-29: at its own rate)."""
    return residues * scan_cpu_min_per_m(library, version) / 1e6


def cluster_cpu_min(proteins: int) -> float:
    """CPU-minutes of a release's clustering in one process (the derived power law above the constants)."""
    return CLUSTER_CPU_MIN_LO * (proteins / CLUSTER_PROTEINS_LO) ** CLUSTER_EXPONENT


def release_proteins(root: Path, stages: Sequence[str], gene_call_version: str) -> tuple[int | None, str | None]:
    """(rows of the `protein_seq` files of `stages`, None), the files those listed in each stage's gene-call run
    record (an explicit list, AGENTS §3.9) and their counts read from the Parquet footers; or (None, the first stage
    without a gene-call run record)."""
    total = 0
    for s in stages:
        path = Path(root) / "runs" / f"stage={s}" / "genecall.json"
        if not path.exists():
            return None, s
        prefix = f"l0seq/protein_seq/gene_call_version={gene_call_version}/stage={s}/"
        total += sum(pq.read_metadata(catalog.resolve_stage_file(Path(root), o["path"])).num_rows
                     for o in json.loads(path.read_text())["outputs"] if o["path"].startswith(prefix))
    return total, None


def cluster_refusal(prof: Profile, release: str, proteins: int,
                    one_process: Sequence[tuple[str, float]] | None = None) -> str | None:
    """Why clustering `proteins` proteins for `release` may not start (DEC-29, card B-42), or None.

    `one_process` (card B-45) is given when the release clusters in parts: the (call, estimate) of each call its plan
    runs as one process so far (`l2cluster.one_process_calls`, from the published cuts). Each of those is checked as
    before its launch (`one_process_refusal`: refused above the profile's `cluster_cpu_min_max`, and refused when the
    profile has no such key), and nothing else: never the release's estimate in one process, which would refuse a
    large release whose calls all fit the budget in parts (B-45's open question, settled by card B-42). A call cut
    later is checked by its cut (the plan holds the cap, or refuses it without one) and again before its launch.

    Without `one_process` the release clusters in one process, which has no exemption since card B-42 (DEC-29 narrowed
    DEC-25's to the calls no number of parts fits): its estimate over `cpu_min_per_process` is refused whatever
    `cluster_cpu_min_max` says. build-stage never routes such a release there (`_cluster_split` clusters in parts above
    `SHARD_MARGIN` of the budget), so this refusal is a guard, and it names the way to cluster in parts."""
    if one_process is not None:  # in parts: only the calls that run as one process may pass the 300 (DEC-29)
        for name, cpu_min in one_process:
            why = one_process_refusal(prof, release, name, cpu_min)
            if why is not None:
                return why
        return None
    est = cluster_cpu_min(proteins)
    if est <= prof.cpu_min_per_process:
        return None
    return (f"clustering of release {release} over {proteins:,} proteins (the protein_seq rows of its stages) is "
            f"estimated at {est:,.1f} CPU-minutes in one process (a power law through {CLUSTER_CPU_MIN_LO} CPU-min at "
            f"{CLUSTER_PROTEINS_LO:,} and {CLUSTER_CPU_MIN_HI} at {CLUSTER_PROTEINS_HI:,} proteins, measured on "
            f"wilkcomp02, 2026-11-10; extrapolated above {CLUSTER_PROTEINS_HI:,}), over the profile's "
            f"cpu_min_per_process of {prof.cpu_min_per_process} (AGENTS §7.2). Clustering in one process has no "
            f"exemption (card B-42: DEC-29 keeps one only for a call that no number of parts fits, under the profile's "
            f"cluster_cpu_min_max): cluster the release in parts, as build-stage does by itself above "
            f"{SHARD_MARGIN:.0%} of the budget, or with --cluster-parts N")


def one_process_refusal(prof: Profile, release: str, call: str, cpu_min: float, *,
                        decision: str = l2cluster.DEC29) -> str | None:
    """Why `call` of release `release`'s clustering in parts, which runs as one process under `decision`
    (DEC-29 for unsplit prefilters, card B-45; DEC-77 for shared-index createindex `.cut`, card B-71), estimated at
    `cpu_min` CPU-minutes, may not be launched, or None: only under the profile's `cluster_cpu_min_max`, and not
    above it."""
    if decision == l2cluster.DEC77:
        how = (f"{call} of release {release}'s clustering runs shared-index createindex as one process "
               f"({l2cluster.DEC77}), estimated at {cpu_min:,.1f} CPU-minutes")
    else:
        how = (f"{call} of release {release}'s clustering runs as one process (DEC-29: no number of parts fits it, "
               f"since each part would rebuild the target's k-mer table, card B-44), estimated at {cpu_min:,.1f} "
               f"CPU-minutes")
    cap = prof.cluster_cpu_min_max
    if cap is None:
        return (f"{how}; {decision} allows that only under the profile's cluster_cpu_min_max, and this profile has no "
                f"cluster_cpu_min_max (the 300 CPU-minute rule of AGENTS §7.2 holds)")
    if cpu_min > cap:
        return (f"{how}, over the profile's cluster_cpu_min_max of {cap}. Raise cluster_cpu_min_max only with the PI's "
                f"agreement")
    return None


def _refusal(prof: Profile, b: Build, root: Path, plan: list[Step], allowance: int, now: datetime) -> str | None:
    """Why the build may not start (module docstring), or None. `allowance` is `scan_allowance` at `now`."""
    checks = [("stage", b.stage)] + ([("release", b.release)] if b.release is not None else [])
    for what, name in checks:
        if not runstep._NAME.fullmatch(name):
            return f"bad {what} name {name!r}"
    names = [s.name for s in plan]
    for lib in b.libraries:
        if not runstep._NAME.fullmatch(scan_name(lib)) or "/" in lib.name + lib.version:
            return f"bad library name or version {lib.name!r} {lib.version!r}"
        if lib.cutoff not in CUTOFFS:
            return f"library {lib.name}: cutoff {lib.cutoff!r} is not one of {', '.join(CUTOFFS)}"
    if len(set(names)) != len(names):
        return "a library is given twice"
    if b.ncrna_cm is not None:
        ns = next(s for s in plan if s.check == "ncrna")
        if not runstep._NAME.fullmatch(ns.name):
            return f"bad ncRNA step name {ns.name!r}"
        try:
            ncrna.read_set(ncrna_set_arg(b))
        except (FileNotFoundError, ValueError) as e:
            return f"--ncrna-set: {e}"
    if b.crispr:
        for cs in (s for s in plan if s.check in ("crispr", "crispr-cas")):
            if not runstep._NAME.fullmatch(cs.name):
                return f"bad CRISPR step name {cs.name!r}"
    if threads_of(prof, b) < 1:
        return f"--threads {threads_of(prof, b)}: must be at least 1"
    if b.cluster_parts is not None and (isinstance(b.cluster_parts, bool) or b.cluster_parts < 1):
        return f"--cluster-parts {b.cluster_parts}: must be at least 1"
    jobs, cpus = scan_slots(b, allowance)
    if jobs < 1 or cpus < 1:
        return f"--scan-jobs {jobs} and --scan-cpus {cpus}: each must be at least 1"
    if jobs * cpus > allowance:
        return (f"--scan-jobs {jobs} × --scan-cpus {cpus} = {jobs * cpus} threads at once, but run-step allows "
                f"{allowance} now ({now:%a %H:%M}: the profile's day cap {prof.max_threads_day} on weekdays from "
                f"{prof.day_start_hour}:00 to {prof.day_end_hour}:00, else the night cap {prof.max_threads_night}, "
                f"and the day cap while other users compute, above {runstep.OTHERS_BUSY_CPUS:g} CPUs); lower one of "
                f"them")
    if threads_of(prof, b) > allowance:
        return (f"--threads {threads_of(prof, b)} is above the {allowance} threads run-step allows now "
                f"({now:%a %H:%M}); give at most {min(prof.max_threads_day, prof.max_threads_night)} (the smaller cap, "
                f"allowed at any hour) or leave it out")
    if scratch_of(prof, b).is_relative_to(root):
        return f"{scratch_of(prof, b)}: the scratch directory may not lie under the data root"
    stages: list[str] = []
    if b.release is not None:
        try:
            if b.stages is None:
                stages = catalog.release_stages(root, b.release)
            else:
                stages = catalog.verify_release_def(root, b.release, list(b.stages))
        except (FileNotFoundError, ValueError, TypeError) as e:
            return str(e)
        if b.stage not in stages:
            return f"release {b.release} lists stages {stages}, not stage {b.stage}"
    ingest = next(s for s in plan if s.check == "ingest")
    if not _record(root, ingest).exists():
        sizes = object_sizes(b.objects, b.min_contig_len)  # with a least length, also what `_batched` counts
        n = sum(f for _, _, f in sizes)
        big = max(sizes, key=lambda t: (t[2], str(t[0])), default=None)
        if big is not None and ingest_cpu_min(big[2]) > prof.cpu_min_per_process:
            return (f"ingest of stage {b.stage} reads {n:,} bytes of FASTA, estimated at {ingest_cpu_min(n):,.1f} "
                    f"CPU-minutes in one process if it stores them all ({_ingest_rate()}). In batch "
                    f"processes (card B-30) each source object is read whole by one process, and {big[0].name} "
                    f"alone holds {big[2]:,} bytes, estimated at {ingest_cpu_min(big[2]):,.1f} CPU-minutes, over "
                    f"the profile's cpu_min_per_process of {prof.cpu_min_per_process} (AGENTS §7.2). Split that "
                    f"object into smaller files")
    cluster = next((s for s in plan if s.check == "cluster"), None)
    if cluster is not None and not _record(root, cluster).exists():
        n, _ = release_proteins(root, stages, b.gene_call_version)
        if n is not None:  # every stage is gene-called: the estimate is known now (else at the cluster step)
            return cluster_refusal(prof, b.release, n, _one_process(prof, b, root))
    return None


def _one_process(prof: Profile, b: Build, root: Path) -> list[tuple[str, float]] | None:
    """For `cluster_refusal` (card B-45): when the release clusters in parts, the calls its published cuts run as one
    process (DEC-29); None when it clusters in one process."""
    if not _cluster_split(prof, b, root, quiet=True):
        return None
    return l2cluster.one_process_calls(root, b.release)


def _cluster_gate(prof: Profile, b: Build, root: Path) -> str | None:
    """Before the cluster step's command (cards B-36, C-38a): why it may not start, or None. The release's stages are
    `--stages`, else its `release_def` (`_refusal` has checked both). A stage without tapes (e.g. built at `--depth
    stored`, DEC-54) is refused here before clustering starts, naming the stage and its depth."""
    stages = list(b.stages) if b.stages is not None else catalog.release_stages(root, b.release)
    try:
        catalog.require_release_tapes(root, b.release, stages, b.gene_call_version)
    except (FileNotFoundError, ValueError) as e:
        return str(e)
    n, missing = release_proteins(root, stages, b.gene_call_version)
    if n is None:
        return (f"release {b.release}: stage {missing} has no gene-call run record (runs/stage={missing}/genecall.json), "
                f"so its clustering cannot be estimated before launch (AGENTS §7.2)")
    return cluster_refusal(prof, b.release, n, _one_process(prof, b, root))


def shard_residues(prof: Profile, library: str | None = None, version: str | None = None) -> int:
    """Residues per scan shard: what fits in `SHARD_MARGIN` of the profile's `cpu_min_per_process` at the
    measured rate of `library` at `version` (`scan_cpu_min_per_m`: `SCAN_CPU_MIN_PER_M` without them, card R-29),
    at least one. Nothing else: not the jobs, not the threads."""
    return max(1, int(prof.cpu_min_per_process * SHARD_MARGIN * 1e6 / scan_cpu_min_per_m(library, version)))


def _lib_shard_residues(prof: Profile, lib: Library) -> int:
    """`shard_residues` at the rate of `lib` (card R-29); a library at Pfam 38.2's rate (factor 1) is cut by
    `shard_residues(prof)` itself, the call as before this card."""
    if scan_rate_factor(lib.name, lib.version) == 1.0:
        return shard_residues(prof)
    return shard_residues(prof, lib.name, lib.version)


def _domain_seq_stages(root: Path, stage: str, lib: Library) -> list[str]:
    """Other stages on disk that may own contigs of `stage` (`store.stages_on_disk`) or hold a domain plan for `lib`
    (`domains.plan_stages`, including stages owning 0 contigs of their own; card C-38h), sorted by stage name."""
    other = set(store.stages_on_disk(root)) | set(domains.plan_stages(root, lib.name, lib.version))
    return sorted(s for s in other if s != stage)


def _sharded(prof: Profile, b: Build, root: Path, step: Step) -> bool:
    """Whether the scan `step` runs in shards: its estimate in one process exceeds `SHARD_MARGIN` of the
    budget, or an earlier call planned it in shards (its plan is published)."""
    lib = _library(b, step)
    if (root / domains.scan_dir(b.stage, lib.name, lib.version) / "plan.json").exists():
        return True
    seq = _domain_seq_stages(root, b.stage, lib)  # the plan step's --seq-stages (`_scan_in_shards`)
    srcs, _ = domains.sources(root, b.stage, lib.name, lib.version, ids.sha256_file(Path(lib.hmm)).hex(), lib.cutoff,
                              seq)
    if srcs:  # card B-47b / C-38f: only a plan records what is copied, so the scan runs as plan, shards and merge
        _say(f"{b.stage}.{step.name}: {', '.join(domains._src_id(s) for s in srcs)} measured proteins with this scan (HMM file, "
             f"cutoff, Z and tool versions); the scan runs as its plan step, which leaves out the proteins measured "
             f"there and copies their rows (card B-47b), then its shards over the residues left, then the merge")
        return True
    owners = domains.shared_owner_stages(root, b.stage, b.gene_call_version, seq)  # card C-38h (DEC-54 Q8)
    if owners:
        _say(f"{b.stage}.{step.name}: {', '.join(owners)} own contigs of {b.stage}'s genome_input (DEC-26); "
             f"the scan runs as its plan step (given --seq-stages) to include their proteins (card C-38h), "
             f"then its shards over the residues left, then the merge")
        return True
    residues = stage_residues(root, b.stage, b.gene_call_version)
    est = scan_cpu_min(residues, lib.name, lib.version)  # card R-29: at the library version's rate
    if est <= SHARD_MARGIN * prof.cpu_min_per_process:
        return False
    f = scan_rate_factor(lib.name, lib.version)
    rate = (f"{SCAN_CPU_MIN_PER_M} CPU-min per million residues, measured for Pfam on wilkcomp02, 2026-11-10"
            + ("" if f == 1.0 else f", x {f} for {lib.name} {lib.version} (card R-29)"))
    _say(f"{b.stage}.{step.name}: the scan of {residues:,} residues is estimated at {est:,.1f} CPU-minutes in one "
         f"process ({rate}), over {SHARD_MARGIN:.0%} of the profile's cpu_min_per_process of "
         f"{prof.cpu_min_per_process} (AGENTS §7.2); it runs in shards of at most "
         f"{_lib_shard_residues(prof, lib):,} residues, "
         f"one step each")
    return True


def _library(b: Build, step: Step) -> Library:
    return next(lib for lib in b.libraries if scan_name(lib) == step.name)


def scan_steps(prof: Profile, b: Build, step: Step, n_shards: int | None, cpus: int) -> list[Step]:
    """The steps of the scan `step` in shards: its plan, then (once the plan is published and
    `n_shards` known) one step per shard, each scanning with `cpus` threads, then the merge under the
    scan step's own name, so its run record is the scan's."""
    lib = _library(b, step)
    root, n, tmp = str(Path(b.root).resolve()), str(cpus), str(scratch_of(prof, b))

    def dm(action: str, *extra: str) -> tuple[str, ...]:
        return ("stage", "domains", action, "--root", root, "--gene-call-version", b.gene_call_version,
                "--stage", b.stage, "--library", lib.name, "--library-version", lib.version, *extra)

    hmm = str(Path(lib.hmm).resolve())
    plan = Step(b.stage, f"{step.name}.plan", dm("plan", "--hmm", hmm, "--cutoff", lib.cutoff,
                                                 "--shard-residues",
                                                 str(_lib_shard_residues(prof, lib))))
    if n_shards is None:
        return [plan]
    return [plan,
            *(Step(b.stage, f"{step.name}.shard-{k:05d}", dm("shard", "--hmm", hmm, "--shard", str(k), "--cpus", n,
                                                              "--tmp", tmp)) for k in range(n_shards)),
            Step(b.stage, step.name, dm("merge", "--tmp", tmp))]


def unit_cap() -> int | None:
    """Bytes of the memory cap this process runs under (the `pod_run.sh` unit's), or None (`runstep.detect_cap`)."""
    cap = runstep.detect_cap()
    return None if cap is None else cap["memory_max_bytes"]


def build_stage(prof: Profile, b: Build, *, run: Runner | None = None,
                clock: Callable[[], datetime] = datetime.now, load: Callable[[], float] | None = None,
                cpu: Callable[[], runstep.CpuUse] | None = None,
                mem_cap: Callable[[], int | None] = unit_cap, _hook: Hook | None = None,
                batch_run: Runner | None = None) -> int:
    """Run the steps of `b` in order; return 0, the first step's non-zero exit code, 75 for STOP, or 2
    for a refusal (module docstring). `run` (tests only) stands in for `runstep.run_step`, also for the
    scan shards, which it is then called for from one thread each; without it each shard is its own
    `bio-box run-step` process. `clock` and `cpu` (tests only) give the time and the CPU reading by owner
    (`runstep.read_cpu`, card C-28) the allowance is decided at; `load` (default `runstep._load1`) the load
    average, only reported. `_hook` (tests only) is called with `after:<step>` after each step that
    exited 0 or was passed over (scan shards in the order they end), and with `hold:<step>` each time a
    step or shard launch is held for the allowance (card C-12). An exception that `_hook` raises
    is not caught; shards then running are waited for first. The clock and the CPU are read at the
    start, then before each step without a run record, before each shard launch and at each check
    while a launch is held. `mem_cap` (tests only) gives the memory cap the ncRNA shards share (card E-07).
    `batch_run` (tests only) stands in for the runner of a gene-call batch (card B-48, `_batch_process`), with
    `run`'s signature."""
    reading = runstep.reader(prof) if cpu is None else cpu  # card B-86a: with the profile's backfill slice
    load_avg = runstep._load1 if load is None else load
    shard_run = run
    run = runstep.run_step if run is None else run
    root = Path(b.root).resolve()
    try:
        plan = steps(prof, b)
    except (FileNotFoundError, ValueError) as e:  # the ncRNA producer's name needs its library, set and binary
        _say(f"refused before any step: {e}")
        return runstep.EXIT_REFUSED
    if (root / "STOP").exists():
        _say(f"{root / 'STOP'} exists; not starting stage {b.stage}")
        return runstep.EXIT_STOP
    now, use = clock(), reading()
    allowance = scan_allowance(prof, now, use)
    said = runstep.allowance(prof, now, use, load1=load_avg())
    head = (f"stage {b.stage}, release {b.release}" if b.release is not None
            else f"stage {b.stage} (depth {depth_of(b)})")
    _say(f"{head}: {said.line}")
    why = _refusal(prof, b, root, plan, allowance, now)
    if why is not None:
        _say(f"refused before any step: {why}")
        return runstep.EXIT_REFUSED
    if b.crispr and not cas_libraries(b):
        _say(f"--crispr without a --library named {crispr.CAS_LIBRARY}: only the default CRISPR producer runs; the "
             "producer of two-repeat arrays beside Cas genes (card E-15) needs the stage's Pfam scan")
    scratch_of(prof, b).mkdir(parents=True, exist_ok=True)
    n = threads_of(prof, b)
    jobs, cpus = scan_slots(b, allowance)
    last = [(said.threads, said.cap)]

    reserved = [0]  # card B-84: threads of the default CRISPR step while it runs beside gene calling
    beside: dict = {}  # card B-84: that step's thread, its name and its outcome

    def allow(threads: int) -> int:
        """The threads that work in flight may total now, for a launch of `threads` (`runstep.allowance`: read again
        at every call, cards C-12, C-28): the cap less the account's processes outside this unit, less the threads of
        the CRISPR step running beside gene calling (card B-84). Said again when it changes."""
        a = runstep.allowance(prof, clock(), reading(), threads=threads, load1=load_avg())
        if (a.threads, a.cap) != last[0]:
            _say(f"{a.line} (was {last[0][0]})")
            last[0] = (a.threads, a.cap)
        return max(0, a.threads - reserved[0])

    def one(step: Step, *, threads: int | None = None, runner: Runner | None = None, held: bool = False,
            **kw: str) -> int | None:
        """Run `step` (STOP checked first, then held while its threads do not fit the allowance, unless `held`: the
        caller held it); its non-zero exit code, else None. `threads`: the step's threads, default `--threads`;
        `runner`: what runs it, default `run`. `kw` goes on to the runner (`budget_reason` for clustering, card
        B-36)."""
        need = n if threads is None else threads
        if (root / "STOP").exists():
            _say(f"{root / 'STOP'} exists; stopping before {step.run_stage}.{step.name}")
            return runstep.EXIT_STOP
        if not _record(root, step).exists() or _intent(root, step).exists():
            if not held:
                code = _hold_step(root, step, need, allow, _hook)
                if code is not None:
                    return code
            if step.scratch is not None:
                _fresh_scratch(step)
        cmd: Sequence[str] = [sys.executable, "-m", step.module, *step.argv]
        code = (run if runner is None else runner)(prof, root, step.run_stage, step.name, cmd, threads=need, **kw)
        if code != 0:
            _say(f"{step.run_stage}.{step.name} exited {code}; stopping here; the next call resumes at this step"
                 + ("" if step.scratch is None else f", after removing its scratch {step.scratch}"))
            return code
        if step.scratch is not None:
            shutil.rmtree(step.scratch, ignore_errors=True)  # done: nothing reads a step's scratch after it
        return None

    def start_beside(gc: Step) -> int:
        """Card B-84: with the profile's `crispr_cpus` set, start the default CRISPR step beside gene calling `gc`
        when both are still to run, the step is within its budget and its processes leave gene calling a thread:
        held until `--threads` fit the allowance (the two together), then run in a thread of its own (as its own
        `bio-box run-step` process, `_batch_process`, so a signal to this group reaches it), its threads reserved
        until it ends. Returns the threads it took (0 when it does not start), or 75 for `STOP` as a negative."""
        cs = next((s for s in plan if s.check == "crispr"), None)
        if prof.crispr_cpus is None or cs is None:
            return 0
        c = crispr_cpus(prof, b)
        todo = [s for s in (gc, cs) if not _record(root, s).exists() or _intent(root, s).exists()]
        if c >= n or len(todo) < 2 or crispr_refusal(prof, b, root, cs) is not None:
            return 0  # in its slot, as before (a refusal is said there)
        code = _hold_step(root, cs, n, allow, _hook)
        if code is not None:
            return -code
        step = with_seq_stages(cs, root, b.stage)
        _say(f"{b.stage}.{cs.name}: runs beside {b.stage}.genecall with {c} MinCED processes; gene calling takes the "
             f"other {n - c} of the {n} threads, and {b.stage}.igr waits for both (card B-84)")

        def work() -> None:
            try:
                beside["code"] = one(step, threads=c, runner=shard_run or _batch_process, held=True)
            except BaseException as e:  # handed to the main thread, which raises it when it joins
                beside["error"] = e
            finally:
                reserved[0] = 0

        reserved[0] = c
        beside.update(name=cs.name, thread=threading.Thread(target=work, name=f"build-stage {cs.name}"))
        beside["thread"].start()
        return c

    def join_beside() -> int | None:
        """Wait for the CRISPR step running beside gene calling (card B-84), if any: its exit code, else None; an
        exception it raised is raised again."""
        t = beside.pop("thread", None)
        if t is None:
            return None
        t.join()
        if "error" in beside:
            raise beside.pop("error")
        return beside.get("code")

    try:
        for step in plan:
            if (root / "STOP").exists():
                _say(f"{root / 'STOP'} exists; stopping before {step.run_stage}.{step.name}")
                return runstep.EXIT_STOP
            if "thread" in beside and step.argv is not None and step.name != beside["name"]:
                code = join_beside()  # card B-84: a features step with a command, igr and later wait for it
                if code is not None:
                    return code
            if step.argv is not None:
                if step.check == "scan" and not _record(root, step).exists() and _sharded(prof, b, root, step):
                    code = _scan_in_shards(prof, b, root, step, one, _hook, jobs, cpus, shard_run, allow)
                elif step.check == "ingest" and not _record(root, step).exists() and _batched(prof, b, root):
                    code = _ingest_in_batches(prof, b, root, one, _hook, jobs * cpus, shard_run, allow)
                elif step.check == "cluster":
                    why = None if _record(root, step).exists() else _cluster_gate(prof, b, root)
                    if why is None and not _record(root, step).exists():
                        why = dim.owner_problem(root, b.release, _release_stages(b, root), tmp=scratch_of(prof, b))
                    if why is not None:
                        _say(f"refused before {step.run_stage}.{step.name}: {why}")
                        return runstep.EXIT_REFUSED
                    source = None if _record(root, step).exists() else _reuse_source(prof, b, root, step)
                    if source is not None:  # card B-49: an earlier release's clustering of the same proteins
                        code = one(reuse_step(prof, b, step, source))
                    elif not _record(root, step).exists() and _cluster_split(prof, b, root):
                        code = _cluster_in_parts(prof, b, root, one, _hook, jobs, cpus, shard_run, allow)
                    else:  # in one process, within the budget (card B-42: no exemption)
                        code = one(step)
                elif step.check == "ncrna":
                    sharded = not _record(root, step).exists() and _ncrna_sharded(prof, b, root, step)
                    nc_cpus, nc_jobs = ncrna_cpus(prof, b), jobs if sharded else 1
                    if not _record(root, step).exists() or _intent(root, step).exists():
                        cap = mem_cap()
                        nc_jobs = ncrna_jobs(nc_jobs, nc_cpus, cap)
                        if nc_jobs < 1:
                            _say(f"refused before {step.run_stage}.{step.name}: one cmsearch of {nc_cpus} threads is "
                                 f"counted at {ncrna_job_bytes(nc_cpus) / 2**30:.1f} GiB, above the memory cap of "
                                 f"{cap / 2**30:.1f} GiB this build runs under; give the unit more memory or lower "
                                 "--scan-cpus")
                            return runstep.EXIT_REFUSED
                    if sharded:
                        code = _ncrna_in_shards(prof, b, root, step, one, _hook, nc_jobs, nc_cpus, shard_run, allow)
                    else:
                        code = one(with_seq_stages(step, root, b.stage))
                elif step.name == beside.get("name"):  # card B-84: it ran beside gene calling
                    code = join_beside()
                elif step.check in ("crispr", "crispr-cas"):  # cards E-12, E-15: no shards; refused above the margin
                    why = None if _record(root, step).exists() else crispr_refusal(prof, b, root, step)
                    if why is not None:
                        _say(f"refused before {step.run_stage}.{step.name}: {why}")
                        return runstep.EXIT_REFUSED
                    code = one(with_seq_stages(step, root, b.stage))
                elif step.name == "genecall":  # card B-48: in one process within the margin, else in batches
                    took = start_beside(step)  # card B-84: the default CRISPR step beside it, with `took` threads
                    if took < 0:
                        return -took
                    if took:  # gene calling gets the other threads, as `--workers` and as its run-step's threads
                        a = list(step.argv)
                        a[a.index("--workers") + 1] = str(n - took)
                        code = _genecall(prof, b, root, dataclasses.replace(step, argv=tuple(a)),
                                         lambda s, **kw: one(s, threads=n - took, **kw), _hook, jobs, cpus, batch_run,
                                         allow)
                    else:
                        code = _genecall(prof, b, root, step, one, _hook, jobs, cpus, batch_run, allow)
                elif step.name == "tokens" and not _record(root, step).exists() and _tokens_split(prof, b, root, step):
                    code = _tokens_in_parts(prof, b, root, step, one, _hook, jobs, cpus, shard_run, allow)
                elif (step.name == "postings" and not _record(root, step).exists()
                      and _postings_split(prof, b, root, step)):
                    code = _postings_in_parts(prof, b, root, step, one, _hook, jobs, cpus, shard_run, allow)
                else:
                    code = one(step)
                if code is not None:
                    return code
            if _hook is not None:
                _hook(f"after:{step.name}")
            if step.check == "cluster" and catalog.release_rounds(root, b.release):  # card C-38g: merge release rounds
                code = one(rounds_step(prof, b))
                if code is not None:
                    return code
                if _hook is not None:
                    _hook("after:rounds")
    finally:  # card B-84: a CRISPR step running beside gene calling ends (and publishes) before the build returns
        t = beside.get("thread")
        if t is not None:
            t.join()
    done_head = (f"stage {b.stage} and release {b.release}" if b.release is not None
                 else f"stage {b.stage} (depth {depth_of(b)})")
    _say(f"{done_head}: all {len(plan)} steps done")
    return 0


def rounds_step(prof: Profile, b: Build) -> Step:
    """The release step `rounds` (card C-38g, DEC-54): merge the release's listed rounds (`release_round`)
    into sorted `release=` lookup files (`round_domains`, `round_coverage`) after `cluster` and before `tokens`."""
    root = str(Path(b.root).resolve())
    mine = str(scratch_of(prof, b) / f"{b.release}.rounds")
    return Step(b.release, "rounds", ("merge-release", "--root", root, "--release", b.release, "--tmp", mine),
                module="biobox.l1.rounds", scratch=mine)


def with_seq_stages(step: Step, root: Path, stage: str) -> Step:
    """`step` given the root's stages (card C-20, DEC-26), as gene calling, ncRNA and CRISPR steps take them, and the
    plan step of a domain scan, which copies the rows those stages measured (card B-47b; that plan step does not read
    their sequences). For gene calling: the step reading the sequences of every stage in the root: `--seq-stages`
    is the stage itself, then the others whose `seq_locator` exists when the step starts (`store.stages_on_disk`,
    the stages the stage's ingest compared its sequences against). A contig of the stage's genomes that one of them
    stored first is read from there for training and skipped in the output; a stage that holds none of its contigs
    is never read. The files do not depend on which other stages are listed, since one stage owns each contig."""
    seq = [stage, *(s for s in store.stages_on_disk(root) if s != stage)]
    return dataclasses.replace(step, argv=(*step.argv, "--seq-stages", ",".join(seq)))


def _fresh_scratch(step: Step) -> None:
    """Before an attempt of `step` (card C-13): remove what an earlier attempt left in the step's own scratch
    directory (a killed builder never removes its scratch: 1.2 GB after one stopped clustering step in C-10,
    *measured*), then create it empty."""
    d = Path(step.scratch)
    if d.is_symlink() or (d.exists() and not d.is_dir()):
        d.unlink()
    elif d.exists():
        if any(d.iterdir()):
            _say(f"{step.run_stage}.{step.name}: removing {d}, left by an earlier attempt of this step")
        shutil.rmtree(d)
    d.mkdir(parents=True)


def _hold_step(root: Path, step: Step, need: int, allow: Callable[[int], int], hook: Hook | None) -> int | None:
    """Wait until a step of `need` threads, which runs alone, fits the allowance `allow()` (card C-12): None then, or
    75 when a `STOP` file appears meanwhile. While it does not fit, check again every `RECHECK_S` seconds."""
    said = None
    while True:
        a = allow(need)
        if need <= a:
            return None
        if a != said:
            _say(f"{step.run_stage}.{step.name} needs {need} threads, but run-step allows {a} now; holding it, "
                 f"checking again every {RECHECK_S:g} s")
            said = a
        if hook is not None:
            hook(f"hold:{step.name}")
        threading.Event().wait(RECHECK_S)  # nothing runs to wait on: a timed wait, at least a second
        if (root / "STOP").exists():
            _say(f"{root / 'STOP'} exists; stopping before {step.run_stage}.{step.name}")
            return runstep.EXIT_STOP


def _scan_in_shards(prof: Profile, b: Build, root: Path, step: Step, one: Callable[[Step], int | None],
                    hook: Hook | None, jobs: int, cpus: int, run: Runner | None,
                    allow: Callable[[int], int]) -> int | None:
    """The scan `step` as its plan step, then its shard steps, up to `jobs` at once with `cpus` threads each and
    within the allowance `allow()` of the hour (`_run_shards`), then the merge step (`scan_steps`); each is a
    `run-step`, so a call after a kill skips every step already published. Before the merge, a shard whose
    scratch run is missing or fails its record is scanned again (`_rescan_lost`). `run` stands in for the shards'
    run-step processes (tests only). The shards' scratch runs are removed once the merge is published."""
    lib = _library(b, step)
    plan_step = scan_steps(prof, b, step, None, cpus)[0]
    seq = [b.stage, *_domain_seq_stages(root, b.stage, lib)]
    first = dataclasses.replace(plan_step, argv=(*plan_step.argv, "--seq-stages", ",".join(seq)))  # B-47b, C-38h
    code = one(first)
    if code is not None:
        return code
    if hook is not None:
        hook(f"after:{first.name}")
    p = domains.read_plan(root, b.stage, lib.name, lib.version)
    shards = len(p["shards"])
    if "copy" in p:  # card B-47b / C-38f: the estimate from the residues actually scanned
        c, res = p["copy"], sum(s["residues"] for s in p["shards"])
        _say(f"{b.stage}.{step.name}: the plan copies the rows of {c['proteins']:,} proteins ({c['residues']:,} "
             f"residues) measured in {', '.join(domains._src_id(s) for s in c['sources']) or 'no stage'} and scans "
             f"{res:,} residues in {shards} shards, estimated at "
             f"{scan_cpu_min(res, lib.name, lib.version):,.1f} CPU-minutes")
    subs = scan_steps(prof, b, step, shards, cpus)
    if run is None:
        run = _process_runner(_profile_file(prof, scratch_of(prof, b)))
    code = _run_shards(prof, root, step, subs[1:-1], jobs, cpus, run, hook, allow)
    if code is not None:
        return code
    code = _rescan_lost(prof, b, root, step, subs[1:-1], jobs, cpus, hook, allow)
    if code is not None:
        return code
    code = one(subs[-1])  # the merge; its hook is the scan step's, after this returns
    if code is not None:
        return code
    run_dir = domains.run_path(scratch_of(prof, b), root, b.stage, lib.name, lib.version, 0).parent
    shutil.rmtree(run_dir, ignore_errors=True)
    return None


def run_round(
    prof: Profile,
    root: Path,
    release: str,
    lib: Library,
    proteins_file: Path,
    *,
    gene_call_version: str = GENE_CALL_VERSION,
    tmp: Path | None = None,
    scan_jobs: int | None = None,
    scan_cpus: int | None = None,
    shard_residues_limit: int | None = None,
    run: Runner | None = None,
    clock: Callable[[], datetime] = datetime.now,
    load: Callable[[], float] | None = None,
    cpu: Callable[[], runstep.CpuUse] | None = None,
    _hook: Hook | None = None,
) -> tuple[int, dict]:
    """Run an annotation round as `run-step` steps (plan, shards launched via `_run_shards`, merge; card C-38f).
    Each shard stays within `SHARD_MARGIN` of `prof.cpu_min_per_process` (AGENTS §7.2). Returns `(exit_code, info)`."""
    root = Path(root).resolve()
    scratch = (Path(tmp) if tmp is not None else Path(prof.tmp) / "scratch").resolve()
    if scratch.is_relative_to(root):
        _say(f"refused: {scratch}: the scratch directory may not lie under the data root")
        return runstep.EXIT_REFUSED, {}
    if (root / "STOP").exists():
        _say(f"{root / 'STOP'} exists; not starting annotation round")
        return runstep.EXIT_STOP, {}
    if lib.cutoff not in CUTOFFS:
        _say(f"refused: library {lib.name}: cutoff {lib.cutoff!r} is not one of {', '.join(CUTOFFS)}")
        return runstep.EXIT_REFUSED, {}

    scratch.mkdir(parents=True, exist_ok=True)
    try:
        prep = domains.prepare_round(root, release, gene_call_version, lib.name, lib.version, Path(lib.hmm),
                                     lib.cutoff, Path(proteins_file), tmp=scratch)
    except (FileNotFoundError, ValueError) as e:
        _say(f"refused: {e}")
        return runstep.EXIT_REFUSED, {}
    if prep["round_id"] is None or prep["already_complete"]:
        return 0, prep

    rid = prep["round_id"]
    step_name = scan_name(lib)
    reading = runstep.reader(prof) if cpu is None else cpu  # card B-86a: with the profile's backfill slice
    load_avg = runstep._load1 if load is None else load
    shard_run = run
    step_runner = runstep.run_step if run is None else run
    now, use = clock(), reading()
    allowance = scan_allowance(prof, now, use)
    said = runstep.allowance(prof, now, use, load1=load_avg())
    cpus = scan_cpus if scan_cpus is not None else min(DEFAULT_SCAN_CPUS, allowance)
    jobs = scan_jobs if scan_jobs is not None else (allowance // cpus if cpus > 0 else 0)
    if jobs < 1 or cpus < 1 or jobs * cpus > allowance:
        _say(f"refused: --scan-jobs {jobs} x --scan-cpus {cpus} does not fit allowance {allowance}")
        return runstep.EXIT_REFUSED, prep
    limit = _lib_shard_residues(prof, lib) if shard_residues_limit is None else shard_residues_limit
    if limit < 1:
        _say(f"refused: --shard-residues {limit}: must be at least 1")
        return runstep.EXIT_REFUSED, prep

    last = [(said.threads, said.cap)]

    def allow(threads: int) -> int:
        a = runstep.allowance(prof, clock(), reading(), threads=threads, load1=load_avg())
        if (a.threads, a.cap) != last[0]:
            _say(f"{a.line} (was {last[0][0]})")
            last[0] = (a.threads, a.cap)
        return a.threads

    def one(step: Step) -> int | None:
        if (root / "STOP").exists():
            _say(f"{root / 'STOP'} exists; stopping before {step.run_stage}.{step.name}")
            return runstep.EXIT_STOP
        if not _record(root, step).exists() or _intent(root, step).exists():
            code = _hold_step(root, step, 1, allow, _hook)
            if code is not None:
                return code
        cmd: Sequence[str] = [sys.executable, "-m", step.module, *step.argv]
        code = step_runner(prof, root, step.run_stage, step.name, cmd, threads=1)
        if code != 0:
            _say(f"{step.run_stage}.{step.name} exited {code}; stopping here")
            return code
        return None

    hmm = str(Path(lib.hmm).resolve())
    pfile = str(Path(proteins_file).resolve())
    plan_step = Step(
        rid, f"{step_name}.plan",
        ("annotate", "round", "plan", "--root", str(root), "--release", release,
         "--gene-call-version", gene_call_version, "--library", lib.name, lib.version, hmm, lib.cutoff,
         "--proteins", pfile, "--shard-residues", str(limit), "--tmp", str(scratch)),
    )
    code = one(plan_step)
    if code is not None:
        return code, prep
    if _hook is not None:
        _hook(f"after:{plan_step.name}")

    p = domains.read_round_plan(root, rid, lib.name, lib.version)
    n_shards = len(p["shards"])
    c, res = p["copy"], sum(s["residues"] for s in p["shards"])
    _say(f"{rid}.{step_name}: copies {c['proteins']:,} proteins ({c['residues']:,} residues) from "
         f"{', '.join(domains._src_id(s) for s in c['sources']) or 'no source'} and scans "
         f"{res:,} residues in {n_shards} shards, estimated at {scan_cpu_min(res, lib.name, lib.version):,.1f} "
         f"CPU-minutes")

    shard_steps = [
        Step(rid, f"{step_name}.shard-{k:05d}",
             ("annotate", "round", "shard", "--root", str(root), "--round", rid,
              "--library", lib.name, lib.version, hmm, lib.cutoff,
              "--shard", str(k), "--cpus", str(cpus), "--tmp", str(scratch)))
        for k in range(n_shards)
    ]
    merge_step = Step(
        rid, step_name,
        ("annotate", "round", "merge", "--root", str(root), "--round", rid,
         "--library", lib.name, lib.version, hmm, lib.cutoff, "--tmp", str(scratch)),
    )
    if shard_run is None:
        shard_run = _process_runner(_profile_file(prof, scratch))
    if shard_steps:
        code = _run_shards(prof, root, merge_step, shard_steps, jobs, cpus, shard_run, _hook, allow)
        if code is not None:
            return code, prep
        todo = []
        for k, s in enumerate(shard_steps):
            why = domains.round_run_problem(root, rid, lib.name, lib.version, k, scratch)
            if why is None:
                continue
            todo.append(Step(rid, f"{s.name}.rescan",
                             ("rescan", "--root", str(root), "--round", rid, "--library", lib.name,
                              "--library-version", lib.version, "--hmm", hmm, "--shard", str(k),
                              "--cpus", str(cpus), "--tmp", str(scratch)), module="biobox.l1.domains"))
        if todo:
            code = _launch(prof, root, todo, jobs, cpus, _rescan_process, _hook, allow)
            if code is not None:
                return code, prep

    code = one(merge_step)
    if code is not None:
        return code, prep
    if _hook is not None:
        _hook(f"after:{merge_step.name}")
    sdir = domains.round_requested_path(scratch, root, rid, lib.name, lib.version).parent
    shutil.rmtree(sdir, ignore_errors=True)
    return 0, {**prep, "shards": n_shards, "copied_proteins": c["proteins"], "scanned_residues": res}


def _rescan_lost(prof: Profile, b: Build, root: Path, scan: Step, shards: list[Step], jobs: int, cpus: int,
                 hook: Hook | None, allow: Callable[[int], int]) -> int | None:
    """Before the merge (card C-12): every shard has its run record, but scratch may have been cleared or damaged
    since (a reboot clears /tmp), and its run records stop `run-step` from scanning it again. Each shard whose
    scratch run is missing, fails the sha256 its published record holds, or cannot be checked (a record without
    one) is scanned again into scratch (`python -m biobox.l1.domains rescan`, `_rescan_process`), as `_launch` runs
    shards: up to `jobs` at once within the allowance, `cpus` threads each, `STOP` checked before each launch, and
    `after:<shard step>.rescan` to `hook` as each ends. The record is not published again: the new run must
    reproduce it, and a mismatch fails that rescan with an error naming the shard. Return None when every run is
    in place, else the failing code (75 for STOP); the merge does not run then."""
    lib = _library(b, scan)
    scratch = scratch_of(prof, b)
    hmm = str(Path(lib.hmm).resolve())
    todo = []
    for k, s in enumerate(shards):
        why = domains.run_problem(root, b.stage, lib.name, lib.version, k, scratch)
        if why is None:
            continue
        _say(f"{b.stage}.{s.name}: its run record exists, but its run in {scratch} {why}; scanning it again into "
             f"scratch (its published record stays; the new run must reproduce it)")
        if "no run sha256" in why:
            _say(f"{b.stage}.{s.name}: note: its record holds no run sha256, so the new run is accepted when its "
                 f"domain and hit counts equal the record's, and the merge checks its row count")
        todo.append(Step(b.stage, f"{s.name}.rescan",
                         ("rescan", "--root", str(root), "--stage", b.stage, "--library", lib.name,
                          "--library-version", lib.version, "--hmm", hmm, "--shard", str(k), "--cpus", str(cpus),
                          "--tmp", str(scratch)), module="biobox.l1.domains"))
    if not todo:
        return None
    code = _launch(prof, root, todo, jobs, cpus, _rescan_process, hook, allow)
    if code is not None and code != runstep.EXIT_STOP:
        _say(f"{b.stage}.{scan.name}: a shard could not be scanned again to its record (above); the merge does not "
             f"run. A record whose rescan differs is not the scan of these inputs: tell the PI")
    return code


# --- the ncRNA scan in shards (card E-07) --------------------------------------------------------------------


def ncrna_rate(model_set: str | Path = ncrna.DEFAULT_SET) -> float:
    """CPU-hours per 10 Gbp of the ncRNA scan with `model_set` (a frozen set's name or a set file):
    `NCRNA_CPU_H_PER_10GBP` x `NCRNA_SET_COST` of the frozen set whose bytes the file has (`ncrna.set_version`), or of
    the dearest frozen set for a file that is none (constants above)."""
    v = ncrna.set_version(model_set)
    cost = next((c for name, c in sorted(NCRNA_SET_COST.items()) if name.replace("-", "") == v),
                max(NCRNA_SET_COST.values()))
    return NCRNA_CPU_H_PER_10GBP * cost


def ncrna_cpu_min(bases: int, model_set: str | Path = ncrna.DEFAULT_SET) -> float:
    """CPU-minutes of the ncRNA scan of `bases` genome bases at the set's `ncrna_rate` (derived)."""
    return bases * ncrna_rate(model_set) * 60 / 1e10


def ncrna_shard_bases(prof: Profile, model_set: str | Path = ncrna.DEFAULT_SET) -> int:
    """Genome bases per ncRNA scan shard: what fits in `SHARD_MARGIN` of the profile's `cpu_min_per_process` at the
    set's `ncrna_rate`, at least one. Nothing else: not the jobs, not the threads."""
    return max(1, int(SHARD_MARGIN * prof.cpu_min_per_process * 1e10 / (ncrna_rate(model_set) * 60)))


def ncrna_job_bytes(cpus: int) -> int:
    """Memory one cmsearch of `cpus` threads is counted at: `NCRNA_JOB_GIB` per `NCRNA_JOB_THREADS` threads, rounded
    up to whole pairs (constants above)."""
    return int(math.ceil(cpus / NCRNA_JOB_THREADS) * NCRNA_JOB_GIB * 2**30)


def ncrna_jobs(jobs: int, cpus: int, cap_bytes: int | None) -> int:
    """ncRNA shards at once: `jobs`, and no more than fit `cap_bytes` (the memory cap the build runs under) at
    `ncrna_job_bytes(cpus)` each; `jobs` when there is no cap to see. 0 means not even one fits."""
    return jobs if cap_bytes is None else min(jobs, cap_bytes // ncrna_job_bytes(cpus))


def stage_bases(root: Path, stage: str) -> int:
    """Genome bases the stage's ncRNA scan reads: the `contig_len` of the default variants in the stage's
    `contig_index` files listed in its ingest run record (an explicit list, AGENTS §3.9; a contig another stage
    stored is not in it, DEC-26), one row group at a time."""
    rec = json.loads((Path(root) / "runs" / f"stage={stage}" / "ingest.json").read_text())
    prefix = f"{store.INDEX_DIR}/stage={stage}/"
    total = 0
    for o in rec["outputs"]:
        if not o["path"].startswith(prefix):
            continue
        pf = pq.ParquetFile(catalog.resolve_stage_file(Path(root), o["path"]))
        for i in range(pf.num_row_groups):
            t = pf.read_row_group(i, columns=["contig_len", "is_default_variant"])
            total += pc.sum(pc.filter(t.column("contig_len"), t.column("is_default_variant"))).as_py() or 0
    return total


def stage_contigs(root: Path, stage: str) -> int:
    """Default-variant contigs stored by `stage` (card B-66): counted from `is_default_variant` in the stage's
    `contig_index` files listed in its ingest run record (an explicit list, AGENTS §3.9; contigs another stage
    stored are absent, DEC-26), one row group at a time."""
    rec = json.loads((Path(root) / "runs" / f"stage={stage}" / "ingest.json").read_text())
    prefix = f"{store.INDEX_DIR}/stage={stage}/"
    total = 0
    for o in rec["outputs"]:
        if not o["path"].startswith(prefix):
            continue
        pf = pq.ParquetFile(catalog.resolve_stage_file(Path(root), o["path"]))
        for i in range(pf.num_row_groups):
            t = pf.read_row_group(i, columns=["is_default_variant"])
            total += pc.sum(t.column("is_default_variant")).as_py() or 0
    return int(total)


def crispr_flank_bases(root: Path, stage: str) -> int:
    """Circular wrap-flank bases that `stage`'s CRISPR scan passes to MinCED (`2 * min(crispr.CIRC_FLANK, contig_len)`
    per circular contig the stage stores, card B-53): streamed in `contig_uid` order across the explicit `contig_index`
    files of `ingest.json` (default variants: contigs another stage stored are absent, DEC-26) and the distinct contigs
    of the stage's `genome_input` (`inputs.json` when published, else `io.part_files`; a contig shared within the stage
    is counted once, DEC-27)."""
    root = Path(root)
    rec = json.loads((root / "runs" / f"stage={stage}" / "ingest.json").read_text())
    ci_prefix = f"{store.INDEX_DIR}/stage={stage}/"
    ci_files = sorted((root / o["path"] for o in rec["outputs"] if o["path"].startswith(ci_prefix)), key=io.part_key)
    in_rec = root / "runs" / f"stage={stage}" / "inputs.json"
    if in_rec.is_file():
        gi_prefix = f"{table('genome_input').location}/stage={stage}/"
        gi_files = sorted((root / o["path"] for o in json.loads(in_rec.read_text())["outputs"]
                           if o["path"].startswith(gi_prefix)), key=io.part_key)
    else:
        gi_files = ncrna._genome_input_files(root, stage)
    if not ci_files or not gi_files:
        return 0
    ci_it = ((cu, n) for cu, n, default in ncrna._range_rows(ci_files, ["contig_uid", "contig_len", "is_default_variant"])
             if default)
    cur = next(ci_it, None)
    total = 0
    for cu, circular, _ in ncrna._distinct(ncrna._range_rows(gi_files, ["contig_uid", "is_circular", "genome_uid"])):
        if not circular:
            continue
        while cur is not None and cur[0] < cu:
            cur = next(ci_it, None)
        if cur is not None and cur[0] == cu:
            total += 2 * min(crispr.CIRC_FLANK, int(cur[1]))
    return total


def crispr_refusal(prof: Profile, b: Build, root: Path, step: Step) -> str | None:
    """Why a CRISPR step may not start (cards E-12, E-15, B-53, B-66), or None: its estimate in one process (the bases
    MinCED scans — stored genome bases plus circular wrap-flank bases — at `CRISPR_CPU_S_PER_GBP`, times
    `CRISPR_NEAR_CAS_COST` for the filtered step, plus stored contigs at `CRISPR_CPU_S_PER_K_CONTIGS`) is above
    `SHARD_MARGIN` of the budget, and the step has no shards."""
    bases = stage_bases(root, b.stage)
    flank = crispr_flank_bases(root, b.stage)
    contigs = stage_contigs(root, b.stage)
    scanned = bases + flank
    near = step.check == "crispr-cas"
    est = crispr_cpu_min(bases, flank, contigs=contigs, near_cas=near)
    if est <= SHARD_MARGIN * prof.cpu_min_per_process:
        return None
    rate = (f"{CRISPR_CPU_S_PER_GBP} CPU-seconds per Gbp scanned, fitted in "
            f"planning/measurements/2026-11-17_crispr_genecall_estimates.md (card B-53)"
            + (f", times {CRISPR_NEAR_CAS_COST} for MinCED at 2 repeats and the filter (cards E-15, B-53)" if near else "")
            + f", plus {CRISPR_CPU_S_PER_K_CONTIGS} CPU-seconds per 1,000 stored contigs (card B-66)")
    what = (f"{scanned:,} scanned bases ({bases:,} stored genome bases + {flank:,} circular wrap-flank bases)"
            if flank else f"{bases:,} genome bases")
    if contigs:
        what = f"{what} across {contigs:,} stored contigs"
    return (f"the CRISPR step over {what} is estimated at {est:,.1f} CPU-minutes in one process "
            f"({rate}), over {SHARD_MARGIN:.0%} of the profile's cpu_min_per_process of {prof.cpu_min_per_process} "
            "(AGENTS §7.2), and it has no shards: split the stage, or shard the step in a new card")


def _ncrna_sharded(prof: Profile, b: Build, root: Path, step: Step) -> bool:
    """Whether the ncRNA scan runs in shards: its estimate in one process exceeds `SHARD_MARGIN` of the budget, or
    an earlier call planned it in shards (its plan is published)."""
    prod = step.name.removeprefix("ncrna-")
    if ncrna.find_plan(root, b.stage, prod) is not None:  # the `ncrna_scan` artifact, or where card E-07 put it
        return True
    bases = stage_bases(root, b.stage)
    ms = ncrna_set_arg(b)
    est = ncrna_cpu_min(bases, ms)
    if est <= SHARD_MARGIN * prof.cpu_min_per_process:
        return False
    _say(f"{b.stage}.{step.name}: the scan of {bases:,} genome bases is estimated at {est:,.1f} CPU-minutes in one "
         f"process ({ncrna_rate(ms):.1f} CPU-hours per 10 Gbp for the set {ncrna.set_version(ms)}: "
         f"{NCRNA_CPU_H_PER_10GBP} for prok1, derived in planning/measurements/2026-11-11_ncrna_producer.md, times the "
         f"set's relative cost), over {SHARD_MARGIN:.0%} of the profile's cpu_min_per_process of "
         f"{prof.cpu_min_per_process} (AGENTS §7.2); it runs in shards of at most {ncrna_shard_bases(prof, ms):,} "
         "bases, one step each")
    return True


def ncrna_scan_steps(prof: Profile, b: Build, step: Step, n_shards: int | None, cpus: int,
                     seq_stages: Sequence[str] = ()) -> list[Step]:
    """The steps of the ncRNA scan `step` in shards: its plan (with its own scratch), then (once the plan is
    published and `n_shards` known) one step per shard, each scanning with `cpus` threads and reading the sequences
    of `seq_stages`, then the merge under the step's own name, so its run record is the scan's."""
    root, tmp = str(Path(b.root).resolve()), str(scratch_of(prof, b))

    def nc(action: str, *extra: str) -> tuple[str, ...]:
        return ("stage", "ncrna", action, "--root", root, "--gene-call-version", b.gene_call_version, "--stage",
                b.stage, "--cm", str(Path(b.ncrna_cm).resolve()), "--ncrna-set", ncrna_set_arg(b), *extra)

    mine = str(Path(tmp) / f"{b.stage}.{step.name}.plan")
    limit = ncrna_shard_bases(prof, ncrna_set_arg(b))  # cut at the rate of the set scanned (card E-09)
    plan = Step(b.stage, f"{step.name}.plan", nc("plan", "--scan-bases", str(limit), "--tmp", mine), scratch=mine)
    if n_shards is None:
        return [plan]
    seq = ("--seq-stages", ",".join(seq_stages)) if seq_stages else ()
    return [plan,
            *(Step(b.stage, f"{step.name}.shard-{k:05d}", nc("shard", "--shard", str(k), "--cpus", str(cpus),
                                                             "--tmp", tmp, *seq)) for k in range(n_shards)),
            Step(b.stage, step.name, nc("merge", "--tmp", tmp))]


def _ncrna_in_shards(prof: Profile, b: Build, root: Path, step: Step, one: Callable[[Step], int | None],
                     hook: Hook | None, jobs: int, cpus: int, run: Runner | None,
                     allow: Callable[[int], int]) -> int | None:
    """The ncRNA scan `step` as its plan step, its shard steps (up to `jobs` at once, `cpus` threads each, within the
    allowance of the hour, `_run_shards`) and its merge step (`ncrna_scan_steps`), as `_scan_in_shards` runs a domain
    scan; a shard whose scratch runs are lost is scanned again first (`_rescan_lost_ncrna`). The shards' scratch runs
    are removed once the merge is published."""
    prod = step.name.removeprefix("ncrna-")
    first = ncrna_scan_steps(prof, b, step, None, cpus)[0]
    code = one(first)
    if code is not None:
        return code
    if hook is not None:
        hook(f"after:{first.name}")
    shards = len(ncrna.read_plan(root, b.stage, prod)["shards"])
    seq = [b.stage, *(s for s in store.stages_on_disk(root) if s != b.stage)]
    subs = ncrna_scan_steps(prof, b, step, shards, cpus, seq)
    if run is None:
        run = _process_runner(_profile_file(prof, scratch_of(prof, b)))
    code = _run_shards(prof, root, step, subs[1:-1], jobs, cpus, run, hook, allow)
    if code is not None:
        return code
    code = _rescan_lost_ncrna(prof, b, root, step, subs[1:-1], jobs, cpus, seq, hook, allow)
    if code is not None:
        return code
    code = one(subs[-1])  # the merge; its hook is the scan step's, after this returns
    if code is not None:
        return code
    shutil.rmtree(ncrna.run_paths(scratch_of(prof, b), root, b.stage, prod, 0)[0].parent, ignore_errors=True)
    return None


def _rescan_lost_ncrna(prof: Profile, b: Build, root: Path, scan: Step, shards: list[Step], jobs: int, cpus: int,
                       seq: Sequence[str], hook: Hook | None, allow: Callable[[int], int]) -> int | None:
    """Before the ncRNA merge: each shard whose scratch runs are missing or fail the sha256 its published record holds
    is scanned again into scratch (`python -m biobox.l1.ncrna rescan`), as `_rescan_lost` does for a domain scan."""
    prod = scan.name.removeprefix("ncrna-")
    scratch = scratch_of(prof, b)
    todo = []
    for k, s in enumerate(shards):
        why = ncrna.run_problem(root, b.stage, prod, k, scratch)
        if why is None:
            continue
        _say(f"{b.stage}.{s.name}: its run record exists, but its runs in {scratch} {why}; scanning it again into "
             f"scratch (its published record stays; the new runs must reproduce it)")
        todo.append(Step(b.stage, f"{s.name}.rescan",
                         ("rescan", "--root", str(root), "--stage", b.stage, "--cm", str(Path(b.ncrna_cm).resolve()),
                          "--ncrna-set", ncrna_set_arg(b), "--shard", str(k), "--cpus", str(cpus), "--tmp",
                          str(scratch), "--seq-stages", ",".join(seq)), module="biobox.l1.ncrna"))
    if not todo:
        return None
    code = _launch(prof, root, todo, jobs, cpus, _rescan_process, hook, allow)
    if code is not None and code != runstep.EXIT_STOP:
        _say(f"{b.stage}.{scan.name}: a shard could not be scanned again to its record (above); the merge does not "
             f"run. A record whose rescan differs is not the scan of these inputs: tell the PI")
    return code


def _rescan_process(prof: Profile, root: Path, stage: str, step: str, cmd: Sequence[str], *, threads: int) -> int:
    """Run a shard rescan `cmd` (a Runner, `_rescan_lost`) as its own process in this process's group, under the
    memory cap and nice a `run-step` would give it (`runstep.memory_cap`, `runstep.build_argv`), with `threads` in
    the thread variables. It is not a run-step: it publishes nothing. A signal gives 128 + its number."""
    try:
        cap = runstep.memory_cap(prof.mem_scope, require=prof.require_mem_cap)
    except runstep.NoCap as e:
        _say(f"not scanning {stage}.{step} again: {e}")
        return runstep.EXIT_REFUSED
    argv = runstep.build_argv(list(cmd), prof.nice_monolithic, prof.mem_scope,
                              inherited=cap if cap["how"] == "inherited" else None)
    env = dict(os.environ, BIOBOX_THREADS=str(threads), **{v: str(threads) for v in runstep.THREAD_VARS})
    code = subprocess.run(argv, env=env, check=False).returncode
    return code if code >= 0 else 128 - code


def _profile_file(prof: Profile, scratch: Path) -> Path:
    """The profile as a YAML file in scratch, named by its sha256, for the shards' `bio-box run-step`
    processes (`profile.load` reads it back to the same values)."""
    data = yaml.safe_dump(dataclasses.asdict(prof), sort_keys=True).encode()
    path = Path(scratch) / f"build-stage-profile-{hashlib.sha256(data).hexdigest()[:16]}.yaml"
    if not path.is_file() or path.read_bytes() != data:
        # one temporary name per thread: gene-call batches launched at once each write it (card B-50)
        tmp = path.with_name(f".{path.name}.tmp-{os.getpid()}-{threading.get_ident()}")
        tmp.write_bytes(data)
        os.replace(tmp, path)
    return path


def _process_runner(profile_file: Path) -> Runner:
    """A shard runner with `runstep.run_step`'s signature that runs the step as its own `bio-box run-step`
    process in this process's group and waits for it; a process ended by a signal gives 128 + its number."""

    def run(prof: Profile, root: Path, stage: str, step: str, cmd: Sequence[str], *, threads: int) -> int:
        argv = [sys.executable, "-m", "biobox.cli", "run-step", "--profile", str(profile_file), "--root", str(root),
                "--stage", stage, "--step", step, "--threads", str(threads), "--", *cmd]
        code = subprocess.run(argv, check=False).returncode
        return code if code >= 0 else 128 - code

    return run


def _intent(root: Path, step: Step) -> Path:
    return root / "runs" / f"stage={step.run_stage}" / f"{step.name}.publishing.json"


def _run_shards(prof: Profile, root: Path, scan: Step, shards: list[Step], jobs: int, cpus: int, run: Runner,
                hook: Hook | None, allow: Callable[[int], int]) -> int | None:
    """Run the shard steps without a run record, up to `jobs` at once (module docstring); return None when
    every shard has its record, else the failed shard's code or 75 for STOP. A shard with a record and no
    intent file is passed over (its hook is called)."""
    todo = []
    for s in shards:
        if _record(root, s).exists() and not _intent(root, s).exists():
            if hook is not None:
                hook(f"after:{s.name}")
        else:
            todo.append(s)
    if not todo:
        return None
    return _launch(prof, root, todo, jobs, cpus, run, hook, allow)


def _launch(prof: Profile, root: Path, todo: list[Step], jobs: int, cpus: int, run: Runner,
            hook: Hook | None, allow: Callable[[int], int]) -> int | None:
    """Start the steps of `todo` in order, at most `jobs` running at once, each in a thread that calls `run`
    and puts its result on a queue; wait on the queue (never poll). Before each launch the allowance is read
    again (`allow()`, card C-12): a step is launched only while the steps running and it, at `cpus` threads each,
    fit it; else the launch is held (`hold:<step>` to `hook`), and the queue is waited on with a timeout of
    `RECHECK_S` seconds, after which, or after a step ends, the allowance is read again. A `STOP` file before a
    launch, a step that does not exit 0, or an exception (from a step or `hook`) stops launches; the steps
    running are waited for in every case. An exception is raised again after that."""
    done: queue.SimpleQueue = queue.SimpleQueue()

    def work(k: int, s: Step) -> None:
        try:
            res: int | BaseException = run(prof, root, s.run_stage, s.name,
                                           [sys.executable, "-m", s.module, *s.argv], threads=cpus)
        except BaseException as e:  # handed to the main thread, which raises it once the others have ended
            res = e
        done.put((k, s, res))

    pending = list(enumerate(todo))
    running, failed, error, stopped = 0, {}, None, False
    said = None  # the allowance last named in a hold message
    try:
        while True:
            held = False
            while pending and running < jobs and not (failed or stopped or error is not None):
                if (root / "STOP").exists():
                    _say(f"{root / 'STOP'} exists; launching no more shards, waiting for the {running} running")
                    stopped = True
                    break
                k, s = pending[0]
                a = allow(cpus)
                if (running + 1) * cpus > a:
                    held = True
                    if a != said:
                        _say(f"{s.run_stage}.{s.name} needs {cpus} threads beside the {running * cpus} in flight, but "
                             f"run-step allows {a} now; holding it, checking again when a shard ends or every "
                             f"{RECHECK_S:g} s")
                        said = a
                    if hook is not None:
                        hook(f"hold:{s.name}")
                    break
                said = None
                pending.pop(0)
                threading.Thread(target=work, args=(k, s), name=f"build-stage {s.name}").start()
                running += 1
            if not running and not held:
                break
            try:  # until a step's run-step has exited; while a launch is held, at most RECHECK_S seconds
                k, s, res = done.get(timeout=RECHECK_S if held else None)
            except queue.Empty:
                continue
            running -= 1
            if isinstance(res, BaseException):
                error = res if error is None else error
                _say(f"{s.run_stage}.{s.name} raised {res!r}; launching no more shards, waiting for the "
                     f"{running} running")
            elif res != 0:
                failed[k] = res
                _say(f"{s.run_stage}.{s.name} exited {res}; launching no more shards, waiting for the {running} "
                     f"running; the next call runs the shards without a run record"
                     + ("" if s.module == "biobox.cli" else " and scans again each shard whose run is not in scratch"))
            elif hook is not None:
                hook(f"after:{s.name}")
    except BaseException:
        while running:
            done.get()
            running -= 1
        raise
    if error is not None:
        raise error
    if failed:
        return failed[min(failed)]
    return runstep.EXIT_STOP if stopped else None


# --- gene calling in batches (card B-48) ---------------------------------------------------------------------


def _genecall(prof: Profile, b: Build, root: Path, step: Step, one: Callable[[Step], int | None], hook: Hook | None,
              jobs: int, cpus: int, batch_run: Runner | None, allow: Callable[[int], int]) -> int | None:
    """The gene-call step (module docstring, "Gene calling in batches"): passed over when recorded; else estimated
    from the stage's inputs (`genecall.plan`, said in one line), run in one process as before card B-48 (the same
    argv) within `SHARD_MARGIN` of the budget, refused (exit 2) when batches cannot hold it, else in batches."""
    gc = with_seq_stages(step, root, b.stage)
    if _record(root, step).exists() and not _intent(root, step).exists():
        return one(gc)  # run-step passes over a recorded step, as before
    seq = gc.argv[gc.argv.index("--seq-stages") + 1].split(",")
    budget = prof.cpu_min_per_process
    margin = SHARD_MARGIN * budget
    try:
        published = genecall.published_plan(root, b.stage)
    except ValueError as e:
        _say(f"refused before {b.stage}.genecall: {e}")
        return runstep.EXIT_REFUSED
    if published is not None:  # card B-50: an earlier call published the plan; resume it, never plan again
        plan = published[1]
        if plan["gene_call_version"] != b.gene_call_version:
            _say(f"refused before {b.stage}.genecall: its published plan ({genecall.plan_record_rel(b.stage)}) is of "
                 f"gene-call version {plan['gene_call_version']}, not {b.gene_call_version}")
            return runstep.EXIT_REFUSED
        if genecall.plan_genecall_mode(plan) != b.genecall_mode:
            _say(f"refused before {b.stage}.genecall: its published plan ({genecall.plan_record_rel(b.stage)}) is of "
                 f"genecall_mode {genecall.plan_genecall_mode(plan)}, not {b.genecall_mode}")
            return runstep.EXIT_REFUSED
        _say(f"{b.stage}.genecall: resuming the plan published in {genecall.plan_record_rel(b.stage)}: "
             f"{len(plan['batches'])} batches, {plan['estimate_cpu_min']:,.1f} CPU-minutes in one process")
        why = genecall_refusal(prof, plan)
        if why is not None:
            _say(f"refused before {b.stage}.genecall: {why}")
            return runstep.EXIT_REFUSED
        return _genecall_in_batches(prof, b, root, plan, one, hook, jobs, cpus, batch_run, allow)
    try:
        plan = genecall.plan(root, b.stage, version=b.gene_call_version, seq_stages=seq, batch_cpu_min=margin,
                             tmp=scratch_of(prof, b), genecall_mode=b.genecall_mode)
    except (FileNotFoundError, KeyError, ValueError) as e:
        _say(f"refused before {b.stage}.genecall: its estimate cannot be made: {e}")
        return runstep.EXIT_REFUSED
    head = (f"{b.stage}.genecall: {plan['genomes']:,} genomes ({plan['genomes_not_called']:,} not called: every contig "
            f"owned elsewhere, DEC-26, DEC-27), {plan['bases_called']:,} of their {plan['bases']:,} bases to call, "
            f"estimated at {plan['estimate_cpu_min']:,.1f} "
            f"CPU-minutes in one process (rates by mode and topology measured on wilkcomp02, 2026-11-15, card B-48)")
    if plan["estimate_cpu_min"] <= margin:
        _say(f"{head}: within {SHARD_MARGIN:.0%} of the profile's cpu_min_per_process of {budget}; one process")
        return one(gc)
    why = genecall_refusal(prof, plan)
    if why is not None:
        _say(f"{head}; refused before {b.stage}.genecall: {why}")
        return runstep.EXIT_REFUSED
    fill = genecall_jobs(b)
    n = genecall_fill(plan["estimate_cpu_min"], fill, plan["genomes"] - plan["genomes_not_called"])
    if n > len(plan["batches"]):  # card B-88: cut into the J batches that run at once, each still within the margin
        try:
            filled = genecall.plan(root, b.stage, version=b.gene_call_version, seq_stages=seq, batch_cpu_min=margin,
                                   batches=n, tmp=scratch_of(prof, b), genecall_mode=b.genecall_mode)
        except (FileNotFoundError, KeyError, ValueError) as e:
            _say(f"refused before {b.stage}.genecall: its estimate cannot be made: {e}")
            return runstep.EXIT_REFUSED
        if max(x["estimate_cpu_min"] for x in filled["batches"]) <= margin:
            _say(f"{b.stage}.genecall: cut into {n} batches, not the {len(plan['batches'])} the margin needs, so that "
                 f"the --scan-jobs {fill} batches that run at once fill the host (card B-88; never below "
                 f"{genecall_batch_floor_cpu_min():,.1f} CPU-minutes a batch on average)")
            plan = filled
    _say(f"{head}, over {SHARD_MARGIN:.0%} of the profile's cpu_min_per_process of {budget} (AGENTS §7.2); it runs in "
         f"{len(plan['batches'])} batches of whole genomes in genome_uid order: "
         + "; ".join(f"batch {x['batch']} {x['genomes']:,} genomes, {x['estimate_cpu_min']:,.1f} CPU-minutes"
                     for x in plan["batches"])
         + f"; then the merge, {plan['merge_estimate_cpu_min']:,.1f} CPU-minutes (estimates)")
    return _genecall_in_batches(prof, b, root, plan, one, hook, jobs, cpus, batch_run, allow)


# Card B-88: the share of a gene-call batch its own process's cost (`genecall.PROCESS_S`, 15 s, an *estimate*) may be
# at most when a plan is cut to fill J: the floor of a batch is PROCESS_S / 0.05 = 300 CPU-s = 5.0 CPU-minutes
# (*derived*).
GENECALL_FIXED_SHARE = 0.05


def genecall_batch_floor_cpu_min() -> float:
    """The least average batch a plan is cut to when it fills J (card B-88): `genecall.PROCESS_S` at most
    `GENECALL_FIXED_SHARE` of it, in CPU-minutes."""
    return genecall.PROCESS_S / GENECALL_FIXED_SHARE / 60


def genecall_jobs(b: Build) -> int:
    """J, the gene-call batches a plan over the margin is cut to fill (card B-88): the configured `--scan-jobs`, else 1
    (card B-48's plan, unchanged). Never the allowance of the hour, which the load of the host moves: the plan, which is
    published and resumed (card B-50), depends only on the inputs and the stated parameters."""
    return max(1, b.scan_jobs) if b.scan_jobs is not None else 1


def genecall_fill(estimate_cpu_min: float, jobs: int, called: int) -> int:
    """The batches a plan of `estimate_cpu_min` (one process) is cut into to fill `jobs` (card B-88): the batch size
    estimate / J, never below `genecall_batch_floor_cpu_min()`, so min(J, estimate // floor); at most the `called`
    genomes; at least 1. `_genecall` takes it only when it is more batches than the margin needs and every batch of
    that cut fits the margin."""
    return max(1, min(jobs, int(estimate_cpu_min // genecall_batch_floor_cpu_min()), called))


def genecall_refusal(prof: Profile, plan: dict) -> str | None:
    """Why a stage over the margin in one process cannot be called in batches (card B-48), or None: a batch holds whole
    genomes (single mode trains on all of a genome's contigs), so a genome estimated over `SHARD_MARGIN` of the budget
    alone has no batch that fits; and the merge, one process over every gene, has no batches either."""
    margin = SHARD_MARGIN * prof.cpu_min_per_process
    big = plan["largest_genome"]
    over = [x for x in plan["batches"] if x["estimate_cpu_min"] > margin]
    if over:
        return (f"genome {big['genome_uid']} alone is estimated at {big['estimate_cpu_min']:,.1f} CPU-minutes, and batch "
                f"{over[0]['batch']} at {over[0]['estimate_cpu_min']:,.1f}, over {SHARD_MARGIN:.0%} of the profile's "
                f"cpu_min_per_process of {prof.cpu_min_per_process}: a genome is called whole in one process (single "
                f"mode trains on all its contigs), so no batch of card B-48 fits it (AGENTS §7.2)")
    if plan["merge_estimate_cpu_min"] > margin:
        return (f"the merge of the batches is estimated at {plan['merge_estimate_cpu_min']:,.1f} CPU-minutes "
                f"({plan['genes_expected']:,.0f} genes expected), over {SHARD_MARGIN:.0%} of the profile's "
                f"cpu_min_per_process of {prof.cpu_min_per_process}, and it is one process (card B-48)")
    return None


def genecall_steps(prof: Profile, b: Build, plan_path: Path, n: int, cpus: int) -> list[Step]:
    """The steps of gene calling in batches, each a run-step of the stage (card B-50): `genecall.plan` (`bio-box stage
    genecall plan --plan P`: publishes the plan file as its record, with its own scratch directory), `genecall.batch-<j>`
    for each of the plan's `n` batches (`... batch`, `cpus` workers each, `_batch_process`), then the merge under the
    step name `genecall` (`... merge`, its own scratch directory), so its run record is the step's."""
    root, tmp = str(Path(b.root).resolve()), str(scratch_of(prof, b))

    def gc(action: str, *extra: str) -> tuple[str, ...]:
        return ("stage", "genecall", action, "--root", root, "--gene-call-version", b.gene_call_version, "--stage",
                b.stage, "--plan", str(plan_path), *extra)

    mine, planning = str(Path(tmp) / f"{b.stage}.genecall"), str(Path(tmp) / f"{b.stage}.genecall.plan")
    return [Step(b.stage, "genecall.plan", gc("plan", "--tmp", planning), scratch=planning),
            *(Step(b.stage, f"genecall.{genecall.batch_name(j)}", gc("batch", "--batch", str(j), "--workers", str(cpus)))
              for j in range(n)),
            Step(b.stage, "genecall", gc("merge", "--tmp", mine), scratch=mine)]


def _batch_process(prof: Profile, root: Path, stage: str, step: str, cmd: Sequence[str], *, threads: int) -> int:
    """Run a gene-call batch `cmd` (a Runner, `_launch`) as its own `bio-box run-step` process in this process's group
    (card B-50, `_process_runner`, as ingest's batches run): run-step gives it its memory cap, nice and `threads`, and
    publishes its record with a run record `runs/stage=<S>/<step>.json`. A signal gives 128 + its number."""
    Path(prof.tmp).mkdir(parents=True, exist_ok=True)
    return _process_runner(_profile_file(prof, Path(prof.tmp)))(prof, root, stage, step, cmd, threads=threads)


def _genecall_in_batches(prof: Profile, b: Build, root: Path, plan: dict, one: Callable[[Step], int | None],
                         hook: Hook | None, jobs: int, cpus: int, batch_run: Runner | None,
                         allow: Callable[[int], int]) -> int | None:
    """The plan step `genecall.plan` (`one`: it publishes the plan as its record), then the plan's batches, each its
    own run-step process (card B-50, `_batch_process`), up to `jobs` at once with `cpus` workers each within the
    allowance of the hour (`_launch`: `STOP` checked before each launch, a failed batch stops the launches), then the
    merge step `genecall` (`one`). The plan is written to its work directory (`genecall.work_dir`, under the scratch
    directory; another plan's of this stage and root is removed); a batch whose run record exists (and no intent file)
    is passed over, one whose output alone is in scratch is published from it by its step without calling again; what
    a killed batch left (a dot-named directory) is removed first, under the work directory's lock. Before the merge,
    every recorded batch whose output is not in scratch, or is not its published record, is made again
    (`_redo_lost_batches`). The work directory is removed once the merge is published. `batch_run` stands in for
    `_batch_process` (tests only)."""
    scratch = scratch_of(prof, b)
    work = genecall.work_dir(scratch, root, b.stage, plan)
    if work.parent.is_dir():
        for old in sorted(work.parent.iterdir()):
            if old != work and old.is_dir():
                _say(f"{b.stage}.genecall: removing {old}, the batches of another plan of this stage")
                shutil.rmtree(old)
    path = genecall.write_plan(plan, work)
    n = len(plan["batches"])
    steps = genecall_steps(prof, b, path, n, cpus)
    planned, batches, merge = steps[0], steps[1:-1], steps[-1]
    lock = open(work / ".lock", "a")
    try:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            _say(f"refused before {b.stage}.genecall: another build holds {work / '.lock'}")
            return runstep.EXIT_REFUSED
        for p in sorted(work.iterdir()):
            if p.name.startswith(".batch-") and p.is_dir():  # a batch killed by SIGKILL: never taken
                shutil.rmtree(p)
                _say(f"{b.stage}.genecall: removed {p}, left by a batch that was killed")
        code = one(planned)
        if code is not None:
            return code
        if hook is not None:
            hook(f"after:{planned.name}")
        todo = []
        for s in batches:
            if _record(root, s).exists() and not _intent(root, s).exists():
                _say(f"{b.stage}.{s.name}: its run record exists from an earlier call; not run again")
                if hook is not None:
                    hook(f"after:{s.name}")
            else:
                todo.append(s)
        _say(f"{b.stage}.genecall: {len(todo)} of {n} batches to run, at most {jobs} at once, {cpus} workers each; "
             f"work directory {work}")
        code = _launch(prof, root, todo, max(1, jobs), cpus, batch_run or _batch_process, hook, allow) if todo else None
        for j, s in enumerate(batches):
            rec = genecall.batch_done(work, plan, j)
            if rec is not None and s in todo:
                _say(f"{b.stage}.{s.name} done: {rec['genes']:,} genes, {rec['cpu_min']:,.2f} CPU-minutes (estimate "
                     f"{rec['estimate_cpu_min']:,.2f}), wall {rec['wall_s']:,.1f} s, peak RSS "
                     f"{rec['peak_rss_kib'] / 1024:,.1f} MiB")
        if code is not None:
            _say(f"{b.stage}.genecall: stopped before the merge (exit {code}); the batches with a run record stay "
                 "published, and the next call runs only the others")
            return code
        code = _redo_lost_batches(prof, b, root, plan, work, batches, jobs, cpus, hook, allow)
        if code is not None:
            return code
        code = one(merge)  # the merge, the run-step `genecall`; its hook is the step's, after this returns
        if code is not None:
            return code
    finally:
        lock.close()
    shutil.rmtree(work, ignore_errors=True)
    with contextlib.suppress(OSError):
        work.parent.rmdir()
    return None


def _redo_lost_batches(prof: Profile, b: Build, root: Path, plan: dict, work: Path, batches: list[Step], jobs: int,
                       cpus: int, hook: Hook | None, allow: Callable[[int], int]) -> int | None:
    """Make again every batch whose record is published but whose output in scratch is missing (a reboot clears /tmp)
    or is not its published record (card B-50): its step's command with `--check-record`, as its own process outside
    run-step (`_rescan_process`, as a scan shard's rescan; up to `jobs` at once within the allowance, `STOP` before each
    launch), `after:<step>.redo` to `hook` as each ends. The records stay as published: the batch must reproduce its
    record's counts and genome digest, else it exits 2 naming the fields and nothing after it runs. Return None when
    every batch's output is in place, else the failing code (75 for STOP)."""
    sha = hashlib.sha256((work / genecall.PLAN_FILE).read_bytes()).hexdigest()
    redo = []
    for j, s in enumerate(batches):
        published = genecall.published_batch(root, b.stage, j)
        done = genecall.batch_done(work, plan, j)
        why = ("is missing" if done is None else
               genecall.record_problem(published, genecall.batch_record(plan, sha, done)) if published else None)
        if why is None:
            continue
        _say(f"{b.stage}.{s.name}: its record is published, but its output in {work} {why}; making it again into "
             "scratch (its published record stays; the batch must reproduce it)")
        if done is not None:
            shutil.rmtree(work / genecall.batch_name(j))
        redo.append(dataclasses.replace(s, name=f"{s.name}.redo", argv=(*s.argv, "--check-record")))
    if not redo:
        return None
    code = _launch(prof, root, redo, max(1, jobs), cpus, _rescan_process, hook, allow)
    if code is not None and code != runstep.EXIT_STOP:
        _say(f"{b.stage}.genecall: a batch could not be made again to its published record (above); the merge does not "
             "run. A record a batch does not reproduce is not the gene calling of these inputs: tell the PI")
    return code


# --- ingest by batch processes (card B-30) -------------------------------------------------------------------


def _batched(prof: Profile, b: Build, root: Path) -> bool:
    """Whether ingest runs as batch processes: an earlier call published a pass-1 record of the stage, or its
    estimate in one process exceeds `SHARD_MARGIN` of the budget (as a scan is sharded). The estimate (card B-52) is
    the stage's bytes of FASTA less the bases another stage already holds (`held_bases`: the inputs step has published
    the stage's `genome_input`), and is said in one line either way. Card B-61: the bytes out of `.gz` objects
    (`gz_bytes`) and, with `--min-contig-len`, the bytes in records under it (`below_bytes`, counted in the read
    `object_sizes` makes) at their own rates; both are known before the step. Card B-82: a profile that sets
    `ingest_batch_above_cpu_min` (a wide host) also takes the batched path when the estimate is above it; without it
    the rule and the line said are as before."""
    if (root / store.plan_dir(b.stage) / "pass1-00000.json").exists():
        return True
    sizes = object_sizes(b.objects, b.min_contig_len)
    n, gz = sum(f for _, _, f in sizes), gz_bytes(sizes)
    below = below_bytes(b.objects, b.min_contig_len)
    held = held_bases(root, b.stage, scratch_of(prof, b))
    est = ingest_cpu_min(n, held, gz_bytes=gz, below_bytes=below)
    more = "".join([f", {gz:,} of them out of .gz objects" if gz else "",
                    f", {below:,} of them in records under --min-contig-len {b.min_contig_len}"
                    if b.min_contig_len is not None else ""])
    said = (f"{b.stage}.ingest: {n:,} bytes of FASTA, {held:,} bases of them in contigs another stage holds{more}, "
            f"are estimated at {est:,.1f} CPU-minutes in one process ({_ingest_rate()})")
    above = getattr(prof, "ingest_batch_above_cpu_min", None)
    within = f"within {SHARD_MARGIN:.0%} of the profile's cpu_min_per_process of {prof.cpu_min_per_process}"
    steps = "it runs as pass-1 shards of at most {} bytes of file, a plan, one step per batch and a merge"
    if est > SHARD_MARGIN * prof.cpu_min_per_process:
        _say(f"{said}, over {SHARD_MARGIN:.0%} of the profile's cpu_min_per_process of {prof.cpu_min_per_process} "
             f"(AGENTS §7.2); {steps.format(f'{pass1_bytes(prof, b, root):,}')}")
        return True
    if above is None:
        _say(f"{said}, {within}")
        return False
    if est <= above:
        _say(f"{said}, {within} and not over the profile's ingest_batch_above_cpu_min of {above} (card B-82)")
        return False
    _say(f"{said}, {within} but over the profile's ingest_batch_above_cpu_min of {above} (card B-82: a wide host); "
         f"{steps.format(f'{pass1_bytes(prof, b, root):,}')}")
    return True


def pass1_bytes(prof: Profile, b: Build, root: Path) -> int:
    """Bytes of source file per pass-1 shard: the published pass-1 records' (an earlier call cut them), else what
    fits `SHARD_MARGIN` of the budget at the fitted rate (`INGEST_CPU_MIN` per `INGEST_BP` bytes of FASTA, after
    the `INGEST_FIXED_CPU_MIN` every process pays to start), every byte counted as stored (a pass-1 shard stores
    nothing, so this errs high; card B-52), in bytes on disk at the stage's ratio of FASTA bytes to bytes on disk; at
    least one. A pure function of the inputs and the profile. Card B-61: a byte is priced as `ingest_cpu_min` prices
    the stage's bytes on average, the bytes out of `.gz` objects and those in records under `--min-contig-len` at
    their own rates (still as though the rest were stored); a stage of plain FASTA without a least length is cut as
    before, byte for byte."""
    if (root / store.plan_dir(b.stage) / "pass1-00000.json").exists():
        return store.read_pass1(root, b.stage, 0)["pass1_bytes"]
    sizes = object_sizes(b.objects, b.min_contig_len)
    return _pass1_bytes(prof, sum(d for _, d, _ in sizes), sum(f for _, _, f in sizes), gz_bytes(sizes),
                        below_bytes(b.objects, b.min_contig_len))


def _pass1_bytes(prof: Profile, on_disk: int, fasta: int, gz: int = 0, below: int = 0) -> int:
    """`pass1_bytes` from the stage's bytes on disk and of FASTA, of FASTA out of `.gz` objects and in records under
    the least length.

    Card B-82: when the profile sets `ingest_batch_above_cpu_min` (a wide host), the cut is the stage's bytes on disk
    over the profile's thread cap (`min(max_threads_day, max_threads_night)`, a pure function of the profile, never of
    the hour), so that about as many one-thread pass-1 processes as the host has threads run at once; never above
    the cut above (the margin), and never below the bytes priced at the fixed costs of the batched path, the plan and
    the merge together (`plan_merge`: 0.254 + 0.876 = 1.130 CPU-minutes, *measured*, wilkcomp02, 2026-11-23,
    planning/measurements/2026-11-23_stage_SPX1/steps.tsv), so that no pass-1 process does less work than the path
    adds. Without the field the cut is as before, byte for byte."""
    ratio = max(1.0, fasta / on_disk) if on_disk else 1.0
    per_shard = SHARD_MARGIN * prof.cpu_min_per_process - INGEST_FIXED_CPU_MIN
    wide_host = getattr(prof, "ingest_batch_above_cpu_min", None) is not None  # callers may pass the budget alone
    if not gz and not below:
        cut = max(1, int(per_shard * INGEST_BP / INGEST_CPU_MIN / ratio))
        per_byte = INGEST_CPU_MIN / INGEST_BP  # CPU-min per byte of FASTA
    else:
        per_byte = (ingest_cpu_min(fasta, gz_bytes=gz, below_bytes=below) - INGEST_FIXED_CPU_MIN) / fasta  # CPU-min
        cut = max(1, int(per_shard / per_byte / ratio))
    if not wide_host:
        return cut
    plan_merge = 0.254 + 0.876  # card B-82: SPX1's ingest.plan and ingest (merge) records, CPU-minutes (measured)
    floor = math.ceil(plan_merge / per_byte / ratio)
    wide = math.ceil(on_disk / min(prof.max_threads_day, prof.max_threads_night))
    return max(1, min(cut, max(wide, floor)))


def ingest_steps(prof: Profile, b: Build, n_pass1: int, per_shard: int, n_batches: int | None) -> list[Step]:
    """The steps of ingest in batch processes: `ingest.pass1-<k>` for each pass-1 shard, `ingest.plan`, then (once
    the plan is published and `n_batches` known) `ingest.batch-<j>` for each batch and the merge under the step
    name `ingest`, so its run record is the ingest's. Every one is a one-thread process with its own scratch
    directory, `<scratch>/<stage>.<step>`, as `--tmp` (card C-13); the pass-1 runs and the decision table they
    pass on to each other are in `<scratch>` itself (`--runs-tmp`), as a scan's shard runs are."""
    root, tmp, objs = str(Path(b.root).resolve()), str(scratch_of(prof, b)), str(Path(b.objects).resolve())

    def ig(name: str, action: str, *extra: str) -> Step:
        mine = str(Path(tmp) / f"{b.stage}.{name}")
        return Step(b.stage, name, ("stage", "ingest", action, "--root", root, "--gene-call-version",
                                    b.gene_call_version, "--stage", b.stage, "--objects", objs, "--tmp", mine,
                                    "--runs-tmp", tmp, *extra), scratch=mine)

    first = [*(ig(f"ingest.pass1-{k:05d}", "pass1", "--shard", str(k), "--pass1-bytes", str(per_shard),
                  *_shard_bases(b), *_min_contig_len(b)) for k in range(n_pass1)),
             ig("ingest.plan", "plan", *_shard_bases(b), *_min_contig_len(b))]
    if n_batches is None:
        return first
    return [*first, *(ig(f"ingest.batch-{j:04d}", "batch", "--batch", str(j)) for j in range(n_batches)),
            ig("ingest", "merge")]


def _own_scratch(run: Runner, todo: list[Step]) -> Runner:
    """`run` around steps launched by `_launch`, each given a fresh own scratch directory before it runs and having
    it removed once it exits 0, as `one` does for a step (card C-13)."""
    mine = {s.name: s for s in todo if s.scratch is not None}

    def wrapped(prof: Profile, root: Path, stage: str, step: str, cmd: Sequence[str], *, threads: int) -> int:
        s = mine.get(step)
        if s is not None:
            _fresh_scratch(s)
        code = run(prof, root, stage, step, cmd, threads=threads)
        if s is not None and code == 0:
            shutil.rmtree(s.scratch, ignore_errors=True)
        return code

    return wrapped


def _ingest_in_batches(prof: Profile, b: Build, root: Path, one: Callable[[Step], int | None], hook: Hook | None,
                       jobs: int, run: Runner | None, allow: Callable[[int], int]) -> int | None:
    """Ingest as its pass-1 steps, its plan step, its batch steps and its merge step (`ingest_steps`), each a
    `run-step` of one thread, up to `jobs` at once within the allowance of the hour (`_launch`); a call after a
    kill skips every step already published. A scratch run lost after its record was published is made again
    first (`_rescan_lost_ingest`): before the plan, the pass-1 runs; before the batches, the pass-1 runs and the
    decision table. `run` stands in for the steps' run-step processes (tests only). The scratch runs are removed
    once the merge is published."""
    from biobox.cli import _source_objects

    per_shard = pass1_bytes(prof, b, root)
    # the objects as the steps read them (`--objects`, resolved), so the pass-1 order here is theirs
    n_pass1 = len(store.pass1_shards(_source_objects(str(Path(b.objects).resolve())), per_shard))
    first = ingest_steps(prof, b, n_pass1, per_shard, None)
    plan = first[-1]
    if run is None:
        run = _process_runner(_profile_file(prof, scratch_of(prof, b)))
    jobs = max(1, jobs)
    code = _run_shards(prof, root, plan, first[:-1], jobs, 1, _own_scratch(run, first[:-1]), hook, allow)
    if code is not None:
        return code
    if not _record(root, plan).exists() or _intent(root, plan).exists():
        code = _rescan_lost_ingest(prof, b, root, jobs, hook, allow, plan=False)
        if code is not None:
            return code
    code = one(plan)
    if code is not None:
        return code
    if hook is not None:
        hook(f"after:{plan.name}")
    batches = store.read_ingest_plan(root, b.stage)["batches"]
    for j, x in enumerate(batches):
        if ingest_cpu_min(x["bases_read"]) > prof.cpu_min_per_process:
            _say(f"{b.stage}.ingest.batch-{j:04d}: warning: it reads {x['bases_read']:,} bp, estimated at "
                 f"{ingest_cpu_min(x['bases_read']):,.1f} CPU-minutes, over the budget; a batch is the objects that "
                 f"hold at most shard_bases new bases (DEC-21) and cannot be split")
    subs = ingest_steps(prof, b, n_pass1, per_shard, len(batches))
    code = _rescan_lost_ingest(prof, b, root, jobs, hook, allow, plan=True)
    if code is not None:
        return code
    code = _run_shards(prof, root, plan, subs[n_pass1 + 1:-1], jobs, 1, _own_scratch(run, subs[n_pass1 + 1:-1]), hook,
                       allow)
    if code is not None:
        return code
    code = one(subs[-1])  # the merge; its hook is the ingest step's, after this returns
    if code is not None:
        return code
    shutil.rmtree(store.ingest_runs_dir(scratch_of(prof, b), root, b.stage), ignore_errors=True)
    return None


def _rescan_lost_ingest(prof: Profile, b: Build, root: Path, jobs: int, hook: Hook | None, allow: Callable[[int], int],
                        plan: bool) -> int | None:
    """Make again the scratch runs whose record is published but which are missing or fail its sha256
    (`store.ingest_run_problems`; a reboot clears /tmp): each pass-1 run, then (with `plan`) the decision table,
    each by `python -m biobox.l0seq.store rescan` in its own process (`_rescan_process`, as a scan shard's rescan),
    `after:<step>.rescan` to `hook` as each ends. The records stay as published: a rescan must reproduce its
    record's sha256, and one that does not stops the build with an error naming the shard. Return None when
    every run is in place, else the failing code (75 for STOP)."""
    scratch = scratch_of(prof, b)
    lost = store.ingest_run_problems(root, b.stage, scratch)
    base = ("rescan", "--root", str(root), "--stage", b.stage, "--objects", str(Path(b.objects).resolve()),
            "--tmp", str(scratch))
    pass1 = [Step(b.stage, f"ingest.pass1-{k:05d}.rescan", (*base, "--pass1", str(k)), module="biobox.l0seq.store")
             for what, k, _ in lost if what == "pass1"]
    phases = [pass1, [Step(b.stage, "ingest.plan.rescan", (*base, "--plan"), module="biobox.l0seq.store")]
                     if plan and any(what == "plan" for what, _, _ in lost) else []]
    for what, k, why in lost:
        if what == "pass1" or plan:
            _say(f"{b.stage}.ingest.{'plan' if k is None else f'pass1-{k:05d}'}: its record exists, but its run in "
                 f"{scratch} {why}; making it again into scratch (its published record stays; the new run must "
                 f"reproduce it)")
    for todo in phases:
        if not todo:
            continue
        code = _launch(prof, root, todo, jobs, 1, _rescan_process, hook, allow)
        if code is not None:
            if code != runstep.EXIT_STOP:
                _say(f"{b.stage}.ingest: a scratch run could not be made again to its record (above); the steps "
                     f"after it do not run. A record whose rescan differs is not the ingest of these inputs: tell "
                     f"the PI")
            return code
    return None


# --- clustering in parts (card B-41) -------------------------------------------------------------------------


def _release_stages(b: Build, root: Path) -> list[str]:
    return list(b.stages) if b.stages is not None else catalog.release_stages(root, b.release)


def _cluster_split(prof: Profile, b: Build, root: Path, quiet: bool = False) -> bool:
    """Whether the release clusters in parts: an earlier call planned it so (its plan is published), the call forces
    it (`--cluster-parts`), or its estimate in one process exceeds `SHARD_MARGIN` of the budget (as a scan is
    sharded and ingest batched). Every stage of the release is gene-called, so the protein count is known. `quiet`:
    no log line (the gate asks it, card B-45)."""
    if (root / l2cluster.plan_dir(b.release) / f"{l2cluster.PLAN_STEP}.json").exists() or b.cluster_parts is not None:
        return True
    n, _ = release_proteins(root, _release_stages(b, root), b.gene_call_version)
    est = cluster_cpu_min(n)
    if est <= SHARD_MARGIN * prof.cpu_min_per_process:
        return False
    if quiet:
        return True
    _say(f"{b.release}.cluster: clustering {n:,} proteins is estimated at {est:,.1f} CPU-minutes in one process, over "
         f"{SHARD_MARGIN:.0%} of the profile's cpu_min_per_process of {prof.cpu_min_per_process} (AGENTS §7.2); it "
         f"runs in parts (card B-41): a plan, one step per module call, each per-query call cut into parts of at "
         f"most {SHARD_MARGIN * prof.cpu_min_per_process:g} CPU-minutes, then the tables")
    return True


def _cut_args(prof: Profile, b: Build) -> tuple[str, ...]:
    """The plan's cut as `release cluster plan|reuse` options: `--cluster-parts`, else `SHARD_MARGIN` of the budget
    per part, and the profile's `cluster_cpu_min_max` as the one-process cap when it sets one (card B-45, DEC-29)."""
    cut = (("--parts", str(b.cluster_parts)) if b.cluster_parts is not None
           else ("--part-cpu-min", repr(SHARD_MARGIN * prof.cpu_min_per_process)))
    if prof.cluster_cpu_min_max is not None:  # card B-45: a call no number of parts fits runs as one process under it
        cut += ("--one-process-cpu-min-max", repr(float(prof.cluster_cpu_min_max)))
    if b.nr50_prefilter_split:  # card B-97 (DEC-116 (2)): only when given, so the plan without it is as before
        cut += ("--nr50-prefilter-split",)
    return cut


def cluster_cut(prof: Profile, b: Build) -> dict:
    """The `cut` the plan step of this build records (`_cut_args`, as `release cluster plan` parses them): part of the
    plan an earlier release's must equal for its clustering to be taken (card B-49)."""
    return l2cluster.cut_of(b.cluster_parts, None if b.cluster_parts is not None
                            else float(repr(SHARD_MARGIN * prof.cpu_min_per_process)),
                            None if prof.cluster_cpu_min_max is None else float(prof.cluster_cpu_min_max),
                            nr50_prefilter_split=b.nr50_prefilter_split)


def _reuse_source(prof: Profile, b: Build, root: Path, step: Step) -> str | None:
    """The earlier release whose clustering the cluster step takes (card B-49, `biobox.l2.cluster` "Reuse"), or None,
    when the cluster step has no run record. None with `--no-reuse`; when the release has a cluster plan record or
    table of its own (a clustering begun is finished as before); when its stages are not all gene-called; when no
    earlier release qualifies. An attempt of the reuse step that died while publishing (its intent file) is the step
    again, from the same source. Reads the stages' protein uids when a release qualifies by its plan inputs."""
    intent = _intent(root, step)
    if intent.exists():
        argv = json.loads(intent.read_text()).get("argv", [])
        return argv[argv.index("--from") + 1] if "reuse" in argv and "--from" in argv else None
    if not b.reuse:
        return None
    try:
        src = l2cluster.reuse_source(root, b.release, b.gene_call_version, _release_stages(b, root), cluster_cut(prof, b),
                                     tmp=scratch_of(prof, b), mode=b.cluster_method)
    except FileNotFoundError:  # a stage without protein_seq files: the clustering refuses it as before
        return None
    if src is not None:
        _say(f"{b.release}.cluster: release {src} has a finished clustering whose plan equals this release's but for "
             f"its name (the same stages, protein_seq files and protein uids, MMseqs2 and cut); the cluster step copies "
             f"it, with no clustering call (card B-49). --no-reuse clusters the release instead")
    return src


def reuse_step(prof: Profile, b: Build, step: Step, source: str) -> Step:
    """The cluster step as `release cluster reuse --from <source>` (card B-49): its name stays `cluster`, so its run
    record is the clustering's and names the source in its argv; its scratch directory is the cluster step's."""
    stages = () if b.stages is None else ("--stages", ",".join(b.stages))
    cm = () if b.cluster_method == l2cluster.DEFAULT_CLUSTERING_MODE else ("--cluster-method", b.cluster_method)
    return dataclasses.replace(step, argv=(
        "release", "cluster", "reuse", "--root", str(Path(b.root).resolve()), "--gene-call-version", b.gene_call_version,
        "--release", b.release, *stages, "--from", source, *_cut_args(prof, b), *cm, "--tmp", step.scratch))


def cluster_steps(prof: Profile, b: Build) -> Callable[..., Step]:
    """A maker of the steps of clustering in parts: `make("plan")`, `make("step", name, threads)`,
    `make("finish", threads=threads)` and `make("redo", name)` (threads None: `--threads`), each `bio-box release cluster <action>` with the scratch directory
    (`--tmp`: the work directory is under it, the same for every step) and the plan's cut: `--cluster-parts`, else
    `SHARD_MARGIN` of the budget per part, and the profile's `cluster_cpu_min_max` as the one-process cap when it
    sets one (card B-45, DEC-29)."""
    root, scratch, n = str(Path(b.root).resolve()), str(scratch_of(prof, b)), threads_of(prof, b)
    stages = () if b.stages is None else ("--stages", ",".join(b.stages))
    cut = _cut_args(prof, b)
    cm = () if b.cluster_method == l2cluster.DEFAULT_CLUSTERING_MODE else ("--cluster-method", b.cluster_method)

    def cl(action: str, *extra: str) -> tuple[str, ...]:
        return ("release", "cluster", action, "--root", root, "--gene-call-version", b.gene_call_version,
                "--release", b.release, *extra, "--tmp", scratch)

    def make(action: str, name: str | None = None, threads: int | None = None) -> Step:
        if action == "plan":
            return Step(b.release, l2cluster.PLAN_STEP, cl("plan", *stages, *cut, *cm))
        if action == "finish":
            return Step(b.release, l2cluster.FINAL_STEP,
                        cl("finish", "--threads", str(n if threads is None else threads)))
        if action == "redo":
            return Step(b.release, f"{name}.redo", cl("redo", "--name", name, "--threads", str(n)))
        return Step(b.release, name, cl("step", "--name", name, "--threads", str(n if threads is None else threads)))

    return make


def _cluster_in_parts(prof: Profile, b: Build, root: Path, one: Callable[..., int | None], hook: Hook | None,
                      jobs: int, cpus: int, run: Runner | None, allow: Callable[[int], int]) -> int | None:
    """The release's clustering in parts (card B-41, `biobox.l2.cluster`): its plan step, then each module call in
    order, a per-query call as its cut step and, when cut into more than one part, its part steps (`cpus` threads
    each within the allowance of the hour, as scan shards run: up to `jobs` at once when `--scan-jobs` is given, else
    as many as the allowance admits at each launch, card A-42) and its join, each other
    call as one step; then `cluster` (the tables) under the cluster step's own name, so its run record is the
    clustering's. Every step is a `run-step` of `--threads` threads (the parts of `cpus`; card B-91: a step that runs
    alone, of `alone(name)`), so a call after a kill skips each step already published. A call that finds the plan
    published first makes again, in order, every published step whose outputs are not in scratch
    (`_redo_lost_cluster`). A join's parts are removed once it is published; the work directory once the tables are.
    `run` stands in for the parts' run-step processes (tests)."""
    make = cluster_steps(prof, b)
    scratch = scratch_of(prof, b)

    def alone(name: str, allow_: Callable[[int], int] = allow) -> int | None:
        """Card B-91: the threads of step `name`, which runs alone, both its `--threads` and its run-step's: None
        (`--threads`) without the profile's `cluster_serial_threads` or when the step is published (it is passed over
        and takes no reading), else `cluster_serial_threads` at the allowance read now (`allow_`; card B-96: a
        level's finish while both run reads what the other level's steps in flight leave)."""
        want = cluster_serial_want(prof, name)
        probe = Step(b.release, name, None)
        if want is None or (_record(root, probe).exists() and not _intent(root, probe).exists()):
            return None
        return cluster_serial_threads(prof, b, name, allow_(want))

    first = make("plan")
    if _record(root, first).exists() and not _intent(root, first).exists():
        code = _redo_lost_cluster(prof, b, root, hook, allow)
        if code is not None:
            return code
    code = one(first)
    if code is not None:
        return code
    if hook is not None:
        hook(f"after:{first.name}")
    if run is None:
        run = _process_runner(_profile_file(prof, scratch))
    plan_rec = l2cluster.read_record(root, b.release, l2cluster.PLAN_STEP)
    mode = l2cluster.plan_method(plan_rec) if plan_rec is not None else b.cluster_method
    for c in l2cluster.calls(mode):
        parts, kw = 1, {}
        if c.split:
            cut = make("step", f"{c.name}.cut")
            cut_kw: dict[str, str] = {}
            if c.shares_index and not _record(root, cut).exists():
                ci_est = l2cluster.cut_createindex_estimate(root, b.release, c, scratch)
                if ci_est is not None:
                    why = one_process_refusal(prof, b.release, cut.name, ci_est, decision=l2cluster.DEC77)
                    if why is not None:
                        _say(f"refused before {b.release}.{cut.name}: {why}")
                        return runstep.EXIT_REFUSED
                    cut_kw = {"budget_reason": DEC77_EXEMPT}
            t = alone(cut.name)
            cut = make("step", cut.name, t)
            code = one(cut, threads=t, **cut_kw)
            if code is not None:
                return code
            if hook is not None:
                hook(f"after:{cut.name}")
            rec = l2cluster.read_record(root, b.release, cut.name)
            parts = len(rec["parts"])
            if parts > 1:
                subs = [make("step", l2cluster.part_name(c.name, k), cpus) for k in range(parts)]
                code = _run_shards(prof, root, cut, subs, jobs if b.scan_jobs is not None else parts, cpus, run,
                                   hook, allow)
                if code is not None:
                    return code
            if "one_process" in rec and rec["one_process"].get("decision") == l2cluster.DEC29:
                # card B-45: no number of parts fits it; one process under the cap (DEC-29)
                why = one_process_refusal(prof, b.release, c.name, rec["one_process"]["cpu_min"])
                if why is not None and not _record(root, make("step", c.name)).exists():
                    _say(f"refused before {b.release}.{c.name}: {why}")
                    return runstep.EXIT_REFUSED
                kw = {"budget_reason": DEC29_EXEMPT}
        t = alone(c.name)
        s = make("step", c.name, t)
        code = one(s, threads=t, **kw)
        if code is not None:
            return code
        if parts > 1:
            l2cluster.clean_parts(root, b.release, c.name, scratch)
        l2cluster.clean_consumed(root, b.release, c.name, scratch)
        if hook is not None:
            hook(f"after:{s.name}")
    pruning = threading.Lock()  # card B-96: `.pruned.json` is read, added to and renamed by one level at a time

    def finish_level(level: str, fs: str, buckets: int, one_: Callable[..., int | None], run_: Runner,
                     allow_: Callable[[int], int]) -> int | None:
        """Level `level`'s finish (`fs`), its steps in order; `one_`, `run_` and `allow_` run its steps and read the
        allowance (card B-96: those of its level while both levels run at once)."""
        s = make("step", fs)
        if buckets > 1 and not (_record(root, s).exists() and not _intent(root, s).exists()):
            # card B-78b: the level in buckets: its tsv and aln steps (one thread each, one after the other), then
            # each phase's parts, one thread each, as many at once as the parts of a call take threads (within the
            # allowance)
            for pre in (l2cluster.finish_tsv_step(level), l2cluster.finish_aln_step(level)):
                tsv = make("step", pre, 1)
                code = one_(tsv)
                if code is not None:
                    return code
                if hook is not None:
                    hook(f"after:{tsv.name}")
            for phase in l2cluster.FINISH_PHASES:
                subs = [make("step", l2cluster.finish_part_step(level, phase, k), 1) for k in range(buckets)]
                code = _run_shards(prof, root, tsv, subs, max(1, min(buckets, jobs * cpus)), 1, run_, hook, allow_)
                if code is not None:
                    return code
        t = alone(fs, allow_)
        s = make("step", fs, t)
        code = one_(s, threads=t)
        if code is not None:
            return code
        with pruning:
            l2cluster.clean_consumed(root, b.release, fs, scratch)
        if hook is not None:
            hook(f"after:{s.name}")
        return None

    if not prof.cluster_finish_concurrent:
        for level, fs in zip(l2cluster.LEVELS_IN_ORDER, l2cluster.FINISH_LEVEL_STEPS):  # DEC-77 (4): NR90, then NR50
            try:
                buckets = l2cluster.finish_k(root, b.release, level)
            except ValueError as e:  # card B-78b: no bucket count fits the part budget
                _say(f"refused before {b.release}.{fs}: {e}")
                return runstep.EXIT_REFUSED
            code = finish_level(level, fs, buckets, one, run, allow)
            if code is not None:
                return code
    else:
        ks = {}
        for level, fs in zip(l2cluster.LEVELS_IN_ORDER, l2cluster.FINISH_LEVEL_STEPS):
            try:  # card B-96: both levels' bucket counts before either starts, so a refusal leaves neither half done
                ks[level] = l2cluster.finish_k(root, b.release, level)
            except ValueError as e:  # card B-78b: no bucket count fits the part budget
                _say(f"refused before {b.release}.{fs}: {e}")
                return runstep.EXIT_REFUSED
        code = _finish_levels_at_once(root, b.release, threads_of(prof, b), one, run, allow, hook,
                                      lambda level, fs, o, r, a: finish_level(level, fs, ks[level], o, r, a))
        if code is not None:
            return code
    t = alone(l2cluster.FINAL_STEP)
    code = one(make("finish", threads=t), threads=t)  # its hook is the cluster step's, after this returns
    if code is not None:
        return code
    shutil.rmtree(l2cluster.work_dir(scratch, root, b.release), ignore_errors=True)
    return None


class _Flight:
    """Card B-96: the threads in flight of each level's finish while both levels run at once, and the first level that
    failed. A step of one level starts when it fits the allowance beside the other level's steps in flight, checked and
    taken at once under one lock (`take`), else it is held until a step ends (or `RECHECK_S`); with nothing of the other
    level in flight it starts as before the card (`one` holds a step that runs alone, `_launch` spaces a level's
    parts). Once a level has failed, the other starts no more steps."""

    def __init__(self, root: Path, allow: Callable[[int], int], hook: Hook | None):
        self.root, self.allow, self.hook = root, allow, hook
        self.cond = threading.Condition()
        self.busy: dict[str, int] = {}
        self.failed: str | None = None

    def _others(self, level: str) -> int:
        return sum(t for lv, t in self.busy.items() if lv != level)

    def allow_for(self, level: str) -> Callable[[int], int]:
        """The allowance as level `level` reads it: what the other level's steps in flight leave of `allow()`."""
        def read(threads: int) -> int:
            a = self.allow(threads)
            with self.cond:
                return max(0, a - self._others(level))

        return read

    def take(self, level: str, stage: str, step: str, need: int) -> int | None:
        """Hold step `step` (of run stage `stage`) of level `level` until its `need` threads fit beside both levels' in
        flight, then count them in flight: None; 75 when `STOP` appears meanwhile or the other level has failed."""
        name, said = f"{stage}.{step}", None
        with self.cond:
            while True:
                if self.failed is not None:
                    return runstep.EXIT_STOP
                mine, other = self.busy.get(level, 0), self._others(level)
                if other == 0:
                    break
                a = self.allow(need)
                if mine + other + need <= a:
                    break
                if a != said:
                    _say(f"{name} needs {need} threads beside the {mine + other} in flight of the two levels' "
                         f"finishes, but run-step allows {a} now; holding it, checking again when a step ends or "
                         f"every {RECHECK_S:g} s (card B-96)")
                    said = a
                if self.hook is not None:
                    self.hook(f"hold:{step}")
                self.cond.wait(RECHECK_S)
                if (self.root / "STOP").exists():
                    _say(f"{self.root / 'STOP'} exists; stopping before {name}")
                    return runstep.EXIT_STOP
            self.busy[level] = mine + need
            return None

    def give(self, level: str, need: int) -> None:
        with self.cond:
            self.busy[level] -= need
            self.cond.notify_all()

    def fail(self, level: str) -> None:
        with self.cond:
            if self.failed is None:
                self.failed = level
            self.cond.notify_all()


def _finish_levels_at_once(root: Path, release: str, n: int, one: Callable[..., int | None], run: Runner,
                           allow: Callable[[int], int], hook: Hook | None,
                           finish_level: Callable[..., int | None]) -> int | None:
    """Card B-96 (DEC-117; the profile's `cluster_finish_concurrent`): the NR90 and NR50 finishes at the same time,
    each level's steps in their order (`finish_level(level, step, one, run, allow)`, card B-78b) in a thread of its own.
    Every step keeps its threads (`n`, `--threads`, when its call gives none); the two levels' steps in flight together
    stay within the allowance (`_Flight`). A step a level runs whole is its own `bio-box run-step` process (`run`, as
    the parts are: run-step in this process is for the main thread, card B-84). A failed step, an exception or `STOP`
    in one level stops the other's launches; both are waited for, then the first failure is returned (or raised)."""
    flight = _Flight(root, allow, hook)
    results: dict[str, int | BaseException | None] = {}

    def one_for(level: str) -> Callable[..., int | None]:
        def go(step: Step, **kw) -> int | None:
            if _record(root, step).exists() and not _intent(root, step).exists():
                return one(step, runner=run, **kw)  # passed over by run-step: no threads in flight
            need = n if kw.get("threads") is None else kw["threads"]
            code = flight.take(level, step.run_stage, step.name, need)
            if code is not None:
                return code
            try:
                return one(step, runner=run, **kw)
            finally:
                flight.give(level, need)

        return go

    def run_for(level: str) -> Runner:
        def go(prof: Profile, root_: Path, stage: str, step: str, cmd: Sequence[str], *, threads: int, **kw) -> int:
            code = flight.take(level, stage, step, threads)
            if code is not None:
                return code
            try:
                return run(prof, root_, stage, step, cmd, threads=threads, **kw)
            finally:
                flight.give(level, threads)

        return go

    def work(level: str, fs: str) -> None:
        try:
            res: int | BaseException | None = finish_level(level, fs, one_for(level), run_for(level),
                                                           flight.allow_for(level))
        except BaseException as e:  # handed to the calling thread, which raises it once both levels have ended
            res = e
        results[level] = res
        if res is not None:
            flight.fail(level)

    _say(f"{release}.cluster: the NR90 and NR50 finishes run at the same time, their threads together within the "
         "allowance (the profile's cluster_finish_concurrent; card B-96, DEC-117)")
    workers = [threading.Thread(target=work, args=(lv, fs), name=f"build-stage {fs}")
               for lv, fs in zip(l2cluster.LEVELS_IN_ORDER, l2cluster.FINISH_LEVEL_STEPS)]
    for t in workers:
        t.start()
    try:
        for t in workers:
            t.join()
    except BaseException:  # the calling thread interrupted: no level starts another step; both are waited for
        flight.fail("interrupted")
        for t in workers:
            t.join()
        raise
    first = flight.failed
    if first is None:
        return None
    for lv, fs in zip(l2cluster.LEVELS_IN_ORDER, l2cluster.FINISH_LEVEL_STEPS):
        if lv != first and results.get(lv) is not None:
            _say(f"{release}.{fs}: stopped as well once the {first} finish had failed (above); the next call runs the "
                 "steps of both levels without a record (card B-96)")
    res = results[first]
    if isinstance(res, BaseException):
        raise res
    return res


def _redo_lost_cluster(prof: Profile, b: Build, root: Path, hook: Hook | None, allow: Callable[[int], int]) -> int | None:
    """Before clustering in parts goes on after its plan is published (a reboot clears /tmp): every published step
    whose outputs are not in the work directory as its record holds them (`l2cluster.lost`) is made again, in step
    order, one at a time (`bio-box release cluster redo`, each its own process under the cap and nice of a run-step,
    `_rescan_process`; `STOP` checked before each), `after:<step>.redo` to `hook` as each ends. The records stay as
    published: each must be reproduced, and one that is not stops the build naming the step. An output whose files
    are as its publish kept them is not read again (card B-80); the line says how many were hashed. Return None when
    every output is in place, else the failing code (75 for STOP)."""
    scratch = scratch_of(prof, b)
    seen: dict[str, int] = {}
    names = l2cluster.lost(root, b.release, scratch, stats=seen)
    if not names:
        return None
    _say(f"{b.release}.cluster: {len(names)} published step(s) have no outputs in scratch as their records hold them, "
         f"from {names[0]} (in {l2cluster.work_dir(scratch, root, b.release)}); making them again in order, each to "
         f"its record (outputs checked: {seen['kept']} by their kept digests, {seen['hashed']} hashed, "
         f"{seen['hashed_bytes']:,} bytes read; card B-80)")
    make = cluster_steps(prof, b)
    code = _launch(prof, root, [make("redo", x) for x in names], 1, threads_of(prof, b), _rescan_process, hook, allow)
    if code is not None and code != runstep.EXIT_STOP:
        _say(f"{b.release}.cluster: a step could not be made again to its record (above); clustering does not go on. "
             f"A record that is not reproduced is not the clustering of these inputs: tell the PI")
    return code


# --- postings in parts (card B-79a) ---------------------------------------------------------------------------


def _argv_value(argv: Sequence[str], flag: str) -> str | None:
    """The value after `flag` in `argv`, or None."""
    return next((argv[i + 1] for i, a in enumerate(argv[:-1]) if a == flag), None)


def _postings_tv(b: Build, step: Step) -> str:
    prods = _argv_value(step.argv, "--producers")
    return postings.tape_version_of(b.gene_call_version, None if prods is None else prods.split(","))


def _postings_split(prof: Profile, b: Build, root: Path, step: Step) -> bool:
    """Whether the postings step runs in parts (card B-79a): `--postings-parts` given, its plan already published,
    or the one-process estimate over the release's tape slots (`postings.cpu_min`) above
    `postings.PART_TARGET_CPU_MIN`; said in one line when it does."""
    tv = _postings_tv(b, step)
    if b.postings_parts is not None or (root / postings.plan_rel(b.release, tv) / "plan.json").exists():
        return True
    slots = postings.release_slots(root, b.release, tv)
    est = postings.cpu_min(slots)
    if est <= postings.PART_TARGET_CPU_MIN:
        return False
    _say(f"{b.release}.postings: {slots:,} tape slots are estimated at {est:,.1f} CPU-minutes in one process "
         f"({postings.POSTINGS_CPU_MIN_PER_M_SLOTS:.4f} per million slots, derived from r26.11.4's record), over "
         f"{postings.PART_TARGET_CPU_MIN:g}; the postings run in parts, each a step of its own (card B-79a)")
    return True


def postings_steps(prof: Profile, b: Build, step: Step, counts: dict | None, parts: int) -> list[Step]:
    """The steps of postings in parts (`biobox.l3.postings`, card B-79a): the plan, then (with `counts`, the parts of
    each phase from the published plan and records) the explode, family and sort parts as far as they are known,
    then the merge under the step name `postings`, so its run record is the step's. Every step is given the
    scratch directory (`--tmp`) the parts' runs live in."""
    prods = _argv_value(step.argv, "--producers")
    stages = _argv_value(step.argv, "--stages")
    base = ("--root", str(Path(b.root).resolve()), "--release", b.release, "--gene-call-version", b.gene_call_version,
            *(() if prods is None else ("--producers", prods)), "--tmp", str(scratch_of(prof, b)))

    def st(name: str, *argv: str) -> Step:
        return Step(b.release, name, argv, module="biobox.l3.postings")

    out = [st("postings.plan", "plan", *base, *(() if stages is None else ("--stages", stages)), "--parts", str(parts))]
    for phase in postings.PHASES:
        n = None if counts is None else counts.get(phase)
        out += [st(f"postings.{phase}-{k:05d}", phase, *base, "--part", str(k)) for k in range(n or 0)]
    return [*out, st("postings", "merge", *base)]


def _postings_in_parts(prof: Profile, b: Build, root: Path, step: Step, one: Callable[[Step], int | None],
                       hook: Hook | None, jobs: int, cpus: int, run: Runner | None,
                       allow: Callable[[int], int]) -> int | None:
    """The postings step in parts (card B-79a): the plan step (`one`), then each phase's parts, single-threaded,
    up to J × C at once within the allowance (`_run_shards`), then the merge (`one`) under the step's name. Before a
    phase with a part to run, and before the merge, a published part of an earlier phase whose runs are lost from
    scratch is made again to its record (`_redo_lost_postings`). A part with a record is passed over, so a call after
    a kill runs only the parts without one. The work directory is removed once the merge is published."""
    tv = _postings_tv(b, step)
    plan_path = root / postings.plan_rel(b.release, tv) / "plan.json"
    if plan_path.exists():
        parts = postings.read_plan(root, b.release, tv)[0]["parts"]
    else:
        parts = b.postings_parts or postings.parts_for(postings.release_slots(root, b.release, tv),
                                                       prof.cpu_min_per_process)
    first = postings_steps(prof, b, step, None, parts)[0]
    code = one(first)
    if code is not None:
        return code
    if hook is not None:
        hook(f"after:{first.name}")
    if run is None:
        run = _process_runner(_profile_file(prof, scratch_of(prof, b)))
    total = max(1, jobs * cpus)
    done: list[Step] = []
    for phase in postings.PHASES:
        counts = postings.phase_counts(root, b.release, tv)
        subs = [s for s in postings_steps(prof, b, step, counts, parts) if s.name.startswith(f"postings.{phase}-")]
        if any(not _record(root, s).exists() or _intent(root, s).exists() for s in subs):
            code = _redo_lost_postings(prof, b, root, tv, done, total, hook, allow)
            if code is not None:
                return code
        code = _run_shards(prof, root, step, subs, total, 1, run, hook, allow)
        if code is not None:
            return code
        done += subs
    code = _redo_lost_postings(prof, b, root, tv, [s for s in done if s.name.startswith("postings.sort-")], total,
                               hook, allow)
    if code is not None:
        return code
    code = one(postings_steps(prof, b, step, None, parts)[-1])  # the merge; its hook is the step's
    if code is not None:
        return code
    shutil.rmtree(postings.work_dir(scratch_of(prof, b), root, b.release, tv), ignore_errors=True)
    return None


def _redo_lost_postings(prof: Profile, b: Build, root: Path, tv: str, parts: list[Step], jobs: int,
                        hook: Hook | None, allow: Callable[[int], int]) -> int | None:
    """Each published part of `parts` whose runs in scratch are missing or differ from its record
    (`postings.part_problem`) is made again (`python -m biobox.l3.postings <phase> --redo`, each its own process
    under the cap and nice of a run-step, `_rescan_process`), up to `jobs` at once within the allowance,
    `after:<part>.redo` to `hook` as each ends. The records stay as published: a part made again must reproduce its
    record, and one that does not stops the build naming it. Return None when every run is in place, else the
    failing code (75 for STOP)."""
    scratch = scratch_of(prof, b)
    todo = []
    for s in parts:
        why = postings.part_problem(root, b.release, tv, s.name.removeprefix("postings."), scratch)
        if why is None:
            continue
        _say(f"{b.release}.{s.name}: its run record exists, but its runs in scratch {why}; making them again to the "
             f"published record")
        todo.append(dataclasses.replace(s, name=f"{s.name}.redo", argv=(*s.argv, "--redo")))
    if not todo:
        return None
    code = _launch(prof, root, todo, jobs, 1, _rescan_process, hook, allow)
    if code is not None and code != runstep.EXIT_STOP:
        _say(f"{b.release}.postings: a part could not be made again to its record (above); the postings do not go on. "
             f"A record that is not reproduced is not the postings of these inputs: tell the PI")
    return code


# --- tokens in parts (card B-79b) ------------------------------------------------------------------------------

TOKENS_PHASE_GROUPS = (("route",), ("join",), ("number",), ("slot", "dict"), ("write",))  # dict needs only number


def _tokens_tv(b: Build, step: Step) -> str:
    prods = _argv_value(step.argv, "--producers")
    return tokens.tape_version_of(b.gene_call_version, None if prods is None else prods.split(","))


def _tokens_split(prof: Profile, b: Build, root: Path, step: Step) -> bool:
    """Whether the tokens step runs in parts (card B-79b): `tokens_parts` given, its plan already published, or the
    one-process estimate over the release's tape slots (`tokens.cpu_min`) above `tokens.PART_TARGET_CPU_MIN`; said
    in one line when it does. A release whose stages or tapes cannot be read runs in one process, which names it."""
    tv = _tokens_tv(b, step)
    if b.tokens_parts is not None or (root / tokens.plan_rel(b.release, tv) / "plan.json").exists():
        return True
    try:
        slots = tokens.release_slots(root, _release_stages(b, root), tv)
    except (FileNotFoundError, ValueError, TypeError):
        return False
    est = tokens.cpu_min(slots)
    if est <= tokens.PART_TARGET_CPU_MIN:
        return False
    _say(f"{b.release}.tokens: {slots:,} tape slots are estimated at {est:,.1f} CPU-minutes in one process "
         f"({tokens.TOKENS_CPU_MIN_PER_M_SLOTS:.4f} per million slots, derived from r26.11.4's record), over "
         f"{tokens.PART_TARGET_CPU_MIN:g}; the tokens run in parts, each a step of its own (card B-79b)")
    return True


def tokens_steps(prof: Profile, b: Build, step: Step, counts: dict | None, parts: int) -> list[Step]:
    """The steps of tokens in parts (`biobox.l3.tokens`, card B-79b): the plan, then (with `counts`, the parts of each
    phase from the published plan and records) the route, join, number, slot, dict and write parts as far as they are
    known, then the merge under the step name `tokens`, so its run record is the step's. Every step is given the
    scratch directory (`--tmp`) the parts' runs live in."""
    prods = _argv_value(step.argv, "--producers")
    stages = _argv_value(step.argv, "--stages")
    libs = _argv_value(step.argv, "--libraries")
    base = ("--root", str(Path(b.root).resolve()), "--release", b.release, "--gene-call-version", b.gene_call_version,
            *(() if prods is None else ("--producers", prods)), "--tmp", str(scratch_of(prof, b)))

    def st(name: str, *argv: str) -> Step:
        return Step(b.release, name, argv, module="biobox.l3.tokens")

    out = [st("tokens.plan", "plan", *base, *(() if stages is None else ("--stages", stages)),
              *(() if libs is None else ("--libraries", libs)),
              *(("--without-clusters",) if "--without-clusters" in (step.argv or ()) else ()), "--parts", str(parts))]
    for phase in tokens.PHASES:
        n = None if counts is None else counts.get(phase)
        out += [st(f"tokens.{phase}-{k:05d}", phase, *base, "--part", str(k)) for k in range(n or 0)]
    return [*out, st("tokens", "merge", *base)]


def _tokens_in_parts(prof: Profile, b: Build, root: Path, step: Step, one: Callable[[Step], int | None],
                     hook: Hook | None, jobs: int, cpus: int, run: Runner | None,
                     allow: Callable[[int], int]) -> int | None:
    """The tokens step in parts (card B-79b), as `_postings_in_parts`: the plan step (`one`), then each group of
    phases' parts (`TOKENS_PHASE_GROUPS`), single-threaded, up to J × C at once within the allowance (`_run_shards`),
    then the merge (`one`) under the step's name. Before a group with a part to run, and before the merge, a published
    part of an earlier phase whose runs are lost from scratch is made again to its record (`_redo_lost_tokens`). A
    part with a record is passed over, so a call after a kill runs only the parts without one. The work directory is
    removed once the merge is published."""
    tv = _tokens_tv(b, step)
    plan_path = root / tokens.plan_rel(b.release, tv) / "plan.json"
    if plan_path.exists():
        parts = tokens.read_plan(root, b.release, tv)[0]["parts"]
    else:
        parts = b.tokens_parts or tokens.parts_for(tokens.release_slots(root, _release_stages(b, root), tv),
                                                   prof.cpu_min_per_process)
    first = tokens_steps(prof, b, step, None, parts)[0]
    code = one(first)
    if code is not None:
        return code
    if hook is not None:
        hook(f"after:{first.name}")
    if run is None:
        run = _process_runner(_profile_file(prof, scratch_of(prof, b)))
    total = max(1, jobs * cpus)
    done: list[Step] = []
    for group in TOKENS_PHASE_GROUPS:
        counts = tokens.phase_counts(root, b.release, tv)
        subs = [s for s in tokens_steps(prof, b, step, counts, parts)
                if any(s.name.startswith(f"tokens.{phase}-") for phase in group)]
        if any(not _record(root, s).exists() or _intent(root, s).exists() for s in subs):
            code = _redo_lost_tokens(prof, b, root, tv, done, total, hook, allow)
            if code is not None:
                return code
        code = _run_shards(prof, root, step, subs, total, 1, run, hook, allow)
        if code is not None:
            return code
        done += subs
    code = _redo_lost_tokens(prof, b, root, tv, [s for s in done if s.name.startswith(("tokens.write-",
                                                                                      "tokens.dict-"))],
                             total, hook, allow)
    if code is not None:
        return code
    code = one(tokens_steps(prof, b, step, None, parts)[-1])  # the merge; its hook is the step's
    if code is not None:
        return code
    shutil.rmtree(tokens.work_dir(scratch_of(prof, b), root, b.release, tv), ignore_errors=True)
    return None


def _redo_lost_tokens(prof: Profile, b: Build, root: Path, tv: str, parts: list[Step], jobs: int,
                      hook: Hook | None, allow: Callable[[int], int]) -> int | None:
    """Each published part of `parts` whose runs in scratch are missing or differ from its record
    (`tokens.part_problem`) is made again (`python -m biobox.l3.tokens <phase> --redo`, each its own process under
    the cap and nice of a run-step, `_rescan_process`), up to `jobs` at once within the allowance, `after:<part>.redo`
    to `hook` as each ends. A part made again must reproduce its record, and one that does not stops the build naming
    it. Return None when every run is in place, else the failing code (75 for STOP)."""
    scratch = scratch_of(prof, b)
    todo = []
    for s in parts:
        why = tokens.part_problem(root, b.release, tv, s.name.removeprefix("tokens."), scratch)
        if why is None:
            continue
        _say(f"{b.release}.{s.name}: its run record exists, but its runs in scratch {why}; making them again to the "
             f"published record")
        todo.append(dataclasses.replace(s, name=f"{s.name}.redo", argv=(*s.argv, "--redo")))
    if not todo:
        return None
    code = _launch(prof, root, todo, jobs, 1, _rescan_process, hook, allow)
    if code is not None and code != runstep.EXIT_STOP:
        _say(f"{b.release}.tokens: a part could not be made again to its record (above); the tokens do not go on. "
             f"A record that is not reproduced is not the tokens of these inputs: tell the PI")
    return code
