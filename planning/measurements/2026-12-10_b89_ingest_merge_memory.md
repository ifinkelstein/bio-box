# Ingest merge: the contig-index query bounded by the stage, not the root (card B-89)

`r26.12.1` stopped at `RMD1`'s `bio-box stage ingest merge`. This note gives the failure (section 1), the statements
before and after (section 2), the memory measured on the fixtures (section 3), the other ingest statements read for the
same shape (section 4) and what bounds the merge now (section 5).

## 1. The failure

*Measured*, OCI, 2026-12-10 01:38 UTC, `stages/rmd1/logs/rmd1-1.log` (card B-89): `_write_tables` failed at
`con.execute(f"SELECT count(*) FROM ({idx_sql})")` with `_duckdb.OutOfMemoryException: failed to allocate data of size
512.0 KiB (953.5 MiB/953.6 MiB used)`. The connection: `threads 1`, `memory_limit 1GB`, a temp directory,
`preserve_insertion_order`. `RMD1` is `4,850,323` records in one object; the root's `contig_index` is `1.2 GB` of
Parquet.

Reproduced with DuckDB `2.0.0` in the test image (*measured*, `wilkcomp02`, 2026-12-10, a probe of the statement's
`count(*)` over constructed `seen` and `old_idx` Parquet files, threads 1, the ingest connection's settings):

| stage records | root `contig_index` rows | limit | today's statement | stage-bounded statements |
|---:|---:|---:|---|---|
| 4,850,000 | 22,000,000 (1.17 GB) | 1 GB | out of memory, 14.3 s | 4,850,000 rows, 20.1 s (copy, count and full read) |
| 4,850,000 | 5,000,000 | 1 GB | out of memory, 12.9 s | not run |
| 4,850,000 | 1,000 | 1 GB | 13.2 s | 16.9 s |
| 2,000,000 | 22,000,000 | 512 MB | 17.8 s | 9.3 s |
| 1,000,000 | 22,000,000 | 256 MB | 19.3 s | 5.8 s |
| 500,000 | 10,000,000 | 100 MB | 14.3 s | 4.5 s |
| 250,000 | 1,500,000 | 32 MB or less | out of memory | out of memory |

Each part of today's statement ran alone at RMD1's size and 1 GB (the root's `DISTINCT` `8.2 s`, the `NOT EXISTS` over
the root `10.2 s`, the stage's pairs joined to their best variant `14.1 s`); together, they did not. The failure needs
both a large stage and a large root, and does not scale down: no test-sized fixture made today's statement fail at a
limit where DuckDB could run the fixture at all. So the failing test runs at RMD1's size (section 3).

## 2. The statements, before and after (`src/biobox/l0seq/store.py`)

**Before** (`_write_tables`, one statement, run twice: count, then write): `pairs` (a `GROUP BY` of `seen`) joined to
`best` (a window over `seen`, `rn = 1`), `LEFT JOIN old_default` (`SELECT DISTINCT contig_uid FROM old_idx WHERE
is_default_variant`, every earlier stage's default contig), `WHERE NOT EXISTS` a matching `(contig_uid, raw_digest)`
in `old_idx` (the whole root again).

**After**:

1. `COPY (SELECT o.contig_uid, o.raw_digest, o.is_default_variant FROM old_idx o SEMI JOIN seen s ON s.contig_uid =
   o.contig_uid) TO <scratch>/stage_old_idx.parquet`: one streamed pass over the root against a hash table of the
   stage's contigs. Its rows are the root's rows of this stage's contigs: at most the stage's contigs times their
   variants.
2. The statement reads `stage_old` (that file) where it read `old_idx`. `old_default` and `NOT EXISTS` only look up
   contigs of `seen`, so their results are unchanged.
3. `pairs` and `best` are one window then one aggregate: `bool_or(rn = 1) AS is_best` per `(contig_uid, raw_digest)`.
   A pair is its contig's best variant exactly when it holds the contig's first record in the window's order, so
   `is_best` equals `best_digest = raw_digest`. Every pair has a best row, so the old inner join dropped nothing.

`is_default_variant = (d.contig_uid IS NULL AND p.is_best)`. The rows and their order (`ORDER BY contig_uid,
raw_digest`, a key) are unchanged, and the files are byte-identical (section 3).

## 3. Tests and memory (`tests/r2/test_b89_ingest_merge_memory.py`)

**Oracle.** Today's statements, copied verbatim into the test (store.py at `f2ba9e1`), run at an ample limit (`8GB`)
over the same `seen` (the published pass-1 runs) and the same earlier stages. `contig_index` is written as
`_write_tables` writes it and compared byte for byte. The plan's decision table is compared by sha256. Every other file
of the stage is compared with the same ingest run at `8GB`.

**RMD1-sized case.** `4,850,000` records in one object (the pass-1 run is constructed; the plan and the merge are
ingest's own). A root `R0` of `8,200,000` `contig_index` and `seq_locator` rows, among them `100,000` of the stage's
pairs as stored and `100,000` of its contigs with another default. The merge runs at `1GB`.
- Before the change: `_duckdb.OutOfMemoryException: Out of Memory Error: failed to allocate data of size 64.0 KiB
  (953.7 MiB/953.6 MiB used)` at `store.py:890`, the same line as `RMD1` (*measured*, `wilkcomp02`, 2026-12-10).
- After: it passes, and its files equal the oracle's and the `8GB` run's.

**Small case.** A real ingest through FASTA. `S0` holds 2,000 sequences; `R0` holds `3,000,000` constructed rows,
`800` of them planted. `S1` has about 23,000 records in four objects with different precedences: new sequences, repeats
and re-cased variants of S0's and R0's sequences. It runs through pass 1, plan, batches and merge, with and without
`--min-contig-len 150`, and also through the single-process `ingest`, with the plan, the merge or `ingest` at `48MB`.
Every file equals the `8GB` run's, and `contig_index` and the decision table equal the oracle's. At `32MB` or less,
DuckDB could not run the stage's own statements either (section 1), so `48MB` is the smallest limit that tests them.

**Peak memory of the merge**, small case, run in a process of its own at `8GB` (DuckDB free to keep what it builds).
The figure is `VmHWM` after the merge minus `VmHWM` after imports (*measured*, `wilkcomp02`, 2026-12-10, the test's
child process):

| | above the interpreter |
|---|---:|
| before | 628,608 KiB |
| after | 257,220 KiB |

The test bounds it at `384 MiB` (between the two measurements). Of the `257,220 KiB` left, some is DuckDB's cache of the
root's Parquet pages read by the one pass of step 1: they are not pinned, and are evicted at a lower limit (*estimate*).

## 4. The other ingest statements, read for the same shape

- `_decide` (the plan's, and `ingest`'s): `seen ANTI JOIN old_loc` built a hash table of every earlier stage's
  `raw_digest`. It passed at `RMD1`, but it grows with the root. **Fixed** the same way: `COPY (SELECT l.raw_digest FROM
  old_loc l SEMI JOIN seen s ...) TO <scratch>/stage_old_loc.parquet`, then the anti-join against that file. The
  decision table is byte-identical (the plan's `new_seq_sha256` equals the oracle's in the test).
- `_check_genome_input`, line 327 (`old_idx SEMI JOIN gi_cu`): already a semi-join on the stage's `genome_input`
  contigs. Unchanged.
- `_check_genome_input`, line 343: `SELECT DISTINCT contig_uid FROM old_idx WHERE ...` was a `DISTINCT` over the whole
  root. **Fixed**: a semi-join on `gi_cu` first. It is used only to anti-join `gi_cu`, so the result is unchanged
  (covered by the `--min-contig-len` case at `48MB`).
- Line 604 (`ingest`'s connection), line 1086 (`_duck`): connection settings only. Their statements are the ones above
  and the stage's own sorts.
- Line 1597 (`write_labels`): reads one stage's `contig_occurrence` only. Unchanged.
- `inputs.py` (`iter_genome_input`, `shared_contigs`): one stage's `genome_input` only. Unchanged.

## 5. What bounds the merge now

Each root-wide relation is read once, streamed, against a hash table of the stage's keys (contigs or digests). The
statements after that read only the stage (`seen`) and the root's rows of the stage's keys. DuckDB's working set is
therefore a function of the stage, and anything larger spills under `DUCK_MEMORY_LIMIT`, which is unchanged at `1GB`.
At RMD1's size, the merge passes at `1GB` (section 3).
