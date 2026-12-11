# The finish's scratch sorts through DuckDB's Arrow reader, not `COPY` (card B-98)

`r26.12.1`'s train stopped in `cluster.finish.nr90.reps`: both NR90 bucket parts failed `_flat_rows`'s order check on
the file `_sorted` had just written. This note gives the stop and its diagnosis (sections 1 and 2), the search for a
reproducer at test size (section 3), the fix (sections 4 and 5) and the other `COPY ... TO` statements of `src/biobox`
(section 6).

## 1. The stop

`cluster.finish.nr90.reps.part-<k>` runs `_execute_finish_reps` -> `_bucket_members`, whose first statement is
`_sorted(con, "SELECT rep, member FROM read_parquet(<clu-k>) ORDER BY rep, member", work / "by_rep.parquet")`, read
back by `_flat_rows(..., key=2)`, which raises `RuntimeError: by_rep.parquet: rows are not sorted on their first 2
columns` when a row's `(rep, member)` sorts before the row above's. Before this card `_sorted` was one statement
(`src/biobox/l2/cluster.py:323-327` at `b5a9c67`, and the same lines at `b26b0db` and `0b40fb8`):

    COPY (<sql>) TO '<path>' (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 16384)

on a `_duck` connection (`threads 1`, `memory_limit` from `io.duck_memory_limit("2GB")`, `temp_directory` private,
`preserve_insertion_order true`). The check stopped the parts before any file of theirs was recorded; nothing wrong
was published. The NR50 finish runs the same code.

## 2. Diagnosis (*measured*, OCI, 2026-12-11)

Read-only, one thread, systemd units `diag-nr90*` on the OCI instance, writing only under `/tmp/if2453/diag_nr90`;
DuckDB `2.0.0`, pyarrow `26.0.0`, the test image `faec1f4`. The scripts are kept with the session that ran them,
`/private/tmp/claude-502/-Users-ilya-Work-25-projects-all-the-data/93876cb5-d1db-411d-a6cb-eecc77eed356/scratchpad/diag_nr90/diag_sort.py`
and `.../diag_nr90/diag_sort2.py` (not in the repository); the results below are those recorded in
`planning/tasks/STATUS.md`, entry "Diagnosis of the `r26.12.1` NR90 finish failure" (line 79 at `b5a9c67`).

1. `python diag_sort.py <train>/finish/nr90/in/clu-00000.parquet /tmp/if2453/diag_nr90 2GB,64GB`: profiles the
   input, then for each cap runs `_sorted`'s statement verbatim on a connection configured as `_duck` configures it
   and counts the adjacent rows out of `(rep, member)` order in the file written.
   - Input: `186,842,889` rows; `rep` and `member` all 32-character lowercase hex, no nulls; grouped by `rep`, members
     not sorted within a group (`5,525,795` adjacent pairs out of `(rep, member)` order).
   - `COPY ... ORDER BY rep, member` at a `2GB` cap: `18` out-of-order points, the first at row `25,716,921`; file
     `4,930,661,902` B.
   - The same at a `64GB` cap: the same `18` points at the same rows, the same `4,930,661,902` B. So neither the cap
     nor spilling is the cause.
   - The file reads as two sorted streams written in alternating pieces.
2. `python diag_sort2.py <train>/finish/nr90/in/clu-00000.parquet`: the same `ORDER BY` without `COPY`, fetched as
   Arrow batches (`con.sql(sql).to_arrow_reader(1 << 20)`, as `io.duck_batches` and `_write_sorted_parquet` read):
   - `ORDER BY rep, member`: `0` out-of-order pairs over the `186,842,889` rows.
   - `ORDER BY rep || member`: `0`.

So DuckDB `2.0.0`'s sort is right and its `COPY (... ORDER BY ...) TO ... (FORMAT parquet)` does not keep the order at
this size (one thread, `preserve_insertion_order` true). The parts' cap was the `2GB` default (no
`BIOBOX_DUCK_MEMORY_LIMIT` on the train units; peaks `1.6` and `1.9 GB`), not a factor.

## 3. A reproducer at test size

The search was bounded by the card's brief: fixtures of `10^6` to `2 x 10^7` rows, at most three pod runs of about
ten minutes. It took one. The fixture (`_grouped` in `tests/r2/test_b98_sorted_scratch.py`) is shaped like the
failing input: `rep` and `member` 32-character lowercase hex (random 16-byte uids, seed `98`), rows grouped by `rep`
in ascending `rep` order (as `createtsv` writes them: the FASTA, so MMseqs2's keys, is in uid order), each group's
representative first and its other members in random order, written by pyarrow in row groups of `1 << 17` rows (as
`_tsv_to_buckets` writes a bucket). Two group shapes: "nr90", 97% singletons and the rest `2 + Geometric(0.3)`
members; "big", `1` to `1,999` members, uniform. Each case ran today's `_sorted` (the `COPY`) on `cluster._duck(work,
"2GB")` and compared the file with the oracle (a NumPy `lexsort` of the uids' 64-bit halves).

*Measured*, wilkcomp02, 2026-12-11, the test image `faec1f4` (DuckDB `2.0.0`), `BIOBOX_TREE=/tmp/biobox-wt/B-98 sh
scripts/pod_pytest.sh B-98 tests/r2/test_b98_sorted_scratch.py -s` with the search parametrized over the six cases
(`2 failed, 7 passed in 321.58s`; the other failure is the no-`COPY` test of section 4):

| rows | shape | input pairs out of order | `COPY` file: points out of order | equal to the oracle | sort (s) |
|---|---|---|---|---|---|
| 1,000,000 | nr90 | 57,797 | 0 | yes | 1.8 |
| 1,000,000 | big | 499,401 | 0 | yes | 1.4 |
| 5,000,000 | nr90 | 286,739 | 0 | yes | 9.5 |
| 5,000,000 | big | 2,498,019 | 0 | yes | 7.3 |
| 20,000,000 | nr90 | 1,150,960 | 0 | yes | 35.1 |
| 20,000,000 | big | 9,989,872 | **3** | **no** | 28.7 |

So `COPY`'s disorder scales down to `2 x 10^7` rows in a test: the "big" case at `2 x 10^7` rows is kept as the test
`test_b98_sorted_keeps_the_order_of_a_20m_row_grouped_sort`, which fails on the `COPY` and passes with the fix
(sections 4 and 5). What sets the threshold is not established: the "nr90" shape at the same rows, more nearly sorted on
input, was written in order, and the real input (`1.9 x 10^8` rows, nearly sorted) was not.

## 4. The fix

`_sorted` (`src/biobox/l2/cluster.py`, the only change to source) now reads the `ORDER BY` through
`con.sql(sql).to_arrow_reader(SCRATCH_ROWS)` and writes each batch with one `pq.ParquetWriter` (`zstd` level `1`, as
`_Flat`, `_tsv_to_parquet` and `_write_sorted_parquet` write their scratch; row groups of at most `SCRATCH_ROWS`
rows); no `COPY`. This is the path the diagnosis found in order on the failing input (section 2, run 2) and the path
every published table of the finish already takes (`_write_sorted_parquet` through `io.duck_batches`). The file is
written in place, as `COPY` wrote it and as `_write_sorted_parquet` writes the finish's outputs: a part clears its
work directory and its outputs before it runs (`_execute_finish_reps`: `shutil.rmtree(work)`, `_fresh(ctx.w, outs)`)
and its record is written only after its files.

`_sorted` writes scratch only, never a published file: in the one-step finish `by_member_<level>`,
`by_target_<level>` and `by_rep_<level>` (read back by `_flat_rows`, then removed, `cluster.py:595-599`); in the
bucketed finish (B-78b) `work/by_rep`, `by_member`, `by_target` and `prot` (removed with the work directory) and each
phase-1 part's member files `finish/<level>/mem/c-<k>` and `m-<k>` (`_bucket_members`), which the phase-2 parts read
through `read_parquet(...) WHERE bc = k ... ORDER BY` (`_bucket_tables` -> `_write_sorted_parquet`). The rows every
reader sees are the same, so every published file is byte-identical (B-78b's and the cluster byte-identity tests,
section 5).

One consequence for a resume. The phase-1 member files are a phase-1 part's recorded outputs
(`finish_outputs`, `cluster.py:2369-2371`), and their bytes change (pyarrow's writer, not DuckDB's). A part recorded
by the old code whose files are still in scratch is passed over as today. One whose files are lost from scratch is
made again by `_redo_lost_cluster` (`stage.py:3080`), which must reproduce the record's sha256 and so would stop the
build naming that part. On `r26.12.1`'s train no phase-1 part has a record (both NR90 parts stopped in the check;
the NR50 finish had not started, as `STATUS.md` records it; not checked on the instance here), so the resume does not meet this; a tree with the fix should not be swapped under
a release whose phase-1 parts were recorded by the old code and whose scratch was lost.

Tests (`tests/r2/test_b98_sorted_scratch.py`), each run first on the old `_sorted` (*measured*, wilkcomp02,
2026-12-11, `BIOBOX_TREE=/tmp/biobox-wt/B-98 sh scripts/pod_pytest.sh B-98 tests/r2/test_b98_sorted_scratch.py -s`:
`2 failed, 2 passed in 94.39s`):
- `test_b98_sorted_keeps_the_order_of_a_20m_row_grouped_sort`: section 3's reproducer against the NumPy oracle;
  failed first (`AssertionError: 20000000 rows (big): 3 out-of-order points`, the same `3` as in the search run).
- `test_b98_sorted_does_not_write_through_copy`: a connection that records the statements it is given; failed first
  (its one statement was the `COPY`).
- `test_b98_sorted_equals_python_sorted_over_many_row_groups`: `300,000` rows in `30` input row groups; the file
  equals Python's `sorted()` of the rows, its row groups are `SCRATCH_ROWS` rows but the last, and `_flat_rows(key=2)`
  passes. It passed on the old code too (the disorder needs more rows).
- `test_b98_sorted_of_no_rows_is_a_file_with_the_columns`: an empty result is a readable file with the columns (a
  bucket can be empty, B-78b). Passed on the old code too.

## 5. Results with the fix

*Measured*, wilkcomp02, 2026-12-11, the test image `faec1f4`, through `BIOBOX_TREE=/tmp/biobox-wt/B-98 sh
scripts/pod_pytest.sh <name> <files>` on the tree with the fix (commit `79cff8d`):
- `tests/r2/test_b98_sorted_scratch.py`, `tests/r2/test_b78b_finish_parts.py` (B-78b's bucketed finish against the
  one-process clustering, file by file, at 1, 3 and 8 buckets), `tests/r2/test_b96_finish_concurrent_mmseqs.py`,
  `tests/r2/test_b80_cluster_resume_digests.py`: `65 passed in 592.50s`.
- The cluster byte-identity tests: `tests/r2/test_cluster_split.py`, `tests/r2/test_cluster_reuse.py`,
  `tests/r2/test_micro_s0_cluster.py`, `tests/r1/test_cluster_parts.py`, `tests/r1/test_cluster_one_process.py`,
  `tests/r1/test_cluster_hybrid.py`, `tests/r1/test_r02_cluster_prune_crash.py`,
  `tests/r1/test_a43_finish_and_watch_parts.py`, `tests/r1/test_b96_finish_concurrent.py`: `217 passed in
  1933.85s`.
- The whole suite, `BIOBOX_TREE=/tmp/biobox-wt/B-98 sh scripts/pod_pytest.sh B-98 --shards 8` (tree `79cff8d` plus
  this note): `0` failed; shard 0 `524 passed, 4 skipped`; 1 `672 passed, 1 skipped`; 2 `769 passed, 5 skipped`; 3
  `1304 passed, 11 skipped`; 4 `619 passed, 4 skipped`; 5 `730 passed, 7 skipped`; 6 `592 passed, 6 skipped`; 7
  `710 passed`.

## 6. The other `COPY ... TO` statements

`rg -n "COPY" src/biobox -g "*.py"` at `b5a9c67` finds, besides `_sorted`, fourteen `COPY ... TO ... (FORMAT
parquet ...)` statements, in `src/biobox/l3/tokens.py` and `src/biobox/l0seq/store.py` (`cli.py:2011` is a comment
on the search sandbox; `cluster.py:86`, `:3391`, `:3617` are `_COPY_BLOCK`, a byte copy). For each the question is
whether any reader of the file relies on the order the file's rows are in, rather than reading it through SQL with
its own `ORDER BY`, a join or an aggregate. None of them is changed by this card.

**`l3/tokens.py`, tokens in one process (`run`).** All five write private scratch files under `scratch`, removed at
the end (`:626`).
- `:551` `base-<r>` (no `ORDER BY`): read by `_number` (`:582`) through `SELECT ... FROM bases ... ORDER BY key, pu`,
  and by the slot-token join `:591` (`FROM base-<r> s LEFT JOIN ...`, no order used). No reader relies on its order.
- `:563` `famcount-<r>` (`GROUP BY`, no `ORDER BY`): read only by `:570`'s `GROUP BY src, key`. No.
- `:570` `famkeys` (no outer `ORDER BY`; `local` is `row_number() OVER (PARTITION BY src ORDER BY key)`, computed in
  the query, not from file order): read by the count `:575`, by joins on `(src, key)` at `:598` and `:600`, and by
  `_dict_rows` (`:429-432`) through `io.duck_batches(... ORDER BY k.token_id)`. No.
- `:591` `slot-tokens-<r>` and `:604` `slot-tokens-<k>` (no `ORDER BY`): read once, at `:616-617`, through
  `SELECT * ... ORDER BY contig_uid, fidx, rn, ord` and `to_arrow_reader`. No.

**`l3/tokens.py`, tokens in parts (card B-79b).**
- `:941` `_FAMKEYS_SQL` (as `:570`), written by `_family_keys` (`:953`) into a part's private `duck` directory: read
  by the count `:954`, by joins at `:1372` and `:1374`, and by the `token_dict` rows of the dictionary step through
  `SELECT ... ORDER BY k.token_id LIMIT ... OFFSET ...` (`:1496-1500`). No.
- `:1167` `cnt-<lv>-<i>` (a join, no `ORDER BY`): read only by `_proute` (`:1180`), which routes the rows by key range
  into the join part's `cnt-<lv>-<q>` files keeping their order; those are read by the number part (`:1289`) through
  `... ORDER BY key, pu`. The routed files' sha256 is in the join part's record (`_file_docs`, `:881-885`) and a
  `redo` must reproduce it (`_finish`, `:888-`), so their order must be deterministic, which it is for a given DuckDB
  (the `COPY` disorder of section 2 was itself the same bytes at both caps); no reader's result depends on it.
- `:1174` `fam-<i>` (`GROUP BY`): read only by `:1182`'s `GROUP BY src, key`. No.
- `:1182` `famcount.parquet` (`GROUP BY src, key ORDER BY src, key`, one of the two with an `ORDER
  BY`): read only by `_FAMKEYS_SQL` (`:951-953`), which aggregates it again (`GROUP BY src, key`) and ranks by
  `row_number() OVER (... ORDER BY key)`. No reader relies on its order; its bytes are in the join part's record as
  above, deterministic as above.
- `:1362` `st-<i>` (a join, no `ORDER BY`): routed by `_proute` (`:1379`) into the slot part's `st-<w>` files, which
  the write part reads at `:1433-1434` through `SELECT * ... ORDER BY contig_uid, fidx, rn, ord`. No.
- `:1431` `nopu.parquet` (no `ORDER BY`): read only in that same `ORDER BY` scan (`:1433`). No.

**`l0seq/store.py`, ingest (card B-89).**
- `:791` `stage_old_loc.parquet` (a semi join, no `ORDER BY`): read only by the anti join of `:794-799`, then
  removed (`:801`). No.
- `:794` `new_seq.parquet` (`... WHERE rn = 1 ORDER BY obj_idx, record_ordinal`): the plan's decision table (`NEW_SEQ`,
  `:991`). Its readers are the view `new_seq` (`:802`, `:1400`, `:1464`): the per-object counts (`:805-806`, `GROUP
  BY obj_idx ORDER BY obj_idx`), `_wanted` (`:429-430`, its own `ORDER BY obj_idx, record_ordinal`) and `seq_locator`
  (`:917-918`, `ORDER BY n.raw_digest`). No reader relies on its file order. Its sha256 is recorded in the plan
  (`new_seq_sha256`, `:1304`) and checked when a batch or the tables step reads it (`_checked_run`, `:1387`, `:1447`)
  and on a rerun (`:1497`, `:1562`), so like the tokens records it needs the bytes to be deterministic, not sorted.
- `:894` `stage_old_idx.parquet` (a semi join, no `ORDER BY`): read only in `idx_sql` (`:897-907`) by an aggregate, a
  `NOT EXISTS` and a join, the result in `ORDER BY p.contig_uid, p.raw_digest` through `io.duck_batches`. No.

So `_sorted` was the only `COPY` whose file order a reader relied on; the published tables of tokens and ingest are
all written from an `ORDER BY` read through `to_arrow_reader` (`io.duck_batches`, `_route`, `_number`,
`_number_range`, `_wanted`). If DuckDB's `COPY` also wrote an unordered query's rows in a different order from one
run to the next (not seen: section 2's bytes were identical at two caps), a `redo` of a tokens part or an ingest
rerun would refuse on the recorded sha256 rather than publish anything different.
