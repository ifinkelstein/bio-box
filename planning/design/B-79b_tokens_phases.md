# B-79b design: tokens in phases, byte-identical to the one-process build

Card B-79b (tier M, design note first; the orchestrating session reads it before any code). Card B-79a (merged)
is the model: `src/biobox/l3/postings.py` (plan, explode, family, sort, merge), the `postings_plan` `ArtifactSpec`,
`_postings_in_parts` in `src/biobox/stage.py` and the postings estimates in
`scripts/stress/build_stage_pod/train_est.py`.

**Answer: feasible, and worth it.** A tokens build in parts can publish `token_dict` and `tape_tokens` files that are
byte-identical to `tokens.run` for any number of parts and any order of running them. The reason is that every value
that looks global reduces to one of three things: a per-range computation, a prefix sum of per-range counts, or a
count the plan reads from footers and one small column. Every file is cut at a fixed number of rows. At ~1.1 Tbp,
`tokens` in one process is ~498 CPU-minutes (*derived*, §2). That is over the 300 limit of AGENTS §7.2 and ~8.3 h of
single-threaded wall time. In parts, the most expensive part is ~26 CPU-minutes (*estimate*, §7) and the critical
path is ~1.5 h (*estimate*). The card's sketch is right in outline. Section 3 lists the five places where it is wrong
or incomplete. The two that matter most are these. Routing must be two-level, because at 1.1 Tbp a part's protein
range is still too large for a single DuckDB join (card B-46). File cuts must use exact tape-order boundaries
(`contig_uid` is not unique) and must handle the LY-04 tail merge.

Labels follow AGENTS §6. *Measured*: wilkcomp02 (the pod), 2026-12-03, unless a line says otherwise. Two scratch
tests were run through `env BIOBOX_TREE=/tmp/biobox-wt/B-79b sh scripts/pod_pytest.sh B-79b
tests/r2/test_zz_b79b_scratch.py -s` and deleted afterwards, never committed. (1) A read-only footer scan of
`/tmp/if2453/r10/root`, the `r26.11.4` root. (2) `tokens.run` on the card B-46 synthetic store
(`tests/r2/test_tokens_memory._synthetic`: 1,200,000 slots, 456 tapes, `memory_limit="50MB"`), with
`tokens._route`, `tokens._number` and `io.write_parts` wrapped in `perf_counter`/`process_time`, and the scratch
directory listed before cleanup. The `r26.11.4` run record was read with `ssh ... cat
/tmp/if2453/r10/root/runs/stage=r26.11.4/tokens.json`.

## 1. What `tokens.run` computes, and which values are global (checked against the code)

`src/biobox/l3/tokens.py` (573 lines), `run` at `:389`:

| step | code | per-range or global |
|---|---|---|
| route slots (tapes unnested; ord 1-based; a tape without slots is one row with a null ord), cluster rows (`nr50`, `nr90`) and domain rows into `k` protein ranges by DuckDB `hash(uid) % k`; slots without a protein go to range `k` | `:482–489`, `_route :227` | `k = n_ranges(max(slots, cluster rows, domain rows), memory_limit)` `:475–477` is chosen from release totals, but **the output does not depend on `k` or on the hash** (pinned by `test_b46_token_bytes_do_not_depend_on_the_number_of_protein_ranges`) |
| per range: each slot's canonical family (`arg_min` over (library rank, −bitscore, accession, envelope start)), its NR50 and NR90 key (`lower(hex(arg_max(cluster_uid by (fidx, rn))))`) → `base-r`; slot counts per (source, model) with an included domain → `famcount-r` | `:492–512` | per protein range: all of a protein's slots, member rows and domain rows are in one range |
| family keys: `sum(n)` over ranges, `row_number() OVER (PARTITION BY src ORDER BY key) − 1` | `:515–524` | **global**, but small: 21,433 keys at `r26.11.4` (*measured*) |
| cluster keys per level: `ORDER BY key, pu` over every slot with a key, numbered by runs (`_number`): local id = rank of the key, `n_slots` = run length; one (pu, token) per protein → `tokrun`, re-routed to `tok-r` | `:527–531`, `_number :269` | **global rank**. `n_slots` of a key is local to the key, because every slot carrying the key is in the key's run |
| per range: slot tokens (`f`, `a`, `b`, and `d`, the `domain_family_tokens` list sorted by (env_start, token, lib, acc)) → `slot-tokens-r`; range `k` gets nulls and `[]` | `:535–552` | per protein range, given the global family keys and the global cluster tokens |
| `token_dict`: family rows, then `dict-nr50`, then `dict-nr90`, through `io.write_parts(est=EST_DICT_ROW=60)` | `:555–560` | one stream in token order |
| `tape_tokens`: `ORDER BY contig_uid, fidx, rn, ord` over every `slot-tokens` file, gathered one row per tape (`_tapes_of`), `io.write_parts(est=est_tok, max_slots=131,072 over nr90_tokens)` with `est_tok = 100 + 30 · max(1, n_slots // n_tapes)` | `:561–567` | **global sort**. `est_tok` uses the global slot and tape counts, which here means *all* slots (`len(protein_uids)`), not the dictionary's `n_slots` |

The B-79 split note says "`n_slots` is global (`tokens.py:269`, `:516`, `:561`)". That conflates two different
quantities. The dictionary's `n_slots` (`:269`, `:516`) is a sum over the slots of one key, so it is local to the
key's range. The `n_slots` at `:561` is the release's total slot count. It feeds only `est_tok`, which sets how many
rows go in each file, and it is a cheap global count (§5.4).

`io.write_parts` (`src/biobox/io.py:271`) cuts a new part when the next row would push the part's estimated size past
`max_file_bytes` (`_PartSource.part :255`). With a constant estimate `E` (both tables pass an `int`), every part but
the last holds exactly `N = max(1, M // E)` rows. The cumulative sums are float64 sums of integers below 2^53, so they
are exact. Then, if there are ≥ 2 parts and the last *file* is under `SMALL_FILE_FLOOR_BYTES` (64 MiB) with
`0 < floor < M`, that last file is merged into the one before it (`_merge_tail :305`). `write_table` (`:119`) closes a
row group at 122,880 rows or before `max_slots` would be exceeded. Row groups restart in each file and depend only on
that file's rows (`:184–197`). So a file's bytes depend only on its rows and the write options.

## 2. Measurements

`r26.11.4` tokens step (*measured*, run record `runs/stage=r26.11.4/tokens.json`, started 2026-12-01T16:34Z):
`cpu_min 129.910073`, `wall_s 7,977.151`, `peak_rss_bytes 7,137,869,824` (DuckDB `memory_limit` 2 GB; the other
~5 GB is unexplained, §11). Outputs: 10 `tape_tokens` files (4,551,930,852 B) and 13 `token_dict` files
(4,326,811,677 B).

Footers of `r26.11.4` (*measured*):

| quantity | value |
|---|---|
| tape files (32 stages) / row groups | 36 / 2,394 |
| tapes (`n_tapes`) | 14,472,187, of which 7,643 have no slots |
| slots: Σ `contig_tapes.n_slots` | 310,002,845 (= genes, `STATUS.md`) |
| `protein_uids` leaf `num_values` | 310,010,488 = slots + empty tapes (so footers alone overcount by the empty tapes) |
| `est_tok`, rows per `tape_tokens` file `N` | 730, 1,470,879 (= 2^30 // 730). The files hold 9 × 1,470,879 + 1,234,276 rows, 203–244 row groups each: the derived `N` matches |
| `token_dict` rows per file | 17,895,697 (= 2^30 // 60); 12 full files + 17,839,436 = 232,587,800 rows |
| keys by level | family 21,433; nr50 60,321,927; nr90 172,244,440 |
| `cluster_member` rows (17 files) / `pfam-38.2` domain rows (24 files) | 490,163,016 / 129,409,862 |
| protein ranges `k` today | 256 (*derived*: `n_ranges(490,163,016, "2GB")`, 2,000,000 rows per range) |

The last `tape_tokens` file is 389 MB, above the 64 MiB floor, so no tail merge happened (*derived*).

Scale to ~1.1 Tbp (*derived*, ×3.8323 = 1,100 / 287.034, assuming genes, tapes and clusters grow in proportion to
bases; for the cluster count this is an upper-side estimate):

- slots 1.188 × 10^9 (the B-79a test's `SLOTS_1_1_TBP`);
- one-process CPU: 0.41906 CPU-minutes per million slots (129.910073 / 310.002845), so **497.9 CPU-minutes**;
- tapes ~55.5 M, about 38 `tape_tokens` files; dictionary rows ~891 M, about 50 files; cluster rows ~1.88 × 10^9,
  so `k = 1024`.

At `k = 1024`, today's `_route` runs the tape unnest 3 times (`k + 1 = 1025` paths over `ROUTE_OPEN_FILES = 512`) and
the member scan twice. That makes the one-process cost superlinear. The ~498 above assumes it is linear, so it
understates the real cost (*derived* from the code).

Profile on the B-46 synthetic store (*measured*; 1,200,000 slots, `k = 64`): 34.44 s wall and 32.26 s CPU in total.

| phase | wall s | share |
|---|---|---|
| route slots / members / domains | 1.55 / 2.90 / 0.56 | 14.6% |
| step 2 joins (`base`, `famcount`) | 11.06 | 32.1% |
| `_number` nr50 + nr90 | 2.79 + 3.04 | 16.9% |
| re-route `tokrun` → `tok` (2 levels) | 0.99 + 1.16 | 6.2% |
| step 4 joins (slot tokens) | 4.76 | 13.8% |
| `token_dict` write | 0.91 | 2.6% |
| final sort start + `tape_tokens` gather/write | 1.34 + 2.50 | 11.2% |
| setup, family ranking, cleanup | 0.88 | 2.6% |

The store runs at 26.9 µs of CPU per slot and `r26.11.4` at 25.1 µs (*derived*), so the shares plausibly carry over
to scale. The first agent's profile (*measured*, per the card: joins ~20.7 s, `_route` 7.3 s, `_number` 7.4 s,
sort/tapes/write ~4.5 s of 40.2 s) gives shares within 20% of these. The exception is `_number`'s absolute time:
5.83 s here against 7.4 s there, 21% lower. That was most likely cProfile overhead (§11).

Scratch on the synthetic store, in bytes per row (*measured*, zstd-1): slots 21.0 per slot; members 40.5 per member
row; domains 14.7 per domain row; `base` 53.3 per slot; `tokrun` 19.5 and `tok` 22.8 per protein and level; dict runs
20.4 per key; `slot-tokens` 11.0 per slot (the synthetic store has few domains).

## 3. The card's sketch, step by step

1. **"route"**: incomplete, and needs three changes.
   - (a) The route has to be split by input share, both tape row groups and `cluster_member` row groups. At 1.1 Tbp,
     today's single route costs ~2.5 passes because of the open-file cap (§2).
   - (b) Domains need no route at all. `l1_domains` is sorted by `protein_uid` (`schemas.py:264`), so a protein-range
     read with a `protein_uid` filter prunes row groups, as B-79a's `family` part already does. `cluster_member` is
     sorted by (level, cluster_uid, member_uid) (`:423`), and tapes by `contig_uid`, so both still need routing.
   - (c) One level of ranges is not enough. A part's coarse range at 1.1 Tbp holds ~1.88 × 10^9 / P member rows,
     ~209 M at P = 9, which is ~100 times more than one DuckDB join may build in 2 GB (B-46: 2 M rows per range).
     Each part must therefore sub-split its coarse range by today's `n_ranges` rule (§4).
   - (d) Route by uid prefix bytes, not DuckDB `hash()`. This is needed for the domain pruning in (b), and it makes a
     range mean the same thing in every process. The outputs never depend on the routing either way.
2. **"per-protein-range joins"**: right, step 2 is already per range. What is wrong is what the joins write. Today
   `base` carries every slot column plus two 32-character hex keys (53 B per slot, *measured*), and step 4 reads it
   back. In parts:
   - the join part emits only per-protein key counts, (cluster_uid as 16 bytes, pu, n) per level, routed by key
     range, plus `famcount`;
   - the slot-token part recomputes the canonical family from the domain rows it reads anyway for `d`.

   `base` disappears.
3. **"numbering by key range with prefix-sum offsets"**: right for the cluster levels. The key is
   `lower(hex(16-byte uid))`, so its string order is the byte order of the uid. A key's `n_slots` is complete inside
   its key range, and its rank is (keys in earlier ranges) + (rank inside its range). Two things are wrong:
   - (a) A numbering part cannot know its offset when it runs unless every range is first counted in a separate
     pass. Instead, the offsets are applied when the runs are read, by the slot-token and dictionary parts, from the
     published number records' key counts.
   - (b) Families are not numbered by key range. They are global and tiny (21,433 keys, *measured*). Each consumer
     sums the per-part `famcount` files and ranks them with today's SQL.
4. **"per-range slot tokens"**: right, step 4 is per range. Its output, however, must be routed by *write range*
   (tape order), not kept per protein range. The slots without a protein (today's range `k`) go straight from the
   route to the write ranges.
5. **"writes per file range aligned to `write_parts`' fixed row cuts, with `est_tok` from the global slots per
   tape"**: right, because the estimate is constant: `N = M // est_tok`, 1,470,879 at `r26.11.4` (*measured*). It
   misses four things:
   - (a) A write range must start at the tape of global rank `a·N` in (`contig_uid`, `fidx`, `rn`) order. `contig_uid`
     is a content hash (`ids.py:10`), so the same contig in two stages ties, and the boundary key must carry
     (`fidx`, `rn`). The plan computes these boundaries.
   - (b) The LY-04 tail merge depends on the written bytes. Only the last range may apply it, and it must hold
     ≥ 2 files.
   - (c) `token_dict` needs the same treatment. Its rows are the family keys, then each level's key-range runs with
     offsets, cut at `N_d = M // 60` (17,895,697, *measured*).
   - (d) `io.write_parts` itself can be reused per range: write into a temporary directory, then rename `part-i` to
     `part-(a+i)`. No change to `io.py` is needed, and it is not in the card's **Files**.

## 4. The phases

Notation:

| symbol | meaning |
|---|---|
| `P` | parts, which is also the number of coarse protein ranges and of key ranges |
| `G = P` | route parts |
| `W` | write ranges |
| `D` | dictionary ranges |
| coarse protein range `r` | the first two uid bytes in `[r·65536/P, (r+1)·65536/P)`, as `postings._bounds` (reimplemented in `tokens.py`, because `postings` imports `tokens`) |
| key range `q` | the same ranges, over `cluster_uid` |

Each part is `python -m biobox.l3.tokens <action> --part <k>`: a `run-step` that publishes one record and keeps its
runs under the work directory (§10). Every part uses one DuckDB connection: one thread, `memory_limit`,
`preserve_insertion_order`, spilling into its private scratch, the same configuration as `run`. `run()` itself is left
unchanged: it is the oracle (§9).

| step | inputs | does | outputs (runs, sha256 in its record) |
|---|---|---|---|
| `tokens.plan` (1) | footers; the tapes' `contig_uid`, `n_slots` | `run`'s checks before any work: stages, libraries (≤ 31), `verify_release_def`, `refuse_written` for both tables and the plan directory, and the B-51 clustering check (with `--without-clusters`). It lists the inputs by path and size: tape files in `_tape_files` order (so `fidx` is `run`'s), `cluster_member` files in `part_files` order, and domain files with library rank. It fixes `P`, `memory_limit`, `max_file_bytes`, `max_slots`. It cuts the tape row groups and member row groups into `G` route groups of about equal rows. It reads `n_tapes` and `n_slots = Σ n_slots`, then `est_tok` and `N`, then `n_tok_files = max(1, ceil(n_tapes/N))`, then `W` (§5.4), then the boundary keys of ranges 1..W−1 (§5.4) | `plan.json` only |
| `tokens.route-<g>` (G) | its tape row groups and member row groups | Unnests each tape row group in Arrow, as `postings._slots_of` does: (`fidx`, `rn` = row-group offset + i, `contig_uid`, `ord`, `pu`), with one null-ord row for a tape without slots. It checks Σ len(protein_uids) of its groups against the plan's Σ `n_slots` for those groups, and refuses on a difference, because `est_tok` must be exact. It routes slots with a protein by coarse range `r`, and slots without one (as slot-token rows: nulls and `[]`) by write range `w`. It routes member rows (`member_uid`, `level` ∈ {nr50, nr90}, `cluster_uid`, `fidx`, `rn` = global file index and file row) by coarse range of `member_uid` | `slots-r` (P), `members-r` (P), `nopu-w` (W) |
| `tokens.join-<r>` (P) | `slots-r` (pu only), `members-r` from every route part; domain files filtered to range `r` | Sub-splits range `r` into `k_r = n_ranges(max(its slots, member rows, domain rows), memory_limit)` fine ranges (one `_route` pass each, never more than `ROUTE_OPEN_FILES`). For each fine range: slot counts per protein; the cluster key per protein and level (today's `arg_max(cluster_uid, {fidx, rn})`); rows (`key` as 16-byte binary, `pu`, `n`) routed by key range `q`; and today's `famcount` SQL. `famcount` is summed over the part's fine ranges | `cnt-nr50-q`, `cnt-nr90-q` (P each), `famcount` |
| `tokens.number-<q>` (P) | `cnt-L-q` from every join part | For each level: `ORDER BY key, pu`, streamed through a weighted `_number`. Local id = rank inside `q`; `n_slots` = Σ `n` over the key's run; one row per protein. This is a new function: `_number` stays as `run` uses it | `dict-L` (local, key, n_slots, in key order); `tok-L-r` (pu, local) by coarse range `r` (P per level) |
| `tokens.slot-<r>` (P) | `slots-r` from every route part; domains filtered to `r`; `tok-L-r` from every number part; every `famcount` | Family keys: today's SQL `:516` over all `famcount` files, deterministic and tiny. Offsets `off_L[q]` = prefix sums of the number records' key counts; token = `(level<<61) + off_L[q] + local`; the 2^56 check on the totals. Sub-split into `k_r` fine ranges. For each: today's canonical-family subquery `:500–502` and today's step-4 SQL `:536–549`. Routes the slot-token rows by write range `w` (`bisect` of (contig_uid, fidx, rn) on the plan's boundaries) | `st-w` (W) |
| `tokens.dict-<d>` (D, after every number part) | every `famcount`; `dict-L` from every number part | Rows of dictionary files `[c_d, e_d)`. Global row `i` maps to the family rows (today's `_dict_rows` SQL), then nr50 ranges `q` in order, then nr90; token_id with offsets; `key = lower(hex(uid))`; `source = 'mmseqs2'`. Written by `io.write_parts(est=60, statistics=["n_slots","key"])` into a temporary directory and renamed | `token_dict` files `part-c_d … part-(e_d−1)` |
| `tokens.write-<w>` (W) | `st-w` from every slot part; `nopu-w` from every route part | `ORDER BY contig_uid, fidx, rn, ord` → `_tapes_of` → `io.write_parts(est=est_tok, max_slots, slots_column="nr90_tokens")` into a temporary directory, with `small_file_floor` = the default for the last range and 0 for the others, then renamed. Refuses unless it wrote exactly the tapes the plan gave its range | `tape_tokens` files `part-a_w … part-(b_w−1)` (the last one possibly merged) |
| `tokens` (merge) | the records of every write and dict part | Links (or copies) the files into `out` after checking their sizes against the records; checks Σ tapes = `n_tapes` and dictionary rows = families + Σ keys; writes `release_def` (`define_release`) as `run` does; returns `run`'s result dict | the tables; its run record is the step's |

Dependencies:

- `route` needs `plan`;
- `join` needs every `route`;
- `number` needs every `join`;
- `slot` needs every `route` and every `number`;
- `dict` needs every `number`, so it can run beside `slot`;
- `write` needs every `slot`;
- the merge needs every `write` and every `dict`.

Every phase's count is fixed in `plan.json` except `D`, which needs the dictionary row count. `D` therefore comes from
the number records, as B-79a's `sort` count comes from phase 1 (`phase_counts`).

## 5. Why the bytes are the same

1. **Family token ids and `n_slots`.** `famcount` per fine range is today's SQL `:508–512`. Every slot and every
   domain row of a protein is in one fine range, so the sum over ranges equals today's sum over `k` ranges. The
   ranking is today's statement, over the same multiset of (src, key, n) rows.
2. **Cluster token ids and `n_slots`.** Each protein has exactly one key per level (`arg_max` per `member_uid` over
   all its rows, which all sit in one fine range with global `fidx`/`rn`). Key range `q` holds every protein whose
   key falls in `q`, so Σ `n` over the key's proteins equals today's run length. Today's global local id is the
   number of distinct keys before it, which is `off_L[q]` (distinct keys in ranges < q) plus its rank inside `q`.
   Distinct keys are counted only from slots that carry them, as today ("keys that occur on at least one slot").
   `cluster_member` rows of proteins on no slot never reach `cnt`.
3. **Slot tokens.** Per fine range this is today's SQL, given identical `famkeys` and identical (pu → token)
   rows. The canonical family is today's `arg_min` over the same domain rows.
4. **Tape order and file cuts.**
   - The order key (`contig_uid`, `fidx`, `rn`, `ord`) is unique, so each write range's sort yields today's
     sequence, restricted to that range.
   - `est_tok` is exact: the plan reads Σ `n_slots`, which contract C-04 says equals Σ len(protein_uids)
     (`contracts.py:228`), and the route parts check it on the actual lists (§4). Then `N = max(1, M // est_tok)`
     reproduces `_PartSource`'s cut rule: the first `i ≥ 1` with `(i+1)·E > M`.
   - `W = max(1, min(P, n_tok_files // 2))` when `n_tok_files ≥ 2`, else 1. Ranges get ⌊n/W⌋ or ⌈n/W⌉ consecutive
     files, the larger ones last, so the last range holds ≥ 2 files whenever there are ≥ 2.
   - Boundary keys: one DuckDB statement over the tapes' (`contig_uid`, `fidx`, `rn`) in sort order, streamed;
     Python counts the rows and keeps those at ranks `a_w · N`. The sort spills, so memory stays bounded. It covers
     ~14.5 M rows at `r26.11.4` and ~55 M at 1.1 Tbp (*derived*).
   - A range's first file starts at global row `a_w · N` with zero bytes held, exactly as global part `a_w` does,
     so `write_parts` over the range cuts at the same rows.
   - Row groups restart per file (`write_table`), so they are the same.
   - The tail merge: the global rule merges the last two files when the last file is under the floor. Only the
     last range passes the floor, and it owns both files, so `write_parts` makes the same decision on the same
     bytes. Every other range passes 0, which disables the merge, matching the global run, where only the true tail
     merges.
5. **Dictionary.** Its rows are in token order: families by (src, key), then nr50, then nr90, each by local id,
   which is `q` order then key order. Files are cut at `N_d = max(1, M // 60)`, with the same range, rename and
   tail-merge argument as `tape_tokens`. Statistics (`n_slots`, `key`) come from the same `write_table` options.
6. **Run order.** No part reads another part's records except the published ones, and every read is in a fixed
   order: parts by index, files by name. Parallelism and run order therefore cannot change any input.

## 6. Bounded memory (AGENTS §4.1)

Every part holds one DuckDB connection under `memory_limit` plus Python batches: at most about `ROUTE_HELD_ROWS`
held by a router, one Arrow batch of 122,880 rows, and `_tapes_of`'s one held tape. Every join statement runs over a
fine range picked by today's `n_ranges` rule over that part's own inputs. That bounds the build side at
`memory_limit / RANGE_ROW_BYTES` rows, the same as today, and no range is larger than today's. Every sort and
aggregate is a DuckDB statement that spills. The number parts stream sorted runs with no join, which is why
`_number` exists (B-46). The plan's boundary sort spills too. Each part should therefore peak at or below the
one-process build, and the test bar is exactly that (§9, as in B-79a).

## 7. CPU estimates, parts and wall time

Shares per phase (*estimate*, from the §2 profile):

- route 0.15 (slot + member route 12.9%, with margin);
- join 0.47 (step 2's 32%, plus the sub-route ≈ the route again, plus the domain reads);
- number 0.25 (16.9% + 6.2%);
- slot 0.22 (13.8% + sub-route + routing by write range);
- write 0.13 (11.2%);
- dict 0.03;
- merge 0.01;
- plan: about 1 CPU-minute at 1.1 Tbp (*estimate*; one column scan and one sort of ~55 M short rows).

The shares sum to 1.26, a margin for the runs read twice (B-79a used 1.1). Rule, as in B-79a's `parts_for`:
`P = 1` while the one-process estimate is ≤ `PART_TARGET_CPU_MIN` (60). Otherwise
`P = max(ceil(whole/60), ceil(0.47 · whole / (0.8 · cpu_min_per_process)))`, capped at `MAX_PARTS = 32`. There is no
nibble limit here.

| release | whole (*derived*) | `P` | largest part (*estimate*) |
|---|---|---|---|
| `r26.11.4` (310.0 M slots) | 129.9 | 3 | join 20.4 CPU-min |
| ~1.1 Tbp (1.188 × 10^9 slots) | 497.9 | 9 | join 26.0; number 13.8; slot 12.2; route 8.3; write 7.2 (W = 9); dict 14.9 (D = 1); merge 5.0 |

Every part is far under 240 (80% of 300) and under the 60 target. The per-part estimate goes in each record, from the
part's actual share: rows for route, join, slot and write; keys for number; files for dict. This follows B-79a's sort
records.

Wall time at 1.1 Tbp with ≥ 9 parts running at once (*estimate*): about 8 + 26 + 14 + 12 + 7 + 5 ≈ 72 CPU-minutes on
the critical path, dict running beside slot, so ~1.2–1.5 h of wall time against ~8.3 h in one process.

## 8. Scratch

Runs are kept until the merge, as in B-79a. They live in the scratch directory and are counted by the A-42 guard.
Estimate for `r26.11.4`, synthetic bytes per row (*measured*) × `r26.11.4` rows (*measured*), so an *estimate*:

| run | bytes |
|---|---|
| route `slots` | 21.0 × 310.0 M = 6.5 GB |
| route `members` | 40.5 × 490.2 M = 19.9 GB |
| join `cnt` | ~30 × 2 × 245.1 M = 14.7 GB (the per-row figure is itself an *estimate*) |
| number `tok` | 22.8 × 2 × 245.1 M = 11.2 GB |
| number dictionary runs | 20.4 × 232.6 M = 4.7 GB |
| slot `st` | ~15 × 310.0 M = 4.7 GB (an *estimate*: more domains than the synthetic store) |
| outputs | 8.9 GB (*measured*) |

That is **~71 GB at `r26.11.4`, ~270 GB at 1.1 Tbp** (×3.83, *derived* from the estimate). The one-process build's
own scratch is about the same, ~75 GB at `r26.11.4` (*estimate*: the same per-row bytes, with `base` 16.5 GB and
`tokrun` 9.6 GB in place of `cnt`), plus its final sort's spill. Parts do not make scratch worse.

Optional pruning (§11): once every part of the next phase is published, a phase's consumed runs could be deleted:

- `members` after join;
- `cnt` after number;
- `slots` and `tok` after slot;
- `st` after write.

Peak scratch would then be ~41 GB at `r26.11.4` and ~158 GB at 1.1 Tbp (*estimate*). The cost is that redoing a lost
later run means redoing its producers first.

## 9. Records, `ArtifactSpec`, release partitions

**`ArtifactSpec`** in `src/biobox/registry/schemas.py`:

```
"tokens_plan": ArtifactSpec(name="tokens_plan", layer="L3", location="l3/tokens_plan",
    partition_keys=("release", "tape_version"),
    pattern=r"(plan|route-\d{5}|join-\d{5}|number-\d{5}|slot-\d{5}|write-\d{5}|dict-\d{5})\.json",
    in_manifest=False, small_ok=True, doc=...)
```

It is not in the schema locks, so no lock regeneration is needed. `run-step` refuses paths nothing claims
(`runstep.py:596`, `:650`), which is why the records need this spec.

**Records.** Sorted-key JSON, written once, under a temporary name and renamed (B-79a's `_write_json`). No absolute
path. Every part's record carries `plan_sha256`, `files` {rel: bytes, sha256, rows} and `cpu_min_estimate`. In
addition:

| record | holds |
|---|---|
| `plan.json` | version, release, tape_version, stages, libraries in precedence order, without_clusters, P, W, memory_limit, max_file_bytes, max_slots, inputs {tapes, cluster_member, domains+lib} {path, bytes}, route groups `[[fi, i], …]` with their Σ `n_slots` and member rows, `n_tapes`, `n_slots`, `est_tok`, `N`, `n_tok_files`, write ranges {files [a, b), lo {contig_uid hex, fidx, rn}}, estimates |
| `route-g` | rows by `r` and `w`; exact slots and tapes |
| `join-r` | `k_r`, `cnt` rows by (level, q), `famcount` rows |
| `number-q` | keys and Σ `n_slots` per level; `tok` rows by `r` |
| `slot-r` | rows by `w` |
| `write-w` / `dict-d` | the published files with their rows and sha256 |

**AGENTS §3.4.** Token ids appear only in:

- the scratch runs `st-w`;
- the published files, in their `release=` partitions as today.

Number runs hold *local ranks*, not token ids. Records hold only counts (key counts per range, rows). Offsets are
prefix sums of those counts, never stored token ids. No token id crosses the CLI: parts print counts. To keep even
scratch inside a release partition, the work directory should be
`<tmp>/biobox-tokens/release=<R>/tape_version=<tv>/<root key>/`, removed once the merge is published. B-79a's
`work_dir` is `<tmp>/biobox-postings/<R>.<tv>.<key>`.

## 10. Resume and `build-stage`

Resume follows B-79a.

- A part with a record is passed over.
- A killed part leaves an intent and runs again from a fresh temporary directory (`_fresh`).
- Before each phase, a published part whose runs are missing or have another size or sha256 (`part_problem`) is made
  again with `--redo`. The redo must reproduce its record; if it does not, the build stops and names the part.

Redo relies on the scratch runs being deterministic: one DuckDB thread, insertion order preserved. B-79a relies on
the same thing. If that fails, the build stops; it does not write different bytes.

`stage.py`, tokens step only:

- `_tokens_split`: the one-process estimate over the release's tape slots, from the `contig_tapes` footers (the
  `protein_uids` leaf `num_values`: 310,010,488 at `r26.11.4`, 0.0025% over exact, *measured*), compared with
  `PART_TARGET_CPU_MIN`, or `Build.tokens_parts`, or an existing plan;
- `tokens_steps`;
- `_tokens_in_parts`, which runs the phases as `_run_shards` single-threaded jobs, then the merge under the step
  name `tokens`;
- `_redo_lost_tokens`;
- `steps()` keeps the umbrella name `tokens`.

The B-79a functions are not touched (the card allows the tokens step only).

`train_est.py`:

- `TOKENS_PART_PREFIX = "tokens."` and `TOKENS_PLAN_DIR = ("l3", "tokens_plan")`;
- the projection sums `tokens.*` plus the merge under `tokens` (gene-scaled), as it does for postings;
- `check_rates` takes the estimate of `tokens.plan` and of the merge `tokens` from `plan.json`'s `cpu_min_estimate`,
  and the estimate of each part from its own record (a `_postings_estimate` twin, or one lookup keyed by prefix);
- `DEC-43`'s 24 CPU-minute floor still applies, so at `r26.11.4` scale most parts go unjudged.

## 11. Risks and open questions

1. **Scratch pruning** (§8): keep everything until the merge, as B-79a does, at ~270 GB at 1.1 Tbp (*estimate*); or
   prune consumed runs to ~158 GB and accept recursive redo. This is a decision for the orchestrating session or the
   PI, given A-42's guard.
2. **Phase shares** are from a 1.2 M-slot store, where `k = 64` and per-statement overhead weighs more. The B-79b test
   must fit them on the 100× synthetic store and check measured parts against their estimates within 20%, as card
   B-78b's bar requires. `_number`'s absolute time differs by 21% from the card's figure (§2). It is reported here,
   not acted on.
3. **The one-process peak of 7.14 GB** against a 2 GB DuckDB limit is unexplained (Arrow buffers, Parquet readers
   over ~257 files, or DuckDB allocations outside its limit). The parts' bar is "≤ the one-process build", not
   "≤ 2 GB".
4. **`catalog.retire_release`** removes only `cluster_plan` records (`catalog.py:1168`). `postings_plan` records
   already outlive a retire, and `tokens_plan` would too. `catalog.py` is not in either card's **Files**.
5. **Byte identity of the dictionary write range** reads `dict-L` runs from row offsets. A test with `N_d` smaller
   than one key range's run, so that one file spans several ranges and both levels, is required (§12).

## 12. Existing tests that pin behaviour (must pass unchanged)

- `tests/r2/test_micro_s0_l3.py`:
  - against the in-memory oracle `_oracle_tokens`: `test_b09_tokens_equal_the_in_memory_oracle`,
    `…canonical_families_and_cluster_keys_on_synthetic_mappings`, `…a_non_cds_slot_has_null_tokens_at_every_level`,
    `…tapes_without_slots_get_three_empty_lists`;
  - layout and determinism: `…tape_token_row_groups_hold_whole_contigs_within_max_slots`,
    `…parts_are_cut_at_max_file_bytes`, `…token_bytes_do_not_depend_on_the_run_or_on_input_layout`,
    `…token_files_conform_and_the_manifest_accepts_them`, `…tokens_never_load_every_tape`;
  - range independence and refusals: `test_b46_token_bytes_do_not_depend_on_the_number_of_protein_ranges`,
    `test_b46_memory_limit_sets_the_number_of_ranges`, `test_b09_refusals`;
- `tests/r2/test_tokens_memory.py` (B-46 scaled limit, oracle); `tests/r2/test_tokens_refuse_unclustered.py` (B-51);
- `tests/r1/test_l3.py::test_token_id_bit_layout_known_answer`;
- `tests/r2/test_micro_s0_parts.py`, `tests/r2/test_builders_out.py`, `tests/r2/test_build_stage.py` (step order
  `cluster, tokens, postings, dim`), `tests/r1/test_c38a_depths.py`;
- `tests/r2/test_b79a_postings_parts.py` (postings read the tokens);
- `tests/r0/test_registries.py` (artifact locations are unique, and table names are distinct from artifact names).

## 13. Test plan: `tests/r2/test_b79b_tokens_phases.py`

The oracle is `tokens.run`, left unchanged, on a copy of the same inputs. Because the parts reuse helpers and SQL
with it, each byte-identity case also compares the result with the independent in-memory loop
`test_micro_s0_l3._oracle_tokens` (AGENTS §5.2). The test fails first because `tokens.plan` does not exist.

1. **micro-S0**, `P ∈ {1, 3, 8}`, each phase's parts in shuffled orders (seeded): the `token_dict` and `tape_tokens`
   trees are byte-identical, `run`'s result dict is equal, and `_oracle_tokens` agrees.
2. **Forced cuts.** A small `max_file_bytes`, so there are many files and `W > 1`, and `N_d` smaller than one key
   range's run. `io.write_parts` is wrapped with a `small_file_floor` between one file and `max_file_bytes` for both
   builds, so the tail merge happens. Byte-identical; the last range holds ≥ 2 files.
3. **Ties.** A fixture where one `contig_uid` is in two stages, with `max_file_bytes` chosen so that a write boundary
   falls between the two rows. Byte-identical.
4. **B-46 synthetic store** (two stages, non-CDS slots, empty tapes, two libraries, a model twice on a protein) at
   `LIMIT = "50MB"`, so the parts sub-split. `P ∈ {1, 3, 8}`, byte-identical.
5. **The 100× synthetic store** (`test_scale_layout`, its scaled `write_table`, as B-79a). `P ∈ {1, 3, 8}`, plus
   forced cuts. Byte-identical.
6. **Memory.** Each part, run as its own process (`ru_maxrss`), peaks at or below the one-process build on the same
   store (K-02).
7. **Estimates.** At `SLOTS_1_1_TBP`, the one-process estimate is > 300; every part, the plan and the merge are
   < 240; the parts' sum ≥ the one-process estimate; a small release gives `P = 1`. On the 100× store, measured part
   CPU is within 20% of each record's estimate.
8. **Resume through `build-stage`** (real `run-step` processes, as B-79a): a part killed by a hook runs again alone;
   a part whose runs are deleted is made again with `--redo` to its record; a record of another plan, or changed
   input sizes, is refused; the published files equal the one-process build's.
9. **Records and partitions.** No record holds an absolute path or a key named for token ids. Every file written
   under `out` is in `l3/token_dict/release=R/`, `l3/tape_tokens/tape_version=tv/release=R/`,
   `l3/tokens_plan/release=R/tape_version=tv/` or the `release_def`. The plan refuses a release whose tokens exist.
10. **`train_est.py rates`** judges `tokens.<part>` and the merge `tokens` against the estimates in their records.

None of these needs MMseqs2, so they run on GitHub Actions. micro-S0 clusters with MMseqs2 where it is on PATH, and
otherwise writes stand-in clusters (`test_micro_s0_l3._stand_in_clusters`). The stand-in `cluster_uid` is
`bytes([p[0] % g, len(level)]) * 8`, so every key lands in the first key range. That is a useful skew case: empty
number parts and offsets of 0 must still give the same bytes. The synthetic stores have uniform uids.

## 14. Implementation notes (2026-12-03, after review)

The orchestrating session approved the note and answered §11. Keep every run until the merge, as B-79a does. Use the
`release=<R>/tape_version=<tv>` work directory. Card B-81 handles retire of part records. stage.py repeats B-79a's
pattern for the tokens step only. The implementation differs from the note in five places:

1. **Fine ranges.** Each join and slot part splits its range into `ceil(k_run / P)` ranges. `k_run` is `run`'s own
   `n_ranges` over the release totals, computed in the plan. The note had each part apply `n_ranges` to its own
   inputs, which gives ranges up to twice `run`'s size and ran out of the scaled 50 MB limit on the B-46 store
   (*measured*, wilkcomp02, 2026-12-03).
2. **Row groups of the routed runs.** A part routes into few files, so `_route`'s default would write row groups of
   ~1 M rows, and a DuckDB reader under a 50 MB limit failed on them. `_route` now takes an optional `held_rows`
   (default unchanged, so `run` is untouched), and the parts pass `io.ROW_GROUP_ROWS`.
3. **The write part's sort.** The slots without a protein are first written in the slot-token schema. The sort then
   reads one `read_parquet` over all files, as `run` does. A UNION ALL of two scans ran out of the same 50 MB limit.
4. **Peak memory.** It is measured as `VmHWM` from `/proc/self/status` in each child process. `getrusage`'s
   `ru_maxrss` survives `execve` on Linux: every child of the pytest process reported the parent's 841,828 kB
   (*measured*), so the check passed for no reason. On the 100× store, one process peaks at 427,820 kB and the parts
   at ≤ 333,104 kB (*measured*, VmHWM, wilkcomp02, 2026-12-03). B-79a's
   `test_each_part_peak_rss_at_most_one_process` uses `ru_maxrss` and so has the same flaw. That test is not in this
   card's **Files**.
5. **Measured CPU within 20% of each part's estimate** (§13 item 7, second half) is not tested. On the 100× store,
   fixed costs (interpreter and DuckDB start, ~330 MB of imports) dominate each part, as in B-79a, which does not test
   it either. The 1.1 Tbp estimate test is in place.
