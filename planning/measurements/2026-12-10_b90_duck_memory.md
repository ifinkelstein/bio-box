# One override for DuckDB's memory cap, `BIOBOX_DUCK_MEMORY_LIMIT` (card B-90)

`r26.12.1`'s train stopped in `dim.owner_problem`. This note gives the stop (section 1), the connections and their
caps (section 2), what the override changes and what it does not (section 3), the tests (section 4) and the value to
use on OCI (section 5).

## 1. The stop

*Measured*, OCI, 2026-12-10 07:34 UTC, `train_r26_12_1/logs/c46-train-rel-1.log` (card B-90): `build-stage --stage
GBRMGD --release r26.12.1 --stages S1..GBRMGD` failed in `dim.owner_problem` -> `_views`, at `CREATE TEMP TABLE own
AS SELECT DISTINCT stage, contig_uid, contig_len FROM (<contig_index of 56 stages>) WHERE is_default_variant`, with
`_duckdb.OutOfMemoryException: failed to allocate data of size 512.0 MiB (1.7 GiB/1.8 GiB used)` under the
connection's fixed `2GB` (`genecall.DUCK_MEMORY_LIMIT`); peak `3.19 GB`, host `495 GiB` free.

`contig_dim` is a function of every stage of the release, so the statement cannot be bounded by a stage as card B-89
bounded ingest's merge. The same holds for the train's later release-wide steps (tokens, postings, clustering's
sorts), which run under fixed `1GB` and `2GB` caps over a release `1.6x` `r26.11.4`'s proteins.

**The failure scales down** (unlike B-89's): reproduced with this card's generator (`_release` in the test file:
`contig_index` and `genome_input` written directly, every contig a default variant with one genome), DuckDB `2.0.0`
in the test image, threads 1, `dim.owner_problem` with its connection's cap monkeypatched (*measured*, `wilkcomp02`,
2026-12-10, a probe run through `scripts/pod_pytest.sh`, not kept):

| contigs (stages x each) | 8MB | 16MB | 32MB | 64MB | 128MB | 256MB | 512MB | 1GB |
|---|---|---|---|---|---|---|---|---|
| 10,000 (4 x 2,500) | out of memory | out of memory | 0.2 s | 0.1 s | 0.2 s | 0.2 s | 0.2 s | 0.2 s |
| 2,000,000 (8 x 250,000) | out of memory | out of memory | out of memory | out of memory | 36.4 s | 31.8 s | 25.4 s | 23.6 s |
| 8,000,000 (16 x 500,000) | out of memory | out of memory | out of memory | out of memory | out of memory | out of memory (161.4 s) | 181.1 s | 169.5 s |

The smallest cap that runs the statement grows with the release, linearly above a floor: `32MB` for 10,000 contigs,
`128MB` for 2,000,000, `512MB` for 8,000,000, that is between `34` and `67` bytes of cap per default contig at both
larger sizes (*derived*: `64 MiB` and `128 MiB` over `2,000,000`; `256 MiB` and `512 MiB` over `8,000,000`). The
process's peak was `1.38 GB` at 2,000,000 contigs and `1.53 GB` at 8,000,000 (`ru_maxrss`, the probe process's
high-water mark over all its runs). So test (d) is the stop at test size, not a stand-in.

## 2. The connections and their caps

Every `duckdb.connect` in `src/biobox` that sets a fixed `memory_limit` (28, *measured*: `rg -n '"memory_limit": '
src/biobox` at `plan/task-cards` 13180e9 and at `cfeed35`, the same set):

| module | connections | cap | constant |
|---|---:|---|---|
| `l0seq/store.py` (ingest, `_duck`, labels) | 3 | `1GB` | `store.DUCK_MEMORY_LIMIT` |
| `l0seq/inputs.py` | 2 | `1GB` | `inputs._DUCK_MEMORY_LIMIT` |
| `ledger.py` (checks) | 1 | `1GB` | `ledger._DUCK_MEMORY_LIMIT` |
| `l1/domains.py` (shared-contig stream) | 1 | `1GB` | `domains.DUCK_MEMORY_LIMIT` |
| `catalog.py` (`_two_domains`, the family check; not in the card's list) | 1 | `1GB` | literal |
| `l1/genecall.py` | 2 | `2GB` | `genecall.DUCK_MEMORY_LIMIT` |
| `l1/igr.py`, `l3/tapes.py`, `dim.py` (`run`, `owner_problem`), `stage.py` (held bases) | 1, 1, 2, 1 | `2GB` | `genecall.DUCK_MEMORY_LIMIT` |
| `l1/crispr.py` | 2 | `2GB` | `crispr.DUCK_MEMORY_LIMIT` |
| `l1/ncrna.py` | 3 | `2GB` | `ncrna.DUCK_MEMORY_LIMIT` |
| `l2/cluster.py` (`member_cluster`, `_prepare_level`, `index_rows`, `_duck`) | 4 | `2GB`, or the caller's `memory_limit` | `cluster.DUCK_MEMORY_LIMIT` |
| `l3/tokens.py` (`run`, `_connect`) | 2 | `2GB`, or the caller's `memory_limit` | `genecall.DUCK_MEMORY_LIMIT` |
| `l3/postings.py` (`run`, `_connect`) | 2 | `2GB`, or the caller's `memory_limit` | `genecall.DUCK_MEMORY_LIMIT` |

Not changed, because their cap is not fixed: `search/export.py` (`_Store.__enter__`) and `search/arrays.py`
(`_connect`) scale theirs with their threads and the cgroup (`search.export.duck_memory_limit`, card W-42; a
different function of the same name), and `catalog.open_catalog` takes its caller's (`bio-box catalog
--memory-limit`). The scan of test (b) names these three as its only exemptions.

## 3. What the override changes

`io.duck_memory_limit(default)`: `BIOBOX_DUCK_MEMORY_LIMIT` when it is set and not empty, else `default`; a value that
is not digits then `MB` or `GB` raises `ValueError` naming the variable. Each connection above passes its own
constant through it at the `duckdb.connect` call, and nowhere else:

- threads, temporary directories and `preserve_insertion_order` are unchanged;
- `tokens.n_ranges` (the protein ranges of tokens and postings) and the `memory_limit` that `tokens.plan` and
  `postings.plan` record in `plan.json` read the caller's value, not the override, so the work is cut exactly as
  without it, and the plans are byte-identical;
- an explicit `memory_limit` argument (a test's scaled cap, the standalone CLIs' `--memory-limit`) is also overridden
  when the variable is set: the variable is the one switch.

So no output depends on the override (AGENTS §4.3): it only lets DuckDB hold more before it spills or fails. Unset or
empty, every cap is today's.

Into the image: `singularity exec --cleanenv` drops the host's environment. `pod_run.sh` adds `--env
BIOBOX_DUCK_MEMORY_LIMIT=<value>` when the variable is set (and refuses an invalid value with exit 2 before
launching), so `build-stage` and every other unit that `stage_driver.sh` and `release_train.sh` launch through it
receive it; their own short commands in the image (`stage_driver.sh`'s `bb`, `release_train.sh`'s `bb_ro`) add it
the same way. Unset, every command line is today's.

## 4. Tests (`tests/r1/test_b90_duck_memory_override.py`)

(a) The helper's rule: unset and empty give the default; `8GB`, `32GB`, `512MB`, `1GB` are taken; `8G`, `8gb`, `8 GB`,
`1.5GB`, `0GB`, `8GiB`, `8TB`, `80%` and others raise. (b) An AST scan of `src/biobox`: a `duckdb.connect` whose config
sets `memory_limit` without the helper, a config that is not a dict literal, a `config["memory_limit"] = ...` and SQL
`SET memory_limit` all fail it outside the three exemptions; a self-check shows each is found. (c) `dim.run` (12,000
contigs over 3 stages) and `tokens.run` (card B-46's synthetic store at 21,000 slots) at the default and with
`BIOBOX_DUCK_MEMORY_LIMIT=8GB`: every file written is byte-identical (the oracle: the default run), and every capped
connection they open has `8GB` with the variable and never without it. (d) `dim.owner_problem` over 2,000,000
contigs in 8 stages raises DuckDB's out-of-memory error at a `64MB` default (monkeypatched) and returns None with
`BIOBOX_DUCK_MEMORY_LIMIT=1GB` (`1GB`, not more: the test stays near the `1.4 GB` peak measured in section 1 on a
small CI runner). (e) `pod_run.sh` with fakes for `systemd-run`, `nice` and `singularity` (an `exec --cleanenv` that passes
only the `--env` pairs): `build-stage` sees `BIOBOX_DUCK_MEMORY_LIMIT=32GB` when the host sets it, nothing when it is
unset or empty, and an invalid value is refused before launch; `stage_driver.sh`'s `bb` and `release_train.sh`'s
`bb_ro` likewise.

Before the change (*measured*, `wilkcomp02`, 2026-12-10), 29 of the 33 tests failed: the helper missing; the scan
listing the 28 connections; `dim` and `tokens` opening `2GB` connections with the variable set; `owner_problem`
running out of memory with the variable set; `build-stage` and the drivers' helpers seeing `<unset>`; `pod_run.sh`
launching with an invalid value. The 4 that passed are the scan's self-check and the cases with the variable unset,
which must not change. After it, all 33 pass on `plan/task-cards` and on `cfeed35` with the code commit picked.

## 5. The value on OCI

**`32GB`** (*estimate*). The release-wide steps that run one process at a time (`dim.owner_problem`, `dim.run`, the
tokens and postings merges, clustering's member and index sorts) are the ones whose need grows with the release.
For `owner_problem`, section 1 puts the smallest cap that runs it at
`34` to `67` bytes of cap per default contig (*derived*, at 2,000,000 and 8,000,000 contigs). At `67` bytes,
`2GB` holds about `32 M` contigs (*derived*), consistent with the stop; `32GB` holds about `510 M` (*derived*), about
five times `r26.12.2`'s default contigs (*estimate*: under `100 M`, A-32's `29,150,919` owned contigs (the release now named `r26.12.1`) plus the
`~59 M` per-stage distinct contigs staged for `r26.12.2` in `planning/CATALOG_GOAL.md`, plus `r26.12.1`'s own). Each
of these steps is one process with one connection, so at `32GB` each holds at most `7%` of the `460G` scope (*derived*).

The parallel parts (tokens and postings parts, ingest's and gene calls' batches, cluster parts) run up to the hour's
allowance at once (`72` threads on `oci_bm_opt3`, one thread each), each cut by `tokens.n_ranges` or by its batch to
fit the default cap, which the override does not change. Their working set therefore stays what it is today; the
override only stops a part from failing when DuckDB's estimate is short. The cap is a ceiling, not a reservation: if
every one of 72 parts reached `32GB` at once it would be `2.3 TB` (*derived*), far past the train's `MEM=460G` scope,
so this value relies on the parts staying near the sizes they were cut to. A safer choice for a train that runs many
parts at once is `16GB` (`72 x 16GB = 1.15 TB` nominal, *derived*, still past the scope); no value above `6GB`
(`460G / 72`, *derived*) fits the scope at full parallelism, so the scope, not the cap, bounds the worst case.

The PI decides the relaunch and the value.
