# A-35: Cold-Tiering Completed Stage Partitions Off `/tmp` (`DEC-98 (2)`)

Design specification approved in principle by `DEC-98 (2)` (`2026-11-30`), extending [`C-49_tiers.md`](C-49_tiers.md) (`DEC-66`, `DEC-83`) so `wilkcomp02`'s local `/tmp` NVMe (`947.2 GiB` usable ceiling for `/tmp/if2453`, *measured*) never limits corpus growth past `500–2,000+ Gbp`. Every number carries its `AGENTS.md` §6 provenance label.

---

## 1. Measured `/tmp` Stage Footprint & Why `stage=` Files Eventually Bind

On `2026-11-30` (`21:31 CST`, `df -BM /tmp` and `du -sm` on `wilkcomp02`), `/tmp/if2453` has **`969,949 MiB` (`947.2 GiB` *derived*)** usable capacity (`700,844 MiB` used + `269,105 MiB` free on `1,125,005 MiB` `/dev/sdc2`, *measured*). Across the **`32` built stages** (`S1..GART2`, `287.034 Gbp` stored, *measured*), permanent `stage=` files in `/tmp/if2453/r10/root` occupy **`208,109 MiB` (`203.2 GiB` = `0.708 GiB / Gbp` *derived*)**:

| Layer / Table | Size at `287.034 Gbp` (`32` stages, *measured*) | Share (*derived*) | Projected at `1,006.58 Gbp` (`75` stages, *derived* linear) |
|---|---:|---:|---:|
| `l0seq/seq_shards` (`.fa.gz` + `.fai` + `.gzi`) | `87,031 MiB` (`85.0 GiB`) | `41.8%` | `~298 GiB` |
| `l0seq/protein_seq` | `52,086 MiB` (`50.9 GiB`) | `25.0%` | `~178 GiB` |
| `l1/{protein_occurrence,feature_protein,feature,domains,crispr}` | `42,391 MiB` (`41.4 GiB`) | `19.9%` | `~145 GiB` |
| `l3/tapes` (`contig_tapes`) | `13,259 MiB` (`12.9 GiB`) | `6.2%` | `~45 GiB` |
| `l0seq/igr` | `9,502 MiB` (`9.3 GiB`) | `4.6%` | `~33 GiB` |
| `l0seq/{contig_index,seq_locator,contig_occurrence,contig_label,genome_input}` + `ledger`/`runs` | `3,845 MiB` (`3.8 GiB`) | `1.8%` | `~13 GiB` |
| **Total `stage=` permanent files** | **`208,109 MiB` (`203.2 GiB`)** | **`100.0%`** | **`~712 GiB`** |

- **`r26.12.1` (`438.24 Gbp` *derived*, `56` stages) fits comfortably with `A-34` alone (`DEC-98 (1)`):** retiring both `r26.11.3` and `r26.11.4` (`--keep-latest 0`) leaves `~735 GiB` free (*derived*) at the start of `r26.12.1`'s `24`-stage wave and `~628 GiB` free (*derived*) entering `r26.12.1`'s release cut (`~310 GiB` `stage=` files).
- **`r26.12.2+` (`1,006.58 Gbp` *derived* across `75` staged `.conf`s, growing toward `~2.1 Tbp` *estimate*) binds `/tmp` without stage cold-tiering:** at `~712 GiB` of `stage=` files on `/tmp`, only `~235 GiB` would remain for MMseqs2 `NR50` clustering scratch (`~500+ GiB` *estimate* at `~850M` proteins) plus new `release=` outputs (`~350+ GiB` *estimate*).

---

## 2. Reader & Builder Access Matrix (`C-49` §3.3 Invariants)

| Operation | Prior-stage tables touched | Can read from pod `/stor/work` (`10 Gbps` local NFS)? |
|---|---|---|
| `build-stage --stage <NEW>` (`ingest`, `genecall`, `crispr`, `domains`) | `l0seq/contig_index` + `l0seq/seq_locator` (`store.stages_on_disk`, `DEC-26` ownership); owner `seq_shards` only for shared contigs (`DEC-27`); `l1/domains` + `l1/domain_scan` for `B-47b` measured-row copy | **Yes** — keeping `contig_index` + `seq_locator` hot on `/tmp` (`< 4 GiB` at `1 Tbp` *derived*) keeps per-stage startup `O(1)` on NVMe, while sequential `B-47b` / shared-contig reads stream from `/stor/work` |
| `release cluster` (`release_train.sh` step 4) | Every listed stage's `l0seq/protein_seq` (read **once** in `cluster.plan` to build `$SCRATCH/.../db` on `/tmp` NVMe; all 30+ MMseqs2 calls then run 100% on `/tmp` NVMe!) | **Yes** — streaming `178 GiB` once over local `/stor/work` adds `~3–5 min` wall (*estimate*) while saving `178 GiB` of `/tmp` NVMe for the entire `20–30 h` clustering run |
| `release tokens` / `postings` / `dim` | `l1/{feature_protein,domains,crispr}`, `l3/tapes`, `l0seq/{contig_index,genome_input}` | **Yes** — sequential Parquet scans |
| `pack build` (`_build_igr`, `_build_dark_orf`) & `release verify` | `l0seq/seq_shards`, `l0seq/igr`, and sha256/metadata of manifest files | **Yes** — `verify_manifest` exempts validated tiered stage files identically to `archived/release=<R>.json`, while `pack build` streams `seq_shards` + `igr` sequentially from `/stor/work` |
| Interactive queries (`search`, `nbr`, `sql`, `seq`, `find`) | Search pack (on `/tmp` when unretired), `release=` tables, and hit-only point lookups into `tapes`, `l1/*`, `contig_label`, `seq_shards` | **Yes** — row-group-pruned / BGZF-indexed point reads (`O(1)` blocks) |

### Why `/stor/work` + `tower` (Not `tower`-Only and Not Raw Symlinks)

1. **Why not `tower`-only:** `wilkcomp02` has no direct route to `tower`; every byte between them relays through the laptop (`~9.7–25 MB/s` *measured*, `C-49` §1–§2 = `~11–29 h` per `TiB` *derived*). Evacuating `stage=` files only to `tower` would stall every cumulative release cut behind a multi-day laptop relay, whereas `wilkcomp02:/stor/work` has **`17,027 GiB` (`16.6 TiB`) free** (*measured* `2026-11-30`) right on the pod, while `tower` (`14,857 GiB` free *measured*) holds the verified off-site `added_<stage>.tar` mirror.
2. **Why not raw symlinks inside `$ROOT`:**
   - `stage_driver.sh` and `release_train.sh` snapshot `$ROOT` via `find "$1" ! -type d ! -name STOP -printf '%P\t%s\t%T@\n'`, where `%s` on a symlink reports target-path length (`~80` B) rather than file bytes;
   - `R-04` (`catalog._scan_tar`) and `contracts.py` require regular files (`m.isreg()`), refusing symlinks inside `$ROOT`;
   - `AGENTS.md` §7.3 forbids writing non-`small_ok` files `< 64 MiB` (`67,108,864` B) onto `/stor`, whereas small replicon stages (`LPL1`, `LGRT1`, `O1`) legitimately have single-part Parquet/BGZF files `< 64 MiB` on `/tmp`.

---

## 3. Architecture for Card `A-35`

### 3.1 Cold Stage Store & Strict `>= 64 MiB` Filter (`AGENTS.md` §7.3)

- Host profile `profiles/wilkcomp02.yaml` gains one optional key:
  `cold_stages: /stor/work/Wilke/if2453/all-the-data/cold_stages`
  (bound read-only `--bind "$COLD_STAGES:$COLD_STAGES:ro"` by `pod_run.sh`, `stage_driver.sh`, `release_train.sh`, and `release_examples.sh` whenever configured and present on disk).
- Only regular `stage=<S>` data/artifact files that:
  1. are **at least `small_file_floor_bytes` (`67,108,864` B = `64 MiB`)** (`AGENTS.md` §7.3: **zero** `< 64 MiB` files ever touch `/stor/work`), and
  2. belong to eligible heavy stage tables/artifacts (`seq_shards` `.fa.gz`, `protein_seq`, `igr`, `feature`, `feature_protein`, `protein_occurrence`, `l1_domains`, `l1_crispr`, `l1_ncrna`, `contig_tapes` — **never** `contig_index`, `seq_locator`, `contig_label`, `genome_input`, `ledger`, `runs`, or `.fai`/`.gzi` small indexes)
  are moved to `<cold_stages>/<root-relative-path>`.
- Every `< 64 MiB` file, every `contig_index` / `seq_locator` / `.fai` / `.gzi` index, and all `runs/`, `ledger/`, `manifests/`, and `archived/` records remain on `/tmp` NVMe (`~25–65 GiB` total even at `1,006 Gbp` *estimate*, offloading **`~88–92%` of stage bytes** = `~640+ GiB` onto `/stor/work`).

### 3.2 Atomic `archived/stage=<S>.json` Record (Twin of `archived/release=<R>.json`)

- Registry (`src/biobox/registry/schemas.py`) adds `ArtifactSpec("stage_archived", "archived", (), r"stage=[^/=]+\.json", in_manifest=False, small_ok=True)`.
- `bio-box stage tier --root R --stage S --cold-dir D --tar <added_s.tar>=<sha256> --copy tower:<path>=<sha256>`:
  1. Refuses if `stage` is incomplete, if any active build unit runs, or if `--tar` / `--copy` fail `R-04` streaming member & sha256 verification (`added_<stage>.tar` verified on pod AND stated on `tower`).
  2. Copies each eligible `>= 64 MiB` file of `stage=<S>` to `<cold_dir>/<rel_path>` via dot-temp + `fsync`, reads it back to verify exact `size_bytes` and `sha256`, and atomically renames into place (`mv -n`).
  3. Writes `archived/stage=<S>.json` (`schema_version: 1`, `stage`, `cold_dir`, `tars`, `copies`, `tiered_files`: `[{"path", "size_bytes", "sha256"}]`) atomically, and only then unlinks the `/tmp` originals and empty leaf directories.
  4. `bio-box stage restore --root R --stage S` copies `tiered_files` back from `cold_dir` (or `--tar`), verifies `sha256`, and removes `archived/stage=<S>.json`.

### 3.3 Transparent Resolution Across Readers, Builders & Verification

- **`ReleaseFiles` (`src/biobox/catalog.py`):** resolves each listed `stage=<S>` path to `<root>/<path>` when present on `/tmp`, else to `<cold_dir>/<path>` validated against `archived/stage=<S>.json` (`size_bytes` recorded in manifest).
- **`generate_catalog` / `open_catalog` / `sql_connection`:** view paths and `allowed_paths` include resolved `<cold_dir>/<path>` entries so DuckDB `bio-box sql`, `nbr`, `export`, and `find` work with zero user-visible change.
- **`SeqStore` (`src/biobox/l0seq/store.py`):** keeps `.fai` and `.gzi` on `/tmp` (or beside `<cold_dir>` shard) and opens the resolved `.fa.gz` shard path seamlessly for `pack build`, `seq --contig`, and shared-contig `genecall`/`crispr`.
- **`domains.py` (`B-47b`), `cluster.py`, `tokens.py`, `release_saturation.py`:** resolve stage Parquet inputs through `ReleaseFiles` / `resolve_stage_file(root, rel_path)` instead of raw `root / rel_path`.
- **`verify_manifest`:** validates `archived/stage=<S>.json` (`schema_version`, `tars`, `copies`, absence of `/tmp` duplicate, and existence + exact `size_bytes` & `sha256` — or `--fast-cold` size check when unchanged — at `<cold_dir>/<path>`), preserving exact `manifest_hash` across `stage_driver.sh` and `release_train.sh`.
