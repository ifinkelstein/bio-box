"""Release manifest and generated read-only DuckDB catalog (operation O-CATALOG).

The manifest is the system of record (data_layer_and_tests.md §3.3): every
Parquet file of a release with its table, partitions, sha256, bytes, rows,
row groups and schema hash, and every artifact file (the bgzip sequence shards
and their indexes) with its sha256 and bytes. The catalog is disposable: a
DuckDB file holding only views over explicit file lists (no globs, LY-10) and
the sequence macros of §2A.3. It is built under a temporary name and moved into
place with rename(2); `current.json` is a symlink swapped the same way.

DuckDB cannot read BGZF, so the sequence macros are thin wrappers over Python functions
that `open_catalog` registers on each connection (DEC-17): `seq_get` and `seq_slice` call
`bb_seq`, `seq_get_circular` calls `bb_seq_circular`, `seq_raw` calls `bb_seq_raw`. They
resolve keys through `SeqStore` point lookups, never through SQL on `contig_index` or
`seq_locator`, so a fetch reads O(1) index row groups also when the keys come from a joined
table (AGENTS §4.4, card B-14). `partners_of` calls `bb_partner_counts`, a point lookup of
`tape_tokens` (card B-31), once per query with every partner slot, so each row group is read once
(card B-38).

The stored catalog holds `bb_seq`, `bb_seq_circular`, `bb_seq_raw` and `bb_partner_counts` as stand-in
macros that raise an error naming `biobox.catalog.open_catalog` (card B-34), so a catalog opened with
plain `duckdb` has every view and macro, and the sequence macros and `partners_of` fail there with that
message. `open_catalog` shadows each stand-in on its connection with a temporary macro of the same name
over the real Python function (`<name>_udf`). The lookup macros `default_digest`, `digest_len`,
`contig_len_of` and `token_of` work on a plain connection as SQL that scans the index views or
`token_dict`; `open_catalog` shadows them too, with point lookups over footer statistics (the
`SeqStore` for the first three, card B-31; `TokenKeyLookup` over `token_dict` for `token_of`, card
B-34), so a joined key reads O(1) row groups, not all.

Lookups by a key that a table is not sorted by cannot prune (card B-27): `contig_label` and `member_cluster`
are lookup tables sorted by `contig_uid` and by (`level`, `member_uid`), written beside `contig_occurrence` and
`cluster_member`. The catalog's `contig_label` view reads them (`label_view_sql`), and `open_catalog` raises
the connection's join filter so that keys from a joined table prune to the row groups that hold them
(`set_join_key_filter`). A release over stages ingested before and after card B-27 (`rM.2`) has label files for
some stages only: the view reads `contig_occurrence` for the others (card W-36, `unlabelled_stages`), and
`open_catalog` shadows the view of a catalog built before that card.

`open_catalog` attaches the catalog file read-only to a private in-memory DuckDB instance (card B-34).
Python functions are registered in an instance's catalog, and `duckdb.connect` on one file path hands
every connection of the process the same instance, so a second connection could not register them
again ("Scalar Function with name bb_seq already exists"). With an instance per connection, any number
of connections to one catalog, or to several, live side by side in one process, each with its own
functions, settings and caches, and closing one leaves the others working.

A release names its stages (card B-25): `define_release` writes its `release_def` once, and
`build_manifest` lists only the files of those stages, so a stage written later, or being written
while the release is built, never enters it. A file under `release=<R>` is R's only (card B-33): a
release's manifest lists its stages' files, its own `release=` files, the `tape_version_def` of each tape
version those use, and the unpartitioned files, so a later release's files neither enter an earlier
release's manifest nor stop it verifying. Nor do files a later step adds to one of its stages for a library,
producer, version or step the release does not use there (card C-19: a library scanned after the release was
built); `verify_manifest` still reports a second part beside a file the release lists. Nor do `contig_label` files
a stage gained after the release, when its manifest lists none of that stage's (card C-34, `STAGE_ADDED_TABLES`).

    stages = define_release(root, "rS0.1", ["S0"])   # later: release_stages(root, "rS0.1")
    manifest = build_manifest(root, "rS0.1", stages)
    write_manifest(manifest, root / "manifests/release=rS0.1.json")
    generate_catalog(manifest, root / "catalog/release=rS0.1.duckdb")
    swap_current(root / "manifests", "rS0.1")
    con = open_catalog(root / "catalog/release=rS0.1.duckdb", local_dir="/tmp/if2453")

Query-time readers of a release (the search pack, `nbr`, the search worker, `SeqStore`) open only the
release's files too (card B-28): `ReleaseFiles.of(root, release)` lists them from the release's manifest
when it has one, else from the stages its `release_def` names, one explicit stage directory at a time.

    files = ReleaseFiles.of(root, "rS0.1")
    files.table("protein_occurrence", gene_call_version="pyrodigal-3.6.3")   # [Path, ...]
"""

from __future__ import annotations

import bisect
from fnmatch import fnmatchcase
import hashlib
import json
import os
import re
import shutil
import tempfile
import threading
from collections import OrderedDict
from pathlib import Path

import blake3
import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from biobox import ids, io, layout
from biobox.l0seq.lookup import KeyLookup
from biobox.registry.schemas import ARTIFACTS, TABLES, ArtifactSpec, TableSpec

MANIFEST_VERSION = 3  # 3: the manifest records the release's stages (card B-25)

# Partitions whose value is derived from a file column (biobox.layout buckets): the column and
# how a value maps to its bucket key. A prefix of the sort key is checked from row-group
# min/max; the low byte of a token is not monotone in the sort order, so it is checked by
# reading the column's distinct values.
DERIVED_PARTITIONS = {
    "protein_prefix": ("protein_uid", "prefix"),
    "token_bucket": ("token_id", "low_byte"),
}

# The pair macros' censoring window (card B-11): an anchor on a linear contig is flagged when its +-10-slot
# window is cut by a contig end, whatever k the query asks for (K_MAX of the pair oracle, tests/oracles).
PAIR_K_MAX = 10
PAIR_FLAG_CENSORED, PAIR_FLAG_CROSSES_ORIGIN = 1, 2
# partners_of reads the tape tokens of every anchor's contig; above this many anchor postings it refuses
PARTNERS_MAX_ROWS = 100_000

# The Python functions behind the catalog's macros (card B-34): name -> (parameters, SQL return type, the
# macros that need it). The stored catalog holds each as a stand-in macro that raises; `open_catalog` shadows
# it with a temporary macro over the function `<name>_udf`.
PY_FUNCTIONS = {
    "bb_seq": ("_cuid, _s, _e, _strand", "VARCHAR", "seq_get and seq_slice"),
    "bb_seq_circular": ("_cuid, _s, _e, _strand", "VARCHAR", "seq_get_circular"),
    "bb_seq_raw": ("_rd, _s, _e", "VARCHAR", "seq_raw"),
    # a whole query per call (card B-38; card B-31's bb_slot_tokens was called per contig)
    "bb_partner_counts": ("_w", "STRUCT(t UBIGINT, l BIGINT, p BIGINT)[]", "partners_of"),
}


# Trees under the data root that are not release files: run-step records (runs/stage=<S>/<step>.json,
# card C-02), which hold timestamps and host names; and two trees of roots written before card W-03,
# whose search path wrote the search pack (search_pack/release=<R>/) and search runs
# (search/run=<run_id>/ and search/run_index.json) into the root. Since W-03 nothing writes either
# tree: the pack and the runs live outside the data root (`biobox.search.runner`, "Where things
# live"). They stay listed so that an old root still builds and verifies its manifest.
EXCLUDED_TREES = ("search_pack", "search", "runs")


class LayoutError(ValueError):
    """A file under the data root that does not fit the registry (stray, bad path, bad schema)."""


def schema_hash(schema: pa.Schema) -> str:
    lines = [f"{f.name}\t{f.type}\t{'null' if f.nullable else 'notnull'}" for f in schema]
    return hashlib.sha256("\n".join(lines).encode()).hexdigest()


def compatible_columns(file_schema: pa.Schema, registry: pa.Schema) -> int | None:
    """Number of registry columns a file holds, or None if incompatible (LY-09).

    A file written before a nullable column was appended holds a prefix of the registry's
    fields; every field it lacks must be nullable. Anything else (a removed, renamed,
    retyped or reordered column) is incompatible.
    """
    k = len(file_schema)
    if k > len(registry) or not file_schema.equals(pa.schema(list(registry)[:k]), check_metadata=False):
        return None
    if not all(f.nullable for f in list(registry)[k:]):
        return None
    return k


def classify(rel: str) -> tuple[TableSpec, dict[str, str]] | None:
    """Map a root-relative path to (table, partitions). None: no table claims the path."""
    for spec in TABLES.values():
        loc = spec.location
        if not loc:
            continue
        if loc.endswith(".parquet"):
            if rel == loc:
                return spec, {}
            continue
        if not rel.startswith(loc + "/"):
            continue
        parts = rel[len(loc) + 1 :].split("/")
        dirs, fname = parts[:-1], parts[-1]
        if not fname.endswith(".parquet"):
            raise LayoutError(f"{rel}: not a .parquet file")
        kv = [d.split("=", 1) for d in dirs]
        if any(len(x) != 2 for x in kv) or tuple(k for k, _ in kv) not in key_sets(spec):
            raise LayoutError(f"{rel}: partition path {dirs} does not match {spec.name} keys "
                              f"{' or '.join(map(str, key_sets(spec)))} (LY-05)")
        return spec, dict(kv)
    return None


def key_sets(spec: TableSpec) -> tuple[tuple[str, ...], ...]:
    """The partition key tuples a path of `spec` may use: its `partition_keys`, then its
    `alt_partition_keys` (the ledger: per stage, or per release for a release's own steps, card B-28)."""
    return (spec.partition_keys, *spec.alt_partition_keys)


def all_keys(spec: TableSpec) -> tuple[str, ...]:
    """Every partition key of `spec` over all its key sets, in first-seen order (its view's key columns)."""
    return tuple(dict.fromkeys(k for ks in key_sets(spec) for k in ks))


def classify_artifact(rel: str) -> tuple[ArtifactSpec, dict[str, str], str] | None:
    """Map a path under an artifact location to (artifact, partitions, companion suffix or "")."""
    loc_matches: list[ArtifactSpec] = []
    for spec in ARTIFACTS.values():
        if spec.single_file:
            if rel == spec.location:
                return spec, {}, ""
            continue
        if not rel.startswith(spec.location + "/"):
            continue
        loc_matches.append(spec)
    if not loc_matches:
        return None
    bad_keys: LayoutError | None = None
    has_key_match = False
    for spec in loc_matches:
        parts = rel[len(spec.location) + 1 :].split("/")
        dirs, fname = parts[:-1], parts[-1]
        kv = [d.split("=", 1) for d in dirs]
        if any(len(x) != 2 for x in kv) or tuple(k for k, _ in kv) != spec.partition_keys:
            if bad_keys is None:
                bad_keys = LayoutError(
                    f"{rel}: partition path {dirs} does not match {spec.name} keys {spec.partition_keys} (LY-05)"
                )
            continue
        has_key_match = True
        for suffix in ("",) + spec.companions:
            if re.fullmatch(spec.pattern + re.escape(suffix), fname):
                return spec, dict(kv), suffix
    if not has_key_match and bad_keys is not None:
        raise bad_keys
    names = " or ".join(s.name for s in loc_matches)
    raise LayoutError(f"{rel}: not a {names} file (LY-10)")


def _path_parts(rel: str) -> dict[str, str]:
    """The `<k>=<v>` directories of a root-relative path, read from the path alone (no registry lookup)."""
    return dict(d.split("=", 1) for d in rel.split("/")[:-1] if "=" in d)


def _artifact_files(root: Path, spec: ArtifactSpec) -> list[Path]:
    """The files under the artifact's location (the one file itself for a `single_file` artifact); none
    for an artifact that is not a release file (`in_manifest` False: the manifests and catalogs)."""
    if not spec.in_manifest:
        return []
    base = Path(root) / spec.location
    if spec.single_file:
        return [base] if base.is_file() else []
    return sorted(p for p in base.rglob("*") if p.is_file()) if base.exists() else []


def _artifact_entries(root: Path, in_release) -> list[dict]:
    """The artifact files `in_release(name, partitions)` keeps; a file of another stage is skipped before
    it is classified, so a stage still being written cannot fail the manifest of a release without it."""
    root = Path(root)
    cold_by_rel: dict[str, Path] = {}
    arch_dir = root / ARTIFACTS["stage_archived"].location
    if arch_dir.is_dir():
        for ap in sorted(arch_dir.glob("stage=*.json")):
            rec = json.loads(ap.read_text())
            if isinstance(rec, dict) and isinstance(rec.get("cold_dir"), str):
                cdir = Path(rec["cold_dir"])
                for item in rec.get("tiered_files") or ():
                    if isinstance(item, dict) and isinstance(item.get("path"), str):
                        rel = item["path"]
                        if not rel.endswith(".parquet"):
                            cold_by_rel[rel] = cdir / rel
    out = []
    for spec in ARTIFACTS.values():
        if not spec.in_manifest:
            continue
        by_rel: dict[str, Path] = {
            path.relative_to(root).as_posix(): path for path in _artifact_files(root, spec)
        }
        for rel, cpath in cold_by_rel.items():
            if (rel == spec.location if spec.single_file else rel.startswith(spec.location + "/")):
                by_rel.setdefault(rel, cpath)
        found = {}
        for rel, path in sorted(by_rel.items()):
            if not in_release(spec.name, _path_parts(rel)):
                continue
            _, parts, suffix = classify_artifact(rel)
            found[rel] = suffix
            out.append({"path": rel, "artifact": spec.name, "partitions": parts,
                        "sha256": ids.sha256_file(path).hex(), "bytes": path.stat().st_size})
        for rel, suffix in found.items():
            if suffix == "":
                missing = [s for s in spec.companions if rel + s not in found]
                if missing:
                    raise LayoutError(f"{rel}: {spec.name} file without {', '.join(missing)}")
            elif rel.removesuffix(suffix) not in found:
                raise LayoutError(f"{rel}: index without its {spec.name} file")
    return out


def _check_derived_partitions(rel: str, parts: dict[str, str], md: pq.FileMetaData, path: Path) -> None:
    """LY-05: every row's key matches the derived partition value.

    For a key prefix, rows are sorted by key, so each row group's min and max check every row.
    """
    leaf = {md.schema.column(i).path: i for i in range(md.num_columns)}
    for key, value in parts.items():
        if key not in DERIVED_PARTITIONS:
            continue
        col, how = DERIVED_PARTITIONS[key]
        if how == "low_byte":
            import pyarrow.compute as pc

            for v in pc.unique(pq.read_table(path, columns=[col]).column(col)).to_pylist():
                if not layout.bucket_matches(value, bytes([v & 0xFF])):
                    raise LayoutError(f"{rel}: {key}={value} but {col} {v} has low byte {v & 0xFF:02x} (LY-05)")
            continue
        ci = leaf[col]
        for rg in range(md.num_row_groups):
            st = md.row_group(rg).column(ci).statistics
            if st is None or not st.has_min_max:
                raise LayoutError(f"{rel}: row group {rg} has no min/max on {col} (LY-03)")
            for v in (st.min, st.max):
                if not layout.bucket_matches(value, bytes(v)):
                    raise LayoutError(f"{rel}: {key}={value} but {col} starts with {bytes(v)[:1].hex()} (LY-05)")


# --- release definition (card B-25) --------------------------------------------


def release_def_path(root: Path, release: str) -> Path:
    return Path(root) / TABLES["release_def"].location / f"release={release}" / "part-0.parquet"


def check_stages(stages) -> list[str]:
    """`stages` as a list in the order given: stage names, none empty and none twice. A bare string
    is refused (it would read as its characters)."""
    if isinstance(stages, (str, bytes)) or not isinstance(stages, (list, tuple)):
        raise TypeError(f"stages must be a list of stage names, got {stages!r}")
    out = list(stages)
    if not all(isinstance(s, str) and s and "/" not in s and "=" not in s for s in out):
        raise ValueError(f"stages {out}: each must be a non-empty name without '/' or '='")
    if len(set(out)) != len(out):
        raise ValueError(f"stages {out}: a stage is listed twice")
    return out


def read_release_def(root: Path, release: str) -> list[str] | None:
    """The stages of `release` in its order, or None when it has no `release_def` file."""
    path = release_def_path(root, release)
    if not path.exists():
        return None
    t = pq.read_table(path, columns=["position", "stage"], partitioning=None)
    pos = t.column("position").to_pylist()
    if pos != list(range(len(pos))):
        raise ValueError(f"{path}: release_def positions {pos} are not 0..{len(pos) - 1}")
    return t.column("stage").to_pylist()


def release_stages(root: Path, release: str) -> list[str]:
    """The stages `release_def` names for `release`; FileNotFoundError when the release is not defined."""
    stages = read_release_def(root, release)
    if stages is None:
        raise FileNotFoundError(f"{release_def_path(root, release)}: release {release} has no release_def; "
                                "define it once with its stages (define_release, or --stages)")
    return stages


def verify_release_def(root: Path, release: str, stages) -> list[str]:
    """`stages` checked (`check_stages`) and, when `release` has a `release_def`, equal to it in order
    (ValueError otherwise). Writes nothing."""
    stages = check_stages(stages)
    have = read_release_def(root, release)
    if have is not None and have != stages:
        raise ValueError(f"{release_def_path(root, release)}: release_def of {release} lists stages {have}, "
                         f"not {stages}")
    return stages


def release_round_path(root: Path, release: str) -> Path:
    return Path(root) / TABLES["release_round"].location / f"release={release}" / "part-0.parquet"


def check_rounds(rounds) -> list[str]:
    """`rounds` as a list in the order given: round ids, none empty and none twice (may be empty)."""
    if isinstance(rounds, (str, bytes)) or not isinstance(rounds, (list, tuple)):
        raise TypeError(f"rounds must be a list of round ids, got {rounds!r}")
    out = list(rounds)
    if not all(isinstance(r, str) and r and "/" not in r and "=" not in r for r in out):
        raise ValueError(f"rounds {out}: each must be a non-empty id without '/' or '='")
    if len(set(out)) != len(out):
        raise ValueError(f"rounds {out}: a round is listed twice")
    return out


def read_release_round(root: Path, release: str) -> list[str] | None:
    """The rounds of `release` in its order, or None when it has no `release_round` file."""
    path = release_round_path(root, release)
    if not path.exists():
        return None
    t = pq.read_table(path, columns=["position", "round"], partitioning=None)
    pos = t.column("position").to_pylist()
    if pos != list(range(len(pos))):
        raise ValueError(f"{path}: release_round positions {pos} are not 0..{len(pos) - 1}")
    return t.column("round").to_pylist()


def release_rounds(root: Path, release: str) -> list[str]:
    """The rounds `release_round` names for `release`, or [] when the release has no `release_round` file."""
    rounds = read_release_round(root, release)
    return [] if rounds is None else rounds


def verify_release_round(root: Path, release: str, rounds) -> list[str]:
    """`rounds` checked (`check_rounds`) and equal to `release`'s `release_round` (or [] when absent).
    Writes nothing."""
    rounds = check_rounds(rounds)
    have = release_rounds(root, release)
    if have != rounds:
        raise ValueError(f"{release_round_path(root, release)}: release_round of {release} lists rounds {have}, "
                         f"not {rounds}")
    return rounds


def complete_rounds(root: Path) -> list[str]:
    """Sorted ids of every annotation round on disk under `root` that has both `round_domains` and
    `round_coverage` Parquet files for the same non-empty set of libraries (card C-38e, DEC-54)."""
    root = Path(root)

    def libs_by_round(table_name: str) -> dict[str, set[str]]:
        base = root / TABLES[table_name].location
        out: dict[str, set[str]] = {}
        if not base.is_dir():
            return out
        for p in base.glob("round=*/library=*/*.parquet"):
            if not p.is_file():
                continue
            r = p.parent.parent.name.removeprefix("round=")
            lib = p.parent.name.removeprefix("library=")
            if r and lib:
                out.setdefault(r, set()).add(lib)
        return out

    dom = libs_by_round("round_domains")
    cov = libs_by_round("round_coverage")
    return sorted(r for r, libs in dom.items() if libs and cov.get(r) == libs)


def define_release(root: Path, release: str, stages, out: Path | None = None, rounds=None) -> list[str]:
    """Make sure `release` is defined over `stages`: write its `release_def` if it has none, verify it
    lists the same stages in the same order if it has one (ValueError otherwise). Returns the stages.

    When defining `release` for the first time, also writes `release_round` beside `release_def` listing
    every complete round on disk (`complete_rounds(root)`, or `rounds` when given) if at least one round
    is listed (card C-38e, DEC-54). Written once: defining an already-defined release again with the same
    stages is a no-op and never rewrites or adds `release_round`.

    `out` (card C-08) is the output root of the step that calls this (default `root`). A definition in
    `root` is verified and never written again; else one already in `out` (written earlier in the same
    step) is verified; else it is written under `out`, and run-step publishes it with the step.

    A release named `latest` is refused (ValueError, card W-37): `--release latest` names the newest release."""
    if release == LATEST:
        raise ValueError(f"a release cannot be named {LATEST}: `--release {LATEST}` names the newest release "
                         "(card W-37); name it by DEC-52's rule, r<YY>.<MM>.<n>")
    src_root = Path(root)
    stages = verify_release_def(src_root, release, stages)
    if read_release_def(src_root, release) is not None:
        if rounds is not None:
            verify_release_round(src_root, release, rounds)
        return stages
    target = src_root
    if out is not None and Path(out).resolve() != src_root.resolve():
        stages = verify_release_def(out, release, stages)
        target = Path(out)
    if not stages:
        raise ValueError(f"release {release}: a release needs at least one stage")
    path = release_def_path(target, release)
    if not path.exists():
        want_rounds = complete_rounds(src_root) if rounds is None else check_rounds(rounds)
        spec = TABLES["release_def"]
        io.write_table(pa.table({"position": pa.array(range(len(stages)), pa.uint16()),
                                 "stage": pa.array(stages, pa.string())}, schema=spec.schema), spec, path)
        if want_rounds:
            rspec = TABLES["release_round"]
            io.write_table(pa.table({"position": pa.array(range(len(want_rounds)), pa.uint16()),
                                     "round": pa.array(want_rounds, pa.string())}, schema=rspec.schema),
                           rspec, release_round_path(target, release))
    elif rounds is not None:
        verify_release_round(target, release, rounds)
    return stages


# A release's scope (card B-33). A file belongs to a release by its partitions:
#   (a) `stage=<S>`: to every release whose `release_def` lists S;
#   (b) `release=<R>`: to R only (its tokens, postings, clusters, `contig_dim`, `release_def`, and the
#       ledger of its own steps, `ledger/release=<R>/`, card B-28);
#   (c) a version alone, neither stage nor release (`tape_version_def`): to the releases whose (a) and (b)
#       files use that version, through a `tape_version` partition or the tape version an `igr_version`
#       names (`<tape_version>-igr1`, card B-20), so that C-08 finds every definition it needs;
#   (d) no partition (`store_params`, `id_history`, `test_run`): to every release;
#   (e) `round=<id>` (`round_domains`, `round_coverage`, `ledger/round=<id>/`, card C-38e, DEC-54): to every
#       release whose `release_round` lists `<id>`; a release built before any round (no `release_round` file)
#       lists no round and ignores every `round=` file; a round no release lists is ignored by every release.
# Verification draws (a) narrower (card C-19): later steps may add files to a stage (a domain library scanned
# after a release was built, with its ledger), which AGENTS §3.10 allows, and they are not an earlier release's.
# A stage file with partitions besides `stage` and the registry's bucket keys (`TableSpec.bucket_keys`), such
# as `library`, `producer`, `gene_call_version`, `igr_version`, `tape_version` or the ledger's `step`
# (`_owner_key`), is the release's concern only when its manifest lists a file of the same table or artifact,
# stage and values of those keys: the libraries, producers, versions and steps a release uses are the
# partitions of the files it lists, so an older manifest needs no new field. A stage file with no such key
# (`contig_index`, `seq_shards`) is every listing release's, as in (a), with one exception (card C-34, below).
# The table of each partitioned file in (c), and the version key that places it.
VERSION_ONLY = {"tape_version_def": "tape_version"}
# Card C-34: stage tables that a later step may add to a stage built before the table existed. `contig_label` is
# written by ingest since card B-27 and, for a stage ingested before (S1, P1 and P2 of the data root), by `bio-box
# stage labels` afterwards (`biobox.l0seq.store.write_labels`), as new files. Its only partition is the stage, so by
# (a) every release listing the stage would own them and report each as `not in manifest`. For a table here the stage
# itself is what sets a file apart (`_owner_key`): a file of the table under stage S is the release's concern exactly
# when its manifest lists a file of the table under S. What tells the two cases apart is the manifest alone:
#   - it lists none for S: the release was built before S had the table, its readers do not read it (they take the
#     manifest's lists, AGENTS §3.9; for labels, S's `contig_occurrence`, card W-36), and every such file of S was
#     added after it: ignored;
#   - it lists one or more for S: each is checked as every listed file is (missing, size, sha256), and any other file
#     of the table under S is `not in manifest`, as before the card.
# A changed or missing file of any other table of S, and a path no table claims, are reported as before. No other table
# is named: the code has no general notion of a stage table added later beyond the partitions of card C-19.
STAGE_ADDED_TABLES = frozenset({"contig_label"})


def _scope(name: str, parts: dict[str, str]) -> tuple[str, str] | None:
    """Where a file of table or artifact `name` with partitions `parts` falls in a release's scope:
    ("stage", S), ("release", R), ("round", id) for (e), (version key, value) for (c), or None for an
    unpartitioned file (d). A partitioned file in none of these raises LayoutError: no rule says which
    release it belongs to."""
    if "stage" in parts:
        return "stage", parts["stage"]
    if "release" in parts:
        return "release", parts["release"]
    if "round" in parts:
        return "round", parts["round"]
    if not parts:
        return None
    key = VERSION_ONLY.get(name)
    if key is None or set(parts) != {key}:
        raise LayoutError(f"{name} partitions {parts}: neither a stage, a release, a round nor a version alone "
                          f"({', '.join(VERSION_ONLY)}): no release scope claims it (card B-33, C-38e)")
    return key, parts[key]


def _used_tape_versions(partitions) -> set[str]:
    """The tape versions an iterable of files' partitions name: `tape_version`, and the tape version of an
    `igr_version` (a malformed one names none; C-08 reports it)."""
    from biobox.provenance import _igr_tape_version  # provenance parses igr versions (card B-20)

    out = set()
    for parts in partitions:
        if "tape_version" in parts:
            out.add(parts["tape_version"])
        tv = _igr_tape_version(parts["igr_version"]) if "igr_version" in parts else None
        if tv is not None:
            out.add(tv)
    return out


def _manifest_rounds(manifest: dict, root: Path) -> set[str]:
    """The round ids listed by `manifest` (card C-38e, DEC-54): every `round` partition among its files, plus
    any round named in its listed `release_round` file when present on disk. Empty for pre-round manifests."""
    rounds = {f["partitions"]["round"] for f in manifest["files"] if "round" in f["partitions"]}
    for f in manifest["files"]:
        if f["table"] == "release_round":
            p = Path(root) / f["path"]
            if p.is_file():
                rounds.update(pq.read_table(p, columns=["round"], partitioning=None).column("round").to_pylist())
    return rounds


def _in_release(stages: set[str], release_id: str, tape_versions: set[str] = frozenset(),
                rounds: set[str] = frozenset()):
    """Whether a file of table or artifact `name` with partitions `parts` is in the release's scope (above):
    a listed stage, the release's own `release=` partition, a listed round, a tape version of `tape_versions`,
    or none."""

    def keep(name: str, parts: dict[str, str]) -> bool:
        scope = _scope(name, parts)
        if scope is None:
            return True
        kind, value = scope
        if kind == "stage":
            return value in stages
        if kind == "release":
            return value == release_id
        if kind == "round":
            return value in rounds
        return value in tape_versions
    return keep


def _owner_key(name: str, parts: dict[str, str]) -> tuple | None:
    """For a stage file of table or artifact `name`, what in the stage made it (card C-19, scope note above):
    (name, stage, its other partitions but the registry's bucket keys, sorted). None for a file outside any
    stage, or one whose only partitions are its stage and buckets: no library, producer, version or step
    sets it apart, so every release listing the stage owns it. A table of `STAGE_ADDED_TABLES` (card C-34) has a
    key with its stage alone, so a release owns its files of a stage only when it lists one of them."""
    if "stage" not in parts:
        return None
    spec = TABLES.get(name)
    buckets = spec.bucket_keys if spec is not None else ()
    rest = tuple(sorted((k, v) for k, v in parts.items() if k != "stage" and k not in buckets))
    return (name, parts["stage"], rest) if rest or name in STAGE_ADDED_TABLES else None


def partial_libraries(manifest: dict) -> list[tuple[str, list[str], list[str]]]:
    """(library, the release's stages it has domain files for, those it has none for) for every library the
    manifest lists domain files of for some but not all of its stages, by library name (card C-19): the
    release's family tokens then cover only the first stages' genes, as for a release built before a stage
    was scanned. Stages in the release's order."""
    have: dict[str, set[str]] = {}
    for f in manifest["files"]:
        if f["table"] == "l1_domains":
            have.setdefault(f["partitions"]["library"], set()).add(f["partitions"]["stage"])
    out = []
    for lib in sorted(have):
        missing = [s for s in manifest["stages"] if s not in have[lib]]
        if missing:
            out.append((lib, [s for s in manifest["stages"] if s in have[lib]], missing))
    return out


def annotated_stages_by_library(manifest: dict) -> dict[str, list[str]]:
    """For each domain library the manifest lists `l1_domains` files of, the release's stages that hold a file of
    that library, in the release's stage order (card C-38b, `planning/design/C-38_import_depths.md` §3.4).
    Decided from the manifest's file list, never from row counts: an annotated stage whose scan produced zero
    domain rows still has its file and covers every protein of its `protein_seq` as `none`."""
    have: dict[str, set[str]] = {}
    for f in manifest.get("files", []):
        if f.get("table") == "l1_domains":
            parts = f.get("partitions", {})
            if "library" in parts and "stage" in parts:
                have.setdefault(parts["library"], set()).add(parts["stage"])
    stages = list(manifest.get("stages", []))
    out: dict[str, list[str]] = {}
    for lib in sorted(have):
        ordered = [s for s in stages if s in have[lib]]
        for s in sorted(have[lib]):
            if s not in ordered:
                ordered.append(s)
        out[lib] = ordered
    return out


def stage_depths(manifest: dict) -> dict[str, str]:
    """Each stage's depth as derived from `manifest`'s file list, in `manifest['stages']` order (card C-38a,
    DEC-54): a stage with `protein_seq` and `contig_tapes` is `called`, or `annotated <libraries[,ncrna:<producer>]>`
    when it also has `l1_domains` or `l1_ncrna` files; a stage with stage files and no tapes is `stored`; a
    stage with no files listed is `empty`. Nothing outside `manifest` is read."""
    proteins: set[str] = set()
    tapes: set[str] = set()
    stored: set[str] = set()
    libs: dict[str, set[str]] = {}
    ncrnas: dict[str, set[str]] = {}
    for f in manifest.get("files", []):
        parts = f.get("partitions", {})
        s = parts.get("stage")
        if s is None:
            continue
        stored.add(s)
        t = f.get("table")
        if t == "protein_seq":
            proteins.add(s)
        elif t == "contig_tapes":
            tapes.add(s)
        elif t == "l1_domains":
            libs.setdefault(s, set()).add(parts["library"])
        elif t == "l1_ncrna":
            ncrnas.setdefault(s, set()).add(parts["producer"])
    for a in manifest.get("artifacts", []):
        s = a.get("partitions", {}).get("stage")
        if s is not None:
            stored.add(s)
    out: dict[str, str] = {}
    for s in manifest.get("stages", []):
        if s in tapes and s in proteins:
            notes = sorted(libs.get(s, ())) + [f"ncrna:{p}" for p in sorted(ncrnas.get(s, ()))]
            out[s] = f"annotated {','.join(notes)}" if notes else "called"
        elif s in stored:
            out[s] = "stored"
        else:
            out[s] = "empty"
    return out


def describe_depths(depths: dict[str, str]) -> str:
    """One compact summary string of `stage_depths` for `release verify` (`depths: ...`) and `bio-box releases`
    (`depths` column), grouping stages of equal depth in first-seen order (`S1,P1.. annotated pfam-38.2; SP1 called`);
    `-` when no stage has files."""
    groups: dict[str, list[str]] = {}
    for s, d in depths.items():
        if d != "empty":
            groups.setdefault(d, []).append(s)
    if not groups:
        return "-"
    return "; ".join(f"{','.join(ss)} {d}" for d, ss in groups.items())


def stage_depth_on_disk(root: Path, stage: str, gene_call_version: str | None = None) -> str | None:
    """What depth `stage` has reached on disk under `root` (card C-38a, DEC-54): `annotated`, `called`, `stored`,
    `incomplete (no contig_tapes)` when gene-called without tapes, or None when `stage` has no `contig_index`."""
    rf = ReleaseFiles(Path(root), "_", [stage])
    if not rf.entries("contig_index"):
        return None
    want = {} if gene_call_version is None else {"gene_call_version": gene_call_version}
    has_proteins = bool(rf.entries("protein_seq", **want))
    has_tapes = bool(rf.entries("contig_tapes"))
    if has_tapes and has_proteins:
        return "annotated" if (rf.entries("l1_domains") or rf.entries("l1_ncrna")) else "called"
    if not has_proteins and not has_tapes:
        return "stored"
    return "incomplete (no contig_tapes)"


def require_release_tapes(root: Path, release: str, stages, gene_call_version: str | None = None) -> list[str]:
    """Check `stages` (`check_stages`) before a release step runs: FileNotFoundError when any stage has no
    `contig_index` (not ingested), ValueError naming the stage and its depth (`stored`, etc.) when any stage has
    no `contig_tapes` (DEC-54: a release takes only `called` and `annotated` stages). Writes nothing."""
    root = Path(root)
    stages = check_stages(stages)
    missing = [s for s in stages if not ReleaseFiles(root, "_", [s]).entries("contig_index")]
    if missing:
        raise FileNotFoundError(f"stages {missing} have no contig_index under {root}: not ingested")
    for s in stages:
        depth = stage_depth_on_disk(root, s, gene_call_version)
        if depth not in ("called", "annotated"):
            raise ValueError(
                f"release {release}: stage {s} is at depth {depth} (no contig_tapes under {root}); "
                "a release takes only stages at depth called or annotated (DEC-54)"
            )
    return stages


def manifest_path(root: Path, release: str) -> Path:
    """Where a release's manifest is written: `manifests/release=<R>.json` under the data root."""
    return Path(root) / f"manifests/release={release}.json"


# --- `--release latest` (card W-37, DEC-52) -------------------------------------
#
# `latest` is a value of `--release`, never a release's name (`define_release` refuses it). It names, at each call,
# the release with the greatest name by `release_order` that has a manifest and meets the caller's condition (for a
# search: a verified pack, which this module cannot see; `bio-box` passes it in). Nothing is written to resolve it:
# no pointer file (AGENTS §3.10; `swap_current`'s `current.json` is not read). A manifest records no order of
# building (no timestamp, no sequence: `build_manifest`), so the releases named before DEC-52 are ordered by a fixed
# list (card W-37, amended 2026-11-17); a name of neither scheme sorts before them, by name.

LATEST = "latest"
# DEC-52: r<YY>.<MM>.<n>, the n-th release cut in that month, counted from 1
ROLLING_NAME = re.compile(r"r(\d{2})\.(0?[1-9]|1[0-2])\.([1-9]\d*)")
# DEC-52 (1), DEC-66 (S-4): signed milestone releases rS<k>.<n> are never retired
SIGNED_RELEASE_NAME = re.compile(r"rS\d+\.\d+")
# DEC-66 (S-4), card C-54: the eight large release-partitioned data tables eligible for retirement
# (release_def, release_round, ledger, manifests, catalogs, runs, and all stage= files always stay on disk)
RETIRED_TABLES = frozenset({
    "cluster_member",
    "cluster_member_aln",
    "member_cluster",
    "token_dict",
    "tape_tokens",
    "token_postings",
    "contig_dim",
    "genome_dim",
})
_HEX64 = re.compile(r"^[0-9a-fA-F]{64}$")
# the build's own part records, removed with a retired release (card B-81): never in a manifest
PLAN_ARTIFACTS = ("cluster_plan", "postings_plan", "tokens_plan")
# DEC-52 (1): the releases named by hand before the scheme, in the order they were built (closed: every later release
# takes a name of the scheme). Their order agrees with the STATUS records of the 10 Gbp rebuild (`rN.1a`, `rN.1b`,
# `rN.1`, then Pfam in `rN.2` and the lookup tables in `rN.3`) and of the 50 Gbp set (`rM.1`, then `rM.2`)
OLD_SCHEME = ("rN.1a", "rN.1b", "rN.1", "rN.2", "rN.3", "rM.1", "rM.2")


def archived_path(root: Path, release: str) -> Path:
    """Where a retired release's archive record is written: `archived/release=<R>.json` (DEC-66 S-4, card C-54)."""
    return Path(root) / ARTIFACTS["release_archived"].location / f"release={release}.json"


def is_archived(root: Path, release: str) -> bool:
    """Whether `release` has an archive record under `root`."""
    return archived_path(root, release).is_file()


def read_archived(root: Path, release: str) -> dict | None:
    """Read `archived/release=<R>.json` when present, else None."""
    p = archived_path(root, release)
    if not p.is_file():
        return None
    return json.loads(p.read_text())


def archived_error(root: Path, release: str) -> str:
    """Clear refusal message naming `archived/release=<R>.json` and the `tar -C` restore command."""
    root = Path(root)
    rel_path = f"archived/release={release}.json"
    tars: list[str] = []
    try:
        rec = read_archived(root, release)
        if isinstance(rec, dict) and isinstance(rec.get("tars"), list):
            tars = [str(t["path"]) for t in rec["tars"] if isinstance(t, dict) and t.get("path")]
    except (OSError, ValueError):
        pass
    if tars:
        restore = " && ".join(f"tar -C {root} -xf {t}" for t in tars) + f" && rm {root / rel_path}"
    else:
        restore = f"tar -C {root} -xf <backup.tar> && rm {root / rel_path}"
    return (
        f"release {release} is archived ({rel_path}); restore its release= files from the backup tar and remove "
        f"the archive record before reading: {restore}"
    )


def require_not_archived(root: Path, release: str) -> None:
    """Raise ValueError when `release` is archived under `root`."""
    if is_archived(root, release):
        raise ValueError(archived_error(root, release))


def _is_retirable_entry(entry: dict, release: str) -> bool:
    """Whether a manifest file entry is an eligible release=<R> data-table file (never stage=, release_def, ledger)."""
    parts = entry.get("partitions", {})
    return (
        entry.get("table") in RETIRED_TABLES
        and parts.get("release") == release
        and "stage" not in parts
        and f"/release={release}/" in entry.get("path", "")
    )


def _validate_archived_record(rec: object, manifest: dict, root: Path) -> tuple[list[str], set[str]]:
    """Validate `archived/release=<R>.json` against `manifest` and `root`.

    Returns `(problems, valid_retired_paths)`. Only paths that pass every check are placed in
    `valid_retired_paths` and exempted from on-disk existence/hash checks in `verify_manifest`.
    """
    rel = manifest["release_id"]
    rel_doc = f"archived/release={rel}.json"
    if not isinstance(rec, dict):
        return [f"archived record invalid: {rel_doc} is not a JSON object"], set()
    problems: list[str] = []
    if rec.get("schema_version") != 1:
        problems.append(f"archived record invalid: {rel_doc} schema_version must be 1")
    if rec.get("release") != rel:
        problems.append(f"archived record invalid: {rel_doc} release {rec.get('release')!r} != {rel!r}")
    want_hash = manifest_hash(manifest)
    if rec.get("manifest_hash") != want_hash:
        problems.append(f"archived record manifest_hash differs: {rec.get('manifest_hash')!r} != {want_hash!r}")
    tars = rec.get("tars")
    if not isinstance(tars, list) or not tars:
        problems.append(f"archived record invalid: {rel_doc} has no tars")
    else:
        for t in tars:
            if not isinstance(t, dict) or not t.get("path") or not _HEX64.fullmatch(str(t.get("sha256", ""))):
                problems.append(f"archived record invalid: {rel_doc} has malformed tar entry")
                break
    problems += _validate_archived_copies(rec, rel_doc)
    removed = rec.get("removed_files")
    if not isinstance(removed, list) or not removed:
        problems.append(f"archived record invalid: {rel_doc} has no removed_files")
        return problems, set()
    man_by_path = {f["path"]: f for f in manifest["files"]}
    valid_paths: set[str] = set()
    seen: set[str] = set()
    for item in removed:
        if not isinstance(item, dict) or not isinstance(item.get("path"), str):
            problems.append(f"archived record invalid: {rel_doc} has malformed removed_files entry")
            continue
        p = item["path"]
        if p in seen:
            problems.append(f"archived record duplicate path: {p}")
            continue
        seen.add(p)
        mf = man_by_path.get(p)
        if mf is None:
            problems.append(f"archived record lists unlisted file: {p}")
            continue
        if not _is_retirable_entry(mf, rel):
            problems.append(f"archived record lists non-retirable file: {p}")
            continue
        if item.get("size_bytes") != mf["bytes"] or item.get("sha256") != mf["sha256"]:
            problems.append(f"archived record mismatch: {p}")
            continue
        if (root / p).exists():
            problems.append(f"archived file still present on disk: {p}")
            continue
        valid_paths.add(p)
    plan_files = rec.get("removed_plan_files", [])
    if not isinstance(plan_files, list):
        problems.append(f"archived record invalid: {rel_doc} removed_plan_files must be a list")
    else:
        plan_prefixes = tuple(f"{ARTIFACTS[n].location}/release={rel}/" for n in PLAN_ARTIFACTS)
        for item in plan_files:
            if not isinstance(item, dict) or not isinstance(item.get("path"), str):
                problems.append(f"archived record invalid: {rel_doc} has malformed removed_plan_files entry")
                continue
            p = item["path"]
            if not p.startswith(plan_prefixes):
                problems.append(f"archived record lists non-plan file: {p}")
                continue
            if (root / p).exists():
                problems.append(f"archived plan file still present on disk: {p}")
    return problems, valid_paths


def _validate_archived_copies(rec: dict, rel_doc: str) -> list[str]:
    """Check the `copies` of an archive record (card R-04). A copy written since card R-04 is
    `{"location", "sha256", "stated_by": "operator"}` whose sha256 is one of the record's tars'; a plain string is a
    copy written before card R-04 (the operator's text, never checked) and is accepted as it stands."""
    copies = rec.get("copies", [])
    if not isinstance(copies, list):
        return [f"archived record invalid: {rel_doc} copies must be a list"]
    tar_shas = {t.get("sha256") for t in rec.get("tars") or () if isinstance(t, dict)}
    problems: list[str] = []
    for c in copies:
        if isinstance(c, str):
            continue
        if (not isinstance(c, dict) or not isinstance(c.get("location"), str) or not c["location"].strip()
                or not _HEX64.fullmatch(str(c.get("sha256", ""))) or c.get("stated_by") != "operator"):
            problems.append(f"archived record invalid: {rel_doc} has malformed copies entry {c!r}")
        elif c["sha256"] not in tar_shas:
            problems.append(f"archived record invalid: {rel_doc} copy {c['location']} has sha256 {c['sha256']}, "
                            "which is no tar's")
    return problems


# Card R-04: a tar is read once, as a stream, in blocks of this many bytes
_TAR_BLOCK = 1 << 20


class _HashingReader:
    """A read-only file wrapper that hashes every byte read through it, so that one pass over a tar gives the
    sha256 of the whole file while `tarfile` reads its members."""

    def __init__(self, fh):
        self._fh = fh
        self.sha = hashlib.sha256()
        self.n = 0

    def read(self, size: int = -1) -> bytes:
        data = self._fh.read(size)
        self.sha.update(data)
        self.n += len(data)
        return data


def _tar_member_path(name: str) -> str:
    """A member's name as a path relative to the data root (`tar -C <root> -xf` extracts it there): `./x` is `x`."""
    while name.startswith("./"):
        name = name[2:]
    return name


def _tar_member_kind(m) -> str:
    if m.isreg():
        return "file"
    if m.issym():
        return "symbolic link"
    if m.islnk():
        return "hard link"
    if m.isdir():
        return "directory"
    return "special"


def _scan_tar(path: Path, wanted: dict[str, int]) -> tuple[str, dict[str, list[tuple[str, int, str | None]]]]:
    """Read the tar at `path` once, as a stream, and return its sha256 and, for every member whose root-relative
    name is in `wanted` (path -> expected size), a list of `(kind, size, sha256)`, one per occurrence. `kind` is
    `"file"` for a regular file; `sha256` is None unless the member is a regular file of the expected size. Memory is
    bounded: member data is hashed in blocks of `_TAR_BLOCK` bytes and member headers are not kept (card R-04).
    Raises `tarfile.TarError` or `OSError` when the file cannot be read as a tar."""
    import tarfile

    found: dict[str, list[tuple[str, int, str | None]]] = {}
    with open(path, "rb") as fh:
        reader = _HashingReader(fh)
        with tarfile.open(fileobj=reader, mode="r|*") as tf:
            while True:
                m = tf.next()
                if m is None:
                    break
                tf.members.clear()  # a stream needs no index of earlier members; keep memory flat
                name = _tar_member_path(m.name)
                if name not in wanted:
                    continue
                kind = _tar_member_kind(m)
                sha = None
                if kind == "file" and m.size == wanted[name]:
                    h = hashlib.sha256()
                    member = tf.extractfile(m)
                    for block in iter(lambda: member.read(_TAR_BLOCK), b""):
                        h.update(block)
                    sha = h.hexdigest()
                found.setdefault(name, []).append((kind, m.size, sha))
        # the end-of-archive blocks and the record padding after them are part of the file's sha256
        for _ in iter(lambda: reader.read(_TAR_BLOCK), b""):
            pass
        size = os.fstat(fh.fileno()).st_size
    if reader.n != size:
        raise OSError(f"{path}: read {reader.n} bytes of {size}")
    return reader.sha.hexdigest(), found


def _check_tars(tars: list[dict], entries: list[dict]) -> list[str]:
    """Card R-04: read each tar once and check that every entry (`path`, `size_bytes`, `sha256`) to be removed is a
    regular-file member of at least one tar with that size and sha256, that no tar holds it otherwise (restoring
    extracts every tar in turn), and that each tar's sha256 is the one stated. Returns the problems, [] if none."""
    import tarfile

    wanted = {e["path"]: e["size_bytes"] for e in entries}
    problems: list[str] = []
    held: set[str] = set()
    for t in tars:
        p = Path(t["path"])
        try:
            sha, found = _scan_tar(p, wanted)
        except (tarfile.TarError, OSError, EOFError) as e:
            problems.append(f"{p} cannot be read as a tar: {e}")
            continue
        if sha != t["sha256"]:
            problems.append(f"--tar sha256 mismatch for {p}: expected {t['sha256']}, got {sha}")
            continue
        for e in entries:
            for kind, size, got in found.get(e["path"], ()):
                if kind != "file":
                    problems.append(f"{e['path']}: {p} holds it as a {kind} member, not a regular file")
                elif size != e["size_bytes"]:
                    problems.append(f"{e['path']}: {p} holds {size} bytes, expected {e['size_bytes']}")
                elif got != e["sha256"]:
                    problems.append(f"{e['path']}: {p} holds sha256 {got}, expected {e['sha256']}")
                else:
                    held.add(e["path"])
    if not any(pr.startswith("--tar sha256 mismatch") or " cannot be read as a tar" in pr for pr in problems):
        problems += [f"{e['path']}: not in any --tar" for e in entries if e["path"] not in held]
    return problems


def _parse_copies(copies, tar_shas: set[str]) -> list[dict]:
    """Card R-04: each `--copy` is `(location, sha256)`, at least one, and each sha256 is one of the `--tar`s'. The
    pod cannot reach `tower`, so the sha256 is the operator's statement (read from `tower`'s `SHA256SUMS`) and is
    recorded as such (`stated_by: operator`); it is not checked here."""
    out: list[dict] = []
    for c in copies:
        if not isinstance(c, (tuple, list)) or len(c) != 2:
            raise ValueError(f"malformed --copy entry {c!r}: expected <LOCATION>=<64-hex-sha256>")
        loc, raw_sha = str(c[0]).strip(), str(c[1]).strip().lower()
        if not loc or not _HEX64.fullmatch(raw_sha):
            raise ValueError(f"malformed --copy entry {c[0]!r}={c[1]!r}: expected <LOCATION>=<64-hex-sha256>")
        if raw_sha not in tar_shas:
            raise ValueError(f"--copy {loc} has sha256 {raw_sha}, which is no --tar's ({', '.join(sorted(tar_shas))})")
        out.append({"location": loc, "sha256": raw_sha, "stated_by": "operator"})
    if not out:
        raise ValueError("release retire requires at least one --copy <LOCATION>=<SHA256> (the copy on tower, its "
                         "sha256 as tower's SHA256SUMS gives it)")
    uniq = {(d["location"], d["sha256"]): d for d in out}
    return [uniq[k] for k in sorted(uniq)]


def _refuse_tars(release: str, problems: list[str]) -> ValueError:
    shown = "; ".join(problems[:3]) + ("; ..." if len(problems) > 3 else "")
    return ValueError(f"release {release}: the --tar files do not hold what retiring would remove "
                      f"({len(problems)} problems; nothing removed): {shown}")


def _rmdir_empty_release_dirs(root: Path, rel_path: str, release: str) -> None:
    """Remove empty directories from `rel_path`'s parent up to and including `release=<R>` only."""
    cur = (root / rel_path).parent
    rel_dir_name = f"release={release}"
    root_resolved = root.resolve()
    while cur.resolve() != root_resolved:
        name = cur.name
        try:
            cur.rmdir()
        except OSError:
            break
        if name == rel_dir_name:
            break
        cur = cur.parent


def retire_release(
    root: Path,
    release: str,
    *,
    tars,
    copies=(),
    keep_latest: int = 2,
    profile_path: Path | None = None,
) -> dict:
    """Retire an old release's large `release=` data files and cluster plans (DEC-66 S-4, card C-54).

    Writes `archived/release=<R>.json` atomically, unlinks only eligible `RETIRED_TABLES` files under
    `release=<R>` and the part records `l2/cluster_plan`, `l3/postings_plan` and `l3/tokens_plan` of `release=<R>`
    (`*.json`, at any depth; card B-81), removes empty `release=<R>` leaf dirs and
    (when `profile_path` is given) `<profile.tmp>/packs/release=<R>/`. Never touches any `stage=` file,
    `release_def`, `release_round`, `ledger`, `manifests`, `catalog`, or `runs`.

    `tars` and `copies` are `(path or location, sha256)` pairs. Card R-04: before anything is written or removed,
    each tar is read once as a stream, its sha256 must be the one stated, and every file to be removed must be a
    regular-file member of the tars with the manifest's (or, for a plan file, the disk's) size and sha256, held
    with no other bytes by any tar; there must be at least one copy and each copy's sha256 must be a tar's. A copy's
    sha256 is the operator's statement (the pod cannot reach `tower`) and is recorded with `stated_by: operator`.
    """
    root = Path(root)
    if keep_latest < 0:
        raise ValueError(f"--keep-latest must be >= 0, got {keep_latest}")
    if release == LATEST:
        raise ValueError("release retire requires an explicit release name, not 'latest'")
    if SIGNED_RELEASE_NAME.fullmatch(release):
        raise ValueError(f"release {release} is a signed milestone release (rS<k>.<n>) and cannot be retired (DEC-66)")
    mpath = manifest_path(root, release)
    if not mpath.is_file():
        raise FileNotFoundError(f"release {release}: no manifest at {mpath}")
    if not tars:
        raise ValueError("release retire requires at least one --tar <PATH>=<SHA256>")
    tar_entries: list[dict] = []
    for raw_path, raw_sha in tars:
        p = Path(raw_path)
        sha = str(raw_sha).strip().lower()
        if not str(raw_path).strip() or not _HEX64.fullmatch(sha):
            raise ValueError(f"malformed --tar entry {raw_path!r}={raw_sha!r}: expected <PATH>=<64-hex-sha256>")
        if not p.is_file():
            raise FileNotFoundError(f"--tar file does not exist on disk: {p}")
        tar_entries.append({"path": str(p), "sha256": sha})
    tar_entries.sort(key=lambda x: (x["path"], x["sha256"]))
    copy_entries = _parse_copies(copies, {t["sha256"] for t in tar_entries})
    man = read_manifest(mpath)

    # Idempotency / crash-recovery path when archived/release=<R>.json already exists
    apath = archived_path(root, release)
    if apath.is_file():
        try:
            existing = json.loads(apath.read_text())
        except ValueError as e:
            raise ValueError(f"{apath}: invalid JSON: {e}") from None
        if existing.get("tars") != tar_entries:
            raise ValueError(
                f"release {release} is already archived ({apath}) with different tars: "
                f"recorded {existing.get('tars')}, requested {tar_entries}"
            )
        # A record written before card R-04 was written without reading its tars: check them before removing a file
        # left behind (one pass per tar, which also checks each tar's sha256 again)
        recorded = []
        for item in existing.get("removed_files", []) + existing.get("removed_plan_files", []):
            if not (isinstance(item, dict) and isinstance(item.get("path"), str)
                    and isinstance(item.get("size_bytes"), int) and isinstance(item.get("sha256"), str)):
                raise ValueError(f"{apath}: malformed removed entry {item!r}; nothing removed")
            recorded.append(item)
        problems = _check_tars(tar_entries, recorded)
        if problems:
            raise _refuse_tars(release, problems)
        # Clean up any straggler files if a prior retire was interrupted after writing the archive record
        for item in existing.get("removed_files", []) + existing.get("removed_plan_files", []):
            if isinstance(item, dict) and isinstance(item.get("path"), str):
                p = root / item["path"]
                if p.exists():
                    p.unlink(missing_ok=True)
                _rmdir_empty_release_dirs(root, item["path"], release)
        pack_removed = False
        if profile_path is not None:
            from biobox import profile

            pack_dir = Path(profile.load(profile_path).tmp) / "packs" / f"release={release}"
            if pack_dir.is_dir():
                shutil.rmtree(pack_dir)
                pack_removed = True
        problems = verify_manifest(man, root)
        if problems:
            raise ValueError(f"archived release {release} failed verification ({len(problems)} problems): {problems[0]}")
        return {
            "already_archived": True,
            "archived_path": apath.relative_to(root).as_posix(),
            "manifest_hash": manifest_hash(man),
            "removed_files": len(existing.get("removed_files", ())),
            "removed_plan_files": len(existing.get("removed_plan_files", ())),
            "pack_removed": pack_removed,
        }

    # Check newest-N protection against non-archived releases (keep_latest == 0 allows retiring all rolling releases, DEC-98)
    if keep_latest > 0:
        live_rolling = [n for n in manifest_releases(root) if ROLLING_NAME.fullmatch(n) and not is_archived(root, n)]
        if release in live_rolling[-keep_latest:]:
            raise ValueError(
                f"release {release} is among the {keep_latest} newest non-archived rolling releases "
                f"({', '.join(live_rolling[-keep_latest:])}) and cannot be retired (DEC-66)"
            )
        if len(live_rolling) < keep_latest:
            live_non_signed = [
                n for n in manifest_releases(root) if not SIGNED_RELEASE_NAME.fullmatch(n) and not is_archived(root, n)
            ]
            if release in live_non_signed[-keep_latest:]:
                raise ValueError(
                    f"release {release} is among the {keep_latest} newest non-archived releases "
                    f"({', '.join(live_non_signed[-keep_latest:])}) and cannot be retired (DEC-66)"
                )

    # Full verification before touching anything
    problems = verify_manifest(man, root)
    if problems:
        raise ValueError(f"release {release} failed verification before retire ({len(problems)} problems): {problems[0]}")

    removed_files = sorted(
        [
            {"path": f["path"], "size_bytes": f["bytes"], "sha256": f["sha256"]}
            for f in man["files"]
            if _is_retirable_entry(f, release)
        ],
        key=lambda x: x["path"],
    )
    if not removed_files:
        raise ValueError(f"release {release} has no retirable release= table files in its manifest")

    removed_plan_files: list[dict] = []
    for name in PLAN_ARTIFACTS:
        plan_dir = root / ARTIFACTS[name].location / f"release={release}"
        if plan_dir.is_dir():
            for p in sorted(plan_dir.rglob("*.json")):
                if p.is_file():
                    removed_plan_files.append({
                        "path": p.relative_to(root).as_posix(),
                        "size_bytes": p.stat().st_size,
                        "sha256": ids.sha256_file(p).hex(),
                    })

    # Card R-04: every check of the tars happens before the record is written and before the first file is removed
    problems = _check_tars(tar_entries, removed_files + removed_plan_files)
    if problems:
        raise _refuse_tars(release, problems)

    record = {
        "copies": copy_entries,
        "manifest_hash": manifest_hash(man),
        "release": release,
        "removed_files": removed_files,
        "removed_plan_files": removed_plan_files,
        "schema_version": 1,
        "tars": tar_entries,
    }
    _atomic_write(apath, json.dumps(record, indent=2, sort_keys=True).encode() + b"\n")

    for entry in removed_files + removed_plan_files:
        (root / entry["path"]).unlink(missing_ok=True)
        _rmdir_empty_release_dirs(root, entry["path"], release)

    pack_removed = False
    if profile_path is not None:
        from biobox import profile

        pack_dir = Path(profile.load(profile_path).tmp) / "packs" / f"release={release}"
        if pack_dir.is_dir():
            shutil.rmtree(pack_dir)
            pack_removed = True

    return {
        "already_archived": False,
        "archived_path": apath.relative_to(root).as_posix(),
        "manifest_hash": record["manifest_hash"],
        "removed_files": len(removed_files),
        "removed_bytes": sum(e["size_bytes"] for e in removed_files) + sum(e["size_bytes"] for e in removed_plan_files),
        "removed_plan_files": len(removed_plan_files),
        "pack_removed": pack_removed,
    }


# --- cold-stage tiering (DEC-98 (2), card A-35) ------------------------------

STOR_FLOOR_BYTES = 64 * 2**20  # 67,108,864 B (AGENTS.md §7.3: no file under 64 MiB on /stor)
COLD_STAGE_TABLES = frozenset({
    "protein_seq",
    "igr",
    "feature",
    "feature_protein",
    "protein_occurrence",
    "l1_domains",
    "l1_crispr",
    "l1_ncrna",
    "contig_tapes",
})
COLD_STAGE_ARTIFACTS = frozenset({"seq_shards"})
STAGE_ARCHIVED_BY = "bio-box stage tier"


def stage_archived_path(root: Path, stage: str) -> Path:
    """Where a cold-tiered stage's record is written: `archived/stage=<S>.json` (DEC-98 (2), card A-35)."""
    return Path(root) / ARTIFACTS["stage_archived"].location / f"stage={stage}.json"


def is_stage_archived(root: Path, stage: str) -> bool:
    """Whether `stage` has a cold-tiering archive record under `root`."""
    return stage_archived_path(root, stage).is_file()


def read_stage_archived(root: Path, stage: str) -> dict | None:
    """Read `archived/stage=<S>.json` when present, else None."""
    p = stage_archived_path(root, stage)
    if not p.is_file():
        return None
    rec = json.loads(p.read_text())
    if not isinstance(rec, dict):
        raise ValueError(f"{p}: expected JSON object")
    return rec


def _is_eligible_cold_stage_rel(rel: str, stage: str) -> bool:
    """True iff `rel` is an eligible heavy stage table file or `seq_shards` `.fa.gz` (never `.fai`/`.gzi`) of `stage`."""
    try:
        hit = classify(rel)
        if hit is not None:
            spec, parts = hit
            return spec.name in COLD_STAGE_TABLES and parts.get("stage") == stage
        ahit = classify_artifact(rel)
        if ahit is not None:
            aspec, parts, suffix = ahit
            return aspec.name in COLD_STAGE_ARTIFACTS and suffix == "" and parts.get("stage") == stage
    except LayoutError:
        return False
    return False


def _is_under_stor(path: Path) -> bool:
    """True when `path` (either as written or after symlink resolution) is `/stor` or inside `/stor/...`."""
    stor = Path("/stor")
    for candidate in (Path(os.path.abspath(os.fspath(path))), Path(path).resolve(strict=False)):
        if candidate == stor or stor in candidate.parents:
            return True
    return False


def _is_subpath(child: Path, parent: Path) -> bool:
    c = Path(child).resolve(strict=False)
    p = Path(parent).resolve(strict=False)
    return c == p or p in c.parents


def resolve_stage_file(root: Path, rel_path: str) -> Path:
    """Resolve canonical root-relative `rel_path` to `<root>/<rel_path>` when hot, else `<cold_dir>/<rel_path>` when
    recorded in `<root>/archived/stage=<S>.json` (DEC-98 (2), card A-35)."""
    root_p = Path(root)
    rel = str(rel_path).lstrip("/")
    hot = root_p / rel
    if hot.is_file():
        return hot
    st = _path_parts(rel).get("stage")
    if st:
        try:
            rec = read_stage_archived(root_p, st)
        except (OSError, ValueError):
            rec = None
        if isinstance(rec, dict) and isinstance(rec.get("cold_dir"), str) and rec["cold_dir"]:
            for item in rec.get("tiered_files") or ():
                if isinstance(item, dict) and item.get("path") == rel:
                    return Path(rec["cold_dir"]) / rel
    return hot


def root_rel_path(root: Path, path: Path) -> str:
    """Return the canonical root-relative POSIX path of `path`, whether `path` lies under `root` or under a
    cold-tiered stage's `cold_dir` recorded in `<root>/archived/stage=*.json` (AGENTS.md §4.3)."""
    p = Path(path)
    r = Path(root)
    for cand_p, cand_base in ((p, r), (p.resolve(strict=False), r.resolve(strict=False))):
        try:
            return cand_p.relative_to(cand_base).as_posix()
        except ValueError:
            pass
    arch_dir = r / ARTIFACTS["stage_archived"].location
    if arch_dir.is_dir():
        for ap in sorted(arch_dir.glob("stage=*.json")):
            try:
                rec = json.loads(ap.read_text())
            except (OSError, ValueError):
                continue
            if not isinstance(rec, dict) or not isinstance(rec.get("cold_dir"), str) or not rec["cold_dir"]:
                continue
            cdir = Path(rec["cold_dir"])
            for cand_p, cand_base in ((p, cdir), (p.resolve(strict=False), cdir.resolve(strict=False))):
                try:
                    return cand_p.relative_to(cand_base).as_posix()
                except ValueError:
                    pass
    raise ValueError(f"{path} is under neither {root} nor any cold_dir in {arch_dir}")


def _rel_matches_glob(rel: str, full_pat: str) -> bool:
    rel_parts = [x for x in rel.split("/") if x and x != "."]
    pat_parts = [x for x in full_pat.split("/") if x and x != "."]
    return len(rel_parts) == len(pat_parts) and all(fnmatchcase(a, b) for a, b in zip(rel_parts, pat_parts))


def stage_part_entries(root: Path, rel_dir: str, pattern: str = "part-*.parquet") -> list[tuple[str, Path]]:
    """Return `[(canonical_rel_path, resolved_disk_path), ...]` across both hot `<root>/<rel_dir>` and cold-tiered
    files in `<root>/archived/stage=*.json`, ordered strictly by `io.part_key(canonical_rel_path)` so file order never
    depends on `/stor` vs `/tmp` path prefixes (AGENTS.md §4.3, card A-35)."""
    root_p = Path(root)
    clean_dir = rel_dir.strip("/")
    clean_pat = pattern.strip("/")
    full_pat = f"{clean_dir}/{clean_pat}".strip("/") if clean_dir else clean_pat

    by_rel: dict[str, Path] = {}
    if any(ch in clean_dir for ch in "*?["):
        hot_iter = root_p.glob(full_pat) if root_p.is_dir() else ()
    else:
        base = root_p / clean_dir if clean_dir else root_p
        hot_iter = base.glob(clean_pat) if base.is_dir() else ()
    for p in hot_iter:
        if p.is_file():
            by_rel[p.relative_to(root_p).as_posix()] = p

    fixed_stage = _path_parts(full_pat).get("stage")
    if fixed_stage and not any(ch in fixed_stage for ch in "*?["):
        arch_paths = [stage_archived_path(root_p, fixed_stage)]
    else:
        arch_dir = root_p / ARTIFACTS["stage_archived"].location
        arch_paths = sorted(arch_dir.glob("stage=*.json")) if arch_dir.is_dir() else []

    for ap in arch_paths:
        if not ap.is_file():
            continue
        try:
            rec = json.loads(ap.read_text())
        except (OSError, ValueError):
            continue
        if not isinstance(rec, dict) or not isinstance(rec.get("cold_dir"), str) or not rec["cold_dir"]:
            continue
        cdir = Path(rec["cold_dir"])
        for item in rec.get("tiered_files") or ():
            if not isinstance(item, dict) or not isinstance(item.get("path"), str):
                continue
            rel = item["path"]
            if rel not in by_rel and _rel_matches_glob(rel, full_pat):
                cp = cdir / rel
                if cp.is_file():
                    by_rel[rel] = cp

    ordered_rels = sorted(by_rel, key=io.part_key)
    return [(rel, by_rel[rel]) for rel in ordered_rels]


def stage_part_files(root: Path, rel_dir: str, pattern: str = "part-*.parquet") -> list[Path]:
    """Resolved `Path`s of `stage_part_entries(root, rel_dir, pattern)`, ordered by canonical root-relative path."""
    return [p for _, p in stage_part_entries(root, rel_dir, pattern)]


def _validate_stage_archived_record(
    rec: object, stage: str, root: Path
) -> tuple[list[str], dict[str, tuple[Path, int, str]]]:
    """Validate `archived/stage=<S>.json` against `root` and `<cold_dir>`.

    Returns `(problems, {rel_path: (cold_path, size_bytes, sha256)})`.
    """
    rel_doc = f"archived/stage={stage}.json"
    if not isinstance(rec, dict):
        return [f"stage archived record invalid: {rel_doc} is not a JSON object"], {}
    problems: list[str] = []
    if rec.get("schema_version") != 1:
        problems.append(f"stage archived record invalid: {rel_doc} schema_version must be 1")
    if rec.get("stage") != stage:
        problems.append(f"stage archived record invalid: {rel_doc} stage {rec.get('stage')!r} != {stage!r}")
    if rec.get("archived_by") != STAGE_ARCHIVED_BY:
        problems.append(
            f"stage archived record invalid: {rel_doc} archived_by {rec.get('archived_by')!r} != {STAGE_ARCHIVED_BY!r}"
        )
    raw_cold = rec.get("cold_dir")
    if not isinstance(raw_cold, str) or not raw_cold.strip():
        problems.append(f"stage archived record invalid: {rel_doc} missing cold_dir")
        return problems, {}
    cold_dir = Path(raw_cold)
    if _is_subpath(cold_dir, root):
        problems.append(f"stage archived record invalid: {rel_doc} cold_dir {cold_dir} lies inside root {root}")
    under_stor = _is_under_stor(cold_dir)

    tars = rec.get("tars")
    if not isinstance(tars, list) or not tars:
        problems.append(f"stage archived record invalid: {rel_doc} has no tars")
    else:
        for t in tars:
            if not isinstance(t, dict) or not t.get("path") or not _HEX64.fullmatch(str(t.get("sha256", ""))):
                problems.append(f"stage archived record invalid: {rel_doc} has malformed tar entry")
                break
    copies = rec.get("copies")
    if not isinstance(copies, list) or not copies:
        problems.append(f"stage archived record invalid: {rel_doc} has no copies")
    else:
        problems += _validate_archived_copies(rec, rel_doc)

    tiered = rec.get("tiered_files")
    if not isinstance(tiered, list) or not tiered:
        problems.append(f"stage archived record invalid: {rel_doc} has no tiered_files")
        return problems, {}

    valid_map: dict[str, tuple[Path, int, str]] = {}
    seen: set[str] = set()
    for item in tiered:
        if (
            not isinstance(item, dict)
            or not isinstance(item.get("path"), str)
            or not isinstance(item.get("size_bytes"), int)
            or isinstance(item.get("size_bytes"), bool)
            or not _HEX64.fullmatch(str(item.get("sha256", "")))
        ):
            problems.append(f"stage archived record invalid: {rel_doc} has malformed tiered_files entry")
            continue
        p = item["path"]
        sz = item["size_bytes"]
        sha = str(item["sha256"]).lower()
        if p in seen:
            problems.append(f"stage archived record duplicate path: {p}")
            continue
        seen.add(p)
        if not _is_eligible_cold_stage_rel(p, stage):
            problems.append(f"stage archived record lists ineligible file: {p}")
            continue
        if under_stor and sz < STOR_FLOOR_BYTES:
            problems.append(
                f"stage archived record lists < {STOR_FLOOR_BYTES} B file on /stor ({sz} B): {p}"
            )
            continue
        if (Path(root) / p).exists():
            problems.append(f"cold-tiered stage file still present on hot root: {p}")
            continue
        valid_map[p] = (cold_dir / p, sz, sha)
    return problems, valid_map


def _parse_kv_specs(items, flag: str) -> list[tuple[str, str]]:
    out: list[tuple[str, str]] = []
    for raw in items or ():
        if isinstance(raw, (tuple, list)) and len(raw) == 2:
            out.append((str(raw[0]), str(raw[1])))
        elif isinstance(raw, str) and "=" in raw:
            k, v = raw.rsplit("=", 1)
            out.append((k, v))
        else:
            raise ValueError(f"malformed {flag} entry {raw!r}: expected <PATH_OR_HOST:PATH>=<64-hex-sha256>")
    return out


def _parse_stage_tars(tars) -> list[dict]:
    pairs = _parse_kv_specs(tars, "--tar")
    if not pairs:
        raise ValueError("stage tier requires at least one --tar <PATH>=<SHA256>")
    tar_entries: list[dict] = []
    for raw_path, raw_sha in pairs:
        p_str = raw_path.strip()
        sha = raw_sha.strip().lower()
        if not p_str or not _HEX64.fullmatch(sha):
            raise ValueError(f"malformed --tar entry {raw_path!r}={raw_sha!r}: expected <PATH>=<64-hex-sha256>")
        p = Path(p_str)
        if not p.is_file():
            raise FileNotFoundError(f"--tar file does not exist on disk: {p}")
        tar_entries.append({"path": str(p), "sha256": sha})
    uniq = {(d["path"], d["sha256"]): d for d in tar_entries}
    return [uniq[k] for k in sorted(uniq)]


def _parse_stage_copies(copies, tar_shas: set[str]) -> list[dict]:
    """Validate `--copy HOST:PATH=SHA256`: each must be an independent off-pod `HOST:PATH` whose sha256 matches one
    of `--tar`, and every `--tar` sha256 must be covered by at least one off-pod `--copy` (DEC-98 (2), card A-35)."""
    pairs = _parse_kv_specs(copies, "--copy")
    if not pairs:
        raise ValueError("stage tier requires at least one off-pod --copy <HOST:PATH>=<SHA256>")
    out: list[dict] = []
    for raw_loc, raw_sha in pairs:
        loc, sha = raw_loc.strip(), raw_sha.strip().lower()
        if not loc or not _HEX64.fullmatch(sha):
            raise ValueError(f"malformed --copy entry {raw_loc!r}={raw_sha!r}: expected <HOST:PATH>=<64-hex-sha256>")
        host, sep, remote_path = loc.partition(":")
        if not sep or not host or "/" in host or not remote_path.strip() or loc.startswith("/"):
            raise ValueError(
                f"--copy {loc!r} must be an independent off-pod HOST:PATH location (e.g. tower:/mnt/...), not a local path"
            )
        if sha not in tar_shas:
            raise ValueError(f"--copy {loc} has sha256 {sha}, which matches no --tar ({', '.join(sorted(tar_shas))})")
        out.append({"location": loc, "sha256": sha, "stated_by": "operator"})
    covered = {d["sha256"] for d in out}
    uncovered = sorted(tar_shas - covered)
    if uncovered:
        raise ValueError(f"every --tar must have an off-pod --copy statement; missing --copy for tar sha256 {uncovered[0]}")
    uniq = {(d["location"], d["sha256"]): d for d in out}
    return [uniq[k] for k in sorted(uniq)]


def _copy_verified_atomic(src: Path, dst: Path, want_size: int, want_sha256: str) -> None:
    """Stream-copy `src` -> `dst` via dot-temp + `fsync`, read back dot-temp to verify `want_size` and `want_sha256`,
    and atomically `os.replace` into `dst`. If `dst` already exists, verify its size and sha256 match."""
    if dst.is_symlink():
        raise ValueError(f"{dst}: refusing symlink destination")
    if dst.exists():
        if not dst.is_file():
            raise ValueError(f"{dst}: destination exists and is not a regular file")
        got_sz = dst.stat().st_size
        if got_sz != want_size:
            raise ValueError(f"{dst}: existing file size mismatch (got {got_sz}, expected {want_size})")
        got_sha = ids.sha256_file(dst).hex()
        if got_sha != want_sha256:
            raise ValueError(f"{dst}: existing file sha256 mismatch (got {got_sha}, expected {want_sha256})")
        return

    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp_dst = dst.with_name(f".{dst.name}.tmp-{os.getpid()}")
    if tmp_dst.exists() or tmp_dst.is_symlink():
        tmp_dst.unlink()
    try:
        with open(src, "rb") as rfh, open(tmp_dst, "wb") as wfh:
            while True:
                buf = rfh.read(8 << 20)
                if not buf:
                    break
                wfh.write(buf)
            wfh.flush()
            os.fsync(wfh.fileno())
        got_sz = tmp_dst.stat().st_size
        got_sha = ids.sha256_file(tmp_dst).hex()
        if got_sz != want_size or got_sha != want_sha256:
            raise ValueError(
                f"{tmp_dst}: post-copy verification mismatch (size {got_sz}/{want_size}, sha256 {got_sha}/{want_sha256})"
            )
        os.replace(tmp_dst, dst)
    except BaseException:
        if tmp_dst.exists() or tmp_dst.is_symlink():
            tmp_dst.unlink(missing_ok=True)
        raise


def _prune_empty_stage_dirs(root: Path, rel_path: str) -> None:
    """Prune empty leaf directories under `root` after unlinking `rel_path`, stopping above table/artifact `location`."""
    hit = classify(rel_path)
    if hit is not None:
        stop_rel = hit[0].location
    else:
        ahit = classify_artifact(rel_path)
        stop_rel = ahit[0].location if ahit is not None else rel_path.split("/", 1)[0]
    stop_dir = (Path(root) / stop_rel).resolve(strict=False)
    root_res = Path(root).resolve(strict=False)
    cur = (Path(root) / rel_path).parent
    while cur.resolve(strict=False) != stop_dir and cur.resolve(strict=False) != root_res:
        try:
            cur.rmdir()
        except OSError:
            break
        cur = cur.parent


def _check_stage_complete_for_tier(root: Path, stage: str) -> None:
    """Refuse `stage tier` if `stage` does not exist, has an active `.publishing.json` intent, is at depth `stored`
    or `incomplete`, or fails `biobox.stage.stage_incomplete` against its `runs/stage=<S>` records."""
    rf = ReleaseFiles(root, "_", [stage])
    if not rf.entries("contig_index"):
        raise FileNotFoundError(f"stage {stage}: no contig_index under {root}")

    runs_dir = root / "runs" / f"stage={stage}"
    if runs_dir.is_dir():
        intents = sorted(p.name for p in runs_dir.glob("*.publishing.json"))
        if intents:
            raise ValueError(f"stage {stage} has unpublished intent record(s) in {runs_dir}: {', '.join(intents)}")

    depth = stage_depth_on_disk(root, stage)
    if depth not in ("called", "annotated"):
        raise ValueError(
            f"stage {stage} is at depth {depth!r}; only completed stages at depth 'called' or 'annotated' may be cold-tiered"
        )

    if runs_dir.is_dir() and any(runs_dir.glob("*.json")):
        from biobox import stage as stage_mod
        from biobox.l1 import ncrna as ncrna_mod
        from biobox.l1.genecall import GENE_CALL_VERSION

        def _arg_after(argv: list[str], flag: str) -> str | None:
            for i, tok in enumerate(argv):
                if tok == flag and i + 1 < len(argv):
                    return argv[i + 1]
                if tok.startswith(flag + "="):
                    return tok.split("=", 1)[1]
            return None

        run_files = sorted(p for p in runs_dir.glob("*.json") if p.is_file())
        gcvs = sorted({parts["gene_call_version"] for _, parts in rf.entries("protein_seq") if "gene_call_version" in parts})
        gcv = gcvs[0] if gcvs else GENE_CALL_VERSION
        lib_names = {parts["library"] for _, parts in rf.entries("l1_domains") if "library" in parts}
        for rp in run_files:
            if not rp.name.startswith("domains-"):
                continue
            rec = json.loads(rp.read_text())
            argv = rec.get("argv") or []
            lname = _arg_after(argv, "--library")
            lver = _arg_after(argv, "--library-version")
            if lname and lver:
                lib_names.add(f"{lname}-{lver}")
                continue
            stem = rp.name.removesuffix(".json")
            for suf in (".plan", ".merge"):
                if stem.endswith(suf):
                    stem = stem[: -len(suf)]
            if ".shard-" in stem:
                stem = stem.split(".shard-", 1)[0]
            lib_tag = stem.removeprefix("domains-")
            if "-" in lib_tag:
                lib_names.add(lib_tag)
        libs: list[tuple[str, str]] = []
        for lib_full in sorted(lib_names):
            lname, sep, lver = lib_full.rpartition("-")
            if sep and lname and lver:
                libs.append((lname, lver))

        has_crispr = any(rp.name.startswith("crispr-") for rp in run_files)
        ncrna_cm: Path | None = None
        ncrna_set = ncrna_mod.DEFAULT_SET
        ncrna_tags: set[str] = set()
        for rp in run_files:
            if not rp.name.startswith("ncrna-"):
                continue
            stem = rp.name.removesuffix(".json")
            for suf in (".plan", ".merge"):
                if stem.endswith(suf):
                    stem = stem[: -len(suf)]
            if ".shard-" in stem:
                stem = stem.split(".shard-", 1)[0]
            ncrna_tags.add(stem)
            rec = json.loads(rp.read_text())
            argv = rec.get("argv") or []
            cm_val = _arg_after(argv, "--cm")
            if cm_val and Path(cm_val).is_file():
                ncrna_cm = Path(cm_val)
            set_val = _arg_after(argv, "--ncrna-set")
            if set_val:
                ncrna_set = set_val

        for tag in sorted(ncrna_tags):
            merged_rp = runs_dir / f"{tag}.json"
            if not merged_rp.is_file():
                raise ValueError(f"stage {stage} is incomplete: {tag}: no run record ({merged_rp.relative_to(root)})")

        for rp in run_files:
            rec = json.loads(rp.read_text())
            if rec.get("exit_code") != 0:
                raise ValueError(f"stage {stage} has failed run record {rp.name}: exit_code={rec.get('exit_code')}")

        eff_depth = "annotated" if libs else "called"
        inc = stage_mod.stage_incomplete(
            root,
            stage,
            eff_depth,
            libraries=libs,
            crispr=has_crispr,
            ncrna_cm=ncrna_cm if libs or ncrna_cm is not None else None,
            ncrna_set=ncrna_set,
            gene_call_version=gcv,
        )
        if inc:
            raise ValueError(f"stage {stage} is incomplete ({len(inc)} missing step(s)): {', '.join(inc)}")


def tier_stage(
    root: Path,
    stage: str,
    *,
    tars,
    copies,
    cold_dir: Path | str | None = None,
    profile_path: Path | str | None = None,
    min_file_bytes: int | None = None,
) -> dict:
    """Cold-tier completed stage `stage`'s `>= min_file_bytes` eligible heavy files from `root` to `cold_dir`,
    writing `archived/stage=<stage>.json` atomically before unlinking hot originals (DEC-98 (2), card A-35)."""
    root = Path(root).resolve()
    if (root / "STOP").exists():
        raise ValueError(f"STOP file exists in {root}; refusing stage tier (AGENTS.md §7.4)")
    check_stages([stage])

    prof = None
    if profile_path is not None:
        from biobox import profile

        prof = profile.load(profile_path)

    raw_cold = cold_dir if cold_dir is not None else (prof.cold_stages if prof is not None else None)
    if raw_cold is None or not str(raw_cold).strip():
        raise ValueError("stage tier requires --cold-dir DIR or --profile PROFILE with cold_stages configured")
    cold_raw_path = Path(raw_cold)
    under_stor = _is_under_stor(cold_raw_path)
    cold_p = cold_raw_path.resolve(strict=False)
    if _is_subpath(cold_p, root) or _is_subpath(root, cold_p):
        raise ValueError(f"--cold-dir {cold_p} must be outside --root {root}")

    floor = (
        int(min_file_bytes)
        if min_file_bytes is not None
        else (int(prof.small_file_floor_bytes) if prof is not None else STOR_FLOOR_BYTES)
    )
    if floor < 1:
        raise ValueError(f"--min-file-bytes must be >= 1, got {floor}")
    if under_stor and floor < STOR_FLOOR_BYTES:
        raise ValueError(
            f"refusing --min-file-bytes {floor} < {STOR_FLOOR_BYTES} (64 MiB) for /stor destination {cold_raw_path} "
            "(AGENTS.md §7.3 forbids files under 64 MiB on /stor)"
        )

    tar_entries = _parse_stage_tars(tars)
    copy_entries = _parse_stage_copies(copies, {t["sha256"] for t in tar_entries})

    apath = stage_archived_path(root, stage)
    if apath.is_file():
        existing = read_stage_archived(root, stage)
        assert existing is not None
        rec_cold = Path(str(existing.get("cold_dir", ""))).resolve(strict=False)
        if rec_cold != cold_p:
            raise ValueError(
                f"stage {stage} is already tiered ({apath}) to {rec_cold}, not {cold_p}"
            )
        if existing.get("tars") != tar_entries:
            raise ValueError(
                f"stage {stage} is already tiered ({apath}) with different tars: "
                f"recorded {existing.get('tars')}, requested {tar_entries}"
            )
        recorded = list(existing.get("tiered_files") or ())
        if not recorded:
            raise ValueError(f"{apath}: empty tiered_files in existing archive record")
        for item in recorded:
            if not (
                isinstance(item, dict)
                and isinstance(item.get("path"), str)
                and isinstance(item.get("size_bytes"), int)
                and _HEX64.fullmatch(str(item.get("sha256", "")))
            ):
                raise ValueError(f"{apath}: malformed tiered_files entry {item!r}")
        tar_probs = _check_tars(tar_entries, recorded)
        if tar_probs:
            shown = "; ".join(tar_probs[:3]) + ("; ..." if len(tar_probs) > 3 else "")
            raise ValueError(f"stage {stage}: --tar verification failed ({len(tar_probs)} problems): {shown}")
        for item in recorded:
            cp = cold_p / item["path"]
            if not cp.is_file() or cp.is_symlink():
                raise ValueError(f"stage {stage}: cold file missing at {cp}")
            if cp.stat().st_size != item["size_bytes"] or ids.sha256_file(cp).hex() != item["sha256"]:
                raise ValueError(f"stage {stage}: cold file mismatch at {cp}")
        for item in recorded:
            hp = root / item["path"]
            if hp.exists():
                hp.unlink()
                _prune_empty_stage_dirs(root, item["path"])
        return {
            "already_archived": True,
            "archived_path": apath.relative_to(root).as_posix(),
            "bytes_moved": sum(item["size_bytes"] for item in recorded),
            "cold_dir": str(cold_p),
            "stage": stage,
            "tiered_files": recorded,
        }

    _check_stage_complete_for_tier(root, stage)

    eligible: list[dict] = []
    for p in sorted(root.rglob("*")):
        if not p.is_file() or p.name.startswith("."):
            continue
        rel = p.relative_to(root).as_posix()
        if rel.split("/", 1)[0] in EXCLUDED_TREES:
            continue
        if _path_parts(rel).get("stage") != stage:
            continue
        if not _is_eligible_cold_stage_rel(rel, stage):
            continue
        sz = p.stat().st_size
        if sz < floor:
            continue
        if under_stor and sz < STOR_FLOOR_BYTES:
            raise ValueError(f"refusing to write {sz} B (< {STOR_FLOOR_BYTES} B) to /stor: {rel}")
        eligible.append({
            "path": rel,
            "sha256": ids.sha256_file(p).hex(),
            "size_bytes": sz,
        })
    eligible.sort(key=lambda e: e["path"])

    # Always verify --tar sha256(s) and member integrity BEFORE touching cold_dir or root
    tar_probs = _check_tars(tar_entries, eligible)
    if tar_probs:
        shown = "; ".join(tar_probs[:3]) + ("; ..." if len(tar_probs) > 3 else "")
        raise ValueError(
            f"stage {stage}: --tar verification failed ({len(tar_probs)} problems; nothing moved): {shown}"
        )

    if not eligible:
        return {
            "already_archived": False,
            "archived_path": None,
            "bytes_moved": 0,
            "cold_dir": str(cold_p),
            "stage": stage,
            "tiered_files": [],
        }

    # Pre-check any pre-existing cold files before copying so a stale mismatch fails cleanly before writing anything new
    for item in eligible:
        dst = cold_p / item["path"]
        if dst.exists() or dst.is_symlink():
            _copy_verified_atomic(root / item["path"], dst, item["size_bytes"], item["sha256"])

    for item in eligible:
        _copy_verified_atomic(root / item["path"], cold_p / item["path"], item["size_bytes"], item["sha256"])

    record = {
        "archived_by": STAGE_ARCHIVED_BY,
        "cold_dir": str(cold_p),
        "copies": copy_entries,
        "schema_version": 1,
        "stage": stage,
        "tars": tar_entries,
        "tiered_files": eligible,
    }
    _atomic_write(apath, json.dumps(record, indent=2, sort_keys=True).encode() + b"\n")

    for item in eligible:
        hp = root / item["path"]
        if hp.exists():
            hp.unlink()
        _prune_empty_stage_dirs(root, item["path"])

    return {
        "already_archived": False,
        "archived_path": apath.relative_to(root).as_posix(),
        "bytes_moved": sum(item["size_bytes"] for item in eligible),
        "cold_dir": str(cold_p),
        "stage": stage,
        "tiered_files": eligible,
    }


def _restore_from_tars(root: Path, tar_entries: list[dict], missing_items: list[dict]) -> None:
    """Fallback streaming restore of `missing_items` from `tar_entries` into `root`, verifying each tar's sha256 and
    each extracted file's `size_bytes` and `sha256` via dot-temp + `fsync` + `os.replace`."""
    import tarfile

    need = {e["path"]: e for e in missing_items}
    restored: set[str] = set()
    for t in tar_entries:
        tp = Path(t["path"])
        if not tp.is_file():
            continue
        with open(tp, "rb") as fh:
            reader = _HashingReader(fh)
            staged_tmps: list[tuple[Path, Path, str]] = []
            try:
                with tarfile.open(fileobj=reader, mode="r|*") as tf:
                    while True:
                        m = tf.next()
                        if m is None:
                            break
                        tf.members.clear()
                        name = _tar_member_path(m.name)
                        if name not in need or name in restored:
                            continue
                        want = need[name]
                        if _tar_member_kind(m) != "file" or m.size != want["size_bytes"]:
                            raise ValueError(f"{tp}: invalid member {name} during stage restore")
                        dst = root / name
                        dst.parent.mkdir(parents=True, exist_ok=True)
                        tmp_dst = dst.with_name(f".{dst.name}.restore-{os.getpid()}")
                        tmp_dst.unlink(missing_ok=True)
                        member = tf.extractfile(m)
                        h = hashlib.sha256()
                        with open(tmp_dst, "wb") as wfh:
                            for block in iter(lambda: member.read(_TAR_BLOCK), b""):
                                h.update(block)
                                wfh.write(block)
                            wfh.flush()
                            os.fsync(wfh.fileno())
                        if h.hexdigest() != want["sha256"]:
                            tmp_dst.unlink(missing_ok=True)
                            raise ValueError(f"{tp}: member {name} sha256 mismatch during stage restore")
                        staged_tmps.append((tmp_dst, dst, name))
                for _ in iter(lambda: reader.read(_TAR_BLOCK), b""):
                    pass
                if reader.sha.hexdigest() != t["sha256"]:
                    raise ValueError(
                        f"--tar sha256 mismatch for {tp}: expected {t['sha256']}, got {reader.sha.hexdigest()}"
                    )
                for tmp_dst, dst, name in staged_tmps:
                    os.replace(tmp_dst, dst)
                    restored.add(name)
                staged_tmps.clear()
            finally:
                for tmp_dst, _, _ in staged_tmps:
                    tmp_dst.unlink(missing_ok=True)

    still_missing = sorted(set(need) - restored)
    if still_missing:
        raise FileNotFoundError(
            f"stage restore could not find {len(still_missing)} file(s) in cold_dir or tars: {still_missing[0]}"
        )


def restore_stage(
    root: Path,
    stage: str,
    *,
    cold_dir: Path | str | None = None,
    profile_path: Path | str | None = None,
    tars=(),
) -> dict:
    """Restore cold-tiered files of `stage` back to `<root>/<path>`, leaving `<cold_dir>` untouched (AGENTS.md §7.5)
    and unlinking `<root>/archived/stage=<stage>.json` only after every file is verified in `<root>`."""
    root = Path(root).resolve()
    if (root / "STOP").exists():
        raise ValueError(f"STOP file exists in {root}; refusing stage restore (AGENTS.md §7.4)")
    check_stages([stage])

    apath = stage_archived_path(root, stage)
    if not apath.is_file():
        raise FileNotFoundError(f"stage {stage} is not cold-tiered (no {apath})")
    rec = read_stage_archived(root, stage)
    assert rec is not None

    prof = None
    if profile_path is not None:
        from biobox import profile

        prof = profile.load(profile_path)

    if cold_dir is not None:
        eff_cold = Path(cold_dir)
    elif isinstance(rec.get("cold_dir"), str) and rec["cold_dir"]:
        eff_cold = Path(rec["cold_dir"])
    elif prof is not None and prof.cold_stages:
        eff_cold = Path(prof.cold_stages)
    else:
        eff_cold = None

    tar_entries = _parse_stage_tars(tars) if tars else list(rec.get("tars") or ())
    tiered = list(rec.get("tiered_files") or ())
    need_from_tar: list[dict] = []

    for item in tiered:
        rel = item["path"]
        sz = int(item["size_bytes"])
        sha = str(item["sha256"]).lower()
        dst = root / rel
        if dst.exists() or dst.is_symlink():
            if dst.is_symlink() or not dst.is_file():
                raise ValueError(f"{dst}: non-regular file blocks stage restore")
            if dst.stat().st_size != sz or ids.sha256_file(dst).hex() != sha:
                raise ValueError(f"{dst}: existing hot file differs from recorded sha256/size")
            continue
        if eff_cold is not None and (eff_cold / rel).is_file():
            _copy_verified_atomic(eff_cold / rel, dst, sz, sha)
        else:
            need_from_tar.append({"path": rel, "size_bytes": sz, "sha256": sha})

    if need_from_tar:
        if not tar_entries:
            raise FileNotFoundError(
                f"stage {stage}: {need_from_tar[0]['path']} missing from cold_dir and no --tar available"
            )
        _restore_from_tars(root, tar_entries, need_from_tar)

    apath.unlink()
    arch_parent = apath.parent
    try:
        arch_parent.rmdir()
    except OSError:
        pass

    return {
        "bytes_restored": sum(int(e["size_bytes"]) for e in tiered),
        "restored_files": len(tiered),
        "stage": stage,
    }


class NoLatestRelease(ValueError):
    """No release of the root qualifies for `--release latest`; the message says why each candidate did not."""


def release_order(name: str) -> tuple:
    """The sort key of a release name by DEC-52 (card W-37): first any name of neither scheme (`rS<k>.<n>`, a test's
    own), by name; then the names of the old scheme in the order they were built (`OLD_SCHEME`: `rN.3` before `rM.1`
    before `rM.2`); then a name `r<YY>.<MM>.<n>` by (year, month, number) as numbers, so `r26.11.10` comes after
    `r26.11.9`. The name breaks ties (`r27.01.1`, `r27.1.1`)."""
    m = ROLLING_NAME.fullmatch(name)
    if m is not None:
        return (2, int(m[1]), int(m[2]), int(m[3]), name)
    if name in OLD_SCHEME:
        return (1, OLD_SCHEME.index(name), 0, 0, name)
    return (0, 0, 0, 0, name)


def manifest_releases(root: Path) -> list[str]:
    """The releases of the root that have a manifest (`manifests/release=<R>.json`), in `release_order`."""
    d = Path(root) / "manifests"
    names = [p.name[len("release="):-len(".json")] for p in d.glob("release=*.json") if p.is_file()] \
        if d.is_dir() else []
    return sorted(names, key=release_order)


def latest_release(root: Path, qualifies=None) -> str:
    """What `--release latest` names (card W-37): the release of the root with the greatest name by `release_order`
    that has a manifest, is not archived (card C-54), and, when `qualifies` is given, for which `qualifies(name)` is
    None (else it returns why the release does not qualify). Reads the manifests directory's listing; writes nothing.
    NoLatestRelease, with the reason for each release passed over, when none qualifies."""
    names = [n for n in manifest_releases(root) if n != LATEST]
    if not names:
        raise NoLatestRelease(f"no release under {root} has a manifest (manifests/release=<R>.json); a release is "
                              "listed by `bio-box releases`, and its manifest written by `bio-box release manifest`")
    why_not = []
    for name in reversed(names):
        if is_archived(root, name):
            why_not.append(f"{name}: release is archived")
            continue
        why = qualifies(name) if qualifies is not None else None
        if why is None:
            return name
        why_not.append(f"{name}: {why}")
    raise NoLatestRelease(f"none of the {len(names)} releases with a manifest under {root} qualifies: "
                          + "; ".join(why_not))


class ReleaseFiles:
    """The files of one release that a query-time reader may open (card B-28; AGENTS §3.9).

    With a manifest (`of` reads `manifests/release=<R>.json` when it exists, or takes the one given),
    exactly the manifest's files and artifacts: a file written after it is not the release's. Without
    one, the files of the stages the release's `release_def` names: each listed stage's own directory
    of a table is listed (a glob over buckets or libraries inside it, never over stage directories), so
    a stage on disk the release does not list is never opened. A table partitioned by release is listed
    in the release's own `release=<R>` directory only (card B-33: tokens, postings, clusters, `contig_dim`,
    `ledger/release=<R>/`); other files outside any stage partition (`tape_version_def`, unpartitioned
    tables) are listed by their location, filtered by the partitions a caller asks for. Files come in the
    release's stage order, then part order.

        files = ReleaseFiles.of(root, "rS0.1")
        files.table("contig_tapes", tape_version=tv)      # [Path]
        files.entries("l1_domains")                       # [(Path, {"library": ..., "stage": ...})]
        files.artifact("seq_shards")                      # the shard files, without their indexes
    """

    def __init__(self, root: Path, release: str, stages, manifest: dict | None = None, rounds=None):
        self.root = Path(root)
        self.release = release
        self.stages = check_stages(stages)
        self.manifest = manifest
        self._rank = {s: i for i, s in enumerate(self.stages)}
        if rounds is not None:
            self.rounds = check_rounds(rounds)
        elif manifest is not None:
            self.rounds = sorted(_manifest_rounds(manifest, self.root))
        else:
            self.rounds = release_rounds(self.root, release)
        self._round_rank = {r: i for i, r in enumerate(self.rounds)}

    @classmethod
    def from_manifest(cls, root: Path, manifest: dict) -> "ReleaseFiles":
        """The release's files strictly from `manifest` under `root`."""
        return cls.of(root, manifest["release_id"], manifest)

    @classmethod
    def of(cls, root: Path, release: str, manifest: dict | None = None) -> "ReleaseFiles":
        """The release's files: from `manifest`, else from `manifests/release=<R>.json` if present, else from
        `release_stages` (FileNotFoundError when the release has neither a manifest nor a `release_def`)."""
        root = Path(root)
        if manifest is None and manifest_path(root, release).exists():
            manifest = read_manifest(manifest_path(root, release))
        if manifest is not None:
            if manifest["release_id"] != release:
                raise ValueError(f"manifest of release {manifest['release_id']} given for release {release}")
            return cls(root, release, manifest["stages"], manifest)
        return cls(root, release, release_stages(root, release))

    @property
    def source(self) -> str:
        """`manifest` or `release_def`: where the file lists come from."""
        return "manifest" if self.manifest is not None else "release_def"

    def _order(self, rel_path: str, parts: dict) -> tuple:
        return (
            self._rank.get(parts.get("stage"), -1),
            self._round_rank.get(parts.get("round"), -1),
            io.part_key(rel_path),
        )

    def entries(self, name: str, **want) -> list[tuple[Path, dict]]:
        """(path, partitions) of table `name`'s files of the release whose partitions include `want`."""
        want = {k: str(v) for k, v in want.items()}
        if self.manifest is not None:
            found = [
                (resolve_stage_file(self.root, f["path"]), f["partitions"], f["path"])
                for f in self.manifest["files"]
                if f["table"] == name
            ]
        else:
            found = self._layout(name, want)
        keep = [(p, parts, rel) for p, parts, rel in found if all(parts.get(k) == v for k, v in want.items())]
        return [(p, dict(parts)) for p, parts, _ in sorted(keep, key=lambda x: self._order(x[2], x[1]))]

    def table(self, name: str, **want) -> list[Path]:
        """The paths of `entries(name, **want)`."""
        return [p for p, _ in self.entries(name, **want)]

    def _layout(self, name: str, want: dict[str, str]) -> list[tuple[Path, dict, str]]:
        """A table's files from the registry layout: one listing per key set, per listed stage and per listed round."""
        spec = TABLES[name]
        base = self.root / spec.location
        if spec.location.endswith(".parquet"):
            return [(base, {}, spec.location)] if base.is_file() else []
        out = []
        fixed = {"release": self.release}  # a `release=` partition holds that release's files only (card B-33)
        # limitation: a version-only table (tape_version_def) is listed by `want`, not by the versions the release uses
        for keys in key_sets(spec):
            for stage in (self.stages if "stage" in keys else [None]):
                for rnd in (self.rounds if "round" in keys else [None]):
                    dirs = "/".join(
                        f"{k}={stage if k == 'stage' else rnd if k == 'round' else fixed.get(k, want.get(k, '*'))}"
                        for k in keys
                    )
                    rel_dir = f"{spec.location}/{dirs}" if dirs else spec.location
                    for rel, p in stage_part_entries(self.root, rel_dir, "*.parquet"):
                        hit = classify(rel)
                        if hit is not None and hit[0].name == name:
                            out.append((p, hit[1], rel))
        return out

    def artifact(self, name: str) -> list[Path]:
        """The files of artifact `name` in the release (its main files; companions such as a shard's `.fai`
        and `.gzi` are left out), in stage order, then by canonical root-relative path."""
        spec = ARTIFACTS[name]
        if self.manifest is not None:
            found = [
                (resolve_stage_file(self.root, a["path"]), a["partitions"], a["path"])
                for a in self.manifest.get("artifacts", [])
                if a["artifact"] == name
            ]
        elif spec.single_file:
            base = self.root / spec.location
            found = [(base, {}, spec.location)] if base.is_file() else []
        else:
            by_rel: dict[str, tuple[Path, dict]] = {}
            for stage in (self.stages if "stage" in spec.partition_keys else [None]):
                dirs = "/".join(f"{k}={stage if k == 'stage' else '*'}" for k in spec.partition_keys)
                base = self.root / spec.location
                for p in sorted(base.glob(f"{dirs}/*" if dirs else "*")) if base.exists() else []:
                    if p.is_file() and re.fullmatch(spec.pattern, p.name):
                        rel = p.relative_to(self.root).as_posix()
                        by_rel[rel] = (p, classify_artifact(rel)[1])
                if stage is not None and is_stage_archived(self.root, stage):
                    rec = read_stage_archived(self.root, stage)
                    if isinstance(rec, dict) and isinstance(rec.get("cold_dir"), str) and rec["cold_dir"]:
                        cdir = Path(rec["cold_dir"])
                        full_pat = f"{spec.location}/{dirs}/*" if dirs else f"{spec.location}/*"
                        for item in rec.get("tiered_files") or ():
                            if isinstance(item, dict) and isinstance(item.get("path"), str):
                                rel = item["path"]
                                if rel not in by_rel and _rel_matches_glob(rel, full_pat):
                                    cp = cdir / rel
                                    if cp.is_file() and re.fullmatch(spec.pattern, cp.name):
                                        by_rel[rel] = (cp, classify_artifact(rel)[1])
            found = [(p, parts, rel) for rel, (p, parts) in sorted(by_rel.items())]
        main = [(p, parts, rel) for p, parts, rel in found if re.fullmatch(spec.pattern, Path(rel).name)]
        return [p for p, parts, rel in sorted(main, key=lambda x: (self._rank.get(x[1].get("stage"), -1), x[2]))]


def build_manifest(root: Path, release_id: str, stages) -> dict:
    """The release's manifest: every .parquet and artifact file under `root` in the release's scope (card
    B-33, `VERSION_ONLY` above): the files of `stages` (the release's, card B-25), its own `release=<R>`
    files, the `tape_version_def` of each tape version those files use, and the unpartitioned files. A
    stage directory the release does not list is ignored without being read, as are other releases' files
    and definitions of tape versions the release does not use; a listed stage with no file raises
    FileNotFoundError; `stages` must equal the release's `release_def` when it has one. Refuses strays
    and bad paths anywhere under `root`, and schema drift in the release's files."""
    root = Path(root).resolve()
    stages = verify_release_def(root, release_id, stages)
    rounds = release_rounds(root, release_id)
    by_rel_pq: dict[str, Path] = {}
    for path in sorted(root.rglob("*.parquet")):
        rel = path.relative_to(root).as_posix()
        if rel.split("/", 1)[0] in EXCLUDED_TREES:
            continue
        by_rel_pq[rel] = path
    cold_stage_artifacts: set[str] = set()
    for s in stages:
        if is_stage_archived(root, s):
            rec = read_stage_archived(root, s)
            s_probs, s_map = _validate_stage_archived_record(rec, s, root)
            if s_probs:
                raise ValueError(f"release {release_id}: {s_probs[0]}")
            for rel, (cp, want_sz, _) in s_map.items():
                if not cp.is_file():
                    raise FileNotFoundError(f"release {release_id}: cold-tiered file missing at {cp}")
                if cp.stat().st_size != want_sz:
                    raise ValueError(f"release {release_id}: cold-tiered file size differs at {cp}")
                if rel.endswith(".parquet"):
                    by_rel_pq[rel] = cp
                else:
                    cold_stage_artifacts.add(s)
    hits = []
    for rel, path in sorted(by_rel_pq.items()):
        hit = classify(rel)
        if hit is None:
            raise LayoutError(f"{rel}: no registered table claims this path (LY-10)")
        hits.append((path, rel, *hit))
    # (a), (b), (d) and (e) first (no tape version given: no (c) file is kept): the tape versions their files
    # use decide which definitions (c) are the release's
    direct = _in_release(set(stages), release_id, rounds=set(rounds))
    used = _used_tape_versions(parts for _, _, spec, parts in hits if direct(spec.name, parts))
    in_release = _in_release(set(stages), release_id, used, rounds=set(rounds))
    picked = [h for h in hits if in_release(h[2].name, h[3])]
    present = (
        {parts.get("stage") for _, _, _, parts in picked}
        | {
            s
            for spec in ARTIFACTS.values()
            if spec.partition_keys[:1] == ("stage",)
            for s in stages
            if (root / spec.location / f"stage={s}").is_dir()
        }
        | cold_stage_artifacts
    )
    missing = [s for s in stages if s not in present]
    if missing:
        raise FileNotFoundError(f"release {release_id}: listed stages {missing} have no files under {root}")
    present_rounds = {parts.get("round") for _, _, _, parts in picked if "round" in parts}
    missing_rounds = [r for r in rounds if r not in present_rounds]
    if missing_rounds:
        raise FileNotFoundError(f"release {release_id}: listed rounds {missing_rounds} have no files under {root}")
    files = []
    for path, rel, spec, parts in picked:
        pf = pq.ParquetFile(path)
        md = pf.metadata
        n_cols = compatible_columns(pf.schema_arrow, spec.schema)
        if n_cols is None:
            raise LayoutError(f"{rel}: schema differs from registry table {spec.name} (C-01)")
        _check_derived_partitions(rel, parts, md, path)
        files.append({
            "path": rel,
            "table": spec.name,
            "partitions": parts,
            "sha256": ids.sha256_file(path).hex(),
            "bytes": path.stat().st_size,
            "rows": md.num_rows,
            "row_groups": md.num_row_groups,
            "schema_hash": schema_hash(pf.schema_arrow),
            "n_columns": n_cols,
        })
    params_path = root / ARTIFACTS["store_params"].location
    params = json.loads(params_path.read_text()) if params_path.exists() else {}
    return {
        "manifest_version": MANIFEST_VERSION,
        "release_id": release_id,
        "stages": stages,
        "root": str(root),
        "params": params,
        "tables": {name: schema_hash(spec.schema) for name, spec in sorted(TABLES.items())},
        "files": files,
        "artifacts": _artifact_entries(root, in_release),
    }


def manifest_bytes(manifest: dict) -> bytes:
    return json.dumps(manifest, sort_keys=True, separators=(",", ":")).encode()


def manifest_hash(manifest: dict) -> str:
    """BLAKE3-128 of the canonical manifest, excluding `root` so it is the same on every host."""
    portable = {k: v for k, v in manifest.items() if k != "root"}
    return blake3.blake3(manifest_bytes(portable)).hexdigest(length=16)


def _atomic_write(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp-{os.getpid()}")
    tmp.write_bytes(data)
    os.replace(tmp, path)


def _refuse_record(root: Path, out: Path, rel: str, what: str) -> Path:
    """`out / rel`, after refusing (FileExistsError) when `root` or `out` already holds `rel`."""
    for base in dict.fromkeys([Path(root).resolve(), Path(out).resolve()]):
        if (base / rel).exists():
            raise FileExistsError(f"{base / rel}: {what} is written once; refusing to overwrite")
    return Path(out) / rel


def write_manifest(manifest: dict, path: Path | None = None, out: Path | None = None) -> Path:
    """Write `manifest` as sorted-key JSON under a temporary name renamed into place; return its path.

    With `path`: at that path. Without (card C-08): as the `release_manifest` artifact,
    `manifests/release=<R>.json` under `out` (default: the manifest's own `root`; under run-step
    `$BIOBOX_STAGING`, from which run-step publishes it), written once: FileExistsError, before
    anything is written, when the root or `out` already holds the release's manifest. The file holds
    the manifest's `root`, the data root it lists (`build_manifest`), wherever it is written."""
    if path is None:
        root = Path(manifest["root"])
        rel = manifest_path("", manifest["release_id"]).as_posix()
        path = _refuse_record(root, root if out is None else out, rel, f"the manifest of release {manifest['release_id']}")
    _atomic_write(Path(path), json.dumps(manifest, sort_keys=True, indent=1).encode() + b"\n")
    return Path(path)


def read_manifest(path: Path) -> dict:
    return json.loads(Path(path).read_text())


def _claimed_by(rel: str) -> tuple[str, dict[str, str]] | None:
    """The table or artifact that claims a root-relative path, with its partitions; None for a stray."""
    try:
        hit = classify(rel) or classify_artifact(rel)
    except LayoutError:
        return None
    return (hit[0].name, hit[1]) if hit else None


def verify_manifest(manifest: dict, root: Path | None = None) -> list[str]:
    """LY-10: every listed file exists with its sha256 and size, and no unlisted .parquet or artifact file
    exists in the release's scope (card B-33, as `build_manifest` draws it, narrowed by card C-19). A file of
    a stage the release does not list (card B-25), of another release's `release=` partition, or defining a
    tape version none of the listed files uses is not the release's and is ignored; so is a file under a
    listed stage of a library, producer, version or step the release does not use there (`_owner_key`: no
    listed file has its table, stage and partitions), such as a library scanned on the stage after the
    release was built; and a `contig_label` file of a listed stage for which the manifest lists none (card C-34,
    `STAGE_ADDED_TABLES`: label files `bio-box stage labels` gave a stage after the release was built). Any other
    stray is reported: a second part beside a listed file, a file of a stage table with no such partition, and one
    no table claims, except in the trees `build_manifest` leaves out (`EXCLUDED_TREES`: the search pack and runs,
    written after the release, card B-28)."""
    root = Path(root or manifest["root"])
    used = _used_tape_versions(f["partitions"] for f in manifest["files"])
    rounds = _manifest_rounds(manifest, root)
    in_release = _in_release(set(manifest["stages"]), manifest["release_id"], used, rounds=rounds)
    problems = []
    valid_retired: set[str] = set()
    apath = archived_path(root, manifest["release_id"])
    if apath.is_file():
        try:
            arch_rec = json.loads(apath.read_text())
        except (OSError, ValueError):
            problems.append(f"archived record invalid: archived/release={manifest['release_id']}.json")
        else:
            arch_probs, valid_retired = _validate_archived_record(arch_rec, manifest, root)
            problems.extend(arch_probs)
    cold_stage_files: dict[str, tuple[Path, int, str]] = {}
    for s in manifest.get("stages", ()):
        sapath = stage_archived_path(root, s)
        if sapath.is_file():
            try:
                srec = json.loads(sapath.read_text())
            except (OSError, ValueError):
                problems.append(f"stage archived record invalid: archived/stage={s}.json")
            else:
                s_probs, s_map = _validate_stage_archived_record(srec, s, root)
                problems.extend(s_probs)
                cold_stage_files.update(s_map)
    listed = set()
    owned = {None}  # with the (table, stage, partitions) of every listed stage file that has more than a stage
    for f in manifest["files"] + manifest.get("artifacts", []):
        listed.add(f["path"])
        owned.add(_owner_key(f.get("table") or f["artifact"], f["partitions"]))
        if f["path"] in valid_retired:
            continue
        if f["path"] in cold_stage_files:
            cp, rec_sz, rec_sha = cold_stage_files[f["path"]]
            if rec_sz != f["bytes"] or rec_sha != f["sha256"]:
                problems.append(f"stage archived record mismatch: {f['path']}")
                continue
            p = cp
        else:
            p = root / f["path"]
        if not p.exists():
            problems.append(f"missing: {f['path']}")
            continue
        if p.stat().st_size != f["bytes"]:
            problems.append(f"size differs: {f['path']}")
        elif ids.sha256_file(p).hex() != f["sha256"]:
            problems.append(f"sha256 differs: {f['path']}")
    present_rels = {p.relative_to(root).as_posix() for p in root.rglob("*.parquet")}
    for spec in ARTIFACTS.values():
        present_rels.update(p.relative_to(root).as_posix() for p in _artifact_files(root, spec))
    present_rels.update(cold_stage_files.keys())
    for rel in sorted(present_rels):
        if rel in listed or rel.split("/", 1)[0] in EXCLUDED_TREES:  # as build_manifest: runs carry their own records
            continue
        hit = _claimed_by(rel)
        if hit is not None and not in_release(*hit):
            continue
        if hit is not None and _owner_key(*hit) not in owned:  # added to the stage by a step the release does not use
            continue
        problems.append(f"not in manifest: {rel}")
    return problems


def swap_current(manifests_dir: Path, release_id: str) -> Path:
    """Point `current.json` at `release=<R>.json` with an atomic rename of a fresh symlink."""
    d = Path(manifests_dir)
    target = f"release={release_id}.json"
    if not (d / target).exists():
        raise FileNotFoundError(d / target)
    tmp = d / f".current.json.tmp-{os.getpid()}"
    if tmp.is_symlink() or tmp.exists():
        tmp.unlink()
    os.symlink(target, tmp)
    os.replace(tmp, d / "current.json")
    return d / "current.json"


# --- catalog -----------------------------------------------------------------

_DUCK = {
    pa.string(): "VARCHAR", pa.bool_(): "BOOLEAN", pa.binary(): "BLOB",
    pa.int8(): "TINYINT", pa.int16(): "SMALLINT", pa.int32(): "INTEGER", pa.int64(): "BIGINT",
    pa.uint8(): "UTINYINT", pa.uint16(): "USMALLINT", pa.uint32(): "UINTEGER", pa.uint64(): "UBIGINT",
    pa.float32(): "FLOAT", pa.float64(): "DOUBLE",
}


def duck_type(t: pa.DataType) -> str:
    if pa.types.is_fixed_size_binary(t):
        return "BLOB"  # DuckDB has no fixed-size binary (LY-07)
    if pa.types.is_timestamp(t):
        return "TIMESTAMPTZ" if t.tz else "TIMESTAMP"
    if pa.types.is_list(t):
        return duck_type(t.value_type) + "[]"
    return _DUCK[t]


def _sql_str(s: str) -> str:
    return "'" + s.replace("'", "''") + "'"


def _view_sql(spec: TableSpec, files: list[tuple[str, tuple[str, ...]]],
              n_columns: int | dict[tuple[str, ...], int] | None = None) -> str:
    """The view over `files`, (path, the partition keys of its path). One `read_parquet` per key set: a
    table with several (the ledger, card B-28; round tables, card C-38e) is their UNION ALL, each key a
    set lacks a typed NULL. `n_columns` may be an int or a mapping from partition key set tuple to the
    widest file column count in that branch so an 8-column pre-C-38d `stage=` ledger unions cleanly with
    10-column `release=` / `round=` ledgers (card C-38e, LY-09)."""
    keys_all = all_keys(spec)
    if not files:
        cols = [f'CAST(NULL AS {duck_type(f.type)}) AS "{f.name}"' for f in spec.schema]
        cols += [f'CAST(NULL AS VARCHAR) AS "{k}"' for k in keys_all]
        return f"CREATE VIEW {spec.name} AS SELECT {', '.join(cols)} WHERE false"
    groups: dict[tuple[str, ...], list[str]] = {}
    for path, keys in files:
        groups.setdefault(tuple(keys), []).append(path)
    selects = []
    for keys in sorted(groups, key=lambda ks: key_sets(spec).index(ks) if ks in key_sets(spec) else len(key_sets(spec))):
        # union_by_name reads files written before a nullable column was added (LY-09); a column no
        # file in this branch has yet is a typed NULL
        if isinstance(n_columns, dict):
            n = n_columns.get(keys, len(spec.schema))
        else:
            n = len(spec.schema) if n_columns is None else n_columns
        data = [f'"{f.name}"' if i < n else f'CAST(NULL AS {duck_type(f.type)}) AS "{f.name}"'
                for i, f in enumerate(spec.schema)]
        listing = "[" + ", ".join(_sql_str(p) for p in groups[keys]) + "]"
        if keys:
            types = "{" + ", ".join(f"{_sql_str(k)}: 'VARCHAR'" for k in keys) + "}"
            opts = f"hive_partitioning = true, hive_types = {types}"
        else:
            opts = "hive_partitioning = false"
        cols = data + [f'"{k}"' if k in keys else f'CAST(NULL AS VARCHAR) AS "{k}"' for k in keys_all]
        selects.append(f"SELECT {', '.join(cols)} FROM read_parquet({listing}, {opts}, union_by_name = true)")
    return f"CREATE VIEW {spec.name} AS " + " UNION ALL ".join(selects)


_FIRST = "(l0_object_sha256, record_ordinal)"


def unlabelled_stages(manifest: dict) -> list[str]:
    """Card W-36: the stages of the release, in its order, whose `contig_label` files the manifest does not list,
    when it lists some (a release over stages ingested before and after card B-27, as `rM.2`); [] when every stage
    has them or none has (card W-18's release built before B-27)."""
    have = {f["partitions"].get("stage") for f in manifest["files"] if f["table"] == "contig_label"}
    if not have:
        return []
    return [s for s in manifest.get("stages", []) if s not in have]


def _label_fallback(manifest: dict) -> list[str]:
    """The `contig_occurrence` files the manifest lists for its `unlabelled_stages`, as paths relative to its root,
    sorted: what `label_view_sql` reads for those stages."""
    missing = set(unlabelled_stages(manifest))
    return sorted(f["path"] for f in manifest["files"]
                  if f["table"] == "contig_occurrence" and f["partitions"].get("stage") in missing)


def label_view_sql(files: list[str], n_stages: int, fallback: list[str] = ()) -> str:
    """The catalog's `contig_label` (card B-27; card W-08 made it a view over `contig_occurrence`): one row
    per contig of the release, the accession and header of its first source record by (l0_object_sha256,
    record_ordinal) over the release's stages, and its number of records (`n_occurrences`, as W-08 named it;
    also `n_records`). The columns are the registry table's, then `n_occurrences`; no `stage` column.

    The rows come from the registry table `contig_label` (one row per contig and stage, sorted by
    contig_uid), never from `contig_occurrence`, so a lookup by contig_uid prunes. With the files of one stage
    the view is a projection of them: a literal key and keys from a joined table both read only the row
    groups that hold them. With several stages it merges each contig's rows with a GROUP BY: a literal key
    still prunes, but DuckDB 2.0 pushes no join filter through an aggregate (16 of 16 row groups for one
    joined key, measured on wilkcomp02, 2026-11-10, planning/measurements/2026-11-10_label_and_membership_lookups.md),
    so there joined keys scan the label table; the exports filter the rows by key before they merge them
    (`biobox.search.export`) and prune in both cases.

    `fallback` (card W-36): the `contig_occurrence` files of the release's stages that have no label file while
    others have (`unlabelled_stages`, `_label_fallback`). Their records join the label rows, one row each with
    `n_records` 1, before the merge, so their contigs have the labels card W-18's view gives a release with no label
    file at all (their first record, their records counted); a literal key still prunes the label files, and those
    stages' files are read whole, as W-18's are. Without `fallback` the view is the one before the card."""
    cols = ("contig_uid, accession, original_header, n_records, l0_object_sha256, record_ordinal, "
            "n_records::BIGINT AS n_occurrences")
    if not files:
        # a release built before card B-27 has no contig_label files (card W-18): the same rows from
        # `contig_occurrence` (a view created before this one; empty and typed when the release has none),
        # one per contig, as the registry table would hold them. Not pruned by contig_uid: the slow path.
        return ("CREATE VIEW contig_label AS SELECT contig_uid, "
                f"arg_min(accession, {_FIRST}) AS accession, arg_min(original_header, {_FIRST}) AS original_header, "
                f"count(*)::UINTEGER AS n_records, arg_min(l0_object_sha256, {_FIRST}) AS l0_object_sha256, "
                f"arg_min(record_ordinal, {_FIRST}) AS record_ordinal, count(*)::BIGINT AS n_occurrences "
                "FROM contig_occurrence GROUP BY contig_uid")
    rows = f"read_parquet([{', '.join(_sql_str(p) for p in files)}], hive_partitioning = false)"
    if fallback:
        lab = "contig_uid, accession, original_header, n_records, l0_object_sha256, record_ordinal"
        occ = (f"SELECT contig_uid, accession, original_header, 1::UINTEGER AS n_records, l0_object_sha256, "
               f"record_ordinal FROM read_parquet([{', '.join(_sql_str(p) for p in fallback)}], "
               "hive_partitioning = false)")
        rows = f"(SELECT {lab} FROM {rows} UNION ALL {occ})"
        n_stages = 2  # several stages' rows: merged per contig below
    if n_stages <= 1:
        return f"CREATE VIEW contig_label AS SELECT {cols} FROM {rows}"
    return ("CREATE VIEW contig_label AS SELECT contig_uid, "
            f"arg_min(accession, {_FIRST}) AS accession, arg_min(original_header, {_FIRST}) AS original_header, "
            f"sum(n_records)::UINTEGER AS n_records, arg_min(l0_object_sha256, {_FIRST}) AS l0_object_sha256, "
            f"arg_min(record_ordinal, {_FIRST}) AS record_ordinal, sum(n_records)::BIGINT AS n_occurrences "
            f"FROM {rows} GROUP BY contig_uid")


def genome_member_sql(create: str = "CREATE VIEW") -> str:
    """The catalog's `genome_member` (card C-21b, DEC-27): which genomes hold a contig, one row per (contig_uid,
    genome_uid, stage) of the `genome_input` files of the release's stages, the key of that table. A contig in
    several genomes, of one stage or of several, has a row in each; a genome listed by two stages has a row per
    stage, so a count of genomes is `count(DISTINCT genome_uid)`. The membership is the union of the stages' rows,
    so it depends on the release's set of stages and not on their order, and no stage file is rewritten.

    A projection of the `genome_input` view, with no aggregate: DuckDB pushes no join filter through one
    (`label_view_sql`), and each stage file is sorted by contig_uid, so a lookup by contig, by a literal key or by
    keys from a joined table, reads in each stage file only the row groups whose contig_uid range holds a key (one
    per key, two where its rows straddle a row-group cut): the reads per key grow with the stages, not the rows
    (tests/r2/test_genome_member_scale.py, 20 stages). `open_catalog` creates it as a temporary view (`create`) for
    a catalog built before the card, whose `genome_input` view is there but which has no `genome_member`."""
    return f"{create} genome_member AS SELECT contig_uid, genome_uid, stage FROM genome_input"


GENOME_MACROS = {
    # card C-21b: genome dimension rows of this catalog's release only, as contig_dim_now() (card B-12)
    "genome_dim_now": "() AS TABLE SELECT * FROM genome_dim WHERE release = catalog_release()",
    # card C-21b: the distinct (contig, genome) pairs of a list of contigs, as tapes_of takes its contigs (card B-07):
    # `genomes_of([x])` for one, `genomes_of((SELECT list(contig_uid) FROM t))` for keys from a table. The list
    # is filtered in with `IN`, a semi-join whose keys reach the genome_input scan as a filter, so the scan reads
    # only the row groups that hold a key. A table macro called once per row of a joined table (`FROM t,
    # genomes_of(t.contig_uid)`) read every row group whatever its body (4,059 of 4,059 for 10 keys against 177
    # with the list, 20 stages; measured, wilkcomp02, 2026-11-12, DuckDB 2.0, tests/r2/test_genome_member_scale.py
    # store), hence a list and not one key
    "genomes_of": """(_cuids) AS TABLE
              SELECT DISTINCT contig_uid, genome_uid FROM genome_member
              WHERE contig_uid IN (SELECT DISTINCT unnest(_cuids)::BLOB)
              ORDER BY contig_uid, genome_uid""",
}


def genome_macro_sql(create: str = "CREATE MACRO") -> list[str]:
    """`genome_dim_now()` and `genomes_of(_cuids)` (card C-21b); `open_catalog` creates them as temporary macros
    (`create`) for a catalog built before the card."""
    return [f"{create} {name}{body}" for name, body in GENOME_MACROS.items()]


def _add_genome_objects(con: duckdb.DuckDBPyConnection) -> None:
    """Card C-21b for a catalog built before it (design note §5): create, as temporary objects on this connection,
    whichever of `genome_dim` (an empty typed view: such a release has no genome_dim file), `genome_member`,
    `genome_dim_now` and `genomes_of` the catalog does not hold. A catalog built since holds them all, and nothing
    is created."""
    db = con.execute("SELECT current_database()").fetchone()[0]
    views = {r[0] for r in con.execute("SELECT view_name FROM duckdb_views() WHERE database_name = ?", [db]).fetchall()}
    macros = {r[0] for r in con.execute("SELECT function_name FROM duckdb_functions() WHERE database_name = ? "
                                        "AND function_type = 'table_macro'", [db]).fetchall()}
    if "genome_dim" not in views:
        con.execute("CREATE TEMP VIEW" + _view_sql(TABLES["genome_dim"], []).removeprefix("CREATE VIEW"))
    if "genome_member" not in views:
        con.execute(genome_member_sql("CREATE TEMP VIEW"))
    for name, stmt in zip(GENOME_MACROS, genome_macro_sql("CREATE TEMP MACRO")):
        if name not in macros:
            con.execute(stmt)


def domain_state_view_sql(annotated: dict[str, list[str]], *, has_inferred: bool = False,
                          round_libs: tuple[str, ...] | list[str] = (),
                          release_id: str | None = None,
                          create: str = "CREATE VIEW") -> str:
    """The catalog's `domain_state` view `(protein_uid, library, domain_state)` (cards C-38b, C-38g,
    `planning/design/C-38_import_depths.md` §3.4):
      - `measured`: `protein_uid` has a measured row in `l1_domains` for `library` (`inferred_from` null, or no
        `inferred_from` column yet), or a row in the release's merged `round_domains` / `round_coverage` (`n_rows > 0`);
      - `inferred`: `protein_uid` has rows in `l1_domains` for `library`, all with `inferred_from` non-null;
      - `none`: no domain row for `library`, and `protein_uid` is in `protein_seq` of at least one stage
        the release lists as annotated for `library`, or in the release's merged `round_coverage` (`n_rows = 0`);
      - `not scanned`: none of the above.
    Empty and typed when the release lists no domain library (neither stage nor round)."""
    all_libs = sorted(set(annotated) | set(round_libs))
    if not all_libs:
        return (f'{create} domain_state AS SELECT CAST(NULL AS BLOB) AS "protein_uid", '
                'CAST(NULL AS VARCHAR) AS "library", CAST(NULL AS VARCHAR) AS "domain_state" WHERE false')
    dom_rank = "CASE WHEN inferred_from IS NULL THEN 3 ELSE 2 END" if has_inferred else "3"
    branches = [f"SELECT protein_uid, library, {dom_rank} AS rank FROM l1_domains"]
    if round_libs:
        rel_filt = f" WHERE release = {_sql_str(release_id)}" if release_id is not None else ""
        branches.append(f"SELECT protein_uid, library, 3 AS rank FROM round_domains{rel_filt}")
        branches.append(
            f"SELECT protein_uid, library, CASE WHEN n_rows > 0 THEN 3 ELSE 1 END AS rank "
            f"FROM round_coverage{rel_filt}"
        )
    for lib in all_libs:
        stages = annotated.get(lib, [])
        cov = (f"CASE WHEN p.stage IN ({', '.join(_sql_str(s) for s in stages)}) THEN 1 ELSE 0 END"
               if stages else "0")
        branches.append(f"SELECT p.protein_uid, {_sql_str(lib)} AS library, {cov} AS rank FROM protein_seq p")
    return (f"{create} domain_state AS SELECT protein_uid, library, "
            "CASE max(rank) WHEN 3 THEN 'measured' WHEN 2 THEN 'inferred' "
            "WHEN 1 THEN 'none' ELSE 'not scanned' END AS domain_state "
            f"FROM ({' UNION ALL '.join(branches)}) GROUP BY protein_uid, library")


def domains_of_macro_sql(create: str = "CREATE MACRO") -> str:
    """Table macro `domains_of(_puid)` returning stage rows (`source = 'stage'`) plus merged release round
    rows (`source = 'round'`, `stage = NULL`) for libraries not already measured by a stage (§3.3, C-38g)."""
    stage_cols = ", ".join(f'"{f.name}"' for f in TABLES["l1_domains"].schema)
    rd_names = set(TABLES["round_domains"].schema.names)
    round_cols = ", ".join(
        f'"{f.name}"' if f.name in rd_names else f'CAST(NULL AS {duck_type(f.type)}) AS "{f.name}"'
        for f in TABLES["l1_domains"].schema
    )
    return (
        f"{create} domains_of(_puid) AS TABLE "
        f"SELECT {stage_cols}, \"library\", \"stage\", 'stage' AS \"source\" FROM l1_domains WHERE protein_uid = _puid "
        "UNION ALL "
        f"SELECT {round_cols}, \"library\", CAST(NULL AS VARCHAR) AS \"stage\", 'round' AS \"source\" FROM round_domains "
        "WHERE release IS NOT NULL AND release = catalog_release() AND protein_uid = _puid "
        "AND NOT EXISTS (SELECT 1 FROM l1_domains d WHERE d.protein_uid = _puid AND d.library = round_domains.library) "
        "ORDER BY env_start, model_acc"
    )


def domain_state_macro_sql(create: str = "CREATE MACRO") -> str:
    """Scalar macro `domain_state(_puid, _lib)` stored in the catalog for plain DuckDB connections;
    `open_catalog` shadows it with `bb_domain_state_udf` (`DomainStateLookup`) so joined keys prune too."""
    return (f"{create} domain_state(_puid, _lib) AS "
            "CASE WHEN _puid IS NULL OR _lib IS NULL THEN NULL "
            "ELSE coalesce((SELECT d.domain_state FROM domain_state d "
            "WHERE d.protein_uid = _puid AND d.library = _lib), 'not scanned') END")


def _add_domain_state_view(con: duckdb.DuckDBPyConnection) -> None:
    """Card C-38b for a catalog built before it: create `domain_state` as a temporary view on this connection when
    the catalog does not hold it."""
    db = con.execute("SELECT current_database()").fetchone()[0]
    views = {r[0] for r in con.execute("SELECT view_name FROM duckdb_views() WHERE database_name = ?", [db]).fetchall()}
    if "domain_state" in views:
        return
    info = dict(con.execute("SELECT key, value FROM catalog_info").fetchall())
    stages = json.loads(info["stages"]) if "stages" in info else []
    rows = con.execute("SELECT path, \"table\" FROM catalog_files WHERE \"table\" = 'l1_domains' ORDER BY path").fetchall()
    man = {"stages": stages, "files": [{"path": p, "table": t, "partitions": classify(p)[1]} for p, t in rows]}
    dom_cols = {r[0] for r in con.execute("DESCRIBE l1_domains").fetchall()}
    con.execute(domain_state_view_sql(annotated_stages_by_library(man), has_inferred="inferred_from" in dom_cols,
                                      create="CREATE TEMP VIEW"))


# DuckDB 2.0 turns the keys of a hash join's build side into a filter on the probe side's scan. Up to
# `dynamic_or_filter_threshold` keys (default 50) the filter is the list of keys, and a scan of a table sorted
# by the key reads only the row groups whose min/max statistics hold one of them; above it only the keys' min
# and max are pushed, and random keys then read every row group between them (59 of 1,024 row groups for 60
# random keys with the threshold raised, 1,015 at the default; 631 and 1,022 for 1,000 keys; measured on
# wilkcomp02, 2026-11-10, planning/measurements/2026-11-10_label_and_membership_lookups.md). Card B-27 raises it
# to the row groups a connection's largest table has: below that many keys the list prunes to the row groups
# that hold a key (at most two per key, AGENTS §4.4); above it the table has fewer row groups than there are
# keys, so a scan reads less than one row group per key, and the cheaper min/max filter is used. The list
# costs time on every row the scan reads (0.52 s against 0.16 s for 10,000 keys over 2^20 rows, measured
# as above), so it is capped at JOIN_KEY_FILTER_MAX keys. The cap holds the lookup tables at GTDB scale
# (derived: `member_cluster` 190 M rows / 122,880 = 1,547 row groups; `contig_label` 111.5 M contigs =
# 908); a table with more row groups (the postings) gets the list for up to that many keys and the min/max
# filter above it.
JOIN_KEY_FILTER_MIN = 50  # DuckDB's own default
JOIN_KEY_FILTER_MAX = 4096


def set_join_key_filter(con: duckdb.DuckDBPyConnection, row_groups: int) -> int:
    """Set the connection's `dynamic_or_filter_threshold` to `row_groups`, the row groups of the largest table
    its queries read (see above), at least DuckDB's default and at most JOIN_KEY_FILTER_MAX. Returns it."""
    n = max(JOIN_KEY_FILTER_MIN, min(JOIN_KEY_FILTER_MAX, int(row_groups)))
    con.execute(f"SET dynamic_or_filter_threshold = {n}")
    return n


def row_groups_of(files) -> int:
    """The row groups of Parquet `files`, from their footers."""
    return sum(pq.read_metadata(p).num_row_groups for p in files)


COMPLEMENT =("ACGTRYKMBVDHNacgtrykmbvdhn", "TGCAYRMKVBHDNtgcayrmkvbhdn")


def pair_macro_sql() -> list[str]:
    """Neighbour macros over `token_postings` (card B-11; planning/tasks/TASKS.md §2; AGENTS §3.5).

    Pairs are never stored: Q1 and Q4 self-join the postings of this catalog's release and tape
    version (`catalog_tape_version()`) on `contig_uid`. Each side of a lookup by token reads one
    `token_bucket` and the row groups whose `token_id` range holds the token, also when the token comes
    from `token_of` or a joined table (card B-31: `token_rows` joins the token in). Q3 (`partners_of`)
    takes its anchors from the postings and the tokens near them (at the family level every domain's family,
    card B-39; see partners_of_sql) from `tape_tokens` of the anchors'
    contigs (`bb_partner_counts`), so its partner side reads row groups in proportion to the anchors'
    contigs, not to the release: exactly the `tape_tokens` row groups whose footer `contig_uid` range holds
    an anchor contig, at most min(C, R) for C anchor contigs and R row groups (10 anchor contigs: at most 10).
    That is the bound when the anchors are few. When they are many it is every row group: contig uids are
    random, so C contigs leave about R * exp(-C / R) of the R row groups untouched (*derived*, uniform keys),
    fewer than one once C > R ln R. The 10 Gbp rebuild read 26 of 26 for 345 anchors on 243 contigs
    (`rN.1b`) and 19 of 19 for an NR50 cluster of 2,139 slots (`rN.1a`) (*measured*, wilkcomp02,
    2026-11-10, `scripts/stress/build_stage_pod/r10_queries.py`); only a `tape_tokens` sorted otherwise
    could do better (card B-35). Each of those row groups is read once per query (card B-38). The geometry helpers
    reproduce `pairs_of_contig` (tests/oracles/pairs_oracle.py) and `biobox.l3.geometry`:

        pair_offset    signed shortest offset from slot _i to slot _j (j - i on a linear contig); on a
                       circle a partner exactly half way round takes the way with the smaller bp gap,
                       forward on a tie
        pair_crosses   the path of offset _d crosses the origin (circular only)
        pair_delta_bp  gap between the two slots ordered left to right, or minus their overlap, the right
                       slot unwrapped by one contig length when the path crosses the origin
        pair_junction  1 co-directional, 4 nested antisense, 2 divergent, 3 convergent
        pair_flags     1: the anchor's +-10-slot window is cut by a linear contig end (K_MAX, not the
                       query's k); 2: the path crosses the origin

    Slot arguments come as (ordinal, start, end[, strand]) of the anchor, then of the partner.
    """
    k_max, cens, cross = PAIR_K_MAX, PAIR_FLAG_CENSORED, PAIR_FLAG_CROSSES_ORIGIN
    left = "CASE WHEN _d > 0 THEN {a} ELSE {b} END"  # the slot to the left along the contig
    right = "(CASE WHEN _d > 0 THEN {b} ELSE {a} END + pair_shift(_d, _i, _j, _circ, _len))"
    ls, le, lstr = left.format(a="_as", b="_bs"), left.format(a="_ae", b="_be"), left.format(a="_astr", b="_bstr")
    rs, re_ = right.format(a="_as", b="_bs"), right.format(a="_ae", b="_be")
    fwd = "ring_fwd(_i, _j, _n)"
    delta = "pair_delta_bp({d}, _i, _as, _ae, _j, _bs, _be, _circ, _len)"
    return [
        "CREATE MACRO catalog_tape_version() AS (SELECT value FROM catalog_info WHERE key = 'tape_version')",
        # a token's bucket at every width a release may use (biobox.layout, biobox.l3.postings): 'all', or the
        # token's low byte as hex cut to the bucket's width. _tok appears once, so a key given as a subquery
        # (token_of) is evaluated once here
        "CREATE MACRO token_bucket_ok(_bucket, _tok) AS "
        "(_bucket = 'all' OR _bucket = left(printf('%02x', (_tok % 256)::INTEGER), length(_bucket)))",
        # every posting of a token in this catalog's release and tape version, and its slots (one row per
        # slot whatever the number of segments the token has there). The token is joined in (card B-31): a
        # literal, a scalar subquery (token_of) or a column of an outer query is one build-side row whose
        # value DuckDB pushes into the postings scan as a join filter, so the scan reads the row groups whose
        # token_id range holds it. `token_id = _tok` with a subquery read every row group (20 of 20 at 1,000x,
        # 2026-11-10 phase B exit); with a literal the bucket filter also prunes files, as before
        token_rows_sql(),
        """CREATE MACRO token_slots(_tok) AS TABLE
              SELECT DISTINCT contig_uid, ordinal, feature_uid, start, "end", strand, n_slots, is_circular, contig_len
              FROM token_rows(_tok)""",
        "CREATE MACRO slot_dist(_i, _j, _n, _circ) AS CASE WHEN _circ "
        "THEN least(abs(_i::BIGINT - _j::BIGINT), _n::BIGINT - abs(_i::BIGINT - _j::BIGINT)) "
        "ELSE abs(_i::BIGINT - _j::BIGINT) END",
        "CREATE MACRO ring_fwd(_i, _j, _n) AS ((_j::BIGINT - _i::BIGINT) % _n::BIGINT + _n::BIGINT) % _n::BIGINT",
        "CREATE MACRO pair_crosses(_d, _i, _j, _circ) AS (_circ AND ((_d > 0 AND _j < _i) OR (_d < 0 AND _i < _j)))",
        "CREATE MACRO pair_shift(_d, _i, _j, _circ, _len) AS "
        "CASE WHEN pair_crosses(_d, _i, _j, _circ) THEN _len::BIGINT ELSE 0 END",
        f"CREATE MACRO pair_delta_bp(_d, _i, _as, _ae, _j, _bs, _be, _circ, _len) AS "
        f"(greatest({ls}, {rs}) - least({le}, {re_}))::BIGINT",
        f"""CREATE MACRO pair_junction(_d, _i, _as, _ae, _astr, _j, _bs, _be, _bstr, _circ, _len) AS CASE
              WHEN _astr = _bstr THEN 1
              WHEN ({ls} <= {rs} AND {re_} <= {le}) OR ({rs} <= {ls} AND {le} <= {re_}) THEN 4
              WHEN {lstr} = -1 THEN 2 ELSE 3 END""",
        f"""CREATE MACRO pair_offset(_i, _as, _ae, _j, _bs, _be, _n, _circ, _len) AS CASE
              WHEN NOT _circ THEN _j::BIGINT - _i::BIGINT
              WHEN 2 * {fwd} < _n THEN {fwd}
              WHEN 2 * {fwd} > _n THEN {fwd} - _n
              WHEN {delta.format(d=fwd + " - _n")} < {delta.format(d=fwd)} THEN {fwd} - _n
              ELSE {fwd} END""",
        f"""CREATE MACRO pair_flags(_d, _i, _j, _n, _circ) AS
              (CASE WHEN NOT _circ AND (_i::BIGINT < {k_max} OR _n::BIGINT - 1 - _i::BIGINT < {k_max}) THEN {cens} ELSE 0 END)
              + (CASE WHEN pair_crosses(_d, _i, _j, _circ) THEN {cross} ELSE 0 END)""",
        *q1_macro_sql(),  # Q1: q1_count and q1_genomes (card C-21c)
        # Q4: every (A slot, B slot) within k, with the geometry of pairs_of_contig
        """CREATE MACRO pairs_of(_a, _b, _k) AS TABLE
              SELECT contig_uid, anchor_feature_uid, partner_feature_uid, anchor_ordinal, partner_ordinal,
                     orf_offset::SMALLINT AS orf_offset,
                     pair_junction(orf_offset, anchor_ordinal, a_s, a_e, a_str, partner_ordinal, b_s, b_e, b_str,
                                   c_circ, c_len)::UTINYINT AS junction_topology,
                     pair_delta_bp(orf_offset, anchor_ordinal, a_s, a_e, partner_ordinal, b_s, b_e, c_circ,
                                   c_len)::INTEGER AS delta_bp,
                     pair_flags(orf_offset, anchor_ordinal, partner_ordinal, c_n, c_circ)::UTINYINT AS flags
              FROM (SELECT a.contig_uid, a.feature_uid AS anchor_feature_uid, b.feature_uid AS partner_feature_uid,
                           a.ordinal AS anchor_ordinal, b.ordinal AS partner_ordinal,
                           a.start AS a_s, a."end" AS a_e, a.strand AS a_str,
                           b.start AS b_s, b."end" AS b_e, b.strand AS b_str,
                           a.n_slots AS c_n, a.is_circular AS c_circ, a.contig_len AS c_len,
                           pair_offset(a.ordinal, a.start, a."end", b.ordinal, b.start, b."end", a.n_slots,
                                       a.is_circular, a.contig_len) AS orf_offset
                    FROM token_slots(_a) a JOIN token_slots(_b) b ON b.contig_uid = a.contig_uid
                    WHERE slot_dist(a.ordinal, b.ordinal, a.n_slots, a.is_circular) BETWEEN 1 AND _k)
              ORDER BY contig_uid, anchor_ordinal, partner_ordinal""",
        # both tokens on one slot with different segments (domain postings, seg_idx > 0)
        """CREATE MACRO fusions_of(_a, _b) AS TABLE
              SELECT a.contig_uid, a.feature_uid, a.ordinal, a.seg_idx AS anchor_seg_idx, b.seg_idx AS partner_seg_idx
              FROM token_rows(_a) a JOIN token_rows(_b) b
                ON b.contig_uid = a.contig_uid AND b.ordinal = a.ordinal AND b.seg_idx <> a.seg_idx
              ORDER BY a.contig_uid, a.ordinal, anchor_seg_idx, partner_seg_idx""",
        partners_of_sql(),
    ]


def q1_macro_sql(create: str = "CREATE MACRO") -> list[str]:
    """Q1 over the postings of this catalog's release; `open_catalog` creates both again as temporary macros
    (`create`), so a catalog built before card C-21c has `q1_genomes` and the tier filter below.

    `q1_count(_a, _b, _k, _tier)`: the loci (anchor slots) of A with B on another slot within k, a count by locus.
    `_tier` NULL counts every locus; else a locus counts when its contig is of that tier: its `contig_dim` row has
    the tier, or one of the genomes that hold it has (`genome_member` and `genome_dim`; card C-21c, DEC-27). Both are
    semi-joins (`IN`), so a contig in several genomes counts each of its loci once, and in every tier one of its
    genomes has. A contig without a dimension or membership row matches no tier.

    `q1_genomes(_a, _b, _k)` (card C-21c): the genomes that hold a contig with such a locus, each once, a count by
    genome: distinct `genome_uid` of `genome_member` over the loci's contigs. Those contigs reach the `genome_input`
    scan as a semi-join, so it reads the row groups that hold them (one per contig and stage file, two where its rows
    straddle a cut; AGENTS §4.4, tests/r2/test_c21c_genome_counts.py), not the release's membership."""
    loci = """FROM token_slots(_a) a JOIN token_slots(_b) b ON b.contig_uid = a.contig_uid
              WHERE slot_dist(a.ordinal, b.ordinal, a.n_slots, a.is_circular) BETWEEN 1 AND _k"""
    return [
        f"""{create} q1_count(_a, _b, _k, _tier) AS (
              SELECT count(DISTINCT (a.contig_uid, a.ordinal))
              {loci}
                AND (_tier IS NULL
                     OR a.contig_uid IN (SELECT contig_uid FROM contig_dim_now() WHERE tier = _tier)
                     OR a.contig_uid IN (SELECT contig_uid FROM genome_member WHERE genome_uid IN
                                           (SELECT genome_uid FROM genome_dim_now() WHERE tier = _tier))))""",
        f"""{create} q1_genomes(_a, _b, _k) AS (
              SELECT count(DISTINCT genome_uid) FROM genome_member
              WHERE contig_uid IN (SELECT a.contig_uid {loci}))""",
    ]


def token_rows_sql(create: str = "CREATE MACRO", check: str | None = None) -> str:
    """`token_rows(_tok)`: every posting of a token in this catalog's release and tape version (see
    pair_macro_sql). `check`, a function of one UBIGINT that returns it, is applied to the token on the join's
    one-row build side (`open_catalog` passes `bb_family_check_udf`, card W-24)."""
    tok = "(_tok)::UBIGINT" if check is None else f"{check}((_tok)::UBIGINT)"
    return f"""{create} token_rows(_tok) AS TABLE
              SELECT p.* FROM (SELECT {tok} AS _t) _k
              JOIN token_postings p ON p.token_id = _k._t
              WHERE p.release = catalog_release() AND p.tape_version = catalog_tape_version()
                AND token_bucket_ok(p.token_bucket, _tok)"""


def partners_of_sql(create: str = "CREATE MACRO") -> str:
    """Q3 `partners_of(_a, _k)` (counts; z_score ranking arrives with pair_stats): every token at every level
    within k slots of the loci of A. `open_catalog` creates it again as a temporary macro (`create`), so a
    catalog built before card B-38, whose stored macro calls card B-31's `bb_slot_tokens` per contig, runs
    this one.

    What a partner is (card B-39). The loci of A are its anchor slots, the distinct (contig, slot) of A's
    postings: at the family level every slot with an included domain of A, canonical or not (card B-21). The
    partner slots of a locus are the slots within k of it on its contig. A partner is a token on a partner slot:
    at the NR50 and NR90 levels the slot's one cluster token; at the family level every distinct family with an
    included domain on the slot (the families of its postings, `tape_tokens.domain_family_tokens`), so both
    families of a two-domain neighbour are partners, and a model hitting the slot's protein twice counts once.
    `n_loci` counts the loci with the partner on one of their partner slots, `n_pairs` the (locus, partner slot)
    pairs that hold it. A release whose `tape_tokens` predate card B-39 has no domain families: its family
    partners are each slot's canonical family (`family_tokens`) only, and the lookup says so once on stderr.

    Anchors come from the postings of A (by token_id); the partner slots are the slots within k of each
    anchor on its contig (slot_dist 1..k, each slot once per anchor), and their tokens come from `tape_tokens`
    of the anchors' contigs through a point lookup by contig_uid (card B-31) that reads only the row groups
    holding those contigs: at most one per anchor contig, and every row group once the anchor contigs
    outnumber the row groups by about ln(row groups) (see pair_macro_sql; card B-35). Every partner slot of
    the query goes to `bb_partner_counts` in one call, as one list of (contig, anchor slot, partner slot)
    structs (`_all`), so each of those row groups is read once (card B-38), and the function counts per token
    the loci (distinct (contig, anchor slot)) and the pairs (partner slots that hold it). Postings are sorted
    by token_id, so the earlier near side (postings filtered by contig_uid) read the whole token level of the
    release; for the same reason the family postings of the partner slots cannot be looked up by slot (one
    literal slot read 9 of 9 family-level row groups on the 100x store, *measured*, wilkcomp02, 2026-11-11,
    tests/r2/test_scale_layout.py::test_b39_family_postings_of_neighbour_slots_cannot_prune), hence the domain
    families in `tape_tokens` (card B-39). A hub is still refused here (its anchors are many).

    No switch to a plain SQL join (card B-38): neither join prunes, and the lookup wins or ties at every anchor
    count measured on `rN.1` (10 Gbp, 93 `tape_tokens` row groups, k = 3; seconds, median of 3 runs on a fresh
    connection, 4 threads; *measured*, wilkcomp02, 2026-11-10, card B-38 probe `b38_rn1.py`, units b38-base and
    b38-new; tape join = the anchor windows joined to `tape_tokens`, the same answer from the same table, 93 of
    93 row groups every time; postings self-join = the ladder's form, 197 of 197 `token_postings` row groups):

        anchors (contigs)   before B-38            after          tape join   postings self-join
        10 (8)              0.33 (8 reads)         0.14 (8)       0.47        0.39
        100 (29)            0.84 (27)              0.23 (27)      0.49        0.44
        300 (291)           4.61 (191 of 92)       0.47 (92)      0.45        0.40
        989 (645)           7.57 (316 of 93)       0.47 (93)      0.44        0.44
        2,950 (2,331)       13.24 (588 of 93)      0.54 (93)      0.76        2.38
        3,509 (2,399)       12.35 (543 of 93)      0.52 (93)      0.78        2.40

    Every answer equal (sha256 of the rows). The tape join was 3 and 6% faster at 291 and 645 anchor contigs,
    where both read every row group: a tie within the timing tolerance of the B-38 test (1.25x), and no count
    above which a join stays faster."""
    return f"""{create} partners_of(_a, _k) AS TABLE
              WITH _anchor AS (
                     SELECT * FROM token_slots(_a)
                     WHERE (SELECT CASE WHEN count(*) > {PARTNERS_MAX_ROWS} THEN error('partners_of: token has more '
                                   || 'than {PARTNERS_MAX_ROWS} loci; use pair_stats (hub routing)') ELSE true END
                            FROM token_rows(_a))),
                   _off AS (
                     SELECT contig_uid, ordinal::BIGINT AS _i, n_slots::BIGINT AS _n, is_circular AS _c,
                            unnest(range(-least(_k::BIGINT, n_slots::BIGINT), least(_k::BIGINT, n_slots::BIGINT) + 1)) AS _d
                     FROM _anchor),
                   _win AS (
                     SELECT DISTINCT contig_uid, _i, _n,
                            CASE WHEN _c THEN ((_i + _d) % _n + _n) % _n ELSE _i + _d END AS _j
                     FROM _off WHERE _d <> 0),
                   _all AS (
                     SELECT list({{'c': contig_uid, 'i': _i, 'j': _j}}) AS _w
                     FROM _win WHERE _j >= 0 AND _j < _n AND _j <> _i),
                   _n AS (SELECT unnest(bb_partner_counts(_w)) AS _r FROM _all)
              SELECT _r.t AS partner_token, _r.l AS n_loci, _r.p AS n_pairs
              FROM _n ORDER BY n_loci DESC, partner_token"""


def macro_sql() -> list[str]:
    """Sequence macros (data_layer_and_tests.md §2A.3). 0-based half-open; strand +1/-1.

    Parameter names start with an underscore so they never collide with column names. The
    sequence macros only call `bb_seq`, `bb_seq_circular` and `bb_seq_raw` (registered by
    `open_catalog`), which check bounds and strand, resolve keys and read the shards; the lookup
    macros `default_digest`, `digest_len` and `contig_len_of` are for users. As stored here they scan
    the index views (for a plain `duckdb` connection); `open_catalog` replaces them on its connection
    with point lookups (`_register_lookup_udf`, card B-31). The sequence macros do not call them.

    The first macros are the stand-ins of `PY_FUNCTIONS` (card B-34): on a plain connection each raises
    an error that names `biobox.catalog.open_catalog`. The error is cast to the function's return type:
    an untyped `error()` passed to another function is folded to NULL by DuckDB's binder (2.0.0), and the
    caller would get NULL instead of the error.
    """
    stand_ins = [
        f"CREATE MACRO {name}({params}) AS CAST(error('{users}: open this catalog with "
        f"biobox.catalog.open_catalog(path); {name} is a Python function of biobox that a plain duckdb "
        f"connection does not have') AS {rtype})"
        for name, (params, rtype, users) in PY_FUNCTIONS.items()]
    return stand_ins + [
        f"CREATE MACRO revcomp(_x) AS reverse(translate(_x, '{COMPLEMENT[0]}', '{COMPLEMENT[1]}'))",
        "CREATE MACRO default_digest(_cuid) AS "
        "(SELECT raw_digest FROM contig_index WHERE contig_uid = _cuid AND is_default_variant)",
        "CREATE MACRO digest_len(_rd) AS (SELECT contig_len FROM seq_locator WHERE raw_digest = _rd)",
        "CREATE MACRO contig_len_of(_cuid) AS "
        "(SELECT contig_len FROM contig_index WHERE contig_uid = _cuid AND is_default_variant)",
        # sequence: thin wrappers over the Python functions (card B-14; see _register_seq_udf).
        # forward bytes of one stored variant, by exact raw_digest
        "CREATE MACRO seq_raw(_rd, _s, _e) AS bb_seq_raw(_rd, _s, _e)",
        # the default variant of a contig, forward strand
        "CREATE MACRO seq_slice(_cuid, _s, _e) AS bb_seq(_cuid, _s, _e, 1)",
        "CREATE MACRO seq_get(_cuid, _s, _e, _strand) AS bb_seq(_cuid, _s, _e, _strand)",
        # circular contigs: an origin-wrapping slice has contig_len < _e <= _s + contig_len (C-05, DEC-13)
        "CREATE MACRO seq_get_circular(_cuid, _s, _e, _strand) AS bb_seq_circular(_cuid, _s, _e, _strand)",
        "CREATE MACRO protein_of(_puid) AS (SELECT any_value(seq) FROM protein_seq "
        # the key's bucket at every width a stage may use (biobox.layout); prunes files
        "WHERE protein_prefix IN ('all', left(lower(hex((_puid)[1:1])), 1), lower(hex((_puid)[1:1]))) "
        "AND protein_uid = _puid)",
        "CREATE MACRO slots_of(_puid) AS TABLE SELECT * FROM protein_occurrence WHERE protein_uid = _puid",
        domain_state_macro_sql(),
        # --- L3 (Q1-Q4); release-scoped tables are read for this catalog's release only ---
        "CREATE MACRO catalog_release() AS (SELECT value FROM catalog_info WHERE key = 'release_id')",
        domains_of_macro_sql(),
        "CREATE MACRO token_of(_level, _key) AS "
        "(SELECT token_id FROM token_dict WHERE release = catalog_release() AND level = _level AND key = _key)",
        # dimension rows of this catalog's release only (card B-12)
        "CREATE MACRO contig_dim_now() AS TABLE SELECT * FROM contig_dim WHERE release = catalog_release()",
        *genome_macro_sql(),  # genome_dim_now() and genomes_of(_cuid) (card C-21b)
        *pair_macro_sql(),
        # Q2: tapes of a list of contigs (every tape version) with this release's tokens. Each side is
        # filtered by `IN` over the unnested list before the join, which prunes row groups by contig_uid
        # in both tables, also when the list comes from a joined table (AGENTS §4.4, card B-07). In DuckDB
        # 2.0.0 `list_contains` prunes only a literal list, and the same `IN` written after the join
        # scanned every tapes row group on the micro fixture
        """CREATE MACRO tapes_of(_cuids) AS TABLE
              WITH _q AS (SELECT DISTINCT unnest(_cuids) AS _cu)
              SELECT t.*, k.family_tokens, k.nr50_tokens, k.nr90_tokens
              FROM (SELECT * FROM contig_tapes WHERE contig_uid IN (SELECT _cu FROM _q)) t
              LEFT JOIN (SELECT * FROM tape_tokens
                         WHERE release = catalog_release() AND contig_uid IN (SELECT _cu FROM _q)) k
                ON k.contig_uid = t.contig_uid AND k.tape_version = t.tape_version
              ORDER BY t.contig_uid, t.tape_version""",
    ]


def served_tape_version(manifest: dict) -> str:
    """The one tape version of the release's `token_postings` in the manifest; "" when it has none.

    Raises ValueError when the release holds postings of several tape versions: the caller must name one.
    """
    rel = manifest["release_id"]
    tvs = sorted({f["partitions"]["tape_version"] for f in manifest["files"]
                  if f["table"] == "token_postings" and f["partitions"].get("release") == rel})
    if len(tvs) > 1:
        raise ValueError(f"token_postings of release {rel} hold {len(tvs)} tape versions {tvs}; "
                         "pass tape_version to generate_catalog")
    return tvs[0] if tvs else ""


def catalog_path(root: Path, release: str) -> Path:
    """Where a release's catalog is published: `catalog/release=<R>.duckdb` under the data root."""
    return Path(root) / f"catalog/release={release}.duckdb"


def built_by(root: Path, release_id: str, stages) -> str:
    """JSON text naming the code that built a release (card C-23): `{"code": [{code_id, code_version, code_commit,
    steps}, ...] sorted by code_id and commit, "unknown_steps": N}`. It reads the published run records under
    `runs/stage=<S>/` for each of the release's stages and `runs/stage=<release>/` for its own steps (not the
    `.publishing.json` intent files). A record from before card C-23 has no `code_id` and counts in `unknown_steps`;
    a release with no record at all gives no code and zero unknown steps. Run records are a build's own, outside
    the manifest (`EXCLUDED_TREES`), so this never touches the manifest's bytes."""
    found: dict[tuple, int] = {}
    unknown = 0
    for stage in [*stages, release_id]:
        d = Path(root) / "runs" / f"stage={stage}"
        if not d.is_dir():
            continue
        for p in sorted(d.glob("*.json")):
            if p.name.endswith(".publishing.json"):
                continue
            try:
                rec = json.loads(p.read_text())
            except (OSError, ValueError):
                unknown += 1
                continue
            if not isinstance(rec, dict) or not rec.get("code_id"):
                unknown += 1
                continue
            key = (rec["code_id"], rec.get("code_version"), rec.get("code_commit"))
            found[key] = found.get(key, 0) + 1
    code = [{"code_id": k[0], "code_version": k[1], "code_commit": k[2], "steps": n}
            for k, n in sorted(found.items(), key=lambda kv: (kv[0][0], kv[0][1] or "", kv[0][2] or ""))]
    return json.dumps({"code": code, "unknown_steps": unknown}, sort_keys=True)


def describe_built_by(text: str) -> str:
    """One line for `built_by`'s JSON (`release verify`, card W-23's `releases`)."""
    b = json.loads(text)
    if not b["code"]:
        return "built by: unknown: built before card C-23"
    parts = [f"{c['code_id'][:12]} (version {c['code_version'] or 'unknown'}, commit "
             f"{(c['code_commit'] or 'unknown')[:12]}, {c['steps']} steps)" for c in b["code"]]
    extra = f"; {b['unknown_steps']} steps unknown: built before card C-23" if b["unknown_steps"] else ""
    return "built by: " + ", ".join(parts) + extra


def generate_catalog(manifest: dict, out_path: Path | None = None, root: Path | None = None,
                     tape_version: str | None = None, out: Path | None = None) -> Path:
    """Write the catalog under a temporary name and rename it into place (atomic on one filesystem).

    `tape_version`: the tape version the pair macros serve (`catalog_tape_version()`); by default the
    single one of the release's `token_postings` (`served_tape_version`).

    The catalog holds absolute paths: `catalog_info.root` and every file in its views are under `root`
    (default: the manifest's `root`), the data root its readers open. Where the file goes is separate
    (card C-08): `out_path` when given; else the `catalog` artifact, `catalog/release=<R>.duckdb` under
    `out` (default `root`; under run-step `$BIOBOX_STAGING`, so a catalog built in staging still names
    the final root), written once: FileExistsError, before any work, when the root or `out` holds it.
    """
    root = Path(root or manifest["root"]).resolve()
    if out_path is None:
        rel = catalog_path("", manifest["release_id"]).as_posix()
        out_path = _refuse_record(root, root if out is None else out, rel, f"the catalog of release {manifest['release_id']}")
    if tape_version is None:
        tape_version = served_tape_version(manifest)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_name(f".{out_path.name}.tmp-{os.getpid()}")
    for p in (tmp, Path(str(tmp) + ".wal")):
        if p.exists():
            p.unlink()
    by_table: dict[str, list[tuple[str, str, tuple[str, ...]]]] = {name: [] for name in TABLES}
    for f in manifest["files"]:
        by_table[f["table"]].append((f["path"], str(resolve_stage_file(root, f["path"])), tuple(f["partitions"])))
    con = duckdb.connect(str(tmp))
    try:
        widest: dict[str, dict[tuple[str, ...], int]] = {}
        for f in manifest["files"]:
            t = f["table"]
            ks = tuple(f["partitions"])
            by_ks = widest.setdefault(t, {})
            by_ks[ks] = max(by_ks.get(ks, 0), f.get("n_columns", len(TABLES[t].schema)))
        for name in sorted(TABLES):
            if name != "contig_label":  # the release's labels, merged over its stages (label_view_sql)
                ordered_files = [(disk_p, ks) for _, disk_p, ks in sorted(by_table[name])]
                con.execute(_view_sql(TABLES[name], ordered_files, widest.get(name)))
        label_stages = {f["partitions"].get("stage") for f in manifest["files"] if f["table"] == "contig_label"}
        fallback = [str(resolve_stage_file(root, p)) for p in _label_fallback(manifest)]  # card W-36: stages without label files
        con.execute(label_view_sql([disk_p for _, disk_p, _ in sorted(by_table["contig_label"])], len(label_stages), fallback))
        con.execute(genome_member_sql())  # the release's membership over its stages' genome_input (card C-21b)
        rel_id = manifest["release_id"]
        rel_round_libs = sorted({
            f["partitions"]["library"]
            for f in manifest["files"]
            if f["table"] in ("round_domains", "round_coverage") and f["partitions"].get("release") == rel_id
        })
        any_round_libs = sorted({
            f["partitions"]["library"]
            for f in manifest["files"]
            if f["table"] in ("round_domains", "round_coverage") and "library" in f["partitions"]
        })
        con.execute(domain_state_view_sql(
            annotated_stages_by_library(manifest),
            has_inferred="inferred_from" in TABLES["l1_domains"].schema.names,
            round_libs=any_round_libs,
            release_id=rel_id if rel_round_libs else None,
        ))
        con.execute("CREATE TABLE catalog_info (key VARCHAR, value VARCHAR)")
        con.executemany("INSERT INTO catalog_info VALUES (?, ?)", [
            ("release_id", manifest["release_id"]),
            ("manifest_hash", manifest_hash(manifest)),
            ("root", str(root)),
            ("duckdb_version", duckdb.__version__),
            ("tape_version", tape_version),
            ("stages", json.dumps(manifest.get("stages", []))),  # the release's stages, in order (card B-28)
            # the code that built the release's steps (card C-23): information only, never in the manifest
            ("built_by", built_by(root, manifest["release_id"], manifest.get("stages", []))),
        ])
        con.execute("CREATE TABLE catalog_files AS SELECT * FROM (VALUES (NULL::VARCHAR, NULL::VARCHAR, NULL::VARCHAR, NULL::BIGINT, NULL::BIGINT)) "
                    "t(path, \"table\", sha256, \"rows\", row_groups) WHERE false")
        rows = [(f["path"], f["table"], f["sha256"], f["rows"], f["row_groups"]) for f in manifest["files"]]
        if rows:  # a release with no Parquet file of its own (card B-33): executemany refuses an empty list
            con.executemany("INSERT INTO catalog_files VALUES (?, ?, ?, ?, ?)", rows)
        con.execute("CREATE TABLE catalog_artifacts (path VARCHAR, artifact VARCHAR, sha256 VARCHAR, bytes BIGINT)")
        arts = manifest.get("artifacts", [])
        if arts:
            con.executemany("INSERT INTO catalog_artifacts VALUES (?, ?, ?, ?)",
                            [(a["path"], a["artifact"], a["sha256"], a["bytes"]) for a in arts])
        # DuckDB binds a macro's functions when it is created: the stand-in macros of PY_FUNCTIONS come
        # first in macro_sql and are stored (card B-34; open_catalog shadows them with the real readers);
        # macros come last because they read catalog_info
        for stmt in macro_sql():
            con.execute(stmt)
        con.execute("CHECKPOINT")
    finally:
        con.close()
    os.replace(tmp, out_path)
    return out_path


_READERS: dict[int, object] = {}
# id(connection) -> its point lookups outside DuckDB's scans, as (function name, _Lazy): the tape tokens of
# bb_partner_counts (cards B-31, B-38) and the token keys of token_of (card B-34); `profile_query` reports their reads
_LOOKUPS: dict[int, list] = {}


def _shadow(con: duckdb.DuckDBPyConnection, name: str) -> None:
    """Shadow the stored stand-in macro `name` of PY_FUNCTIONS, on this connection only, with a temporary
    macro of the same name over the registered Python function `<name>_udf` (card B-34). Temporary objects
    come first in DuckDB's search path, also inside the stored macros that call `name`."""
    params = PY_FUNCTIONS[name][0]
    con.execute(f"CREATE OR REPLACE TEMP MACRO {name}({params}) AS {name}_udf({params})")


def _read_in_file_order(store, n_rows: int, jobs: list) -> list:
    """Read one vector's slices and return them as strings in row order (None for NULL rows).

    `jobs` holds (row, strand, pieces), pieces being (shard, raw_digest, start, end) already
    bounds-checked; an origin-wrapping slice is two pieces. The pieces are read sorted by
    (shard, raw_digest, start, end), which is (shard, file offset) order because a shard's records
    are sorted by raw_digest (the bisected `.fai` requires it): a batch of fetches decompresses
    each BGZF block once and front to back, whatever order the rows came in. The results are then
    put back in the rows' original order.
    """
    from biobox.l0seq.store import revcomp

    order = sorted(((p, row, k) for row, _, pieces in jobs for k, p in enumerate(pieces)), key=lambda x: x[0])
    got = {}
    for (shard, rd, a, b), row, k in order:
        got[(row, k)] = store.read(shard, rd, a, b) if a < b else b""
    out: list = [None] * n_rows
    for row, strand, pieces in jobs:
        x = b"".join(got[(row, k)] for k in range(len(pieces)))
        out[row] = (x if strand == 1 else revcomp(x)).decode("ascii")
    return out


def _register_seq_udf(con: duckdb.DuckDBPyConnection, store) -> None:
    """Register `bb_seq`, `bb_seq_circular` and `bb_seq_raw` over `store` (card B-14).

    Each is vectorized (Arrow in, Arrow out) and resolves keys with SeqStore point lookups
    (`default_digest`, `locate`: one row group per index per key, cached), never with SQL on the
    index views. A NULL in any argument gives NULL. With `store` None (a release without
    `seq_locator` files) they raise. Registered as `<name>_udf` and shadowing the stored stand-ins
    (`_shadow`, card B-34).
    """

    def need() -> None:
        if store is None:
            raise RuntimeError("bb_seq: this catalog's release lists no seq_locator files, so it has no sequence to read")

    def contig_jobs(who: str, circular: bool, cuids: pa.Array, starts: pa.Array, ends: pa.Array,
                    strands: pa.Array) -> pa.Array:
        need()
        rows = list(zip(cuids.to_pylist(), starts.to_pylist(), ends.to_pylist(), strands.to_pylist()))
        resolved: dict[bytes, tuple[bytes, str, int]] = {}  # contig_uid -> (raw_digest, shard, contig_len)
        jobs = []
        for i, (cu, s, e, t) in enumerate(rows):
            if cu is None or s is None or e is None or t is None:
                continue
            if t not in (1, -1):
                raise ValueError(f"{who}: strand must be 1 or -1 (got {t})")
            if cu not in resolved:
                try:
                    rd = store.default_digest(cu)
                except KeyError:
                    raise ValueError(f"{who}: unknown contig_uid {cu.hex()} (in none of the stages "
                                     f"{store.stages} this catalog's sequence store reads)") from None
                resolved[cu] = (rd, *store.locate(rd))
            rd, shard, n = resolved[cu]
            if circular and e > n:
                if not 0 <= s < n < e <= s + n:
                    raise ValueError(f"{who}: invalid wrapping slice {s}:{e} (contig_len {n})")
                pieces = [(shard, rd, s, n), (shard, rd, 0, e - n)]
            elif not 0 <= s <= e <= n:
                raise ValueError(f"{who}: slice outside 0:contig_len ({s}:{e}, contig_len {n})")
            else:
                pieces = [(shard, rd, s, e)]
            jobs.append((i, t, pieces))
        return pa.array(_read_in_file_order(store, len(rows), jobs), pa.string())

    def bb_seq(cuids, starts, ends, strands):
        return contig_jobs("seq_get", False, cuids, starts, ends, strands)

    def bb_seq_circular(cuids, starts, ends, strands):
        return contig_jobs("seq_get_circular", True, cuids, starts, ends, strands)

    def bb_seq_raw(rds: pa.Array, starts: pa.Array, ends: pa.Array) -> pa.Array:
        need()
        rows = list(zip(rds.to_pylist(), starts.to_pylist(), ends.to_pylist()))
        located: dict[bytes, tuple[str, int]] = {}
        jobs = []
        for i, (rd, s, e) in enumerate(rows):
            if rd is None or s is None or e is None:
                continue
            if rd not in located:
                try:
                    located[rd] = store.locate(rd)
                except KeyError:
                    raise ValueError(f"seq_raw: unknown raw_digest {rd.hex()} (in none of the stages "
                                     f"{store.stages} this catalog's sequence store reads)") from None
            shard, n = located[rd]
            if not 0 <= s <= e <= n:
                raise ValueError(f"seq_raw: slice outside 0:contig_len ({s}:{e}, contig_len {n})")
            jobs.append((i, 1, [(shard, rd, s, e)]))
        return pa.array(_read_in_file_order(store, len(rows), jobs), pa.string())

    opts = {"type": "arrow", "null_handling": "special", "side_effects": False}
    con.create_function("bb_seq_udf", bb_seq, ["BLOB", "BIGINT", "BIGINT", "BIGINT"], "VARCHAR", **opts)
    con.create_function("bb_seq_circular_udf", bb_seq_circular, ["BLOB", "BIGINT", "BIGINT", "BIGINT"], "VARCHAR", **opts)
    con.create_function("bb_seq_raw_udf", bb_seq_raw, ["BLOB", "BIGINT", "BIGINT"], "VARCHAR", **opts)
    for name in ("bb_seq", "bb_seq_circular", "bb_seq_raw"):
        _shadow(con, name)


def _register_lookup_udf(con: duckdb.DuckDBPyConnection, store) -> None:
    """`default_digest`, `digest_len` and `contig_len_of` as point lookups over `store` (card B-31).

    The macros the catalog stores scan `contig_index` or `seq_locator`: a key from a joined table is a
    correlated subquery, which DuckDB 2.0 answers with a left join that pushes no filter into the index
    scan (10 of 10 row groups for one joined key at 100x; every rewrite as a subquery read the same,
    measured on wilkcomp02, 2026-11-10). `open_catalog` shadows them, on its connection only, with temporary
    macros over `bb_default_digest`, `bb_digest_len` and `bb_contig_len_of`, which resolve each key with
    SeqStore's `KeyLookup`s (one row group per index per key, counted in `profile_query`'s `index`), as the
    sequence functions do (card B-14). Unknown keys and NULLs give NULL, as the SQL macros do. A catalog
    opened with plain `duckdb` keeps the SQL macros: the same answers, without the pruning.
    """

    def per_key(fn, rtype):
        def udf(keys: pa.Array) -> pa.Array:
            got: dict[bytes, object] = {}
            out = []
            for k in keys.to_pylist():
                if k is None:
                    out.append(None)
                    continue
                if k not in got:
                    try:
                        got[k] = fn(k)
                    except KeyError:
                        got[k] = None
                out.append(got[k])
            return pa.array(out, rtype)
        return udf

    opts = {"type": "arrow", "null_handling": "special", "side_effects": False}
    con.create_function("bb_default_digest", per_key(store.default_digest, pa.binary()), ["BLOB"], "BLOB", **opts)
    con.create_function("bb_digest_len", per_key(store.length_of, pa.int64()), ["BLOB"], "BIGINT", **opts)
    con.create_function("bb_contig_len_of", per_key(lambda cu: store.length_of(store.default_digest(cu)), pa.int64()),
                        ["BLOB"], "BIGINT", **opts)
    for stmt in ("CREATE OR REPLACE TEMP MACRO default_digest(_cuid) AS bb_default_digest(_cuid)",
                 "CREATE OR REPLACE TEMP MACRO digest_len(_rd) AS bb_digest_len(_rd)",
                 "CREATE OR REPLACE TEMP MACRO contig_len_of(_cuid) AS bb_contig_len_of(_cuid)"):
        con.execute(stmt)


TAPE_TOKEN_LISTS = ("family_tokens", "nr50_tokens", "nr90_tokens")  # a slot's levels, in this order
# card B-39: per slot, the family of every family posting (seg_idx order); absent from tape_tokens written before it
TAPE_DOMAIN_FAMILIES = "domain_family_tokens"
# threads that read tape_tokens row groups for one partners_of query (card B-38): the connection's DuckDB threads,
# at most this many; a cap that bounds the row groups in flight (TapeTokenLookup), not a measured optimum
TAPE_READ_THREADS_MAX = 8
# a batch of tape_tokens row groups read and decoded together (card B-38): caps that bound memory, not measured optima
TAPE_BATCH_ROW_GROUPS = 16
TAPE_BATCH_BYTES = 4 << 20


class _Touches:
    """The row groups a point lookup touched, for `profile_query` (card B-35).

    Every access to a row group, decoded from its file or served by the lookup's row-group cache, stamps it
    with a running count (`stamp`); `touched_since(mark)` gives the row groups accessed since `mark` (an earlier
    value of `stamp`) with their files, and those of them decoded in that span. A cache hit is a read the
    query made: counting decodes only, a query whose row groups an earlier query on the same connection had
    cached reported no read at all (10 Gbp rebuild, 2026-11-10). Holds one entry per row group touched, so
    at most the table's row groups."""

    def _touches_init(self) -> None:
        self.stamp = 0
        self._last_touch: dict = {}  # row group -> (stamp of its last access, file index)
        self._last_decode: dict = {}  # row group -> stamp of its last decode

    def _touch(self, rg, fi: int, decoded: bool) -> None:
        self._last_touch[rg] = (self.stamp, fi)
        if decoded:
            self._last_decode[rg] = self.stamp
        self.stamp += 1

    def touched_since(self, mark: int) -> tuple[dict, set]:
        """({row group: file index} accessed at or after `mark`, the set of those decoded at or after it)."""
        with self._lock:
            touched = {rg: fi for rg, (s, fi) in self._last_touch.items() if s >= mark}
            decoded = {rg for rg, s in self._last_decode.items() if s >= mark}
        return touched, decoded


class TapeTokenLookup(_Touches, KeyLookup):
    """`tape_tokens` rows by `contig_uid` from the release's files of one tape version (card B-31).

    The footer statistics of `KeyLookup` (a contig is looked for only in the row groups whose `contig_uid`
    range holds it), with its own decoding: a row group is held as numpy arrays per token list (offsets,
    values with nulls as 0, validity) and its keys as one Arrow array, so finding slots' tokens is array
    indexing, never a Python object per slot or per contig. `slot_tokens` answers a whole query in one call
    (card B-38): it visits the row groups that may hold the query's contigs once each, in file and row-group
    order, whatever order the contigs came in, so no row group is decoded twice in one call. Before card B-38
    the lookup was called per contig in DuckDB's order and kept `cache_row_groups` (32) row groups: with more
    row groups than that, a query decoded some again, 556 decodes of 93 row groups for 3,509 anchors on `rN.1`
    in 9.5 s (*measured*, wilkcomp02, 2026-11-10, card B-35). `get` of the base class is not available.

    Row groups the cache does not hold are read in batches of consecutive row groups of one file (one Parquet
    read and one numpy decoding per batch, at most TAPE_BATCH_ROW_GROUPS row groups and, past the first, at most
    TAPE_BATCH_BYTES decoded bytes as the footer counts them), by `threads` threads (`open_catalog` passes the
    connection's DuckDB thread count, at most TAPE_READ_THREADS_MAX), at most `threads` batches ahead of the one
    in use. A batch is cached as one entry and counts as its row groups. On small row groups the time was the
    fixed cost per row group in Python, about 1.9 ms each (0.23 s for 119 row groups of at most 1,024 slots,
    *measured*, wilkcomp02, 2026-11-10, cProfile of the B-38 test store), which batching pays once per batch.

    Every family of a slot (card B-39): `domain_family_tokens` holds per slot the family of each of its family
    postings (one per included domain, in seg_idx order), so `slot_tokens` also returns, per slot asked, every
    distinct family on it; read with the other lists from the same row groups, so the pruning and the reads are
    those of the canonical family before the card. A file written before card B-39 lacks the column (a row of a
    file may also hold a null): those slots give their canonical family (`family_tokens`) only, and the lookup
    says so once on stderr (`note_old`).

    Memory (AGENTS §4.1): the LRU of at most `cache_row_groups` decoded row groups, which lives as long as the
    connection and serves repeated queries, plus at most `threads` + 1 batches being read or used. A decoded row
    group holds 9 bytes per slot and level (value, validity), 4 bytes per slot and 8 per domain family (offsets,
    values) and 32 bytes per contig (key, four int32 offsets): at most 131,072 x (3 x 9 + 4 + 8 + 32) bytes, about
    9.3 MB, for a row group at the slot cap of AGENTS §4.6 with one slot per contig and one domain per slot, and
    about 5.1 MB with long contigs (*derived*; card B-38's 7.2 and 3.5 MB before the domain list). A batch holds at
    most max(TAPE_BATCH_BYTES, one row group), so at most 32 x 9.3 + 9 x 9.3 MB, about 380 MB, with the default
    cache and the most threads (*derived*). The query's own arrays are 8 bytes per slot asked (in), 27 bytes per
    slot and 16 per domain family on it (out) and 16 per contig, which the macro bounds by its hub refusal
    (PARTNERS_MAX_ROWS anchors, each with at most 2k slots).

    `row_groups_read` and `files_hit` (per file) count decodes (a cache hit counts nothing); `touched_since`
    (`_Touches`) also counts the row groups the cache served.
    """

    def __init__(self, files, cache_row_groups: int = 32, threads: int = 1):
        super().__init__(files, "contig_uid", TAPE_TOKEN_LISTS, cache_row_groups)
        self._touches_init()
        self.threads = max(1, min(int(threads), TAPE_READ_THREADS_MAX))
        self.files_hit = [0] * len(self._files)
        self.row_groups_total = sum(len(f.row_groups) for f in self._files)
        self._units: OrderedDict = OrderedDict()  # cached batches: tuple of (file, row group) -> decoded
        self._unit_of: dict = {}  # (file, row group) -> the cached batch that holds it
        self._held = 0  # row groups the cached batches hold
        self._bytes: dict = {}  # (file, row group) -> its decoded bytes, from the footer (see the class docstring)
        self.has_domains = []  # per file: whether it holds TAPE_DOMAIN_FAMILIES (card B-39)
        self.old_slots = 0  # slots asked whose row had no domain families, answered from family_tokens
        self._noted = False
        for fi, f in enumerate(self._files):
            md = f.metadata
            top = [md.schema.column(i).path.split(".")[0] for i in range(md.num_columns)]
            lists = [i for i, c in enumerate(top) if c in TAPE_TOKEN_LISTS]
            doms = [i for i, c in enumerate(top) if c == TAPE_DOMAIN_FAMILIES]
            self.has_domains.append(bool(doms))
            for g in f.row_groups:
                rg = md.row_group(g)
                slots = rg.column(lists[0]).num_values if lists else 0
                self._bytes[(fi, g)] = (9 * sum(rg.column(i).num_values for i in lists) + 28 * rg.num_rows
                                        + (4 * rg.num_rows + 4 * slots + 8 * sum(rg.column(i).num_values for i in doms)
                                           if doms else 0))

    def _batches(self, locs: list) -> list[tuple]:
        """`locs` (sorted) cut into batches: one file, at most TAPE_BATCH_ROW_GROUPS row groups and, past the first,
        at most TAPE_BATCH_BYTES."""
        out, cur, size = [], [], 0
        for loc in locs:
            b = self._bytes[loc]
            if cur and (loc[0] != cur[0][0] or len(cur) == TAPE_BATCH_ROW_GROUPS or size + b > TAPE_BATCH_BYTES):
                out.append(tuple(cur))
                cur, size = [], 0
            cur.append(loc)
            size += b
        if cur:
            out.append(tuple(cur))
        return out

    def _read(self, batch: tuple):
        """The row groups of `batch` (one file) decoded together: ([(offsets, values, valid or None) per level],
        keys, domain families). The domain families (card B-39) are (row offsets into slots, slot offsets into
        values, values, valid rows or None), or None for a file without the column. Touches no state of the
        lookup, so several threads may run it."""
        fi = batch[0][0]
        f = self._files[fi]
        cols = self.columns + ([TAPE_DOMAIN_FAMILIES] if self.has_domains[fi] else [])
        t = pq.ParquetFile(f.path, metadata=f.metadata).read_row_groups([g for _, g in batch], columns=cols,
                                                                         use_threads=False)
        doms = None
        if self.has_domains[fi]:
            a = t.column(TAPE_DOMAIN_FAMILIES).combine_chunks()
            inner = a.values  # read whole and combined: offsets start at 0
            v = inner.values
            vals = np.frombuffer(v.buffers()[1], np.uint64, len(v), v.offset * 8) if len(v) else np.zeros(0, np.uint64)
            doms = (a.offsets.to_numpy(zero_copy_only=False), inner.offsets.to_numpy(zero_copy_only=False), vals,
                    None if a.null_count == 0 else a.is_valid().to_numpy(zero_copy_only=False))
        levels = []
        for c in TAPE_TOKEN_LISTS:
            a = t.column(c).combine_chunks()
            v = a.values  # row groups read whole and combined: offsets start at 0 and index `values`
            vals = (np.frombuffer(v.buffers()[1], np.uint64, len(v), v.offset * 8) if len(v)
                    else np.zeros(0, np.uint64))  # a null token's value is never used (valid is False)
            valid = None if v.null_count == 0 else v.is_valid().to_numpy(zero_copy_only=False)
            levels.append((a.offsets.to_numpy(zero_copy_only=False), vals, valid))
        return levels, t.column(self.key_column).combine_chunks().cast(pa.binary()), doms

    def _decoded_from(self, batch: tuple, out):
        """Count the decode of each row group of `batch` and keep the batch in the cache."""
        for loc in batch:
            self.row_groups_read += 1
            self.files_hit[loc[0]] += 1
            self._touch(loc, loc[0], True)
        if 0 < len(batch) <= self.cache_row_groups:
            self._units[batch] = out
            self._unit_of.update(dict.fromkeys(batch, batch))
            self._held += len(batch)
            while self._held > self.cache_row_groups:
                old, _ = self._units.popitem(last=False)
                for loc in old:
                    del self._unit_of[loc]
                self._held -= len(old)
        return out

    def _visit(self, locs: list, use) -> None:
        """Call `use(decoded, row_groups)` so that every row group of `locs` is in exactly one call: first the
        cached batches that hold some of them, then the others in batches (`_batches`), read by `threads`
        threads at most `threads` batches ahead (the memory bound above)."""
        hits: dict[tuple, list] = {}
        misses = []
        for loc in locs:
            unit = self._unit_of.get(loc)
            if unit is None:
                misses.append(loc)
            else:
                hits.setdefault(unit, []).append(loc)
        for unit, ls in hits.items():
            self._units.move_to_end(unit)
            for loc in ls:
                self._touch(loc, loc[0], False)
            use(self._units[unit], ls)
        batches = self._batches(misses)
        if self.threads == 1 or len(batches) < 2:
            for b in batches:
                use(self._decoded_from(b, self._read(b)), b)
            return
        from collections import deque
        from concurrent.futures import ThreadPoolExecutor

        with ThreadPoolExecutor(self.threads) as ex:
            todo, ahead = iter(batches), deque()
            for b in todo:
                ahead.append((b, ex.submit(self._read, b)))
                if len(ahead) == self.threads:
                    break
            while ahead:
                b, fut = ahead.popleft()
                got = fut.result()
                nxt = next(todo, None)
                if nxt is not None:
                    ahead.append((nxt, ex.submit(self._read, nxt)))
                use(self._decoded_from(b, got), b)

    def get(self, key):  # noqa: D102
        raise NotImplementedError("TapeTokenLookup: use slot_tokens()")

    def note_old(self) -> None:
        """Say once on stderr that some slots were answered from the canonical family only (card B-39)."""
        if self.old_slots and not self._noted:
            import sys

            self._noted = True
            n_old = sum(not h for h in self.has_domains)
            print(f"biobox: partners_of: {n_old} of {len(self.has_domains)} tape_tokens files of this release have no "
                  f"{TAPE_DOMAIN_FAMILIES} (written before card B-39), or rows without it: family partners on those "
                  "slots are their canonical family only (family_tokens), not every domain; rebuild the release's "
                  "tokens (biobox.l3.tokens) for every family", file=sys.stderr)

    def slot_tokens(self, keys: list, lens: np.ndarray, js: np.ndarray
                    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """The tokens of slots of contigs: contig c (`keys[c]`, bytes or None) owns the next `lens[c]` entries of
        `js`, 0-based slots of its tape. Returns (tok, ok, fam_s, fam_t). tok and ok have shape (len(js), 3),
        levels in TAPE_TOKEN_LISTS order: tok[s, L] is slot s's level-L token where ok[s, L] (at the family level
        the canonical family); a slot outside its tape, a null token and a contig no row group holds give none.
        fam_s and fam_t list every family on the slots (card B-39): fam_t[x] is a family of slot fam_s[x], one entry
        per family posting of the slot (`TAPE_DOMAIN_FAMILIES`, so a model twice on a slot is two entries), or
        the canonical family where the row has no domain families (`note_old`). Each row group whose footer range
        holds one of the keys is visited once (`_visit`): served by the cache, or decoded."""
        lens = np.asarray(lens, np.int64)
        js = np.asarray(js, np.int64)
        starts = np.concatenate([[0], np.cumsum(lens)]).astype(np.int64)
        tok = np.zeros((len(js), len(TAPE_TOKEN_LISTS)), np.uint64)
        ok = np.zeros(tok.shape, bool)
        fam_s: list[np.ndarray] = []
        fam_t: list[np.ndarray] = []
        old = [0]
        need: dict[tuple[int, int], list[int]] = {}  # (file, row group) -> the contigs it may hold
        for c, key in enumerate(keys):
            if key is None or lens[c] == 0:
                continue
            for fi, f in enumerate(self._files):
                for j in range(bisect.bisect_left(f.maxs, key), bisect.bisect_right(f.mins, key)):
                    need.setdefault((fi, f.row_groups[j]), []).append(c)

        def use(decoded, locs) -> None:
            levels, rg_keys, doms = decoded
            cs = np.unique(np.concatenate([np.asarray(need[loc], np.int64) for loc in locs]))
            idx = pc.index_in(pa.array([keys[c] for c in cs], pa.binary()), value_set=rg_keys)
            found = idx.is_valid().to_numpy(zero_copy_only=False)
            cs, rows = cs[found], idx.drop_null().to_numpy(zero_copy_only=False).astype(np.int64)
            if not len(cs):
                return
            n = lens[cs]
            # the slots of the found contigs, as positions in js, and the tape row of each
            sid = np.repeat(starts[cs] - np.concatenate([[0], np.cumsum(n)[:-1]]), n) + np.arange(int(n.sum()))
            row, j = np.repeat(rows, n), js[sid]
            for L, (offs, vals, valid) in enumerate(levels):
                o = offs[row]
                inside = (j >= 0) & (j < offs[row + 1] - o)
                if len(vals):
                    pos = np.minimum(o + np.where(inside, j, 0), len(vals) - 1)
                    tok[sid, L] = vals[pos]
                    ok[sid, L] = inside if valid is None else inside & valid[pos]
            # every family of the slots (card B-39); the canonical one where the row has no domain families
            new = np.zeros(len(sid), bool) if doms is None else (np.ones(len(sid), bool) if doms[3] is None
                                                                  else doms[3][row])
            if (~new).any():
                s = sid[~new]
                s = s[ok[s, 0]]
                fam_s.append(s)
                fam_t.append(tok[s, 0])
                old[0] += int((~new).sum())
            if new.any():
                outer, inner, dvals, _ = doms
                r, jj, s = row[new], j[new], sid[new]
                o = outer[r]
                inside = (jj >= 0) & (jj < outer[r + 1] - o)
                slot = (o + jj)[inside]
                s = s[inside]
                a, b = inner[slot].astype(np.int64), inner[slot + 1].astype(np.int64)
                n = b - a
                if n.sum():
                    fam_s.append(np.repeat(s, n))
                    fam_t.append(dvals[np.repeat(a - np.concatenate([[0], np.cumsum(n)[:-1]]), n)
                                       + np.arange(int(n.sum()))])

        with self._lock:
            self._visit(sorted(need), use)
            self.old_slots += old[0]
        cat = (lambda xs, dt: np.concatenate(xs).astype(dt) if xs else np.zeros(0, dt))  # noqa: E731
        return tok, ok, cat(fam_s, np.int64), cat(fam_t, np.uint64)


class _Lazy:
    """A connection's point lookup over `files` (`make(files)`: `TapeTokenLookup`, `TokenKeyLookup`), built
    (footers read) on first use, so a catalog whose queries never need it never opens the files."""

    def __init__(self, make, files: list[Path]):
        self.make = make
        self.files = files
        self._lookup = None
        self._lock = threading.Lock()

    def get(self):
        with self._lock:
            if self._lookup is None:
                self._lookup = self.make(self.files)
            return self._lookup

    def peek(self):
        return self._lookup


def _offsets(lengths) -> pa.Array:
    """List offsets (int32) from list lengths; refuses more than int32 can index."""
    out = np.concatenate([[0], np.cumsum(np.asarray(lengths, np.int64))])
    if out[-1] > np.iinfo(np.int32).max:
        raise ValueError(f"bb_partner_counts: {out[-1]} values are more than one list can hold")
    return pa.array(out.astype(np.int32), pa.int32())


def _register_tape_udf(con: duckdb.DuckDBPyConnection, tapes: _Lazy) -> None:
    """Register `bb_partner_counts(slots)` over `tapes` (card B-38; card B-31 had `bb_slot_tokens`, per contig).

    Per row: a list of partner slots as structs (c: contig_uid, i: the anchor's slot, j: the partner's slot,
    0-based); returns one struct (t: token, l: loci, p: pairs) per token found on those slots in `tape_tokens`
    (NR50 and NR90 from their lists; at the family level every distinct family on the slot, from
    `domain_family_tokens`, card B-39, or the canonical `family_tokens` where a release predates it; null tokens
    and slots outside the tape give none): `l` the distinct (c, i) whose slots hold `t`, `p` the slots that hold
    it. An empty list when no slot has a token, NULL for a NULL row.
    `partners_of` passes every partner slot of a query in one row, so `TapeTokenLookup.slot_tokens` sees the
    whole query at once and reads each row group once. Counting here (`counts`) replaced an unnest of every
    (slot, token) and two group-bys that took most of the macro's DuckDB time (card B-38 probe of the hub on
    the B-38 test store). Registered as `bb_partner_counts_udf`, shadowing the stored stand-in (`_shadow`,
    card B-34)."""

    out_type = pa.struct([("t", pa.uint64()), ("l", pa.int64()), ("p", pa.int64())])

    def whole(a):  # DuckDB may pass, and pyarrow return, a ChunkedArray
        return a.combine_chunks() if isinstance(a, pa.ChunkedArray) else a

    def counts(flat) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(tokens, loci, pairs) of one row's slots, in no order. The slots are sorted by contig for the lookup;
        the counts are one Arrow hash aggregate (count, count_distinct of the locus) per token: sorting the
        tokens instead took 18 ms of 69 for the hub, and numpy's np.unique 44 ms of 110 (card B-38 probe)."""
        enc = whole(pc.dictionary_encode(whole(pc.struct_field(flat, "c"))))  # the distinct contigs, each slot's
        codes = enc.indices.fill_null(-1).to_numpy(zero_copy_only=False).astype(np.int64)
        js = whole(pc.struct_field(flat, "j")).fill_null(-1).to_numpy(zero_copy_only=False).astype(np.int64)
        iis = whole(pc.struct_field(flat, "i")).fill_null(-1).to_numpy(zero_copy_only=False).astype(np.int64)
        known = np.flatnonzero(codes >= 0)
        if not len(known):
            return np.zeros(0, np.uint64), np.zeros(0, np.int64), np.zeros(0, np.int64)
        order = known[np.argsort(codes[known], kind="stable")]  # the slots grouped by contig
        lens = np.bincount(codes[known], minlength=len(enc.dictionary))
        lookup = tapes.get()
        tok, ok, fam_s, fam_t = lookup.slot_tokens(enc.dictionary.to_pylist(), lens, js[order])
        lookup.note_old()
        # the cluster levels as before card B-39: a slot's NR50 and NR90 token, row-major
        cs, cl = np.nonzero(ok[:, 1:])
        # the family level: every distinct family on the slot (a model twice on one slot counts once)
        if len(fam_s):
            k = np.lexsort((fam_t, fam_s))
            fam_s, fam_t = fam_s[k], fam_t[k]
            first = np.ones(len(fam_s), bool)
            first[1:] = (fam_s[1:] != fam_s[:-1]) | (fam_t[1:] != fam_t[:-1])
            fam_s, fam_t = fam_s[first], fam_t[first]
        t = np.concatenate([tok[:, 1:][cs, cl], fam_t]).astype(np.uint64)
        if not len(t):
            return np.zeros(0, np.uint64), np.zeros(0, np.int64), np.zeros(0, np.int64)
        locus = (codes[order] * (int(iis.max()) + 2) + (iis[order] + 1))[np.concatenate([cs, fam_s]).astype(np.int64)]
        g = pa.table({"t": t, "l": locus}).group_by("t", use_threads=False).aggregate(
            [("l", "count"), ("l", "count_distinct")])
        return (g.column("t").to_numpy(), g.column("l_count_distinct").to_numpy().astype(np.int64),
                g.column("l_count").to_numpy().astype(np.int64))

    def bb_partner_counts(wss: pa.Array) -> pa.Array:
        wss = whole(wss)
        valid = wss.is_valid().to_numpy(zero_copy_only=False)
        parts, sizes = [], []
        for r in range(len(wss)):  # one row per partners_of query
            if not valid[r]:
                sizes.append(0)
                continue
            t, loci, pairs = counts(whole(wss[r].values))
            parts.append(pa.StructArray.from_arrays([pa.array(t, pa.uint64()), pa.array(loci, pa.int64()),
                                                     pa.array(pairs, pa.int64())], fields=list(out_type)))
            sizes.append(len(t))
        values = pa.concat_arrays(parts) if parts else pa.array([], out_type)
        return pa.ListArray.from_arrays(_offsets(sizes), values, mask=pa.array(~valid))

    con.create_function("bb_partner_counts_udf", bb_partner_counts, ["STRUCT(c BLOB, i BIGINT, j BIGINT)[]"],
                        "STRUCT(t UBIGINT, l BIGINT, p BIGINT)[]", type="arrow", null_handling="special",
                        side_effects=False)
    _shadow(con, "bb_partner_counts")


def _tape_token_files(con: duckdb.DuckDBPyConnection, root: Path) -> list[Path]:
    """The catalog's `tape_tokens` files of its release and served tape version (`catalog_files`), under `root`."""
    info = dict(con.execute("SELECT key, value FROM catalog_info").fetchall())
    rows = con.execute("SELECT path FROM catalog_files WHERE \"table\" = 'tape_tokens' ORDER BY path").fetchall()
    out = []
    for (p,) in rows:
        parts = classify(p)[1]
        if parts.get("release") == info["release_id"] and parts.get("tape_version") == info.get("tape_version"):
            out.append(Path(root) / p)
    return out


def _token_dict_files(con: duckdb.DuckDBPyConnection, root: Path) -> list[Path]:
    """The catalog's `token_dict` files of its release (`catalog_files`), under `root`."""
    rel = con.execute("SELECT value FROM catalog_info WHERE key = 'release_id'").fetchall()[0][0]
    rows = con.execute("SELECT path FROM catalog_files WHERE \"table\" = 'token_dict' ORDER BY path").fetchall()
    return [Path(root) / p for (p,) in rows if classify(p)[1].get("release") == rel]


def _posting_files(con: duckdb.DuckDBPyConnection, root: Path) -> list[Path]:
    """The catalog's `token_postings` files of its release and served tape version (`catalog_files`), under `root`."""
    info = dict(con.execute("SELECT key, value FROM catalog_info").fetchall())
    rows = con.execute("SELECT path FROM catalog_files WHERE \"table\" = 'token_postings' ORDER BY path").fetchall()
    return [Path(root) / p for (p,) in rows
            if classify(p)[1].get("release") == info["release_id"]
            and classify(p)[1].get("tape_version") == info.get("tape_version")]


def _domain_files(con: duckdb.DuckDBPyConnection, root: Path) -> list[tuple[Path, str]]:
    """The catalog's `l1_domains` files (its release's stages), under `root` or cold_dir, each with its library."""
    rows = con.execute("SELECT path FROM catalog_files WHERE \"table\" = 'l1_domains' ORDER BY path").fetchall()
    return [(resolve_stage_file(Path(root), p), classify(p)[1].get("library", "")) for (p,) in rows]


def _round_table_files(con: duckdb.DuckDBPyConnection, root: Path, table_name: str) -> list[tuple[Path, str]]:
    """The catalog's `round_domains` or `round_coverage` files under `root`, preferring the release's merged
    `release=` copy per library (O(1) row-group lookup, card C-38g) and falling back to `round=` files only
    for a library without a merged `release=` file."""
    rows = con.execute("SELECT path FROM catalog_files WHERE \"table\" = ? ORDER BY path", [table_name]).fetchall()
    by_lib_rel: dict[str, list[Path]] = {}
    by_lib_rnd: dict[str, list[Path]] = {}
    for (p,) in rows:
        parts = classify(p)[1]
        lib = parts.get("library", "")
        if "release" in parts:
            by_lib_rel.setdefault(lib, []).append(Path(root) / p)
        else:
            by_lib_rnd.setdefault(lib, []).append(Path(root) / p)
    out: list[tuple[Path, str]] = []
    for lib in sorted(set(by_lib_rel) | set(by_lib_rnd)):
        for p in by_lib_rel.get(lib) or by_lib_rnd.get(lib, ()):
            out.append((p, lib))
    return out


def _annotated_protein_files(con: duckdb.DuckDBPyConnection, root: Path) -> dict[str, list[Path]]:
    """For each domain library in `catalog_files`, the `protein_seq` files of the stages annotated with that library
    (`annotated_stages_by_library`), under `root`."""
    rows = con.execute("""SELECT path, "table" FROM catalog_files
                          WHERE "table" IN ('l1_domains', 'protein_seq') ORDER BY path""").fetchall()
    man = {"files": [{"path": p, "table": t, "partitions": classify(p)[1]} for p, t in rows]}
    by_stage: dict[str, list[Path]] = {}
    for f in man["files"]:
        if f["table"] == "protein_seq" and "stage" in f["partitions"]:
            by_stage.setdefault(f["partitions"]["stage"], []).append(resolve_stage_file(Path(root), f["path"]))
    return {lib: [p for s in stages for p in by_stage.get(s, ())]
            for lib, stages in annotated_stages_by_library(man).items()}


FAMILY_LEVEL = 1  # `token_id >> 61` of a family token (biobox.l3.tokens.LEVELS; tokens imports this module)


class FamilyPostingsCheck:
    """Whether a release's family postings hold every included domain of a slot (card B-21), for a note (card W-24).

    Before card B-21 a slot had one family posting, its canonical family (`tape_tokens.family_tokens`), at segment
    0; since it, one per included domain, segments 0, 1, ... by envelope start. On a release built before it,
    `fusions_of` finds no fusion and a family lookup (`token_rows`, and through it `token_slots`, `q1_count`,
    `pairs_of` and the anchors of `partners_of`) misses every domain but the canonical one, with nothing said.
    Neither the postings nor the token dictionary record the code that wrote them (card C-23), so the release is
    recognised by what its files hold, cheapest first, and only when a family token is looked up (`noted`):

    1. a marker the token step writes: `tape_tokens.domain_family_tokens` (card B-39, which came after B-21) in its
       schema. Postings of such a release are complete. No file is read past its footer.
    2. a family posting at segment 1 or more: the `seg_idx` maximum of a `token_postings` row group (min/max
       statistics on the sort key, AGENTS §3.7; a row group without them is read). Only family postings have such
       a segment. Footers only, unless statistics are missing. Complete.
    3. otherwise the postings hold one family per slot. They are complete exactly when no protein has two included
       domains (distinct library, model, envelope start: the postings' segments); the domain table decides.
       Each `l1_domains` file is sorted by protein (registry sort key), so a protein's rows are adjacent and the scan
       stops at the first protein with two, normally in the first row group; a protein whose two domains come from
       two libraries is found by one grouping over the files, run only when there are several libraries and no
       file has such a protein.

    A release with no domain files has no family postings to miss. The answer is computed once per connection."""

    def __init__(self, release: str, tape_token_files: list[Path], posting_files: list[Path],
                 domain_files: list[tuple[Path, str]], tmp: Path | None = None):
        self.release = release
        self.tape_token_files, self.posting_files, self.domain_files = tape_token_files, posting_files, domain_files
        self.tmp = tmp
        self.reason: str | None = None  # how the answer was found: "marker", "segments", "domains", "no domains"
        self._complete: bool | None = None
        self._noted = False
        self._lock = threading.Lock()

    def complete(self) -> bool:
        with self._lock:
            if self._complete is None:
                self._complete, self.reason = self._decide()
            return self._complete

    def _decide(self) -> tuple[bool, str]:
        if not self.domain_files:
            return True, "no domains"
        if any(TAPE_DOMAIN_FAMILIES in pq.read_schema(f).names for f in self.tape_token_files):
            return True, "marker"
        for f in self.posting_files:
            md = pq.read_metadata(f)
            si = {md.schema.column(i).path: i for i in range(md.num_columns)}["seg_idx"]
            for g in range(md.num_row_groups):
                rg = md.row_group(g)
                if rg.num_rows == 0:
                    continue
                st = rg.column(si).statistics
                top = st.max if st is not None and st.has_min_max else \
                    pc.max(pq.ParquetFile(f, metadata=md).read_row_group(g, columns=["seg_idx"]).column(0)).as_py()
                if top:
                    return True, "segments"
        return not self._two_domains(), "domains"

    def _two_domains(self) -> bool:
        """Whether some protein of the domain files has two distinct included domains."""
        for path, _ in self.domain_files:
            pf = pq.ParquetFile(path)
            cur, seen = None, set()
            for g in range(pf.metadata.num_row_groups):
                t = pf.read_row_group(g, columns=["protein_uid", "model_acc", "env_start"])
                for pu, acc, start in zip(*(t.column(c).to_pylist() for c in t.column_names)):
                    if pu != cur:
                        cur, seen = pu, set()
                    seen.add((acc, start))
                    if len(seen) > 1:
                        return True
        if len({lib for _, lib in self.domain_files}) < 2:
            return False
        if self.tmp is not None:
            Path(self.tmp).mkdir(parents=True, exist_ok=True)
        scratch = Path(tempfile.mkdtemp(prefix="biobox-family-check-", dir=self.tmp))
        con = duckdb.connect(config={"threads": 1, "memory_limit": io.duck_memory_limit("1GB"),
                                     "temp_directory": str(scratch / "duckdb")})
        try:
            src = " UNION ALL ".join(
                f"SELECT DISTINCT protein_uid, {_sql_str(lib)} AS lib FROM read_parquet({_sql_str(str(p))}, "
                "hive_partitioning = false)" for p, lib in self.domain_files)
            return bool(con.execute(f"SELECT 1 FROM (SELECT DISTINCT protein_uid, lib FROM ({src})) GROUP BY protein_uid "
                                    "HAVING count(*) > 1 LIMIT 1").fetchall())
        finally:
            con.close()
            shutil.rmtree(scratch, ignore_errors=True)

    def noted(self, tokens) -> None:
        """Print the note once (per connection) when `tokens` holds a family token and the postings are not
        complete."""
        if self._noted:
            return
        vals = np.asarray(tokens.fill_null(0).to_numpy(zero_copy_only=False), np.uint64)
        if not np.any((vals >> np.uint64(61)) == FAMILY_LEVEL) or self.complete():
            return
        with self._lock:
            if self._noted:
                return
            self._noted = True
        import sys

        print(f"biobox: release {self.release} was built before card B-21: its token_postings hold one family posting "
              "per slot, the slot's canonical family, though its domain table has proteins with two or more included "
              "domains. fusions_of finds no fusion there, and family lookups (token_rows, token_slots, q1_count, "
              "pairs_of, the anchors of partners_of) miss every domain but the canonical one; rebuild the release's "
              "tokens and postings (biobox.l3.tokens, biobox.l3.postings) for every domain", file=sys.stderr)


def _register_family_check(con: duckdb.DuckDBPyConnection, check: FamilyPostingsCheck) -> None:
    """`token_rows` again, as a temporary macro on this connection (card W-24): the token passes through
    `bb_family_check_udf`, which returns it unchanged and, for a family token on a release whose family postings
    lack the non-canonical domains (`FamilyPostingsCheck`), says so once on stderr. Every macro that reads postings
    reads them through `token_rows` (temporary objects come first in DuckDB's search path, also inside the stored
    macros: `_shadow`), so `fusions_of`, `token_slots`, `q1_count`, `pairs_of` and `partners_of` say it too. The
    function sits on the one-row build side of the token join, so the postings scan still prunes by the joined
    token (card B-31)."""

    def bb_family_check(toks):
        whole = toks.combine_chunks() if isinstance(toks, pa.ChunkedArray) else toks
        check.noted(whole)
        return whole

    con.create_function("bb_family_check_udf", bb_family_check, ["UBIGINT"], "UBIGINT", type="arrow",
                        null_handling="special", side_effects=False)
    con.execute(token_rows_sql("CREATE OR REPLACE TEMP MACRO", "bb_family_check_udf"))


class TokenKeyLookup(_Touches):
    """`token_dict` rows by (level, key) from footer statistics, without loading the table (card B-34).

    `token_dict` is sorted by `token_id` = level | source | local, and `local` is the key's rank within
    (level, source), so the rows of each (level, source) run are sorted by key. A row group's `token_id`
    min and max are its first and last rows, which give the runs it starts and ends in (`token_id >> 56`);
    its `key` min and max (statistics the builder writes since card B-34) bound every key in it. For a key
    at a level, a row group is read when its `token_id` range meets the level, its `key` range holds the
    key, and it is either inside one run, or holds part of a run whose other rows do not exclude the key:
    the tail of a run is skipped when the key is not above the run's last row group inside the run, its
    head when the key is not below the run's first such row group. A run that starts and ends inside one
    row group cannot be excluded that way. So a key reads one row group of a run that spans whole row
    groups, and at most two when its run is cut by the row-group boundaries or shares a row group with a
    run of unknown keys (`tests/r2/test_scale_layout.py`). A row group without `key` statistics (a
    `token_dict` written before card B-34) is read whenever it meets the level: right answers, no pruning.

    Counters as `TapeTokenLookup`: `row_groups_read`, `files_hit` per file, `row_groups_total`, and
    `touched_since` (card B-35). At most `cache_row_groups` decoded row groups are held.
    """

    COLUMNS = ("token_id", "level", "key")

    def __init__(self, files, cache_row_groups: int = 16):
        from biobox.l3.tokens import LEVELS  # tokens imports this module

        self.levels = dict(LEVELS)
        self.files = [Path(p) for p in files]
        self.cache_row_groups = cache_row_groups
        self.row_groups_read = 0
        self.files_hit = [0] * len(self.files)
        self._cache: OrderedDict = OrderedDict()
        self._lock = threading.Lock()
        self._touches_init()
        rgs = []  # (token_id min, token_id max, key min, key max, file index, row group)
        self._metadata = []
        for fi, path in enumerate(self.files):
            md = pq.read_metadata(path)
            self._metadata.append(md)
            leaf = {md.schema.column(i).path: i for i in range(md.num_columns)}
            for g in range(md.num_row_groups):
                rg = md.row_group(g)
                if rg.num_rows == 0:
                    continue
                t, k = rg.column(leaf["token_id"]).statistics, rg.column(leaf["key"]).statistics
                if t is None or not t.has_min_max:
                    raise ValueError(f"{path}: row group {g} has no min/max statistics on token_id (LY-03)")
                # a token_dict written before card B-34 has no key statistics: its row groups are read
                # whenever they meet the level, as the stored SQL macro reads them
                k = (k.min, k.max) if k is not None and k.has_min_max else (None, None)
                rgs.append((t.min, t.max, *k, fi, g))
        rgs.sort(key=lambda r: r[0])
        for prev, nxt in zip(rgs, rgs[1:]):
            if nxt[0] <= prev[1]:
                raise ValueError(f"token_dict row groups overlap in token_id ({prev[0]}..{prev[1]} and "
                                 f"{nxt[0]}..{nxt[1]}): the files are not one sorted table (LY-02)")
        self.row_groups_total = len(rgs)
        self._tmin = [r[0] for r in rgs]
        self._tmax = [r[1] for r in rgs]
        self._kmin = [r[2] for r in rgs]
        self._kmax = [r[3] for r in rgs]
        self._where = [(r[4], r[5]) for r in rgs]
        self._first = [r[0] >> 56 for r in rgs]  # the run (level << 5 | source) of the row group's first row
        self._last = [r[1] >> 56 for r in rgs]
        self._first_pure: dict[int, int] = {}  # run -> its first and last row group that holds that run only
        self._last_pure: dict[int, int] = {}
        for i, (a, b) in enumerate(zip(self._first, self._last)):
            if a == b:
                self._first_pure.setdefault(a, i)
                self._last_pure[a] = i

    def candidates(self, level: str, key: str) -> list[int]:
        """The row groups (indices in token_id order) that may hold `key` at `level`; see the class docstring."""
        lv = self.levels.get(level)
        if lv is None:
            return []
        lo, hi = lv << 5, (lv << 5) | 31  # the runs of the level
        first = bisect.bisect_left(self._last, lo)  # row groups ending before the level do not meet it
        out = []
        for i in range(first, len(self._first)):
            a, b = self._first[i], self._last[i]
            if a > hi:
                break
            if self._kmin[i] is not None and not self._kmin[i] <= key <= self._kmax[i]:
                continue
            if a == b or self._mixed_may_hold(i, key, max(a, lo), min(b, hi)):
                out.append(i)
        return out

    def _mixed_may_hold(self, i: int, key: str, lo: int, hi: int) -> bool:
        """Whether row group `i`, which holds rows of several runs, may hold `key` in one of the runs `lo`..`hi`."""
        for r in range(lo, hi + 1):
            if r == self._first[i] and self._last_pure.get(r) == i - 1 and self._kmax[i - 1] is not None:
                if key > self._kmax[i - 1]:  # the run's tail: keys above its row groups before this one
                    return True
            elif r == self._last[i] and self._first_pure.get(r) == i + 1 and self._kmin[i + 1] is not None:
                if key < self._kmin[i + 1]:  # the run's head: keys below its row groups after this one
                    return True
            else:
                return True  # a run (or a run number without rows) whose keys here nothing bounds
        return False

    def _decoded(self, i: int) -> pa.Table:
        fi, g = self._where[i]
        hit = self._cache.pop(i, None)
        if hit is not None:
            self._cache[i] = hit
            self._touch(i, fi, False)
            return hit
        t = pq.ParquetFile(self.files[fi], metadata=self._metadata[fi]).read_row_group(g, columns=list(self.COLUMNS))
        self.row_groups_read += 1
        self.files_hit[fi] += 1
        self._touch(i, fi, True)
        if self.cache_row_groups > 0:
            self._cache[i] = t
            if len(self._cache) > self.cache_row_groups:
                self._cache.popitem(last=False)
        return t

    def tokens(self, pairs) -> dict[tuple[str, str], list[int]]:
        """The token ids of each distinct (level, key) of `pairs` (an empty list for an unknown one); each row
        group is read once for all the keys that need it."""
        need: dict[int, dict[str, list[str]]] = {}  # row group -> level -> keys
        out: dict[tuple[str, str], list[int]] = {}
        for level, key in dict.fromkeys(pairs):
            out[(level, key)] = []
            for i in self.candidates(level, key):
                need.setdefault(i, {}).setdefault(level, []).append(key)
        with self._lock:
            for i in sorted(need):
                t = self._decoded(i)
                for level, keys in need[i].items():
                    m = pc.and_(pc.equal(t.column("level"), level), pc.is_in(t.column("key"), value_set=pa.array(keys)))
                    hit = t.filter(m)
                    for k, tid in zip(hit.column("key").to_pylist(), hit.column("token_id").to_pylist()):
                        out[(level, k)].append(tid)
        return out


def _register_token_udf(con: duckdb.DuckDBPyConnection, tokens: _Lazy) -> None:
    """`token_of(level, key)` as a point lookup over the release's `token_dict` footers (card B-34).

    The stored `token_of` is a scalar subquery on `token_dict`, which is sorted by `token_id`: by key it can
    prune only with a literal and only on the `key` statistics, and for keys from a joined table it reads every
    row group. `open_catalog` shadows it, on its connection only, with a temporary macro over
    `bb_token_of_udf`, which resolves each distinct key of a vector with `TokenKeyLookup`. The macro calls the
    function directly: wrapped in a scalar subquery, 100 joined keys took 0.059 s in 8 calls of 20 to 30 rows,
    against 0.016 s in 2 calls of 100 (measured, wilkcomp02, 2026-11-10, 1,000x synthetic store), and for a
    literal or a parameter DuckDB calls it as often either way (`token_rows`, `q1_count`). An unknown
    level or key, or a NULL, gives NULL; a key with tokens under two sources of one level raises (there is no
    one token to give)."""

    def bb_token_of(levels: pa.Array, keys: pa.Array) -> pa.Array:
        rows = list(zip(levels.to_pylist(), keys.to_pylist()))
        got = tokens.get().tokens([r for r in rows if r[0] is not None and r[1] is not None])
        out = []
        for level, key in rows:
            tids = got.get((level, key), [])
            if len(tids) > 1:
                raise ValueError(f"token_of: key {key!r} names {len(tids)} tokens at level {level} "
                                 f"(one per source): {sorted(tids)}")
            out.append(tids[0] if tids else None)
        return pa.array(out, pa.uint64())

    con.create_function("bb_token_of_udf", bb_token_of, ["VARCHAR", "VARCHAR"], "UBIGINT",
                        type="arrow", null_handling="special", side_effects=False)
    con.execute("CREATE OR REPLACE TEMP MACRO token_of(_level, _key) AS bb_token_of_udf(_level, _key)")


class DomainStateLookup(_Touches):
    """Point lookup of `(protein_uid, library) -> domain_state` (`measured`, `inferred`, `none`, `not scanned`)
    over the release's `l1_domains` and annotated stages' `protein_seq` footer statistics (card C-38b, AGENTS §4.4).

    `l1_domains` and `protein_seq` are both sorted by `protein_uid` with min/max statistics per row group. For a
    `(protein_uid, library)` pair, candidate row groups in `library`'s `l1_domains` files are bisected first; only
    proteins with no row in `l1_domains` for `library` then bisect the `protein_seq` files of the stages annotated
    for `library` (reading `protein_uid` alone, never `seq`), so called stages' `protein_seq` files are never opened.
    """

    _STATE_NAMES = {3: "measured", 2: "inferred", 1: "none", 0: "not scanned"}

    def __init__(self, domain_files: list[tuple[Path, str]], annotated_protein_files: dict[str, list[Path]],
                 cache_row_groups: int = 16,
                 round_domain_files: list[tuple[Path, str]] = (),
                 round_coverage_files: list[tuple[Path, str]] = ()):
        self.cache_row_groups = cache_row_groups
        self.row_groups_read = 0
        self._cache: OrderedDict = OrderedDict()
        self._lock = threading.Lock()
        self._touches_init()

        file_index: dict[Path, int] = {}
        self.files: list[Path] = []
        for p, _ in (*domain_files, *round_domain_files, *round_coverage_files):
            path = Path(p)
            if path not in file_index:
                file_index[path] = len(self.files)
                self.files.append(path)
        for lib in sorted(annotated_protein_files):
            for p in annotated_protein_files[lib]:
                path = Path(p)
                if path not in file_index:
                    file_index[path] = len(self.files)
                    self.files.append(path)
        self.files_hit = [0] * len(self.files)
        self._metadata = [pq.read_metadata(p) for p in self.files]
        self._has_inferred = [
            "inferred_from" in {md.schema.column(i).path for i in range(md.num_columns)}
            for md in self._metadata
        ]
        self._where: list[tuple[int, int, tuple[str, ...]]] = []  # rg_id -> (fi, g, columns)
        file_rgs: dict[tuple[int, str], tuple[list, list, list[int]]] = {}

        def index_file(fi: int, kind: str) -> tuple[list, list, list[int]]:
            hit = file_rgs.get((fi, kind))
            if hit is not None:
                return hit
            md = self._metadata[fi]
            leaf = {md.schema.column(i).path: i for i in range(md.num_columns)}["protein_uid"]
            if kind == "dom":
                cols = ("protein_uid", "inferred_from") if self._has_inferred[fi] else ("protein_uid",)
            elif kind == "rcov":
                cols = ("protein_uid", "n_rows")
            else:
                cols = ("protein_uid",)
            kmins, kmaxs, rg_ids = [], [], []
            for g in range(md.num_row_groups):
                rg = md.row_group(g)
                if rg.num_rows == 0:
                    continue
                st = rg.column(leaf).statistics
                if st is None or not st.has_min_max:
                    raise ValueError(f"{self.files[fi]}: row group {g} has no min/max statistics on protein_uid (LY-03)")
                rg_id = len(self._where)
                self._where.append((fi, g, cols))
                kmins.append(st.min)
                kmaxs.append(st.max)
                rg_ids.append(rg_id)
            res = (kmins, kmaxs, rg_ids)
            file_rgs[(fi, kind)] = res
            return res

        self._dom_by_lib: dict[str, list[tuple[list, list, list[int]]]] = {}
        for p, lib in domain_files:
            r = index_file(file_index[Path(p)], "dom")
            if r[2]:
                self._dom_by_lib.setdefault(lib, []).append(r)
        self._rdom_by_lib: dict[str, list[tuple[list, list, list[int]]]] = {}
        for p, lib in round_domain_files:
            r = index_file(file_index[Path(p)], "rdom")
            if r[2]:
                self._rdom_by_lib.setdefault(lib, []).append(r)
        self._rcov_by_lib: dict[str, list[tuple[list, list, list[int]]]] = {}
        for p, lib in round_coverage_files:
            r = index_file(file_index[Path(p)], "rcov")
            if r[2]:
                self._rcov_by_lib.setdefault(lib, []).append(r)
        self._prot_by_lib: dict[str, list[tuple[list, list, list[int]]]] = {}
        for lib in sorted(annotated_protein_files):
            seen_fi: set[int] = set()
            for p in annotated_protein_files[lib]:
                fi = file_index[Path(p)]
                if fi in seen_fi:
                    continue
                seen_fi.add(fi)
                r = index_file(fi, "prot")
                if r[2]:
                    self._prot_by_lib.setdefault(lib, []).append(r)
        self.row_groups_total = len(self._where)

    @staticmethod
    def _candidates(entries: list[tuple[list, list, list[int]]], puid: bytes) -> list[int]:
        out: list[int] = []
        for kmins, kmaxs, rg_ids in entries:
            idx = bisect.bisect_left(kmaxs, puid)
            while idx < len(kmins) and kmins[idx] <= puid:
                out.append(rg_ids[idx])
                idx += 1
        return out

    def _decoded(self, rg_id: int) -> pa.Table:
        fi, g, cols = self._where[rg_id]
        hit = self._cache.pop(rg_id, None)
        if hit is not None:
            self._cache[rg_id] = hit
            self._touch(rg_id, fi, False)
            return hit
        t = pq.ParquetFile(self.files[fi], metadata=self._metadata[fi]).read_row_group(g, columns=list(cols))
        self.row_groups_read += 1
        self.files_hit[fi] += 1
        self._touch(rg_id, fi, True)
        if self.cache_row_groups > 0:
            self._cache[rg_id] = t
            if len(self._cache) > self.cache_row_groups:
                self._cache.popitem(last=False)
        return t

    def states(self, pairs) -> dict[tuple[bytes, str], str]:
        """`{(protein_uid, library): state}` for each distinct pair in `pairs`; each candidate row group is read at
        most once per call."""
        unique = list(dict.fromkeys(pairs))
        rank: dict[tuple[bytes, str], int] = {pair: 0 for pair in unique}
        dom_need: dict[int, list[tuple[bytes, str]]] = {}
        for puid, lib in unique:
            for rg_id in self._candidates(self._dom_by_lib.get(lib, ()), puid):
                dom_need.setdefault(rg_id, []).append((puid, lib))
        with self._lock:
            for rg_id in sorted(dom_need):
                t = self._decoded(rg_id)
                want_uids = sorted({pu for pu, _ in dom_need[rg_id]})
                hit = t.filter(pc.is_in(t.column("protein_uid"), value_set=pa.array(want_uids, pa.binary(16))))
                if hit.num_rows == 0:
                    continue
                pu_col = hit.column("protein_uid").to_pylist()
                if "inferred_from" in hit.column_names:
                    inf_col = hit.column("inferred_from").to_pylist()
                    best: dict[bytes, int] = {}
                    for pu, inf in zip(pu_col, inf_col):
                        r = 3 if inf is None else 2
                        if r > best.get(pu, 0):
                            best[pu] = r
                else:
                    best = {pu: 3 for pu in set(pu_col)}
                for pu, lib in dom_need[rg_id]:
                    r = best.get(pu, 0)
                    if r > rank[(pu, lib)]:
                        rank[(pu, lib)] = r
            # Card C-38g: check merged release round_coverage (gives both measured [n_rows>0] and none [n_rows==0]
            # in O(1) = 1 row group); fall back to round_domains only if round_coverage is absent for that library
            rcov_need: dict[int, list[tuple[bytes, str]]] = {}
            rdom_need: dict[int, list[tuple[bytes, str]]] = {}
            for puid, lib in unique:
                if rank[(puid, lib)] < 3:
                    if lib in self._rcov_by_lib:
                        for rg_id in self._candidates(self._rcov_by_lib[lib], puid):
                            rcov_need.setdefault(rg_id, []).append((puid, lib))
                    elif lib in self._rdom_by_lib:
                        for rg_id in self._candidates(self._rdom_by_lib[lib], puid):
                            rdom_need.setdefault(rg_id, []).append((puid, lib))
            for rg_id in sorted(rcov_need):
                t = self._decoded(rg_id)
                want_uids = sorted({pu for pu, _ in rcov_need[rg_id]})
                hit = t.filter(pc.is_in(t.column("protein_uid"), value_set=pa.array(want_uids, pa.binary(16))))
                if hit.num_rows == 0:
                    continue
                best_r: dict[bytes, int] = {}
                for pu, nr in zip(hit.column("protein_uid").to_pylist(), hit.column("n_rows").to_pylist()):
                    r = 3 if nr > 0 else 1
                    if r > best_r.get(pu, 0):
                        best_r[pu] = r
                for pu, lib in rcov_need[rg_id]:
                    r = best_r.get(pu, 0)
                    if r > rank[(pu, lib)]:
                        rank[(pu, lib)] = r
            for rg_id in sorted(rdom_need):
                t = self._decoded(rg_id)
                want_uids = sorted({pu for pu, _ in rdom_need[rg_id]})
                hit = t.filter(pc.is_in(t.column("protein_uid"), value_set=pa.array(want_uids, pa.binary(16))))
                if hit.num_rows == 0:
                    continue
                found = set(hit.column("protein_uid").to_pylist())
                for pu, lib in rdom_need[rg_id]:
                    if pu in found and rank[(pu, lib)] < 3:
                        rank[(pu, lib)] = 3
            prot_need: dict[int, list[tuple[bytes, str]]] = {}
            for puid, lib in unique:
                if rank[(puid, lib)] == 0:
                    for rg_id in self._candidates(self._prot_by_lib.get(lib, ()), puid):
                        prot_need.setdefault(rg_id, []).append((puid, lib))
            for rg_id in sorted(prot_need):
                t = self._decoded(rg_id)
                want_uids = sorted({pu for pu, _ in prot_need[rg_id]})
                hit = t.filter(pc.is_in(t.column("protein_uid"), value_set=pa.array(want_uids, pa.binary(16))))
                if hit.num_rows == 0:
                    continue
                found = set(hit.column("protein_uid").to_pylist())
                for pu, lib in prot_need[rg_id]:
                    if pu in found and rank[(pu, lib)] < 1:
                        rank[(pu, lib)] = 1
        return {pair: self._STATE_NAMES[r] for pair, r in rank.items()}


def _register_domain_state_udf(con: duckdb.DuckDBPyConnection, dom_state: _Lazy) -> None:
    """`domain_state(protein_uid, library)` as a point lookup over `DomainStateLookup` (card C-38b)."""

    def bb_domain_state(puids: pa.Array, libs: pa.Array) -> pa.Array:
        rows = list(zip(puids.to_pylist(), libs.to_pylist()))
        valid = [(pu, lib) for pu, lib in rows if pu is not None and lib is not None]
        got = dom_state.get().states(valid) if valid else {}
        return pa.array([None if (pu is None or lib is None) else got[(pu, lib)] for pu, lib in rows], pa.string())

    con.create_function("bb_domain_state_udf", bb_domain_state, ["BLOB", "VARCHAR"], "VARCHAR",
                        type="arrow", null_handling="special", side_effects=False)
    con.execute("CREATE OR REPLACE TEMP MACRO domain_state(_puid, _lib) AS bb_domain_state_udf(_puid, _lib)")


SEQ_TABLES = ("seq_locator", "contig_index", "contig_occurrence")  # what SeqStore reads


def catalog_release_files(con: duckdb.DuckDBPyConnection, root: Path) -> ReleaseFiles:
    """The release's sequence-store files as the catalog lists them (`catalog_files`, from its manifest),
    under `root`: the sequence functions read only these (card B-28)."""
    info = dict(con.execute("SELECT key, value FROM catalog_info").fetchall())
    rows = con.execute('SELECT path, "table" FROM catalog_files WHERE "table" IN (SELECT unnest(?::VARCHAR[])) '
                       "ORDER BY path", [list(SEQ_TABLES)]).fetchall()
    files = [{"path": p, "table": t, "partitions": classify(p)[1]} for p, t in rows]
    if "stages" in info:
        stages = json.loads(info["stages"])
    else:  # a catalog from before card B-28: the stages its files name
        stages = sorted({f["partitions"]["stage"] for f in files if "stage" in f["partitions"]})
    rel = info["release_id"]
    return ReleaseFiles(root, rel, stages, {"release_id": rel, "stages": stages, "files": files, "artifacts": []})


def _shadow_cold_stage_views(con: duckdb.DuckDBPyConnection, built: Path) -> None:
    """Card A-35: when a release's catalog was built before one of its stages was cold-tiered (or while a stage was
    cold-tiered and later restored via `bio-box stage restore`), shadow any stored `COLD_STAGE_TABLES` view whose
    resolved paths under `built` differ from the stored view SQL with a temporary view over
    `resolve_stage_file(built, path)`."""
    rows = con.execute('SELECT path, "table" FROM catalog_files ORDER BY path').fetchall()
    if not rows:
        return
    stored = dict(con.execute("SELECT view_name, sql FROM duckdb_views() WHERE NOT temporary").fetchall())
    by_table: dict[str, list[tuple[str, str, tuple[str, ...]]]] = {}
    for rel_p, tbl in rows:
        if tbl not in COLD_STAGE_TABLES:
            continue
        cls = classify(rel_p)
        ks = tuple(cls[1]) if cls is not None else ()
        by_table.setdefault(tbl, []).append((rel_p, str(resolve_stage_file(built, rel_p)), ks))
    for tbl, entries in sorted(by_table.items()):
        vsql_stored = stored.get(tbl)
        if vsql_stored is None or all(_sql_str(disk_p) in vsql_stored for _, disk_p, _ in entries):
            continue
        widest_t: dict[tuple[str, ...], int] = {}
        for _, disk_p, ks in entries:
            ncols = compatible_columns(pq.read_schema(disk_p), TABLES[tbl].schema) or len(TABLES[tbl].schema)
            widest_t[ks] = max(widest_t.get(ks, 0), ncols)
        ordered_files = [(disk_p, ks) for _, disk_p, ks in sorted(entries)]
        sql = _view_sql(TABLES[tbl], ordered_files, widest_t)
        con.execute("CREATE OR REPLACE TEMP VIEW" + sql.removeprefix("CREATE VIEW"))


def _shadow_partial_labels(con: duckdb.DuckDBPyConnection, built: Path) -> None:
    """Card W-36: when the catalog's release has `contig_label` files for some of its stages and not for others
    (`unlabelled_stages`, from `catalog_files` and the stages in `catalog_info`), shadow the stored `contig_label`
    view on this connection with a temporary view of the same name over the label files and those stages'
    `contig_occurrence` files (`label_view_sql` with `fallback`): the view `generate_catalog` stores since the card.
    A catalog built before it held the label files only, so the other stages' contigs had no label. Nothing is
    created for a release whose stages are all labelled or none is (card W-18), nor for a catalog without stages."""
    info = dict(con.execute("SELECT key, value FROM catalog_info").fetchall())
    if "stages" not in info:
        return
    rows = con.execute("""SELECT path, "table" FROM catalog_files WHERE "table" IN ('contig_label', 'contig_occurrence')
                          ORDER BY path""").fetchall()
    man = {"stages": json.loads(info["stages"]),
           "files": [{"path": p, "table": t, "partitions": classify(p)[1]} for p, t in rows]}
    if not unlabelled_stages(man):
        return
    labels = [f for f in man["files"] if f["table"] == "contig_label"]
    sql = label_view_sql(sorted(str(built / f["path"]) for f in labels),
                         len({f["partitions"].get("stage") for f in labels}),
                         [str(built / p) for p in _label_fallback(man)])
    con.execute("CREATE OR REPLACE TEMP VIEW" + sql.removeprefix("CREATE VIEW"))


def seq_reader(con: duckdb.DuckDBPyConnection):
    """The SeqStore behind a connection's sequence functions, for its LY-06 counters."""
    return _READERS.get(id(con))


def open_catalog(path: Path, local_dir: Path | None = None, threads: int | None = None,
                 memory_limit: str | None = None, temp_directory: Path | None = None,
                 root: Path | None = None, cache_blocks: int = 64, runs=(),
                 pack: Path | None = None) -> duckdb.DuckDBPyConnection:
    """Open read-only, optionally from a copy on local disk (never open a DuckDB file over NFS).

    The catalog file is attached read-only, under its file name without `.duckdb` (the name a plain
    `duckdb.connect` gives it), to a DuckDB instance of this connection's own, and made the default
    database (card B-34; module docstring). `threads`, `memory_limit` and `temp_directory` configure that
    instance. DuckDB spills into `temp_directory`, by default a directory of this process under the system
    temporary directory, never a path under the data root or beside the catalog file (card W-18, W-03's rule:
    a reader may not be able to write the root, and one who can must not write into it).

    Registers the Python functions of `PY_FUNCTIONS` over the store under `root` (default: the root the
    catalog was built from, in `catalog_info`), with an LRU of `cache_blocks` decoded blocks per shard, and
    shadows the stored stand-ins and the lookup macros with them. Sets the join filter to the row groups of
    the release's largest table (`set_join_key_filter`, card B-27).

    `runs` (search run directories) and `pack` (the release's search pack directory), both outside the data
    root (card W-03), are given to `attach_search`.
    """
    path = Path(path)
    if local_dir is not None:
        local = Path(local_dir) / path.name
        local.parent.mkdir(parents=True, exist_ok=True)
        if not local.exists() or local.stat().st_size != path.stat().st_size or local.stat().st_mtime < path.stat().st_mtime:
            tmp = local.with_name(f".{local.name}.tmp-{os.getpid()}")
            shutil.copyfile(path, tmp)
            os.replace(tmp, local)
        path = local
    spill = temp_directory if temp_directory is not None else Path(tempfile.gettempdir()) / f"biobox-duckdb-{os.getpid()}"
    config = {"temp_directory": str(spill)}
    if threads is not None:
        config["threads"] = threads
    if memory_limit is not None:
        config["memory_limit"] = memory_limit
    con = duckdb.connect(":memory:", config=config)  # a new instance: its functions are this connection's
    name = '"' + path.name.removesuffix(".duckdb").replace('"', '""') + '"'
    try:
        con.execute(f"ATTACH {_sql_str(str(path))} AS {name} (READ_ONLY)")
        con.execute(f"USE {name}")
        built = Path(con.execute("SELECT value FROM catalog_info WHERE key = 'root'").fetchall()[0][0])
        rel = con.execute("SELECT value FROM catalog_info WHERE key = 'release_id'").fetchall()[0][0]
        check_root = Path(root) if root is not None else built
        if is_archived(check_root, rel):
            raise ValueError(archived_error(check_root, rel))
        if built != check_root and is_archived(built, rel):
            raise ValueError(archived_error(built, rel))
    except BaseException:
        con.close()
        raise
    if root is None:
        root = built
    # keys from a joined table prune to the row groups that hold them (card B-27; set_join_key_filter)
    (largest,), = con.execute('SELECT coalesce(max(n), 0)::BIGINT FROM (SELECT sum(row_groups) AS n FROM catalog_files '
                              'GROUP BY "table")').fetchall()
    set_join_key_filter(con, largest)
    from biobox.l0seq.store import SeqStore

    files = catalog_release_files(con, Path(root))
    store = SeqStore(root, files, cache_blocks) if files.table("seq_locator") else None
    _register_seq_udf(con, store)
    _READERS[id(con)] = store
    if store is not None:
        _register_lookup_udf(con, store)
    # the tape tokens and token keys the views read: under the build root, as every view's files (`root`
    # moves the shards only)
    built = Path(con.execute("SELECT value FROM catalog_info WHERE key = 'root'").fetchall()[0][0])
    (n_threads,), = con.execute("SELECT current_setting('threads')::BIGINT").fetchall()
    tapes = _Lazy(lambda files: TapeTokenLookup(files, threads=n_threads), _tape_token_files(con, built))
    _register_tape_udf(con, tapes)
    # The stored macros a catalog may hold in an older form, made again here as temporary macros, which come
    # first in DuckDB's search path (also inside the stored macros): partners_of (card B-38), token_rows
    # (card W-24), the genome objects (card C-21b) and q1_count and q1_genomes (card C-21c). Each comes from the
    # same SQL text `generate_catalog` stores (`partners_of_sql`, `token_rows_sql`, `genome_macro_sql`,
    # `q1_macro_sql`).
    # a catalog built before card B-38 stores a partners_of that calls bb_slot_tokens per contig
    con.execute(partners_of_sql("CREATE OR REPLACE TEMP MACRO"))
    # card W-24: a family lookup on a release built before card B-21 says that its postings are canonical only
    rel = con.execute("SELECT value FROM catalog_info WHERE key = 'release_id'").fetchall()[0][0]
    _register_family_check(con, FamilyPostingsCheck(rel, _tape_token_files(con, built), _posting_files(con, built),
                                                    _domain_files(con, built), tmp=temp_directory))
    # a catalog built before card C-21b has no genome_member, genome_dim, genomes_of or genome_dim_now
    _add_genome_objects(con)
    # a catalog built before card C-38b has no domain_state view
    _add_domain_state_view(con)
    # a catalog of a partly labelled release built before card W-36 stores a contig_label view over the label files
    _shadow_partial_labels(con, built)
    # card A-35: shadow any table view whose stage files were cold-tiered (or restored) after generate_catalog ran
    _shadow_cold_stage_views(con, built)
    # a catalog built before card C-21c has no q1_genomes, and a q1_count whose tier filter reads contig_dim only
    for stmt in q1_macro_sql("CREATE OR REPLACE TEMP MACRO"):
        con.execute(stmt)
    keys = _Lazy(TokenKeyLookup, _token_dict_files(con, built))
    _register_token_udf(con, keys)
    dom_state = _Lazy(
        lambda args: DomainStateLookup(args[0], args[1], round_domain_files=args[2], round_coverage_files=args[3]),
        (
            _domain_files(con, built),
            _annotated_protein_files(con, built),
            _round_table_files(con, built, "round_domains"),
            _round_table_files(con, built, "round_coverage"),
        ),
    )
    _register_domain_state_udf(con, dom_state)
    _LOOKUPS[id(con)] = [("bb_partner_counts", tapes), ("bb_token_of", keys), ("bb_domain_state", dom_state)]
    attach_search(con, runs, pack)
    return con


SEARCH_RUN_FILES = {"search_run": "run.parquet", "search_hit": "hits.parquet", "search_profile": "profiles.parquet",
                    "neighborhoods": "neighborhoods.parquet"}


def _run_label(d: Path) -> str:
    """A run directory's `run` in the search views: the id of its name `run=<run_id>`, else (a directory
    named freely with `bio-box search run --out`) the run id its record holds."""
    if d.name.startswith("run="):
        return d.name.removeprefix("run=")
    return pq.read_table(d / "run.parquet", columns=["run_id"]).column("run_id")[0].as_py().hex()


def attach_search(con: duckdb.DuckDBPyConnection, runs=(), pack: Path | None = None) -> dict[str, int]:
    """Temporary views over closed search runs and the release's pack regions, shadowing the catalog's
    empty views (data_layer_and_tests.md §2B.3). Runs and packs live outside the data root (card W-03) and
    close after the catalog is built, so they are given when the catalog is opened: `runs` is a list of run
    directories (each holds its `run.parquet`; FileNotFoundError otherwise), `pack` the directory of the
    release's search pack (ValueError for a pack of another release). Each run file view carries its run's
    `run` (`_run_label`)."""
    dirs = sorted({Path(d) for d in runs})
    for d in dirs:
        if not (d / "run.parquet").is_file():
            raise FileNotFoundError(f"{d}: not a closed search run (no run.parquet)")
    labels = {d: _run_label(d) for d in dirs}
    counts = {}
    for name, fname in SEARCH_RUN_FILES.items():
        spec = TABLES[name]
        found = [(d / fname, labels[d]) for d in dirs if (d / fname).is_file()]
        counts[name] = len(found)
        if found:
            cols = [f'"{f.name}"' for f in spec.schema] + ['"run"']
            parts = " UNION ALL BY NAME ".join(
                f"SELECT *, {_sql_str(label)} AS \"run\" FROM read_parquet({_sql_str(str(p))}, hive_partitioning = false)"
                for p, label in found)
            con.execute(f"CREATE OR REPLACE TEMP VIEW {name} AS SELECT {', '.join(cols)} FROM ({parts})")
        else:  # same columns with no runs, so queries over `run` bind either way
            cols = [f'CAST(NULL AS {duck_type(f.type)}) AS "{f.name}"' for f in spec.schema]
            con.execute(f"CREATE OR REPLACE TEMP VIEW {name} AS SELECT {', '.join(cols)}, "
                        "CAST(NULL AS VARCHAR) AS \"run\" WHERE false")
    if pack is not None:
        pack = Path(pack)
        man = json.loads((pack / "pack_manifest.json").read_text())
        rel = con.execute("SELECT value FROM catalog_info WHERE key = 'release_id'").fetchall()
        if rel and man["release_id"] != rel[0][0]:
            raise ValueError(f"{pack}: a search pack of release {man['release_id']}, not of the catalog's {rel[0][0]}")
        metas = [pack / m["path"] for m in sorted(man["meta"], key=lambda m: m["path"])]  # the pack's own list
        counts["search_region"] = len(metas)
        if metas:
            files = "[" + ", ".join(_sql_str(str(x)) for x in metas) + "]"
            con.execute(f"CREATE OR REPLACE TEMP VIEW search_region AS SELECT * FROM read_parquet({files}, "
                        "hive_partitioning = false)")
    return counts


# --- LY-06: storage units read per query -------------------------------------


def profile_query(con: duckdb.DuckDBPyConnection, sql: str, params: list | None = None,
                  profile_dir: Path | None = None) -> dict:
    """Run `sql` with profiling and return what it read, from DuckDB's own profiler.

    `result` holds the rows and `columns` their names. DuckDB writes its profile into a temporary directory
    under `profile_dir` (default: the system's): a connection with external access disabled may write only
    into its allowed directories (card W-23, `bio-box sql`).

    `scans` has one entry per Parquet scan: files read, row groups scanned and the total the
    scan could have read. `bytes_read` is DuckDB's I/O counter for the query. `bgzf` is what
    the sequence functions read from the shards (blocks decompressed, compressed bytes read,
    bytes decoded), and `index` the row groups their point lookups read from `seq_locator` and
    `contig_index` (`KeyLookup.row_groups_read`; a cache hit counts nothing); both are zero when
    the query reads no sequence. The `tape_tokens` row groups that `bb_partner_counts` reads by point lookup
    (`partners_of`, card B-31) are one more entry of `scans`, with `"lookup": "bb_partner_counts"` and
    `rows_scanned` None, and so are the `token_dict` row groups of `token_of` (`"lookup": "bb_token_of"`,
    card B-34). For these two, `row_groups_scanned` is the distinct row groups the query touched, whether
    the lookup decoded them from the file (`row_groups_read`, decodes) or its row-group cache, which lives
    as long as the connection, served them (`row_groups_cached`), so a query reports the same rows read
    cold or after another query on the connection (card B-35). The lookups `default_digest`, `digest_len`
    and `contig_len_of` of `open_catalog` count in `index` (decodes only). Counts, not time, decide
    layouts (LY-06).
    """
    store = seq_reader(con)
    before = store.counters() if store is not None else None

    def index_counts() -> dict[str, int]:
        if store is None:
            return {"locator_row_groups_read": 0, "index_row_groups_read": 0}
        return {"locator_row_groups_read": store.locator.row_groups_read,
                "index_row_groups_read": store.index.row_groups_read}

    index_before = index_counts()
    lookups = _LOOKUPS.get(id(con), [])

    def lookup_mark(lazy) -> tuple[int, int]:  # (stamp, decodes) before the query; a lookup built by it starts at 0
        t = lazy.peek()
        return (0, 0) if t is None else (t.stamp, t.row_groups_read)

    lookups_before = [lookup_mark(lazy) for _, lazy in lookups]
    with tempfile.TemporaryDirectory(dir=profile_dir) as d:
        out = Path(d) / "profile.json"
        con.execute("PRAGMA enable_profiling = 'json'")
        con.execute(f"PRAGMA profiling_output = {_sql_str(str(out))}")  # keeps the profile off stdout
        try:
            cur = con.execute(sql, params or [])
            columns = [c[0] for c in cur.description or []]
            result = cur.fetchall()
        finally:
            con.execute("PRAGMA disable_profiling")
        # DuckDB 2.0 writes no profile for some plans (count(*) filtered only on hive keys);
        # callers that count units must use a query that scans (e.g. sum of a column)
        info = json.loads(out.read_text()) if out.exists() else {}
    scans = []

    def walk(node):
        if node.get("type") == "TABLE_SCAN" and "row_groups_scanned" in node:
            extra = node.get("extra_info", {})
            names = extra.get("Filename(s)", "")
            scans.append({
                "files": [n for n in names.split("\n") if n] if isinstance(names, str) else list(names),
                "files_read": int(extra.get("Total Files Read", 0) or 0),
                "row_groups_scanned": node["row_groups_scanned"],
                "row_groups_total": node.get("total_row_groups_to_scan"),
                "rows_scanned": node.get("rows_scanned"),
            })
        for c in node.get("children", []):
            walk(c)

    for op in info.get("operator", []) if isinstance(info.get("operator"), list) else [info]:
        walk(op)
    for c in info.get("children", []):
        walk(c)
    # the point lookups of bb_partner_counts (partners_of, cards B-31, B-38) and of token_of (card B-34) read Parquet
    # outside DuckDB's scans: each is listed as one more scan of its table (`tape_tokens`, `token_dict`), the
    # distinct row groups the query touched (decoded or served by the cache, card B-35) of the files' total
    for (fn, lazy), (mark, n_before) in zip(lookups, lookups_before):
        t = lazy.peek()
        if t is None:
            continue
        touched, decoded = t.touched_since(mark)
        if touched:
            scans.append({
                "files": [str(p) for p in t.files],
                "files_read": len(set(touched.values())),
                "row_groups_scanned": len(touched),
                "row_groups_total": t.row_groups_total,
                "rows_scanned": None,
                "lookup": fn,
                "row_groups_read": t.row_groups_read - n_before,
                "row_groups_cached": len(touched.keys() - decoded),
            })
    bgzf =({k: v - before[k] for k, v in store.counters().items()} if store is not None
            else {"blocks_read": 0, "compressed_bytes_read": 0, "uncompressed_bytes_decoded": 0})
    index = {k: v - index_before[k] for k, v in index_counts().items()}
    return {"result": result, "columns": columns, "scans": scans, "bytes_read": info.get("io", {}).get("total_bytes_read"), "bgzf": bgzf,
            "index": index}
