"""Ring R0: static checks on the schema and operation registries (TEST_ARCHITECTURE §8)."""

from __future__ import annotations

import re
from pathlib import Path

import pyarrow as pa
import pytest
import yaml

from biobox.ids import KIND
from biobox.registry.schemas import ARTIFACTS, SHA256, TABLES, UID

pytestmark = pytest.mark.r0

ROOT = Path(__file__).resolve().parents[2]
REG = ROOT / "tests" / "registry"
PLAN_DOCS = [
    ROOT / "docs" / "archive" / "PLAN.md",
    ROOT / "docs" / "archive" / "STAGES.md",
    ROOT / "planning" / "data_layer_and_tests.md",
    ROOT / "planning" / "search" / "SEARCH_PLAN.md",
    ROOT / "planning" / "tests" / "TEST_ARCHITECTURE.md",
]
TEST_ID = re.compile(r"\b(?:[CLRADGKS]-\d{2}[a-z]?|LY-\d{2}|Q[1-8]|B[1-6]|B-NULL|B-SIM)\b")


def _load(name: str) -> dict:
    return yaml.safe_load((REG / name).read_text())


OPS = _load("operations.yaml")
PENDING = _load("pending_tables.yaml")["pending"]
REL = _load("relations.yaml")


# AGENTS §3.3: an ordinal is never a key. Card B-17 removed the last table keyed by one (slot_protein),
# so no table may have one in its primary key.
ORDINAL_COLUMNS = {"ordinal", "slot_ordinal", "anchor_ordinal", "partner_ordinal"}
LEGACY_ORDINAL_KEYS: set[str] = set()
# card B-17 (TASKS.md §2): the legacy columns removed from each fact table
REMOVED_COLUMNS = {
    "protein_occurrence": {"slot_ordinal", "genome_uid", "tax_order", "is_species_rep", "tier", "assembly_quality"},
    "contig_tapes": {"tax_order_bucket", "genome_uid", "tier", "assembly_quality"},
    "igr": {"left_slot", "right_slot"},
    "search_region": {"left_slot", "right_slot"},
}
# AGENTS §3.6, DEC-20: attributes that change without the sequence live only in the dimension tables
# (genome_input holds the gene caller's inputs, among them the assembly quality it was given); card C-21b
# (DEC-27) adds the second dimension table AGENTS §3.6 names, genome_dim
DIMENSION_COLUMNS = {"tier": {"contig_dim", "genome_dim"}, "tax_order": {"contig_dim", "genome_dim"},
                     "tax_order_bucket": set(), "is_species_rep": {"contig_dim", "genome_dim"},
                     "assembly_quality": {"contig_dim", "genome_dim", "genome_input"}}


def _documented_test_ids() -> set[str]:
    ids: set[str] = set()
    for doc in PLAN_DOCS:
        ids.update(TEST_ID.findall(doc.read_text()))
    return ids


# --- schema registry -------------------------------------------------------


@pytest.mark.parametrize("name", sorted(TABLES))
def test_keys_exist_and_are_not_nullable(name):
    spec = TABLES[name]
    cols = {f.name: f for f in spec.schema}
    for col in spec.primary_key:
        if col in spec.partition_keys:
            continue  # comes from the path; never null
        assert col in cols, f"{name}: primary key column {col} missing"
        assert not cols[col].nullable, f"{name}: primary key column {col} is nullable"
    for col in spec.sort_key:
        assert col in cols, f"{name}: sort key column {col} missing"


@pytest.mark.parametrize("name", sorted(TABLES))
def test_partition_keys_are_path_only(name):
    spec = TABLES[name]
    overlap = set(spec.partition_keys) & set(spec.schema.names)
    assert not overlap, f"{name}: partition keys duplicated as file columns: {overlap}"


@pytest.mark.parametrize("name", sorted(TABLES))
def test_uid_and_digest_widths(name):
    # LY-01 / F-02: UIDs are 16-byte BLAKE3, digests 32-byte sha256; never integers.
    for f in TABLES[name].schema:
        if f.name.endswith("_uid") or f.name in {"member_of", "pack_id", "run_id"}:
            if f.name == "source_uid":
                assert f.type == pa.uint64(), f"{name}.{f.name} must be uint64 (data_layer §2)"
            else:
                assert f.type == UID, f"{name}.{f.name} must be binary(16), got {f.type}"
        if f.name.endswith("_digest") and f.name != "runtime_image_digest" and f.name != "test_image_digest":
            assert f.type == SHA256, f"{name}.{f.name} must be binary(32), got {f.type}"


@pytest.mark.parametrize("name", sorted(TABLES))
def test_enums_refer_to_string_or_int_columns(name):
    spec = TABLES[name]
    for col, values in spec.enums.items():
        assert col in spec.schema.names, f"{name}: enum on missing column {col}"
        assert values and len(set(values)) == len(values), f"{name}.{col}: empty or duplicate enum values"


def test_small_ok_tables_match_ly04_list():
    # TEST_ARCHITECTURE LY-04 names these metadata tables; anything else small_ok must be a waived kind.
    # tape_version_def: declared small_ok in planning/tasks/TASKS.md §2 (card B-03); release_def: one row per
    # stage of a release, written once like tape_version_def (card B-25); release_round: one row per round of
    # a release, written once beside release_def (card C-38e, DEC-54)
    named = {"l0_manifest", "seq_locator", "id_history", "ledger", "tape_version_def", "release_def", "release_round"}
    waived_kinds = {"search", "tests"}
    for name, spec in TABLES.items():
        if spec.small_ok:
            assert name in named or spec.layer in waived_kinds, f"{name}: small_ok without an LY-04 waiver"


def test_locations_are_unambiguous():
    # the manifest builder classifies files by location (O-CATALOG, LY-10);
    # co-located non-manifest artifacts (e.g. archived/release=<R>.json and archived/stage=<S>.json, cards C-54, A-35)
    # are permitted only when both are non-manifest, non-single-file ARTIFACTS with identical partition_keys and
    # mutually disjoint filename patterns.
    from biobox.catalog import classify_artifact

    placed = {n: s.location for n, s in TABLES.items() if s.location}
    placed |= {n: a.location for n, a in ARTIFACTS.items()}
    assert not set(TABLES) & set(ARTIFACTS)

    sample_fnames = {
        "release_archived": ("release=rS0.1.json", "release=r26.12.1.json"),
        "stage_archived": ("stage=S1.json", "stage=V0.json"),
    }
    for name, loc in placed.items():
        assert not loc.startswith("/") and ".." not in loc, f"{name}: location must be root-relative"
        if loc.endswith(".parquet"):
            assert not TABLES[name].partition_keys, f"{name}: a single-file location cannot have partitions"
        for other, oloc in placed.items():
            if other == name:
                continue
            if loc == oloc and name in ARTIFACTS and other in ARTIFACTS:
                a, b = ARTIFACTS[name], ARTIFACTS[other]
                assert not a.in_manifest and not b.in_manifest, f"{name} and {other}: co-located manifest artifacts"
                assert not a.single_file and not b.single_file, f"{name} and {other}: co-located single_file artifacts"
                assert a.partition_keys == b.partition_keys, f"{name} and {other}: co-located partition_keys differ"
                assert a.pattern != b.pattern, f"{name} and {other}: co-located patterns are identical"
                a_full = [re.compile(a.pattern + re.escape(s)) for s in ("",) + a.companions]
                b_full = [re.compile(b.pattern + re.escape(s)) for s in ("",) + b.companions]
                assert name in sample_fnames and other in sample_fnames, (
                    f"{name} and {other}: add representative filenames to prove pattern disjointness"
                )
                for fn in sample_fnames[name]:
                    assert any(rx.fullmatch(fn) for rx in a_full), f"{name} pattern did not match {fn}"
                    assert not any(rx.fullmatch(fn) for rx in b_full), f"{name} sample {fn} also matched {other}"
                continue
            assert not (oloc + "/").startswith(loc.removesuffix(".parquet") + "/"), f"{name} and {other} overlap"

    assert classify_artifact("archived/release=rS0.1.json") == (ARTIFACTS["release_archived"], {}, "")
    assert classify_artifact("archived/stage=S1.json") == (ARTIFACTS["stage_archived"], {}, "")


def test_no_primary_key_holds_an_ordinal_outside_the_legacy_set():
    # AGENTS §3.3, DEC-18: features are keyed by feature_uid; a tape position is valid in one tape_version only
    keyed = {n for n, s in TABLES.items() if ORDINAL_COLUMNS & set(s.primary_key)}
    assert keyed - LEGACY_ORDINAL_KEYS == set(), f"ordinal in a new primary key: {sorted(keyed - LEGACY_ORDINAL_KEYS)}"
    assert LEGACY_ORDINAL_KEYS - keyed == set(), (
        f"no longer keyed by an ordinal, remove from LEGACY_ORDINAL_KEYS: {sorted(LEGACY_ORDINAL_KEYS - keyed)}")


def test_phase_b_tables_are_registered():
    # B-03: the six tables of TASKS.md §2; B-17 removed the legacy slot_protein they replace
    new = {"genome_input", "feature", "feature_protein", "contig_dim", "tape_version_def", "token_postings"}
    assert new <= set(TABLES), f"missing: {sorted(new - set(TABLES))}"
    assert "slot_protein" not in TABLES  # card B-17: feature_protein replaces it
    assert "slot_pairs" not in TABLES  # card B-11: pairs are computed from token_postings, never stored (AGENTS §3.5)
    # a replacement table keeps its predecessor's enum domains (protein_occurrence.assembly_quality and
    # slot_protein.edit_type as they were locked before card B-17)
    quality = ("complete", "chromosome", "scaffold", "contig", "mag_hq", "mag_mq", "vOTU", "plasmid")
    assert TABLES["genome_input"].enums["assembly_quality"] == quality
    assert TABLES["contig_dim"].enums["assembly_quality"] == quality
    assert TABLES["feature_protein"].enums["edit_type"] == ("none", "frameshift", "selenocysteine", "pyrrolysine",
                                                            "intron")
    assert TABLES["feature"].enums["kind"] == tuple(sorted(KIND.values()))
    assert TABLES["contig_dim"].schema.field("assembly_quality").nullable
    assert not TABLES["genome_input"].schema.field("assembly_quality").nullable


@pytest.mark.covers("LY-01")
def test_b17_legacy_columns_are_removed():
    # card B-17: no slot ordinal, slot flank or dimension column is left on a fact table
    for name, cols in REMOVED_COLUMNS.items():
        assert cols.isdisjoint(TABLES[name].schema.names), f"{name}: {sorted(cols & set(TABLES[name].schema.names))}"
    for name, spec in TABLES.items():
        assert not {"slot_ordinal", "left_slot", "right_slot"} & set(spec.schema.names), name
        for col, allowed in DIMENSION_COLUMNS.items():
            assert col not in spec.schema.names or name in allowed, f"{name}.{col}: a dimension column on a fact table"
    occ = TABLES["protein_occurrence"]
    assert occ.primary_key == ("feature_uid", "gene_call_version") and not occ.schema.field("feature_uid").nullable
    for name in ("igr", "search_region"):
        for side in ("left", "right"):
            f = TABLES[name].schema.field(f"{side}_feature_uid")
            assert f.type == UID and f.nullable, f"{name}.{side}_feature_uid: null at a linear contig end"
    nb = TABLES["neighborhoods"]
    assert nb.primary_key == ("contig_uid", "anchor_feature_uid", "feature_uid", "policy_hash")


@pytest.mark.covers("C-03")
def test_b17_foreign_keys_name_final_tables_and_no_ordinal():
    # card B-17: the C-03 foreign keys hold only registered tables, resolve no ordinal, and replace slot_protein
    # by the feature tables
    from biobox.contracts import FOREIGN_KEYS

    for child, ccols, parent, pcols in FOREIGN_KEYS:
        for name, cols in ((child, ccols), (parent, pcols)):
            assert name in TABLES, f"foreign key on unknown table {name}"
            spec = TABLES[name]
            assert set(cols) <= set(spec.schema.names) | set(spec.partition_keys), f"{name}{cols}"
            assert not ORDINAL_COLUMNS & set(cols), f"{name}{cols}: an ordinal in a foreign key (AGENTS §3.3)"
    edges = {(c, p) for c, _, p, _ in FOREIGN_KEYS}
    assert {("feature", "contig_index"), ("feature_protein", "feature"), ("feature_protein", "protein_seq"),
            ("protein_occurrence", "feature_protein")} <= edges


@pytest.mark.covers("C-01", "LY-09")
def test_c21b_genome_dim_is_registered_and_n_genomes_is_appended_nullable():
    # card C-21b (DEC-27; design note planning/design/C-21_shared_contigs.md §2a, §3)
    g = TABLES["genome_dim"]
    assert (g.location, g.layer, g.partition_keys) == ("dim/genome_dim", "dim", ("release",))
    assert (g.primary_key, g.sort_key, g.small_ok) == (("genome_uid", "release"), ("genome_uid",), False)
    assert g.schema.names == ["genome_uid", "n_contigs", "genome_len", "kind", "genetic_code", "assembly_quality",
                              "tier", "tax_order", "is_species_rep"]
    assert g.enums["kind"] == TABLES["genome_input"].enums["kind"]
    assert g.enums["assembly_quality"] == TABLES["genome_input"].enums["assembly_quality"]
    d = TABLES["contig_dim"].schema
    assert d.names[-1] == "n_genomes" and d.field("n_genomes").nullable and d.field("n_genomes").type == pa.uint32()
    assert d.names[:-1] == ["contig_uid", "genome_uid", "contig_len", "is_circular", "tier", "assembly_quality",
                            "tax_order", "is_species_rep"]


def test_tape_tables_are_partitioned_by_tape_version():
    # card B-07, TASKS.md §2: the tape version replaces gene_call_version in the tape partitions; its
    # definition is a directory per version, so a new version never rewrites a file (AGENTS §3.10)
    t = TABLES["contig_tapes"]
    assert (t.partition_keys, t.primary_key, t.sort_key) == (("tape_version", "stage"), ("contig_uid", "tape_version"),
                                                             ("contig_uid",))
    assert t.schema.names[-1] == "feature_uids" and t.list_columns[-1] == "feature_uids"
    assert t.schema.field("feature_uids").type == pa.list_(UID) and not t.schema.field("feature_uids").nullable
    assert t.schema.field("protein_uids").type.value_field.nullable  # a non-CDS slot has no protein
    k = TABLES["tape_tokens"]
    assert (k.partition_keys, k.primary_key) == (("tape_version", "release"), ("contig_uid", "tape_version", "release"))
    d = TABLES["tape_version_def"]
    assert (d.location, d.partition_keys, d.schema.names) == ("l3/tape_version_def", ("tape_version",), ["producer"])
    assert (d.primary_key, d.sort_key, d.small_ok) == (("tape_version", "producer"), ("producer",), True)


def test_c08_version_partitions_are_registered():
    from biobox.provenance import VERSION_PARTITION

    for name, key in VERSION_PARTITION.items():
        assert name in TABLES, f"{name}: provenance partition for an unregistered table"
        assert key in TABLES[name].partition_keys, f"{name}: provenance partition {key} is not a partition key"
    # card B-17: the final tables, slot_protein replaced by the feature tables
    assert (VERSION_PARTITION.get("feature"), VERSION_PARTITION.get("feature_protein")) == ("producer", "gene_call_version")


def test_specified_and_pending_are_disjoint():
    both = set(TABLES) & set(PENDING)
    assert not both, f"tables both specified and pending: {both}"


# --- operation registry ----------------------------------------------------


def test_every_operation_is_complete():
    for op, entry in OPS["operations"].items():
        for key in ("summary", "inputs", "outputs", "oracle", "mrs", "tests"):
            assert entry.get(key), f"{op}: missing {key}"


def test_operation_tables_are_known():
    known = set(TABLES) | set(ARTIFACTS) | set(PENDING) | set(OPS["external"])
    for op, entry in OPS["operations"].items():
        for t in entry["inputs"] + entry["outputs"]:
            assert t in known, f"{op}: unknown table or artifact {t}"


def test_operation_mrs_exist_and_every_mr_is_used():
    defined = set(REL["mrs"])
    used: set[str] = set()
    for op, entry in OPS["operations"].items():
        for mr in entry["mrs"]:
            assert mr in defined, f"{op}: unknown relation {mr}"
            used.add(mr)
    assert defined - used == set(), f"relations used by no operation: {sorted(defined - used)}"


def test_operation_tests_are_documented():
    documented = _documented_test_ids()
    for op, entry in OPS["operations"].items():
        for t in entry["tests"]:
            if t != "NEW":
                assert t in documented, f"{op}: test {t} is not defined in the plan docs"


def test_s1_failures_have_a_real_test():
    documented = _documented_test_ids() | set(REL["mrs"])
    for fid, f in REL["failures"].items():
        real = [t for t in f["caught_by"] if t != "NEW"]
        for t in real:
            assert t in documented, f"{fid}: {t} is not defined"
        if f["severity"] == "S1":
            assert real, f"{fid}: S1 failure with no defined test"


def test_ly09_registry_evolves_compatibly():
    import json

    from biobox.registry.schemas import evolution_problems, schema_lock

    locked = json.loads((REG / "schema_lock.json").read_text())
    assert evolution_problems(locked) == []
    assert locked == schema_lock(), "registry changed compatibly: run scripts/update_schema_lock.py"


def test_ly09_rule_rejects_breaking_changes():
    from biobox.registry.schemas import evolution_problems

    locked = {"t": [["a", "int64", False], ["b", "string", False]]}
    assert evolution_problems(locked, {"t": locked["t"] + [["c", "string", True]]}) == []
    assert evolution_problems(locked, {"t": locked["t"] + [["c", "string", False]]})
    assert evolution_problems(locked, {"t": [["a", "int32", False], ["b", "string", False]]})
    assert evolution_problems(locked, {"t": [["b", "string", False], ["a", "int64", False]]})
    assert evolution_problems(locked, {"t": locked["t"][:1]})
    assert evolution_problems(locked, {})


def test_gate_ids_are_documented():
    from biobox.gate import load_gates

    documented = _documented_test_ids()
    for stage, g in load_gates(REG / "gates.yaml").items():
        for t in g["B"] + g["W"]:
            assert t in documented, f"gates.yaml {stage}: {t} is not defined in the plan docs"
        assert set(g["rings"]) <= {"R0", "R1", "R2", "R3", "R4", "R5"}


def test_operations_match_test_architecture():
    doc = (ROOT / "planning" / "tests" / "TEST_ARCHITECTURE.md").read_text()
    in_doc = set(re.findall(r"^\| (O-[A-Z]+) \|", doc, flags=re.M))
    assert in_doc == set(OPS["operations"]), (
        f"registry vs TEST_ARCHITECTURE §2: only in doc {in_doc - set(OPS['operations'])}, "
        f"only in registry {set(OPS['operations']) - in_doc}"
    )
