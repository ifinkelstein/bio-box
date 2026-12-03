"""Ring R1, card E-18 (DEC-102): the CRISPR-Cas example's four "no Cas1, Cas2 or Cas3 in a transposon-associated
type I-F locus" invariants are evaluated on the co-directional gene cluster that holds the Cas7f, not on the whole
window.

Constructed truth (AGENTS §5.6): small synthetic catalogs, as DuckDB tables in the shapes the example's SQL reads
(`l1_domains`, `neighborhoods`, `search_run`, `search_hit`, `genome_input`, `protein_occurrence`, and
`contig_dim_now()`), on which `sql/checks.sql` (gene windows of the runs) and `sql/checks_bp.sql` (base-pair
windows from coordinates) are run unchanged. Each catalog is laid out by hand and its expected values are stated
beside it, not computed by the SQL under test. The gene windows are built here as `nbr` builds them (10 genes on
each side; on a circular contig each gene once, the shorter way round, forward on a tie), with the tape's
coordinates. Pure DuckDB: no MinCED, MMseqs2 or hmmsearch (it runs on GitHub Actions).

The cluster (card E-18): the maximal run of consecutive genes of the contig, on the Cas7f's strand, with no gene on
the other strand between them and no gap above 1,000 bp between neighbouring genes (next start minus the previous
genes' greatest end); on a circular contig the run continues across the origin.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import duckdb
import pytest

pytestmark = pytest.mark.covers("E-18")  # ring R1 by its directory (tests/conftest.py)

SQL = Path(__file__).resolve().parents[2] / "examples" / "crispr_cas_neighbourhoods" / "sql"
INVARIANTS = ("tniq_cas7f_loci_with_cas1_cas2_cas3", "cas7f_tniq_loci_with_cas1_cas2_cas3",
              "bp_tniq_cas7f_loci_with_cas1_cas2_cas3", "bp_cas7f_tniq_loci_with_cas1_cas2_cas3")
PFAM = {"tniQ": "PF06527.17", "cas7f": "PF09615.14", "cas5f": "PF09614.14", "cas6f": "PF09618.14",
        "cas8f": "PF09611.14", "cas1": "PF01867.21", "cas2": "PF09827.13", "cas3": "PF21384.1",
        "tnsA": "PF08722.16", "tnsB": "PF27165.1", "tnsC": "PF11426.13", "tniB": "PF05621.16"}
ANCHORS = {"tniQ": ("tniq", "PF06527"), "cas7f": ("cas7f", "PF09615")}
WINDOW = 10


def _uid(*parts) -> bytes:
    return hashlib.md5(":".join(map(str, parts)).encode()).digest()


def lay(start: int, parts: list[tuple]) -> list[tuple]:
    """Genes one after another from `start`: each part is (length, strand, role or None, gap before it)."""
    out, pos = [], start
    for length, strand, role, gap in parts:
        pos += gap
        out.append((pos, pos + length, strand, role))
        pos += length
    return out


def fillers(n: int, first_strand: int) -> list[tuple]:
    """n unannotated genes of 900 bp, 100 bp apart, on alternating strands."""
    return [(900, first_strand * (-1) ** k, None, 100) for k in range(n)]


def windows(name: str, genes: list[tuple], circular: bool) -> list[dict]:
    """The gene-window rows of every TniQ and Cas7f gene of one contig, as `nbr` writes them."""
    genes = sorted(genes)
    n, rows = len(genes), []
    for i, (s, e, strand, role) in enumerate(genes):
        if role not in ANCHORS:
            continue
        run = ANCHORS[role][0]
        for j, (s2, e2, strand2, _) in enumerate(genes):
            if circular:
                d = (j - i) % n
                if d > n / 2:
                    d -= n
            else:
                d = j - i
            if abs(d) > WINDOW:
                continue
            crosses = circular and not 0 <= i + d < n
            rows.append({"run": run, "anchor_feature_uid": _uid(name, s, e, strand),
                         "anchor_protein_uid": _uid("p", name, s, e, strand), "contig_uid": _uid(name),
                         "feature_uid": _uid(name, s2, e2, strand2), "protein_uid": _uid("p", name, s2, e2, strand2),
                         "offset": d, "offset_rel": d * strand, "flags": 2 if crosses else 0,
                         "start": s2, "end": e2, "strand": strand2})
    return rows


def catalog(contigs: list[tuple]) -> duckdb.DuckDBPyConnection:
    """An in-memory catalog of contigs (name, length, circular, genes), each gene (start, end, strand, role)."""
    con = duckdb.connect()
    con.execute("CREATE TABLE protein_occurrence (protein_uid BLOB, contig_uid BLOB, start BIGINT, \"end\" BIGINT, "
                "strand TINYINT, dist_to_contig_end_bp UINTEGER, feature_uid BLOB, gene_call_version VARCHAR, "
                "stage VARCHAR)")
    con.execute("CREATE TABLE l1_domains (protein_uid BLOB, model_acc VARCHAR, seq_bitscore DOUBLE)")
    con.execute("CREATE TABLE contig_dim (contig_uid BLOB, genome_uid BLOB, contig_len BIGINT, is_circular BOOLEAN, "
                "release VARCHAR)")
    con.execute("CREATE TABLE genome_input (contig_uid BLOB, genome_uid BLOB, is_circular BOOLEAN, kind VARCHAR, "
                "stage VARCHAR)")
    con.execute("CREATE TABLE search_run (run VARCHAR, seed_json VARCHAR)")
    con.execute("CREATE TABLE search_hit (run VARCHAR, target_uid BLOB, target_kind VARCHAR, seq_bitscore DOUBLE)")
    con.execute("CREATE TABLE neighborhoods (run VARCHAR, anchor_feature_uid BLOB, anchor_protein_uid BLOB, "
                "contig_uid BLOB, feature_uid BLOB, protein_uid BLOB, \"offset\" SMALLINT, offset_rel SMALLINT, "
                "flags UTINYINT, start BIGINT, \"end\" BIGINT, strand TINYINT)")
    con.execute("CREATE MACRO contig_dim_now() AS TABLE SELECT * FROM contig_dim")
    con.execute("INSERT INTO search_run VALUES ('tniq', '{\"hmm\": \"PF06527\"}'), ('cas7f', '{\"hmm\": \"PF09615\"}')")
    for name, length, circular, genes in contigs:
        c = _uid(name)
        con.execute("INSERT INTO contig_dim VALUES (?, ?, ?, ?, 'rX')", [c, _uid("g", name), length, circular])
        con.execute("INSERT INTO genome_input VALUES (?, ?, ?, 'prokaryote', 'S0')", [c, _uid("g", name), circular])
        for s, e, strand, role in genes:
            p = _uid("p", name, s, e, strand)
            con.execute("INSERT INTO protein_occurrence VALUES (?, ?, ?, ?, ?, 0, ?, 'gv', 'S0')",
                        [p, c, s, e, strand, _uid(name, s, e, strand)])
            if role is not None:
                con.execute("INSERT INTO l1_domains VALUES (?, ?, 100.0)", [p, PFAM[role]])
            if role in ANCHORS:
                con.execute("INSERT INTO search_hit VALUES (?, ?, 'protein', 100.0)", [ANCHORS[role][0], p])
        for r in windows(name, genes, circular):
            con.execute("INSERT INTO neighborhoods VALUES ($run, $anchor_feature_uid, $anchor_protein_uid, "
                        "$contig_uid, $feature_uid, $protein_uid, $offset, $offset_rel, $flags, $start, $end, "
                        "$strand)", r)
    return con


def observe(contigs: list[tuple]) -> dict[str, str]:
    """check_id -> value of both SQL files on the catalog."""
    con = catalog(contigs)
    out = {}
    for f in ("checks.sql", "checks_bp.sql"):
        for cid, value in con.execute((SQL / f).read_text()).fetchall():
            assert cid not in out, cid
            out[cid] = value
    return out


def invariants(contigs: list[tuple]) -> tuple[str, ...]:
    got = observe(contigs)
    return tuple(got[c] for c in INVARIANTS)


ZERO, ONE = ("0",) * 4, ("1",) * 4


def cast(tniq_gap: int = 20, cas1_strand: int | None = None) -> list[tuple]:
    """A transposon-associated type I-F locus as in Peters et al. 2017: tnsA-tnsB-tnsC-tniQ-cas8f/cas5f-cas7f-cas6f,
    all on the + strand (tniQ co-transcribed with the cas genes), 20 bp apart, between unannotated genes on
    alternating strands; with a Cas1 50 bp after cas6f on the strand given, if one is given."""
    core = [(800, 1, "tnsA", 100), (2000, 1, "tnsB", 20), (1700, 1, "tnsC", 20), (1200, 1, "tniQ", 20),
            (1300, 1, "cas5f", tniq_gap), (1050, 1, "cas7f", 20), (560, 1, "cas6f", 20)]
    if cas1_strand is not None:
        core.append((950, cas1_strand, "cas1", 50))
    return lay(1000, fillers(12, -1) + core + fillers(12, -1))


def test_a_cast_locus_without_cas1_cas2_cas3_counts_nothing():
    got = observe([("cast", 40000, False, cast())])
    assert tuple(got[c] for c in INVARIANTS) == ZERO
    # it is a candidate transposon-associated I-F locus in every form (recorded counts, definitions unchanged)
    assert (got["tniq_cas7f_loci"], got["bp_tniq_cas7f_loci"], got["bp_cas7f_tniq_loci"]) == ("1", "1", "1")


def test_a_cast_locus_with_a_cas1_planted_inside_its_cluster_counts_once_in_every_form():
    assert invariants([("cast", 40000, False, cast(cas1_strand=1))]) == ONE


def test_a_cas1_beside_the_cluster_on_the_other_strand_is_not_counted():
    assert invariants([("cast", 40000, False, cast(cas1_strand=-1))]) == ZERO


@pytest.mark.parametrize("gap, want", [(1000, ONE), (1001, ZERO)])
def test_a_gap_above_1000_bp_ends_the_cluster(gap, want):
    """The TniQ is 1,000 bp from the Cas8f/Cas5f gene: one cluster; 1,001 bp: two, so the TniQ is not in the
    Cas7f's cluster and the planted Cas1 (in the Cas7f's) does not count."""
    assert invariants([("cast", 40000, False, cast(tniq_gap=gap, cas1_strand=1))]) == want


# The r26.11.4 locus (DEC-102): IMGPR_plasmid_2751185743_000012, 0-based half-open coordinates of the Cas7f run's
# locus table (a contig cut before its first gene). A complete canonical type I-F system on the - strand (Cas3-Cas2
# fusion, Cas1, Cas7f, Csy2), five genes on the + strand (WYL, AAA, TnsB, TniB), then a TniQ on the - strand, 9 genes
# from the Cas7f. Unannotated genes follow so that the TniQ has its window.
R26114 = [(1, 181, -1, None), (574, 1090, 1, None), (1149, 4482, -1, "cas3"), (4474, 5431, -1, "cas1"),
          (5420, 6083, -1, None), (6079, 7165, -1, "cas7f"), (7157, 8012, -1, "cas5f"), (8008, 9142, -1, None),
          (9241, 10018, 1, None), (10729, 11827, 1, None), (12142, 12895, 1, None), (12891, 14370, 1, "tnsB"),
          (14399, 15173, 1, None), (15214, 16189, 1, "tniB"), (16481, 18308, -1, "tniQ"),
          (18473, 21767, -1, None)] + lay(21767, fillers(10, 1))


def test_the_r26_11_4_arrangement_counts_nothing():
    got = observe([("IMGPR_plasmid_2751185743_000012", 40000, False, R26114)])
    assert tuple(got[c] for c in INVARIANTS) == ZERO
    # still a TniQ locus with a Cas7f in its windows: the recorded counts see it as before
    assert (got["tniq_cas7f_loci"], got["bp_tniq_cas7f_loci"], got["bp_cas7f_tniq_loci"]) == ("1", "1", "1")


def test_a_canonical_if_system_one_gene_from_a_tniq_on_the_same_strand_counts_nothing():
    """Closer than the r26.11.4 locus, so that the TniQ's own gene window holds the Cas1 too: a complete I-F system on
    the - strand, one TnsB gene on the + strand, then a TniQ on the - strand."""
    core = [(560, -1, "cas6f", 100), (1050, -1, "cas7f", 20), (1300, -1, "cas5f", 20), (1300, -1, "cas8f", 20),
            (3300, -1, "cas3", 20), (950, -1, "cas1", 20), (2000, 1, "tnsB", 100), (1200, -1, "tniQ", 100)]
    assert invariants([("adjacent", 40000, False, lay(1000, fillers(12, 1) + core + fillers(12, 1)))]) == ZERO


def test_a_canonical_if_system_without_a_tniq_is_not_a_cast_locus():
    core = [(950, 1, "cas1", 100), (3300, 1, "cas3", 20), (1300, 1, "cas8f", 20), (1300, 1, "cas5f", 20),
            (1050, 1, "cas7f", 20), (560, 1, "cas6f", 20)]
    got = observe([("canonical", 40000, False, lay(1000, fillers(12, -1) + core + fillers(12, -1)))])
    assert tuple(got[c] for c in INVARIANTS) == ZERO
    assert (got["tniq_cas7f_loci"], got["bp_tniq_cas7f_loci"], got["bp_cas7f_tniq_loci"]) == ("0", "0", "0")


# A cluster across the origin of a circular contig of 12,000 bp: cas7f, cas6f and a planted Cas1 just after the
# origin, two genes on the - strand, then tnsA-tnsB-tnsC-tniQ and a Cas8f/Cas5f gene that crosses the origin
# (end > contig length, AGENTS §3.1) and meets the Cas7f with no gap. Every window holds the whole contig.
ORIGIN = [(800, 1900, 1, "cas7f"), (1920, 2500, 1, "cas6f"), (2550, 3500, 1, "cas1"), (4000, 5000, -1, None),
          (5500, 6500, -1, None), (7000, 7800, 1, "tnsA"), (7820, 9800, 1, "tnsB"), (9820, 10480, 1, "tnsC"),
          (10500, 11700, 1, "tniQ"), (11720, 12800, 1, "cas5f")]


def test_the_cluster_continues_across_the_origin_of_a_circular_contig():
    assert invariants([("circle", 12000, True, ORIGIN)]) == ONE


def test_the_same_genes_on_a_linear_contig_are_two_clusters():
    """The same genes with the Cas8f/Cas5f gene cut at the contig end, on a linear contig: the Cas7f's cluster
    (cas7f, cas6f, Cas1) and the TniQ's (tnsA to cas5f) are apart, though every window holds both."""
    linear = ORIGIN[:-1] + [(11720, 11990, 1, "cas5f")]
    got = observe([("line", 12000, False, linear)])
    assert tuple(got[c] for c in INVARIANTS) == ZERO
    assert (got["tniq_cas7f_loci"], got["bp_tniq_cas7f_loci"], got["bp_cas7f_tniq_loci"]) == ("1", "1", "1")


def test_loci_on_several_contigs_are_counted_each_once():
    """The catalogs together: only the planted Cas1 inside a cluster and the circular contig count."""
    got = invariants([("cast", 40000, False, cast()), ("cast1", 40000, False, cast(cas1_strand=1)),
                      ("IMGPR_plasmid_2751185743_000012", 40000, False, R26114), ("circle", 12000, True, ORIGIN)])
    assert got == ("2",) * 4
