"""Ring R1, card R-29 (DEC-108, DEC-109): the code ready for a second Pfam version (`39.0`) beside `38.2`.

One Pfam version per release (DEC-109): `r26.12.1` and `r26.12.2` are `38.2`, `r26.12.3` the first all-`39.0` release.
(1) The C-08 lock of a release names the Pfam version of that release's stages (its `library=` partitions), so a
    producer named `...-pfam-39.0` passes in a `39.0` release and fails in a `38.2` one; a release naming two versions
    of one library fails; the repository's lock (`locked_versions`) still names `38.2`.
(2) Scan and pack estimates take the library version's rate: `39.0` costs `1.574` times `38.2` per residue
    (*measured*, card R-28, wilkcomp02, 2026-12-08, `planning/measurements/2026-12-08_r28_pfam_39.md` §5), so a `39.0`
    scan is sharded, cut and estimated at its own rate; `38.2` and every library without a measured rate as before.
(3) A search resolves a plain library name (`pfam`) to the version of the release it searches, never the newest on
    disk; a versioned name (`pfam-39.0`) and a search without a release resolve as before (card R-06).
Nothing here needs MinCED, MMseqs2, hmmsearch or a Pfam file.
"""

from __future__ import annotations

import dataclasses
import io as _io
from pathlib import Path

import pytest

from biobox import catalog, ledger, profile, provenance
from biobox import stage as bs
from biobox.l1.genecall import GENE_CALL_VERSION as V
from biobox.search import engine, logan, pack, panel

pytestmark = pytest.mark.covers("R-29", "C-08", "C-11", "W-35", "R-06")  # ring R1 by its directory

REPO = Path(__file__).resolve().parents[2]
ARGS2 = "-searchWL 8 -minNR 2 -minRL 23 -maxRL 47 -minSL 26 -maxSL 50"
# R-28's measured ratio of 39.0's scan cost per residue to 38.2's (the measurement note's §5, independent of stage.py)
R28_RATIO = 1.574


def _profile() -> profile.Profile:
    return profile.load(REPO / "profiles" / "wilkcomp02.yaml")


# --- (1) the lock of a release ---------------------------------------------------------------------------------------


def _near_cas(lock: dict, version: str) -> str:
    return f"minced-{lock['minced']}-w8-nr2-r23x47-s26x50-cas1kb-caspfam1-pfam-{version}"


def _manifest(root: Path, lock: dict, producer_version: str, domain_versions: list[str]) -> dict:
    """A release whose stage S0 ran the near-Cas producer of `pfam-<producer_version>` (its partitions and its step's
    ledger) and whose domain files are at `pfam-<v>` for each of `domain_versions` (partitions only: C-08 reads no
    domain file)."""
    p = _near_cas(lock, producer_version)
    step = f"crispr-{p}"
    tv = {"minced": lock["minced"], "java": "25.0.2-internal", "pyarrow": lock["pyarrow"], "minced_args": ARGS2,
          "gene_call_version": V, "domain_library": f"pfam-{producer_version}", "cas_families": "cas-pfam-1",
          "cas_filter": "cas1kb", "overlap_producer": f"minced-{lock['minced']}-w8-nr3-r23x47-s26x50"}
    ledger.write(root, "S0", step, [ledger.row(bytes([k]) * 16, "contig", 1, 1, tools=tv) for k in range(1, 3)])
    files = [{"path": f"l1/feature/producer={p}/stage=S0/part-0.parquet", "table": "feature",
              "partitions": {"producer": p, "stage": "S0"}},
             {"path": f"l1/crispr/producer={p}/stage=S0/part-0.parquet", "table": "l1_crispr",
              "partitions": {"producer": p, "stage": "S0"}},
             {"path": ledger.path(root, "S0", step).relative_to(root).as_posix(), "table": "ledger",
              "partitions": {"stage": "S0", "step": step}}]
    files += [{"path": f"l1/domains/library=pfam-{v}/stage=S0/part-0.parquet", "table": "l1_domains",
               "partitions": {"library": f"pfam-{v}", "stage": "S0"}} for v in domain_versions]
    return {"root": str(root), "release_id": "rX", "stages": ["S0"], "files": files}


def test_the_repositorys_lock_still_names_38_2_and_lists_both_versions():
    """No build, conf or lock switches to 39.0 before r26.12.3 (DEC-109): the lock keeps refdb.yaml's first entry."""
    assert provenance.locked_versions()["pfam"] == "38.2"
    assert [db["version"] for db in provenance.refdb_libraries() if db["name"] == "pfam"] == ["38.2", "39.0"]


@pytest.mark.parametrize("version", ["38.2", "39.0"])
def test_a_release_on_one_version_passes_with_its_producer(tmp_path, version):
    lock = provenance.locked_versions()
    man = _manifest(tmp_path, lock, version, [version])
    assert provenance.release_lock(man)["pfam"] == version
    assert provenance.check_provenance(man) == []
    assert provenance.check_provenance(man, lock) == []


@pytest.mark.parametrize("release_version, producer_version", [("38.2", "39.0"), ("39.0", "38.2")])
def test_a_producer_of_the_other_version_fails_against_its_releases_version(tmp_path, release_version,
                                                                            producer_version):
    lock = provenance.locked_versions()
    probs = provenance.check_provenance(_manifest(tmp_path, lock, producer_version, [release_version]), lock)
    assert probs and all(f"differs from the lock (pfam {release_version})" in p for p in probs), probs
    assert len(probs) == 3, probs  # the step, the feature and the l1_crispr partitions


def test_a_release_naming_two_pfam_versions_fails(tmp_path):
    lock = provenance.locked_versions()
    man = _manifest(tmp_path, lock, "38.2", ["38.2", "39.0"])
    with pytest.raises(ValueError, match="DEC-109"):
        provenance.release_lock(man)
    probs = provenance.check_provenance(man, lock)
    assert any("DEC-109" in p and "38.2" in p and "39.0" in p for p in probs), probs


def test_a_release_at_a_version_refdb_does_not_list_fails(tmp_path):
    lock = provenance.locked_versions()
    man = _manifest(tmp_path, lock, "38.2", ["37.0"])
    probs = provenance.check_provenance(man, lock)
    assert any("pfam 37.0" in p and "refdb.yaml" in p for p in probs), probs


def test_libraries_refdb_does_not_list_are_left_to_the_lock(tmp_path):
    """A test library (`test-1`) or a library name with no version is not a library of the lock: as before."""
    man = {"root": str(tmp_path), "release_id": "rX", "stages": ["S0"],
           "files": [{"path": f"l1/domains/library={x}/stage=S0/part-0.parquet", "table": "l1_domains",
                      "partitions": {"library": x, "stage": "S0"}} for x in ("test-1", "a", "synfam-1")]}
    lock = provenance.locked_versions()
    assert provenance.release_lock(man, lock) == lock
    assert provenance.check_provenance(man, lock) == []


# --- (2) estimates at the library version's rate ------------------------------------------------------------------


def test_the_scan_rate_of_39_0_is_38_2s_times_r28s_ratio():
    assert bs.scan_rate_factor("pfam", "38.2") == 1.0
    assert bs.scan_rate_factor("pfam", "39.0") == R28_RATIO
    for name, version in (("ncbifam", "20.0"), ("test", "1"), (None, None)):  # no measured rate: Pfam 38.2's
        assert bs.scan_rate_factor(name, version) == 1.0
    assert bs.scan_cpu_min(1_000_000, "pfam", "39.0") == pytest.approx(bs.SCAN_CPU_MIN_PER_M * R28_RATIO)
    for args in ((), ("pfam", "38.2"), ("test", "1")):
        assert bs.scan_cpu_min(294_516_869, *args) == 294_516_869 * bs.SCAN_CPU_MIN_PER_M / 1e6


def test_a_39_0_shard_is_cut_to_fit_the_margin_at_its_own_rate():
    prof = _profile()
    lim = bs.SHARD_MARGIN * prof.cpu_min_per_process
    old = bs.shard_residues(prof)
    assert bs.shard_residues(prof, "pfam", "38.2") == old == int(lim * 1e6 / bs.SCAN_CPU_MIN_PER_M)
    new = bs.shard_residues(prof, "pfam", "39.0")
    assert new == int(lim * 1e6 / (bs.SCAN_CPU_MIN_PER_M * R28_RATIO))
    assert bs.scan_cpu_min(new, "pfam", "39.0") <= lim < bs.scan_cpu_min(old, "pfam", "39.0")


def _build(tmp_path: Path, version: str) -> tuple[bs.Build, bs.Step]:
    tmp_path.mkdir(parents=True)
    hmm = tmp_path / "Pfam-A.hmm"
    hmm.write_text("x")
    lib = bs.Library("pfam", version, hmm, "gathering")
    b = bs.Build(root=tmp_path / "root", stage="S", genomes=tmp_path / "g", objects=tmp_path / "o", libraries=(lib,))
    (tmp_path / "root").mkdir()
    return b, bs.Step("S", bs.scan_name(lib), (), check="scan")


def test_the_scan_steps_cut_shards_at_the_librarys_rate(tmp_path):
    prof = _profile()
    for version in ("38.2", "39.0"):
        b, step = _build(tmp_path / version, version)
        plan = bs.scan_steps(prof, b, step, None, 4)[0]
        got = int(plan.argv[plan.argv.index("--shard-residues") + 1])
        assert got == bs.shard_residues(prof, "pfam", version)
    assert bs.shard_residues(prof, "pfam", "39.0") < bs.shard_residues(prof)


def test_a_39_0_scan_too_large_for_one_process_at_its_rate_is_sharded(tmp_path, monkeypatch):
    """25 M residues: 199 CPU-min at 38.2's rate (under 80% of 300) and 313 at 39.0's (over): only 39.0 is sharded."""
    prof, residues = _profile(), 25_000_000
    monkeypatch.setattr(bs, "stage_residues", lambda root, stage, gcv: residues)
    monkeypatch.setattr(bs, "_domain_seq_stages", lambda root, stage, lib: [])
    monkeypatch.setattr(bs.domains, "sources", lambda *a, **k: ([], None))
    monkeypatch.setattr(bs.domains, "shared_owner_stages", lambda *a, **k: [])
    lim = bs.SHARD_MARGIN * prof.cpu_min_per_process
    assert residues * bs.SCAN_CPU_MIN_PER_M / 1e6 <= lim < residues * bs.SCAN_CPU_MIN_PER_M * R28_RATIO / 1e6
    b, step = _build(tmp_path / "a", "38.2")
    assert bs._sharded(prof, b, Path(b.root), step) is False
    b, step = _build(tmp_path / "b", "39.0")
    assert bs._sharded(prof, b, Path(b.root), step) is True


def test_the_packs_models_estimate_takes_each_librarys_rate():
    assert pack.models_cpu_min("pfam-38.2") == pack.MODELS_CPU_MIN_PER_LIBRARY
    assert pack.models_cpu_min("pfam-39.0") == pytest.approx(pack.MODELS_CPU_MIN_PER_LIBRARY * R28_RATIO)
    assert pack.models_cpu_min("ncbifam-20.0") == pack.models_cpu_min("pfam") == pack.MODELS_CPU_MIN_PER_LIBRARY
    start = pack.PART_START_CPU_MIN
    # without the libraries' names, as before
    assert pack.part_cpu_min("assemble", libraries=1) == start + pack.MODELS_CPU_MIN_PER_LIBRARY
    assert pack.part_cpu_min("assemble", libraries=1, models=("pfam-38.2",)) == start + pack.MODELS_CPU_MIN_PER_LIBRARY
    assert pack.part_cpu_min("assemble", libraries=1, models=("pfam-39.0",)) == pytest.approx(
        start + pack.MODELS_CPU_MIN_PER_LIBRARY * R28_RATIO)
    c38 = pack.Counts(1_000_000, 10**9, 100, 1, ("pfam-38.2",))
    assert pack.one_process_cpu_min(c38) == pack.one_process_cpu_min(pack.Counts(1_000_000, 10**9, 100, 1))
    c39 = dataclasses.replace(c38, models=("pfam-39.0",))
    assert pack.one_process_cpu_min(c39) - pack.one_process_cpu_min(c38) == pytest.approx(
        pack.MODELS_CPU_MIN_PER_LIBRARY * (R28_RATIO - 1))


def test_the_packs_model_steps_take_each_librarys_rate():
    cut = [{"lo": None, "hi": None, "empty": False, "contigs": 0, "bases": 0}]
    start, m = pack.PART_START_CPU_MIN, pack.MODELS_CPU_MIN_PER_LIBRARY
    c = pack.Counts(0, 0, 0, 2, ("pfam-38.2", "pfam-39.0"))
    # within the budget, W-35's plan: one `assemble` process, which writes the models too
    lay = pack._plan_layout(c, cut, 300, 1)
    assert lay["assemble"]["estimate_cpu_min"] == pytest.approx(start + m + m * R28_RATIO)
    # a budget the two together pass: one step per library, in the sorted order `_run_models` indexes
    split = pack._plan_layout(c, cut, 5, 1)["model_steps"]
    assert [s["name"] for s in split] == ["models-0-of-2", "models-1-of-2"]
    assert [s["estimate_cpu_min"] for s in split] == pytest.approx([start + m, start + m * R28_RATIO])


# --- (3) a search resolves a plain name to its release's version ---------------------------------------------------


def _hmm_bytes(acc: str) -> bytes:
    hmm = engine.build_from_sequence("RNA_pol", "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ")
    hmm.accession = acc.encode()
    hmm.cutoffs.gathering = (25.0, 25.0)
    buf = _io.BytesIO()
    hmm.write(buf)
    return buf.getvalue()


def _refdb(tmp_path: Path, versions: dict[str, str]) -> Path:
    """refdb/pfam/<version>/Pfam-A.hmm for each version, its one model at accession PF00940.<model version>."""
    base = tmp_path / "refdb"
    for v, mv in versions.items():
        (base / "pfam" / v).mkdir(parents=True)
        (base / "pfam" / v / "Pfam-A.hmm").write_bytes(_hmm_bytes(f"PF00940.{mv}"))
    return base


def _pack_models(tmp_path: Path, names: list[str]) -> Path:
    m = tmp_path / "pack" / "models"
    m.mkdir(parents=True)
    for n in names:
        (m / n).write_text("x")
    return tmp_path / "pack"


def test_a_plain_name_resolves_to_the_releases_version_not_the_newest(tmp_path):
    base = _refdb(tmp_path, {"38.2": "25", "39.0": "26"})
    assert panel._resolve_library_path("pfam", None, None, [base]).parent.name == "39.0"  # R-06: the newest
    got = panel._resolve_library_path("pfam", None, None, [base], release_versions={"pfam": ["38.2"]})
    assert got.parent.name == "38.2"
    got = panel._resolve_library_path("pfam", None, None, [base], release_versions={"pfam": ["39.0"]})
    assert got.parent.name == "39.0"
    # a library the release names no version of resolves as before
    got = panel._resolve_library_path("pfam", None, None, [base], release_versions={"test": ["1"]})
    assert got.parent.name == "39.0"


def test_a_plain_name_in_a_pack_resolves_to_the_releases_version(tmp_path):
    pk = _pack_models(tmp_path, ["pfam-38.2.hmm", "pfam-39.0.hmm", "pfam-38.10.hmm"])
    assert panel._resolve_library_path("pfam", pk, None, []).name == "pfam-39.0.hmm"
    got = panel._resolve_library_path("pfam", pk, None, [], release_versions={"pfam": ["38.2"]})
    assert got.name == "pfam-38.2.hmm"
    # a versioned name is the caller's choice, whatever the release's version
    got = panel._resolve_library_path("pfam-39.0", pk, None, [], release_versions={"pfam": ["38.2"]})
    assert got.name == "pfam-39.0.hmm"


def test_a_release_whose_version_is_not_on_disk_is_refused_not_given_the_newest(tmp_path):
    base = _refdb(tmp_path, {"39.0": "26"})
    with pytest.raises(panel.PanelError, match=r"pfam 38\.2"):
        panel._resolve_library_path("pfam", None, None, [base], release_versions={"pfam": ["38.2"]})


def test_a_release_naming_two_versions_needs_a_versioned_name(tmp_path):
    base = _refdb(tmp_path, {"38.2": "25", "39.0": "26"})
    with pytest.raises(panel.PanelError, match="DEC-109"):
        panel._resolve_library_path("pfam", None, None, [base], release_versions={"pfam": ["38.2", "39.0"]})


def test_the_release_versions_are_read_from_the_releases_domain_files(tmp_path):
    files = [{"path": f"l1/domains/library={x}/stage=S0/part-0.parquet", "table": "l1_domains",
              "partitions": {"library": x, "stage": "S0"}} for x in ("pfam-38.2", "test-1")]
    files.append({"path": "l1/round_domains/round=q1/library=pfam-38.2/part-0.parquet", "table": "round_domains",
                  "partitions": {"round": "q1", "library": "pfam-38.2"}})
    man = {"root": str(tmp_path), "release_id": "rX", "stages": ["S0"], "files": files}
    rf = catalog.ReleaseFiles.of(tmp_path, "rX", man)
    assert panel.release_library_versions(rf) == {"pfam": ["38.2"], "test": ["1"]}


def test_a_panel_library_spec_loads_the_releases_version(tmp_path):
    base = _refdb(tmp_path, {"38.2": "25", "39.0": "26"})
    kw = dict(hmm_specs=[], library_specs=["palm@pfam:PF00940"], decoy_hmm_specs=[], decoy_library_specs=[],
              cutoff="gathering", refdb_dirs=[base])
    assert [m.model_key for m in panel.load_panel_specs(**kw)] == ["palm:PF00940.26"]  # R-06, no release
    got = panel.load_panel_specs(**kw, release_versions={"pfam": ["38.2"]})
    assert [m.model_key for m in got] == ["palm:PF00940.25"]


def test_logans_annotation_library_loads_the_releases_version(tmp_path):
    base = _refdb(tmp_path, {"38.2": "25", "39.0": "26"})
    got = logan._load_annotation_models("pfam", root=tmp_path, refdb_dirs=[base], release_versions={"pfam": ["38.2"]})
    assert [m.model_key for m in got] == ["PF00940.25"]
    got = logan._load_annotation_models("pfam", root=tmp_path, refdb_dirs=[base])
    assert [m.model_key for m in got] == ["PF00940.26"]
