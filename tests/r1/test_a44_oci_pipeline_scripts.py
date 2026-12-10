"""Card A-44: the headless r26.12.2 chain's scripts (scripts/oci/): `bash -n` of every script, and a dry run of each
(DRY_RUN=1: every build and remote command is written to a log instead of run, and the checks read the files as they
are) on a constructed fixture state directory, through each gate's pass and fail path and each stop.

The fixture stands for the OCI instance after r26.12.1's relay: r26.12.1's pipeline and train records, two of its
stages, a data root with a release manifest and an nr50 prefilter record, tower's verified sums, a tree with two
templates of a two-stage chain (AA1, AA2) and their inputs. The image's ownership run (card A-29's compute) is a
build command, so the fixture holds its report, as a person reading a dry run would; the confs are then written for
real by card A-29's promote, into the pipeline's own copy of the tree.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import tarfile
import time
from datetime import datetime, timedelta, timezone
from fractions import Fraction
from pathlib import Path

import pytest

pytestmark = pytest.mark.covers("A-44", "A-44b")

REPO = Path(__file__).resolve().parents[2]
OCI = REPO / "scripts" / "oci"
PIPE = OCI / "r26122_pipeline.sh"
RELAY = OCI / "tower_relay.sh"
METRICS = OCI / "oci_metrics.py"
BSP = REPO / "scripts" / "stress" / "build_stage_pod"
NOTE = "planning/measurements/2026-11-27_fixture_inputs.md"
PREV_STAGES = ("GRARE1", "GRARE2")
CHAIN = ("AA1", "AA2")


def _sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha_file(p: Path) -> str:
    return _sha(p.read_bytes())


def _w(p: Path, text: str | bytes) -> Path:
    p.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(text, bytes):
        p.write_bytes(text)
    else:
        p.write_text(text)
    return p


def _listing(base: Path) -> dict[str, tuple[int, int]]:
    out = {}
    for root, _dirs, files in os.walk(base):
        for f in files:
            p = Path(root) / f
            st = p.lstat()
            out[str(p.relative_to(base))] = (st.st_size, st.st_mtime_ns)
    return out


class State:
    """The fixture: every file the chain reads, at the paths it reads them under BASE."""

    def __init__(self, tmp: Path, *, rehearse_kinds: bool = True):
        self.tmp = tmp
        self.base = tmp / "base"
        b = self.base
        self.tree_src = b / "tree"
        self.root = b / "oci_root"
        self.stages_home = b / "stages"
        self.backups = b / "root_backups"
        self.p1 = b / "c46" / "pipeline"
        self.work1 = b / "c46" / "train_r26_12_1"
        self.p = b / "c46" / "pipeline_r26_12_2"
        self.work = b / "c46" / "train_r26_12_2"
        self.rhwork = b / "c46" / "train_rh_r26_12_2"
        self.inputs = b / "s2" / "inputs"
        self.prev_ownership = b / "r26121_ownership.json"
        self._tree(rehearse_kinds)
        self._inputs()
        self._previous_release()
        self._this_release()

    # -- the tree: card A-29's promote and stage_est.py, two templates, a stage_wave.sh with or without B-85
    def _tree(self, rehearse_kinds: bool) -> None:
        t = self.tree_src
        _w(t / "TREE_COMMIT", "fixture0\n")
        for f in ("a29_r26_11_5_chain.py", "a26_r26_11_4_chain.py", "stage_est.py"):
            dst = t / "scripts" / "stress" / "build_stage_pod" / f
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(BSP / f, dst)
        flag = "--rehearse-kinds" if rehearse_kinds else "--resume-at"
        _w(t / "scripts" / "stress" / "build_stage_pod" / "stage_wave.sh",
           f"#!/bin/bash\n# fixture: usage: stage_wave.sh [{flag}] LOG STAGE...\nexit 0\n")
        _w(t / "scripts" / "stress" / "build_stage_pod" / "release_train.sh", "#!/bin/bash\nexit 0\n")
        _w(t / NOTE, "# fixture note\n")
        _w(t / "planning" / "DECISIONS.md", "| DEC-1 | fixture |\n")

    def template(self, stage: str, sums: list[tuple[str, str]], expect: list[tuple[str, int]], after: str) -> str:
        lines = [f"# Stage {stage}: fixture.", "# PRE-BUILD TEMPLATE (promoted by the r26.12.2 chain).",
                 f"STAGE={stage}", f"NOTE={NOTE}", f"INPUTS={self.inputs / stage}"]
        lines += [f"SUM={h} {n}" for h, n in sums]
        lines += ["DEPTH=called", "CRISPR=yes", "# Preliminary build order.", f"AFTER={after}"]
        lines += [f"EXPECT=held_by {o} {n} {NOTE}" for o, n in expect]
        return "\n".join(lines) + "\n"

    def _inputs(self) -> None:
        """Each stage's split set at INPUTS (B-82 Part 2: objects.json names the parts there); the template keeps the
        unsplit set's SUM= lines, the sidecar in the tree has the split set's, a different number of parts a stage."""
        self.input_files: dict[str, dict[str, bytes]] = {}
        side = ["stage\tsha256\tfile"]
        tpl = self.tree_src / "scripts" / "stress" / "build_stage_pod" / "stages" / "templates"
        exp = {"AA1": [("GRARE1", 3)], "AA2": [("AA1", 2)]}
        for k, s in enumerate(CHAIN):
            d = self.inputs / s
            low = s.lower()
            parts = {f"{low}.part-{i:05d}.fna.gz": f">{s}_{i}\nACGT\n".encode() for i in range(k + 2)}
            files = {"genomes.json": json.dumps([{"genome": s}]).encode(),
                     "objects.json": json.dumps([{"path": str(d / n)} for n in parts]).encode(), **parts}
            unsplit = {"genomes.json": files["genomes.json"],
                       "objects.json": json.dumps([{"path": str(d / f"{low}.fna.gz")}]).encode(),
                       f"{low}.fna.gz": b"".join(parts.values())}
            for n, data in files.items():
                _w(d / n, data)
            _w(d / f"{low}.fna.gz", unsplit[f"{low}.fna.gz"])  # the unsplit object, still there beside the parts
            _w(d / "SHA256SUMS", "staging record, not in the conf\n")
            self.input_files[s] = files
            side += [f"{s}\t{_sha(v)}\t{n}" for n, v in files.items()]
            _w(tpl / f"{s}.conf", self.template(s, [(_sha(v), n) for n, v in unsplit.items()], exp[s],
                                                after="GBRMGD"))
        self.sidecar = _w(self.tree_src / "planning" / "measurements" / "2026-12-08_b82_split_sums.tsv",
                          "\n".join(side) + "\n")

    # -- r26.12.1 as relayed: its pipeline's markers and relay list, its train's records, two stages, the root
    def _previous_release(self) -> None:
        p1, w1 = self.p1, self.work1
        for name, ts in (("retire", "2026-12-08T17:30:50Z"), ("wave", "2026-12-09T20:00:50Z"),
                         ("train_rh", "2026-12-09T21:00:00Z"), ("train", "2026-12-10T05:00:00Z")):
            _w(p1 / f"{name}.DONE", ts + "\n")
        _w(p1 / "RELAY_READY", "2026-12-10T06:00:00Z\n")  # card A-44d: the chain's wait
        _w(p1 / "RELAYED", "2026-12-10T08:00:00Z\n")
        self.wave_log()
        self.prev_new_bases({"LR2": 40_000_000_000, "SAG1": 20_000_000_000, "NX1": 60_000_000_000})
        samples = [{"t": f"2026-12-09T00:00:{s:02d}Z", "ncpu": 72, "cpu_pct": {"idle": 50.0, "iowait": 0.0}}
                   for s in (0, 30)]
        _w(p1 / "metrics" / "samples.jsonl", "".join(json.dumps(r) + "\n" for r in samples))
        relay = []
        for s in PREV_STAGES:
            tar = _w(self.backups / f"added_{s.lower()}.tar", f"tar of {s}\n".encode())
            _w(self.stages_home / s.lower() / "backup.tsv", f"{tar}\t{tar.stat().st_size}\t{_sha_file(tar)}\t3\n")
            _w(self.stages_home / s.lower() / "driver.log",
               "2026-12-08 17:40:00 [S run] rates at the end: exit 0: {}\n")
            relay.append((_sha_file(tar), tar))
        rtar = _w(self.backups / "added_r26_12_1.tar", b"release tar r26.12.1\n")
        relay.append((_sha_file(rtar), rtar))
        _w(p1 / "relay.sha256", "".join(f"{h}  {p}\n" for h, p in relay))
        self.tower_sums_text = "".join(f"{h}  {p.name}\n" for h, p in relay)
        _w(w1 / "DONE", "r26.12.1\n")
        _w(w1 / "check" / "summary.json", json.dumps({"release": "r26.12.1", "failed": []}))
        _w(w1 / "check" / "check.out", "checks: all pass\n")
        self.examples([("rnap_search", "ok"), ("crispr_cas_neighbourhoods", "ok")])
        _w(w1 / "driver.log", "2026-12-10 04:00:00 rates at end of c46-train-rel-1 (exit 0): {}\n")
        self.scratch_peak(391.65)
        self.nr50_peak(150_000_000_000)
        _w(self.root / "manifests" / "release=r26.12.1.json", json.dumps({"stages": list(PREV_STAGES)}))
        _w(self.root / "l0" / "stage=GRARE1" / "part-0.parquet", b"x" * 100)

    def wave_log(self, lines: list[str] | None = None) -> None:
        """r26.12.1's wave log (stage_wave.sh's lines, UTC): three stages before the tree swap (00:25), a resume after
        it, and a stop at SAG1 (the SAG1 inputs); the last stage runs to wave.DONE (2026-12-09T20:00:50Z)."""
        def say(t: str, body: str) -> str:
            return f"2026-12-{t} UTC stage_wave: {body}"
        default = [
            say("08 17:30:50", "stage GRARE1: start"), say("08 20:25:33", "stage GRARE2: start"),
            say("08 22:00:00", "stage GRARE3: start"),
            say("09 00:36:06", "stage LR2 mode estimate: start (resume)"),
            say("09 03:28:00", "stage SAG1: start"),
            say("09 03:28:28", "STOPPED at stage SAG1 mode estimate: exit 1; read the driver.log"),
            say("09 03:31:45", "stage SAG1 mode estimate: start (resume)"),
            say("09 10:00:00", "stage NX1: start"),
            say("09 20:00:50", "done: every stage of the wave passed (LR2 SAG1 NX1)"),
        ]
        _w(self.p1 / "wave.log", "\n".join(lines or default) + "\n")

    def wave_stages(self, stages: list[tuple[str, int]]) -> None:
        """Card A-44c: a wave log of consecutive stages after the swap, each its seconds, the last ending at wave.DONE
        (2026-12-09T20:00:50Z), under one start line of the wave."""
        end = datetime(2026, 12, 9, 20, 0, 50, tzinfo=timezone.utc)
        t = end - timedelta(seconds=sum(s for _, s in stages))
        fmt = "%Y-%m-%d %H:%M:%S UTC stage_wave: "
        lines = [t.strftime(fmt) + f"start (pid 7): stages {' '.join(s for s, _ in stages)}; resume none"]
        for s, sec in stages:
            lines.append(t.strftime(fmt) + f"stage {s}: start")
            t += timedelta(seconds=sec)
            lines.append(t.strftime(fmt) + f"stage {s}: end, exit 0, backup marker present")
        lines.append(t.strftime(fmt) + "done: every stage of the wave passed")
        self.wave_log(lines)

    def prev_conf(self, stage: str, *, crispr: bool = True) -> None:
        """Card A-44c: r26.12.1's conf of a stage in the tree (stages/<S>.conf), which gives its conf kind."""
        text = self.template(stage, [("0" * 64, "genomes.json"), ("1" * 64, "objects.json")], [], after="GRARE1")
        if not crispr:
            text = text.replace("CRISPR=yes\n", "CRISPR=no\n")
        _w(self.tree_src / "scripts" / "stress" / "build_stage_pod" / "stages" / f"{stage}.conf", text)

    def archived(self, release: str) -> None:
        """Card A-44c: the record `bio-box release retire` writes (its command is echoed in a dry run)."""
        _w(self.root / "archived" / f"release={release}.json", json.dumps({"release": release}) + "\n")

    def prev_new_bases(self, by_stage: dict[str, int]) -> None:
        _w(self.prev_ownership, json.dumps({"stages": {k: {"new_bases": v} for k, v in by_stage.items()},
                                            "new_bases_r26_11_5": sum(by_stage.values())}))

    def examples(self, rows: list[tuple[str, str]]) -> None:
        text = "example\tcheck\tkind\texpected\tobserved\tverdict\n"
        text += "".join(f"{ex}\tc{i}\tinvariant\t1\t1\t{v}\n" for i, (ex, v) in enumerate(rows))
        _w(self.work1 / "examples" / "summary.tsv", text)

    def scratch_peak(self, gb: float) -> None:
        _w(self.work1 / "run" / "guard.jsonl", json.dumps({"scratch_gb": 1.0, "scratch_peak_gb": gb}) + "\n")

    def nr50_peak(self, nbytes: int) -> None:
        rd = self.root / "runs" / "stage=r26.12.1"
        _w(rd / "cluster.nr50.11.prefilter.json", json.dumps({"peak_rss_bytes": nbytes}))
        _w(rd / "cluster.nr90.11.prefilter.json", json.dumps({"peak_rss_bytes": 10 * nbytes}))

    # -- what the chain's own build and remote steps would leave (their commands are echoed in a dry run)
    def _this_release(self) -> None:
        _w(self.p / "tower" / "SHA256SUMS.r26_12_1", self.tower_sums_text)
        self.ownership()
        _w(self.rhwork / "rh" / "OK", "")
        _w(self.work / "DONE", "r26.12.2\n")
        added = [_w(self.root / "manifests" / "release=r26.12.2.json", "{}\n"),
                 _w(self.root / "l3" / "release=r26.12.2" / "x.parquet", b"y" * 10)]
        _w(self.work / "root_added.tsv", "path\tbytes\tsha256\n" + "".join(
            f"{p.relative_to(self.root)}\t{p.stat().st_size}\t{_sha_file(p)}\n" for p in added))
        for s in CHAIN:
            tar = _w(self.backups / f"added_{s.lower()}.tar", f"tar of {s}\n".encode())
            _w(self.stages_home / s.lower() / "backup.tsv", f"{tar}\t{tar.stat().st_size}\t{_sha_file(tar)}\t2\n")

    def ownership(self, *, new_bases: int = 683_038_000_000, discrepancies: list | None = None,
                  problems: list | None = None, chain: tuple[str, ...] = CHAIN,
                  stage_new_bases: dict[str, int] | None = None) -> None:
        stages = {
            "AA1": {"total_contigs": 10, "total_bases": 400, "held_by": {"GRARE1": 3}, "held_contigs": 3,
                    "held_bases": 100, "new_contigs": 7, "new_bases": 300},
            "AA2": {"total_contigs": 5, "total_bases": 200, "held_by": {"AA1": 2, "GRARE2": 1}, "held_contigs": 3,
                    "held_bases": 50, "new_contigs": 2, "new_bases": 150},
        }
        for s, v in (stage_new_bases or {}).items():  # card A-44c: new bases by stage, as a real run's would be
            stages[s]["new_bases"] = v
        doc = {"chain": list(chain), "problems": problems or [], "discrepancies": discrepancies or [],
               "stages": stages, "new_bases_r26_11_5": new_bases, "new_contigs_r26_11_5": 9, "complete": True,
               "root_stages": list(PREV_STAGES), "date": "2026-12-10", "host": "fixture-host",
               "wall_seconds": 1.0, "previous_release": "r26.12.1"}
        _w(self.p / "promote" / "ownership.json", json.dumps(doc))

    def env(self, **extra: str) -> dict[str, str]:
        env = {k: v for k, v in os.environ.items() if not k.startswith(("GATE_", "DRY_"))}
        env.update({
            "DRY_RUN": "1", "BASE": str(self.base), "CHAIN": " ".join(CHAIN),
            "STAGES_R26121": " ".join(PREV_STAGES), "POLL_S": "0", "WAIT_PREV_S": "0", "SUM_JOBS": "1",
            "GATES_APPROVED": "fixture (not the PI)", "GATE_SPEND_MAX_USD": "1000",
            "R26121_TOTAL_GBP": "438.238", "R26121_NEW_GBP": "151.205", "R26122_NEW_GBP": "683.038",
            "R26121_OWNERSHIP": str(self.prev_ownership), "GATE_TMP_USED_B": "1000000000",
        })
        env.update(extra)
        return env

    def run(self, **extra: str) -> subprocess.CompletedProcess:
        return subprocess.run(["bash", str(PIPE)], env=self.env(**extra), capture_output=True, text=True,
                              timeout=300)

    def failed(self) -> str:
        return (self.p / "FAILED").read_text() if (self.p / "FAILED").exists() else ""

    def dry_log(self) -> list[str]:
        f = self.p / "dryrun.log"
        return f.read_text().splitlines() if f.exists() else []

    def gates(self) -> dict:
        return json.loads((self.p / "GATES.json").read_text())


def _out(r: subprocess.CompletedProcess) -> str:
    return f"exit {r.returncode}\nstdout:\n{r.stdout[-4000:]}\nstderr:\n{r.stderr[-4000:]}"


# --------------------------------------------------------------------------------------------------------------------
# bash -n, and the metrics logger compiles


@pytest.mark.parametrize("script", [PIPE, RELAY], ids=lambda p: p.name)
def test_a44_bash_n(script: Path) -> None:
    assert script.is_file(), f"missing {script}"
    r = subprocess.run(["bash", "-n", str(script)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr


def test_a44_metrics_logger_compiles_and_takes_the_chain_s_directories() -> None:
    assert METRICS.is_file(), f"missing {METRICS}"
    r = subprocess.run(["python3", "-I", str(METRICS), "--help"], capture_output=True, text=True, timeout=60)
    assert r.returncode == 0, r.stderr
    for opt in ("--pipeline", "--stages-home", "--train-dir", "--max-hours"):
        assert opt in r.stdout, f"oci_metrics.py --help names no {opt}"


def test_a44_thresholds_are_variables_at_the_top_marked_not_approved() -> None:
    text = PIPE.read_text()
    head = text[: text.index("\nset -uo pipefail")] + text[text.index("\nset -uo pipefail"):][:6000]
    for var, val in (("GATE_NR50_PEAK_MAX_GB", "430"), ("GATE_DISK_MAX_TB", "3.0"), ("GATE_COST_MARGIN", "1.3"),
                     ("GATE_EXAMPLES_MIN", "2"), ("GATE_SPEND_MAX_USD", "")):
        line = next((ln for ln in head.splitlines() if ln.startswith(f"{var}=")), None)
        assert line is not None, f"{var} is not a variable at the top of the pipeline"
        assert f":-{val}}}" in line, f"{var}: expected the card's proposal {val!r}: {line}"
        assert "not approved" in line.lower(), f"{var}: no comment that the PI has not approved it: {line}"


# --------------------------------------------------------------------------------------------------------------------
# the chain end to end, and what it may write


def test_a44_dry_run_passes_every_gate_and_reaches_relay_ready(tmp_path: Path) -> None:
    st = State(tmp_path)
    before = _listing(st.base)
    r = st.run()
    assert r.returncode == 0, _out(r)
    assert (st.p / "RELAY_READY").exists(), _out(r)
    assert not (st.p / "FAILED").exists()

    g = st.gates()
    assert g["pass"] is True
    assert set(g["gates"]) == {"train_done", "train_check", "examples", "no_guard_stop", "tower_verified",
                               "nr50_peak", "disk", "cost", "inputs"}
    assert all(v["pass"] for v in g["gates"].values()), g
    assert g["approval"] == "fixture (not the PI)"
    assert g["gates"]["nr50_peak"]["value"] == pytest.approx(150 * (438.238 + 683.038) / 438.238, abs=0.1)

    log = st.dry_log()
    names = [ln.split("\t", 1)[0] for ln in log]
    for step in ("metrics", "ownership", "train_rh", "wave", "train"):
        assert step in names, f"no {step} command in the dry run's log: {log}"
    assert names.index("train_rh") < names.index("wave") < names.index("train")
    wave = next(ln for ln in log if ln.startswith("wave\t"))
    for tok in ("--rehearse-kinds", "CPUS=8", "SCAN_JOBS=8", "T=72", "AA1 AA2", str(st.p / "tree")):
        assert tok in wave, f"the wave's command lacks {tok}: {wave}"

    stages = st.p / "tree" / "scripts" / "stress" / "build_stage_pod" / "stages"
    aa1, aa2 = (stages / "AA1.conf").read_text(), (stages / "AA2.conf").read_text()
    assert "AFTER=GRARE2\n" in aa1 and "AFTER=AA1\n" in aa2
    assert "Promoted by card A-44" in aa1 and "card A-29" in aa1 and "r26.12.1 chain" not in aa1
    assert "EXPECT=held_by GRARE1 3" in aa1 and "EXPECT=held_by AA1 2" in aa2
    for s, text in (("AA1", aa1), ("AA2", aa2)):  # the split set's SUM= lines, from the sidecar, and no other
        sums = sorted(ln for ln in text.splitlines() if ln.startswith("SUM="))
        assert sums == sorted(f"SUM={_sha(v)} {n}" for n, v in st.input_files[s].items()), text
        assert f"{s.lower()}.fna.gz" not in "".join(sums)
        assert "2026-12-08_b82_split_sums.tsv" in text
    tpl_src = st.tree_src / "scripts" / "stress" / "build_stage_pod" / "stages" / "templates" / "AA2.conf"
    assert (st.p / "templates_orig" / "AA2.conf").read_text() == tpl_src.read_text()
    note = next((st.p / "tree" / "planning" / "measurements").glob("*_a44_r26_12_2_confs.md"))
    assert f"NOTE=planning/measurements/{note.name}" in aa1
    assert (st.p / "promoted" / "AA1.conf").read_text() == aa1

    relay = (st.p / "relay.sha256").read_text().splitlines()
    assert len(relay) == 3 and relay[-1].endswith("added_r26_12_2.tar")
    with tarfile.open(st.backups / "added_r26_12_2.tar") as tf:
        assert sorted(tf.getnames()) == ["l3/release=r26.12.2/x.parquet", "manifests/release=r26.12.2.json"]

    after = _listing(st.base)
    own = (st.p, st.work, st.rhwork)  # the pipeline's own directories
    allowed = (*(str(d.relative_to(st.base)) + "/" for d in own), "root_backups/added_r26_12_2.tar")
    changed = sorted(k for k in set(before) | set(after)
                     if before.get(k) != after.get(k) and not k.startswith(allowed))
    assert not changed, f"files outside the pipeline's own directories were written or removed: {changed}"


def test_a44_a_relaunch_after_relay_ready_does_nothing_again(tmp_path: Path) -> None:
    st = State(tmp_path)
    assert st.run().returncode == 0
    n = len(st.dry_log())
    r = st.run()
    assert r.returncode == 0, _out(r)
    assert len(st.dry_log()) == n, "a relaunch ran a finished step's command again"


# --------------------------------------------------------------------------------------------------------------------
# each gate: its fail path (the pass path of every gate is the test above)


def _gate_fails(st: State, gate: str, **extra: str) -> dict:
    r = st.run(**extra)
    assert r.returncode == 1, _out(r)
    assert "\tgates\t" in st.failed() and gate in st.failed(), st.failed()
    g = st.gates()
    assert g["pass"] is False and g["gates"][gate]["pass"] is False, g["gates"][gate]
    assert [k for k, v in g["gates"].items() if not v["pass"]] == [gate], g
    assert not (st.p / "gates.DONE").exists()
    assert not any(ln.startswith(("ownership\t", "wave\t")) for ln in st.dry_log())
    return g["gates"][gate]


def test_a44_gate_train_done_fails_without_the_previous_release_s_done(tmp_path: Path) -> None:
    st = State(tmp_path)
    (st.work1 / "DONE").write_text("r26.12.0\n")
    _gate_fails(st, "train_done")


def test_a44_gate_train_check_fails_on_a_failed_check(tmp_path: Path) -> None:
    st = State(tmp_path)
    (st.work1 / "check" / "summary.json").write_text(json.dumps({"release": "r26.12.1", "failed": ["listing"]}))
    _gate_fails(st, "train_check")


@pytest.mark.parametrize("rows", [
    [("rnap_search", "ok"), ("crispr_cas_neighbourhoods", "FAIL")],
    [("rnap_search", "ok"), ("crispr_cas_neighbourhoods", "missing")],
    [("rnap_search", "ok"), ("rnap_search", "ok")],
], ids=["a-FAIL", "a-missing", "one-example"])
def test_a44_gate_examples_fails_on_fail_missing_or_one_example(tmp_path: Path, rows) -> None:
    st = State(tmp_path)
    st.examples(rows)
    _gate_fails(st, "examples")


def test_a44_gate_no_guard_stop_fails_on_a_rate_guard_stop(tmp_path: Path) -> None:
    st = State(tmp_path)
    with open(st.stages_home / "grare2" / "driver.log", "a") as f:
        f.write("2026-12-08 21:00:00 [GRARE2 run] stopping grare2-1: rate guard (stage_est.py rates exit 3; "
                "3: a judged step more than 50% over its estimate, DEC-64): {}\n")
    v = _gate_fails(st, "no_guard_stop")
    assert v["value"] == 1


def test_a44_gate_tower_verified_fails_when_a_tar_is_not_in_tower_s_sums(tmp_path: Path) -> None:
    st = State(tmp_path)
    f = st.p / "tower" / "SHA256SUMS.r26_12_1"
    f.write_text("".join(ln + "\n" for ln in f.read_text().splitlines() if "grare2" not in ln))
    r = st.run()  # card A-44d: checked at step wait_relayed, after train_rh, not by the gates step
    assert r.returncode == 1, _out(r)
    assert "\twait_relayed\t" in st.failed() and "tower_verified" in st.failed(), st.failed()
    g = st.gates()
    assert g["pass"] is False and [k for k, v in g["gates"].items() if not v["pass"]] == ["tower_verified"], g
    assert not any(ln.startswith(("retire\t", "wave\t")) for ln in st.dry_log())
    assert g["gates"]["tower_verified"]["missing"] == ["added_grare2.tar"]


def test_a44_gate_nr50_peak_fails_when_the_projected_peak_is_over_430_gb(tmp_path: Path) -> None:
    st = State(tmp_path)
    st.nr50_peak(170_000_000_000)  # x 2.5586 = 435 GB
    v = _gate_fails(st, "nr50_peak")
    assert v["threshold"] == 430


def test_a44_gate_disk_fails_when_root_scratch_and_inputs_pass_3_tb(tmp_path: Path) -> None:
    st = State(tmp_path)
    st.scratch_peak(1200.0)  # x 2.5586 = 3.07 TB of scratch alone
    v = _gate_fails(st, "disk")
    assert v["value"] > 3.0


@pytest.mark.parametrize("extra", [{"GATE_SPEND_MAX_USD": "100"}, {"GATE_SPEND_MAX_USD": ""}],
                         ids=["over-the-spend", "no-spend-approved"])
def test_a44_gate_cost_fails_over_or_without_an_approved_spend(tmp_path: Path, extra) -> None:
    st = State(tmp_path)
    _gate_fails(st, "cost", **extra)


def test_a44_gate_inputs_fails_and_names_the_stage(tmp_path: Path) -> None:
    st = State(tmp_path)
    (st.inputs / "AA2" / "aa2.part-00002.fna.gz").write_bytes(b">AA2\nTTTT\n")
    v = _gate_fails(st, "inputs")
    assert v["failed_stages"] == ["AA2"]
    assert "AA2" in st.failed() and "aa2.part-00002.fna.gz" in st.failed()


def test_a44_gate_inputs_says_where_a_misplaced_file_matches(tmp_path: Path) -> None:
    st = State(tmp_path)
    obj = st.inputs / "AA1" / "aa1.part-00000.fna.gz"
    good = obj.read_bytes()
    _w(st.inputs / "AA1" / "stage_inputs_full" / "aa1.part-00000.fna.gz", good)
    obj.write_bytes(b">AA1 variant\nACGA\n")
    v = _gate_fails(st, "inputs")
    assert "stage_inputs_full:ok" in json.dumps(v["problems"]["AA1"])


def test_a44_stop_the_sidecar_has_no_lines_for_a_stage(tmp_path: Path) -> None:
    st = State(tmp_path)
    st.sidecar.write_text("".join(ln + "\n" for ln in st.sidecar.read_text().splitlines()
                                  if not ln.startswith("AA2\t")))
    r = st.run()
    assert r.returncode == 1, _out(r)
    assert "\tsplit_sums\t" in st.failed() and "AA2" in st.failed()
    assert not (st.p / "GATES.json").exists()


# --------------------------------------------------------------------------------------------------------------------
# each stop


def test_a44_stop_an_existing_failed_is_never_moved_or_lifted(tmp_path: Path) -> None:
    st = State(tmp_path)
    _w(st.p / "FAILED", "2026-12-10T00:00:00Z\twave\ta person reads this\n")
    r = st.run()
    assert r.returncode == 1, _out(r)
    assert st.failed() == "2026-12-10T00:00:00Z\twave\ta person reads this\n"
    assert not st.dry_log()


def test_a44_stop_without_the_pi_s_approval_nothing_starts(tmp_path: Path) -> None:
    st = State(tmp_path)
    r = st.run(GATES_APPROVED="")
    assert r.returncode == 2, _out(r)
    assert not (st.p / "FAILED").exists() and not st.dry_log()
    assert not list(st.p.glob("*.DONE"))


def test_a44_stop_a_dry_run_refuses_the_instance_s_own_base(tmp_path: Path) -> None:
    st = State(tmp_path)
    r = st.run(BASE="/tmp/if2453")
    assert r.returncode == 2, _out(r)
    assert "dry run" in (r.stdout + r.stderr).lower()


def test_a44_stop_the_root_s_stop_file_stops_cleanly_without_failed(tmp_path: Path) -> None:
    st = State(tmp_path)
    _w(st.root / "STOP", "the PI\n")
    r = st.run()
    assert r.returncode == 3, _out(r)
    assert (st.p / "STOPPED").exists() and not (st.p / "FAILED").exists()


def test_a44_stop_a_stop_during_the_wave_stops_cleanly(tmp_path: Path) -> None:
    st = State(tmp_path)
    r = st.run(DRY_FAIL="wave:3", DRY_STOP_AFTER="wave")
    assert r.returncode == 3, _out(r)
    assert (st.p / "STOPPED").exists() and not (st.p / "FAILED").exists()
    assert not (st.p / "wave.DONE").exists()


def test_a44_stop_waiting_for_the_previous_relay_times_out(tmp_path: Path) -> None:
    st = State(tmp_path)
    (st.p1 / "RELAY_READY").unlink()  # card A-44d: the wait's marker
    r = st.run()
    assert r.returncode == 1, _out(r)
    assert "\twait\t" in st.failed()
    assert not (st.p / "GATES.json").exists()


def test_a44_stop_waiting_for_tower_s_sums_of_the_previous_release(tmp_path: Path) -> None:
    st = State(tmp_path)
    (st.p / "tower" / "SHA256SUMS.r26_12_1").unlink()
    r = st.run()
    assert r.returncode == 1, _out(r)
    assert "\twait_relayed\t" in st.failed() and "tower" in st.failed()  # card A-44d: waited for after train_rh


def test_a44_stop_an_expect_discrepancy_writes_failed(tmp_path: Path) -> None:
    st = State(tmp_path)
    st.ownership(discrepancies=[{"stage": "AA2", "owner": "AA1", "template": 2, "found": 5}])
    r = st.run()
    assert r.returncode == 1, _out(r)
    assert "\tpromote\t" in st.failed() and "AA2" in st.failed()
    assert not (st.p / "tree" / "scripts" / "stress" / "build_stage_pod" / "stages" / "AA1.conf").exists()


def test_a44_stop_measured_new_bases_far_from_the_gates_projection(tmp_path: Path) -> None:
    st = State(tmp_path)
    st.ownership(new_bases=900_000_000_000)  # 31.8% over 683.038 Gbp
    r = st.run()
    assert r.returncode == 1, _out(r)
    assert "\tpromote\t" in st.failed() and "20%" in st.failed()


def test_a44_stop_the_ownership_run_fails(tmp_path: Path) -> None:
    st = State(tmp_path)
    r = st.run(DRY_FAIL="ownership")
    assert r.returncode == 1, _out(r)
    assert "\townership\t" in st.failed()


def test_a44_stop_the_inputs_check_before_the_wave_names_the_stage(tmp_path: Path) -> None:
    st = State(tmp_path)
    assert st.run(DRY_FAIL="ownership").returncode == 1  # gates passed, then a stop
    assert (st.p / "gates.DONE").exists()
    (st.p / "FAILED").rename(st.p / "FAILED.read-by-a-person")  # as a person does; never the script
    (st.inputs / "AA2" / "genomes.json").write_text("[]")
    r = st.run()
    assert r.returncode == 1, _out(r)
    assert "\tinputs\t" in st.failed() and "AA2" in st.failed() and "AA1" not in st.failed().split("\t", 2)[2]
    assert not any(ln.startswith(("train_rh\t", "wave\t")) for ln in st.dry_log())


def test_a44_stop_the_train_rehearsal_fails_before_the_wave(tmp_path: Path) -> None:
    st = State(tmp_path)
    r = st.run(DRY_FAIL="train_rh")
    assert r.returncode == 1, _out(r)
    assert "\ttrain_rh\t" in st.failed()
    assert not any(ln.startswith("wave\t") for ln in st.dry_log())


def test_a44_stop_the_train_rehearsal_left_no_ok(tmp_path: Path) -> None:
    st = State(tmp_path)
    (st.rhwork / "rh" / "OK").unlink()
    r = st.run()
    assert r.returncode == 1, _out(r)
    assert "\ttrain_rh\t" in st.failed()
    assert not any(ln.startswith("wave\t") for ln in st.dry_log())


def test_a44_stop_no_rehearse_kinds_in_the_tree(tmp_path: Path) -> None:
    st = State(tmp_path, rehearse_kinds=False)
    r = st.run()
    assert r.returncode == 1, _out(r)
    assert "\twave\t" in st.failed() and "B-85" in st.failed()
    assert not any(ln.startswith("wave\t") for ln in st.dry_log())


def test_a44_without_rehearse_kinds_the_pi_may_let_stages_rehearse_in_the_wave(tmp_path: Path) -> None:
    st = State(tmp_path, rehearse_kinds=False)
    r = st.run(REQUIRE_REHEARSE_KINDS="0")
    assert r.returncode == 0, _out(r)
    wave = next(ln for ln in st.dry_log() if ln.startswith("wave\t"))
    assert "--rehearse-kinds" not in wave


def test_a44_stop_the_wave_fails(tmp_path: Path) -> None:
    st = State(tmp_path)
    r = st.run(DRY_FAIL="wave")
    assert r.returncode == 1, _out(r)
    assert "\twave\t" in st.failed()
    assert not any(ln.startswith("train\t") for ln in st.dry_log())


def test_a44_stop_the_train_fails(tmp_path: Path) -> None:
    st = State(tmp_path)
    r = st.run(DRY_FAIL="train")
    assert r.returncode == 1, _out(r)
    assert "\ttrain\t" in st.failed()


def test_a44_stop_the_train_s_done_names_another_release(tmp_path: Path) -> None:
    st = State(tmp_path)
    (st.work / "DONE").write_text("r26.12.1\n")
    r = st.run()
    assert r.returncode == 1, _out(r)
    assert "\ttrain\t" in st.failed()


def test_a44_stop_the_release_tar_is_never_overwritten(tmp_path: Path) -> None:
    st = State(tmp_path)
    _w(st.backups / "added_r26_12_2.tar", b"an earlier one\n")
    r = st.run()
    assert r.returncode == 1, _out(r)
    assert "\trelease_tar\t" in st.failed()
    assert (st.backups / "added_r26_12_2.tar").read_bytes() == b"an earlier one\n"


def test_a44_stop_relay_ready_refuses_a_tar_that_differs_from_its_record(tmp_path: Path) -> None:
    st = State(tmp_path)
    (st.backups / "added_aa2.tar").write_bytes(b"changed\n")
    r = st.run()
    assert r.returncode == 1, _out(r)
    assert "\trelay_ready\t" in st.failed()
    assert not (st.p / "RELAY_READY").exists()


def test_a44_resume_at_a_stage_takes_the_rest_of_the_chain_without_rehearse_kinds(tmp_path: Path) -> None:
    st = State(tmp_path)
    r = st.run(RESUME_AT="AA2", FROM_MODE="estimate")
    assert r.returncode == 0, _out(r)
    wave = next(ln for ln in st.dry_log() if ln.startswith("wave\t"))
    assert "--resume-at AA2 --from-mode estimate" in wave and " AA1 " not in wave + " "
    assert "--rehearse-kinds" not in wave


# --------------------------------------------------------------------------------------------------------------------
# tower_relay.sh


class Tower:
    P = "/tmp/if2453/c46/pipeline_r26_12_2"
    W = "/tmp/if2453/c46/train_r26_12_2"

    def __init__(self, tmp: Path):
        self.remote = tmp / "instance"  # the instance's / in a dry run
        self.dst = tmp / "tower"
        self.work = tmp / "relay_work"
        self.tars: dict[str, bytes] = {}
        for s in ("aa1", "aa2"):
            data = f"tar of {s}\n".encode()
            self.tars[f"added_{s}.tar"] = data
            path = f"/tmp/if2453/root_backups/added_{s}.tar"
            _w(self.r(f"/tmp/if2453/stages/{s}/backup.tsv"), f"{path}\t{len(data)}\t{_sha(data)}\t2\n")
        self.tars["added_r26_12_2.tar"] = b"release tar\n"
        _w(self.r(f"{self.P}/state"), "2026-12-12T00:00:00Z wave: AA1 AA2\n")
        (self.dst / "root_backups").mkdir(parents=True)

    def r(self, path: str) -> Path:
        return self.remote / path.lstrip("/")

    def place(self, name: str, data: bytes | None = None) -> None:
        """A tar as rsync would leave it on tower (a dry run echoes the rsync)."""
        _w(self.dst / "root_backups" / name, self.tars[name] if data is None else data)

    def ready(self) -> None:
        _w(self.r(f"{self.P}/RELAY_READY"), "")
        _w(self.r(f"{self.P}/relay.sha256"), "".join(
            f"{_sha(d)}  /tmp/if2453/root_backups/{n}\n" for n, d in self.tars.items()))

    def run(self, *args: str, **extra: str) -> subprocess.CompletedProcess:
        env = {k: v for k, v in os.environ.items() if not k.startswith("DRY_")}
        env.update({"DRY_RUN": "1", "DRY_REMOTE": str(self.remote), "DST": str(self.dst),
                    "RELAY_WORK": str(self.work), "POLL_S": "0", "WAIT_MAX_S": "0"})
        env.update(extra)
        return subprocess.run(["bash", str(RELAY), *args], env=env, capture_output=True, text=True, timeout=120)

    def watch(self, **extra: str) -> subprocess.CompletedProcess:
        return self.run("watch", "192.0.2.1", "r26.12.2", self.P, self.W, "AA1", "AA2", **extra)

    def sums(self) -> list[str]:
        f = self.dst / "root_backups" / "SHA256SUMS.r26_12_2"
        return f.read_text().splitlines() if f.exists() else []

    def log(self) -> str:
        f = self.work / "dryrun.log"
        return f.read_text() if f.exists() else ""


def test_a44_relay_pulls_each_stage_tar_as_written_with_a_bandwidth_limit(tmp_path: Path) -> None:
    tw = Tower(tmp_path)
    tw.place("added_aa1.tar")
    tw.place("added_aa2.tar")
    r = tw.watch()
    assert r.returncode == 1, _out(r)  # WAIT_MAX_S=0: one look, then it gives up waiting for RELAY_READY
    assert sorted(ln.split()[1] for ln in tw.sums()) == ["added_aa1.tar", "added_aa2.tar"]
    pulls = [ln for ln in tw.log().splitlines() if "rsync" in ln and "added_aa" in ln]
    assert len(pulls) == 2 and all("--bwlimit=12000" in ln for ln in pulls), tw.log()
    assert "RELAYED" not in tw.log()


def test_a44_relay_never_records_a_tar_whose_sha256_differs(tmp_path: Path) -> None:
    tw = Tower(tmp_path)
    tw.place("added_aa1.tar", b"half a tar")
    tw.place("added_aa2.tar")
    r = tw.watch()
    assert r.returncode == 1, _out(r)
    assert [ln.split()[1] for ln in tw.sums()] == ["added_aa2.tar"]
    assert "FAILED: sha256 added_aa1.tar" in r.stdout + r.stderr


def test_a44_relay_at_relay_ready_pulls_the_rest_in_streams_then_writes_relayed(tmp_path: Path) -> None:
    tw = Tower(tmp_path)
    for n in tw.tars:
        tw.place(n)
    tw.ready()
    r = tw.watch()
    assert r.returncode == 0, _out(r)
    assert len(tw.sums()) == 3
    log = tw.log()
    bulk = [ln for ln in log.splitlines() if "rsync" in ln and "added_" in ln]
    assert bulk and not any("--bwlimit" in ln for ln in bulk), log
    assert f"{tw.P}/tower/SHA256SUMS.r26_12_2" in log and f"{tw.P}/RELAYED" in log
    assert "--exclude tree/" in log and tw.W in log


def test_a44_relay_with_a_failure_writes_no_relayed(tmp_path: Path) -> None:
    tw = Tower(tmp_path)
    for n in tw.tars:
        tw.place(n)
    tw.place("added_r26_12_2.tar", b"not the release tar")
    tw.ready()
    r = tw.watch()
    assert r.returncode == 1, _out(r)
    assert f"{tw.P}/RELAYED" not in tw.log()
    assert "DONE WITH FAILURES" in r.stdout + r.stderr


def test_a44_relay_attest_pushes_tower_s_sums_only_after_relayed(tmp_path: Path) -> None:
    tw = Tower(tmp_path)
    p1 = "/tmp/if2453/c46/pipeline"
    _w(tw.dst / "root_backups" / "SHA256SUMS.r26_12_1", f"{'0' * 64}  added_grare1.tar\n")
    r = tw.run("attest", "192.0.2.1", "r26.12.1", p1, tw.P)
    assert r.returncode == 1, _out(r)
    assert " put " not in tw.log(), tw.log()
    _w(tw.r(f"{p1}/RELAYED"), "2026-12-10T08:00:00Z\n")
    r = tw.run("attest", "192.0.2.1", "r26.12.1", p1, tw.P)
    assert r.returncode == 0, _out(r)
    assert f"{tw.P}/tower/SHA256SUMS.r26_12_1" in tw.log()


def test_a44_relay_dry_run_refuses_tower_s_own_destination(tmp_path: Path) -> None:
    tw = Tower(tmp_path)
    r = tw.run("watch", "192.0.2.1", "r26.12.2", tw.P, tw.W, "AA1", DST="/mnt/user/research-bulk/bio-box")
    assert r.returncode == 2, _out(r)


# --------------------------------------------------------------------------------------------------------------------
# card A-44b: the cost basis after the tree swap, the spend cap from the credit left, the disk sum with the tars

HOURS = 3600.0
# LR2 00:36:06 -> SAG1's start 03:28:00; SAG1 03:28:00 -> its STOPPED 03:28:28, then 03:31:45 -> NX1 10:00:00;
# NX1 10:00:00 -> wave.DONE 20:00:50.
LR2_S = 2 * HOURS + 51 * 60 + 54
SAG1_S = 28 + (6 * HOURS + 28 * 60 + 15)
NX1_S = 10 * HOURS + 50
NEW_GBP = 40 + 20 + 60
TOTAL_RATIO = (438.238 + 683.038) / 438.238
TRAIN_H = 8.0  # train_rh.DONE 12-09 21:00 -> train.DONE 12-10 05:00


def test_a44b_cost_rate_comes_from_stages_after_the_swap_without_the_stop_gap(tmp_path: Path) -> None:
    st = State(tmp_path)
    r = st.run()
    assert r.returncode == 0, _out(r)
    c = st.gates()["gates"]["cost"]
    assert c["stages_used"] == ["LR2", "NX1", "SAG1"], c
    h = c["stage_wall_h"]
    assert h["LR2"] == pytest.approx(LR2_S / HOURS, abs=1e-3)
    assert h["SAG1"] == pytest.approx(SAG1_S / HOURS, abs=1e-3)  # the 3 min 17 s stop gap is not in it
    assert h["NX1"] == pytest.approx(NX1_S / HOURS, abs=1e-3)
    rate = (LR2_S + SAG1_S + NX1_S) / HOURS / NEW_GBP
    t = c["terms"]
    assert t["wave_h_per_new_gbp"] == pytest.approx(rate, abs=1e-3)
    assert t["wave_h"] == pytest.approx(rate * 683.038, abs=0.01)
    assert t["train_h"] == pytest.approx(TRAIN_H * TOTAL_RATIO, abs=0.01)
    assert t["conf_kinds"] == 1  # AA1 and AA2 share depth, mode, library and CRISPR
    assert t["rehearsals_h"] == pytest.approx((25.1 + 11.9) / 60, abs=0.01)
    proj_h = rate * 683.038 + TRAIN_H * TOTAL_RATIO + (25.1 + 11.9) / 60
    assert c["projected_wall_h"] == pytest.approx(proj_h, abs=0.05)
    assert c["value"] == pytest.approx(proj_h * 2.712 * 1.3, abs=0.05)
    assert "new_bases" in c["new_gbp_basis"]
    assert c["swap_after"] == "2026-12-09T00:25:00Z" and "SWAP_AFTER" in c["how"]


def test_a44b_stages_before_the_swap_do_not_set_the_rate(tmp_path: Path) -> None:
    st = State(tmp_path)
    r = st.run(SWAP_AFTER="2026-12-09T03:30:00Z")  # only the resume of SAG1 and NX1 count
    assert r.returncode == 0, _out(r)
    assert st.gates()["gates"]["cost"]["stages_used"] == ["NX1", "SAG1"]


def test_a44b_cost_gate_fails_when_a_stage_has_no_new_gbp(tmp_path: Path) -> None:
    st = State(tmp_path)
    st.prev_new_bases({"LR2": 40_000_000_000, "NX1": 60_000_000_000})
    v = _gate_fails(st, "cost")
    assert any("SAG1" in p for p in v["problems"]), v


def test_a44b_new_gbp_from_the_conf_inputs_when_the_record_has_only_contigs(tmp_path: Path) -> None:
    st = State(tmp_path)
    sizes = {"LR2": 400, "SAG1": 100, "NX1": 500}
    contigs = {"LR2": (10, 5), "SAG1": (10, 10), "NX1": (20, 5)}  # total, new
    for s, n in sizes.items():
        d = st.base / "s2" / "prev_inputs" / s
        _w(d / "x.fna.gz", b"z" * n)
        _w(st.tree_src / "scripts" / "stress" / "build_stage_pod" / "stages" / f"{s}.conf",
           f"STAGE={s}\nINPUTS={d}\n")
    _w(st.prev_ownership, json.dumps({
        "stages": {s: {"total_contigs": t, "new_contigs": n} for s, (t, n) in contigs.items()},
        "new_bases_r26_11_5": 120_000_000_000}))
    r = st.run(STAGES_R26121="LR2 SAG1 NX1")
    c = st.gates()["gates"]["cost"]
    assert c["problems"] == [], (c, _out(r))
    w = {s: sizes[s] * n / t for s, (t, n) in contigs.items()}
    for s in w:
        assert c["stage_new_gbp"][s] == pytest.approx(120 * w[s] / sum(w.values()), abs=1e-3)
    assert "INPUTS" in c["new_gbp_basis"] and "derived" in c["new_gbp_basis"]


def test_a44b_spend_cap_is_the_credit_left_at_a_fixed_now(tmp_path: Path) -> None:
    st = State(tmp_path)
    st.run(GATE_SPEND_MAX_USD="", GATE_NOW="2026-12-09T13:37:58Z")  # 22 h after INSTANCE_START
    c = st.gates()["gates"]["cost"]
    assert c["spend_cap_usd"] == pytest.approx(299.50 - 22 * 2.712, abs=0.01)
    assert c["threshold"] == c["spend_cap_usd"]
    assert "CREDIT_USD 299.5" in c["spend_cap_how"] and "2026-12-08T15:37:58Z" in c["spend_cap_how"]
    assert c["pass"] is False  # the fixture's projection (about $460) is above $239.84
    assert "\tgates\t" in st.failed() and "cost" in st.failed()


def test_a44b_spend_cap_passes_a_projection_within_the_credit_left(tmp_path: Path) -> None:
    st = State(tmp_path)
    st.ownership(new_bases=200_000_000_000)
    r = st.run(GATE_SPEND_MAX_USD="", GATE_NOW="2026-12-09T13:37:58Z", R26122_NEW_GBP="200")
    c = st.gates()["gates"]["cost"]
    assert c["pass"] is True and c["value"] <= c["threshold"], (c, _out(r))
    assert r.returncode == 0, _out(r)


def test_a44b_a_given_spend_overrides_the_credit_left(tmp_path: Path) -> None:
    st = State(tmp_path)
    st.run(GATE_SPEND_MAX_USD="1000", GATE_NOW="2030-01-01T00:00:00Z")
    c = st.gates()["gates"]["cost"]
    assert c["spend_cap_usd"] == 1000.0 and "given" in c["spend_cap_how"] and c["pass"] is True


def test_a44b_disk_sum_counts_the_tars_and_the_used_space(tmp_path: Path) -> None:
    st = State(tmp_path)
    used = 1_500_000_000_000
    r = st.run(GATE_TMP_USED_B=str(used))
    assert r.returncode == 0, _out(r)
    d = st.gates()["gates"]["disk"]
    stage_part = sum((st.backups / f"added_{s.lower()}.tar").stat().st_size for s in PREV_STAGES) * (683.038 / 151.205)
    rel_part = (st.backups / "added_r26_12_1.tar").stat().st_size * TOTAL_RATIO
    scratch = 391.65e9 * TOTAL_RATIO
    t = d["terms_tb"]
    assert t["used_now"] == pytest.approx(used / 1e12, abs=1e-3)
    assert t["stage_tars"] == pytest.approx(stage_part / 1e12, abs=1e-3)
    assert t["release_tar"] == pytest.approx(rel_part / 1e12, abs=1e-3)
    assert t["root_additions"] == pytest.approx((stage_part + rel_part) / 1e12, abs=1e-3)
    assert t["scratch_peak"] == pytest.approx(scratch / 1e12, abs=1e-3)
    assert t["inputs_not_on_tmp"] == 0
    assert d["value"] == pytest.approx((used + 2 * (stage_part + rel_part) + scratch) / 1e12, abs=2e-3)
    assert "info_not_gated" not in d


def test_a44b_disk_gate_fails_on_used_space_plus_tars(tmp_path: Path) -> None:
    st = State(tmp_path)
    v = _gate_fails(st, "disk", GATE_TMP_USED_B=str(2_950_000_000_000))  # 2.95 TB used + scratch 1.0 TB
    assert v["value"] > 3.0 and v["terms_tb"]["used_now"] == pytest.approx(2.95)


# --------------------------------------------------------------------------------------------------------------------
# card A-44c: the wave's hours by stage (a + b x new Gbp per conf kind), a resumed stage timed from the wave's restart,
# and the optional retire of r26.12.1

K_YES = "DEPTH=called MIN_CONTIG_LEN= GENECALL_MODE= LIBNAME= LIBVER= LIBCUT= CRISPR=yes"  # the chain's kind
K_NO = "DEPTH=called MIN_CONTIG_LEN= GENECALL_MODE= LIBNAME= LIBVER= LIBCUT= CRISPR=no"
# r26.12.1's post-swap stages: (CRISPR, new bases, wall seconds). Small stages cost about the same whatever their size.
SMALL_LARGE = {
    "PA1": (True, 500_000_000, 2520), "PA2": (True, 1_000_000_000, 2700), "PA3": (True, 2_000_000_000, 2880),
    "PA4": (True, 20_000_000_000, 7200),
    "QB1": (False, 1_000_000_000, 1800), "QB2": (False, 3_000_000_000, 2160), "QB3": (False, 10_000_000_000, 3600),
}
FALLBACK = {
    # the chain's kind has 2 stages: the fit over all post-swap stages is used
    "too-few": {"PA1": (True, 500_000_000, 2520), "PA4": (True, 20_000_000_000, 7200),
                "QB1": (False, 1_000_000_000, 1800), "QB2": (False, 3_000_000_000, 2160),
                "QB3": (False, 10_000_000_000, 3600)},
    # the chain's kind fits with b < 0: the fit over all post-swap stages is used
    "negative-slope": {"PA1": (True, 500_000_000, 3600), "PA2": (True, 1_000_000_000, 3420),
                       "PA3": (True, 2_000_000_000, 3240), "QB1": (False, 1_000_000_000, 1800),
                       "QB2": (False, 10_000_000_000, 7200), "QB3": (False, 30_000_000_000, 18000)},
}


def _ols(points: list[tuple[Fraction, Fraction]]) -> tuple[Fraction, Fraction]:
    """Brute force, exact: the normal equations of y = a + b x, [n, Sx; Sx, Sxx] [a; b] = [Sy; Sxy], by Cramer's rule."""
    n = len(points)
    sx = sum((x for x, _ in points), Fraction(0))
    sy = sum((y for _, y in points), Fraction(0))
    sxx = sum((x * x for x, _ in points), Fraction(0))
    sxy = sum((x * y for x, y in points), Fraction(0))
    det = n * sxx - sx * sx
    return (sy * sxx - sx * sxy) / det, (n * sxy - sx * sy) / det


def _points(stages: dict, crispr: bool | None = None) -> list[tuple[Fraction, Fraction]]:
    return [(Fraction(nb, 10**9), Fraction(sec, 3600)) for c, nb, sec in stages.values() if crispr in (None, c)]


def _by_stage_state(tmp_path: Path, stages: dict) -> State:
    st = State(tmp_path)
    for s, (crispr, _nb, _sec) in stages.items():
        st.prev_conf(s, crispr=crispr)
    st.prev_new_bases({s: nb for s, (_c, nb, _sec) in stages.items()})
    st.wave_stages([(s, sec) for s, (_c, _nb, sec) in stages.items()])
    return st


def _chain_gbp(st: State) -> dict[str, float]:
    """Each chain stage's share of R26122_NEW_GBP by the bytes of its conf's SUM= files at INPUTS (the split set)."""
    size = {s: sum(len(v) for v in st.input_files[s].values()) for s in CHAIN}
    return {s: 683.038 * size[s] / sum(size.values()) for s in CHAIN}


@pytest.mark.covers("A-44c")
def test_a44c_cost_by_stage_fits_each_conf_kind_far_below_the_per_gbp_rate(tmp_path: Path) -> None:
    st = _by_stage_state(tmp_path, SMALL_LARGE)
    r = st.run()
    assert r.returncode == 0, _out(r)
    c = st.gates()["gates"]["cost"]
    assert c["problems"] == [] and c["wave_model"] == "by_stage", c
    a, b = _ols(_points(SMALL_LARGE, True))
    assert a >= 0 and b >= 0  # the fixture's construction: the chain's kind uses its own fit
    f = c["fits"][K_YES]
    assert f["stages"] == ["PA1", "PA2", "PA3", "PA4"] and f["used"] is True, f
    assert f["a"] == pytest.approx(float(a), abs=1e-4) and f["b"] == pytest.approx(float(b), abs=1e-5)
    for s, (cr, nb, sec) in SMALL_LARGE.items():
        if cr:
            res = Fraction(sec, 3600) - a - b * Fraction(nb, 10**9)
            assert f["residuals_h"][s] == pytest.approx(float(res), abs=1e-3)
    assert c["fits"][K_NO]["stages"] == ["QB1", "QB2", "QB3"]
    assert c["fits"]["all"]["stages"] == sorted(SMALL_LARGE)
    gbp = _chain_gbp(st)
    for s in CHAIN:
        t = c["chain_terms"][s]
        assert t["kind"] == K_YES and t["fit"] == K_YES, t
        assert t["new_gbp"] == pytest.approx(gbp[s], abs=1e-3)
        assert t["wave_h"] == pytest.approx(float(a) + float(b) * gbp[s], abs=1e-3)
    want = sum(float(a) + float(b) * gbp[s] for s in CHAIN)
    terms = c["terms"]
    assert terms["wave_h"] == pytest.approx(want, abs=0.01)
    rate = sum(sec for *_x, sec in SMALL_LARGE.values()) / 3600 / (sum(nb for _c, nb, _s in SMALL_LARGE.values()) / 1e9)
    assert terms["wave_h_per_gbp_model"] == pytest.approx(rate * 683.038, abs=0.01)
    assert terms["wave_h"] < 0.5 * terms["wave_h_per_gbp_model"], terms  # 47 h against 126 h
    proj_h = want + TRAIN_H * TOTAL_RATIO + (25.1 + 11.9) / 60
    assert c["projected_wall_h"] == pytest.approx(proj_h, abs=0.05)
    assert c["value"] == pytest.approx(proj_h * 2.712 * 1.3, abs=0.05)
    assert "INPUTS" in c["chain_new_gbp_basis"] and "derived" in c["chain_new_gbp_basis"]
    assert c["speedup_credited"] is False and "speed-up" in c["how"]


@pytest.mark.covers("A-44c")
@pytest.mark.parametrize("case", sorted(FALLBACK))
def test_a44c_a_kind_with_too_few_stages_or_a_negative_fit_takes_the_fit_over_all(tmp_path: Path, case: str) -> None:
    stages = FALLBACK[case]
    st = _by_stage_state(tmp_path, stages)
    r = st.run()
    assert r.returncode == 0, _out(r)
    c = st.gates()["gates"]["cost"]
    a, b = _ols(_points(stages))
    assert a >= 0 and b >= 0  # the fixture's construction: the fit over all is usable
    assert c["wave_model"] == "by_stage" and c["fits"]["all"]["used"] is True, c["fits"]
    assert c["fits"]["all"]["a"] == pytest.approx(float(a), abs=1e-4)
    assert c["fits"]["all"]["b"] == pytest.approx(float(b), abs=1e-5)
    if case == "negative-slope":
        assert c["fits"][K_YES]["b"] < 0 and c["fits"][K_YES]["used"] is False
    else:
        assert K_YES not in c["fits"] or c["fits"][K_YES]["used"] is False
    gbp = _chain_gbp(st)
    for s in CHAIN:
        assert c["chain_terms"][s]["fit"] == "all", c["chain_terms"]
    assert c["terms"]["wave_h"] == pytest.approx(sum(float(a) + float(b) * gbp[s] for s in CHAIN), abs=0.01)


@pytest.mark.covers("A-44c")
def test_a44c_a_resumed_stage_is_timed_from_the_wave_s_restart_line(tmp_path: Path) -> None:
    st = State(tmp_path)

    def say(t: str, body: str) -> str:
        return f"2026-12-{t} UTC stage_wave: {body}"
    st.wave_log([  # the shapes of r26.12.1's wave log on the instance (2026-12-09)
        say("09 00:29:00", "start (pid 1): stages LR2 SAG1 NX1; resume none; wave w0; sharing on"),
        say("09 00:30:00", "stage LR2: start"),
        say("09 03:28:27", "stage LR2: end, exit 0, backup marker present"),
        say("09 03:28:27", "stage SAG1: start"),
        say("09 03:28:28", "STOPPED at stage SAG1 mode queue: exit 1; read the queue.out and driver.log"),
        say("09 03:31:45", "start (pid 190176): stages SAG1 NX1; resume SAG1 from mode estimate; wave w1"),
        say("09 03:32:45", "stage SAG1 mode estimate: start (resume)"),
        say("09 03:40:00", "stage SAG1 mode estimate: end, exit 0, marker present"),
        say("09 03:40:00", "stage SAG1 mode rehearse: start (resume)"),
        say("09 09:59:59", "stage SAG1: end (resumed from estimate), passed"),
        say("09 10:00:00", "stage NX1: start"),
        say("09 20:00:50", "stage NX1: end, exit 0, backup marker present"),
        say("09 20:00:50", "done: every stage of the wave passed (LR2 SAG1 NX1)"),
    ])
    r = st.run()
    assert r.returncode == 0, _out(r)
    h = st.gates()["gates"]["cost"]["stage_wall_h"]
    assert h["LR2"] == pytest.approx((2 * HOURS + 58 * 60 + 27) / HOURS, abs=1e-3)  # not from the wave's own start
    # 1 s before the stop, then from the restart line (03:31:45), not the first resume line, to NX1's start
    assert h["SAG1"] == pytest.approx((1 + 6 * HOURS + 28 * 60 + 15) / HOURS, abs=1e-3)
    assert h["NX1"] == pytest.approx(NX1_S / HOURS, abs=1e-3)


@pytest.mark.covers("A-44c")
def test_a44c_chain_new_gbp_from_the_ownership_step_once_it_has_run(tmp_path: Path) -> None:
    st = State(tmp_path)
    st.ownership(stage_new_bases={"AA1": 400_000_000_000, "AA2": 283_038_000_000})
    _w(st.p / "ownership.DONE", "2026-12-10T09:00:00Z\n")  # a relaunch after the ownership step
    r = st.run()
    assert r.returncode == 0, _out(r)
    c = st.gates()["gates"]["cost"]
    assert c["chain_terms"]["AA1"]["new_gbp"] == pytest.approx(400.0)
    assert c["chain_terms"]["AA2"]["new_gbp"] == pytest.approx(283.038)
    assert "ownership" in c["chain_new_gbp_basis"] and "measured" in c["chain_new_gbp_basis"]


@pytest.mark.covers("A-44c")
def test_a44c_without_retire_prev_nothing_is_retired(tmp_path: Path) -> None:
    st = State(tmp_path)
    r = st.run()
    assert r.returncode == 0, _out(r)
    assert not any(ln.startswith("retire\t") for ln in st.dry_log())
    assert not (st.p / "retire.DONE").exists() and not (st.p / "retire.log").exists()


@pytest.mark.covers("A-44c")
def test_a44c_retire_prev_retires_r26_12_1_after_the_train_rehearsal_and_before_the_wave(tmp_path: Path) -> None:
    st = State(tmp_path)
    st.archived("r26.12.1")  # what the retire would write
    before = _listing(st.base)
    r = st.run(RETIRE_PREV="1")
    assert r.returncode == 0, _out(r)
    assert (st.p / "retire.DONE").exists() and (st.p / "RELAY_READY").exists()
    log = st.dry_log()
    names = [ln.split("\t", 1)[0] for ln in log]
    # card A-44d: the retire follows train_rh and wait_relayed
    assert names.index("ownership") < names.index("train_rh") < names.index("retire") < names.index("wave")
    plog = (st.p / "pipeline.log").read_text()
    assert plog.index("inputs done") < plog.index("train_rh done") < plog.index("retire done")
    cmd = next(ln for ln in log if ln.startswith("retire\t"))
    tar = st.backups / "added_r26_12_1.tar"
    sha = _sha_file(tar)
    for tok in ("singularity exec --cleanenv", f"--bind {st.base}", f"PYTHONPATH={st.p / 'tree' / 'src'}",
                "python -m biobox.cli release retire", f"--root {st.root}", "--release r26.12.1",
                "--keep-latest 0", f"--tar {tar}={sha}",
                f"--copy tower:/mnt/user/research-bulk/bio-box/root_backups/added_r26_12_1.tar={sha}"):
        assert tok in cmd, f"the retire command lacks {tok}: {cmd}"
    assert "--profile" not in cmd  # as the r26.12.1 pipeline's retire step ran it
    assert (st.p / "retire.log").exists()
    after = _listing(st.base)
    own = (st.p, st.work, st.rhwork)
    allowed = (*(str(d.relative_to(st.base)) + "/" for d in own), "root_backups/added_r26_12_2.tar")
    changed = sorted(k for k in set(before) | set(after)
                     if before.get(k) != after.get(k) and not k.startswith(allowed))
    assert not changed, f"files outside the pipeline's own directories were written or removed: {changed}"


@pytest.mark.covers("A-44c")
def test_a44c_a_failed_retire_writes_failed_before_the_wave(tmp_path: Path) -> None:
    st = State(tmp_path)
    st.archived("r26.12.1")
    r = st.run(RETIRE_PREV="1", DRY_FAIL="retire")
    assert r.returncode == 1, _out(r)
    assert "\tretire\t" in st.failed() and "retire.log" in st.failed(), st.failed()
    assert not (st.p / "retire.DONE").exists()
    assert not any(ln.startswith("wave\t") for ln in st.dry_log())  # card A-44d: train_rh runs before the retire


@pytest.mark.covers("A-44c")
def test_a44c_a_retire_that_leaves_no_archived_record_writes_failed(tmp_path: Path) -> None:
    st = State(tmp_path)
    r = st.run(RETIRE_PREV="1")
    assert r.returncode == 1, _out(r)
    assert "\tretire\t" in st.failed() and "archived/release=r26.12.1.json" in st.failed(), st.failed()
    assert not any(ln.startswith("wave\t") for ln in st.dry_log())  # card A-44d: train_rh runs before the retire


@pytest.mark.covers("A-44c")
def test_a44c_retire_only_when_the_tower_verified_gate_passed(tmp_path: Path) -> None:
    st = State(tmp_path)
    st.archived("r26.12.1")
    _w(st.p / "gates.DONE", "2026-12-10T09:00:00Z\n")  # a gate record whose tower_verified did not pass
    _w(st.p / "wait_relayed.DONE", "2026-12-10T09:30:00Z\n")  # card A-44d: else that step checks the gate again
    _w(st.p / "GATES.json", json.dumps({"pass": False, "gates": {"tower_verified": {"pass": False}}}))
    r = st.run(RETIRE_PREV="1")
    assert r.returncode == 1, _out(r)
    assert "\tretire\t" in st.failed() and "tower_verified" in st.failed(), st.failed()
    assert not any(ln.startswith("retire\t") for ln in st.dry_log())


# --------------------------------------------------------------------------------------------------------------------
# card A-44d: the chain starts at r26.12.1's RELAY_READY and waits for its RELAYED (and tower's sums) only after the
# train rehearsal, before the tower_verified gate, the retire and the wave

GATES_BUT_TOWER = {"train_done", "train_check", "examples", "no_guard_stop", "nr50_peak", "disk", "cost", "inputs"}


def _poll(cond, timeout: float = 120.0) -> bool:
    """A condition polled until it holds or the timeout passes (AGENTS §5.3: no sleep stands for a state)."""
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        if cond():
            return True
        time.sleep(0.05)
    return False


def _read(p: Path) -> str:
    try:
        return p.read_text()
    except OSError:
        return ""


@pytest.mark.covers("A-44d")
def test_a44d_at_relay_ready_the_chain_runs_through_train_rh_then_waits_for_relayed(tmp_path: Path) -> None:
    st = State(tmp_path)
    st.archived("r26.12.1")  # what the retire would write
    (st.p1 / "RELAYED").unlink()  # r26.12.1 at RELAY_READY: its relay of the release tar still running
    sums = st.p / "tower" / "SHA256SUMS.r26_12_1"
    sums.unlink()
    out = tmp_path / "chain.out"
    with open(out, "w") as fh:
        proc = subprocess.Popen(["bash", str(PIPE)], env=st.env(RETIRE_PREV="1", POLL_S="1", WAIT_PREV_S="600"),
                                stdout=fh, stderr=subprocess.STDOUT, text=True)
    try:
        waiting = _poll(lambda: "wait_relayed: waiting" in _read(st.p / "state") or proc.poll() is not None)
        assert waiting and proc.poll() is None, f"the chain did not wait for RELAYED:\n{_read(out)[-4000:]}"
        for step in ("wait", "tree", "split_sums", "metrics", "gates", "ownership", "promote", "inputs", "train_rh"):
            assert (st.p / f"{step}.DONE").exists(), f"{step} did not run before RELAYED:\n{_read(out)[-4000:]}"
        for step in ("wait_relayed", "retire", "wave"):
            assert not (st.p / f"{step}.DONE").exists(), f"{step} ran before RELAYED"
        names = [ln.split("\t", 1)[0] for ln in st.dry_log()]
        assert "train_rh" in names and "retire" not in names and "wave" not in names, names
        g = st.gates()  # every gate but tower_verified, computed and passed at RELAY_READY
        assert set(g["gates"]) == GATES_BUT_TOWER and g["pass"] is True, g
        assert not (st.p / "FAILED").exists()

        _w(sums, st.tower_sums_text)  # tower_relay.sh attest, once r26.12.1's relay has written RELAYED
        _w(st.p1 / "RELAYED", "2026-12-10T08:00:00Z\n")
        rc = proc.wait(timeout=120)
    finally:
        if proc.poll() is None:
            proc.kill()
            proc.wait()
    assert rc == 0, _read(out)[-4000:]
    assert (st.p / "wait_relayed.DONE").exists() and (st.p / "retire.DONE").exists()
    assert (st.p / "RELAY_READY").exists()
    g = st.gates()
    assert set(g["gates"]) == GATES_BUT_TOWER | {"tower_verified"} and g["pass"] is True, g
    assert g["gates"]["tower_verified"]["pass"] is True and g["gates"]["tower_verified"]["value"] == "3 of 3"
    names = [ln.split("\t", 1)[0] for ln in st.dry_log()]
    assert names.index("ownership") < names.index("train_rh") < names.index("retire") < names.index("wave") \
        < names.index("train"), names
    plog = (st.p / "pipeline.log").read_text()
    assert (plog.index("inputs done") < plog.index("train_rh done") < plog.index("wait_relayed done")
            < plog.index("retire done") < plog.index("wave done")), plog


@pytest.mark.covers("A-44d")
def test_a44d_a_missing_tower_line_fails_tower_verified_after_train_rh(tmp_path: Path) -> None:
    st = State(tmp_path)
    st.archived("r26.12.1")
    f = st.p / "tower" / "SHA256SUMS.r26_12_1"
    f.write_text("".join(ln + "\n" for ln in f.read_text().splitlines() if "grare2" not in ln))
    r = st.run(RETIRE_PREV="1")
    assert r.returncode == 1, _out(r)
    assert "\twait_relayed\t" in st.failed() and "tower_verified" in st.failed(), st.failed()
    assert (st.p / "gates.DONE").exists() and (st.p / "train_rh.DONE").exists()
    assert not (st.p / "wait_relayed.DONE").exists() and not (st.p / "retire.DONE").exists()
    names = [ln.split("\t", 1)[0] for ln in st.dry_log()]
    assert "train_rh" in names and "retire" not in names and "wave" not in names, names
    g = st.gates()
    assert g["pass"] is False and [k for k, v in g["gates"].items() if not v["pass"]] == ["tower_verified"], g
    assert g["gates"]["tower_verified"]["missing"] == ["added_grare2.tar"]


@pytest.mark.covers("A-44d")
def test_a44d_no_relayed_times_out_after_train_rh(tmp_path: Path) -> None:
    st = State(tmp_path)
    (st.p1 / "RELAYED").unlink()
    r = st.run()
    assert r.returncode == 1, _out(r)
    assert "\twait_relayed\t" in st.failed() and "RELAYED" in st.failed(), st.failed()
    assert (st.p / "train_rh.DONE").exists() and set(st.gates()["gates"]) == GATES_BUT_TOWER
    assert not any(ln.startswith("wave\t") for ln in st.dry_log())


@pytest.mark.covers("A-44d")
def test_a44d_wait_is_for_relay_ready_and_reports_the_previous_failed(tmp_path: Path) -> None:
    st = State(tmp_path)
    (st.p1 / "RELAY_READY").unlink()  # RELAYED and tower's sums are there: the wait's marker is RELAY_READY alone
    _w(st.p1 / "FAILED", "2026-12-10T07:00:00Z\ttrain\tfixture stop of r26.12.1\n")
    r = st.run()
    assert r.returncode == 1, _out(r)
    assert "\twait\t" in st.failed() and "RELAY_READY" in st.failed(), st.failed()
    assert not (st.p / "GATES.json").exists() and not st.dry_log()
    assert "its FAILED: 2026-12-10T07:00:00Z\ttrain\tfixture stop of r26.12.1" in (st.p / "pipeline.log").read_text()
    assert (st.p1 / "FAILED").read_text() == "2026-12-10T07:00:00Z\ttrain\tfixture stop of r26.12.1\n"


@pytest.mark.covers("A-44d")
def test_a44d_a_relaunch_after_an_old_rule_wait_runs_wait_relayed(tmp_path: Path) -> None:
    st = State(tmp_path)
    (st.p1 / "RELAY_READY").unlink()
    _w(st.p / "wait.DONE", "2026-12-10T08:05:00Z\n")  # written by the old rule (RELAYED and tower's sums)
    r = st.run()
    assert r.returncode == 0, _out(r)
    assert (st.p / "wait_relayed.DONE").exists() and (st.p / "RELAY_READY").exists()
    g = st.gates()
    assert g["pass"] is True and g["gates"]["tower_verified"]["pass"] is True, g
    plog = (st.p / "pipeline.log").read_text()
    assert plog.index("train_rh done") < plog.index("wait_relayed done") < plog.index("wave done")
