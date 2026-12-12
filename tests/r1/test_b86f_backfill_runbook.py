"""Ring R1, card B-86f (DEC-109; DEC-120; planning/design/B-86_idle_backfill.md §5): the OCI launcher of the
idle-capacity backfill, `scripts/oci/backfill_run.sh`, on a fake host.

The host's tools are stubs on PATH: `systemd-run` records its call and marks the unit active, `systemctl` answers
`is-active` and `list-units` from a directory of active units and records every call, `singularity` records its call
and runs the command after the image with this interpreter (so the launcher's preflight, the profile, `refdb.yaml` and
HMM check, runs for real against fixture files), `sleep` returns at once. The slice's units are directories of a fake
cgroup tree. Nothing is started for real.

- `start` runs the host controller (`backfill_gate.py control`, the profile's slice, `MemoryMax` and roots) in a unit
  of its own outside the slice, waits until it is active, and only then the driver (`bio-box backfill run` in the
  image, Pfam `39.0` at `--rate-factor 1.574`) in a unit of the slice; `check` prints both and starts nothing.
- It refuses, starting nothing: while a unit not named `biobox-bf-*` is in the slice (the DEC-120 staging units),
  naming it; while `oci-r26121-pipeline` or a `c46-train-*` unit is active; on `<root>/STOP` or `<side>/STOP`; when
  the HMM is not `refdb.yaml`'s `pfam 39.0` file (bytes, sha256) or not readable as stored; without the profile's
  slice; while the driver runs; when systemd gives no answer. Without an active controller no driver starts.
- It never touches another unit: its only `systemctl` calls are `is-active` and `list-units`, every unit it starts
  is `biobox-bf-*`, and the `r26.12.2` chain's and stage units neither block it nor appear in its calls.
- `stop` writes `<side>/STOP` and waits for the backfill's units to end; it stops no unit itself.
"""

from __future__ import annotations

import gzip
import hashlib
import io
import os
import subprocess
import sys
from pathlib import Path

import pyhmmer
import pytest
import yaml

pytestmark = pytest.mark.covers("B-86f")  # ring R1 by its directory (tests/conftest.py)

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "scripts" / "oci" / "backfill_run.sh"
OCI_PROFILE = REPO / "profiles" / "oci_bm_opt3.yaml"
SLICE = "biobox_backfill.slice"
SEQ = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGDEDRLELEWHQALLRGEMPQTIGGGIGQSRLTMLLLQLPHIGQVQAGVWPAACRESLANLLLKWHRLRG"

STUBS = {
    "systemd-run": r"""#!/bin/sh
{ printf 'systemd-run'; for a in "$@"; do printf '\t%s' "$a"; done; echo; } >> "$CAPTURE"
unit=""
for a in "$@"; do case "$a" in --unit=*) unit=${a#--unit=} ;; esac; done
[ -e "$FAKE/fail_start/$unit" ] && exit 1
[ -e "$FAKE/never_active/$unit" ] || touch "$FAKE/active/$unit.service"
exit 0
""",
    "systemctl": r"""#!/bin/sh
{ printf 'systemctl'; for a in "$@"; do printf '\t%s' "$a"; done; echo; } >> "$CAPTURE"
[ "$1" = --user ] && shift
cmd=$1; shift
case "$cmd" in
  is-active)
    u=""
    for a in "$@"; do case "$a" in --*) ;; *) u=$a ;; esac; done
    case "$u" in *.*) ;; *) u=$u.service ;; esac
    if [ -e "$FAKE/active/$u" ]; then
      [ -e "$FAKE/dies/$u" ] && rm -f "$FAKE/active/$u"
      echo active; exit 0
    fi
    echo inactive; exit 3 ;;
  list-units)
    [ -e "$FAKE/list_fails" ] && exit 1
    for f in "$FAKE"/active/*; do
      [ -e "$f" ] || continue
      n=${f##*/}
      for a in "$@"; do
        case "$a" in --*) continue ;; esac
        case "$n" in $a) printf '%s loaded active running fake\n' "$n"; break ;; esac
      done
    done
    exit 0 ;;
esac
exit 0
""",
    "singularity": r"""#!/bin/sh
{ printf 'singularity'; for a in "$@"; do printf '\t%s' "$a"; done; echo; } >> "$CAPTURE"
shift
while [ $# -gt 0 ]; do
  case "$1" in --cleanenv) shift ;; --bind) shift 2 ;; --env) export "$2"; shift 2 ;; *) break ;; esac
done
shift
if [ "$1" = python ]; then shift; exec "$REAL_PYTHON" "$@"; fi
exec "$@"
""",
    "sleep": "#!/bin/sh\nexit 0\n",
}


def _hmm_bytes() -> bytes:
    alphabet = pyhmmer.easel.Alphabet.amino()
    builder = pyhmmer.plan7.Builder(alphabet, seed=42)
    background = pyhmmer.plan7.Background(alphabet)
    seq = pyhmmer.easel.TextSequence(name=b"fix0", sequence=SEQ).digitize(alphabet)
    hmm, _, _ = builder.build(seq, background)
    hmm.name = b"fix0"
    hmm.accession = b"PF99999.1"
    hmm.cutoffs.gathering = (25.0, 25.0)
    buf = io.BytesIO()
    hmm.write(buf)
    return buf.getvalue()


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def _refdb(path: Path, hmm: Path, **over) -> Path:
    entry = {"name": "pfam", "version": "39.0", "file": "Pfam-A.hmm.gz", "sha256": _sha(hmm),
             "bytes": hmm.stat().st_size, "models": 1, "cutoff": "gathering"}
    entry.update(over)
    other = {"name": "pfam", "version": "38.2", "file": "Pfam-A.hmm.gz", "sha256": "0" * 64, "bytes": 1}
    path.write_text(yaml.safe_dump({"version": 1, "databases": [other, entry]}))
    return path


class Host:
    """A fake OCI host: stubs, a cgroup tree, a data root, a backfill root, a profile, an HMM and a refdb."""

    def __init__(self, tmp: Path, *, hmm: str = "gz", slice_key: bool = True):
        self.tmp = tmp
        self.fake = tmp / "fake"
        for d in ("bin", "active", "never_active", "dies", "fail_start"):
            (self.fake / d).mkdir(parents=True)
        for name, body in STUBS.items():
            p = self.fake / "bin" / name
            p.write_text(body)
            p.chmod(0o755)
        self.capture = tmp / "capture.tsv"
        self.capture.write_text("")
        self.base = tmp / "if2453"
        self.root = self.base / "oci_root"
        self.root.mkdir(parents=True)
        self.side = self.base / "bio-box" / "backfill" / "root"
        self.logs = self.side.parent / "logs"
        self.image = self.base / "runtime" / "images" / "bio-box_faec1f4.sif"
        self.image.parent.mkdir(parents=True)
        self.image.write_bytes(b"not an image")
        self.cg = tmp / "cgroup"
        uid = os.getuid()
        self.slice_dir = self.cg / f"user.slice/user-{uid}.slice/user@{uid}.service/{SLICE}"
        text = OCI_PROFILE.read_text().replace("backfill_root: /tmp/if2453/bio-box/backfill/root",
                                               f"backfill_root: {self.side}")
        assert str(self.side) in text
        if not slice_key:
            text = "\n".join(x for x in text.splitlines() if not x.startswith("backfill_slice:")) + "\n"
        self.profile = tmp / "oci_bm_opt3.yaml"
        self.profile.write_text(text)
        pfam = self.base / "runtime" / "pfam_39_0"
        pfam.mkdir(parents=True)
        raw = _hmm_bytes()
        if hmm == "gz":
            self.hmm = pfam / "Pfam-A.hmm.gz"
            self.hmm.write_bytes(gzip.compress(raw, mtime=0))
        elif hmm == "plain":
            self.hmm = pfam / "Pfam-A.hmm"
            self.hmm.write_bytes(raw)
        else:  # plain text stored under a .gz name: refdb may list it, the driver cannot read it
            self.hmm = pfam / "Pfam-A.hmm.gz"
            self.hmm.write_bytes(raw)
        self.refdb = _refdb(tmp / "refdb.yaml", self.hmm)

    def active(self, *units: str) -> None:
        for u in units:
            (self.fake / "active" / u).touch()

    def in_slice(self, *units: str) -> None:
        for u in units:
            (self.slice_dir / u).mkdir(parents=True)

    def run(self, mode: str, **env) -> subprocess.CompletedProcess:
        e = {**{k: v for k, v in os.environ.items() if k not in ("STAGES", "FIRST", "JOBS", "CPUS")},
             "PATH": f"{self.fake / 'bin'}:{os.environ['PATH']}", "CAPTURE": str(self.capture),
             "FAKE": str(self.fake), "REAL_PYTHON": sys.executable, "BASE": str(self.base), "ROOT": str(self.root),
             "PROFILE": str(self.profile), "IMAGE": str(self.image), "HMM": str(self.hmm), "REFDB": str(self.refdb),
             "CGROUP_ROOT": str(self.cg), "WAIT_ACTIVE_S": "3", "SETTLE_S": "1", "STOP_WAIT_S": "3"}
        e.update(env)
        return subprocess.run(["bash", str(SCRIPT), mode], env=e, capture_output=True, text=True, timeout=300)

    def calls(self) -> list[list[str]]:
        return [line.split("\t") for line in self.capture.read_text().splitlines() if line]

    def launches(self) -> list[list[str]]:
        return [c for c in self.calls() if c[0] == "systemd-run"]


def _unit(call: list[str]) -> str:
    return next(a.removeprefix("--unit=") for a in call if a.startswith("--unit="))


def _after(call: list[str], word: str) -> list[str]:
    return call[call.index(word) + 1:]


def _bio_box_check(args: list[str]) -> list[str]:
    sys.path.insert(0, str(REPO / "tests" / "r0"))
    import test_runbook
    return test_runbook.check_bio_box(args)


@pytest.fixture
def host(tmp_path):
    return Host(tmp_path)


def test_the_script_parses():
    r = subprocess.run(["bash", "-n", str(SCRIPT)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr


def test_start_runs_the_controller_outside_the_slice_then_the_driver_in_it(host):
    r = host.run("start")
    assert r.returncode == 0, r.stdout + r.stderr
    ctl, drv = host.launches()
    assert _unit(ctl) == "biobox-bf-control" and _unit(drv) == "biobox-bf-1"
    assert not [a for a in ctl[:ctl.index("-I")] if a.startswith("--slice")], ctl  # systemd-run's own options
    assert "--user" in ctl and "--collect" in ctl
    cmd = _after(ctl, "-I")
    assert cmd == [str(REPO / "src/biobox/backfill_gate.py"), "control", "--slice", SLICE, "--mem-max", "32G",
                   "--root", str(host.root), "--side", str(host.side), "--shard-threads", "4",
                   "--jsonl", str(host.logs / "control.jsonl")]
    assert f"--slice={SLICE}" in drv and "--user" in drv and "--collect" in drv
    for prop in ("MemoryMax=32G", "MemorySwapMax=0", "OOMScoreAdjust=1000"):
        assert prop in drv, (prop, drv)
    assert "/sys/fs/cgroup:/sys/fs/cgroup:ro" in drv  # run-step reads its cgroup in the image, as pod_run.sh binds it
    args = _after(drv, "biobox.cli")
    assert args == ["backfill", "run", "--profile", str(host.profile), "--root", str(host.root), "--side",
                    str(host.side), "--library", "pfam", "39.0", str(host.hmm), "gathering", "--rate-factor", "1.574",
                    "--cpus", "4", "--jobs", "8"]
    assert _bio_box_check(args) == []
    calls = host.calls()
    i_ctl, i_drv = calls.index(ctl), calls.index(drv)
    seen = [i for i, c in enumerate(calls) if c[0] == "systemctl" and "is-active" in c
            and any(a.startswith("biobox-bf-control") for a in c)]
    assert seen and i_ctl < min(x for x in seen if x > i_ctl) < i_drv
    assert (host.logs / "launch.log").is_file()


def test_check_prints_both_launches_and_starts_nothing(host):
    r = host.run("check")
    assert r.returncode == 0, r.stdout + r.stderr
    assert host.launches() == []
    assert "backfill_gate.py control" in r.stdout and "backfill run" in r.stdout and "--rate-factor 1.574" in r.stdout
    assert not host.logs.exists() and not host.side.exists()


def test_stages_and_first_are_passed_through(host):
    r = host.run("start", STAGES="O4,GRARE1", FIRST="SAG1", JOBS="6", CPUS="2")
    assert r.returncode == 0, r.stdout + r.stderr
    args = _after(host.launches()[1], "biobox.cli")
    assert args[args.index("--stages") + 1] == "O4,GRARE1" and args[args.index("--first") + 1] == "SAG1"
    assert args[args.index("--jobs") + 1] == "6" and args[args.index("--cpus") + 1] == "2"
    assert _bio_box_check(args) == []
    ctl = host.launches()[0]
    assert ctl[ctl.index("--shard-threads") + 1] == "2"


@pytest.mark.parametrize("unit", ["c105-jgiextv1.service", "stage-jlr1a.service", "run-r0123.scope"])
def test_refuses_while_another_unit_is_in_the_slice(host, unit):
    host.in_slice("biobox-bf-9.service", unit)
    r = host.run("start")
    assert r.returncode == 2, r.stdout + r.stderr
    assert unit in r.stdout + r.stderr
    assert host.launches() == []


def test_a_backfill_unit_in_the_slice_does_not_refuse(host):
    host.in_slice("biobox-bf-9.service")
    r = host.run("start")
    assert r.returncode == 0, r.stdout + r.stderr


@pytest.mark.parametrize("unit", ["oci-r26121-pipeline.service", "c46-train-rel-3.service",
                                  "c46-train-admit-1.service", "c46-train-pack-2.scope"])
def test_refuses_while_r26121_or_a_train_runs(host, unit):
    host.active(unit)
    r = host.run("start")
    assert r.returncode == 2, r.stdout + r.stderr
    assert unit in r.stdout + r.stderr
    assert host.launches() == []


def test_never_touches_the_chain_or_stage_units(host):
    others = ["oci-r26122-chain.service", "oci-r26122-metrics.service", "o4-1.service", "c46-rh-rel-1.service",
              "oci-wave-r26-12-1.service", "grare1-3.service"]
    host.active(*others)
    r = host.run("start")
    assert r.returncode == 0, r.stdout + r.stderr
    for c in host.calls():
        if c[0] == "systemctl":
            verb = [a for a in c[1:] if not a.startswith("-")][0]
            assert verb in ("is-active", "list-units"), c
            if verb == "is-active":
                assert [a for a in c if a.startswith("biobox-bf-")], c
        if c[0] == "systemd-run":
            assert _unit(c).startswith("biobox-bf-"), c
        assert not [o for o in others if any(o.removesuffix(".service") in a for a in c)], c


@pytest.mark.parametrize("where", ["root", "side"])
def test_refuses_on_stop(host, where):
    d = host.root if where == "root" else host.side
    d.mkdir(parents=True, exist_ok=True)
    (d / "STOP").write_text("x")
    r = host.run("start")
    assert r.returncode == 75, r.stdout + r.stderr
    assert str(d / "STOP") in r.stdout + r.stderr
    assert host.launches() == []


@pytest.mark.parametrize("bad", ["sha256", "bytes", "models", "missing"])
def test_refuses_an_hmm_that_is_not_refdbs(host, bad):
    if bad == "sha256":
        b = bytearray(host.hmm.read_bytes())
        b[-1] ^= 1
        host.hmm.write_bytes(bytes(b))
    elif bad == "bytes":
        _refdb(host.refdb, host.hmm, bytes=host.hmm.stat().st_size + 1)
    elif bad == "models":
        _refdb(host.refdb, host.hmm, models=2)
    else:
        _refdb(host.refdb, host.hmm, version="39.1")
    r = host.run("start")
    assert r.returncode == 2, r.stdout + r.stderr
    assert "refused" in r.stdout + r.stderr
    assert host.launches() == []


def test_refuses_an_hmm_the_driver_cannot_read_as_stored(tmp_path):
    h = Host(tmp_path, hmm="plain_named_gz")
    r = h.run("start")
    assert r.returncode == 2, r.stdout + r.stderr
    assert "not readable as stored" in r.stdout + r.stderr
    assert h.launches() == []


def test_a_plain_hmm_listed_in_refdb_is_accepted(tmp_path):
    h = Host(tmp_path, hmm="plain")
    r = h.run("start")
    assert r.returncode == 0, r.stdout + r.stderr
    assert str(h.hmm) in h.launches()[1]


def test_the_default_refdb_entry_is_pfam_39_0(host):
    """Unset, REFDB is the tree's refdb.yaml, whose `pfam 39.0` entry the fixture HMM is not."""
    r = host.run("check", REFDB="")
    out = r.stdout + r.stderr
    assert r.returncode == 2, out
    assert "658389433" in out and "277356d1ceeba7ed3fc554bfe0ad58fdd87e52c26c1cf490cc90610dbc098f0e" in out


def test_refuses_without_the_profiles_slice(tmp_path):
    h = Host(tmp_path, slice_key=False)
    r = h.run("start")
    assert r.returncode == 2, r.stdout + r.stderr
    assert "backfill_slice" in r.stdout + r.stderr
    assert h.launches() == []


def test_no_driver_without_an_active_controller(host):
    (host.fake / "never_active" / "biobox-bf-control").touch()
    r = host.run("start")
    assert r.returncode != 0, r.stdout + r.stderr
    assert [_unit(c) for c in host.launches()] == ["biobox-bf-control"]
    assert "controller" in r.stdout + r.stderr


def test_no_driver_when_the_controller_exits_after_its_start(host):
    (host.fake / "dies" / "biobox-bf-control.service").touch()
    r = host.run("start")
    assert r.returncode != 0, r.stdout + r.stderr
    assert [_unit(c) for c in host.launches()] == ["biobox-bf-control"]


def test_no_driver_when_the_controller_cannot_start(host):
    (host.fake / "fail_start" / "biobox-bf-control").touch()
    r = host.run("start")
    assert r.returncode != 0, r.stdout + r.stderr
    assert [_unit(c) for c in host.launches()] == ["biobox-bf-control"]


def test_a_running_controller_is_kept(host):
    host.active("biobox-bf-control.service")
    r = host.run("start")
    assert r.returncode == 0, r.stdout + r.stderr
    assert [_unit(c) for c in host.launches()] == ["biobox-bf-1"]


def test_refuses_while_the_driver_runs(host):
    host.active("biobox-bf-1.service")
    r = host.run("start")
    assert r.returncode == 2, r.stdout + r.stderr
    assert "biobox-bf-1" in r.stdout + r.stderr
    assert host.launches() == []


def test_refuses_when_systemd_gives_no_answer(host):
    (host.fake / "list_fails").touch()
    r = host.run("start")
    assert r.returncode == 2, r.stdout + r.stderr
    assert host.launches() == []


def test_stop_writes_the_side_stop_and_waits_for_the_units(host):
    r = host.run("stop")
    assert r.returncode == 0, r.stdout + r.stderr
    assert (host.side / "STOP").is_file()
    assert host.launches() == []
    for c in host.calls():
        if c[0] == "systemctl":
            assert [a for a in c[1:] if not a.startswith("-")][0] in ("is-active", "list-units"), c


def test_stop_reports_a_unit_still_running_and_keeps_the_stop(host):
    host.active("biobox-bf-1.service")
    r = host.run("stop")
    assert r.returncode == 1, r.stdout + r.stderr
    assert "biobox-bf-1" in r.stdout + r.stderr
    assert (host.side / "STOP").is_file()
    assert [c for c in host.calls() if c[0] == "systemctl" and "stop" in c] == []
