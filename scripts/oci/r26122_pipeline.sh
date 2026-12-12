#!/bin/bash
# Card A-44: the headless r26.12.2 build on the OCI instance, chained after r26.12.1, with its gates checked by script
# (oracle-compute.md §8.4; PI 2026-12-09: "1, 4, 5, then 2"). Generalised from the r26.12.1 pipeline as it ran
# (oci_r26121_pipeline_resume.sh; oracle-compute.md §1.2), with what that build taught:
#  - its train rehearsal ran beside the wave and was refused (release_train.sh's host-wide lock, card A-12): here the
#    train rehearsal, and every stage rehearsal of the wave (stage_wave.sh --rehearse-kinds, card B-85), run before
#    the first stage is built, never beside a build;
#  - SAG1's inputs were an earlier variant and the wave stopped at SAG1: here every stage's SUM= files are read at its
#    INPUTS path before the wave (as check_r26121_sums.py did), and a failure names the stage;
#  - the instance billed while people decided between steps: here r26.12.1's RELAY_READY starts the chain (card A-44d),
#    and the gates of oracle-compute.md §8.3 are checked from files on the instance and tower's verified sums;
#  - only the tower_verified gate and the retire need r26.12.1's relay finished (card A-44d): every step up to the
#    train rehearsal runs beside the relay of r26.12.1's release tar, and the chain waits for RELAYED only after it.
#
# Steps, in order; each writes $P/<step>.DONE and a relaunch skips the finished ones:
#   wait         r26.12.1's RELAY_READY ($P1/RELAY_READY: its train and release tar done), looked for every POLL_S, at
#                most WAIT_PREV_S; its FAILED, if any, is logged while waiting. A wait.DONE the old rule wrote stands.
#   tree         TREE_SRC copied to $P/tree; the promoted confs are written there, never into TREE_SRC.
#   split_sums   in that copy, each chain template's SUM= lines replaced by its split set's (B-82 Part 2's sidecar,
#                SPLIT_SUMS, read by stage), so the gates, the ownership, the confs and the inputs check all use them.
#   metrics      oci_metrics.py in its own unit until $P/RELAYED (or 336 h).
#   gates        every gate of card A-44 but tower_verified into $P/GATES.json (value, threshold, pass); one failed gate
#                writes FAILED. Card B-97b: nr50_peak projects the split train's NR50 step 0 (NR50_PREFILTER_SPLIT=1,
#                N from the tree's own ladder) and fails when the ladder refuses; with RETIRE_PREV=1 the disk gate
#                credits the bytes the retire (before the wave) frees. Card C-106: with TAR_DIR or TRAIN_TMP on a
#                volume, the disk gate sums each filesystem apart, each against its own limit.
#   ownership    card A-29's exact contig ownership (a29_r26_11_5_chain.compute) over r26.12.1's root and the chain, in
#                the image, into $P/promote/ownership.json (read only on the root and the inputs).
#   promote      the report checked (no problem, no EXPECT discrepancy, measured new bases within GATE_PROJECTION_MISS
#                of R26122_NEW_GBP, which the gates projected from), then card A-29's promote writes the chain's confs
#                and their note into $P/tree; copies in $P/promoted (recorded in the repository afterwards).
#   inputs       every SUM= file of every promoted conf at its INPUTS path, read only; a failure names the stage.
#   train_rh     release_train.sh rehearse, alone on the host.
#   wait_relayed card A-44d: r26.12.1's RELAYED and tower's verified sums of r26.12.1 ($P/tower/SHA256SUMS.r26_12_1,
#                pushed by `tower_relay.sh attest`), looked for every POLL_S, at most WAIT_PREV_S; then the
#                tower_verified gate, recorded in GATES.json beside the others; a failure writes FAILED.
#   retire       only with RETIRE_PREV=1 (card A-44c, DEC-98 (1); default 0): `bio-box release retire --keep-latest 0`
#                of r26.12.1 as the r26.12.1 pipeline retired r26.11.4, only when the tower_verified gate passed, so
#                that no stage's `after` verifies r26.12.1 in full (B-85 spares only retired releases).
#   wave         stage_wave.sh --rehearse-kinds over the chain (one full rehearsal per conf kind, all before the first
#                stage), CPUS=8 SCAN_JOBS=8 (§8.2 3a), the oci_bm_opt3 profile. RESUME_AT and FROM_MODE resume a wave
#                that stopped (stage_wave.sh --resume-at; the stages keep the rehearsal markers of the first wave).
#   train        release_train.sh run --release r26.12.2.
#   release_tar  added_r26_12_2.tar from the train's root_added.tsv (as stage_driver.sh's backup mode does).
#   relay_ready  the sha256 of every tar this build wrote checked against its record; then RELAY_READY.
# tower_relay.sh pulls each stage's tar as it is written, the rest at RELAY_READY, and writes RELAYED; a person then
# terminates the instance (oracle-compute.md §7 step 4). Nothing else is automatic.
#
# Stops. Any failure writes $P/FAILED (time, step, reason) and exits 1: nothing is retried and no guard stop is lifted
# (DEC-64, DEC-82 (7)); a person reads it and moves it aside. This script never moves, removes or lifts FAILED, and
# refuses to start while it exists. $ROOT/STOP before a step, or a wave that ends on it, stops cleanly: $P/STOPPED, exit
# 3, no FAILED. Without GATES_APPROVED (who approved the thresholds below, and when) nothing starts (exit 2).
#
# Files. The script writes only under $P, $WORK and $RHWORK, and a new added_r26_12_2.tar in BACKUP_DIR (TAR_DIR; dot-temporary
# name, mv -n, never over a file); stage_driver.sh and release_train.sh write the stages' and the train's directories,
# the root and the stage tars, with their own guards. No command here deletes or overwrites a file elsewhere. With
# RETIRE_PREV=1, the bio-box CLI's `release retire` (card A-44c) writes archived/release=r26.12.1.json and removes
# r26.12.1's large release files from the root, under its own guards (C-54, R-04, A-34); the script removes nothing.
#
# DRY_RUN=1: every build and remote command (systemd-run, singularity, stage_wave.sh, release_train.sh) is written to
# $P/dryrun.log as "<step><TAB><command>" instead of being run, and returns 0, or what DRY_FAIL says ("wave:3 train":
# the wave's command returns 3, the train's 1); DRY_STOP_AFTER=<step> writes $ROOT/STOP after that step's command, as a
# person's STOP during it would. Every check reads the files as they are, so a fixture state directory takes the chain
# through each gate and stop (tests/r1/test_a44_oci_pipeline_scripts.py). A dry run refuses BASE=/tmp/if2453.
#
# Launch on the instance (only once the PI has approved the thresholds; oracle-compute.md §8.4), from r26.12.2's own
# tree (the r26.12.1 pipeline still runs from /tmp/if2453/tree; card A-44c); RETIRE_PREV=1 only on the PI's word:
#   systemd-run --user --unit=oci-r26122-chain --collect -E GATES_APPROVED='PI <date>' \
#     -E TREE_SRC=/tmp/if2453/tree_r26122 [-E RETIRE_PREV=1] \
#     -p StandardOutput=append:/tmp/if2453/c46/r26122_chain.log -p StandardError=append:/tmp/if2453/c46/r26122_chain.log \
#     bash /tmp/if2453/tree_r26122/scripts/oci/r26122_pipeline.sh

# ---- Gate thresholds: the card's proposals (card A-44 "Gates", oracle-compute.md §8.3). ---------------------------
# ---- None is approved by the PI yet; the chain does not start without GATES_APPROVED. ------------------------------
GATE_EXAMPLES_MIN=${GATE_EXAMPLES_MIN:-2}             # both worked examples, 0 FAIL, 0 missing; proposed, not approved by the PI
GATE_NR50_PEAK_MAX_GB=${GATE_NR50_PEAK_MAX_GB:-430}   # projected nr50 prefilter peak RSS, GB (MEM=460G); proposed, not approved by the PI
GATE_DISK_MAX_TB=${GATE_DISK_MAX_TB:-3.0}             # projected total use of /tmp (used now + additions + their tars + release tar + scratch + inputs not yet on /tmp), TB; proposed, not approved by the PI (DEC-111: applied with the tars, card A-44b)
GATE_VOL_MAX_FRAC=${GATE_VOL_MAX_FRAC:-0.85}          # card C-106: projected use of any other filesystem the chain writes to (TAR_DIR, TRAIN_TMP), as a fraction of its size; proposed, not approved by the PI
GATE_COST_MARGIN=${GATE_COST_MARGIN:-1.3}             # projected cost x this <= the approved spend; proposed, not approved by the PI
GATE_SPEND_MAX_USD=${GATE_SPEND_MAX_USD:-}            # USD; unset: the credit left (DEC-111, CREDIT_USD less the instance's cost so far); a value overrides it; not approved as a number
GATE_PROJECTION_MISS=${GATE_PROJECTION_MISS:-0.20}    # measured new bases against R26122_NEW_GBP (AGENTS §6); not approved by the PI
GATES_APPROVED=${GATES_APPROVED:-}                    # who approved the thresholds above, and when (recorded in GATES.json)
# The projections' inputs: the gates scale r26.12.1's measured peaks, sizes and hours by these.
R26121_TOTAL_GBP=${R26121_TOTAL_GBP:-438.238}  # derived: r26.12.1's bases (card A-32: 287.03 + 151.205)
R26121_NEW_GBP=${R26121_NEW_GBP:-151.205}      # derived: r26.12.1's new bases (card A-32, r26_11_5_ownership.json)
R26122_NEW_GBP=${R26122_NEW_GBP:-683.038}      # derived: the 19 staged templates 568.342 + C-92's 114.696 (STATUS A1)
PRICE_USD_H=${PRICE_USD_H:-2.712}              # published: BM.Optimized3.36 (oracle-compute.md §2)
# Card A-44b (DEC-111): the cost gate's basis and the spend cap.
SWAP_AFTER=${SWAP_AFTER:-2026-12-09T00:25:00Z}        # measured: the tree swap's STOP (oracle-compute.md §8.1, 2026-12-09); only stages started after it set the rate
CREDIT_USD=${CREDIT_USD:-299.50}                      # measured: promotional credit, OCI Billing, 2026-12-08 ($300.00 less $0.50)
INSTANCE_START=${INSTANCE_START:-2026-12-08T15:37:58Z} # measured: the instance's start (DEC-111)
R26121_REHEARSE_MIN=${R26121_REHEARSE_MIN:-25.1}      # measured: GRARE2's full stage rehearsal, driver.log, 2026-12-08 (oracle-compute.md §8.1)
R26121_BEFORE_MIN=${R26121_BEFORE_MIN:-11.9}          # measured: GRARE1's full before, driver.log, 2026-12-08 (oracle-compute.md §8.1)
GATE_NOW=${GATE_NOW:-}                                # empty: the clock; a UTC time fixes "now" for the spend cap (tests)
GATE_TMP_USED_B=${GATE_TMP_USED_B:-}                  # empty: statvfs of the root's filesystem; bytes fix "used now" (tests)
GATE_FS_TABLE=${GATE_FS_TABLE:-}                      # empty: the filesystems as they are; a dry run only: a file of fake ones, "mount<TAB>size B<TAB>used B" a line (card C-106, tests)

set -uo pipefail

# ---- Paths and the chain ---------------------------------------------------------------------------------------------
BASE=${BASE:-/tmp/if2453}
PREV_REL=r26.12.1
REL=r26.12.2
PREV_US=${PREV_REL//./_}
REL_US=${REL//./_}
P=$BASE/c46/pipeline_$REL_US                  # this chain's own directory
P1=$BASE/c46/pipeline                         # r26.12.1's pipeline (read only)
WORK1=$BASE/c46/train_$PREV_US                # r26.12.1's train (read only)
WORK=$BASE/c46/train_$REL_US                  # this chain's train
RHWORK=$BASE/c46/train_rh_$REL_US             # this chain's train rehearsal
TREE_SRC=${TREE_SRC:-$BASE/tree}
TREE=$P/tree
BSP=$TREE/scripts/stress/build_stage_pod
ROOT=$BASE/oci_root
STAGES_HOME=$BASE/stages
# Card C-106 (DEC-122): a block volume beside the NVMe (oracle-compute.md §4.4). Both empty: today's places, on /tmp.
TAR_DIR=${TAR_DIR:-}      # the stage tars and the release tar; a directory that exists, under BASE (every unit binds BASE)
TRAIN_TMP=${TRAIN_TMP:-}  # release_train.sh's TRAIN_TMP (its scratch and pack build), made by the train in a directory that exists, under BASE; the train's rehearsal takes ${TRAIN_TMP}_rh
BACKUP_DIR=${TAR_DIR:-$BASE/root_backups}
SMALL_BACKUP_DIR=$BASE/root_backups_small
IMAGE=$BASE/runtime/images/bio-box_faec1f4.sif
DIGEST=sha256:d67300aa1321b571fa8da79e74dfccdd87a8dca2e56518f324902efa6b9f098a
R26121_WAVE_LOG=${R26121_WAVE_LOG:-$P1/wave.log}   # r26.12.1's stage_wave.sh log (UTC lines "stage S: start")
R26121_OWNERSHIP=${R26121_OWNERSHIP:-$TREE/planning/measurements/2026-11-27_release_diversity/r26_11_5_ownership.json}  # A-32's record: new Gbp by stage
STAGES_R26121=${STAGES_R26121:-GRARE1 GRARE2 GRARE3 LR2 SAG1 NX1 GV1 EGV1 ECE2 MIR1 SAG2 DPN1 SYM2 LRP1 MIR2 MV2 MVEUKV KAVHIFI INPH2604 GWV1 SAG3 WET1 RMD1 GBRMGD}
# r26.12.2's order (oracle-compute.md §8.2 step 3; the prestage's order, check_r26122_inputs.sh): the PI confirms it.
CHAIN=${CHAIN:-O4 GV2 HROM1 JGIUG1 ARC2 GHM1 SEGC1A SEGC1B PROMGE1 BBSAG1 LR3A LR3B LR4WWA LR4WWB LR4WWC HOLOB1A HOLOB1B SYMPLNT1A SYMPLNT1B EXT2A EXT2B EXT2C PHG2}
PREV_LAST=${STAGES_R26121##* }
# B-82 Part 2's split sets: their SUM= lines, by stage (the templates keep the unsplit sets' lines), a path in the tree.
# The split set of each stage is at the template's INPUTS path (its objects.json names the parts there). Empty: none.
SPLIT_SUMS=${SPLIT_SUMS-planning/measurements/2026-12-08_b82_split_sums.tsv}
# ---- Settings (oracle-compute.md §6 and §8.2 3a) ---------------------------------------------------------------------
WAVE_ENV=(T=72 CPUS=8 SCAN_JOBS=8 Q=72 MEM=460G SCRATCH_MAX_GB=1500)
# Card B-97b (DEC-119 (5)): r26.12.2's NR50 step-0 prefilter runs B-97's fixed target split (release_train.sh passes
# --nr50-prefilter-split to build-stage); a setting of this chain, not read from the launch's environment. The gates
# step projects the nr50_peak gate with it.
NR50_PREFILTER_SPLIT=1
# Card B-102: the saturation step's scope (release_train.sh's SAT_MEM; bb_ro's 16G OOM-killed r26.12.1's at 398 M
# proteins, measured, OCI, 2026-12-12); 128G as the examples' units (EX_MEM), within the 460G build scope's host
TRAIN_ENV=(CAP=72 MEM=460G PACK_PARTS=48 PACK_MEM=256G EX_MEM=128G START_MIN_GB=250 TMP_MIN_GB=100
           NR50_PREFILTER_SPLIT=$NR50_PREFILTER_SPLIT SAT_MEM=128G)
REQUIRE_REHEARSE_KINDS=${REQUIRE_REHEARSE_KINDS:-1}  # 0: the PI lets each conf kind rehearse at its first stage, in the wave
RETIRE_PREV=${RETIRE_PREV:-0}  # card A-44c: 1 retires r26.12.1 (--keep-latest 0) after inputs, before train_rh; the PI's choice (DEC-98 (1))
TOWER_BACKUPS=tower:/mnt/user/research-bulk/bio-box/root_backups  # the --copy location the r26.12.1 pipeline's retire step gave (oracle-compute.md §1.2)
RESUME_AT=${RESUME_AT:-}
FROM_MODE=${FROM_MODE:-}
POLL_S=${POLL_S:-300}
WAIT_PREV_S=${WAIT_PREV_S:-345600}  # 96 h for each wait: r26.12.1's RELAY_READY (step wait), its RELAYED (wait_relayed)
SUM_JOBS=${SUM_JOBS:-16}            # sha256 processes of the inputs check (the host is otherwise idle then)
OWN_WORKERS=${OWN_WORKERS:-12}      # FASTA readers of the ownership run (card A-32 ran 3 in 12.3 GB, 18 min for 151 Gbp)
OWN_MEM=${OWN_MEM:-96G}             # estimate: duckdb's 4 GB plus a reader's rows and buffers each
METRICS_UNIT=oci-r26122-metrics
DRY_RUN=${DRY_RUN:-0}
DRY_FAIL=${DRY_FAIL:-}
DRY_STOP_AFTER=${DRY_STOP_AFTER:-}
HELPER=$P/a44_helper.py
export BIOBOX_IO_CLASS=best-effort

# ---- Helpers ---------------------------------------------------------------------------------------------------------
now() { date -u +%FT%TZ; }
log() { echo "== $(now) $*"; echo "$(now) $*" >> "$P/pipeline.log"; echo "$(now) $*" > "$P/state"; }
die() {  # STEP WHY: FAILED, written once, never moved by this script
  log "FAILED: $1: $2"
  printf '%s\t%s\t%s\n' "$(now)" "$1" "$2" > "$P/FAILED"
  exit 1
}
stopped() {  # STEP WHY: a clean stop on the root's STOP; no FAILED
  log "STOPPED before or during $1: $2"
  printf '%s\t%s\t%s\n' "$(now)" "$1" "$2" > "$P/STOPPED"
  exit 3
}
done_step() { now > "$P/$1.DONE"; log "$1 done"; }
is_done() { [ -e "$P/$1.DONE" ]; }
dry() { [ "$DRY_RUN" = 1 ]; }
stop_check() { [ -e "$ROOT/STOP" ] && stopped "$1" "$ROOT/STOP exists ($(head -c 200 "$ROOT/STOP" 2> /dev/null))"; return 0; }
run() {  # STEP CMD...: a build or remote command; in a dry run a line of $P/dryrun.log
  local step=$1 f rc=0
  shift
  if dry; then
    printf '%s\t%s\n' "$step" "$*" >> "$P/dryrun.log"
    for f in $DRY_FAIL; do
      case "$f" in "$step") rc=1 ;; "$step":*) rc=${f#*:} ;; esac
    done
    [ "$DRY_STOP_AFTER" = "$step" ] && echo "dry run: a STOP during $step" > "$ROOT/STOP"
    return "$rc"
  fi
  "$@"
}
sha_of() { sha256sum "$1" | cut -c1-64; }

# ---- Before anything ---------------------------------------------------------------------------------------------
if dry && [ "$(realpath -m "$BASE")" = /tmp/if2453 ]; then
  echo "r26122_pipeline: a dry run works on a fixture BASE, never on /tmp/if2453; nothing was done" >&2
  exit 2
fi
if [ -n "$GATE_FS_TABLE" ] && ! dry; then
  echo "r26122_pipeline: GATE_FS_TABLE names fake filesystems: a dry run only; nothing was done" >&2
  exit 2
fi
# card C-106: a volume that is not mounted has no such directory, so a launch stops here and fills nothing else
for v in "TAR_DIR=$TAR_DIR" "TRAIN_TMP=$TRAIN_TMP"; do
  d=${v#*=}
  [ -n "$d" ] || continue
  why=""
  [[ "$d" =~ ^/[A-Za-z0-9._/-]*[A-Za-z0-9._-]$ ]] || why="must be an absolute path of letters, digits and . _ - / only"
  case "$(realpath -m -- "$d")/" in "$(realpath -m -- "$BASE")"/?*) ;; *) why=${why:-"must be under $BASE (the directory every unit binds)"} ;; esac
  [ "${v%%=*}" = TRAIN_TMP ] && d=$(dirname -- "$d")
  [ -d "$d" ] && [ -w "$d" ] || why=${why:-"$d is not a directory that can be written (is the volume mounted?)"}
  if [ -n "$why" ]; then
    echo "r26122_pipeline: $v: $why; nothing was done" >&2
    exit 2
  fi
done
if [ -z "$GATES_APPROVED" ]; then
  echo "r26122_pipeline: GATES_APPROVED is empty: the PI has not approved the gate thresholds; nothing was done" >&2
  exit 2
fi
mkdir -p "$P" || exit 1
if [ -e "$P/FAILED" ]; then
  echo "r26122_pipeline: $P/FAILED exists ($(cat "$P/FAILED")); a person reads it and moves it aside" >&2
  exit 1
fi
rm -f "$P/STOPPED"  # this chain's own record of a clean stop; a relaunch looks for STOP again below
log "chain start (pid $$; dry run $DRY_RUN; approved: $GATES_APPROVED; tree source $TREE_SRC)"

# The helper's code (the gates, the inputs check, card A-29's ownership and promote): kept in $P with the records.
cat > "$HELPER.tmp" << 'PY'
"""Card A-44: the checks of scripts/oci/r26122_pipeline.sh, written by it into its directory and run from there.

    gates      every gate of the card but tower_verified into one JSON document; exit 0 when all pass, 1 when one fails
    tower      card A-44d: the tower_verified gate added to that document (after RELAYED); exit 0 when all pass
    sums       every SUM= file of the confs at its INPUTS path, read only; exit 1 naming each stage that fails
    ownership  card A-29's exact ownership (a29_r26_11_5_chain.compute) over the previous release's root and the chain
               (in the image: duckdb, pyarrow, biobox)
    promote    the ownership report checked, then card A-29's promote: the chain's confs and their note, in the tree
All but ownership run on the host's python3 -I (standard library, and the tree's stage_est.py and card A-29's module;
card B-97b: the ladder of biobox.l2.cluster and the retire rule of biobox.catalog read from the tree's source alone).
"""
from __future__ import annotations

import __future__
import argparse
import ast
import hashlib
import json
import os
import re
import socket
import stat
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

BSP = ("scripts", "stress", "build_stage_pod")
GUARD_RE = re.compile(r"stopping \S+: (rate )?guard \(|FAILED: (rate )?guard")
NR50_RE = re.compile(r"cluster\.nr50\.[0-9]+\.prefilter(\.[A-Za-z0-9_.-]+)?\.json")


def _bsp(tree):
    d = str(Path(tree).joinpath(*BSP))
    if d not in sys.path:
        sys.path.insert(0, d)


def _write_json(doc, out):
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(f".{out.name}.tmp.{os.getpid()}")
    tmp.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp, out)


def _write_new(path, text):
    """A new file, never over another: written under a temporary name and linked into place."""
    path = Path(path)
    if path.exists():
        if path.read_text(encoding="utf-8") == text:
            return
        raise SystemExit(f"{path} exists with other content; it is never overwritten")
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    tmp.write_text(text, encoding="utf-8")
    os.link(tmp, path)
    tmp.unlink()


def _read(p):
    try:
        return Path(p).read_text(encoding="utf-8")
    except OSError:
        return None


def _ts(p):
    t = (_read(p) or "").split()
    try:
        return datetime.strptime(t[0], "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc) if t else None
    except ValueError:
        return None


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def du(path):
    """Bytes of the files under path (apparent size, symlinks not followed)."""
    n = 0
    for root, _dirs, files in os.walk(path):
        for f in files:
            try:
                n += os.lstat(os.path.join(root, f)).st_size
            except OSError:
                pass
    return n


# ---- card C-106: the filesystems the chain writes to ----------------------------------------------------------------
class Filesystems:
    """Which filesystem a path is on, or will be (that of its nearest directory that exists), and that filesystem's size
    and used bytes: st_dev and statvfs; with `table` (a dry run's file of 'mount<TAB>size<TAB>used' lines), the
    longest listed mount that holds the path."""

    def __init__(self, table):
        self.fake = {}
        for ln in Path(table).read_text(encoding="utf-8").splitlines() if table else ():
            m, size, used = ln.split("\t")
            self.fake[m] = (int(size), int(used))
        self.real = {}  # st_dev -> a directory on it

    def of(self, path):
        p = Path(os.path.realpath(path))
        if self.fake:
            on = [m for m in self.fake if p.is_relative_to(m)]
            if not on:
                raise SystemExit(f"GATE_FS_TABLE lists no filesystem that holds {p}")
            return max(on, key=len)
        while not p.exists():
            p = p.parent
        dev = os.stat(p).st_dev
        self.real.setdefault(dev, p)
        return dev

    def space(self, fs):
        if self.fake:
            return self.fake[fs]
        st = os.statvfs(self.real[fs])
        return st.f_blocks * st.f_frsize, (st.f_blocks - st.f_bfree) * st.f_frsize

    def name(self, fs):
        """Its mount point."""
        if self.fake:
            return fs
        p = self.real[fs]
        while p != p.parent and os.stat(p.parent).st_dev == fs:
            p = p.parent
        return str(p)


# ---- every SUM= file at its INPUTS path (as check_r26121_sums.py read r26.12.1's) -----------------------------------
def _sum_one(job):
    stage, inputs, want, name = job
    top = os.path.join(inputs, name)
    if os.path.isfile(top) and sha256(top) == want:
        return stage, name, "ok", ""
    where = "differs" if os.path.isfile(top) else "missing"
    other = []
    if os.path.isdir(inputs):
        for root, _dirs, files in os.walk(inputs):
            if root != inputs and name in files:
                p = os.path.join(root, name)
                other.append(f"{os.path.relpath(root, inputs)}:{'ok' if sha256(p) == want else 'differs'}")
    return stage, name, where, ";".join(sorted(other))


def check_sums(tree, confs, jobs):
    """{stage: conf} -> each SUM= file at the conf's INPUTS: ok, differs or missing, and where else it is."""
    _bsp(tree)
    import stage_est

    work, bad = [], {}
    for s, c in confs.items():
        try:
            conf = stage_est.read_conf(c, s)
        except (OSError, ValueError) as e:
            bad.setdefault(s, []).append(f"conf: {e}")
            continue
        work += [(s, str(conf.inputs), h, n) for h, n in conf.sums]
    if jobs > 1 and len(work) > 1:
        with ProcessPoolExecutor(min(jobs, len(work))) as ex:
            rows = list(ex.map(_sum_one, work))
    else:
        rows = [_sum_one(j) for j in work]
    for s, n, where, other in rows:
        if where != "ok":
            bad.setdefault(s, []).append(f"{n} {where} at INPUTS" + (f" (same name in: {other})" if other else ""))
    return {"files": len(work), "matching": sum(1 for r in rows if r[2] == "ok"), "stages": len(confs),
            "failed_stages": sorted(bad), "problems": {s: bad[s] for s in sorted(bad)}}


def sums_cmd(a):
    chain = a.chain.split()
    r = check_sums(a.tree, {s: Path(a.confs) / f"{s}.conf" for s in chain}, a.jobs)
    _write_json(r, a.out)
    print(f"inputs: {r['matching']} of {r['files']} SUM= files match at INPUTS over {r['stages']} stages")
    for s, v in r["problems"].items():
        print(f"inputs: stage {s}: " + "; ".join(v))
    return 0 if r["files"] and not r["failed_stages"] else 1


# ---- the gates ------------------------------------------------------------------------------------------------------
def gate(value, threshold, passed, **info):
    return {"value": value, "threshold": threshold, "pass": bool(passed), **info}


# ---- card B-97b: the build's own code, read from the tree with the standard library ---------------------------------
LADDER = ("NR50_STEP0", "DEC116", "PREFILTER_SPLIT_BYTES_PER_RESIDUE_R26112", "PREFILTER_SPLIT_BYTES_PER_RESIDUE_R26121",
          "PREFILTER_SPLIT_BYTES_PER_RESIDUE", "PREFILTER_SPLIT_THREADS", "PREFILTER_SPLIT_Q",
          "PREFILTER_SPLIT_PEAK_GB_MAX", "PREFILTER_SPLIT_MAX", "prefilter_split_peak_gb", "prefilter_split")
RETIRE = ("RETIRED_TABLES", "_is_retirable_entry")
NR50_STEP0 = "cluster.nr50.11.prefilter"  # checked against the tree's cluster.py when its ladder is read


def _from_source(path, names):
    """The module-level assignments and functions `names` of a source file of the tree, compiled and run alone (the
    module's imports, duckdb and pyarrow among them, are not on the host's python3): the build's own code, not a copy.
    ValueError when the file cannot be read or one of the names is not in it."""
    path = Path(path)
    try:
        mod = ast.parse(path.read_text(encoding="utf-8"), str(path))
    except (OSError, SyntaxError, ValueError) as e:
        raise ValueError(f"{path}: {e}") from None
    keep = []
    for node in mod.body:
        if isinstance(node, ast.FunctionDef) and node.name in names:
            keep.append(node)
        elif isinstance(node, ast.Assign) and all(isinstance(t, ast.Name) and t.id in names for t in node.targets):
            keep.append(node)
    ns = {"__name__": f"tree:{path.name}"}
    exec(compile(ast.Module(body=keep, type_ignores=[]), str(path), "exec",
                 flags=__future__.annotations.compiler_flag, dont_inherit=True), ns)
    missing = [k for k in names if k not in ns]
    if missing:
        raise ValueError(f"{path}: no {', '.join(missing)}")
    return ns


def split_ladder(tree, bytes_per_residue=None):
    """NR50 step 0's target-split ladder of the tree's build (biobox.l2.cluster.prefilter_split, its peak and its
    constants, card B-97); with `bytes_per_residue`, the same ladder at that anchor."""
    ns = _from_source(Path(tree, "src", "biobox", "l2", "cluster.py"), LADDER)
    if bytes_per_residue is not None:
        ns["PREFILTER_SPLIT_BYTES_PER_RESIDUE"] = bytes_per_residue
    return ns


def retire_rule(tree):
    """Which manifest files `bio-box release retire` removes (biobox.catalog.RETIRED_TABLES, _is_retirable_entry)."""
    return _from_source(Path(tree, "src", "biobox", "catalog.py"), RETIRE)


def nr50_gate(rd, cut_p, tree, peaks, total_ratio, max_gb, split_on):
    """The nr50_peak gate. Unsplit (card A-44): the largest peak of the previous release's NR50 prefilter records x the
    total-Gbp ratio. With the split (card B-97b, DEC-119 (5)): from the previous release's NR50 step-0 cut record
    `cut_p` (its target residues R0, its split N0) the release's target residues R = R0 x the ratio, N = the tree's
    ladder at R (the build's prefilter_split; refused above its largest N: the gate fails), and the peak
    U x (q + (1 - q) / N), U = R x bytes per residue, at each anchor: the code's two release points (r26.11.2, 8.539 B;
    r26.12.1, 6.68 B) and the previous release's own records (its step-0 peak / (q + (1 - q) / N0) / R0). The value is
    the largest of them and of the other NR50 prefilter records' unsplit projections. Without the cut record R and N
    are not known: the unsplit projection is gated (N = 1, the safe side for the peak)."""
    top = max(peaks, key=peaks.get) if peaks else None
    proj = round(peaks[top] / 1e9 * total_ratio, 1) if top else None
    base = {"unit": "GB (1e9 B), projected", "measured_gb": round(peaks[top] / 1e9, 2) if top else None, "step": top,
            "records": len(peaks), "scale": round(total_ratio, 4)}
    unsplit_how = ("the largest peak_rss_bytes of r26.12.1's cluster.nr50.*.prefilter* records x "
                   "(r26.12.1 + r26.12.2 new Gbp) / r26.12.1 Gbp, proteins taken as proportional to bases")
    if not split_on:
        return gate(proj, max_gb, proj is not None and proj <= max_gb, **base, how=unsplit_how, split={"on": False})
    s = {"on": True, "decisions": "DEC-116 (2), DEC-119 (5); card B-97b", "previous_cut": str(cut_p), "n": None,
         "refused": None, "problems": []}
    if not cut_p.is_file():
        s["why"] = (f"no cut record {cut_p} of the previous release's NR50 step 0: its target residues, and so N, are "
                    "not known; the unsplit projection (N = 1, the safe side for the peak) is gated")
        return gate(proj, max_gb, proj is not None and proj <= max_gb, **base, how=unsplit_how, split=s)
    problems = s["problems"]
    r0 = n0 = ns = None
    try:
        cut = json.loads(cut_p.read_text(encoding="utf-8"))
        ps = cut.get("prefilter_split") or {}
        r0 = int(ps["target_residues"]) if "target_residues" in ps else int(sum(p["units"] for p in cut["parts"]))
        n0 = int(ps.get("n", 1))
        if r0 <= 0 or n0 < 1:
            raise ValueError(f"target residues {r0}, split {n0}")
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as e:
        problems.append(f"{cut_p}: no target residues or split ({e})")
    try:
        ns = split_ladder(tree)
        if ns["NR50_STEP0"] != NR50_STEP0:
            problems.append(f"the tree's NR50 step 0 is {ns['NR50_STEP0']}, not {NR50_STEP0}")
    except ValueError as e:
        problems.append(f"the tree's ladder: {e}")
    peak0 = peaks.get(NR50_STEP0)
    if peak0 is None:
        problems.append(f"no peak_rss_bytes in the previous release's run record of {NR50_STEP0} ({rd})")
    try:
        s["previous_threads"] = json.loads((rd / f"{NR50_STEP0}.json").read_text()).get("threads")
    except (OSError, ValueError, AttributeError):
        s["previous_threads"] = None
    others = [v for k, v in peaks.items() if k != NR50_STEP0]
    s["others_gb"] = round(max(others) / 1e9 * total_ratio, 1) if others else None
    how = ("card B-97b, the split: R = the previous release's NR50 step-0 target residues (its cut record) x the "
           "total-Gbp ratio; N = the tree's ladder (biobox.l2.cluster.prefilter_split) at R, refused above its largest "
           "N; the value is the largest of U x (q + (1 - q) / N), U = R x bytes per residue at each anchor (the code's "
           "r26.11.2 and r26.12.1 points, and the previous release's step-0 peak / (q + (1 - q) / N0) / R0), and of the "
           "other NR50 prefilter records' peaks x the ratio (not split)")
    if problems:
        s["why"] = "; ".join(problems)
        return gate(None, max_gb, False, **base, unsplit_gb=proj, how=how, split=s)
    q = ns["PREFILTER_SPLIT_Q"]
    r = round(r0 * total_ratio)
    try:
        n, s["refused"] = ns["prefilter_split"](r), False
    except ValueError as e:
        n, s["refused"], s["why"] = None, True, str(e)
    s.update(n=n, target_residues=r, previous_target_residues=r0, previous_n=n0, q=q,
             factor=round(q + (1 - q) / n, 6) if n else None, ladder_peak_gb_max=ns["PREFILTER_SPLIT_PEAK_GB_MAX"],
             ladder_threads=ns["PREFILTER_SPLIT_THREADS"], ladder_max_n=ns["PREFILTER_SPLIT_MAX"])
    anchors = {}
    for key, bpr, src in (
            ("r26.11.2", ns["PREFILTER_SPLIT_BYTES_PER_RESIDUE_R26112"], "biobox.l2.cluster (derived: 39.57 GB over "
             "4,633,835,937 residues, measured, wilkcomp02)"),
            ("r26.12.1", ns["PREFILTER_SPLIT_BYTES_PER_RESIDUE_R26121"], "biobox.l2.cluster (derived: 212.5 GB over "
             "31,809,611,959 residues, measured, OCI, 2026-12-10)"),
            ("measured", peak0 / (q + (1 - q) / n0) / r0, f"derived: {NR50_STEP0}'s peak_rss_bytes {peak0} / "
             f"(q + (1 - q) / {n0}) / {r0} target residues of {cut_p}")):
        at = split_ladder(tree, bpr)
        try:
            own_n = at["prefilter_split"](r)
        except ValueError:
            own_n = None
        anchors[key] = {"bytes_per_residue": bpr, "source": src, "unsplit_gb": round(bpr * r / 1e9, 3),
                        "peak_gb": round(at["prefilter_split_peak_gb"](r, n), 3) if n else None,
                        "n": own_n}
    s["ladder_bytes_per_residue"] = ns["PREFILTER_SPLIT_BYTES_PER_RESIDUE"]
    s["anchors"] = anchors
    if n is None:
        return gate(None, max_gb, False, **base, unsplit_gb=proj, how=how, split=s)
    value = round(max([x["peak_gb"] for x in anchors.values()] + ([s["others_gb"]] if others else [])), 1)
    return gate(value, max_gb, value <= max_gb, **base, unsplit_gb=proj, how=how, split=s)


def retire_frees(root, tree, prev):
    """Card B-97b: the bytes `bio-box release retire` of `prev` frees from the root: the manifest's files the CLI
    removes (the tree's catalog._is_retirable_entry), as they are on disk now (a file that is not there, or that has
    another link, frees nothing). Its part records (l2/cluster_plan, l3/*_plan: kilobytes) are not counted."""
    info = {"files": 0, "frees_b": 0, "notes": []}
    man_p = root / "manifests" / f"release={prev}.json"
    try:
        files = json.loads(man_p.read_text(encoding="utf-8")).get("files") or []
    except (OSError, ValueError, AttributeError) as e:
        info["notes"].append(f"{man_p}: {e}: nothing counted")
        return info
    if not files:
        info["notes"].append(f"{man_p} lists no files: nothing counted")
        return info
    try:
        rule = retire_rule(tree)
    except ValueError as e:
        info["notes"].append(f"the tree's retire rule: {e}: nothing counted")
        return info
    for e in files:
        if not isinstance(e, dict) or not isinstance(e.get("path"), str) or not rule["_is_retirable_entry"](e, prev):
            continue
        try:
            st = os.lstat(root / e["path"])
        except OSError:
            continue
        if stat.S_ISREG(st.st_mode) and st.st_nlink == 1:
            info["files"] += 1
            info["frees_b"] += st.st_size
    return info


WAVE_LINE_RE = re.compile(r"(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d) (\S+) stage_wave: (.*)")
WAVE_START_RE = re.compile(r"stage (\S+): start|stage (\S+) mode \S+: start \(resume\)")
WAVE_RESTART_RE = re.compile(r"start \(pid \d+\): stages ([A-Za-z0-9]+)")
CONF_INPUTS_RE = re.compile(r"^INPUTS=(\S+)\s*$", re.M)


def parse_utc(s):
    return datetime.fromisoformat(s.replace("Z", "+00:00")).astimezone(timezone.utc)


def wave_stage_hours(text, swap_after, wave_end):
    """{stage: seconds} of the stages started at or after swap_after. A stage's time runs from each of its start
    lines ('stage S: start', or a resumed 'stage S mode M: start (resume)') to the next start or STOPPED line, the
    last to wave_end; so a stop's gap and the time before the swap are left out. Card A-44c: after a STOPPED line,
    the wave's next start line ('start (pid N): stages S ...', the resumed wave) starts the time of its first stage S.
    Second value: problems."""
    ev, problems = [], []
    for ln in text.splitlines():
        m = WAVE_LINE_RE.fullmatch(ln.strip())
        if not m:
            continue
        if m.group(2) != "UTC":
            problems.append(f"wave log time zone {m.group(2)} (UTC expected): {ln[:80]}")
            continue
        t = datetime.strptime(m.group(1), "%Y-%m-%d %H:%M:%S").replace(tzinfo=timezone.utc)
        s = WAVE_START_RE.fullmatch(m.group(3))
        w = WAVE_RESTART_RE.match(m.group(3))
        if s:
            ev.append((t, s.group(1) or s.group(2)))
        elif m.group(3).startswith("STOPPED at stage "):
            ev.append((t, None))
        elif w and ev and ev[-1][1] is None:
            ev.append((t, w.group(1)))
    hours = {}
    for i, (t, s) in enumerate(ev):
        if s is None or t < swap_after:
            continue
        end = ev[i + 1][0] if i + 1 < len(ev) else wave_end
        if end is None or end < t:
            problems.append(f"stage {s}: no end for the interval starting {t.isoformat()} (wave.DONE missing?)")
            continue
        hours[s] = hours.get(s, 0) + (end - t).total_seconds()
    return hours, problems


def stage_new_gbp(stages, prev_stages, tree, a):
    """{stage: new Gbp} of r26.12.1's stages: the ownership record's own new_bases when it has them, else the
    record's new_contigs / total_contigs fraction of each stage's INPUTS bytes, scaled to the release's new Gbp
    (derived). Returns (values, basis, problems)."""
    try:
        rec = json.loads(_read(a.prev_ownership) or "null")
        recs = rec["stages"]
    except (ValueError, KeyError, TypeError):
        return {}, None, [f"no ownership record with stages at {a.prev_ownership}"]
    out, problems = {}, []
    if all(isinstance(recs.get(s, {}).get("new_bases"), int) for s in stages):
        return {s: recs[s]["new_bases"] / 1e9 for s in stages}, f"new_bases of {a.prev_ownership}", []
    nob = [s for s in stages if not isinstance(recs.get(s, {}).get("new_bases"), int)]
    problems.append(f"no new_bases in {a.prev_ownership} for stage(s) {' '.join(nob)}; trying the conf INPUTS basis")
    w = {}
    for s in prev_stages:
        e = recs.get(s) or {}
        c = tree.joinpath(*BSP, "stages", f"{s}.conf")
        m = CONF_INPUTS_RE.search(_read(c) or "")
        if not (m and e.get("total_contigs") and isinstance(e.get("new_contigs"), int) and os.path.isdir(m.group(1))):
            problems.append(f"{s}: no INPUTS in {c}, or no such directory, or no contigs in the ownership record")
            continue
        w[s] = du(m.group(1)) * e["new_contigs"] / e["total_contigs"]
    total_gbp = rec["new_bases_r26_11_5"] / 1e9 if isinstance(rec.get("new_bases_r26_11_5"), int) else a.r26121_new_gbp
    tw = sum(w.values())
    if len(problems) > 1 or not tw:
        return {}, None, problems
    missing = [s for s in stages if s not in w]
    if missing:
        return {}, None, [f"stage {s} is not one of r26.12.1's {len(prev_stages)} stages" for s in missing]
    problems = []
    return ({s: total_gbp * w[s] / tw for s in stages},
            f"{a.prev_ownership}: new_contigs/total_contigs x INPUTS bytes of each stage's conf, scaled to "
            f"{total_gbp:.3f} Gbp new (derived)", [])


# ---- card A-44c: the wave's hours by stage, wall_h = a + b x new Gbp per conf kind ---------------------------------
FIT_MIN_STAGES = 3  # card A-44c: a kind with fewer stages takes the fit over all post-swap stages


def conf_kind(conf):
    """The conf kind as stage_driver.sh's rehearsal facts name it (the 'kind=' line that stage_wave.sh --rehearse-kinds
    shares a rehearsal by, card B-85), from stage_est.py's reading of the conf as its `conf` command prints it."""
    lib = conf.library or ("", "", "")
    return (f"DEPTH={conf.depth} MIN_CONTIG_LEN={'' if conf.min_contig_len is None else conf.min_contig_len} "
            f"GENECALL_MODE={'' if conf.genecall_mode == 'default' else conf.genecall_mode} "
            f"LIBNAME={lib[0]} LIBVER={lib[1]} LIBCUT={lib[2]} CRISPR={'yes' if conf.crispr else 'no'}")


def fit_line(pts):
    """Least squares wall_h = a + b x over [(stage, x, y)]: the fit's record; 'used' only with at least
    FIT_MIN_STAGES stages, x not all equal, a >= 0 and b >= 0."""
    n = len(pts)
    rec = {"stages": sorted(s for s, _x, _y in pts), "n": n, "a": None, "b": None, "residuals_h": {}, "used": False}
    if n < FIT_MIN_STAGES:
        rec["why"] = f"{n} stage(s), fewer than {FIT_MIN_STAGES}"
        return rec
    mx, my = sum(x for _s, x, _y in pts) / n, sum(y for _s, _x, y in pts) / n
    sxx = sum((x - mx) ** 2 for _s, x, _y in pts)
    if sxx <= 0:
        rec["why"] = "every stage has the same new Gbp"
        return rec
    b = sum((x - mx) * (y - my) for _s, x, y in pts) / sxx
    a = my - b * mx
    rec.update(a=round(a, 6), b=round(b, 6), used=a >= 0 and b >= 0,
               residuals_h={s: round(y - (a + b * x), 4) for s, x, y in sorted(pts)})
    if not rec["used"]:
        rec["why"] = "a < 0" if a < 0 else "b < 0"
    rec["_ab"] = (a, b)
    return rec


def by_stage_projection(hours, gbp, prev_kinds, chain_kinds, chain_gbp):
    """Card A-44c: fit wall_h = a + b x new Gbp over r26.12.1's post-swap stages, per conf kind and over all of them
    (the stages whose conf was read, so each has its kind); each chain stage takes its kind's fit when 'used', else the
    fit over all. Returns (wave hours or None when the fit over all is not 'used', fits, chain terms)."""
    pts = [(s, gbp[s], hours[s] / 3600) for s in sorted(hours) if s in gbp and s in prev_kinds]
    fits = {"all": fit_line(pts)}
    for k in sorted({prev_kinds[s] for s, _x, _y in pts}):
        fits[k] = fit_line([p for p in pts if prev_kinds[p[0]] == k])
    terms, total = {}, 0.0
    for s, k in chain_kinds.items():
        use = k if k in fits and fits[k]["used"] else "all"
        ab = fits[use].get("_ab")
        h = ab[0] + ab[1] * chain_gbp[s] if ab and fits[use]["used"] and s in chain_gbp else None
        terms[s] = {"kind": k, "fit": use, "new_gbp": round(chain_gbp[s], 6) if s in chain_gbp else None,
                    "wave_h": round(h, 4) if h is not None else None}
        total = total + h if (h is not None and total is not None) else None
    for f in fits.values():
        f.pop("_ab", None)
    return (total if chain_kinds else None), fits, terms


def gates_cmd(a):
    _bsp(a.tree)
    import stage_est

    tree, root, p1, work1 = Path(a.tree), Path(a.root), Path(a.p1), Path(a.work1)
    prev, prev_us = a.prev, a.prev.replace(".", "_")
    chain, prev_stages = a.chain.split(), a.prev_stages.split()
    total_ratio = (a.r26121_total_gbp + a.r26122_new_gbp) / a.r26121_total_gbp
    new_ratio = a.r26122_new_gbp / a.r26121_new_gbp
    g = {}

    done = (_read(work1 / "DONE") or "").split()
    g["train_done"] = gate(done[0] if done else None, prev, done[:1] == [prev], source=str(work1 / "DONE"))

    try:
        summ = json.loads(_read(work1 / "check" / "summary.json") or "null")
    except ValueError:
        summ = None
    failed = summ.get("failed") if isinstance(summ, dict) else None
    g["train_check"] = gate(failed, [], failed == [] and summ.get("release") == prev,
                            source=str(work1 / "check" / "summary.json"))

    text = _read(work1 / "examples" / "summary.tsv") or ""
    rows = [ln.split("\t") for ln in text.splitlines()[1:] if ln.strip()]
    exs = sorted({r[0] for r in rows})
    n_fail = sum(1 for r in rows if len(r) >= 6 and r[5] == "FAIL")
    n_miss = sum(1 for r in rows if len(r) >= 6 and r[5] == "missing")
    short = sum(1 for r in rows if len(r) < 6)
    g["examples"] = gate({"examples": exs, "FAIL": n_fail, "missing": n_miss, "rows": len(rows)},
                         {"examples_at_least": a.examples_min, "FAIL": 0, "missing": 0},
                         len(exs) >= a.examples_min and n_fail == 0 and n_miss == 0 and short == 0,
                         source=str(work1 / "examples" / "summary.tsv"))

    logs = [Path(a.stages_home) / s.lower() / "driver.log" for s in prev_stages] + [work1 / "driver.log"]
    hits, absent = [], []
    for p in logs:
        t = _read(p)
        if t is None:
            absent.append(str(p))
            continue
        hits += [f"{p}: {ln[:300]}" for ln in t.splitlines() if GUARD_RE.search(ln)]
    g["no_guard_stop"] = gate(len(hits), 0, not hits and not absent, hits=hits[:20], logs_missing=absent,
                              logs_read=len(logs) - len(absent))

    # card A-44d: tower_verified is checked at step wait_relayed (tower_cmd), after r26.12.1's RELAYED
    relay = [ln.split() for ln in (_read(p1 / "relay.sha256") or "").splitlines() if ln.strip()]

    peaks = {}
    rd = root / "runs" / f"stage={prev}"
    for f in sorted(rd.iterdir()) if rd.is_dir() else ():
        if NR50_RE.fullmatch(f.name) and not f.name.endswith(".publishing.json"):
            try:
                v = json.loads(f.read_text()).get("peak_rss_bytes")
            except (OSError, ValueError, AttributeError):
                continue
            if isinstance(v, int):
                peaks[f.name[:-5]] = v
    g["nr50_peak"] = nr50_gate(rd, root / "l2" / "cluster_plan" / f"release={prev}" / f"{NR50_STEP0}.cut.json", tree,
                               peaks, total_ratio, a.nr50_max_gb, a.nr50_split == "1")

    problems = []
    stage_add = 0
    for s in prev_stages:
        b = (_read(Path(a.stages_home) / s.lower() / "backup.tsv") or "").split("\t")
        if len(b) >= 2 and b[1].strip().isdigit():
            stage_add += int(b[1])
        else:
            problems.append(f"no backup.tsv size for {s}")
    rel = [p for _s, p in relay if os.path.basename(p) == f"added_{prev_us}.tar"]
    rel_add = os.path.getsize(rel[0]) if rel and os.path.isfile(rel[0]) else None
    if rel_add is None:
        problems.append(f"no added_{prev_us}.tar on the instance")
    scratch = []
    for f in work1.rglob("guard.jsonl"):
        for ln in (_read(f) or "").splitlines():
            try:
                v = json.loads(ln).get("scratch_peak_gb")
            except (ValueError, AttributeError):
                continue
            if isinstance(v, (int, float)):
                scratch.append(v)
    if not scratch:
        problems.append("no scratch_peak_gb in r26.12.1's train guard records")
    # card C-106: each term goes to the filesystem its path lives on (one filesystem when no volume is set)
    fss = Filesystems(a.fs_table)
    root_fs, tar_fs, scratch_fs = fss.of(root), fss.of(a.tar_dir or root), fss.of(a.train_tmp or root)
    written = list(dict.fromkeys((root_fs, tar_fs, scratch_fs)))
    inputs_off, inputs_on = 0, 0  # split inputs on none of these filesystems (to come to /tmp), and those on one
    kinds = {}
    chain_confs = {}
    for s in chain:
        tp = tree.joinpath(*BSP, "stages", "templates", f"{s}.conf")
        try:
            conf = stage_est.read_conf(tp, s)
        except (OSError, ValueError) as e:
            problems.append(f"{s}: {e}")
            continue
        chain_confs[s] = conf
        kinds.setdefault((conf.depth, conf.min_contig_len, conf.genecall_mode, conf.library, conf.crispr), []).append(s)
        if not conf.inputs.is_dir():
            problems.append(f"{s}: INPUTS {conf.inputs} not present (its size is not known)")
        elif fss.of(conf.inputs) in written:
            inputs_on += du(conf.inputs)
        else:
            inputs_off += du(conf.inputs)
    space = {f: fss.space(f) for f in written}
    if a.tmp_used_bytes not in (None, ""):
        space[root_fs] = (space[root_fs][0], int(a.tmp_used_bytes))
    size = space[root_fs][0]
    used_now = sum(u for _s, u in space.values())
    stage_part = stage_add * new_ratio  # r26.12.2's stage additions to the root; each also tarred into root_backups
    rel_part = (rel_add or 0) * total_ratio  # the train's additions; the release tar is a copy of them
    add = stage_part + rel_part
    scratch_proj = (max(scratch) if scratch else 0) * 1e9 * total_ratio
    # card B-97b: with RETIRE_PREV=1, step retire (after the gates, before the wave) removes the previous release's
    # large release files from the root; what it frees is in used_now and is credited, once, while it is not retired
    retire = retire_frees(root, tree, prev)
    retire["retire_prev"] = a.retire_prev == "1"
    retire["archived_already"] = (root / "archived" / f"release={prev}.json").is_file()
    credit = retire["frees_b"] if retire["retire_prev"] and not retire["archived_already"] else 0
    retire["credited_b"] = credit
    need = used_now + add + stage_part + rel_part + scratch_proj + inputs_off - credit
    tb = lambda x: round(x / 1e12, 3)  # noqa: E731
    # card C-106: the same terms by filesystem, each filesystem against its own limit: /tmp's disk_max_tb, another's
    # vol_max_frac of its size
    on_fs = {f: {"used_now": space[f][1]} for f in written}
    for f, k, v in ((root_fs, "root_additions", add), (tar_fs, "stage_tars", stage_part),
                    (tar_fs, "release_tar", rel_part), (scratch_fs, "scratch_peak", scratch_proj),
                    (root_fs, "inputs_not_on_tmp", inputs_off), (root_fs, "retire_frees", credit)):
        on_fs[f][k] = v
    filesystems = []
    for f, t in on_fs.items():
        use = sum(v for k, v in t.items() if k != "retire_frees") - t.get("retire_frees", 0)
        lim = a.disk_max_tb * 1e12 if f == root_fs else a.vol_max_frac * space[f][0]
        filesystems.append({"mount": fss.name(f), "size_tb": tb(space[f][0]), "value_tb": tb(use), "limit_tb": tb(lim),
                            "limit_from": "GATE_DISK_MAX_TB" if f == root_fs else
                            f"GATE_VOL_MAX_FRAC {a.vol_max_frac} x its size",
                            "pass": use <= lim, "terms_tb": {k: tb(v) for k, v in t.items()}})
    one = len(filesystems) == 1
    g["disk"] = gate(tb(need) if one else {f["mount"]: f["value_tb"] for f in filesystems},
                     a.disk_max_tb if one else {f["mount"]: f["limit_tb"] for f in filesystems},
                     not problems and all(f["pass"] for f in filesystems),
                     unit="TB (1e12 B), projected total use of " + ("/tmp" if one else "each filesystem (card C-106)"),
                     problems=problems, filesystems=filesystems,
                     terms_tb={"used_now": tb(used_now), "root_additions": tb(add), "stage_tars": tb(stage_part),
                               "release_tar": tb(rel_part), "scratch_peak": tb(scratch_proj),
                               "inputs_not_on_tmp": tb(inputs_off), "retire_frees": tb(credit)},
                     retire=retire,
                     inputs_already_on_tmp_tb=tb(inputs_on), tmp_size_tb=tb(size),
                     used_now_source="GATE_FS_TABLE (a dry run's fake filesystems)" if a.fs_table else
                     "GATE_TMP_USED_B (given)" if a.tmp_used_bytes not in (None, "") else
                     "statvfs of the root's filesystem (includes the root, the restore's stage_tars/, "
                     "root_backups/ and the inputs already on /tmp)",
                     measured={"r26121_stage_tars_b": stage_add, "r26121_release_tar_b": rel_add,
                               "r26121_scratch_peak_gb": max(scratch) if scratch else None},
                     how="used now + the root's additions (stage tars x new-Gbp ratio + release tar x total ratio) + "
                         "one more copy of them as tars + the train's scratch peak x total ratio + the split inputs "
                         "not yet on /tmp - with RETIRE_PREV=1, while the previous release is not retired, the bytes "
                         "its retire (step retire, before the wave) removes from the root (card B-97b; terms_tb "
                         "retire_frees, subtracted)")

    # ---- cost: the wave's hours per new Gbp from the stages built after the tree swap (card A-44b, DEC-111)
    t = {k: _ts(p1 / f"{k}.DONE") for k in ("wave", "train_rh", "train")}
    swap_after = parse_utc(a.swap_after)
    hours, wave_problems = wave_stage_hours(_read(a.wave_log) or "", swap_after, t["wave"])
    if _read(a.wave_log) is None:
        wave_problems.append(f"no wave log {a.wave_log}")
    gbp, gbp_basis, gbp_problems = stage_new_gbp(sorted(hours), prev_stages, tree, a)
    cost = proj_h = rate = None
    terms = {}
    cprob = wave_problems + gbp_problems + [f"no {k}.DONE in {p1}" for k, v in t.items() if not v]
    if not hours:
        cprob.append(f"no stage started after {a.swap_after} in the wave log")
    # card A-44c: each post-swap stage's conf kind (r26.12.1's conf in the tree), each chain stage's kind and new Gbp
    prev_kinds, not_fitted = {}, {}
    for s in sorted(hours):
        try:
            prev_kinds[s] = conf_kind(stage_est.read_conf(tree.joinpath(*BSP, "stages", f"{s}.conf"), s))
        except (OSError, ValueError) as e:
            not_fitted[s] = f"no conf kind: {e}"[:300]
    chain_kinds = {s: conf_kind(c) for s, c in chain_confs.items()}
    chain_gbp, chain_missing = {}, []
    own = None
    if a.chain_ownership:
        try:
            own = json.loads(_read(a.chain_ownership) or "null")["stages"]
        except (ValueError, KeyError, TypeError):
            own = None
    if own is not None and all(isinstance((own.get(s) or {}).get("new_bases"), int) for s in chain_confs):
        chain_gbp = {s: own[s]["new_bases"] / 1e9 for s in chain_confs}
        chain_basis = f"measured: new_bases of the ownership step's record {a.chain_ownership}"
    else:
        size = {}
        for s, c in chain_confs.items():
            size[s] = 0
            for _h, name in c.sums:
                f = c.inputs / name
                if f.is_file():
                    size[s] += f.stat().st_size
                else:
                    chain_missing.append(f"{s}: {name}")
        tot = sum(size.values())
        chain_gbp = {s: a.r26122_new_gbp * v / tot for s, v in size.items()} if tot else {}
        chain_basis = (f"derived: R26122_NEW_GBP {a.r26122_new_gbp} shared by the bytes of each template's SUM= files "
                       "at its INPUTS (the ownership step has not run)")
    wave_model = None
    fits, chain_terms = {}, {}
    if not cprob:
        wave_h, new_gbp = sum(hours.values()) / 3600, sum(gbp.values())
        rate = wave_h / new_gbp
        per_gbp_h = rate * a.r26122_new_gbp
        by_stage_h, fits, chain_terms = by_stage_projection(hours, gbp, prev_kinds, chain_kinds, chain_gbp)
        wave_model = "by_stage" if by_stage_h is not None else "per_gbp"
        wave_proj = by_stage_h if by_stage_h is not None else per_gbp_h
        train_h = (t["train"] - max(t["wave"], t["train_rh"])).total_seconds() / 3600
        reh_h = len(kinds) * (a.rehearse_min + a.before_min) / 60
        terms = {"wave_h_per_new_gbp": round(rate, 4), "wave_new_gbp": a.r26122_new_gbp,
                 "wave_h": round(wave_proj, 2), "wave_h_per_gbp_model": round(per_gbp_h, 2),
                 "wave_h_by_stage_model": round(by_stage_h, 2) if by_stage_h is not None else None,
                 "train_h_measured": round(train_h, 2),
                 "train_h": round(train_h * total_ratio, 2), "conf_kinds": len(kinds),
                 "rehearse_min": a.rehearse_min, "before_min": a.before_min, "rehearsals_h": round(reh_h, 2)}
        proj_h = wave_proj + train_h * total_ratio + reh_h
        cost = round(proj_h * a.price_usd_h * a.cost_margin, 2)
    cpu_h = None
    samples = []
    for ln in (_read(p1 / "metrics" / "samples.jsonl") or "").splitlines():
        try:
            r = json.loads(ln)
            samples.append((datetime.strptime(r["t"], "%Y-%m-%dT%H:%M:%SZ"), r["ncpu"],
                            100 - r["cpu_pct"]["idle"] - r["cpu_pct"]["iowait"]))
        except (ValueError, KeyError, TypeError):
            continue
    if len(samples) > 1:
        cpu_h = round(sum((b[0] - a_[0]).total_seconds() * b[1] * b[2] / 100
                          for a_, b in zip(samples, samples[1:])) / 3600, 1)
    now = parse_utc(a.now) if a.now else datetime.now(timezone.utc)
    if a.spend_max_usd not in (None, ""):
        spend, spend_how = float(a.spend_max_usd), "GATE_SPEND_MAX_USD (given: overrides the credit left)"
    else:
        up_h = (now - parse_utc(a.instance_start)).total_seconds() / 3600
        spend = round(a.credit_usd - up_h * a.price_usd_h, 2)
        spend_how = (f"credit left (DEC-111): CREDIT_USD {a.credit_usd} less ({now.isoformat(timespec='seconds')} - "
                     f"INSTANCE_START {a.instance_start} = {up_h:.2f} h) x {a.price_usd_h} USD/h")
    g["cost"] = gate(cost, spend, cost is not None and spend > 0 and cost <= spend,
                     unit="USD, projected x margin", margin=a.cost_margin, price_usd_h=a.price_usd_h,
                     spend_cap_usd=spend, spend_cap_how=spend_how,
                     projected_wall_h=round(proj_h, 1) if proj_h is not None else None, terms=terms,
                     swap_after=a.swap_after, wave_log=str(a.wave_log),
                     stages_used=sorted(hours), stage_wall_h={s: round(v / 3600, 3) for s, v in sorted(hours.items())},
                     stage_new_gbp={s: round(v, 3) for s, v in sorted(gbp.items())}, new_gbp_basis=gbp_basis,
                     problems=cprob,
                     wave_model=wave_model, fits=fits, stage_kinds=prev_kinds, not_fitted=not_fitted,
                     chain_terms=chain_terms, chain_new_gbp_basis=chain_basis, chain_inputs_missing=chain_missing,
                     speedup_credited=False,
                     markers={k: v.isoformat() if v else None for k, v in t.items()},
                     r26121_cpu_h=cpu_h, r26122_cpu_h_projected=round(cpu_h * total_ratio, 1) if cpu_h else None,
                     how="the wave's hours by stage (card A-44c): wall_h = a + b x new Gbp, fitted by least squares "
                         "over the stages that started after SWAP_AFTER (each timed from its start in the wave log, or "
                         "after a STOPPED line from the wave's next start line, to the next start or STOPPED line, the "
                         "last to wave.DONE), per conf kind (stage_driver.sh's kind= facts) and over all of them; each "
                         "chain stage takes its kind's fit (at least 3 stages, a >= 0, b >= 0), else the fit over all; "
                         "the sum over the chain's stages of a + b x its new Gbp. When no fit can be used "
                         "(wave_model per_gbp), card A-44b's hours per new Gbp x R26122_NEW_GBP. No speed-up of "
                         "r26.12.2's settings (CPUS=8 SCAN_JOBS=8, the rehearsals before the wave) is credited. Plus the train's hours x "
                         "total-Gbp ratio + one rehearsal and one full before per conf kind of the chain; the sum x "
                         "price x margin")

    tpl = {s: tree.joinpath(*BSP, "stages", "templates", f"{s}.conf") for s in chain}
    r = check_sums(tree, tpl, a.jobs)
    g["inputs"] = gate(f"{r['matching']} of {r['files']}", "all", r["files"] > 0 and not r["failed_stages"], **r)

    ok = all(v["pass"] for v in g.values())
    doc = {"release": a.release, "after": prev, "checked_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
           "host": socket.gethostname(), "approval": a.approval, "pass": ok, "gates": g,
           "pending": {"tower_verified": f"checked at step wait_relayed, after {prev}'s RELAYED and tower's sums "
                                         "(card A-44d); 'pass' covers the gates recorded"},
           "scale": {"total_ratio": round(total_ratio, 4), "new_ratio": round(new_ratio, 4),
                     "r26121_total_gbp": a.r26121_total_gbp, "r26121_new_gbp": a.r26121_new_gbp,
                     "r26122_new_gbp": a.r26122_new_gbp}}
    _write_json(doc, a.out)
    for k, v in g.items():
        print(f"gate {k}: {'pass' if v['pass'] else 'FAIL'}: value {v['value']}, threshold {v['threshold']}")
    for s, v in r["problems"].items():
        print(f"inputs: stage {s}: " + "; ".join(v))
    return 0 if ok else 1


def tower_gate(p1, tower_sums):
    """Every tar of the previous release's relay list in tower's verified sums (name and sha256)."""
    relay = [ln.split() for ln in (_read(Path(p1) / "relay.sha256") or "").splitlines() if ln.strip()]
    tower = {tuple(ln.split()[:2]) for ln in (_read(tower_sums) or "").splitlines() if ln.strip()}
    missing = [os.path.basename(p) for s, p in relay if (s, os.path.basename(p)) not in tower]
    return gate(f"{len(relay) - len(missing)} of {len(relay)}", "all", relay and not missing,
                missing=missing, relay_list=str(Path(p1) / "relay.sha256"), tower_sums=str(tower_sums))


def tower_cmd(a):
    """Card A-44d: the tower_verified gate, once the previous release's RELAYED and tower's sums are on the instance,
    recorded in GATES.json beside the gates the gates step wrote; 'pass' over them all. Exit 0 when all pass."""
    try:
        doc = json.loads(_read(a.gates) or "null")
        g = doc["gates"]
    except (ValueError, KeyError, TypeError):
        print(f"tower: no gate record at {a.gates}")
        return 2
    g["tower_verified"] = tower_gate(a.p1, a.tower_sums)
    doc.pop("pending", None)
    doc["pass"] = all(v.get("pass") is True for v in g.values())
    doc["tower_checked_at"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    _write_json(doc, a.gates)
    v = g["tower_verified"]
    print(f"gate tower_verified: {'pass' if v['pass'] else 'FAIL'}: value {v['value']}, threshold {v['threshold']}"
          + (f"; not in tower's sums: {' '.join(v['missing'])}" if v["missing"] else ""))
    if v["pass"] and not doc["pass"]:
        print(f"tower: the gates of {a.gates} did not all pass: "
              + " ".join(k for k, x in sorted(g.items()) if x.get("pass") is not True))
    return 0 if doc["pass"] else 1


# ---- card A-29's ownership and promote, for this chain --------------------------------------------------------------
def ownership_cmd(a):
    _bsp(a.tree)
    import a29_r26_11_5_chain as a29

    tree, root = Path(a.tree), Path(a.root)
    chain = tuple(a.chain.split())
    man = json.loads((root / "manifests" / f"release={a.prev}.json").read_text(encoding="utf-8"))
    root_stages = tuple(man["stages"])
    metas = {}
    for s in chain:  # the staged metadata as card A-29 reads it, from INPUTS: the objects as staged on this host
        conf = a29._template(tree, s)
        m = Path(a.meta) / s
        m.mkdir(parents=True, exist_ok=True)
        for name, src in (("genomes.json", "genomes.json"), ("objects.json", "objects.json"),
                          ("objects_staging.json", "objects.json")):
            if not (m / name).is_symlink():
                (m / name).symlink_to(conf.inputs / src)
        metas[s] = m
    t0 = time.time()
    doc = a29.compute(root, tree, Path(a.meta), metas, Path(a.tmp), workers=a.workers, root_stages=root_stages,
                      r26_11_4=(), chain=chain)
    doc["after"] = {s: (a.prev_last if i == 0 else chain[i - 1]) for i, s in enumerate(chain)}
    doc.update({"previous_release": a.prev, "wall_seconds": round(time.time() - t0, 1), "host": socket.gethostname(),
                "date": datetime.now(timezone.utc).strftime("%Y-%m-%d"), "complete": True})
    _write_json(doc, a.out)
    print(json.dumps({"out": a.out, "problems": len(doc["problems"]), "discrepancies": len(doc["discrepancies"]),
                      "new_bases": doc["new_bases_r26_11_5"]}, sort_keys=True))
    return 0


def _retitle(text, stage, rel, note):
    """Card A-29's promote names its own card and r26.12.1 in three comment lines; this chain's say A-44 and rel."""
    head = (f"# Promoted by card A-29 from stages/templates/{stage}.conf: the AFTER= of the r26.12.1 chain, the chain's\n"
            f"# EXPECT lines and this card's note ({note}) added;\n"
            "# every other line is the template's, but for corrected comments.\n")
    new = (f"# Promoted by card A-44 (card A-29's promote, run by scripts/oci/r26122_pipeline.sh) from\n"
           f"# stages/templates/{stage}.conf: the AFTER= of the {rel} chain, the chain's EXPECT lines and the\n"
           f"# promotion's note ({note}) added; every other line is the template's in the chain's tree copy (its\n"
           "# SUM= lines are those the comment above them names).\n")
    if not text.startswith(head):
        raise SystemExit(f"{stage}: card A-29's promote did not write its header as expected")
    text = new + text[len(head):]
    n = 0
    for old, rep in (("# Held by the r26.12.1 stages before it, by exact contig_uid over the chain (card A-29; ",
                      f"# Held by the {rel} stages before it, by exact contig_uid over the chain (card A-44; "),
                     ("# No r26.12.1 stage before it holds a contig of it (card A-29; ",
                      f"# No {rel} stage before it holds a contig of it (card A-44; ")):
        n += text.count(old)
        text = text.replace(old, rep)
    if n != 1:
        raise SystemExit(f"{stage}: card A-29's promote wrote {n} EXPECT comment lines, not one")
    return text


def promote_cmd(a):
    _bsp(a.tree)
    import a29_r26_11_5_chain as a29
    import stage_est

    tree, chain = Path(a.tree), tuple(a.chain.split())
    own = json.loads(Path(a.ownership).read_text(encoding="utf-8"))
    errs = []
    if own.get("complete") is not True:
        errs.append("the ownership report is not complete")
    if tuple(own.get("chain") or ()) != chain:
        errs.append(f"the ownership report's chain {own.get('chain')} is not {list(chain)}")
    errs += [f"problem: {p}" for p in own.get("problems", [])]
    errs += [f"EXPECT discrepancy: stage {d.get('stage')}, owner {d.get('owner')}: template {d.get('template')}, "
             f"found {d.get('found')}" + (f" ({d['why']})" if d.get("why") else "") for d in own.get("discrepancies", [])]
    new_gbp = (own.get("new_bases_r26_11_5") or 0) / 1e9
    miss = abs(new_gbp - a.projected_new_gbp) / a.projected_new_gbp
    if miss > a.miss_max:
        errs.append(f"measured new bases {new_gbp:.3f} Gbp differ by {100 * miss:.1f}% from the {a.projected_new_gbp} "
                    f"Gbp the gates projected from (more than {100 * a.miss_max:.0f}%, AGENTS §6): gate again")
    _write_json({"errors": errs, "measured_new_gbp": round(new_gbp, 3), "projected_new_gbp": a.projected_new_gbp,
                 "miss": round(miss, 4)}, Path(a.promoted) / "check.json")
    if errs:
        for e in errs:
            print(f"promote: {e}")
        return 1
    rel_us = a.release.replace(".", "_")
    date, host = own.get("date", "unknown"), own.get("host", "unknown")
    note = f"planning/measurements/{date}_a44_{rel_us}_confs.md"
    measured = f"measured, {host}, {date}, card A-44's ownership run"
    rows = []
    for s in chain:
        d = own["stages"][s]
        rows.append(f"| {chain.index(s) + 1} | `{s}` | `{own.get('after', {}).get(s, '')}` | {d['total_contigs']:,} | "
                    f"{d['total_bases']:,} | {d['held_contigs']:,} | {d['held_bases']:,} | {d['new_contigs']:,} | "
                    f"{d['new_bases']:,} |")
    _write_new(tree / note, "\n".join([
        f"# `{a.release}`: the chain's templates promoted against `{own.get('previous_release')}`'s root (card A-44)",
        "",
        f"Written by `scripts/oci/r26122_pipeline.sh` (step promote) from its ownership report (*measured*, `{host}`, "
        f"`{date}`, `{own.get('wall_seconds')}` s; `promote/ownership.json` in the pipeline's directory), with card "
        "A-29's `compute`, `added_expect` and `promote` (`scripts/stress/build_stage_pod/a29_r26_11_5_chain.py`). "
        f"Owners before the chain: the `{len(own.get('root_stages', []))}` stages of "
        f"`{own.get('previous_release')}`'s manifest, by exact `contig_uid`. Problems `0`, EXPECT discrepancies `0`.",
        "",
        "| Order | Stage | AFTER | Contigs | Bases | Held contigs | Held bases | New contigs | New bases |",
        "|---:|---|---|---:|---:|---:|---:|---:|---:|",
        *rows,
        f"| | **all {len(chain)}** | | | | | | **{own.get('new_contigs_r26_11_5', 0):,}** | "
        f"**{own.get('new_bases_r26_11_5', 0):,}** |",
        "",
        "(Per-stage rows *measured*; the totals *derived* as sums of `new_contigs` and `new_bases`.)",
        "",
    ]))
    stages = tree.joinpath(*BSP, "stages")
    for i, s in enumerate(chain):
        tpl = stages / "templates" / f"{s}.conf"
        conf = stage_est.read_conf(tpl, s)
        exp = a29.added_expect(own, s, conf.expect)
        after = a.prev_last if i == 0 else chain[i - 1]
        text = a29.promote(tpl.read_text(encoding="utf-8"), s, after=after, note=note, expect_lines=exp,
                           measured=measured, fixes=())
        text = _retitle(text, s, a.release, note)
        _write_new(stages / f"{s}.conf", text)
        _write_new(Path(a.promoted) / f"{s}.conf", text)
    _write_new(Path(a.promoted) / Path(note).name, (tree / note).read_text(encoding="utf-8"))
    for s in chain:
        stage_est.read_conf(stages / f"{s}.conf", s, tree=tree)
    print(f"promote: {len(chain)} confs and {note} written in {tree}")
    return 0


SPLIT_MARK = "# SUM= lines of the B-82 Part 2 split set, from "


def split_sums_cmd(a):
    """In this chain's tree copy, each chain template's SUM= lines replaced by the split set's (the sidecar's lines of
    that stage, in its order; no part count assumed), where the template's first SUM= line was, under one comment line
    naming the sidecar. Idempotent; the template's other lines are kept; each result read by stage_est.py; the
    originals copied to --orig-dir first."""
    _bsp(a.tree)
    import stage_est

    tree, chain = Path(a.tree), a.chain.split()
    side = tree / a.sidecar
    by: dict[str, list[tuple[str, str]]] = {}
    lines = (_read(side) or "").splitlines()
    if not lines or lines[0].split("\t") != ["stage", "sha256", "file"]:
        print(f"split-sums: {side} is missing or not 'stage<TAB>sha256<TAB>file'")
        return 1
    for n, ln in enumerate(lines[1:], 2):
        f = ln.split("\t")
        if len(f) != 3 or not re.fullmatch(r"[0-9a-f]{64}", f[1]):
            print(f"split-sums: {side}:{n}: not 'stage<TAB>sha256<TAB>file'")
            return 1
        by.setdefault(f[0], []).append((f[1], f[2]))
    bad = [s for s in chain if s not in by]
    if bad:
        print(f"split-sums: no lines in {a.sidecar} for stage(s) {' '.join(bad)}")
        return 1
    tdir = tree.joinpath(*BSP, "stages", "templates")
    for s in chain:
        tpl = tdir / f"{s}.conf"
        text = tpl.read_text(encoding="utf-8")
        orig = Path(a.orig_dir) / f"{s}.conf"
        if not orig.exists():
            _write_new(orig, text)
        out, placed = [], False
        for ln in text.splitlines():
            if ln.startswith("SUM=") or ln.startswith(SPLIT_MARK):
                if not placed:
                    out.append(f"{SPLIT_MARK}{a.sidecar} (card A-44; the template's own lines are"
                               " those of the set before the split).")
                    out += [f"SUM={h} {name}" for h, name in by[s]]
                    placed = True
                continue
            out.append(ln)
        if not placed:
            print(f"split-sums: {s}: the template has no SUM= line")
            return 1
        new = "\n".join(out) + "\n"
        if new != text:
            tmp = tpl.with_name(f".{tpl.name}.tmp.{os.getpid()}")
            tmp.write_text(new, encoding="utf-8")
            os.replace(tmp, tpl)  # this chain's own tree copy
        try:
            stage_est.read_conf(tpl, s, tree=tree)
        except (OSError, ValueError) as e:
            print(f"split-sums: {s}: {e}")
            return 1
        print(f"split-sums: {s}: {len(by[s])} SUM= lines from {a.sidecar}")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    x = sub.add_parser("split-sums")
    for k in ("tree", "sidecar", "chain", "orig-dir"):
        x.add_argument(f"--{k}", required=True)
    g = sub.add_parser("gates")
    for k in ("out", "tree", "root", "p1", "work1", "stages-home", "prev", "prev-stages", "chain",
              "release", "approval", "spend-max-usd", "swap-after", "wave-log", "prev-ownership", "instance-start",
              "now", "tmp-used-bytes", "chain-ownership", "nr50-split", "retire-prev", "tar-dir", "train-tmp",
              "fs-table"):
        g.add_argument(f"--{k}", required=k in ("out", "tree", "root", "p1", "work1", "stages-home", "prev",
                                                 "prev-stages", "chain", "release", "approval",
                                                 "swap-after", "wave-log", "prev-ownership", "instance-start"),
                       default="")
    tw = sub.add_parser("tower")
    for k in ("gates", "p1", "tower-sums"):
        tw.add_argument(f"--{k}", required=True)
    for k in ("examples-min", "jobs"):
        g.add_argument(f"--{k}", type=int, required=True)
    g.add_argument("--vol-max-frac", type=float, default=0.85)
    for k in ("nr50-max-gb", "disk-max-tb", "cost-margin", "price-usd-h", "r26121-total-gbp", "r26121-new-gbp",
              "r26122-new-gbp", "credit-usd", "rehearse-min", "before-min"):
        g.add_argument(f"--{k}", type=float, required=True)
    s = sub.add_parser("sums")
    for k in ("tree", "confs", "chain", "out"):
        s.add_argument(f"--{k}", required=True)
    s.add_argument("--jobs", type=int, default=1)
    o = sub.add_parser("ownership")
    for k in ("tree", "root", "prev", "prev-last", "chain", "meta", "tmp", "out"):
        o.add_argument(f"--{k}", required=True)
    o.add_argument("--workers", type=int, default=3)
    p = sub.add_parser("promote")
    for k in ("tree", "ownership", "chain", "prev-last", "release", "promoted"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--projected-new-gbp", type=float, required=True)
    p.add_argument("--miss-max", type=float, required=True)
    a = ap.parse_args(argv)
    return {"gates": gates_cmd, "sums": sums_cmd, "ownership": ownership_cmd, "promote": promote_cmd,
            "split-sums": split_sums_cmd, "tower": tower_cmd}[a.cmd](a)


if __name__ == "__main__":
    raise SystemExit(main())
PY
mv -f "$HELPER.tmp" "$HELPER" || die start "could not write $HELPER"

# ---- 1. Wait for r26.12.1's RELAY_READY (its train and release tar done; card A-44d) --------------------------------
# A wait.DONE written by the old rule (RELAYED and tower's sums) stands; step wait_relayed runs after train_rh either way.
if ! is_done wait; then
  t0=$(date +%s)
  last=""
  while :; do
    stop_check wait
    [ -e "$P1/RELAY_READY" ] && break
    s="waiting: $PREV_REL RELAY_READY 0; $PREV_REL's state: $(head -c 300 "$P1/state" 2> /dev/null)$([ -e "$P1/FAILED" ] && echo "; its FAILED: $(head -c 300 "$P1/FAILED")")"
    [ "$s" != "$last" ] && log "$s"
    last=$s
    [ $(( $(date +%s) - t0 )) -ge "$WAIT_PREV_S" ] && die wait "no $P1/RELAY_READY after $WAIT_PREV_S s"
    sleep "$POLL_S"
  done
  done_step wait
fi

# ---- 2. This chain's copy of the tree ------------------------------------------------------------------------------
stop_check tree
if ! is_done tree; then
  [ -s "$TREE_SRC/TREE_COMMIT" ] || die tree "no $TREE_SRC/TREE_COMMIT"
  [ -e "$TREE" ] && die tree "$TREE exists without tree.DONE; a person reads it"
  rm -rf "$P/tree.tmp"  # this chain's own half copy of an interrupted launch
  cp -a "$TREE_SRC" "$P/tree.tmp" || die tree "cp -a $TREE_SRC failed"
  mv -n "$P/tree.tmp" "$TREE" || die tree "mv -n failed"
  cmp -s "$TREE_SRC/TREE_COMMIT" "$TREE/TREE_COMMIT" || die tree "the copy's TREE_COMMIT differs from $TREE_SRC's"
  log "tree: $TREE from $TREE_SRC (commit $(cat "$TREE/TREE_COMMIT"))"
  done_step tree
fi

# ---- 2b. The split sets' SUM= lines (B-82 Part 2's sidecar) in the tree copy's templates -------------------------
stop_check split_sums
if ! is_done split_sums; then
  if [ -n "$SPLIT_SUMS" ]; then
    python3 -I "$HELPER" split-sums --tree "$TREE" --sidecar "$SPLIT_SUMS" --chain "$CHAIN" \
      --orig-dir "$P/templates_orig" > "$P/split_sums.out" 2>&1
    rc=$?
    cat "$P/split_sums.out" >> "$P/pipeline.log"
    [ "$rc" = 0 ] || die split_sums "$(grep -v '^split-sums: [A-Z0-9]*: [0-9]* SUM= lines' "$P/split_sums.out" | tail -n 3 | cut -c1-400 | paste -sd ' ' -) (read $P/split_sums.out)"
  else
    log "split_sums: SPLIT_SUMS is empty: the templates' own SUM= lines are used"
  fi
  done_step split_sums
fi

# ---- 3. Metrics for the rest of the chain ---------------------------------------------------------------------------
if ! is_done metrics; then
  if dry || ! systemctl --user is-active -q "$METRICS_UNIT" 2> /dev/null; then
    run metrics systemd-run --user --unit="$METRICS_UNIT" --collect \
      -p StandardOutput=append:"$P/metrics.log" -p StandardError=append:"$P/metrics.log" \
      nice -n 10 python3 -I "$TREE/scripts/oci/oci_metrics.py" --pipeline "$P" --stages-home "$STAGES_HOME" \
      --c46 "$BASE/c46" --train-dir "$WORK" --train-dir "$RHWORK" --max-hours 336 \
      || die metrics "could not launch unit $METRICS_UNIT"
  fi
  done_step metrics
fi

# ---- 4. The gates ---------------------------------------------------------------------------------------------------
stop_check gates
if ! is_done gates; then
  log "gates: checking (thresholds approved: $GATES_APPROVED)"
  rm -f "$P/GATES.json"  # this chain's own record of an earlier check; never read in place of a new one
  chain_own=""  # card A-44c: the chain stages' new Gbp from the ownership step when it has run
  is_done ownership && chain_own=$P/promote/ownership.json
  python3 -I "$HELPER" gates --out "$P/GATES.json" --tree "$TREE" --root "$ROOT" --p1 "$P1" --work1 "$WORK1" \
    --stages-home "$STAGES_HOME" --prev "$PREV_REL" --prev-stages "$STAGES_R26121" --chain "$CHAIN" \
    --release "$REL" --approval "$GATES_APPROVED" \
    --examples-min "$GATE_EXAMPLES_MIN" --nr50-max-gb "$GATE_NR50_PEAK_MAX_GB" --disk-max-tb "$GATE_DISK_MAX_TB" \
    --cost-margin "$GATE_COST_MARGIN" --spend-max-usd "$GATE_SPEND_MAX_USD" --price-usd-h "$PRICE_USD_H" \
    --r26121-total-gbp "$R26121_TOTAL_GBP" --r26121-new-gbp "$R26121_NEW_GBP" --r26122-new-gbp "$R26122_NEW_GBP" \
    --swap-after "$SWAP_AFTER" --wave-log "$R26121_WAVE_LOG" --prev-ownership "$R26121_OWNERSHIP" \
    --credit-usd "$CREDIT_USD" --instance-start "$INSTANCE_START" --now "$GATE_NOW" --tmp-used-bytes "$GATE_TMP_USED_B" \
    --rehearse-min "$R26121_REHEARSE_MIN" --before-min "$R26121_BEFORE_MIN" --chain-ownership "$chain_own" \
    --nr50-split "$NR50_PREFILTER_SPLIT" --retire-prev "$RETIRE_PREV" \
    --tar-dir "$BACKUP_DIR" --train-tmp "${TRAIN_TMP:-$WORK/tmp}" --vol-max-frac "$GATE_VOL_MAX_FRAC" \
    --fs-table "$GATE_FS_TABLE" \
    --jobs "$SUM_JOBS" > "$P/gates.out" 2>&1
  rc=$?
  cat "$P/gates.out" >> "$P/pipeline.log"
  [ -s "$P/GATES.json" ] || die gates "the gates were not computed (exit $rc: $(tail -n 3 "$P/gates.out" | cut -c1-300 | paste -sd ' ' -); read $P/gates.out)"
  if [ "$rc" != 0 ]; then
    die gates "failed: $(grep ': FAIL:' "$P/gates.out" | sed 's/^gate \([^:]*\): FAIL.*/\1/' | paste -sd ' ' -)$(grep '^inputs: stage' "$P/gates.out" | cut -c1-300 | paste -sd ' ' - | sed 's/^/ (/; s/$/)/'); read $P/GATES.json"
  fi
  done_step gates
fi

# ---- 5. Card A-29's ownership over r26.12.1's root and the chain (in the image) ------------------------------------
stop_check ownership
if ! is_done ownership; then
  mkdir -p "$P/promote"
  log "ownership: card A-29's compute over $PREV_REL's root and $CHAIN ($OWN_WORKERS readers)"
  run ownership systemd-run --user --scope --quiet -p MemoryMax="$OWN_MEM" -p MemorySwapMax=0 nice -n 10 \
    singularity exec --cleanenv --bind "$BASE" --env PYTHONPATH="$TREE/src" "$IMAGE" \
    python "$HELPER" ownership --tree "$TREE" --root "$ROOT" --prev "$PREV_REL" --prev-last "$PREV_LAST" \
    --chain "$CHAIN" --meta "$P/promote/meta" --tmp "$P/promote/work" --out "$P/promote/ownership.json" \
    --workers "$OWN_WORKERS" >> "$P/promote/ownership.log" 2>&1
  rc=$?
  [ "$rc" = 0 ] || die ownership "the ownership run exited $rc (read $P/promote/ownership.log)"
  [ -s "$P/promote/ownership.json" ] || die ownership "no $P/promote/ownership.json"
  done_step ownership
fi

# ---- 6. Promote: the report checked, then the confs and their note in this chain's tree -----------------------------
stop_check promote
if ! is_done promote; then
  python3 -I "$HELPER" promote --tree "$TREE" --ownership "$P/promote/ownership.json" --chain "$CHAIN" \
    --prev-last "$PREV_LAST" --release "$REL" --promoted "$P/promoted" --projected-new-gbp "$R26122_NEW_GBP" \
    --miss-max "$GATE_PROJECTION_MISS" > "$P/promote.out" 2>&1
  rc=$?
  cat "$P/promote.out" >> "$P/pipeline.log"
  [ "$rc" = 0 ] || die promote "$(grep -v '^Traceback' "$P/promote.out" | tail -n 5 | cut -c1-400 | paste -sd ' ' -) (read $P/promote.out)"
  done_step promote
fi

# ---- 7. Every stage's SUM= files at its INPUTS path, before the wave ------------------------------------------------
stop_check inputs
if ! is_done inputs; then
  python3 -I "$HELPER" sums --tree "$TREE" --confs "$BSP/stages" --chain "$CHAIN" --out "$P/inputs.json" \
    --jobs "$SUM_JOBS" > "$P/inputs.out" 2>&1
  rc=$?
  cat "$P/inputs.out" >> "$P/pipeline.log"
  [ "$rc" = 0 ] || die inputs "$(grep '^inputs: stage' "$P/inputs.out" | cut -c1-300 | paste -sd ' ' -) (read $P/inputs.json)"
  done_step inputs
fi

# ---- 8. The train's rehearsal, alone on the host, before the wave ---------------------------------------------------
stop_check train_rh
if ! is_done train_rh; then
  mkdir -p "$RHWORK"
  log "train_rh: release_train.sh rehearse in $RHWORK"
  run train_rh env ${TRAIN_TMP:+"TRAIN_TMP=${TRAIN_TMP}_rh"} TREE="$TREE" REAL_ROOT="$ROOT" ROOT="$ROOT" WORK="$RHWORK" PROFILE="$TREE/profiles/oci_bm_opt3.yaml" \
    IMAGE="$IMAGE" DIGEST="$DIGEST" bash "$BSP/release_train.sh" rehearse >> "$RHWORK/launch.log" 2>&1
  rc=$?
  [ "$rc" = 0 ] || die train_rh "release_train.sh rehearse exited $rc (read $RHWORK/launch.log and $RHWORK/driver.log)"
  [ -e "$RHWORK/rh/OK" ] || die train_rh "the rehearsal exited 0 and left no $RHWORK/rh/OK"
  done_step train_rh
fi

# ---- 8b. Card A-44d: r26.12.1's RELAYED and tower's verified sums, then the tower_verified gate ---------------------
# Only this gate and the retire need r26.12.1's relay finished; every step before ran from its RELAY_READY. The gate is
# recorded in GATES.json beside the others; a failure writes FAILED. A relaunched chain whose wait.DONE the old rule
# wrote (RELAYED and the sums) runs this step too, since it has no wait_relayed.DONE.
stop_check wait_relayed
if ! is_done wait_relayed; then
  t0=$(date +%s)
  last=""
  while :; do
    stop_check wait_relayed
    have_relayed=0
    have_sums=0
    [ -e "$P1/RELAYED" ] && have_relayed=1
    [ -s "$P/tower/SHA256SUMS.$PREV_US" ] && have_sums=1
    [ "$have_relayed" = 1 ] && [ "$have_sums" = 1 ] && break
    s="wait_relayed: waiting: $PREV_REL RELAYED $have_relayed, tower's sums of $PREV_REL $have_sums; $PREV_REL's state: $(head -c 300 "$P1/state" 2> /dev/null)$([ -e "$P1/FAILED" ] && echo "; its FAILED: $(head -c 300 "$P1/FAILED")")"
    [ "$s" != "$last" ] && log "$s"
    last=$s
    if [ $(( $(date +%s) - t0 )) -ge "$WAIT_PREV_S" ]; then
      [ "$have_relayed" = 1 ] || die wait_relayed "no $P1/RELAYED after $WAIT_PREV_S s"
      die wait_relayed "no tower sums $P/tower/SHA256SUMS.$PREV_US after $WAIT_PREV_S s (tower_relay.sh attest $PREV_REL pushes them)"
    fi
    sleep "$POLL_S"
  done
  python3 -I "$HELPER" tower --gates "$P/GATES.json" --p1 "$P1" --tower-sums "$P/tower/SHA256SUMS.$PREV_US" \
    > "$P/tower_gate.out" 2>&1
  rc=$?
  cat "$P/tower_gate.out" >> "$P/pipeline.log"
  [ "$rc" = 0 ] || die wait_relayed "failed: tower_verified or the gate record: $(tail -n 2 "$P/tower_gate.out" | cut -c1-300 | paste -sd ' ' -); read $P/GATES.json"
  done_step wait_relayed
fi

# ---- 8c. Card A-44c, optional (RETIRE_PREV=1, DEC-98 (1)): retire r26.12.1 before the wave ----------------------------
# As the r26.12.1 pipeline's retire step retired r26.11.4 (oracle-compute.md §1.2): `release retire --keep-latest 0` in
# the image, the local tar and tower's copy with the sha256 tower verified, its output in $P/retire.log, the archived
# record checked after; then `bio-box releases` into $P/releases_after_retire.txt. Only when GATES.json's
# tower_verified gate passed (step wait_relayed, card A-44d). The CLI keeps its own guards (R-04: the tar's sha256 and
# every removed file a member).
if [ "$RETIRE_PREV" = 1 ]; then
  stop_check retire
  if ! is_done retire; then
    python3 -I -c 'import json, sys; sys.exit(0 if json.load(open(sys.argv[1]))["gates"]["tower_verified"]["pass"] is True else 1)' \
      "$P/GATES.json" 2> /dev/null || die retire "the tower_verified gate did not pass in $P/GATES.json: $PREV_REL is not retired"
    tname=added_$PREV_US.tar
    tpath=$(awk -v f="$tname" '{n = $2; sub(/.*\//, "", n)} n == f {print $2}' "$P1/relay.sha256" | head -n 1)
    tsha=$(awk -v f="$tname" '{n = $2; sub(/.*\//, "", n)} n == f {print $1}' "$P1/relay.sha256" | head -n 1)
    wsha=$(awk -v f="$tname" '$2 == f {print $1}' "$P/tower/SHA256SUMS.$PREV_US" | head -n 1)
    [ -f "$tpath" ] || die retire "no local $tname in $P1/relay.sha256 (or not a file: '$tpath')"
    [[ "$tsha" =~ ^[0-9a-f]{64}$ ]] || die retire "no sha256 of $tname in $P1/relay.sha256"
    [ "$wsha" = "$tsha" ] || die retire "tower's sha256 of $tname ('$wsha') is not the relay list's ($tsha)"
    log "retire: $PREV_REL with --keep-latest 0 (--tar $tpath, --copy $TOWER_BACKUPS/$tname)"
    run retire singularity exec --cleanenv --bind "$BASE" --env PYTHONPATH="$TREE/src" "$IMAGE" \
      python -m biobox.cli release retire --root "$ROOT" --release "$PREV_REL" --keep-latest 0 \
      --tar "$tpath=$tsha" --copy "$TOWER_BACKUPS/$tname=$wsha" >> "$P/retire.log" 2>&1
    rc=$?
    [ "$rc" = 0 ] || die retire "release retire $PREV_REL exited $rc (read $P/retire.log)"
    [ -e "$ROOT/archived/release=$PREV_REL.json" ] || die retire "no $ROOT/archived/release=$PREV_REL.json after retiring $PREV_REL (read $P/retire.log)"
    run retire singularity exec --cleanenv --bind "$BASE" --env PYTHONPATH="$TREE/src" "$IMAGE" \
      python -m biobox.cli releases --root "$ROOT" > "$P/releases_after_retire.txt" 2>&1 \
      || die retire "bio-box releases failed (read $P/releases_after_retire.txt)"
    log "retire: $(df -h "$ROOT" | tail -n 1)"
    done_step retire
  fi
fi

# ---- 9. The wave: one rehearsal per conf kind, then the chain -------------------------------------------------------
stop_check wave
if ! is_done wave; then
  WAVE_SH=$BSP/stage_wave.sh
  opts=()
  read -r -a stages <<< "$CHAIN"
  if [ -n "$RESUME_AT" ]; then
    padded=" $CHAIN "
    case "$padded" in *" $RESUME_AT "*) ;; *) die wave "RESUME_AT=$RESUME_AT is not a stage of the chain" ;; esac
    [ -n "$FROM_MODE" ] || die wave "RESUME_AT needs FROM_MODE"
    read -r -a stages <<< "$RESUME_AT ${padded#*" $RESUME_AT "}"
    opts=(--resume-at "$RESUME_AT" --from-mode "$FROM_MODE")
  elif grep -q -- '--rehearse-kinds' "$WAVE_SH"; then
    opts=(--rehearse-kinds)
  elif [ "$REQUIRE_REHEARSE_KINDS" = 1 ]; then
    die wave "the tree's stage_wave.sh has no --rehearse-kinds (card B-85): the stage rehearsals would not all run before the first stage (REQUIRE_REHEARSE_KINDS=0 lets each kind rehearse at its first stage, in the wave)"
  else
    log "wave: no --rehearse-kinds in the tree (card B-85); REQUIRE_REHEARSE_KINDS=0: each conf kind rehearses at its first stage, in the wave"
  fi
  log "wave: ${opts[*]} ${stages[*]}"
  run wave env STAGE_ROOT="$ROOT" STAGES_HOME="$STAGES_HOME" TREE="$TREE" PROFILE="$TREE/profiles/oci_bm_opt3.yaml" \
    IMAGE="$IMAGE" DIGEST="$DIGEST" BACKUP_DIR="$BACKUP_DIR" SMALL_BACKUP_DIR="$SMALL_BACKUP_DIR" "${WAVE_ENV[@]}" \
    bash "$WAVE_SH" "${opts[@]}" "$P/wave.log" "${stages[@]}" >> "$P/wave.out" 2>&1
  rc=$?
  if [ "$rc" != 0 ]; then
    [ "$rc" = 3 ] && [ -e "$ROOT/STOP" ] && stopped wave "stage_wave.sh exited 3 on $ROOT/STOP (read the last line of $P/wave.log)"
    die wave "stage_wave.sh exited $rc (read the last line of $P/wave.log, then the stage's driver.log)"
  fi
  done_step wave
fi

# ---- 10. The release train ------------------------------------------------------------------------------------------
stop_check train
if ! is_done train; then
  mkdir -p "$WORK"
  log "train: release_train.sh run --release $REL"
  run train env "${TRAIN_ENV[@]}" ${TRAIN_TMP:+"TRAIN_TMP=$TRAIN_TMP"} TREE="$TREE" REAL_ROOT="$ROOT" IMAGE="$IMAGE" DIGEST="$DIGEST" BACKUP_DIR="$BACKUP_DIR" \
    bash "$BSP/release_train.sh" run --root "$ROOT" --work "$WORK" --profile "$TREE/profiles/oci_bm_opt3.yaml" \
    --release "$REL" >> "$P/train.out" 2>&1
  rc=$?
  [ "$rc" = 0 ] || die train "release_train.sh exited $rc (read $P/train.out and $WORK/driver.log)"
  [ "$(head -n 1 "$WORK/DONE" 2> /dev/null)" = "$REL" ] || die train "$WORK/DONE does not name $REL"
  done_step train
fi

# ---- 11. The release's own tar, from the train's root_added.tsv -------------------------------------------------------
stop_check release_tar
if ! is_done release_tar; then
  name=added_$REL_US.tar
  dst=$BACKUP_DIR/$name
  tmp=$BACKUP_DIR/.$name.tmp
  [ -e "$dst" ] && die release_tar "$dst already exists; it is never overwritten"
  awk -F '\t' 'NR > 1 {print $1}' "$WORK/root_added.tsv" > "$P/release_added_paths.txt" || die release_tar "no $WORK/root_added.tsv"
  n=$(wc -l < "$P/release_added_paths.txt")
  [ "$n" -gt 0 ] || die release_tar "root_added.tsv lists no file"
  [ -e "$tmp" ] && die release_tar "$tmp exists; a person reads it"
  tar -C "$ROOT" -cf "$tmp" -T "$P/release_added_paths.txt" || die release_tar "tar failed"
  [ "$(tar -tf "$tmp" | wc -l)" = "$n" ] || die release_tar "the tar does not hold the $n files"
  mv -n "$tmp" "$dst" || die release_tar "mv -n failed"
  [ -e "$tmp" ] && die release_tar "$dst appeared during the tar; $tmp kept"
  log "release tar: $dst ($n files, $(stat -c %s "$dst") bytes)"
  done_step release_tar
fi

# ---- 12. Ready for tower: the sha256 of every tar this build wrote ---------------------------------------------------
stop_check relay_ready
if ! is_done relay_ready; then
  : > "$P/relay.sha256.tmp"
  for s in $CHAIN; do
    b=$STAGES_HOME/${s,,}/backup.tsv
    [ -s "$b" ] || die relay_ready "no $b"
    printf '%s  %s\n' "$(cut -f3 "$b")" "$(cut -f1 "$b")" >> "$P/relay.sha256.tmp"
  done
  printf '%s  %s\n' "$(sha_of "$BACKUP_DIR/added_$REL_US.tar")" "$BACKUP_DIR/added_$REL_US.tar" >> "$P/relay.sha256.tmp"
  sha256sum -c "$P/relay.sha256.tmp" > "$P/relay.check" 2>&1 || die relay_ready "a tar does not match its recorded sha256 (read $P/relay.check)"
  mv -f "$P/relay.sha256.tmp" "$P/relay.sha256"
  done_step relay_ready
  now > "$P/RELAY_READY"
fi
log "chain finished: tower relays (watch for $P/RELAYED), then a person terminates the instance (oracle-compute.md §7 step 4)"
