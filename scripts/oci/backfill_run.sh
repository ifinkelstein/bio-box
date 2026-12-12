#!/bin/bash
# Card B-86f: the OCI launcher of the idle-capacity backfill (DEC-109; DEC-120; planning/design/B-86_idle_backfill.md
# §2, §5; oracle-compute.md §8.5; scripts/oci/README.md "The backfill").
#
#   bash <tree>/scripts/oci/backfill_run.sh check|start|stop|status
#
# start   on the instance, as the account (not in a unit): every check below, then the host controller
#         (`python3 -I <tree>/src/biobox/backfill_gate.py control`, cards B-86b, B-86g) in its own unit
#         biobox-bf-control, outside the slice; once that unit is active (and still active SETTLE_S later), the
#         driver (`bio-box backfill run`, card B-86c, in the image) in unit biobox-bf-1 of the profile's
#         backfill_slice. A controller already active is kept. Writes only <side>/../logs/.
# check   every check of start, then prints the two launches; starts nothing, writes nothing.
# stop    writes <side>/STOP and waits (at most STOP_WAIT_S) until biobox-bf-1 and biobox-bf-control have ended:
#         the driver launches nothing more and its running shards finish (run-step checks <side>/STOP before it
#         publishes); the controller keeps gating the slice and exits by itself (75) once it is empty. It stops no
#         unit. Remove <side>/STOP by hand before the next start.
# status  the two units, the slice's units, and `bio-box backfill status` (read only, in the image).
#
# The checks (any one refuses, exit 2, or 75 on a STOP file, before anything is started):
#  - the profile (in the image, biobox.profile) names backfill_slice and backfill_mem_max; the backfill root is
#    biobox.backfill.side_root (backfill_root, else <tmp>/backfill/root);
#  - the HMM file has the bytes and sha256 of refdb.yaml's pfam 39.0 entry (admission checks the same sha256,
#    card B-86d) and `bio-box backfill run` reads it as stored (biobox.l1.domains.iter_hmms: .hmm, .hmm.gz);
#  - no <root>/STOP, no <side>/STOP (exit 75);
#  - no unit oci-r26121-pipeline or c46-train-* active: r26.12.1's train tree counts the slice in run-step's
#    allowance (DEC-120 (1)), so nothing starts beside it; also r26.12.2's train, whose units share the prefix;
#  - no unit other than biobox-bf-* in the slice (its cgroup directory): the DEC-120 staging units live in the
#    same slice, and the controller caps (MemoryMax), throttles (CPUQuota) and freezes the whole slice;
#  - (start) biobox-bf-1 not active: one driver at a time.
# The last three are read again just before the driver starts.
#
# Units. This script calls systemctl only to read (is-active, list-units) and starts only biobox-bf-control and
# biobox-bf-1; it never stops, freezes or changes another unit (oci-r26122-*, oci-r26121-*, c46-*, the stages'
# <stage>-<n> units). The scan order is the driver's own queue (DEC-109 (2), design §4.2: stages annotated with
# another Pfam version first, then FIRST, then the called stages, smallest first); STAGES narrows it.
#
# Settings (environment; defaults for the instance):
#   BASE=/tmp/if2453  TREE=<the tree holding this script>  PROFILE=$TREE/profiles/oci_bm_opt3.yaml
#   IMAGE=$BASE/runtime/images/bio-box_faec1f4.sif  ROOT=$BASE/oci_root  HMM=$BASE/runtime/pfam_39_0/Pfam-A.hmm.gz
#   REFDB=$TREE/refdb.yaml  RATE_FACTOR=1.574 (stage.SCAN_RATE_FACTOR pfam 39.0, measured, card R-28; passed
#   explicitly until card R-30 makes it the default)  CPUS=4 (threads per shard; the controller's --shard-threads)
#   JOBS=8 (shards at once; estimate: 36 physical cores - the controller's margin 2 - about 2 the wave keeps busy on
#   average (r26.12.1, 4.3% of 72 threads, measured), / 4 threads; the controller's CPUQuota bounds it in any case)
#   STAGES=S1,S2 (only these)  FIRST=S3,S4 (these first after the annotated ones)  HOST_PYTHON=python3
#   WAIT_ACTIVE_S=60  SETTLE_S=5  STOP_WAIT_S=7200 (estimate: about two of C5's longest shard, 3,467 s, measured)
#   CGROUP_ROOT=/sys/fs/cgroup
#
# Launch (oracle-compute.md §8.5): bash /tmp/if2453/tree_backfill/scripts/oci/backfill_run.sh check, then start.

set -uo pipefail

MODE=${1:-}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BASE=${BASE:-/tmp/if2453}
TREE=${TREE:-$(cd "$HERE/../.." && pwd)}
PROFILE=${PROFILE:-$TREE/profiles/oci_bm_opt3.yaml}
IMAGE=${IMAGE:-$BASE/runtime/images/bio-box_faec1f4.sif}
ROOT=${ROOT:-$BASE/oci_root}
HMM=${HMM:-$BASE/runtime/pfam_39_0/Pfam-A.hmm.gz}
REFDB=${REFDB:-$TREE/refdb.yaml}
RATE_FACTOR=${RATE_FACTOR:-1.574}
CPUS=${CPUS:-4}
JOBS=${JOBS:-8}
STAGES=${STAGES:-}
FIRST=${FIRST:-}
HOST_PYTHON=${HOST_PYTHON:-python3}
WAIT_ACTIVE_S=${WAIT_ACTIVE_S:-60}
SETTLE_S=${SETTLE_S:-5}
STOP_WAIT_S=${STOP_WAIT_S:-7200}
CGROUP_ROOT=${CGROUP_ROOT:-/sys/fs/cgroup}
LIB=pfam
LIB_VERSION=39.0
CUTOFF=gathering
CTL_UNIT=biobox-bf-control
DRV_UNIT=biobox-bf-1
BLOCKING=(oci-r26121-pipeline.service 'c46-train-*')
EXIT_REFUSED=2
EXIT_STOP=75

LOGS=""
say() {
  echo "backfill_run: $*"
  if [ -n "$LOGS" ] && [ -d "$LOGS" ]; then echo "$(date -u +%FT%TZ) $*" >> "$LOGS/launch.log"; fi
  return 0
}
refuse() { say "refused: $1; nothing was started"; exit "${2:-$EXIT_REFUSED}"; }
active() { systemctl --user is-active --quiet "$1" > /dev/null 2>&1; }

case "$MODE" in
  check|start|stop|status) ;;
  *) echo "usage: backfill_run.sh check|start|stop|status (card B-86f)" >&2; exit "$EXIT_REFUSED" ;;
esac

# ---- What the host must have -------------------------------------------------------------------------------------
[ -f "$TREE/src/biobox/backfill_gate.py" ] || refuse "$TREE holds no src/biobox/backfill_gate.py (cards B-86b, B-86g)"
[ -f "$PROFILE" ] || refuse "no profile $PROFILE"
[ -f "$IMAGE" ] || refuse "no image $IMAGE"
for tool in systemctl systemd-run singularity "$HOST_PYTHON"; do
  command -v "$tool" > /dev/null 2>&1 || refuse "no $tool on PATH (run this on the instance, not in the image)"
done
HOST_PY=$(command -v "$HOST_PYTHON")  # absolute paths for the units: the user manager has its own PATH
SING=$(command -v singularity)

# ---- The profile, refdb.yaml and the HMM, read in the image --------------------------------------------------------
CHECK_HMM=1
[ "$MODE" = stop ] || [ "$MODE" = status ] && CHECK_HMM=0
pre=$(singularity exec --cleanenv --bind "$BASE" --env PYTHONPATH="$TREE/src" "$IMAGE" \
  python - "$PROFILE" "$REFDB" "$HMM" "$LIB" "$LIB_VERSION" "$CHECK_HMM" <<'PY'
import hashlib
import sys
from pathlib import Path

import yaml

from biobox import backfill, profile
from biobox.l1 import domains

prof_path, refdb_path, hmm_path, lib, ver, check_hmm = sys.argv[1:7]


def refuse(why: str) -> None:
    print(f"refused: {why}")
    sys.exit(2)


try:
    p = profile.load(prof_path)
except Exception as e:  # noqa: BLE001 - any error of the profile is a refusal
    refuse(f"profile {prof_path}: {type(e).__name__}: {e}")
if not p.backfill_slice:
    refuse(f"profile {prof_path} names no backfill_slice: no backfill on this host (DEC-109 (5))")
if not p.backfill_mem_max:
    refuse(f"profile {prof_path} names no backfill_mem_max (the MemoryMax of the slice)")
if check_hmm == "1":
    dbs = (yaml.safe_load(Path(refdb_path).read_text()) or {}).get("databases") or []
    ent = [d for d in dbs if d.get("name") == lib and str(d.get("version")) == ver]
    if len(ent) != 1:
        refuse(f"{refdb_path}: {len(ent)} entries for {lib} {ver}, want 1")
    want_sha, want_bytes = str(ent[0].get("sha256")), int(ent[0].get("bytes") or -1)
    entry = f"the {lib} {ver} entry of {refdb_path}: {want_bytes} bytes, sha256 {want_sha}"
    h = Path(hmm_path)
    if not h.is_file():
        refuse(f"no HMM file {h} ({entry})")
    if h.stat().st_size != want_bytes:
        refuse(f"{h} has {h.stat().st_size} bytes, not those of {entry}")
    sha = hashlib.sha256()
    with h.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            sha.update(block)
    if sha.hexdigest() != want_sha:
        refuse(f"{h} has sha256 {sha.hexdigest()}, not that of {entry}")
    # Every model, read as the driver reads the file (a generator left open after one model aborts pyhmmer at exit).
    try:
        n = sum(1 for _ in domains.iter_hmms(h))
    except Exception as e:  # noqa: BLE001 - what the driver could not read
        refuse(f"{h} is not readable as stored by bio-box backfill run (domains.iter_hmms: {type(e).__name__}: {e})")
    want_models = ent[0].get("models")
    if n == 0 or (want_models is not None and n != int(want_models)):
        refuse(f"{h} holds {n} models, not the {want_models} of the {lib} {ver} entry of {refdb_path}")
    print(f"hmm=checked: {want_bytes} bytes, sha256 {want_sha}, {n} models ({entry})")
print(f"slice={p.backfill_slice}")
print(f"mem_max={p.backfill_mem_max}")
print(f"side={backfill.side_root(p)}")
PY
)
rc=$?
if [ "$rc" != 0 ]; then
  why=$(printf '%s\n' "$pre" | sed -n 's/^refused: //p' | head -n 1)
  refuse "preflight in the image exited $rc: ${why:-$(printf '%s\n' "$pre" | tail -n 1) (its error output is above)}"
fi
SLICE=$(printf '%s\n' "$pre" | sed -n 's/^slice=//p')
MEM_MAX=$(printf '%s\n' "$pre" | sed -n 's/^mem_max=//p')
SIDE=$(printf '%s\n' "$pre" | sed -n 's/^side=//p')
HMM_LINE=$(printf '%s\n' "$pre" | sed -n 's/^hmm=//p')
[ -n "$SLICE" ] && [ -n "$MEM_MAX" ] && [ -n "$SIDE" ] || refuse "the preflight gave no slice, MemoryMax or backfill root"
LOGS=$(dirname "$SIDE")/logs
UID_NOW=$(id -u)
SLICE_DIR="$CGROUP_ROOT/user.slice/user-$UID_NOW.slice/user@$UID_NOW.service/$SLICE"

slice_units() {  # every unit (cgroup directory) in the slice now
  local d
  [ -d "$SLICE_DIR" ] || return 0
  for d in "$SLICE_DIR"/*/; do
    [ -d "$d" ] && basename "$d"
  done
}

checks() {  # MODE: the STOP files, the blocking units, the slice's units, the driver (start)
  local u out foreign=()
  for f in "$ROOT/STOP" "$SIDE/STOP"; do
    [ -e "$f" ] && refuse "$f exists" "$EXIT_STOP"
  done
  out=$(systemctl --user list-units --state=active,activating,deactivating,reloading --no-legend --plain \
        "${BLOCKING[@]}") || refuse "no answer from systemctl --user list-units: the build's state is unknown"
  out=$(printf '%s\n' "$out" | awk 'NF {print $1}' | paste -sd' ' -)
  [ -z "$out" ] || refuse "r26.12.1's pipeline or a release train is running ($out); its tree counts the slice (DEC-120 (1))"
  while IFS= read -r u; do
    [ -n "$u" ] || continue
    case "$u" in biobox-bf-*) ;; *) foreign+=("$u") ;; esac
  done < <(slice_units)
  [ "${#foreign[@]}" = 0 ] || refuse "units not of the backfill are in $SLICE (${foreign[*]}): the controller would cap, throttle and freeze them with it (DEC-120 staging units); start the backfill when they have ended"
  if [ "$1" = start ] && active "$DRV_UNIT"; then
    refuse "$DRV_UNIT is already running (backfill_run.sh status; stop ends it)"
  fi
  return 0
}

CTL_CMD=("$HOST_PY" -I "$TREE/src/biobox/backfill_gate.py" control --slice "$SLICE" --mem-max "$MEM_MAX"
         --root "$ROOT" --side "$SIDE" --shard-threads "$CPUS" --jsonl "$LOGS/control.jsonl")
CTL_RUN=(systemd-run --user --unit="$CTL_UNIT" --collect -p StandardOutput=append:"$LOGS/control.log"
         -p StandardError=append:"$LOGS/control.log" "${CTL_CMD[@]}")
DRV_ARGS=(backfill run --profile "$PROFILE" --root "$ROOT" --side "$SIDE" --library "$LIB" "$LIB_VERSION" "$HMM"
          "$CUTOFF" --rate-factor "$RATE_FACTOR" --cpus "$CPUS" --jobs "$JOBS")
[ -n "$STAGES" ] && DRV_ARGS+=(--stages "$STAGES")
[ -n "$FIRST" ] && DRV_ARGS+=(--first "$FIRST")
DRV_RUN=(systemd-run --user --slice="$SLICE" --unit="$DRV_UNIT" --collect -p MemoryMax="$MEM_MAX" -p MemorySwapMax=0
         -p OOMScoreAdjust=1000 -p Nice=19 -p IOSchedulingClass=idle
         -p StandardOutput=append:"$LOGS/driver.log" -p StandardError=append:"$LOGS/driver.log"
         "$SING" exec --cleanenv --env PYTHONUNBUFFERED=1 --bind /sys/fs/cgroup:/sys/fs/cgroup:ro --bind "$BASE"
         --env PYTHONPATH="$TREE/src" "$IMAGE" python -m biobox.cli "${DRV_ARGS[@]}")

# ---- stop and status ---------------------------------------------------------------------------------------------
if [ "$MODE" = stop ]; then
  mkdir -p "$SIDE" || refuse "cannot make $SIDE"
  [ -d "$LOGS" ] || LOGS=""
  [ -e "$SIDE/STOP" ] || echo "$(date -u +%FT%TZ) backfill_run.sh stop" > "$SIDE/STOP" || refuse "cannot write $SIDE/STOP"
  say "$SIDE/STOP written; waiting up to $STOP_WAIT_S s for $DRV_UNIT and $CTL_UNIT to end"
  for ((i = 0; i < STOP_WAIT_S; i++)); do
    if ! active "$DRV_UNIT" && ! active "$CTL_UNIT"; then
      say "stopped: $DRV_UNIT and $CTL_UNIT have ended; remove $SIDE/STOP before the next start"
      exit 0
    fi
    sleep 1
  done
  left=""
  for u in "$DRV_UNIT" "$CTL_UNIT"; do active "$u" && left+=" $u"; done
  say "still running after $STOP_WAIT_S s:$left (units in $SLICE: $(slice_units | paste -sd' ' -)); $SIDE/STOP stays"
  exit 1
fi
if [ "$MODE" = status ]; then
  for u in "$CTL_UNIT" "$DRV_UNIT"; do
    echo "$u: $(systemctl --user is-active "$u" 2> /dev/null)"
  done
  echo "units in $SLICE: $(slice_units | paste -sd' ' -)"
  ST_ARGS=(backfill status --profile "$PROFILE" --root "$ROOT" --side "$SIDE" --library "$LIB" "$LIB_VERSION"
           --rate-factor "$RATE_FACTOR")
  [ -n "$STAGES" ] && ST_ARGS+=(--stages "$STAGES")
  [ -n "$FIRST" ] && ST_ARGS+=(--first "$FIRST")
  singularity exec --cleanenv --bind "$BASE" --env PYTHONPATH="$TREE/src" "$IMAGE" python -m biobox.cli "${ST_ARGS[@]}"
  exit $?
fi

# ---- check and start ---------------------------------------------------------------------------------------------
checks "$MODE"
if [ "$MODE" = check ]; then
  say "HMM: $HMM_LINE"
  say "would start the controller: ${CTL_RUN[*]}"
  say "then the driver: ${DRV_RUN[*]}"
  exit 0
fi

mkdir -p "$LOGS" || refuse "cannot make $LOGS"
say "start (tree $TREE, profile $PROFILE, root $ROOT, backfill root $SIDE, slice $SLICE, MemoryMax $MEM_MAX)"
say "HMM: $HMM_LINE"
if active "$CTL_UNIT"; then
  say "$CTL_UNIT is already active; kept"
else
  say "starting the controller: ${CTL_RUN[*]}"
  "${CTL_RUN[@]}" || refuse "systemd-run of $CTL_UNIT failed (read $LOGS/control.log); no driver without the controller" 1
fi
up=0
for ((i = 0; i < WAIT_ACTIVE_S; i++)); do
  if active "$CTL_UNIT"; then up=1; break; fi
  sleep 1
done
[ "$up" = 1 ] || refuse "$CTL_UNIT is not active after $WAIT_ACTIVE_S s (read $LOGS/control.log); no driver without the controller" 1
sleep "$SETTLE_S"
active "$CTL_UNIT" || refuse "$CTL_UNIT ended within $SETTLE_S s of its start (read $LOGS/control.log); no driver without the controller" 1
checks start  # again: nothing may have changed while the controller started
say "starting the driver: ${DRV_RUN[*]}"
"${DRV_RUN[@]}" || refuse "systemd-run of $DRV_UNIT failed (read $LOGS/driver.log)" 1
say "started: $CTL_UNIT (log $LOGS/control.log, $LOGS/control.jsonl) and $DRV_UNIT in $SLICE (log $LOGS/driver.log)"
exit 0
