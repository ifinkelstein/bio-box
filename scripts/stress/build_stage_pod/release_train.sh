#!/bin/bash
# Card C-46: the release train (DEC-52, DEC-53, DEC-54, B-49, W-35).
#
# Cuts the next rolling release from every complete stage (`called` or `annotated`) in the data root,
# preserving the latest defined release's stage order and appending newly complete stages in `inputs.json`
# timestamp order. Incomplete and `stored`-only stages are named and left out, never waited for.
# Never deletes or moves anything of an earlier release.
#
# Card A-15: `run` in a $WORK whose release it launched and left unfinished (its plan.json names a release with run
# records in the root and no manifest, and the plan names it again with the same stages) resumes it: it keeps the first
# launch's before/listing.tsv, before/verify-*.log and estimate/before.json, verifies the earlier releases again into
# $WORK/resume-<n>/ (each manifest hash must equal the first launch's; card A-41: not when the release's manifest is
# published, which step 5 checks after the build), launches the same build-stage command (checked
# against the first launch's line in driver.log, with the same profile copy) as unit <prefix>-rel-<n>, a name not used
# before in this $WORK, and judges the rate guard against the first launch's estimate. Another release or other
# stages while such a release is unfinished are refused. `--dry-run` says `Action: resume ...` in that state.
#
# Usage (on the pod host):
#   bash scripts/stress/build_stage_pod/release_train.sh --dry-run [--root R] [--profile P] [--date YYYY-MM-DD] \
#        [--release R] [--parts K] [--same-stages]
#   bash scripts/stress/build_stage_pod/release_train.sh run [--root R] [--profile P] [--date YYYY-MM-DD] \
#        [--release R] [--parts K] [--same-stages] [--nr50-prefilter-split]
#   bash scripts/stress/build_stage_pod/release_train.sh rehearse
#
# Environment overrides:
#   ROOT        data root (default: /tmp/if2453/r10/root)
#   WORK        driver working directory outside ROOT (default: /tmp/if2453/c46/train)
#   TREE        code tree checkout (default: repo root of this script)
#   PROFILE     host profile YAML (default: $TREE/profiles/wilkcomp02.yaml)
#   IMAGE       runtime .sif (default: /stor/home/if2453/bio-box/images/bio-box_faec1f4.sif)
#   DIGEST      expected sha256: digest of IMAGE
#   PFAMDIR     Pfam directory to bind read-only
#   PFAM        Pfam-A.hmm.gz path for pack build
#   PFAMLIB     its pack --model name, <name>-<version> (default pfam-38.2; the plan check estimates it at its rate)
#   PARTS, CLUSTER_METHOD (hybrid-b1), PACK_PARTS (48), MEM, PACK_MEM, EX_MEM
#   NR50_PREFILTER_SPLIT  1 (or --nr50-prefilter-split): build-stage's --nr50-prefilter-split (card B-97, DEC-116),
#               the plan's fixed target split of NR50 step 0; default 0 (off). A resume keeps its first launch's choice
#   T, CPUS     build-stage's --threads and --scan-cpus (card A-42, DEC-103; default: min(18, the profile's smaller
#               cap), from the profile only; a resume takes unset ones from its first launch's line in driver.log)
#   J           build-stage's --scan-jobs, passed only when set (or on a resume whose first launch passed it);
#               otherwise build-stage runs cluster parts as many at once as the allowance admits at each launch
#   Q           the build unit's CPU quota (pod_run.sh --threads; default: the profile's larger cap)
#   PACK_JOBS, EX_THREADS  pack jobs and example threads (default: the live allowance, else the hour's cap)
#   VERIFY_JOBS  release verifies at once (card A-41; default: the live allowance, else the profile's cap for the
#                hour, divided by 2, at least 1, at most the number of releases)
#   CPU_MAX (280), TMP_MIN_GB (100), START_MIN_GB (250)
#   SAT_MEM     the saturation step's MemoryMax (card B-102; default 16G); BB_RO_MEM: that of every other short command
#               in the image (bb_ro; default 16G). systemd's size syntax only (digits and an optional K, M, G or T, or
#               infinity); another value is refused before any step
#   SCRATCH_MAX_GB  the scratch guard (default: free /tmp at launch plus the scratch present, less TMP_MIN_GB)
#   TRAIN_TMP   the train's temporary directory (card C-106, DEC-122; default $WORK/tmp): the build's scratch
#               (TRAIN_TMP/scratch), the pack build and the saturation's files; for a block volume. An absolute path in
#               a directory that exists (a volume that is not mounted is refused before any step), this train's alone,
#               under /tmp/if2453 (what every unit binds; the units made here bind it by name too). The scratch guard's
#               free space and START_MIN_GB are then also read on its filesystem. A resume keeps its first launch's
#   REFDB       the refdb.yaml admission checks each backfilled plan's HMM against (default: $TREE/refdb.yaml)
#
# Card B-86d (DEC-109; planning/design/B-86_idle_backfill.md §3.3): on a first launch, after the pack plan check (1b)
# and before the earlier releases' verify and the before listing (2), the complete stage-libraries that the backfill
# root holds for the plan's stages are admitted into the root, one run-step each (`bio-box backfill admit`, in a unit
# <prefix>-admit-<n>), and $WORK/admitted.tsv lists them (`train_check.py` reports them apart from the build). The
# backfill root is `--side B`, else $REALPROF's `backfill_root`, else <its tmp>/backfill/root: never the profile copy's
# (card B-86c points it under $WORK/tmp). Without one, nothing is admitted. A resume admits nothing: it keeps the first
# launch's listing. Nothing is admitted mid-train, and no release is cut for admissions alone (a train with nothing
# new stops before step 1b unless --same-stages).
set -u

BIN=$(cd "$(dirname "$0")" && pwd)
TREE=${TREE:-$(cd "$BIN/../../.." && pwd)}
ROOT=${ROOT:-/tmp/if2453/r10/root}
WORK=${WORK:-/tmp/if2453/c46/train}
REALPROF=${PROFILE:-$TREE/profiles/wilkcomp02.yaml}
IMAGE=${IMAGE:-/stor/home/if2453/bio-box/images/bio-box_faec1f4.sif}
DIGEST=${DIGEST:-sha256:d67300aa1321b571fa8da79e74dfccdd87a8dca2e56518f324902efa6b9f098a}
TESTIMAGE=${TESTIMAGE:-/stor/home/if2453/bio-box/images/bio-box-test_faec1f4.sif}
PYPATH=$TREE/src
PFAMDIR=${PFAMDIR:-/stor/scratch/Wilke/if2453/all-the-data/l0/refdb/pfam/38.2}
PFAM=${PFAM:-$PFAMDIR/Pfam-A.hmm.gz}
PFAMLIB=${PFAMLIB:-pfam-38.2}   # the pack's --model name of $PFAM (<name>-<version>); card R-30
BACKUP_DIR=${BACKUP_DIR:-/stor/work/Wilke/if2453/all-the-data/root_backups}
REAL_ROOT=${REAL_ROOT:-/tmp/if2453/r10/root}

T=${T:-}  # card A-42 (DEC-103): unset ones come from the profile (thread_counts) or a resume's first launch
J=${J:-}
CPUS=${CPUS:-}
Q=${Q:-}
MEM=${MEM:-750G}
PARTS=${PARTS:-}
CLUSTER_METHOD=${CLUSTER_METHOD:-hybrid-b1}
NR50_PREFILTER_SPLIT=${NR50_PREFILTER_SPLIT:-0}
PACK_PARTS=${PACK_PARTS:-}
PACK_JOBS=${PACK_JOBS:-}
VERIFY_JOBS=${VERIFY_JOBS:-}
PACK_MEM=${PACK_MEM:-}
EX_THREADS=${EX_THREADS:-}
EX_MEM=${EX_MEM:-}
SAT_MEM=${SAT_MEM:-16G}  # card B-102: r26.12.1's saturation was OOM-killed in bb_ro's 16G scope
CPU_MAX=${CPU_MAX:-280}
TMP_MIN_GB=${TMP_MIN_GB:-100}
SCRATCH_MAX_GB=${SCRATCH_MAX_GB:-}  # card A-42 (DEC-103): unset, set at launch from free space (scratch_limit)
START_MIN_GB=${START_MIN_GB:-250}
ALLOW_EXAMPLES_FAIL=${ALLOW_EXAMPLES_FAIL:-0}
UNIT_PREFIX=${UNIT_PREFIX:-c46-train}
REFDB=${REFDB:-$TREE/refdb.yaml}
SIDE_ARG=""

MODE=""
DRY_RUN=0
DATE_ARG=""
EXPLICIT_REL=""
SAME_STAGES=0
NO_LIVE_CPU=0

while [ $# -gt 0 ]; do
  case "$1" in
    --dry-run|dry-run) DRY_RUN=1; MODE=dry-run; shift ;;
    run|rehearse) MODE=$1; shift ;;
    --root) ROOT=$2; shift 2 ;;
    --work) WORK=$2; shift 2 ;;
    --profile) REALPROF=$2; shift 2 ;;
    --date) DATE_ARG=$2; shift 2 ;;
    --release) EXPLICIT_REL=$2; shift 2 ;;
    --parts) PARTS=$2; shift 2 ;;
    --cluster-method) CLUSTER_METHOD=$2; shift 2 ;;
    --nr50-prefilter-split) NR50_PREFILTER_SPLIT=1; shift ;;
    --same-stages) SAME_STAGES=1; shift ;;
    --side) SIDE_ARG=$2; shift 2 ;;
    --no-live-cpu) NO_LIVE_CPU=1; shift ;;
    -h|--help)
      sed -n '2,25p' "$0"
      exit 0
      ;;
    *) echo "release_train.sh: unknown argument '$1'" >&2; exit 2 ;;
  esac
done
[ -n "$MODE" ] || MODE=dry-run
# card B-102: the scopes' memory caps are systemd sizes, refused before any step otherwise
for _mv in "SAT_MEM=$SAT_MEM" "BB_RO_MEM=${BB_RO_MEM:-16G}"; do
  if ! [[ "${_mv#*=}" =~ ^([0-9]+[KMGT]?|infinity)$ ]]; then
    echo "release_train.sh: ${_mv%%=*}='${_mv#*=}' is not a systemd size (digits and an optional K, M, G or T, or infinity)" >&2
    exit 2
  fi
done

LOGS=$WORK/logs
LOG=$WORK/driver.log
PROF_COPY=$WORK/profile.yaml
# card C-106: the train's temporary directory; given, it is bound by name into this train's units (TMP_BIND)
TMP_BIND=()
if [ -n "${TRAIN_TMP:-}" ]; then
  if ! [[ "$TRAIN_TMP" =~ ^/[A-Za-z0-9._/-]*[A-Za-z0-9._-]$ ]]; then
    echo "release_train.sh: TRAIN_TMP='$TRAIN_TMP' is not an absolute path of letters, digits and . _ - / only" >&2
    exit 2
  fi
  if ! [ -d "$(dirname -- "$TRAIN_TMP")" ] || ! [ -w "$(dirname -- "$TRAIN_TMP")" ]; then
    echo "release_train.sh: TRAIN_TMP=$TRAIN_TMP: $(dirname -- "$TRAIN_TMP") is not a directory that can be written (is the volume mounted?)" >&2
    exit 2
  fi
  TMP_BIND=(--bind "$TRAIN_TMP")
  TMP_FS=$TRAIN_TMP
else
  export -n TRAIN_TMP  # an empty one given is no setting, for the trains of a rehearsal either
  TRAIN_TMP=$WORK/tmp
  TMP_FS=/tmp
fi
SCRATCH=$TRAIN_TMP/scratch

log() {
  mkdir -p "$WORK"
  echo "$(date '+%F %T %Z') $*" >> "$LOG"
}

fail() {
  log "FAILED: $*"
  echo "release_train: FAILED: $*" >&2
  exit 1
}

bb_ro() {
  # Short read-only command in the runtime image (capped scope, idle I/O by default, nice 19, OMP_NUM_THREADS=2).
  # card B-102: the scope's MemoryMax is BB_RO_MEM, 16G unless a caller sets it (the saturation step: SAT_MEM)
  local what=$1 img=${IMG:-$IMAGE} quota=${BB_RO_QUOTA:-200%} omp=${BB_RO_OMP:-2} mem=${BB_RO_MEM:-16G} ro_binds=() io=()
  shift
  if command -v ionice > /dev/null 2>&1; then
    if [ "${BIOBOX_IO_CLASS:-idle}" = "best-effort" ]; then
      io=(ionice -c 2 -n 0)
    else
      io=(ionice -c 3)
    fi
  fi
  case "$what" in
    cli) set -- python -m biobox.cli "$@" ;;
    py) set -- python "$@" ;;
  esac
  [ -d "$ROOT" ] && ro_binds+=(--bind "$ROOT:$ROOT:ro")
  [ -d "$REAL_ROOT" ] && [ "$ROOT" != "$REAL_ROOT" ] && ro_binds+=(--bind "$REAL_ROOT:$REAL_ROOT:ro")
  [ -d "$PFAMDIR" ] && ro_binds+=(--bind "$PFAMDIR:$PFAMDIR:ro")
  [ -d "$BACKUP_DIR" ] && [ "$BACKUP_DIR" != "$ROOT" ] && ro_binds+=(--bind "$BACKUP_DIR:$BACKUP_DIR:ro")
  local cold_dir=""
  if [ -f "$REALPROF" ]; then
    cold_dir=$(sed -n 's/^cold_stages:[[:space:]]*\([^#[:space:]]*\).*/\1/p' "$REALPROF")
  fi
  case "$cold_dir" in ""|null|None|"~") cold_dir="" ;; esac
  [ -n "$cold_dir" ] && [ -d "$cold_dir" ] && [ "$cold_dir" != "$ROOT" ] && ro_binds+=(--bind "$cold_dir:$cold_dir:ro")
  [ "${#TMP_BIND[@]}" -gt 0 ] && [ -d "$TRAIN_TMP" ] && ro_binds+=("${TMP_BIND[@]}")  # card C-106
  # card B-90: the DuckDB cap's override reaches the image when set (pod_run.sh passes it to build-stage the same way)
  [ -n "${BIOBOX_DUCK_MEMORY_LIMIT:-}" ] && ro_binds+=(--env "BIOBOX_DUCK_MEMORY_LIMIT=$BIOBOX_DUCK_MEMORY_LIMIT")
  systemd-run --user --scope --quiet -p "MemoryMax=$mem" -p MemorySwapMax=0 -p "CPUQuota=$quota" "${io[@]}" nice -n 19 \
    singularity exec --cleanenv --env PYTHONPATH="$PYPATH" --env "OMP_NUM_THREADS=$omp" --env PYTHONUNBUFFERED=1 \
    --bind /tmp/if2453 "${ro_binds[@]}" --bind /sys/fs/cgroup:/sys/fs/cgroup:ro "$img" "$@"
}

profile_copy_text() {  # $REALPROF with this train's tmp, and the backfill root under it (card B-86c): a train never
  # reads or writes the profile's backfill root through its copy (admission, card B-86d, names it from $REALPROF)
  sed -e "s#^tmp:.*#tmp: ${TRAIN_TMP:-$WORK/tmp}#" -e "s#^backfill_root:.*#backfill_root: ${TRAIN_TMP:-$WORK/tmp}/backfill/root#" "$REALPROF"
}

profile_copy_same() {  # whether $PROF_COPY is the copy made now, or one made before card B-86c (tmp: only)
  profile_copy_text | cmp -s - "$PROF_COPY" && return 0
  sed "s#^tmp:.*#tmp: ${TRAIN_TMP:-$WORK/tmp}#" "$REALPROF" | cmp -s - "$PROF_COPY"
}

make_profile() {
  mkdir -p "${TRAIN_TMP:-$WORK/tmp}" "$LOGS"
  profile_copy_text > "$PROF_COPY"
}

real_profile_tmp() {  # card A-20: parse `tmp:` from $REALPROF (stripped), or empty if absent
  python3 -I - "$REALPROF" <<'PY' 2> /dev/null
import sys
from pathlib import Path
try:
    for line in Path(sys.argv[1]).read_text().splitlines():
        s = line.split("#", 1)[0].strip()
        if s.startswith("tmp:"):
            v = s.split(":", 1)[1].strip().strip("'\"")
            if v:
                print(v)
            break
except OSError:
    pass
PY
}

real_backfill_root() {  # card B-86d: the backfill root admission reads: --side, else $REALPROF's backfill_root, else
  # <$REALPROF's tmp>/backfill/root (biobox.backfill.side_root); never $PROF_COPY's, which card B-86c points under
  # $WORK/tmp. Empty when none can be named
  if [ -n "$SIDE_ARG" ]; then
    echo "$SIDE_ARG"
    return 0
  fi
  python3 -I - "$REALPROF" <<'PY' 2> /dev/null
import sys
from pathlib import Path
kv = {}
try:
    for line in Path(sys.argv[1]).read_text().splitlines():
        s = line.split("#", 1)[0].strip()
        if ":" in s and not line[:1].isspace():
            k, v = s.split(":", 1)
            kv.setdefault(k.strip(), v.strip().strip("'\""))
except OSError:
    pass
none = ("", "null", "None", "~")
side = kv.get("backfill_root", "")
if side in none:
    tmp = kv.get("tmp", "")
    side = "" if tmp in none else tmp.rstrip("/") + "/backfill/root"
if side:
    print(side)
PY
}

ADMIT_HEAD=$'release\tstage\tlibrary\tfiles\tbytes\tbackfill_cpu_min'

admit_backfill() {  # REL STAGES: card B-86d (DEC-109; design §3.3): the complete stage-libraries of the backfill root
  # for STAGES into the root, one run-step each (`bio-box backfill admit`, in a unit of its own, waited for here), and
  # $WORK/admitted.tsv (the rows of REL an earlier first launch of it wrote are kept). A first launch's step only.
  local rel=$1 stages=$2 side unit rc
  side=$(real_backfill_root)
  if [ -z "$side" ] || [ ! -d "$side" ]; then
    if [ -f "$WORK/admitted.tsv" ]; then
      awk -F '\t' -v r="$rel" 'NR == 1 || $1 == r' "$WORK/admitted.tsv" > "$WORK/admitted.tsv.tmp" \
        || fail "admission: could not rewrite $WORK/admitted.tsv"
      mv -f "$WORK/admitted.tsv.tmp" "$WORK/admitted.tsv" || fail "admission: mv $WORK/admitted.tsv.tmp"
    else
      printf '%s\n' "$ADMIT_HEAD" > "$WORK/admitted.tsv" || fail "admission: could not write $WORK/admitted.tsv"
    fi
    log "admission: no backfill root (${side:-none named}); nothing admitted"
    return 0
  fi
  [ -f "$REFDB" ] || fail "admission: REFDB=$REFDB is not a file (the refdb.yaml each backfilled plan's HMM is checked against)"
  unit="${UNIT_PREFIX}-admit-$RS_UNIT"
  [ -e "$LOGS/$unit.log" ] && fail "$LOGS/$unit.log exists: another unit's exit line could be read as $unit's"
  log "admission: launch $unit: backfill admit --root $ROOT --side $side --stages $stages --refdb $REFDB (card B-86d)"
  RUNNING_UNIT=$unit
  RUNNING_LOGS=$LOGS
  bash "$TREE/scripts/pod_run.sh" --profile "$PROF_COPY" --image "$IMAGE" --digest "$DIGEST" --mem 16G --threads 2 \
    --bind /tmp/if2453 "${TMP_BIND[@]}" --bind "$side:$side:ro" --env "PYTHONPATH=$PYPATH" --log "$LOGS/$unit.log" "$unit" \
    backfill admit --profile "$PROF_COPY" --root "$ROOT" --side "$side" --stages "$stages" --refdb "$REFDB" \
    --tsv "$WORK/admitted.tsv" --release "$rel" >> "$LOG" 2>&1 \
    || { RUNNING_UNIT=""; fail "admission: pod_run.sh refused $unit"; }
  sleep 2
  NOANSWER_SINCE=""
  while :; do  # the watch's rule (A-14): its own exit line or a real inactive answer ends the wait
    unit_ended "$unit" "$LOGS"
    rc=$?
    [ "$rc" = 0 ] && break
    watch_answer "$rc" "$unit"
    sleep 5
  done
  RUNNING_UNIT=""
  rc=$(exit_of "$unit")
  [ "$rc" = 0 ] || fail "admission: $unit exited '$rc' (see $LOGS/$unit.log; 1: a backfilled stage-library was refused, it says why; what was admitted stays in the root and in $WORK/admitted.tsv)"
  log "admission: $(( $(wc -l < "$WORK/admitted.tsv") - 1 )) stage-libraries of $rel admitted from $side ($WORK/admitted.tsv)"
}

profile_budget() {  # PROFILE DEFAULT_MEM [LIVE_ALLOWANCE]: print "<threads>\t<mem>" (cards A-25, A-42; DEC-75, DEC-103)
  python3 -I - "$1" "$2" "${3:-}" "${BIOBOX_TRAIN_NOW:-}" <<'PY'
import re, sys
from datetime import datetime
from pathlib import Path

prof_path, default_mem, live_raw, now_iso = sys.argv[1:5]
kv = {}
try:
    for line in Path(prof_path).read_text().splitlines():
        s = line.split("#", 1)[0].strip()
        if ":" in s:
            k, v = s.split(":", 1)
            kv[k.strip()] = v.strip().strip("'\"")
except OSError:
    pass


def _int(name, default):
    try:
        return int(kv[name])
    except (KeyError, ValueError):
        return default


max_day = _int("max_threads_day", 40)
max_night = _int("max_threads_night", max_day)
day_start = _int("day_start_hour", 8)
day_end = _int("day_end_hour", 20)
mem_scope = kv.get("mem_scope", "")

now = datetime.fromisoformat(now_iso) if now_iso else datetime.now().astimezone()
is_day = now.weekday() < 5 and day_start <= now.hour < day_end
window_cap = max_day if is_day else max_night

# card A-42 (DEC-103, amending DEC-75 (1)): the live allowance (the hour's cap less ours elsewhere), else the hour's cap
allowance = int(live_raw) if (live_raw and re.fullmatch(r"[0-9]+", live_raw)) else window_cap
threads = max(1, min(window_cap, allowance))

size_re = re.compile(r"^([0-9]+)([KMGTPE]?)$", re.IGNORECASE)


def _bytes(spec):
    m = size_re.fullmatch(spec.strip()) if spec else None
    if not m:
        return None
    u = m.group(2).upper()
    return int(m.group(1)) * (1024 ** (" KMGTPE".index(u) if u else 0))


scope_b, def_b = _bytes(mem_scope), _bytes(default_mem)
mem = mem_scope if (scope_b is not None and def_b is not None and scope_b < def_b) else default_mem
print(f"{threads}\t{mem}")
PY
}

live_allowance() {  # card A-25: C-28 thread allowance from biobox.runstep when live CPU checks are enabled
  [ "$NO_LIVE_CPU" = 1 ] && return 0
  local out
  out=$(bb_ro py -m biobox.runstep --profile "$PROF_COPY" 2>> "$LOG" | tail -n 1 | tr -d '[:space:]')
  [[ "$out" =~ ^[0-9]+$ ]] && echo "$out"
}

find_verified_pack() {  # PACKS_DIR REL: print 32-hex pack_id if a verified pack dir exists on disk, else empty
  python3 -I - "$1" "$2" <<'PY' 2> /dev/null
import json, re, sys
from pathlib import Path
base = Path(sys.argv[1]) / f"release={sys.argv[2]}"
if not base.is_dir():
    sys.exit(0)
hex32 = re.compile(r"^[0-9a-f]{32}$")
for d in sorted(base.iterdir()):
    if d.is_dir() and hex32.fullmatch(d.name) and (d / "pack_verified.json").is_file():
        pid = d.name
        mf = d / "pack_manifest.json"
        if mf.is_file():
            try:
                pid = json.loads(mf.read_text()).get("pack_id") or pid
            except (OSError, ValueError, AttributeError):
                pass
        print(pid)
        break
PY
}

stage_confs_present() {  # card A-12: a tree without stages/*.conf would leave the stage driver's units out of the lock
  compgen -G "$BIN/stages/*.conf" > /dev/null
}

build_units() {
  # the older names, and the build units <stage>-<n> of every stage of card A-12's stage driver (stages/<STAGE>.conf)
  local pats=('r50-*' 'c24-h1-*' 'c25-*' 'c26-pl1-*' 'c33-*' 'c34-*' 'c35-rel-*' 'c35-pack*' 'b47-*' 'c47-c5-*'
              'c48c-*' "${UNIT_PREFIX}-rel-*") f s
  for f in "$BIN"/stages/*.conf; do
    [ -e "$f" ] || continue
    s=$(basename "$f" .conf)
    [[ "$s" =~ ^[A-Z][A-Za-z0-9]{0,15}$ ]] && pats+=("${s,,}-[0-9]*")
  done
  systemctl --user list-units --type=service --state=active,activating,deactivating --no-legend --plain "${pats[@]}" \
    | awk '{print $1}' | paste -sd' ' -
}

free_gb() { df -B1G --output=avail /tmp | tail -n 1 | tr -d ' '; }
exit_of() { sed -n "s/^pod_run: $1 exited \([0-9]*\)$/\1/p" "$LOGS/$1.log" | tail -n 1; }
hash_of() { sed -n 's/.*manifest hash \([0-9a-f]*\).*/\1/p' "$1" | tail -n 1; }

listing() {
  find "$1" ! -type d ! -name STOP -printf '%P\t%s\t%T@\n' | LC_ALL=C sort > "$2"
}

hour_cap() {  # PROFILE: the profile's thread cap for this hour (card A-41; the window of profile_budget, card A-25)
  python3 -I - "$1" "${BIOBOX_TRAIN_NOW:-}" <<'PY'
import sys
from datetime import datetime
from pathlib import Path

kv = {}
try:
    for line in Path(sys.argv[1]).read_text().splitlines():
        s = line.split("#", 1)[0].strip()
        if ":" in s:
            k, v = s.split(":", 1)
            kv[k.strip()] = v.strip().strip("'\"")
except OSError:
    pass


def _int(name, default):
    try:
        return int(kv[name])
    except (KeyError, ValueError):
        return default


max_day = _int("max_threads_day", 40)
max_night = _int("max_threads_night", max_day)
now = datetime.fromisoformat(sys.argv[2]) if sys.argv[2] else datetime.now().astimezone()
is_day = now.weekday() < 5 and _int("day_start_hour", 8) <= now.hour < _int("day_end_hour", 20)
print(max_day if is_day else max_night)
PY
}

profile_caps() {  # PROFILE: "<smaller cap> <larger cap>" of the profile's day and night caps (card A-42), whatever the hour
  python3 -I - "$1" <<'PY'
import sys
from pathlib import Path

kv = {}
try:
    for line in Path(sys.argv[1]).read_text().splitlines():
        s = line.split("#", 1)[0].strip()
        if ":" in s:
            k, v = s.split(":", 1)
            kv[k.strip()] = v.strip().strip("'\"")
except OSError:
    pass


def _int(name, default):
    try:
        return int(kv[name])
    except (KeyError, ValueError):
        return default


max_day = _int("max_threads_day", 40)
max_night = _int("max_threads_night", max_day)
print(min(max_day, max_night), max(max_day, max_night))
PY
}

arg_of() {  # CMD FLAG: the number after FLAG in the command line CMD, or nothing
  local re=" $2 ([0-9]+) "
  [[ " $1 " =~ $re ]] && echo "${BASH_REMATCH[1]}"
  return 0
}

T_EFF="" J_EFF="" CPUS_EFF=""
thread_counts() {  # [FIRST_CMD]: build-stage's --threads, --scan-jobs, --scan-cpus into T_EFF, J_EFF, CPUS_EFF (card
  # A-42, DEC-103). Explicit T, J, CPUS win; on a resume an unset one is the first launch's (A-15: the command must be
  # the same); else T = CPUS = min(18, the profile's smaller cap), from the profile only (never the hour), and J stays
  # unset: build-stage then takes it from the allowance, and runs cluster parts as many at once as it admits
  local first=${1:-} lo hi d
  read -r lo hi < <(profile_caps "$REALPROF")
  d=18
  [[ "$lo" =~ ^[0-9]+$ ]] && [ "$lo" -lt "$d" ] && d=$lo
  [ "$d" -ge 1 ] || d=1
  T_EFF=$T J_EFF=$J CPUS_EFF=$CPUS
  if [ -n "$first" ]; then
    [ -n "$T_EFF" ] || T_EFF=$(arg_of "$first" --threads)
    [ -n "$J_EFF" ] || J_EFF=$(arg_of "$first" --scan-jobs)
    [ -n "$CPUS_EFF" ] || CPUS_EFF=$(arg_of "$first" --scan-cpus)
  fi
  [ -n "$T_EFF" ] || T_EFF=$d
  [ -n "$CPUS_EFF" ] || CPUS_EFF=$d
  return 0
}

scratch_limit() {  # SCRATCH_DIR TMP_MIN_GB FS: "<limit>\t<free GB>\t<scratch GB>": free FS (/tmp; a given
  # TRAIN_TMP, card C-106) plus the bytes under
  # SCRATCH_DIR (as r50_watch.py counts them, 1e9 bytes a GB), less TMP_MIN_GB, at least 0 (card A-42, DEC-103)
  python3 -I - "$1" "$2" "$3" <<'PY'
import math
import os
import shutil
import sys

scratch, tmp_min = sys.argv[1], float(sys.argv[2])
free = shutil.disk_usage(sys.argv[3]).free
used = 0
for top, _, files in os.walk(scratch):
    for f in files:
        try:
            used += os.lstat(os.path.join(top, f)).st_size
        except OSError:
            pass
limit = max(0, math.floor((free + used) / 1e9 - tmp_min))
print(f"{limit}\t{free / 1e9:.1f}\t{used / 1e9:.1f}")
PY
}

VERIFY_ALLOW=""  # the thread allowance the verifies share (card A-41): set in do_run when VERIFY_JOBS is not given
VERIFY_PIDS=""   # the verifies running, for on_exit

verify_jobs() {  # N: how many of N release verifies run at once: VERIFY_JOBS, else min(N, allowance // 2), at least 1
  local n=$1 j
  if [ -n "$VERIFY_JOBS" ]; then
    j=$VERIFY_JOBS
  else
    j=$(( ${VERIFY_ALLOW:-2} / 2 ))
    [ "$j" -gt "$n" ] && j=$n
  fi
  [ "$j" -ge 1 ] || j=1
  echo "$j"
}

verify_rels() {  # ROOT OUTDIR REL...: `release verify` of each release into OUTDIR/verify-<REL>.log, at most
  # verify_jobs at once (card A-41; each in a 200% scope, so allowance // 2); then one line per release in the order
  # given, the line a serial verify wrote; non-zero when any release did not verify
  local root=$1 outdir=$2 nj r rc p alive bad=0
  shift 2
  nj=$(verify_jobs $#)
  for r in "$@"; do
    while :; do  # a free slot: fewer than nj of these verifies alive. `wait -n` also returns when another child of
      # the train ends (a process substitution), so the slots are counted from the verifies' own pids
      alive=0
      for p in $VERIFY_PIDS; do
        kill -0 "$p" 2> /dev/null && alive=$((alive + 1))
      done
      [ "$alive" -lt "$nj" ] && break
      wait -n 2> /dev/null
      [ $? = 127 ] && break  # no child left to wait for
    done
    (
      ROOT=$root bb_ro cli release verify --root "$root" --release "$r" > "$outdir/verify-$r.log" 2>&1
      echo $? > "$outdir/.verify-$r.rc"
    ) &
    VERIFY_PIDS="$VERIFY_PIDS $!"
  done
  for p in $VERIFY_PIDS; do  # the exit statuses are in the .rc files: one reaped by `wait -n` is not a child any more
    wait "$p" 2> /dev/null
  done
  VERIFY_PIDS=""
  for r in "$@"; do
    rc=$(cat "$outdir/.verify-$r.rc" 2> /dev/null)
    rm -f "$outdir/.verify-$r.rc"
    [ -n "$rc" ] || rc=1
    log "verify $r ($root): exit $rc: $(grep -E '^release ' "$outdir/verify-$r.log" | tail -n 1)"
    [ "$rc" = 0 ] || bad=1
  done
  return $bad
}

record_names_pack() {  # PACK_DIR PACK_ID: 0 when PACK_DIR/pack_verified.json (the build's record, card W-19) names
  # PACK_ID in its pack_id (card A-41: pack build's finalize verified that pack; it is not verified again)
  [ -n "$2" ] && [ -f "$1/pack_verified.json" ] || return 1
  python3 -I -c '
import json, sys
try:
    sys.exit(0 if json.load(open(sys.argv[1])).get("pack_id") == sys.argv[2] else 1)
except (OSError, ValueError, AttributeError):
    sys.exit(1)
' "$1/pack_verified.json" "$2"
}

pack_plan_check() {  # REL STAGES PARTS: the pack's part plan before any verify (card A-41), by the estimator of
  # biobox.search.pack that `pack build --parts` refuses with (_cut, Counts, _planned_processes, parts_refusal), over
  # the release's manifest when it is published, else over the plan's stages. Fails the train when a planned process is
  # over budget (exit 3) or the check itself fails.
  local rel=$1 stages=$2 parts=$3 libs=0 models="" rc
  [ -f "$PFAM" ] && libs=1 && models=$PFAMLIB
  bb_ro py - pack-plan --root "$ROOT" --release "$rel" --stages "$stages" --parts "$parts" --profile "$PROF_COPY" \
    --libraries "$libs" --models "$models" > "$WORK/pack/plan.out" 2> "$WORK/pack/plan.err" <<'PY'
import argparse
import sys
from pathlib import Path

from biobox import catalog, profile
from biobox.search import pack

ap = argparse.ArgumentParser(prog="pack-plan")
ap.add_argument("--root", required=True)
ap.add_argument("--release", required=True)
ap.add_argument("--stages", required=True)
ap.add_argument("--parts", type=int, required=True)
ap.add_argument("--profile", required=True)
ap.add_argument("--libraries", type=int, default=0)
ap.add_argument("--models", default="")  # the pack's --model names (card R-30): each library at its own rate
a = ap.parse_args(sys.argv[2:])
if a.parts < 1:
    sys.exit(f"--parts {a.parts}: must be at least 1")
root = Path(a.root).resolve()
if catalog.manifest_path(root, a.release).exists():
    rf, src = catalog.ReleaseFiles.of(root, a.release), "its manifest"
else:
    stages = [s for s in a.stages.split(",") if s]
    rf, src = catalog.ReleaseFiles(root, a.release, stages, rounds=[]), f"stages {','.join(stages)}"
gcv = pack.GENE_CALL_VERSION
cut = pack._cut(rf, pack.tape_version([gcv]), a.parts)
c = pack.Counts(pack._n_rows(pack._protein_files(rf, gcv)), sum(p["bases"] for p in cut),
                sum(p["contigs"] for p in cut), a.libraries, models=tuple(sorted(m for m in a.models.split(",") if m)))
budget = profile.load(a.profile).cpu_min_per_process
procs = pack._planned_processes(c, cut, budget, a.parts)
why = pack.parts_refusal(procs, budget, a.parts)
if why is not None:
    print(why)
    sys.exit(3)
worst = max(p["estimate_cpu_min"] for p in procs)
print(f"release {a.release} ({src}) in {a.parts} parts: {len(procs)} planned processes, the largest "
      f"{worst:,.1f} CPU-minutes; budget {pack._margin() * budget:g} CPU-minutes per process")
PY
  rc=$?
  case "$rc" in
    0) log "pack plan: $(cat "$WORK/pack/plan.out")" ;;
    3) fail "pack plan refused before any verify (PACK_PARTS=$parts): $(cat "$WORK/pack/plan.out")" ;;
    *) fail "the pack plan check failed (exit $rc; see $WORK/pack/plan.err)" ;;
  esac
}

plan_args() {
  PLAN_ARGS=(--root "$ROOT" --profile "$REALPROF" --cluster-method "$CLUSTER_METHOD")
  [ -n "$DATE_ARG" ] && PLAN_ARGS+=(--date "$DATE_ARG")
  [ -n "$EXPLICIT_REL" ] && PLAN_ARGS+=(--release "$EXPLICIT_REL")
  [ -n "$PARTS" ] && PLAN_ARGS+=(--parts "$PARTS")
  [ "$SAME_STAGES" = 1 ] && PLAN_ARGS+=(--same-stages)
  [ "$NO_LIVE_CPU" = 1 ] && PLAN_ARGS+=(--no-live-cpu)
}

# Card A-15: a rerun of `run` resumes the release that this $WORK launched and left unfinished. `train_plan.py` plans a
# release with no `release_def` and no manifest again under the same name and stages, and `build-stage` skips the
# steps already published; what a resume must not do is take the root's listing, the earlier releases' hashes and the
# estimate again on a root that holds half the release, or launch a unit under a name whose log already ends with an
# exit line (pod_run.sh appends to the log: card A-14's watch would read the old unit's exit line as the new one's).
RS_ACTION="" RS_REL="" RS_RECORDS="" RS_UNIT="" RS_HOW="" RS_REASON="" RS_PROBLEMS="" RS_VERIFY_N=0 RS_CMD=""
BS_ARGS=()

resume_state() {  # NEWPLAN_JSON [PREV_DONE]: first launch, resume or refusal, from this $WORK, the root and the new plan (RS_*).
  # Reads only. The unit number is one more than any `<prefix>-rel-<n>` recorded under $WORK/run/ or $WORK/logs/.
  local out k v prev_done=${2:-}
  out=$(python3 -I - "$WORK" "$ROOT" "$UNIT_PREFIX" "$1" "$prev_done" <<'PY'
import json
import re
import sys
from pathlib import Path

work, root, prefix = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
new = json.loads(sys.argv[4])
prev_done = sys.argv[5]


def say(**kv):
    for k, v in kv.items():
        print(f"{k}\t{' '.join(str(v).split())}")


def run_dir(rel):
    return root / "runs" / f"stage={rel}"


def records(rel):  # run records published
    d = run_dir(rel)
    return [p for p in d.glob("*.json") if not p.name.endswith(".publishing.json")] if d.is_dir() else []


def started(rel):  # a run record or a run-step intent: the root holds something of the release
    d = run_dir(rel)
    return d.is_dir() and any(d.glob("*.json"))


def finished(rel):
    return (root / "manifests" / f"release={rel}.json").exists()


def defined(rel):
    return (root / "release_def" / f"release={rel}").is_dir()


def plan_of(p):
    return f"release {p['release']} (stages {','.join(p['stages']) or 'none'})"


def earlier(p):
    return p.get("earlier_manifest_releases") or []


name = re.compile(re.escape(prefix) + r"-rel-([1-9][0-9]*)")
seen = [0]
for d, suffix in ((work / "run", ""), (work / "logs", ".log")):
    for p in (d.iterdir() if d.is_dir() else ()):
        if suffix and not p.name.endswith(suffix):
            continue
        m = name.fullmatch(p.name[:len(p.name) - len(suffix)])
        if m:
            seen.append(int(m[1]))
unit = max(seen) + 1

try:
    old = json.loads((work / "plan.json").read_text())
    old = old if isinstance(old.get("release"), str) and isinstance(old.get("stages"), list) else None
except (OSError, ValueError, AttributeError):
    old = None

if old is not None and started(old["release"]) and not finished(old["release"]):
    rel, k = old["release"], len(records(old["release"]))
    if new["release"] == rel and new["stages"] == old["stages"] and earlier(new) == earlier(old):
        how = "the same plan"
    elif (defined(rel) and new.get("latest_release") == rel and new["stages"] == old["stages"]
          and not new.get("new_stages") and earlier(new) == earlier(old)):
        how = "the same stages; its release_def was written since the first launch"
    else:
        say(action="refuse", unit=unit, reason=(
            f"this $WORK ({work}) launched {plan_of(old)}, and the root holds {k} run records of it and no manifest: "
            f"it is unfinished; the plan now names {plan_of(new)}. Resume {rel} from a tree and root that plan it "
            f"again, or set it aside by the PI's decision"))
        sys.exit(0)
    say(action="resume", release=rel, records=k, unit=unit, how=how)
elif old is not None and finished(old["release"]) and prev_done != old["release"]:
    rel, k = old["release"], len(records(old["release"]))
    if (new.get("latest_release") == rel and new["stages"] == old["stages"]
            and not new.get("new_stages") and earlier(new) == earlier(old) + [rel]):
        say(action="resume", release=rel, records=k, unit=unit,
            how="manifest published; finishing post-build steps")
    else:
        say(action="refuse", unit=unit, reason=(
            f"this $WORK ({work}) launched {plan_of(old)} and its manifest is published, but $WORK/DONE does not "
            f"record {rel} ({prev_done or 'absent'}); the plan now names {plan_of(new)}. "
            f"finish {rel} before cutting over new stages in this $WORK"))
    sys.exit(0)
else:
    foreign = sorted(d.name.removeprefix("stage=") for d in (root / "runs").glob("stage=*")
                     if d.is_dir() and not (d / "inputs.json").exists() and any(d.glob("*.json"))
                     and not finished(d.name.removeprefix("stage=")) and not defined(d.name.removeprefix("stage=")))
    if foreign:
        say(action="refuse", unit=unit, reason=(
            f"the root holds run records of {', '.join(foreign)} (no release_def, no manifest: unfinished), which this "
            f"$WORK ({work}) did not launch (its plan.json names {old['release'] if old else 'no release'}); the plan "
            f"names {plan_of(new)}. Resume it with the $WORK that launched it"))
        sys.exit(0)
    say(action="first", release=new["release"], records=len(records(new["release"])), unit=unit)
PY
) || return 1
  RS_ACTION="" RS_REL="" RS_RECORDS="" RS_UNIT="" RS_HOW="" RS_REASON=""
  while IFS=$'\t' read -r k v; do
    case "$k" in
      action) RS_ACTION=$v ;; release) RS_REL=$v ;; records) RS_RECORDS=$v ;; unit) RS_UNIT=$v ;;
      how) RS_HOW=$v ;; reason) RS_REASON=$v ;;
    esac
  done <<< "$out"
  [ -n "$RS_ACTION" ] && [ -n "$RS_UNIT" ]
}

make_bs_args() {  # PLAN_JSON [FIRST_CMD]: build-stage's arguments for the plan's release into BS_ARGS (the first launch's, on a resume)
  local line first_cmd=${2:-} plan_cm=""
  BS_ARGS=()
  while IFS= read -r line; do
    BS_ARGS+=("$line")
  done < <(python3 -I - "$1" <<'PY'
import json, sys
d = json.load(open(sys.argv[1]))
ls = d["last_stage"]
args = [
    "--stage", ls["stage"],
    "--release", d["release"],
    "--stages", ",".join(d["stages"]),
    "--depth", ls["depth"],
    "--genomes", ls["genomes"],
    "--objects", ls["objects"],
]
if ls["depth"] == "annotated":
    for lib in ls.get("library_specs", []):
        args += ["--library", lib["name"], lib["version"], lib["hmm"], lib.get("cutoff") or "gathering"]
    if ls.get("ncrna_cm"):
        args += ["--ncrna-cm", ls["ncrna_cm"], "--ncrna-set", ls.get("ncrna_set") or "prok-2"]
if ls.get("crispr"):
    args.append("--crispr")
for a in args:
    print(a)
PY
)
  thread_counts "$first_cmd"  # card A-42: from the profile, or a resume's first launch; explicit values win
  BS_ARGS+=(--threads "$T_EFF")
  [ -n "$J_EFF" ] && BS_ARGS+=(--scan-jobs "$J_EFF")
  BS_ARGS+=(--scan-cpus "$CPUS_EFF")
  [ -n "$PARTS" ] && BS_ARGS+=(--cluster-parts "$PARTS")
  plan_cm=$(python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1])).get("cluster_method") or "")' "$1" 2> /dev/null)
  if [ -n "$plan_cm" ]; then
    BS_ARGS+=(--cluster-method "$plan_cm")
  elif [ -z "$first_cmd" ] || [[ "$first_cmd" == *" --cluster-method "* ]]; then
    BS_ARGS+=(--cluster-method "$CLUSTER_METHOD")
  fi
  # card B-97 (DEC-116): the plan's fixed NR50 step-0 split, when asked or when the first launch passed it (a resume
  # whose first launch did not, asked now, differs from it and is refused by resume_checks)
  if [ "$NR50_PREFILTER_SPLIT" = 1 ] || [[ "$first_cmd " == *" --nr50-prefilter-split "* ]]; then
    BS_ARGS+=(--nr50-prefilter-split)
  fi
  return 0
}

first_launch_cmd() {  # REL: the build-stage command of the last launch of REL that $WORK/driver.log records
  [ -f "$LOG" ] || return 0
  grep -F -- " --release $1 " "$LOG" | sed -n "s/^.* launch ${UNIT_PREFIX}-rel-[0-9]*: \(build-stage .*\)$/\1/p" \
    | tail -n 1
}

resume_checks() {  # REL: what a resume keeps from the first launch, and that it launches the same command; the
  # problems into RS_PROBLEMS (empty when it may go on). Reads only; BS_ARGS made from $WORK/plan.json first.
  local rel=$1 r n=0 first now
  RS_PROBLEMS=""
  [ -s "$WORK/before/listing.tsv" ] || RS_PROBLEMS+="; the first launch's $WORK/before/listing.tsv is missing or empty"
  [ -s "$WORK/estimate/before.json" ] || RS_PROBLEMS+="; the first launch's $WORK/estimate/before.json is missing or empty"
  for r in $(python3 -I -c 'import json,sys; print(" ".join(json.load(open(sys.argv[1])).get("earlier_manifest_releases") or []))' "$WORK/plan.json"); do
    n=$((n + 1))
    [ -n "$(hash_of "$WORK/before/verify-$r.log" 2> /dev/null)" ] \
      || RS_PROBLEMS+="; the first launch's $WORK/before/verify-$r.log is missing or holds no manifest hash"
  done
  if [ ! -s "$PROF_COPY" ]; then
    RS_PROBLEMS+="; the first launch's profile copy $PROF_COPY is missing"
  elif ! profile_copy_same; then
    RS_PROBLEMS+="; the profile copy made from $REALPROF would differ from the first launch's $PROF_COPY (its cut and scratch must not change)"
  fi
  first=$(first_launch_cmd "$rel")
  now="build-stage --profile $PROF_COPY --root $ROOT ${BS_ARGS[*]}"
  if [ -z "$first" ]; then
    RS_PROBLEMS+="; $LOG records no launch of $rel to compare the command with"
  elif [ "$first" != "$now" ]; then
    RS_PROBLEMS+="; the command would differ from the first launch's: now '$now', first '$first'"
  fi
  RS_PROBLEMS=${RS_PROBLEMS#; }
  RS_VERIFY_N=$n
  RS_CMD=$now
  [ -z "$RS_PROBLEMS" ]
}

action_line() {  # LINE: the plan's text (stdin) with its `Action:` line replaced by LINE
  local l
  while IFS= read -r l; do
    case "$l" in "Action: "*) printf '%s\n' "$1" ;; *) printf '%s\n' "$l" ;; esac
  done
}

do_dry_run() {
  plan_args
  local newplan txt rc prev_done=""
  [ -f "$WORK/DONE" ] && prev_done=$(awk 'NR==1{print $1}' "$WORK/DONE" 2> /dev/null)
  newplan=$(bb_ro py "$BIN/train_plan.py" "${PLAN_ARGS[@]}" --json) || return $?
  txt=$(bb_ro py "$BIN/train_plan.py" "${PLAN_ARGS[@]}")
  rc=$?
  if ! resume_state "$newplan" "$prev_done"; then
    printf '%s\n' "$txt"
    echo "release_train: could not tell a resume from a first launch (the resume helper failed)" >&2
    return 1
  fi
  case "$RS_ACTION" in
    first) printf '%s\n' "$txt"; return $rc ;;
    refuse) action_line "Action: refused: $RS_REASON" <<< "$txt"; return 1 ;;
  esac
  action_line "Action: resume $RS_REL ($RS_RECORDS run records published; unit $RS_UNIT)" <<< "$txt"
  make_bs_args "$WORK/plan.json" "$(first_launch_cmd "$RS_REL")"
  resume_checks "$RS_REL"
  local ok=$?
  echo "Resume of $RS_REL ($RS_HOW), launched by this \$WORK ($WORK): unit ${UNIT_PREFIX}-rel-$RS_UNIT, its own log $LOGS/${UNIT_PREFIX}-rel-$RS_UNIT.log and state $WORK/run/${UNIT_PREFIX}-rel-$RS_UNIT"
  echo "  kept from the first launch: before/listing.tsv ($(wc -l 2> /dev/null < "$WORK/before/listing.tsv" || echo 0) files), $RS_VERIFY_N verify logs, estimate/before.json (the rate guard's estimate)"
  echo "  the $RS_VERIFY_N earlier releases are verified again into $WORK/resume-$RS_UNIT; each manifest hash must equal the first launch's"
  echo "  command: $RS_CMD"
  if [ "$ok" = 0 ]; then
    echo "  the same as the first launch's in $LOG"
  else
    echo "  refused: $RS_PROBLEMS"
  fi
  [ "$rc" = 0 ] && [ "$ok" = 0 ]
}

# The watch follows card A-12's stage driver (stage_driver.sh unit_ended, watch_answer, stop_unit, bgcall, on_exit).
RUNNING_UNIT=""
RUNNING_LOGS=""
BGPID=""

unit_ended() {  # UNIT LOGS: 0 on the unit's own exit line or a real answer of systemd that it is inactive or failed;
  # 1 on a real answer that it runs; 2 on no answer (the user bus or systemctl failed): it counts as running
  local s
  [ -n "$(sed -n "s/^pod_run: $1 exited \([0-9]*\)$/\1/p" "$2/$1.log" 2> /dev/null | tail -n 1)" ] && return 0
  if ! s=$(systemctl --user show -p ActiveState --value "$1" 2> /dev/null) || [ -z "$s" ]; then
    log "no answer from systemd about $1; it counts as running"
    return 2
  fi
  case "$s" in inactive|failed) return 0 ;; *) return 1 ;; esac
}

# How long the train goes on without one readable answer about its unit before it gives up (the user bus may be gone):
# it then says the unit's state is unknown and that it may still be running, and exits non-zero. Never claims it
# stopped. Same bound as stage_driver.sh.
WATCH_LIMIT_S=${WATCH_LIMIT_S:-900}
STOP_LIMIT_S=${STOP_LIMIT_S:-1800}  # how long stop_unit asks before it says the unit would not stop
NOANSWER_SINCE=""

watch_answer() {  # RC of unit_ended: 0 ended, 1 running; on 2 (no answer) give up once WATCH_LIMIT_S passed without one
  case "$1" in
    0) return 0 ;;
    1) NOANSWER_SINCE="" ; return 1 ;;
  esac
  [ -n "$NOANSWER_SINCE" ] || NOANSWER_SINCE=$(date +%s)
  if [ $(( $(date +%s) - NOANSWER_SINCE )) -ge "$WATCH_LIMIT_S" ]; then
    RUNNING_UNIT=""
    fail "no readable answer from systemd about unit $2 for ${WATCH_LIMIT_S} s: its state is unknown and it may still be running (systemctl --user list-units '${UNIT_PREFIX}-rel-*'; a STOP file in the root ends it at a step boundary)"
  fi
  return 1
}

stop_unit() {  # UNIT WHY: stop it and see it gone before saying so; fail loudly at its bound, never claiming it
  local unit=$1 reason=$2 k=0 t0 rc
  t0=$(date +%s)
  log "stopping $unit: $reason"
  while :; do
    unit_ended "$unit" "$LOGS"
    rc=$?
    [ "$rc" = 0 ] && break
    watch_answer "$rc" "$unit"
    if [ $(( $(date +%s) - t0 )) -ge "$STOP_LIMIT_S" ]; then
      RUNNING_UNIT=""
      fail "$reason; then unit $unit was asked to stop for ${STOP_LIMIT_S} s and is still not seen gone: it may still be running"
    fi
    if [ $((k % 15)) = 0 ]; then
      systemctl --user stop "$unit" || log "systemctl --user stop $unit failed; asking again"
    fi
    k=$((k + 1))
    sleep 2
  done
  RUNNING_UNIT=""
  fail "$reason (unit $unit stopped; root left at last published step; rerun to resume)"
}

bgcall() {  # OUT CMD...: CMD in the background, its output into OUT, waited for here, so that a TERM to the train runs
  # its trap at once (bash runs a trap only after a foreground command returns)
  local out=$1
  shift
  "$@" > "$out" 2>> "$LOG" &
  BGPID=$!
  wait "$BGPID"
}

on_exit() {  # the train is leaving while its unit runs (a signal, a crash): stop the unit, as far as it can
  local rc=$? k=0 p
  [ -n "$BGPID" ] && kill "$BGPID" 2> /dev/null
  for p in $VERIFY_PIDS; do  # card A-41: the verifies running (each a subshell around its bb_ro)
    pkill -TERM -P "$p" 2> /dev/null
    kill "$p" 2> /dev/null
  done
  if [ -n "$RUNNING_UNIT" ]; then
    log "the driver exits (status $rc) while $RUNNING_UNIT runs: stopping it"
    while ! unit_ended "$RUNNING_UNIT" "$RUNNING_LOGS" && [ "$k" -lt 60 ]; do
      [ $((k % 15)) = 0 ] && { systemctl --user stop "$RUNNING_UNIT" || log "systemctl --user stop failed"; }
      k=$((k + 1))
      sleep 2
    done
    unit_ended "$RUNNING_UNIT" "$RUNNING_LOGS" || log "$RUNNING_UNIT may still run: stop it by hand"
  fi
}
trap on_exit EXIT
trap 'exit 143' TERM
trap 'exit 130' INT
trap 'exit 129' HUP

watch_unit() {
  local root=$1 rel=$2 unit=$3 st=$4 est=$5 prefix=$6 scr=$7 k=0 n nrec=-1 line rc foreign=0
  mkdir -p "$st"
  while :; do
    unit_ended "$unit" "$LOGS"
    rc=$?
    [ "$rc" = 0 ] && break
    watch_answer "$rc" "$unit"
    if [ "$foreign" = 0 ] && [ -e "$root/STOP" ]; then
      foreign=1
      log "STOP appeared in $root: $(head -c 300 "$root/STOP"); waiting for $unit to end at step boundary"
    fi
    if [ $((k % 6)) = 0 ]; then
      bgcall "$st/guard.out" python3 -I "$BIN/r50_watch.py" --root "$root" --scratch "$scr" --since "$st/since" --state "$st" \
        --unit-prefix "$prefix" --tmp-min-gb "$TMP_MIN_GB" --scratch-max-gb "$SCRATCH_MAX_GB" --cpu-max "$CPU_MAX" \
        --stages "$rel"
      rc=$?
      line=$(cat "$st/guard.out" 2> /dev/null)
      echo "$line" >> "$st/guard.jsonl"
      [ "$rc" = 0 ] || stop_unit "$unit" "guard (r50_watch.py exit $rc; 3: a stop of the process guard): $(echo "$line" | cut -c1-1000)"
    fi
    n=$(find "$root/runs/stage=$rel" -maxdepth 1 -name '*.json' ! -name '*.publishing.json' 2> /dev/null | wc -l)
    if [ "$n" != "$nrec" ]; then
      nrec=$n
      bgcall "$st/rates.out" python3 -I "$BIN/train_est.py" rates --root "$root" --release "$rel" --est "$est"
      rc=$?
      line=$(cat "$st/rates.out" 2> /dev/null)
      echo "$line" >> "$st/rates.jsonl"
      [ "$rc" = 0 ] || stop_unit "$unit" "rate guard (train_est.py rates exit $rc; 3: a judged step >50% over its estimate, DEC-43, DEC-64; other: the guard itself failed): $(echo "$line" | cut -c1-1000)"
    fi
    k=$((k + 1))
    sleep 5
  done
  RUNNING_UNIT=""
  line=$(python3 -I "$BIN/train_est.py" rates --root "$root" --release "$rel" --est "$est" --out "$st/rates-end.json" 2>> "$LOG")
  rc=$?
  log "rates at end of $unit (exit $rc): $(echo "$line" | cut -c1-900)"
  [ "$rc" = 0 ] || fail "rate guard at end of $unit (train_est.py rates exit $rc; 3: a judged step >50% over its estimate, DEC-43, DEC-64): $(echo "$line" | cut -c1-1000)"
  [ "$foreign" = 1 ] && return 3
  return 0
}

do_run() {
  mkdir -p "$WORK" "$LOGS" "$WORK/before" "$WORK/estimate" "$WORK/run" "$WORK/after" "$WORK/pack" "$WORK/check"
  # $WORK/DONE is the success marker of a run (card A-11): written last, only when every step passed. A waiter tests
  # it, never a log line or an exit status alone; a run withdraws the marker of an earlier one before it starts
  # (card A-20: record prev_done first so resume_state knows whether old["release"] finished DONE).
  local prev_done=""
  [ -f "$WORK/DONE" ] && prev_done=$(awk 'NR==1{print $1}' "$WORK/DONE" 2> /dev/null)
  rm -f "$WORK/DONE"
  # the profile copy is written once the run is known to be a first launch; a resume keeps the first launch's (A-15)
  mkdir -p "$TRAIN_TMP" "$LOGS"
  log "release_train run: root=$ROOT work=$WORK profile=$REALPROF"

  [ -e "$ROOT/STOP" ] && fail "$ROOT/STOP exists: $(head -c 300 "$ROOT/STOP")"
  stage_confs_present || fail "this tree has no stage confs ($BIN/stages/*.conf): its lock could not see a stage driver's build units (card A-12); run the train from a tree that has them"
  local act free
  act=$(build_units)
  [ -z "$act" ] || fail "active build unit(s): $act"
  free=$(free_gb)
  [ "$free" -ge "$START_MIN_GB" ] || fail "/tmp has ${free} GB free, under ${START_MIN_GB} GB"
  if [ "$TMP_FS" != /tmp ]; then  # card C-106
    free=$(df -B1G --output=avail "$TMP_FS" | tail -n 1 | tr -d ' ')
    [[ "$free" =~ ^[0-9]+$ ]] && [ "$free" -ge "$START_MIN_GB" ] || fail "TRAIN_TMP=$TMP_FS has '$free' GB free, under ${START_MIN_GB} GB"
    log "temporary files: TRAIN_TMP=$TMP_FS ($free GB free)"
  fi

  # 1. Plan (rules 1 & 2). Card A-15: the new plan is written beside the first launch's until the run is known to be a
  # first launch (it then replaces it) or a resume of the release this $WORK launched (it goes to $WORK/resume-<n>/,
  # and everything that follows reads the first launch's plan.json).
  plan_args
  local plan_json=$WORK/plan.json next_json=$WORK/plan.next.json next_txt=$WORK/plan.next.txt resume=0 rdir=""
  bb_ro py "$BIN/train_plan.py" "${PLAN_ARGS[@]}" --json > "$next_json" || exit $?
  bb_ro py "$BIN/train_plan.py" "${PLAN_ARGS[@]}" > "$next_txt" || { cat "$next_txt"; fail "train_plan.py failed"; }
  resume_state "$(cat "$next_json")" "$prev_done" || fail "could not tell a resume from a first launch (the resume helper failed)"
  case "$RS_ACTION" in
    first)
      mv -f "$next_json" "$plan_json" || fail "mv $next_json"
      mv -f "$next_txt" "$WORK/plan.txt" || fail "mv $next_txt"
      make_profile
      cat "$WORK/plan.txt"
      ;;
    resume)
      resume=1
      rdir=$WORK/resume-$RS_UNIT
      mkdir -p "$rdir"
      mv -f "$next_json" "$rdir/plan.json" || fail "mv $next_json"
      mv -f "$next_txt" "$rdir/plan.txt" || fail "mv $next_txt"
      action_line "Action: resume $RS_REL ($RS_RECORDS run records published; unit $RS_UNIT)" < "$rdir/plan.txt"
      log "resume $RS_REL ($RS_HOW): $RS_RECORDS run records published; unit ${UNIT_PREFIX}-rel-$RS_UNIT"
      make_bs_args "$plan_json" "$(first_launch_cmd "$RS_REL")"
      resume_checks "$RS_REL" || fail "resume of $RS_REL refused, nothing launched: $RS_PROBLEMS"
      ;;
    *) fail "refused, nothing changed: $RS_REASON" ;;
  esac

  local rel stages latest nothing_new earlier_rels last_stage last_depth last_genomes last_objects last_crispr
  rel=$(python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["release"])' "$plan_json")
  stages=$(python3 -I -c 'import json,sys; print(",".join(json.load(open(sys.argv[1]))["stages"]))' "$plan_json")
  latest=$(python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["latest_release"] or "")' "$plan_json")
  nothing_new=$(python3 -I -c 'import json,sys; print("1" if json.load(open(sys.argv[1]))["nothing_new"] else "0")' "$plan_json")
  earlier_rels=$(python3 -I -c 'import json,sys; print(" ".join(json.load(open(sys.argv[1]))["earlier_manifest_releases"]))' "$plan_json")

  if [ "$nothing_new" = 1 ] && [ "$SAME_STAGES" != 1 ]; then
    [ -n "$prev_done" ] && [ "$prev_done" = "$latest" ] && echo "$prev_done" > "$WORK/DONE"
    echo "release_train: 0 new complete stages since ${latest:-none}; nothing to cut (pass --same-stages to cut anyway)"
    log "noop: 0 new complete stages since ${latest:-none}"
    return 0
  fi
  [ -n "$stages" ] || fail "no complete stages found in $ROOT"

  # 1b. Card A-41: the pack's part plan, before any verify, so that a part over budget is refused in the first minute
  # and not after the verifies and the build. The verifies share the thread allowance of the hour, two threads each.
  local eff_pack_parts=${PACK_PARTS:-48}
  pack_plan_check "$rel" "$stages" "$eff_pack_parts"
  if [ -n "$VERIFY_JOBS" ]; then
    [[ "$VERIFY_JOBS" =~ ^[1-9][0-9]*$ ]] || fail "VERIFY_JOBS=$VERIFY_JOBS: must be a whole number, at least 1"
  else
    VERIFY_ALLOW=$(live_allowance)
    [ -n "$VERIFY_ALLOW" ] || VERIFY_ALLOW=$(hour_cap "$PROF_COPY")
    [[ "$VERIFY_ALLOW" =~ ^[0-9]+$ ]] || VERIFY_ALLOW=2
  fi

  # 1c. Card B-86d (DEC-109): admission of the backfill root's complete stage-libraries of the plan's stages, before
  # the before listing, the estimate and the build, so that the listing, release_def's stages' files, the tokens and the
  # manifest see them alike. A first launch only: a resume keeps the first launch's listing.
  if [ "$resume" = 1 ]; then
    log "resume: admits nothing (card B-86d: the first launch's listing and $WORK/admitted.tsv are kept)"
  else
    admit_backfill "$rel" "$stages"
  fi

  # 2. Before: verify every earlier manifest release & snapshot listing. A resume keeps the first launch's listing and
  # verify logs (taken before anything of the release was written) and verifies again into its own directory: each
  # manifest hash must equal the first launch's. A resume whose manifest is published (card A-20) skips this verify
  # (card A-41): nothing of the earlier releases is written after it, and step 5 verifies them all once, against the
  # first launch's hashes.
  local r ok=1 h0 h1
  if [ "$resume" = 1 ] && [ -e "$ROOT/manifests/release=$rel.json" ]; then
    log "resume: the manifest of $rel is published; skips the pre-build verify of the earlier releases (verified after the build against the first launch's hashes)"
  elif [ "$resume" = 1 ]; then
    # shellcheck disable=SC2086
    verify_rels "$ROOT" "$rdir" $earlier_rels || ok=0
    for r in $earlier_rels; do
      h0=$(hash_of "$WORK/before/verify-$r.log")
      h1=$(hash_of "$rdir/verify-$r.log")
      [ -n "$h1" ] && [ "$h0" = "$h1" ] || { log "resume: $r hash '$h1' != the first launch's '$h0'"; ok=0; }
    done
    [ "$ok" = 1 ] || fail "an earlier release did not verify before the resume, or its manifest hash is not the first launch's (see $rdir/verify-*.log and $WORK/before/verify-*.log)"
    log "resume: keeps the first launch's before/listing.tsv ($(wc -l < "$WORK/before/listing.tsv") files), its verify logs and estimate/before.json"
  else
    # shellcheck disable=SC2086
    verify_rels "$ROOT" "$WORK/before" $earlier_rels || ok=0
    [ "$ok" = 1 ] || fail "an earlier release did not verify before launch (see $WORK/before/verify-*.log)"
    listing "$ROOT" "$WORK/before/listing.tsv"
    log "before: $(wc -l < "$WORK/before/listing.tsv") files in $ROOT"
  fi

  # 3. Estimate before launch (a resume is judged against the first launch's)
  if [ "$resume" != 1 ]; then
    local est_args=(before --root "$ROOT" --release "$rel" --stages "$stages" --profile "$PROF_COPY"
                    --cluster-method "$CLUSTER_METHOD" --tmp "$TRAIN_TMP/est")
    [ -n "$latest" ] && est_args+=(--earlier "$latest")
    [ -n "$PARTS" ] && est_args+=(--parts "$PARTS")
    bb_ro py "$BIN/train_est.py" "${est_args[@]}" > "$WORK/estimate/before.json" 2> "$WORK/estimate/before.err" \
      || fail "train_est.py before failed (see $WORK/estimate/before.err)"
  fi

  # 4. Build release steps via build-stage (stage steps for last_stage all skip; on a resume the release's published
  # steps skip too). The unit's name is new to this $WORK (A-15): its log holds no other unit's exit line.
  [ "$resume" = 1 ] || make_bs_args "$plan_json"
  local bs_args=("${BS_ARGS[@]}")

  local unit="${UNIT_PREFIX}-rel-$RS_UNIT"
  [ -e "$LOGS/$unit.log" ] && fail "$LOGS/$unit.log exists: another unit's exit line could be read as $unit's"
  mkdir -p "$WORK/run/$unit"
  touch "$WORK/run/$unit/since"
  local ro_binds=()
  [ -d "$REAL_ROOT" ] && [ "$ROOT" != "$REAL_ROOT" ] && ro_binds+=(--bind "$REAL_ROOT:$REAL_ROOT:ro")
  [ -d "$PFAMDIR" ] && ro_binds+=(--bind "$PFAMDIR:$PFAMDIR:ro")
  # card A-42 (DEC-103): the unit's CPU quota defaults to the profile's larger cap (build-stage and run-step hold the
  # cap of the hour within it); an unset scratch guard is free /tmp now plus the scratch already present (a resume's),
  # less TMP_MIN_GB
  local q=$Q lim_line _lim _free _used
  [ -n "$q" ] || q=$(profile_caps "$REALPROF" | awk '{print $2}')
  [[ "$q" =~ ^[1-9][0-9]*$ ]] || fail "Q='$q': the unit's CPU quota must be a whole number, at least 1"
  if [ -n "$SCRATCH_MAX_GB" ]; then
    log "scratch guard: SCRATCH_MAX_GB=$SCRATCH_MAX_GB (set)"
  else
    lim_line=$(scratch_limit "$SCRATCH" "$TMP_MIN_GB" "$TMP_FS") || fail "could not read $TMP_FS's free space for the scratch guard"
    IFS=$'\t' read -r _lim _free _used <<< "$lim_line"
    [[ "$_lim" =~ ^[0-9]+$ ]] || fail "the scratch guard's limit could not be computed: '$lim_line'"
    SCRATCH_MAX_GB=$_lim
    log "scratch guard: SCRATCH_MAX_GB=$SCRATCH_MAX_GB (unset: free $TMP_FS $_free GB + scratch $_used GB present - TMP_MIN_GB $TMP_MIN_GB)"
  fi
  log "launch $unit: build-stage --profile $PROF_COPY --root $ROOT ${bs_args[*]}"
  RUNNING_UNIT=$unit  # the trap stops it if the train itself is stopped while it runs (card A-14)
  RUNNING_LOGS=$LOGS
  bash "$TREE/scripts/pod_run.sh" --profile "$PROF_COPY" --image "$IMAGE" --digest "$DIGEST" --mem "$MEM" \
    --threads "$q" --bind /tmp/if2453 "${TMP_BIND[@]}" "${ro_binds[@]}" --env "PYTHONPATH=$PYPATH" \
    --log "$LOGS/$unit.log" "$unit" build-stage --profile "$PROF_COPY" --root "$ROOT" "${bs_args[@]}" >> "$LOG" 2>&1
  sleep 2
  watch_unit "$ROOT" "$rel" "$unit" "$WORK/run/$unit" "$WORK/estimate/before.json" "${UNIT_PREFIX}-rel-" "$SCRATCH"
  local wrc=$?
  [ "$wrc" = 3 ] && fail "STOP appeared in $ROOT during $unit; left in place"
  local rc
  rc=$(exit_of "$unit")
  [ "$rc" = 0 ] || fail "$unit exited '$rc' (see $LOGS/$unit.log)"
  grep -qE "build-stage: stage [^ ]+ and release $rel: all [0-9]+ steps done" "$LOGS/$unit.log" \
    || fail "$unit did not finish all steps (see $LOGS/$unit.log)"
  find "$ROOT/runs" -name '*.publishing.json' | grep -q . && fail "unfinished .publishing.json left in $ROOT/runs"

  # 5. After: verify new release and every earlier release (hashes unchanged)
  listing "$ROOT" "$WORK/after/listing.tsv"
  ok=1
  # shellcheck disable=SC2086
  verify_rels "$ROOT" "$WORK/after" "$rel" $earlier_rels || ok=0
  local new_hash h0 h1
  new_hash=$(hash_of "$WORK/after/verify-$rel.log")
  for r in $earlier_rels; do
    h0=$(hash_of "$WORK/before/verify-$r.log")
    h1=$(hash_of "$WORK/after/verify-$r.log")
    [ -n "$h1" ] && [ "$h0" = "$h1" ] || { log "after: $r hash '$h1' != '$h0'"; ok=0; }
  done
  [ "$ok" = 1 ] || fail "post-build release verify failed or earlier hash changed"
  bb_ro cli releases --root "$ROOT" --profile "$PROF_COPY" > "$WORK/after/releases.txt" 2>&1 \
    || fail "bio-box releases failed (see $WORK/after/releases.txt)"
  rm -rf "$TRAIN_TMP/scratch" "$TRAIN_TMP/staging" "$TRAIN_TMP/est"

  # 6. Search pack in parts (W-35) + pack verify (card A-20: reuse already-verified pack on resume; promote to host
  # profile pack directory when ROOT == REAL_ROOT)
  local real_tmp="" real_packs=""
  if [ "$ROOT" = "$REAL_ROOT" ]; then
    real_tmp=$(real_profile_tmp)
    [ -n "$real_tmp" ] && real_packs="$real_tmp/packs"
  fi
  local pack_id="" pack_reused=0 pack_in_real=0 ex_prof="$PROF_COPY"
  if [ "$resume" = 1 ]; then
    local cand=""
    cand=$(find_verified_pack "$TRAIN_TMP/packs" "$rel")
    if [ -n "$cand" ] && bb_ro cli pack verify --root "$ROOT" --release "$rel" --profile "$PROF_COPY" > "$WORK/pack/verify.log" 2>&1; then
      pack_id=$cand
      pack_reused=1
      log "pack: reusing verified pack $pack_id in $TRAIN_TMP/packs/release=$rel/$pack_id (skipped pack build)"
    elif [ -n "$real_packs" ] && [ "$real_packs" != "$TRAIN_TMP/packs" ]; then
      cand=$(find_verified_pack "$real_packs" "$rel")
      if [ -n "$cand" ] && bb_ro cli pack verify --root "$ROOT" --release "$rel" --profile "$REALPROF" > "$WORK/pack/verify-realprof.log" 2>&1; then
        pack_id=$cand
        pack_reused=1
        pack_in_real=1
        ex_prof="$REALPROF"
        log "pack: reusing verified pack $pack_id in $real_packs/release=$rel/$pack_id (skipped pack build)"
      fi
    fi
  fi
  if [ "$pack_reused" = 0 ]; then
    local eff_pack_jobs=$PACK_JOBS eff_pack_mem=$PACK_MEM  # eff_pack_parts: step 1b (card A-41)
    if [ -z "$eff_pack_jobs" ] || [ -z "$eff_pack_mem" ]; then
      local _pa="" _pj _pm
      [ -z "$eff_pack_jobs" ] && _pa=$(live_allowance)
      IFS=$'\t' read -r _pj _pm < <(profile_budget "$PROF_COPY" 128G "$_pa")
      [ -z "$eff_pack_jobs" ] && eff_pack_jobs=$_pj
      [ -z "$eff_pack_mem" ] && eff_pack_mem=$_pm
    fi
    log "pack: parts=$eff_pack_parts jobs=$eff_pack_jobs mem=$eff_pack_mem"
    local punit="${UNIT_PREFIX}-pack" pack_model=()
    [ "$RS_UNIT" = 1 ] || punit="${UNIT_PREFIX}-pack-$RS_UNIT"
    [ -e "$LOGS/$punit.log" ] && fail "$LOGS/$punit.log exists: another unit's exit line could be read as $punit's"
    [ -f "$PFAM" ] && pack_model=(--model "$PFAMLIB=$PFAM")
    bash "$TREE/scripts/pod_run.sh" --profile "$PROF_COPY" --image "$IMAGE" --digest "$DIGEST" --mem "$eff_pack_mem" \
      --threads "$eff_pack_jobs" --bind /tmp/if2453 "${TMP_BIND[@]}" --bind "$ROOT:$ROOT:ro" "${ro_binds[@]}" --env "PYTHONPATH=$PYPATH" \
      --log "$LOGS/$punit.log" "$punit" pack build --root "$ROOT" --release "$rel" "${pack_model[@]}" \
      --profile "$PROF_COPY" --parts "$eff_pack_parts" --jobs "$eff_pack_jobs" >> "$LOG" 2>&1
    sleep 2
    while :; do  # the watch's rule (A-14): its own exit line or a real inactive answer ends the wait, a failed answer not
      unit_ended "$punit" "$LOGS"
      rc=$?
      [ "$rc" = 0 ] && break
      watch_answer "$rc" "$punit"
      sleep 5
    done
    rc=$(exit_of "$punit")
    [ "$rc" = 0 ] || fail "pack build exited '$rc' (see $LOGS/$punit.log)"
    pack_id=$(sed -n 's/.*pack \([0-9a-f]\{32\}\).*/\1/p' "$LOGS/$punit.log" | tail -n 1)
    [ -n "$pack_id" ] || pack_id=$(find_verified_pack "$TRAIN_TMP/packs" "$rel")
    # card A-41: pack build's finalize verified the pack it placed (verify_dir) and wrote its record; a pack whose
    # record names it is not verified again
    if record_names_pack "$TRAIN_TMP/packs/release=$rel/$pack_id" "$pack_id"; then
      log "pack: $TRAIN_TMP/packs/release=$rel/$pack_id/pack_verified.json names pack $pack_id (verified by pack build); pack verify not run again"
    else
      bb_ro cli pack verify --root "$ROOT" --release "$rel" --profile "$PROF_COPY" > "$WORK/pack/verify.log" 2>&1 \
        || fail "pack verify failed (see $WORK/pack/verify.log)"
    fi
  fi
  if [ "$ROOT" = "$REAL_ROOT" ] && [ -n "$real_packs" ] && [ "$real_packs" != "$TRAIN_TMP/packs" ] && [ -n "$pack_id" ]; then
    local src_pack="$TRAIN_TMP/packs/release=$rel/$pack_id"
    local dst_rel="$real_packs/release=$rel"
    local dst_pack="$dst_rel/$pack_id"
    if [ ! -d "$dst_pack" ] && [ -d "$src_pack" ]; then
      mkdir -p "$dst_rel" || fail "mkdir $dst_rel"
      local tmp_pack="$dst_rel/.$pack_id.tmp.$$"
      rm -rf "$tmp_pack"
      if ! cp -al "$src_pack" "$tmp_pack" 2> /dev/null; then
        rm -rf "$tmp_pack"
        cp -a "$src_pack" "$tmp_pack" || { rm -rf "$tmp_pack"; fail "copy pack $pack_id into $dst_rel"; }
      fi
      if [ ! -e "$dst_pack" ]; then
        mv -n "$tmp_pack" "$dst_pack" || { rm -rf "$tmp_pack"; fail "mv pack $pack_id into $dst_pack"; }
      fi
      [ -e "$tmp_pack" ] && rm -rf "$tmp_pack"
      log "pack: published $pack_id into $dst_pack"
    fi
    if [ -d "$dst_pack" ]; then
      if [ "$pack_in_real" != 1 ] && record_names_pack "$dst_pack" "$pack_id"; then  # card A-41
        log "pack: $dst_pack/pack_verified.json names pack $pack_id (verified by pack build); pack verify with $REALPROF not run again"
      elif [ "$pack_in_real" != 1 ]; then
        bb_ro cli pack verify --root "$ROOT" --release "$rel" --profile "$REALPROF" > "$WORK/pack/verify-realprof.log" 2>&1 \
          || fail "pack verify with $REALPROF failed (see $WORK/pack/verify-realprof.log)"
      fi
      bb_ro cli releases --root "$ROOT" --profile "$REALPROF" > "$WORK/after/releases.txt" 2>&1 \
        || fail "bio-box releases with $REALPROF failed (see $WORK/after/releases.txt)"
      ex_prof="$REALPROF"
      rm -rf "$TRAIN_TMP/scratch"
    fi
  fi

  # 7. Worked examples release check
  local eff_ex_threads=$EX_THREADS eff_ex_mem=$EX_MEM
  if [ -z "$eff_ex_threads" ] || [ -z "$eff_ex_mem" ]; then
    local _ea="" _et _em
    [ -z "$eff_ex_threads" ] && _ea=$(live_allowance)
    IFS=$'\t' read -r _et _em < <(profile_budget "$PROF_COPY" 64G "$_ea")
    [ -z "$eff_ex_threads" ] && eff_ex_threads=$_et
    [ -z "$eff_ex_mem" ] && eff_ex_mem=$_em
  fi
  # card A-39: release_examples.sh runs the examples at most EX_JOBS (default: all) at once and divides these
  # threads between them (at least 1 each); MEM is per unit. Log the split it will make.
  local _exn=0 _exd _exj _exp
  for _exd in "$TREE"/examples/*/; do
    case "$(basename "$_exd")" in _*) continue ;; esac
    [ -f "$_exd/run.sh" ] && [ -f "$_exd/expected.tsv" ] && _exn=$((_exn + 1))
  done
  [ "$_exn" -ge 1 ] || _exn=1
  _exj=${EX_JOBS:-$_exn}
  [[ "$_exj" =~ ^[1-9][0-9]*$ ]] || _exj=$_exn
  [ "$_exj" -le "$_exn" ] || _exj=$_exn
  _exp=$((eff_ex_threads / _exj))
  [ "$_exp" -ge 1 ] || _exp=1
  log "examples: threads=$eff_ex_threads mem=$eff_ex_mem ($_exn examples, $_exj at once, $_exp threads each, $eff_ex_mem per unit)"
  rm -rf "$WORK/examples"
  TREE=$TREE PROFILE=$ex_prof IMAGE=$IMAGE DIGEST=$DIGEST ROOT=$ROOT OUT=$WORK/examples \
    UNIT="${UNIT_PREFIX}-ex" THREADS=$eff_ex_threads MEM=$eff_ex_mem PFAM=$PFAM \
    bash "$TREE/scripts/release_examples.sh" "$rel" > "$WORK/examples.log" 2>&1
  rc=$?
  log "examples: release_examples.sh $rel exit $rc: $(tail -n 1 "$WORK/examples.log" | cut -c1-400)"
  if [ "$rc" != 0 ] && [ "$ALLOW_EXAMPLES_FAIL" != 1 ]; then
    fail "release_examples.sh failed with exit $rc (see $WORK/examples.log)"
  fi
  if [ "$ROOT" = "$REAL_ROOT" ] && [ -n "$real_packs" ] && [ "$real_packs" != "$TRAIN_TMP/packs" ] && [ -n "$pack_id" ] && [ -d "$real_packs/release=$rel/$pack_id" ]; then
    rm -rf "$TRAIN_TMP/packs/release=$rel" "$TRAIN_TMP/scratch"
  fi

  # 8. Saturation curve tracker (card A-33, DEC-86 (1)), post-release check, root_added.tsv, and announcement draft
  local sat_threads=$eff_ex_threads
  [ "$sat_threads" -gt 4 ] && sat_threads=4
  [ "$sat_threads" -lt 1 ] && sat_threads=1
  rm -rf "$WORK/saturation" "$TRAIN_TMP/saturation"
  mkdir -p "$WORK/saturation" "$TRAIN_TMP/saturation"
  local sat_args=(measure --root "$ROOT" --release "$rel" --threads "$sat_threads"
                  --tmp "$TRAIN_TMP/saturation" --out "$WORK/saturation" --stats-out "$WORK/saturation/stats.json")
  [ -n "$latest" ] && sat_args+=(--earlier "$latest")
  log "saturation: release=$rel earlier=${latest:-none} threads=$sat_threads mem=$SAT_MEM"
  BB_RO_MEM=$SAT_MEM BB_RO_QUOTA="$((sat_threads * 100))%" bb_ro py "$BIN/release_saturation.py" "${sat_args[@]}" \
    > "$WORK/saturation/measure.log" 2>&1 || { rm -rf "$TRAIN_TMP/saturation"; fail "release_saturation.py failed (see $WORK/saturation/measure.log)"; }
  rm -rf "$TRAIN_TMP/saturation"
  if [ -s "$WORK/saturation/saturation.json" ]; then
    cp "$WORK/saturation/saturation.json" "$WORK/saturation.json" || fail "cp saturation.json"
  fi

  local chk_args=(--root "$ROOT" --before "$WORK/before/listing.tsv" --after "$WORK/after/listing.tsv"
                  --release "$rel" --stages "$stages" --out "$WORK/check")
  [ -n "$latest" ] && chk_args+=(--earlier "$latest")
  [ -n "$new_hash" ] && chk_args+=(--manifest-hash "$new_hash")
  [ -n "$pack_id" ] && chk_args+=(--pack-id "$pack_id")
  [ -s "$WORK/examples/summary.tsv" ] && chk_args+=(--examples-summary "$WORK/examples/summary.tsv")
  [ -s "$WORK/saturation/saturation.json" ] && chk_args+=(--saturation-summary "$WORK/saturation/saturation.json")
  [ -f "$WORK/admitted.tsv" ] && chk_args+=(--admitted "$WORK/admitted.tsv")  # card B-86d
  python3 -I "$BIN/train_check.py" "${chk_args[@]}" > "$WORK/check/check.out"
  rc=$?
  cat "$WORK/check/check.out"
  [ "$rc" = 0 ] || fail "train_check.py failed (see $WORK/check/check.out)"
  cp "$WORK/check/root_added.tsv" "$WORK/root_added.tsv" || fail "cp root_added.tsv"
  cp "$WORK/check/announcement.md" "$WORK/announcement.md" || fail "cp announcement.md"
  log "release_train run complete: $rel (manifest $new_hash, pack $pack_id)"
  echo "$rel" > "$WORK/DONE"
}

do_rehearse() {
  local rh=$WORK/rh
  mkdir -p "$rh/tmp" "$rh/durable" "$rh/bulk" "$rh/inputs" "$rh/logs"
  cat > "$rh/profile.yaml" << EOF
max_threads_day: 40
max_threads_night: 56
mem_scope: 16G
tmp: $rh/tmp
durable: $rh/durable
bulk: $rh/bulk
nice_monolithic: 19
nice_fanout: 15
day_start_hour: 8
day_end_hour: 20
cpu_min_per_process: 300
cluster_cpu_min_max: 20000
small_file_floor_bytes: 1000
require_mem_cap: true
EOF
  # Prepare 3 distinct stages (S0=lambda, S1=M. genitalium, S2=T4) + incomplete S3 (stored only)
  if [ ! -s "$rh/inputs/objects-S2.json" ]; then
    IMG=$TESTIMAGE ROOT=$REAL_ROOT bb_ro py "$BIN/c24_prep.py" "$TREE" "$rh" >> "$LOG" 2>&1 || fail "rehearse: c24_prep.py"
    python3 -I - "$rh/inputs" <<'PY'
import json, sys
from pathlib import Path
d = Path(sys.argv[1])
g0 = json.loads((d / "genomes-S0.json").read_text())
o0 = json.loads((d / "objects-S0.json").read_text())
g1 = json.loads((d / "genomes-S1.json").read_text())
o1 = json.loads((d / "objects-S1.json").read_text())
# Split S0 (2 genomes) into S0 (first genome) and S1 (second genome); move original S1 (T4) to S2; S3 mirrors S0
(d / "genomes-S0a.json").write_text(json.dumps([g0[0]], indent=1))
(d / "objects-S0a.json").write_text(json.dumps([o0[0]], indent=1))
(d / "genomes-S1a.json").write_text(json.dumps([g0[1]], indent=1))
(d / "objects-S1a.json").write_text(json.dumps([o0[1]], indent=1))
(d / "genomes-S2.json").write_text(json.dumps(g1, indent=1))
(d / "objects-S2.json").write_text(json.dumps(o1, indent=1))
(d / "genomes-S3.json").write_text(json.dumps([g0[0]], indent=1))
(d / "objects-S3.json").write_text(json.dumps([o0[0]], indent=1))
PY
  fi

  local r_root=$rh/root
  local r_logs=$rh/logs
  mkdir -p "$r_root" "$r_logs"

  rh_launch() {
    local u=$1 rc
    shift
    RUNNING_UNIT=$u
    RUNNING_LOGS=$r_logs
    bash "$TREE/scripts/pod_run.sh" --profile "$rh/profile.yaml" --image "$IMAGE" --digest "$DIGEST" --mem 8G \
      --threads 4 --bind /tmp/if2453 --bind "$REAL_ROOT:$REAL_ROOT:ro" --bind "$PFAMDIR:$PFAMDIR:ro" \
      --env "PYTHONPATH=$PYPATH" --log "$r_logs/$u.log" "$u" "$@" >> "$LOG" 2>&1 \
      || { RUNNING_UNIT=""; fail "rehearse: pod_run.sh refused $u"; }
    sleep 2
    NOANSWER_SINCE=""
    while :; do  # the watch's rule (A-14, A-19): its own exit line or a real inactive answer ends the wait
      unit_ended "$u" "$r_logs"
      rc=$?
      [ "$rc" = 0 ] && break
      watch_answer "$rc" "$u"
      sleep 2
    done
    RUNNING_UNIT=""
    rc=$(sed -n "s/^pod_run: $u exited \([0-9]*\)$/\1/p" "$r_logs/$u.log" | tail -n 1)
    [ "$rc" = 0 ] || fail "rehearse: unit $u exited '$rc' (see $r_logs/$u.log)"
  }

  # 1. Build S0 (stage only), then S1 + initial release r26.11.1 over S0,S1 (called depth, fast, <=4 threads)
  if [ ! -e "$r_root/runs/stage=S0/tapes.json" ]; then
    rh_launch c46-rh-s0 build-stage --profile "$rh/profile.yaml" --root "$r_root" --stage S0 --depth called \
      --genomes "$rh/inputs/genomes-S0a.json" --objects "$rh/inputs/objects-S0a.json" --threads 2
  fi
  if [ ! -e "$r_root/runs/stage=r26.11.1/catalog.json" ]; then
    rh_launch c46-rh-r1 build-stage --profile "$rh/profile.yaml" --root "$r_root" --stage S1 --depth called \
      --release r26.11.1 --stages S0,S1 --genomes "$rh/inputs/genomes-S1a.json" \
      --objects "$rh/inputs/objects-S1a.json" --threads 2 --scan-jobs 1 --scan-cpus 2 --cluster-parts 2
  fi
  # 2. Build S2 (complete, called depth) and S3 (stored only -> must be named and left out!)
  if [ ! -e "$r_root/runs/stage=S2/tapes.json" ]; then
    rh_launch c46-rh-s2 build-stage --profile "$rh/profile.yaml" --root "$r_root" --stage S2 --depth called \
      --genomes "$rh/inputs/genomes-S2.json" --objects "$rh/inputs/objects-S2.json" --threads 2
  fi
  if [ ! -e "$r_root/runs/stage=S3/ingest.json" ]; then
    rh_launch c46-rh-s3 build-stage --profile "$rh/profile.yaml" --root "$r_root" --stage S3 --depth stored \
      --genomes "$rh/inputs/genomes-S3.json" --objects "$rh/inputs/objects-S3.json" --threads 2
  fi

  # 3. Dry-run before cut (must name r26.11.2, stages S0,S1,S2, exclude S3, write nothing)
  ROOT=$r_root WORK=$rh/train PROFILE=$rh/profile.yaml TREE=$TREE IMAGE=$IMAGE DIGEST=$DIGEST \
    CLUSTER_METHOD=$CLUSTER_METHOD \
    bash "$0" --dry-run --date 2026-11-19 --parts 2 --no-live-cpu > "$rh/dry-run-before.txt" || fail "rehearse: dry-run before"
  grep -q "Next release: r26.11.2" "$rh/dry-run-before.txt" || fail "rehearse: dry-run did not name r26.11.2"
  grep -q "Stages (3): S0,S1,S2" "$rh/dry-run-before.txt" || fail "rehearse: dry-run did not pick S0,S1,S2"
  grep -q "S3 (stored)" "$rh/dry-run-before.txt" || fail "rehearse: dry-run did not exclude S3"

  # 4. Full release_train.sh run cutting r26.11.2 (lightweight: <=4 threads, 2 cluster parts, 2 pack parts)
  ROOT=$r_root WORK=$rh/train PROFILE=$rh/profile.yaml TREE=$TREE IMAGE=$IMAGE DIGEST=$DIGEST \
    CLUSTER_METHOD=$CLUSTER_METHOD \
    T=2 J=1 CPUS=2 Q=4 MEM=8G PACK_MEM=8G PARTS=2 PACK_PARTS=2 PACK_JOBS=2 EX_THREADS=2 \
    TMP_MIN_GB=10 START_MIN_GB=10 ALLOW_EXAMPLES_FAIL=1 UNIT_PREFIX=c46-rh \
    bash "$0" run --date 2026-11-19 --parts 2 --no-live-cpu || fail "rehearse: release_train run"

  # 5. Dry-run after cut: 0 new stages -> noop, and --same-stages shows B-49 reuse of r26.11.2!
  ROOT=$r_root WORK=$rh/train PROFILE=$rh/profile.yaml TREE=$TREE IMAGE=$IMAGE DIGEST=$DIGEST \
    CLUSTER_METHOD=$CLUSTER_METHOD \
    bash "$0" --dry-run --date 2026-11-19 --parts 2 --no-live-cpu > "$rh/dry-run-after.txt" || fail "rehearse: dry-run after"
  grep -q "Next release: r26.11.3" "$rh/dry-run-after.txt" || fail "rehearse: dry-run after did not name r26.11.3"
  grep -q "noop" "$rh/dry-run-after.txt" || fail "rehearse: dry-run after did not report noop"

  ROOT=$r_root WORK=$rh/train PROFILE=$rh/profile.yaml TREE=$TREE IMAGE=$IMAGE DIGEST=$DIGEST \
    CLUSTER_METHOD=$CLUSTER_METHOD \
    bash "$0" --dry-run --date 2026-11-19 --parts 2 --same-stages --no-live-cpu > "$rh/dry-run-reuse.txt" || fail "rehearse: dry-run reuse"
  grep -q "REUSE from r26.11.2" "$rh/dry-run-reuse.txt" || fail "rehearse: dry-run --same-stages did not detect B-49 reuse"

  touch "$rh/OK"
  echo "rehearsal: OK (r26.11.2 cut over S0,S1,S2; S3 excluded; r26.11.1 unchanged; pack verified; B-49 reuse verified)"
}

case "$MODE" in
  dry-run) do_dry_run ;;
  run) do_run ;;
  rehearse) do_rehearse ;;
  *) echo "usage: release_train.sh [--dry-run | run | rehearse] [options]" >&2; exit 2 ;;
esac
