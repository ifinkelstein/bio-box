#!/bin/sh
# Run pytest for a working tree ON THE POD, inside the pinned image (AGENTS.md §5.5, §7).
# No tests or measurements run on the laptop.
#
#   scripts/pod_pytest.sh <name> [--golden] [--shards N] [pytest args...]
#
# <name> is a short label (the task ID). The working tree, committed or not, is mirrored to
# $BIOBOX_POD_CI/<name> on the pod and pytest runs there with that tree's src/ first on the path.
# --golden also sets BIOBOX_GOLDEN_DIR, so ring R3 runs.
# --shards N (only without explicit test paths) splits the test files over N pytest processes
#   that run at once; each prints its own summary line and the script fails if any shard fails. The files are cut
#   by scripts/test_shards.py, as `ci` cuts its jobs (card C-103).
#   Timing (measured, wilkcomp02, 2026-11-13, card C-29): 2 shards of 2 threads took 3,047 s and 4,761 s
#   (51 and 80 minutes) while a 32-thread build ran beside them. The shard count must fit the account's
#   thread cap (AGENTS.md §7.2, a total over everything the account runs); 8 shards do not fit by day.
# The image is the test image built from `main` at faec1f4 (card C-32; card C-29 made the image from `main` the
#   default): the locked Python environment (with matplotlib and zombi2), MMseqs2, HMMER, Infernal, skani and MinCED,
#   so tests that skip on a laptop run here. Only the tree's src/ goes on PYTHONPATH: a directory put before it would
#   shadow the image's locked packages.
# BIOBOX_POD_IMAGE: another image (a .sif path on the pod). BIOBOX_POD_PYDEPS: directories (colon-separated) put
#   after the tree's src/ on PYTHONPATH, for an image that lacks a package; none by default.
# BIOBOX_PEER_MANIFEST (a path on the pod, under /tmp/if2453) is passed into the image when set: the
#   cross-host test (card D-04) compares the fixture's manifest hash with the one another host recorded.
# BIOBOX_POD_JUMP (one user@host, optional): a jump host, passed as -J to every ssh call and inside rsync -e. Set it
#   off campus, where the pod refuses port 22 and is reached through wilkcomp03 (card A-09). A value with a character
#   outside letters, digits and . _ @ : - is refused with exit 2 before any call.
#
# --host pod|oci (card C-102, DEC-114; default pod, whose calls are unchanged). While the OCI instance of
#   oracle-compute.md is up, `--host oci` runs the tests there instead, when no build competes:
#     OCI_HOST=ubuntu@<address> scripts/pod_pytest.sh <name> --host oci [--golden] [--shards N] [pytest args...]
#     scripts/pod_pytest.sh --host oci --wait <name>     poll until every shard ended, then print each summary line
#     scripts/pod_pytest.sh --host oci --status <name>   the same lines now, without waiting
#   OCI_HOST is never kept in the repository; BIOBOX_POD_JUMP is not used. The tree is mirrored to
#   $BIOBOX_OCI_CI/<name> (default /tmp/if2453/ci) on the instance; scripts/oci/oci_pytest_guard.sh there launches
#   the shards in one detached `systemd-run --user` unit in the profile's backfill_slice (run-step does not count it;
#   profiles/oci_bm_opt3.yaml, card B-86a), with CPUWeight=idle and the unit's MemoryMax the profile's
#   backfill_mem_max (BIOBOX_OCI_MEM overrides it), output in $BIOBOX_OCI_TMP/<name>-<k>/out.log (default
#   /tmp/if2453/ci-tmp), and returns at once with the unit names. --shards N: default the instance's threads over 2,
#   at most 32; with pytest args, one shard. The image is BIOBOX_OCI_IMAGE (default the test image of oracle-compute.md
#   §9 under /tmp/if2453/runtime/images), refused unless its sha256 is BIOBOX_OCI_IMAGE_SHA256 (default the one recorded
#   there; another image needs its own). The guard refuses (exit 3, one line) while a build unit runs a step of more
#   than one thread, and its watcher unit freezes the shards while one runs and thaws them after; exit 4: the image.
#   --wait polls every BIOBOX_OCI_POLL_S (default 30) s for at most BIOBOX_OCI_WAIT_S (default 14400) s, running the
#   guard's poll each time; exit 0 every shard passed, 1 one failed, 124 the timeout, 75 (--status) still running.
set -eu
JUMP=${BIOBOX_POD_JUMP:-}
case "$JUMP" in
  *[!A-Za-z0-9._@:-]*) echo "pod_pytest: BIOBOX_POD_JUMP must be one user@host" >&2; exit 2 ;;
esac
JOPT=${JUMP:+-J $JUMP}
HOSTKIND=pod
OCI_MODE=launch
while [ $# -gt 0 ]; do  # card C-102: options before the name
  case "$1" in
    --host) HOSTKIND=$2; shift 2 ;;
    --wait) OCI_MODE=wait; shift ;;
    --status) OCI_MODE=status; shift ;;
    *) break ;;
  esac
done
NAME=$1
shift
GOLDEN_ENV=""
SHARDS=1
SHARDS_GIVEN=""
while [ $# -gt 0 ]; do
  case "$1" in
    --golden) GOLDEN_ENV="--env BIOBOX_GOLDEN_DIR=${BIOBOX_POD_GOLDEN:-/tmp/if2453/golden}"; shift ;;
    --shards) SHARDS=$2; SHARDS_GIVEN=$2; shift 2 ;;
    --host) HOSTKIND=$2; shift 2 ;;
    *) break ;;
  esac
done

# --- card C-102: --host oci -------------------------------------------------------------------------------------
OCI_IMAGE_DEFAULT=/tmp/if2453/runtime/images/bio-box-test_faec1f4.sif
OCI_IMAGE_SHA256=70263973ed38dd782bc2d4e59dd3bc934f8f2769facd3c20c361b694cfc2ddf4  # oracle-compute.md §9 (the pod's)

oci_refuse() { echo "pod_pytest: $*" >&2; exit 2; }

oci_path() {  # WHAT VALUE: an absolute path of letters, digits and . _ / - only (it is put between single quotes)
  case "$2" in
    /*) ;;
    *) oci_refuse "$1 must be an absolute path" ;;
  esac
  case "$2" in
    *[!A-Za-z0-9._/-]*) oci_refuse "$1 must hold only letters, digits and . _ / -" ;;
  esac
}

oci_wait() {  # poll the guard and the shards' status until none runs, or the timeout
  limit=${BIOBOX_OCI_WAIT_S:-14400}
  every=${BIOBOX_OCI_POLL_S:-30}
  t0=$(date +%s)
  while :; do
    rc=0
    out=$(ssh -o BatchMode=yes "$OCI" "sh '$GUARD' poll '$NAME' '$OCI_TMP' > /dev/null 2>&1; sh '$GUARD' status '$NAME' '$OCI_TMP'") || rc=$?
    case $rc in
      75) ;;
      255) echo "pod_pytest: no answer from the instance (ssh exit 255); trying again" >&2 ;;
      *) [ -z "$out" ] || printf '%s\n' "$out"; return "$rc" ;;
    esac
    now=$(date +%s)
    if [ $((now - t0)) -ge "$limit" ]; then
      [ -z "$out" ] || printf '%s\n' "$out"
      echo "pod_pytest: shards of $NAME still running after $limit s (BIOBOX_OCI_WAIT_S); they go on: --wait again" >&2
      return 124
    fi
    sleep "$every"
  done
}

oci_main() {  # pytest args...
  OCI=${OCI_HOST:-}
  [ -n "$OCI" ] || oci_refuse "--host oci needs OCI_HOST=ubuntu@<address> (no address is kept in the repository)"
  case "$OCI" in
    *[!A-Za-z0-9._@:-]*) oci_refuse "OCI_HOST must be one user@host" ;;
  esac
  case "$NAME" in
    ''|-*|*[!A-Za-z0-9._-]*) oci_refuse "--host oci: the name must be letters, digits and . _ - (it names units)" ;;
  esac
  OCI_CI=${BIOBOX_OCI_CI:-/tmp/if2453/ci}
  OCI_TMP=${BIOBOX_OCI_TMP:-/tmp/if2453/ci-tmp}
  oci_path BIOBOX_OCI_CI "$OCI_CI"
  oci_path BIOBOX_OCI_TMP "$OCI_TMP"
  ODST="$OCI_CI/$NAME"
  GUARD="$ODST/scripts/oci/oci_pytest_guard.sh"
  case "$OCI_MODE" in
    status) rc=0; ssh -o BatchMode=yes "$OCI" "sh '$GUARD' status '$NAME' '$OCI_TMP'" || rc=$?; return "$rc" ;;
    wait) oci_wait; return $? ;;
  esac

  IMG=${BIOBOX_OCI_IMAGE:-$OCI_IMAGE_DEFAULT}
  SUM=${BIOBOX_OCI_IMAGE_SHA256:-}
  if [ -z "$SUM" ]; then
    [ "$IMG" = "$OCI_IMAGE_DEFAULT" ] || oci_refuse "BIOBOX_OCI_IMAGE needs its BIOBOX_OCI_IMAGE_SHA256"
    SUM=$OCI_IMAGE_SHA256
  fi
  oci_path BIOBOX_OCI_IMAGE "$IMG"
  case "$SUM" in
    *[!0-9a-f]*) oci_refuse "BIOBOX_OCI_IMAGE_SHA256 must be 64 lowercase hex digits" ;;
  esac
  [ ${#SUM} -eq 64 ] || oci_refuse "BIOBOX_OCI_IMAGE_SHA256 must be 64 lowercase hex digits"
  OTOP=${BIOBOX_TREE:-$(git rev-parse --show-toplevel)}
  PROF="$OTOP/profiles/oci_bm_opt3.yaml"
  [ -f "$PROF" ] || oci_refuse "no $PROF in the tree"
  SLICE=$(sed -n 's/^backfill_slice:[[:space:]]*\([^[:space:]#]*\).*$/\1/p' "$PROF")
  MEM=${BIOBOX_OCI_MEM:-$(sed -n 's/^backfill_mem_max:[[:space:]]*\([^[:space:]#]*\).*$/\1/p' "$PROF")}
  case "$SLICE" in
    *.slice) ;;
    *) oci_refuse "no backfill_slice in $PROF" ;;
  esac
  case "$SLICE" in
    *[!A-Za-z0-9_.]*) oci_refuse "backfill_slice $SLICE: letters, digits, _ and . only" ;;
  esac
  case "$MEM" in
    ''|*[!0-9KMGT]*|[!0-9]*) oci_refuse "the memory ($MEM) must be digits and one of K M G T, as MemoryMax takes it" ;;
  esac
  case "${MEM%[KMGT]}" in
    *[!0-9]*) oci_refuse "the memory ($MEM) must be digits and one of K M G T, as MemoryMax takes it" ;;
  esac
  N=${SHARDS_GIVEN:-0}
  case "$N" in
    ''|*[!0-9]*) oci_refuse "--shards must be a number" ;;
  esac
  GOLD=-
  [ -z "$GOLDEN_ENV" ] || GOLD=${BIOBOX_POD_GOLDEN:-/tmp/if2453/golden}
  [ "$GOLD" = - ] || oci_path BIOBOX_POD_GOLDEN "$GOLD"
  OARGS=""
  for a in "$@"; do
    OARGS="$OARGS '$(printf %s "$a" | sed "s/'/'\\\\''/g")'"
  done
  ssh -o BatchMode=yes "$OCI" "mkdir -p '$ODST' '$OCI_TMP'"
  rsync -a --delete -e "ssh -o BatchMode=yes" \
    --exclude .git --exclude .venv --exclude .hypothesis --exclude .pytest_cache --exclude mutants \
    --exclude .claude --exclude __pycache__ "$OTOP/" "$OCI:$ODST/"
  ssh -o BatchMode=yes "$OCI" "sh '$GUARD' launch '$NAME' '$OCI_TMP' '$ODST' '$IMG' '$SUM' '$SLICE' '$MEM' '$N' '$GOLD' --$OARGS"
}

case "$HOSTKIND" in
  pod) [ "$OCI_MODE" = launch ] || { echo "pod_pytest: --wait and --status go with --host oci" >&2; exit 2; } ;;
  oci) oci_main "$@"; exit $? ;;
  *) echo "pod_pytest: --host must be pod or oci" >&2; exit 2 ;;
esac
# --- the pod (the default) ----------------------------------------------------------------------------------------
HOST=${BIOBOX_POD:-if2453@wilkcomp02.ccbb.utexas.edu}
CI=${BIOBOX_POD_CI:-/tmp/if2453/ci}
IMAGE=${BIOBOX_POD_IMAGE:-/stor/home/if2453/bio-box/images/bio-box-test_faec1f4.sif}
PYDEPS=${BIOBOX_POD_PYDEPS:-}
PEER_ENV=""
[ -z "${BIOBOX_PEER_MANIFEST:-}" ] || PEER_ENV="--env BIOBOX_PEER_MANIFEST=$BIOBOX_PEER_MANIFEST"
TOP=${BIOBOX_TREE:-$(git rev-parse --show-toplevel)}  # BIOBOX_TREE: test a tree other than the current directory's
DST="$CI/$NAME"
ARGS=""
for a in "$@"; do
  ARGS="$ARGS '$(printf %s "$a" | sed "s/'/'\\\\''/g")'"
done
ssh -o BatchMode=yes $JOPT "$HOST" "mkdir -p '$DST' /tmp/if2453/ci-tmp"
rsync -a --delete -e "ssh -o BatchMode=yes${JOPT:+ $JOPT}" \
  --exclude .git --exclude .venv --exclude .hypothesis --exclude .pytest_cache --exclude mutants \
  --exclude .claude --exclude __pycache__ "$TOP/" "$HOST:$DST/"

# /sys/fs/cgroup is bound read-only so that run-step and the search runner inside the image see
# the scope's memory cap (card C-07: inside the image the directory is otherwise empty).
run() {  # run <basetemp suffix> <pytest args string>
  ssh -o BatchMode=yes $JOPT "$HOST" "systemd-run --user --scope --quiet -p MemoryMax=32G -p MemorySwapMax=0 ionice -c 3 nice -n 19 \
    singularity exec --cleanenv --env PYTHONPATH=$DST/src${PYDEPS:+:$PYDEPS} $GOLDEN_ENV $PEER_ENV \
    --env OMP_NUM_THREADS=2 --bind /tmp/if2453 --bind /sys/fs/cgroup:/sys/fs/cgroup:ro --pwd '$DST' '$IMAGE' \
    python -m pytest -q -p no:cacheprovider --basetemp=/tmp/if2453/ci-tmp/$NAME-$1 $2"
}

if [ "$SHARDS" -le 1 ] || [ -n "$ARGS" ]; then
  run 0 "$ARGS"
  exit $?
fi

OUT=$(mktemp -d)
# Card C-103: the cut `ci` makes (scripts/test_shards.py, beside this script): by file, or balanced by the tree's
# durations file when it has one. It prints nothing for an empty shard.
for k in $(seq 0 $((SHARDS - 1))); do
  python3 "$(dirname "$0")/test_shards.py" --root "$TOP" --parts "$SHARDS" --part "$k" > "$OUT/files.$k"
done
PIDS=""
for k in $(seq 0 $((SHARDS - 1))); do
  [ -s "$OUT/files.$k" ] || continue
  ( set +e; run "$k" "$(cat "$OUT/files.$k")" > "$OUT/log.$k" 2>&1; echo $? > "$OUT/rc.$k" ) &
  PIDS="$PIDS $!"
done
for p in $PIDS; do
  wait "$p" || true
done
RC=0
for k in $(seq 0 $((SHARDS - 1))); do
  [ -f "$OUT/log.$k" ] || continue
  if [ "$(cat "$OUT/rc.$k")" != "0" ]; then
    RC=1
    echo "=== shard $k FAILED ==="
    tail -n 60 "$OUT/log.$k"
  else
    echo "shard $k: $(tail -n 1 "$OUT/log.$k")"
  fi
done
rm -rf "$OUT"
exit $RC
