#!/bin/bash
# Card A-44: tower's side of a headless OCI release, generalised from tower_relay_r26121_v2.sh (r26.12.1; PI
# 2026-12-09: "1, 4, 5, then 2", item 5: relay sooner). Runs on tower as root, detached (setsid nohup), with the key
# that the instance authorises for tower (oracle-compute.md §3.2).
#
#   bash tower_relay.sh watch  OCI_IP RELEASE PIPE_DIR TRAIN_DIR STAGE...
#   bash tower_relay.sh attest OCI_IP RELEASE PIPE_DIR TO_PIPE_DIR
#
# watch (for example: watch 150.136.44.182 r26.12.2 /tmp/if2453/c46/pipeline_r26_12_2 /tmp/if2453/c46/train_r26_12_2
# O4 GV2 ... PHG2):
#  1. During the build, every POLL_S: one ssh call reads the pipeline's state and every listed stage's
#     <STAGES_HOME>/<stage>/backup.tsv (each login costs the instance a little CPU); each stage tar named there and not
#     yet verified here is pulled into root_backups/ (--ignore-existing, never over a file; a partial transfer waits in
#     --partial-dir, never under the tar's name) at --bwlimit BWLIMIT KB/s, one stream, so the instance's sshd and
#     rsync stay under half a CPU (measured 2026-12-08: about 0.4 CPU at 15 MB/s; run-step counts the account's
#     processes rounded to a whole CPU, so under 0.5 they cost the build no thread). Its sha256 is checked against
#     backup.tsv's and a verified line appended to root_backups/SHA256SUMS.<release>; a tar that differs is logged and
#     left for a person (it is not pulled or hashed again, and nothing is removed).
#  2. At RELAY_READY: the pipeline's relay.sha256 (every stage tar and the release tar); every tar not yet verified is
#     pulled with up to STREAMS streams and no limit (the build has ended) and checked against that list; then the
#     train's and the pipeline's records into oci_runs/ (no tmp/, rh/ or tree/); then, only if every tar is verified,
#     tower's sums are pushed to the instance (<PIPE_DIR>/tower/SHA256SUMS.<release>, which the next chain's gates read)
#     and RELAYED is written there. A FAILED pipeline is waited on (a person decides); nothing is lifted. The watch
#     gives up after WAIT_MAX_S without RELAY_READY.
# attest (for a release another relay brought, r26.12.1 by tower_relay_r26121_v2.sh): once <PIPE_DIR>/RELAYED is on
#   the instance, tower's root_backups/SHA256SUMS.<release> is pushed to <TO_PIPE_DIR>/tower/SHA256SUMS.<release>, the
#   file the r26.12.2 chain's gate "tower_verified" reads. Never over an existing file of other content.
#
# Files: on tower it writes only new tars in root_backups/ (and rsync's partial dir there), appends to
# root_backups/SHA256SUMS.<release>, and writes oci_runs/{train,pipeline}_<release>/ and its own RELAY_WORK; on the
# instance only <PIPE_DIR>/RELAYED and <PIPE_DIR or TO_PIPE_DIR>/tower/, each under a temporary name and mv -n.
# Nothing is deleted or overwritten. The main SHA256SUMS is left for the closeout.
#
# DRY_RUN=1 with DRY_REMOTE=<dir>: every ssh and rsync is written to RELAY_WORK/dryrun.log instead of run; what the
# instance would answer is read from <dir><path>; tars are checked as they lie in DST. A dry run refuses tower's DST.
set -uo pipefail

MODE=${1:-}
DST=${DST:-/mnt/user/research-bulk/bio-box}
DST_REAL=/mnt/user/research-bulk/bio-box
KEY=${SSH_KEY:-/root/.ssh/id_ed25519_oci}
BWLIMIT=${BWLIMIT:-12000}
STREAMS=${STREAMS:-3}
POLL_S=${POLL_S:-120}
WAIT_MAX_S=${WAIT_MAX_S:-604800}
STAGES_HOME=${STAGES_HOME:-/tmp/if2453/stages}
DRY_RUN=${DRY_RUN:-0}
DRY_REMOTE=${DRY_REMOTE:-}

usage() {
  echo "usage: tower_relay.sh watch OCI_IP RELEASE PIPE_DIR TRAIN_DIR STAGE... | attest OCI_IP RELEASE PIPE_DIR TO_PIPE_DIR" >&2
  exit 2
}
case "$MODE" in
  watch) [ $# -ge 6 ] || usage ;;
  attest) [ $# -eq 5 ] || usage ;;
  *) usage ;;
esac
IP=$2
REL=$3
PD=$4
[[ "$IP" =~ ^[0-9.]+$ ]] || usage
[[ "$REL" =~ ^r[0-9]+\.[0-9]+\.[0-9]+$ ]] || usage
for d in "$PD" "$5"; do [[ "$d" =~ ^/[A-Za-z0-9_./-]+$ ]] || usage; done
REL_US=${REL//./_}
OCI_HOST="ubuntu@$IP"
SSH_OCI=(ssh -i "$KEY" -o BatchMode=yes -o ServerAliveInterval=30 -o ConnectTimeout=30)
SUMS=$DST/root_backups/SHA256SUMS.$REL_US
WD=${RELAY_WORK:-/root/tower_relay_$REL_US}  # this script's own work directory
if [ "$DRY_RUN" = 1 ]; then
  { [ "$(realpath -m "$DST")" = "$DST_REAL" ] || [ -z "$DRY_REMOTE" ]; } && {
    echo "tower_relay: a dry run needs DRY_REMOTE and a DST other than $DST_REAL; nothing was done" >&2
    exit 2
  }
fi
mkdir -p "$WD" "$DST/root_backups" || exit 1
DRYLOG=$WD/dryrun.log

log() { echo "== $(date -u +%FT%TZ) $*"; }
dry() { [ "$DRY_RUN" = 1 ]; }
ssh_oci() {  # CMD: one command on the instance
  if dry; then
    echo "ssh $OCI_HOST $1" >> "$DRYLOG"
    return 0
  fi
  "${SSH_OCI[@]}" "$OCI_HOST" "$1"
}
r_cat() {  # PATH: an instance file on stdout
  if dry; then
    echo "ssh $OCI_HOST cat $1" >> "$DRYLOG"
    cat "$DRY_REMOTE$1" 2> /dev/null
    return
  fi
  "${SSH_OCI[@]}" "$OCI_HOST" "cat '$1'"
}
r_test() {  # PATH: 0 when it exists on the instance
  if dry; then
    echo "ssh $OCI_HOST test -e $1" >> "$DRYLOG"
    [ -e "$DRY_REMOTE$1" ]
    return
  fi
  "${SSH_OCI[@]}" "$OCI_HOST" "test -e '$1'"
}
r_put() {  # LOCAL REMOTE: a new instance file (temporary name, mv -n); 0 also when one of the same content is there
  local dir
  dir=$(dirname "$2")
  if dry; then
    echo "ssh $OCI_HOST put $1 -> $2" >> "$DRYLOG"
    return 0
  fi
  if r_test "$2"; then
    r_cat "$2" | cmp -s - "$1" && return 0
    log "FAILED: $2 exists on the instance with other content; not replaced"
    return 1
  fi
  "${SSH_OCI[@]}" "$OCI_HOST" "mkdir -p '$dir' && cat > '$2.tmp.relay' && mv -n '$2.tmp.relay' '$2' && test ! -e '$2.tmp.relay'" < "$1"
}
r_status() {  # the pipeline's state, FAILED and RELAY_READY, in one call
  if dry; then
    echo "ssh $OCI_HOST status $PD" >> "$DRYLOG"
    cat "$DRY_REMOTE$PD/state" 2> /dev/null
    [ -e "$DRY_REMOTE$PD/FAILED" ] && echo "FAILED: $(cat "$DRY_REMOTE$PD/FAILED")"
    [ -e "$DRY_REMOTE$PD/RELAY_READY" ] && echo RELAY_READY
    return 0
  fi
  "${SSH_OCI[@]}" "$OCI_HOST" "cat '$PD/state' 2> /dev/null; test -e '$PD/FAILED' && echo FAILED: \$(cat '$PD/FAILED'); test -e '$PD/RELAY_READY' && echo RELAY_READY; true"
}
r_backups() {  # every listed stage's backup.tsv, in one call
  local s
  if dry; then
    echo "ssh $OCI_HOST backups $*" >> "$DRYLOG"
    for s in "$@"; do cat "$DRY_REMOTE$STAGES_HOME/${s,,}/backup.tsv" 2> /dev/null; done
    return 0
  fi
  "${SSH_OCI[@]}" "$OCI_HOST" "for s in ${*,,}; do test -f $STAGES_HOME/\$s/backup.tsv && cat $STAGES_HOME/\$s/backup.tsv; done; true"
}
pull() {  # SRC DSTDIR [rsync options]: one rsync from the instance
  local src=$1 dst=$2
  shift 2
  if dry; then
    echo "rsync -a $* $OCI_HOST:$src $dst" >> "$DRYLOG"
    return 0
  fi
  rsync -a "$@" -e "${SSH_OCI[*]}" "$OCI_HOST:$src" "$dst"
}

have() { [ -f "$SUMS" ] && awk -v f="$1" '$2 == f {found = 1} END {exit !found}' "$SUMS"; }
bad() { [ -f "$WD/differs.list" ] && grep -qxF "$1" "$WD/differs.list"; }

pull_one() {  # PATH SUM BW (KB/s, 0: none): one tar into root_backups/, checked, its line appended
  local path=$1 sum=$2 bw=$3 f got opts=(--ignore-existing --partial-dir=.relay-partial)
  f=$(basename "$path")
  have "$f" && return 0
  bad "$f" && return 1
  [ "$bw" = 0 ] || opts+=(--bwlimit="$bw")
  pull "$path" "$DST/root_backups/" "${opts[@]}" || { log "FAILED: rsync $f"; return 1; }
  [ -f "$DST/root_backups/$f" ] || { log "FAILED: $f not on tower after rsync"; return 1; }
  got=$(sha256sum "$DST/root_backups/$f" | cut -c1-64)
  if [ "$got" = "$sum" ]; then
    printf '%s  %s\n' "$sum" "$f" >> "$SUMS"  # one short O_APPEND write: whole lines also from parallel streams
    log "ok $f $sum"
  else
    echo "$f" >> "$WD/differs.list"
    log "FAILED: sha256 $f: $got, want $sum (left as it is for a person; not pulled again)"
    return 1
  fi
}

if [ "$MODE" = attest ]; then
  TO=$5
  local_sums=$DST/root_backups/SHA256SUMS.$REL_US
  [ -s "$local_sums" ] || { log "REFUSED: no $local_sums on tower"; exit 1; }
  r_test "$PD/RELAYED" || { log "REFUSED: no $PD/RELAYED on the instance: $REL's relay has not ended"; exit 1; }
  r_put "$local_sums" "$TO/tower/SHA256SUMS.$REL_US" || exit 1
  log "DONE: tower's verified sums of $REL ($(wc -l < "$local_sums") tars) at $TO/tower/SHA256SUMS.$REL_US on the instance"
  exit 0
fi

TRAIN=$5
shift 5
STAGES=("$@")
touch "$SUMS"
log "watching $OCI_HOST:$PD for $REL (${#STAGES[@]} stages; tars as they are written at --bwlimit $BWLIMIT)"
t0=$(date +%s)
last=""
while :; do
  state=$(r_status 2>&1)
  [ "$state" != "$last" ] && log "pipeline: $(echo "$state" | tr '\n' ' ')"
  last=$state
  case "$state" in *RELAY_READY*) break ;; esac
  # a FAILED pipeline is waited on (a person decides); the stage tars already written are still pulled
  r_backups "${STAGES[@]}" > "$WD/backups.tsv" 2> /dev/null
  while IFS=$'\t' read -r path _ sum _; do
    [ -n "$path" ] || continue
    pull_one "$path" "$sum" "$BWLIMIT"
  done < "$WD/backups.tsv"
  if [ $(( $(date +%s) - t0 )) -ge "$WAIT_MAX_S" ]; then
    log "GAVE UP: no RELAY_READY after $WAIT_MAX_S s; the tars verified so far are in $SUMS"
    exit 1
  fi
  sleep "$POLL_S"
done

log "relay: RELAY_READY; pulling what is left with up to $STREAMS streams"
r_cat "$PD/relay.sha256" > "$WD/relay.sha256" || { log "FAILED: could not read relay.sha256"; exit 1; }
[ -s "$WD/relay.sha256" ] || { log "FAILED: relay.sha256 is empty"; exit 1; }
fail=0
running=0
while read -r sum path; do
  pull_one "$path" "$sum" 0 &
  running=$((running + 1))
  if [ "$running" -ge "$STREAMS" ]; then wait -n || fail=1; running=$((running - 1)); fi
done < "$WD/relay.sha256"
while [ "$running" -gt 0 ]; do wait -n || fail=1; running=$((running - 1)); done
while read -r sum path; do
  have "$(basename "$path")" || { log "FAILED: $(basename "$path") not verified on tower"; fail=1; }
done < "$WD/relay.sha256"

log "relay: the train's and the pipeline's records"
mkdir -p "$DST/oci_runs"
pull "$TRAIN/" "$DST/oci_runs/train_$REL_US/" --exclude tmp/ --exclude rh/ || { log "FAILED: train records"; fail=1; }
pull "$PD/" "$DST/oci_runs/pipeline_$REL_US/" --exclude tree/ || { log "FAILED: pipeline records"; fail=1; }

if [ "$fail" = 0 ]; then
  r_put "$SUMS" "$PD/tower/SHA256SUMS.$REL_US" || fail=1
fi
if [ "$fail" = 0 ]; then
  date -u +%FT%TZ > "$WD/RELAYED"
  r_put "$WD/RELAYED" "$PD/RELAYED" \
    && log "DONE: every tar on tower with its sha256; RELAYED written on the instance; terminate it (oracle-compute.md §7 step 4)" \
    && exit 0
  log "FAILED: could not write $PD/RELAYED"
fi
log "DONE WITH FAILURES: read this log; the instance keeps its files"
exit 1
