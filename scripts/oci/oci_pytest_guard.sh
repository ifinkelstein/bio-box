#!/bin/sh
# Card C-102 (DEC-114): the OCI instance's side of `scripts/pod_pytest.sh --host oci`, run from the tree that script
# mirrors there. Tests run on the instance only when they do not compete with a build: a build always has the cores.
#
#   oci_pytest_guard.sh check
#       exit 0 and a line: tests may start (no build unit active, or its live step has one thread); exit 3 and one
#       line on stderr: a build unit runs a step of more than one thread, or systemd gives no answer.
#   oci_pytest_guard.sh launch NAME TMP DST IMAGE SHA256 SLICE MEM SHARDS GOLDEN -- [pytest args...]
#       refuses with exit 2 while a unit of an earlier run of NAME is active, with exit 4 unless IMAGE's sha256 is
#       SHA256, with exit 3 as `check` does; else starts one unit biobox-pytest-NAME in SLICE (MemoryMax=MEM for all
#       its shards together, no swap, CPUWeight=idle; the slice itself is left as it is, since other work shares it)
#       that runs SHARDS shards at once (0: the instance's threads over 2, at most 32; one with pytest args), each
#       `sh TMP/NAME-<k>/run.sh` (pytest in IMAGE from DST, output in TMP/NAME-<k>/out.log, exit status in
#       TMP/NAME-<k>/rc; GOLDEN: BIOBOX_GOLDEN_DIR, or -), lists the shards and their unit in TMP/NAME.units, starts
#       the watcher unit biobox-pytest-NAME-guard (`watch`), prints the unit names and returns.
#   oci_pytest_guard.sh poll NAME TMP
#       while a build unit runs a step of more than one thread (or systemd gives no answer), freezes NAME's active
#       shard units (`systemctl --user freeze`); otherwise thaws the frozen ones. Each change is a line in
#       TMP/NAME.guard.log. A frozen shard keeps its memory and loses no work; its tests' clocks run on.
#   oci_pytest_guard.sh watch NAME TMP [EVERY]
#       `poll` every EVERY s (default 5) until no shard unit of NAME is active (at most GUARD_WATCH_MAX_S, default
#       172800). The watcher unit runs it, so the laptop may sleep.
#   oci_pytest_guard.sh status NAME TMP
#       a line per shard: its summary line, `running` (and `frozen`), or the last 60 lines of a failed one; exit 0 when
#       every shard ended with exit 0, 1 when one did not, 75 while one runs.
#
# Build units: the names scripts/stress/build_stage_pod/stage_driver.sh and release_train.sh start: their lock lists,
# `<stage>-<n>` of every conf in that directory's stages/ and stages/templates/ (lower case), and a stage's
# rehearsal `<stage>-rh-<n>`; and the instance's release pipelines and chains (oci-*-pipeline, oci-*-chain,
# oci-*-train*, scripts/oci). A unit's processes: the account's processes whose cgroup path names the unit, and their
# descendants (a step's scope elsewhere stays linked by its parent). A process's threads: BIOBOX_THREADS in its
# environment, which run-step gives every step it runs (`runstep.run_step`), or the largest `--threads`, `--cpus`,
# `--cpu`, `--workers` or `--jobs` of its argv unless the argv is build-stage's (whose --threads its steps share): the
# train's worked examples and the chain's own steps have no run-step. The step's name from `--step`, BIOBOX_STAGING,
# or the argv's command words. Other users' processes are not read.
# GUARD_PROC: a directory in place of /proc (tests). GUARD_PYTHON: the host's python (default python3).
set -eu
HERE=$(cd "$(dirname "$0")" && pwd -P)
SELF="$HERE/$(basename "$0")"
CONFS="$HERE/../stress/build_stage_pod/stages"
PROC=${GUARD_PROC:-/proc}
PY=${GUARD_PYTHON:-python3}

usage() {
  sed -n '4,25p' "$SELF" >&2
  exit 2
}

say() {  # LOG LINE...: a dated line in LOG, and on stdout
  sl=$1
  shift
  printf '%s %s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$*" | tee -a "$sl"
}

q() {  # VALUE: VALUE between single quotes for sh
  printf "'%s'" "$(printf %s "$1" | sed "s/'/'\\\\''/g")"
}

checkname() {
  case "$1" in
    ''|-*|*[!A-Za-z0-9._-]*) echo "oci_pytest_guard: bad name '$1' (letters, digits and . _ - only)" >&2; exit 2 ;;
  esac
}

wide() {  # one line about the build units; exit 0: a live step of more than one thread; 1: none; 2: no answer
  if ! listed=$(systemctl --user list-units --type=service --state=active,activating,deactivating,reloading \
      --no-legend --plain 2>&1 < /dev/null); then
    echo "systemd gives no answer about the units: $(printf '%s' "$listed" | head -n 1)"
    return 2
  fi
  UNITS=$listed "$PY" -I - "$PROC" "$CONFS" <<'PY'
import fnmatch
import glob
import os
import re
import sys

proc, confs = sys.argv[1], sys.argv[2]
try:
    # release_train.sh build_units and stage_driver.sh lock_patterns (c46-*: the train's rel, pack, admit and worked
    # example units), the instance's release pipelines and chains (scripts/oci/r26122_pipeline.sh: their own steps,
    # such as ownership's readers, run in the unit or in a scope it starts), then every stage conf and its rehearsal
    pats = ["r50-*", "c24-*", "c25-*", "c26-*", "c33-*", "c34-*", "c35-*", "c46-*", "c47-c5-*", "c48c-*", "b47-*",
            "oci-*-pipeline*", "oci-*-chain*", "oci-*-train*"]
    for f in sorted(glob.glob(os.path.join(confs, "*.conf")) + glob.glob(os.path.join(confs, "templates", "*.conf"))):
        s = os.path.basename(f)[: -len(".conf")]
        if re.fullmatch(r"[A-Z][A-Za-z0-9]{0,15}", s):
            pats += [s.lower() + "-[0-9]*", s.lower() + "-rh-[0-9]*"]
    units = sorted({w[0] for w in (ln.split() for ln in os.environ.get("UNITS", "").splitlines())
                    if w and any(fnmatch.fnmatchcase(w[0], p) for p in pats)})
    if not units:
        print("no build unit active")
        sys.exit(1)
    uid = os.getuid()

    def read(pid: str, name: str) -> bytes:
        try:
            with open(os.path.join(proc, pid, name), "rb") as fh:
                return fh.read()
        except OSError:
            return b""

    owner: dict[str, str] = {}
    parent: dict[str, str] = {}
    for pid in os.listdir(proc):
        if not pid.isdigit():
            continue
        try:
            if os.stat(os.path.join(proc, pid)).st_uid != uid:
                continue
        except OSError:
            continue
        m = re.search(rb"^PPid:\s*(\d+)", read(pid, "status"), re.M)
        parent[pid] = m.group(1).decode() if m else "0"
        for line in read(pid, "cgroup").decode(errors="replace").splitlines():
            parts = line.split(":", 2)[-1].split("/")
            hit = [u for u in units if u in parts]
            if hit:
                owner[pid] = hit[0]
    grew = True
    while grew:
        grew = False
        for pid, pp in parent.items():
            if pid not in owner and pp in owner:
                owner[pid] = owner[pp]
                grew = True
    flags = ("--threads", "--cpus", "--cpu", "--workers", "--jobs")

    def flagged(argv: list[str]) -> int:
        """The largest thread count an argv asks for: `--threads N`, `--cpus N`, `--cpu N`, `--workers N`, `--jobs N`
        (or `=N`)."""
        n = 0
        for i, a in enumerate(argv):
            for f in flags:
                v = argv[i + 1] if a == f and i + 1 < len(argv) else a[len(f) + 1:] if a.startswith(f + "=") else ""
                if v.isdigit():
                    n = max(n, int(v))
        return n

    def named(argv: list[str]) -> str:
        """A step's name from an argv: run-step's --step; the words after biobox.cli (`search hmm`), or after the
        script (`ownership`), up to the first option; else the program."""
        if "--step" in argv[:-1]:
            return argv[argv.index("--step") + 1]
        for i, a in enumerate(argv):
            if a == "biobox.cli" or (i > 0 and a.endswith((".py", ".sh"))):
                words = []
                for w in argv[i + 1:]:
                    if w.startswith("-") or len(words) == 2:
                        break
                    words.append(w)
                if words:
                    return " ".join(words)
        return os.path.basename(argv[0]) if argv and argv[0] else "?"

    best = None
    for pid in sorted(owner, key=int):
        argv = [a.decode(errors="replace") for a in read(pid, "cmdline").split(b"\0")]
        if argv and argv[-1] == "":
            argv.pop()
        env = [e.decode(errors="replace") for e in read(pid, "environ").split(b"\0")]
        n, step = 0, "?"
        # A process's threads from its argv, except build-stage's own (its --threads is the allowance its steps share;
        # each step run-step starts states its own threads in BIOBOX_THREADS). Release train examples and the chain's
        # own steps have no run-step: their --threads, --cpus, --workers or --jobs is the step's width.
        if "build-stage" not in argv:
            n = flagged(argv)
            if n:
                step = named(argv)
        for e in env:
            if e.startswith("BIOBOX_THREADS=") and e[len("BIOBOX_THREADS="):].isdigit():
                n = max(n, int(e[len("BIOBOX_THREADS="):]))
            elif e.startswith("BIOBOX_STAGING="):
                step = os.path.basename(e[len("BIOBOX_STAGING="):].rstrip("/")) or step
        if n and (best is None or n > best[0]):
            best = (n, owner[pid], step, pid)
    if best is not None and best[0] > 1:
        print(f"build unit {best[1]} runs step {best[2]} with {best[0]} threads (pid {best[3]})")
        sys.exit(0)
    live = f"live step {best[2]} of {best[1]} with 1 thread" if best else "no live step"
    print(f"build unit(s) {' '.join(units)} active, {live}")
    sys.exit(1)
except SystemExit:
    raise
except Exception as e:  # never "no wide step" on an error
    print(f"could not read the processes: {e!r}")
    sys.exit(2)
PY
}

cmd_check() {
  crc=0
  cwhy=$(wide) || crc=$?
  case $crc in
    1) echo "oci_pytest_guard: tests may start: $cwhy"; return 0 ;;
    0) echo "oci_pytest_guard: refused: $cwhy; tests start when no build unit is active or its step has one thread" >&2
       return 3 ;;
    *) echo "oci_pytest_guard: refused: $cwhy" >&2; return 3 ;;
  esac
}

active_shards() {  # NAME TMP: the unit names of NAME's shards that are active, each once
  [ -f "$2/$1.units" ] || return 0
  for au in $(sed 's/^[0-9]* //' "$2/$1.units" | sort -u); do
    if systemctl --user is-active --quiet "$au" > /dev/null 2>&1 < /dev/null; then echo "$au"; fi
  done
}

cmd_poll() {  # NAME TMP
  plog="$2/$1.guard.log"
  pshards=$(active_shards "$1" "$2")
  [ -n "$pshards" ] || return 0
  prc=0
  pwhy=$(wide) || prc=$?
  for pu in $pshards; do
    pstate=$(systemctl --user show -p FreezerState --value "$pu" 2> /dev/null < /dev/null) || pstate=unknown
    if [ "$prc" != 1 ]; then  # a wide step, or no answer: the build has the cores
      case $pstate in
        frozen|freezing) ;;
        *) if systemctl --user freeze "$pu" < /dev/null; then say "$plog" "froze $pu: $pwhy"
           else say "$plog" "could not freeze $pu: $pwhy"; fi ;;
      esac
    else
      case $pstate in
        frozen|freezing)
          if systemctl --user thaw "$pu" < /dev/null; then say "$plog" "thawed $pu: $pwhy"
          else say "$plog" "could not thaw $pu: $pwhy"; fi ;;
      esac
    fi
  done
}

cmd_watch() {  # NAME TMP [EVERY]
  wevery=${3:-5}
  wmax=${GUARD_WATCH_MAX_S:-172800}
  wt0=$(date +%s)
  while :; do
    cmd_poll "$1" "$2" > /dev/null || true
    [ -n "$(active_shards "$1" "$2")" ] || return 0
    if [ $(($(date +%s) - wt0)) -ge "$wmax" ]; then
      say "$2/$1.guard.log" "watch: gave up after $wmax s with shards still active" > /dev/null
      return 1
    fi
    sleep "$wevery"
  done
}

cmd_status() {  # NAME TMP
  [ -f "$2/$1.units" ] || { echo "oci_pytest_guard: no run of $1 under $2" >&2; return 2; }
  srunning=0
  sfailed=0
  while read -r sk su; do
    sd="$2/$1-$sk"
    slast=$(sed '/^[[:space:]]*$/d' "$sd/out.log" 2> /dev/null | tail -n 1)
    # a shard's exit status first: the shards share their unit, which runs on while one has ended
    if [ -f "$sd/rc" ] && [ "$(cat "$sd/rc")" = 0 ]; then
      echo "shard $sk: $slast"
    elif [ -f "$sd/rc" ]; then
      sfailed=1
      echo "=== shard $sk FAILED ==="
      tail -n 60 "$sd/out.log" 2> /dev/null || true
    elif systemctl --user is-active --quiet "$su" > /dev/null 2>&1 < /dev/null; then
      sstate=$(systemctl --user show -p FreezerState --value "$su" 2> /dev/null < /dev/null) || sstate=""
      if [ "$sstate" = frozen ]; then echo "shard $sk ($su): running, frozen"; else echo "shard $sk ($su): running"; fi
      srunning=$((srunning + 1))
    else
      sfailed=1
      echo "shard $sk: ended without an exit status (stopped or killed): $slast"
    fi
  done < "$2/$1.units"
  [ "$srunning" = 0 ] || return 75
  [ "$sfailed" = 0 ] || return 1
  return 0
}

cmd_launch() {  # NAME TMP DST IMAGE SHA256 SLICE MEM SHARDS GOLDEN -- [pytest args...]
  [ $# -ge 9 ] || usage
  name=$1 tmp=$2 dst=$3 image=$4 sum=$5 slice=$6 mem=$7 n=$8 gold=$9
  shift 9
  if [ "${1:-}" = -- ]; then shift; fi
  checkname "$name"
  if [ -f "$tmp/$name.units" ]; then
    for u in $(sed 's/^[0-9]* //' "$tmp/$name.units") "biobox-pytest-$name-guard.service"; do
      if systemctl --user is-active --quiet "$u" > /dev/null 2>&1 < /dev/null; then
        echo "oci_pytest_guard: refused: $u of an earlier run of $name is still active (pod_pytest.sh --host oci --wait $name, or systemctl --user stop it)" >&2
        return 2
      fi
    done
  fi
  if [ ! -f "$image" ]; then
    echo "oci_pytest_guard: refused: no test image at $image (oracle-compute.md §9 says how it gets there)" >&2
    return 4
  fi
  got=$(sha256sum "$image" | cut -d ' ' -f 1)
  if [ "$got" != "$sum" ]; then
    echo "oci_pytest_guard: refused: $image has sha256 $got, not the recorded $sum (oracle-compute.md §9)" >&2
    return 4
  fi
  lrc=0
  cmd_check || lrc=$?
  [ "$lrc" = 0 ] || return "$lrc"
  if [ $# -gt 0 ]; then
    n=1
  elif [ "$n" = 0 ]; then
    n=$(($(nproc) / 2))
    [ "$n" -le 32 ] || n=32
    [ "$n" -ge 1 ] || n=1
  fi
  mkdir -p "$tmp"
  k=0
  while [ "$k" -lt "$n" ]; do
    d="$tmp/$name-$k"
    mkdir -p "$d"
    rm -f "$d/out.log" "$d/rc" "$d/run.sh" "$d/args"
    : > "$d/args"
    k=$((k + 1))
  done
  if [ $# -gt 0 ]; then
    for a in "$@"; do printf ' %s' "$(q "$a")" >> "$tmp/$name-0/args"; done
  else
    (cd "$dst" && find tests -name 'test_*.py' | LC_ALL=C sort) > "$tmp/$name.files"
    i=0
    while read -r f; do
      printf ' %s' "$(q "$f")" >> "$tmp/$name-$((i % n))/args"
      i=$((i + 1))
    done < "$tmp/$name.files"
  fi
  genv=""
  [ "$gold" = - ] || genv=" --env $(q "BIOBOX_GOLDEN_DIR=$gold")"
  : > "$tmp/$name.units"
  u="biobox-pytest-$name"
  top="$tmp/$name.run.sh"
  {
    printf '%s\n' "#!/bin/sh"
    printf '%s\n' "# every shard of $name at once, in unit $u: written by scripts/oci/oci_pytest_guard.sh launch (card C-102)"
  } > "$top"
  k=0
  while [ "$k" -lt "$n" ]; do
    d="$tmp/$name-$k"
    if [ -s "$d/args" ]; then
      {  # printf, not echo: dash's echo would read the backslashes of a quoted argument
        printf '%s\n' "#!/bin/sh"
        printf '%s\n' "# shard $k of $name, written by scripts/oci/oci_pytest_guard.sh launch (card C-102)"
        printf '%s\n' "cd $(q "$dst") || exit 1"
        printf '%s %s %s %s\n' \
          "ionice -c 3 nice -n 19 singularity exec --cleanenv --env PYTHONPATH=$(q "$dst/src")$genv" \
          "--env OMP_NUM_THREADS=2 --bind /tmp/if2453 --bind /sys/fs/cgroup:/sys/fs/cgroup:ro --pwd $(q "$dst")" \
          "$(q "$image") python -m pytest -q -p no:cacheprovider $(q "--basetemp=$d/bt")$(cat "$d/args")" \
          "> $(q "$d/out.log") 2>&1"
        printf '%s\n' "echo \$? > $(q "$d/rc")"
      } > "$d/run.sh"
      printf '%s &\n' "sh $(q "$d/run.sh")" >> "$top"
      echo "$k $u.service" >> "$tmp/$name.units"
    fi
    k=$((k + 1))
  done
  [ -s "$tmp/$name.units" ] || { echo "oci_pytest_guard: no test files under $dst/tests" >&2; return 2; }
  printf '%s\n' "wait" >> "$top"
  # One unit for every shard, so that its MemoryMax bounds them together. The slice is not changed: other work
  # shares it (DEC-120's staging units, each with its own MemoryMax), and a cap on the slice would cap them too.
  systemd-run --user --unit="$u" --collect --quiet --slice="$slice" -p "MemoryMax=$mem" -p MemorySwapMax=0 \
    -p CPUWeight=idle -p OOMScoreAdjust=1000 -p IOSchedulingClass=idle sh "$top" < /dev/null
  echo "launched $u.service: $(wc -l < "$tmp/$name.units") shards in $mem, output in $tmp/$name-<k>/out.log"
  systemd-run --user --unit="biobox-pytest-$name-guard" --collect --quiet --slice="$slice" -p MemoryMax=256M \
    -p CPUWeight=idle nice -n 19 sh "$SELF" watch "$name" "$tmp" < /dev/null
  echo "launched biobox-pytest-$name-guard.service (freezes the shards while a wide build step runs: $tmp/$name.guard.log)"
  echo "then: scripts/pod_pytest.sh --host oci --wait $name (or --status $name)"
}

[ $# -gt 0 ] || usage
cmd=$1
shift
case "$cmd" in
  check) [ $# -eq 0 ] || usage; cmd_check ;;
  launch) cmd_launch "$@" ;;
  poll) [ $# -eq 2 ] || usage; checkname "$1"; cmd_poll "$1" "$2" ;;
  watch) [ $# -ge 2 ] || usage; checkname "$1"; cmd_watch "$@" ;;
  status) [ $# -eq 2 ] || usage; checkname "$1"; cmd_status "$1" "$2" ;;
  *) usage ;;
esac
