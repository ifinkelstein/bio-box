#!/bin/sh
# Card B-86, design phase: second yielding measurement on wilkcomp02 (not part of the package).
#   systemd-run --user --unit=b86-yield2 --collect -p MemoryMax=4G sh /tmp/if2453/b86/run2.sh 3
# After B-86_yield_run.sh showed that a CPUWeight=1 or CPUWeight=idle background on the step's own CPUs slows a
# pyhmmer step far beyond 5%, this asks what a split of the CPUs (a quota or a partition, not a weight) can reach.
# The foreground step is the same (16 threads, pinned to S16 = CPUs 0-15, 16 distinct cores). Conditions:
#   A16  alone;
#   D16  background (16 threads, CPUWeight=idle) on 16 other cores (CPUs 16-31): no CPU shared, only caches and
#        memory bandwidth (the floor of any split);
#   T16  background (16 threads, CPUWeight=idle) on the SMT siblings of the step's cores (CPUs 56-71): no time
#        shared, but each core shared by two hardware threads;
#   Q16  background (16 threads, CPUWeight=idle) on the step's own CPUs 0-15, its slice held to CPUQuota=100%
#        (one CPU's worth), as a controller that leaves the backfill only what the build does not use would.
# And a diagnostic of why a weight does not protect a thread pool: the foreground as 16 independent one-thread
# processes (data_small: the first 175 HMMs each, the same proteins; the makespan is the slowest process's wall):
#   P16  alone on CPUs 0-15;  PI16  beside the CPUWeight=idle background on the same CPUs 0-15.
# At most 32 CPUs busy, under MemoryMax. A file /tmp/if2453/b86/STOP ends it between conditions.
set -u
D=/tmp/if2453/b86
SIF=/stor/home/if2453/bio-box/images/bio-box-test_faec1f4.sif
U=$(id -u)
CG=/sys/fs/cgroup/user.slice/user-$U.slice/user@$U.service/b86bg.slice
S16=0-15
REPS=${1:-3}
OUT=$D/results2.jsonl
LOG=$D/run2.log

stop_check() {
  if [ -e "$D/STOP" ]; then
    echo "STOP $(date -Is)" >>"$LOG"
    exit 0
  fi
}

fg() {  # cond
  stop_check
  echo "== $(date -Is) fg $1 rep $rep" >>"$LOG"
  top -b -n 1 -w 220 | head -22 >>"$LOG"
  systemd-run --user --scope --quiet -p MemoryMax=16G -p MemorySwapMax=0 nice -n 19 taskset -c "$S16" \
    singularity exec --cleanenv --bind /tmp/if2453 "$SIF" python "$D/bench.py" run \
    --hmms "$D/data/fg.hmm" --seqs "$D/data/seqs.fa" --cpus 16 --label "$1.r$rep" >>"$OUT" 2>>"$LOG"
}

fgp() {  # cond: 16 one-thread processes in one scope; each prints its own line
  stop_check
  echo "== $(date -Is) fgp $1 rep $rep" >>"$LOG"
  systemd-run --user --scope --quiet -p MemoryMax=32G -p MemorySwapMax=0 nice -n 19 taskset -c "$S16" \
    sh -c 'i=0; while [ $i -lt 16 ]; do singularity exec --cleanenv --bind /tmp/if2453 "$1" python "$2/bench.py" run --hmms "$2/data_small/fg.hmm" --seqs "$2/data_small/seqs.fa" --cpus 1 --label "$3.p$i" & i=$((i + 1)); done; wait' \
    sh "$SIF" "$D" "$1.r$rep" >>"$OUT" 2>>"$LOG"
}

bg_start() {  # cpuset quota cond
  stop_check
  systemctl --user set-property --runtime b86bg.slice CPUWeight=idle "CPUQuota=$2"
  systemd-run --user --unit=b86-bg --slice=b86bg.slice --collect --quiet -p MemoryMax=16G -p MemorySwapMax=0 \
    --nice=19 -p "StandardOutput=append:$D/bg2.jsonl" -p "StandardError=append:$LOG" taskset -c "$1" \
    singularity exec --cleanenv --bind /tmp/if2453 "$SIF" python "$D/bench.py" run \
    --hmms "$D/data/bg.hmm" --seqs "$D/data/seqs.fa" --cpus 16 --label "bg.$3.r$rep" --loop
  sleep 30
  echo "bg $3 r$rep cpus=$1 slice cpu.idle=$(cat "$CG/cpu.idle") cpu.max=$(cat "$CG/cpu.max") usage_usec=$(grep usage_usec "$CG/cpu.stat")" >>"$LOG"
}

bg_stop() {  # cond
  echo "bg $1 r$rep end usage_usec=$(grep usage_usec "$CG/cpu.stat")" >>"$LOG"
  systemctl --user stop b86-bg.service
  sleep 5
}

echo "start $(date -Is) reps $REPS" >>"$LOG"
rep=1
while [ "$rep" -le "$REPS" ]; do
  fg A16
  bg_start 16-31 "" D16; fg D16; bg_stop D16
  bg_start 56-71 "" T16; fg T16; bg_stop T16
  bg_start 0-15 100% Q16; fg Q16; bg_stop Q16
  fgp P16
  bg_start 0-15 "" PI16; fgp PI16; bg_stop PI16
  rep=$((rep + 1))
done
systemctl --user revert b86bg.slice >>"$LOG" 2>&1
echo "done $(date -Is)" >>"$LOG"
