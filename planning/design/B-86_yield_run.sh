#!/bin/sh
# Card B-86, design phase: the yielding measurement on wilkcomp02 (not part of the package).
#   systemd-run --user --unit=b86-yield --collect -p MemoryMax=4G sh /tmp/if2453/b86/run.sh 3
# A foreground "step" (B-86_yield_bench.py run, pyhmmer hmmsearch, 16 threads, a transient scope in app.slice at
# nice 19, as run-step opens one) is timed alone and beside a saturating background scan (16 threads, nice 19) in
# b86bg.slice, whose CPUWeight is set per condition. Both are pinned with taskset to the same CPUs so that they
# compete (on a 112-CPU host at 32 threads they would not): S16 = 16 logical CPUs on 16 distinct cores (time-slice
# competition only); S32 = the same 16 cores and their 16 SMT siblings (the backfill fills the siblings the step
# leaves, as it would on a saturated OCI host). Conditions, in order, each repetition:
#   A16 alone on S16; W16 bg CPUWeight=1; I16 bg CPUWeight=idle; N16 bg CPUWeight=100 (nice alone, today);
#   A32 alone on S32; W32 bg CPUWeight=1; I32 bg CPUWeight=idle.
# At most 32 CPUs busy (S32), under MemoryMax. A file /tmp/if2453/b86/STOP ends it between conditions.
# Data, made once before (in the test image, Pfam 38.2 from the pod's refdb bound at /refdb):
#   python bench.py prep --hmm-gz /refdb/pfam/38.2/Pfam-A.hmm.gz --seed-gz /refdb/pfam/38.2/Pfam-A.seed.gz \
#     --out /tmp/if2453/b86/data --n-hmm 2800 --n-seq 100000      (B-86_yield_run2.sh's P16 also --n-hmm 175 --out data_small)
# Summary: python3 -I B-86_yield_summary.py results.jsonl results2.jsonl
set -u
D=/tmp/if2453/b86
SIF=/stor/home/if2453/bio-box/images/bio-box-test_faec1f4.sif
U=$(id -u)
CG=/sys/fs/cgroup/user.slice/user-$U.slice/user@$U.service/b86bg.slice
S16=0-15
S32=0-15,56-71
REPS=${1:-3}
OUT=$D/results.jsonl
LOG=$D/run.log

stop_check() {
  if [ -e "$D/STOP" ]; then
    echo "STOP $(date -Is)" >>"$LOG"
    exit 0
  fi
}

fg() {  # cond cpuset
  stop_check
  echo "== $(date -Is) fg $1 rep $rep" >>"$LOG"
  top -b -n 1 -w 220 | head -22 >>"$LOG"
  systemd-run --user --scope --quiet -p MemoryMax=16G -p MemorySwapMax=0 nice -n 19 taskset -c "$2" \
    singularity exec --cleanenv --bind /tmp/if2453 "$SIF" python "$D/bench.py" run \
    --hmms "$D/data/fg.hmm" --seqs "$D/data/seqs.fa" --cpus 16 --label "$1.r$rep" >>"$OUT" 2>>"$LOG"
}

bg_start() {  # weight cpuset cond
  stop_check
  systemctl --user set-property --runtime b86bg.slice "CPUWeight=$1"
  systemd-run --user --unit=b86-bg --slice=b86bg.slice --collect --quiet -p MemoryMax=16G -p MemorySwapMax=0 \
    --nice=19 -p "StandardOutput=append:$D/bg.jsonl" -p "StandardError=append:$LOG" taskset -c "$2" \
    singularity exec --cleanenv --bind /tmp/if2453 "$SIF" python "$D/bench.py" run \
    --hmms "$D/data/bg.hmm" --seqs "$D/data/seqs.fa" --cpus 16 --label "bg.$3.r$rep" --loop
  sleep 30
  echo "bg $3 r$rep slice cpu.weight=$(cat "$CG/cpu.weight") cpu.idle=$(cat "$CG/cpu.idle") procs=$(wc -l <"$CG/b86-bg.service/cgroup.procs") usage_usec=$(grep usage_usec "$CG/cpu.stat")" >>"$LOG"
}

bg_stop() {  # cond
  echo "bg $1 r$rep end usage_usec=$(grep usage_usec "$CG/cpu.stat")" >>"$LOG"
  systemctl --user stop b86-bg.service
  sleep 5
}

echo "start $(date -Is) reps $REPS" >>"$LOG"
rep=1
while [ "$rep" -le "$REPS" ]; do
  fg A16 "$S16"
  bg_start 1 "$S16" W16;    fg W16 "$S16"; bg_stop W16
  bg_start idle "$S16" I16; fg I16 "$S16"; bg_stop I16
  bg_start 100 "$S16" N16;  fg N16 "$S16"; bg_stop N16
  fg A32 "$S32"
  bg_start 1 "$S32" W32;    fg W32 "$S32"; bg_stop W32
  bg_start idle "$S32" I32; fg I32 "$S32"; bg_stop I32
  rep=$((rep + 1))
done
systemctl --user revert b86bg.slice >>"$LOG" 2>&1
echo "done $(date -Is)" >>"$LOG"
