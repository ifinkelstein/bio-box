#!/bin/bash
# Where does a release-scale single-model `search hmm` spend its time? (card W-52, read-only)
#
# Runs the TniQ search of the CRISPR-Cas example once through scripts/pod_run.sh (the same unit, image, binds and
# arguments as examples/crispr_cas_neighbourhoods/run.sh, but with a unit memory cap and `--mem-gb` of its own) while
# a sampler on the host records, every SAMPLE_S seconds: the unit's cgroup (memory.current, memory.stat anon and file
# pages, memory.events, memory.pressure, cpu.stat with throttling), every process of the unit (state, CPU ticks,
# /proc/<pid>/io), every thread of the multi-threaded ones, the files of the run's work and output directories (size,
# mtime), and the disk the work directory lives on (/proc/diskstats) and the load. `report` turns the samples into
# a timeline and a table by phase. Nothing is written under the data root, the pack, or /stor; the only writes are
# under OUT (scratch). Run it ON THE POD HOST. py-spy is not in the image (checked 2026-12-03) and the kernel's
# ptrace_scope is 1, so there are no stack dumps: per-thread CPU and state stand in for them.
#
#   env TREE=/tmp/if2453/ci/rel1202a ROOT=/tmp/if2453/r10/root RELEASE=r26.11.4 \
#       IMAGE=/stor/home/if2453/bio-box/images/bio-box_faec1f4.sif DIGEST=sha256:d67300aa... \
#       HMM=/path/TniQ.hmm W=/tmp/if2453/w52 \
#     systemd-run --user --unit=w52-drv-a --collect --same-dir --setenv=TREE --setenv=ROOT ... \
#       bash search_phase_profile.sh run LABEL UNIT_MEM SEARCH_MEM_GB
#   bash search_phase_profile.sh report W/LABEL        # prints the report again from the samples
#
#   bash search_phase_profile.sh reader SHARD          # one shard: the reader alone on 1 CPU, then engine.search on it at each
#                                                      # of READER_THREADS (default "1 4 16"); needs TREE, IMAGE, ROOT, HMM, BIND
#
# run LABEL UNIT_MEM SEARCH_MEM_GB: e.g. `run mem64 64G 62` (the example's caps), `run mem128 128G 124` (twice).
# Required env for run: TREE (code checkout, also the image's PYTHONPATH), ROOT (data root, bound read-only),
# RELEASE, IMAGE, DIGEST, HMM (a one-model HMMER3 file with a GA line). Optional: PROFILE ($TREE/profiles/wilkcomp02.yaml),
# W (/tmp/if2453/w52), THREADS (16), SAMPLE_S (10), BIND (/tmp/if2453), CAP (the account's thread cap; launch.sh's
# `cap`), POSITIVE (the example's TniQ control), EVICT (1: drop the pack's shards from the page cache first, so that
# every run starts cold; 0: leave it), WAIT_S (the longest wait for the run, default 21600).
set -euo pipefail

die() { echo "search_phase_profile: $*" >&2; exit 2; }

mode=${1:-}
case "$mode" in run | report | reader) shift ;; *) die "usage: $0 run LABEL UNIT_MEM SEARCH_MEM_GB | report DIR | reader SHARD" ;; esac

SAMPLER=$(mktemp)
REPORT=$(mktemp)
trap 'rm -f "$SAMPLER" "$REPORT"' EXIT
cat > "$SAMPLER" <<'PY'
import os, sys, time, glob, subprocess

out, unit, interval, disk_path, marker = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4], sys.argv[5]


def rd(p):
    try:
        with open(p) as f:
            return f.read()
    except OSError:
        return ""


def kv(text):
    d = {}
    for line in text.splitlines():
        p = line.split()
        if len(p) >= 2:
            try:
                d[p[0]] = int(p[1])
            except ValueError:
                pass
    return d


def cgroup_dir():
    for _ in range(120):
        r = subprocess.run(["systemctl", "--user", "show", unit, "-p", "ControlGroup", "--value"], capture_output=True, text=True)
        cg = r.stdout.strip()
        if cg and os.path.isdir("/sys/fs/cgroup" + cg):
            return "/sys/fs/cgroup" + cg
        time.sleep(1)
    return None


def diskstat_names():
    st = os.stat(disk_path)
    link = os.path.realpath("/sys/dev/block/%d:%d" % (os.major(st.st_dev), os.minor(st.st_dev)))
    return {os.path.basename(link), os.path.basename(os.path.dirname(link))}


names = diskstat_names()
cg = cgroup_dir()
f_cg = open(os.path.join(out, "cg.tsv"), "w")
f_pr = open(os.path.join(out, "procs.tsv"), "w")
f_th = open(os.path.join(out, "threads.tsv"), "w")
f_fl = open(os.path.join(out, "files.tsv"), "w")
f_dk = open(os.path.join(out, "disk.tsv"), "w")
f_cg.write("ts\tmem_current\tanon\tfile\tactive_file\tinactive_file\tfile_dirty\tfile_writeback\tpgmajfault\tpgscan\tpgsteal\t"
           "refault_file\tev_high\tev_max\tev_oom\tev_oom_kill\tpsi_some_total_us\tpsi_full_total_us\tcpu_usage_us\tcpu_user_us\t"
           "cpu_system_us\tnr_throttled\tthrottled_us\tmem_peak\tloadavg1\n")
f_pr.write("ts\tpid\tppid\tstate\tutime\tstime\tnlwp\trss_pages\trchar\twchar\tread_bytes\twrite_bytes\tcmd\n")
f_th.write("ts\tpid\ttid\tcomm\tstate\tutime\tstime\n")
f_fl.write("ts\tpath\tsize\tmtime\n")
f_dk.write("ts\tdev\treads\tsectors_read\tms_reading\twrites\tsectors_written\tms_writing\tio_in_progress\tms_io\n")
seen = {}


def sample(ts):
    if cg:
        st = kv(rd(cg + "/memory.stat"))
        ev = kv(rd(cg + "/memory.events"))
        cpu = kv(rd(cg + "/cpu.stat"))
        pr = rd(cg + "/memory.pressure").splitlines()
        some = full = 0
        for line in pr:
            tot = [x.split("=")[1] for x in line.split() if x.startswith("total=")]
            if line.startswith("some") and tot:
                some = int(tot[0])
            if line.startswith("full") and tot:
                full = int(tot[0])
        cur = rd(cg + "/memory.current").strip() or "0"
        peak = rd(cg + "/memory.peak").strip() or "0"
        f_cg.write("\t".join(str(x) for x in (
            ts, cur, st.get("anon", 0), st.get("file", 0), st.get("active_file", 0), st.get("inactive_file", 0),
            st.get("file_dirty", 0), st.get("file_writeback", 0), st.get("pgmajfault", 0), st.get("pgscan", 0),
            st.get("pgsteal", 0), st.get("workingset_refault_file", 0), ev.get("high", 0), ev.get("max", 0),
            ev.get("oom", 0), ev.get("oom_kill", 0), some, full, cpu.get("usage_usec", 0), cpu.get("user_usec", 0),
            cpu.get("system_usec", 0), cpu.get("nr_throttled", 0), cpu.get("throttled_usec", 0), peak,
            rd("/proc/loadavg").split()[0])) + "\n")
        for pid in rd(cg + "/cgroup.procs").split():
            raw = rd("/proc/%s/stat" % pid)
            if ")" not in raw:
                continue
            f = raw[raw.rindex(")") + 2:].split()
            io = {}
            for line in rd("/proc/%s/io" % pid).splitlines():
                k, _, v = line.partition(":")
                io[k] = v.strip()
            cmd = rd("/proc/%s/cmdline" % pid).replace("\0", " ").strip()
            cmd = (cmd[:30] + " ... " + cmd[-60:]) if len(cmd) > 100 else cmd
            nlwp = int(f[17])
            f_pr.write("\t".join(str(x) for x in (
                ts, pid, f[1], f[0], f[11], f[12], nlwp, f[21], io.get("rchar", ""), io.get("wchar", ""),
                io.get("read_bytes", ""), io.get("write_bytes", ""), cmd)) + "\n")
            if nlwp >= 4:
                for tid in os.listdir("/proc/%s/task" % pid):
                    t = rd("/proc/%s/task/%s/stat" % (pid, tid))
                    if ")" not in t:
                        continue
                    comm = t[t.index("(") + 1:t.rindex(")")]
                    tf = t[t.rindex(")") + 2:].split()
                    f_th.write("%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % (ts, pid, tid, comm, tf[0], tf[11], tf[12]))
    for line in rd("/proc/diskstats").splitlines():
        p = line.split()
        if len(p) >= 14 and p[2] in names:
            f_dk.write("\t".join([str(ts), p[2], p[3], p[5], p[6], p[7], p[9], p[10], p[11], p[12]]) + "\n")
    for root in [out + "/work", out + "/runs", out + "/result"] + sorted(glob.glob(out + "/.result*")):
        for dirpath, dirnames, filenames in os.walk(root):
            depth = dirpath[len(root):].count(os.sep)
            if depth >= 4:
                dirnames[:] = []
                continue
            if len(filenames) + len(dirnames) > 50:  # a directory of many tables: its count only
                key = (dirpath + "/(%d entries)" % (len(filenames) + len(dirnames)), 0, 0)
                if seen.get(dirpath) != key:
                    seen[dirpath] = key
                    f_fl.write("%s\t%s\t0\t0\n" % (ts, key[0]))
                dirnames[:] = []
                continue
            for n in filenames + dirnames:
                p = os.path.join(dirpath, n)
                try:
                    s = os.stat(p)
                except OSError:
                    continue
                key = (s.st_size if n in filenames else 0, int(s.st_mtime))
                if seen.get(p) != key:
                    seen[p] = key
                    f_fl.write("%s\t%s\t%d\t%.3f\n" % (ts, p, key[0], s.st_mtime))
    for f in (f_cg, f_pr, f_th, f_fl, f_dk):
        f.flush()


while True:
    t = time.time()
    sample("%.3f" % t)
    if os.path.exists(marker):
        sample("%.3f" % time.time())
        break
    time.sleep(max(0.5, interval - (time.time() - t)))
PY

cat > "$REPORT" <<'PY'
import csv, glob, json, os, re, sys

d = sys.argv[1]
T = lambda name: list(csv.DictReader(open(os.path.join(d, name)), delimiter="\t"))
meta = json.load(open(os.path.join(d, "meta.json")))
t0 = meta["t_launch"]
cg, pr, fl = T("cg.tsv"), T("procs.tsv"), T("files.tsv")
cg = [r for r in cg if float(r["cpu_usage_us"]) > 0 and float(r["mem_current"]) > 0]  # the cgroup is gone after the unit ends
usage = ""
for line in open(os.path.join(d, "logs", "search.log")):
    if " usage " in line:
        usage = line.strip()
gb = 1e9
rel = lambda t: float(t) - t0


def at(rows, t, col):  # value at the first sample at or after t (last sample if none)
    for r in rows:
        if float(r["ts"]) >= t:
            return float(r[col])
    return float(rows[-1][col])


ev = {}  # name -> (first seen, last mtime)
for r in fl:
    p = r["path"]
    first, _ = ev.get(p, (float(r["ts"]), 0))
    ev[p] = (first, float(r["mtime"]))
run_id = meta.get("run_id", "")
w = "/work/" + run_id + "/"


def find(pat, which=0):
    for p, v in ev.items():
        if re.search(pat, p):
            return v[which]
    return None


events = [
    ("unit started (first cgroup sample)", float(cg[0]["ts"])),
    ("pending record written", find(r"/runs/pending/[^/]*\.json$")),
    ("first shard staged (copy starts, lower bound)", find(w + r"pack/.*\.zst$")),
    ("last staged shard last written (copy ends)", max([v[1] for p, v in ev.items() if re.search(w + r"pack/.*\.zst$", p)] or [0]) or None),
    ("job.json written (stage and sha256 done)", find(w + r"job\.json$", 1)),
    ("worker.pid written (worker started)", find(w + r"worker\.pid$", 1)),
    ("hits.parquet first written (round 1 done)", find(w + r"out/hits\.parquet$", 1)),
    ("neighborhoods.parquet written", find(w + r"out/neighborhoods\.parquet$", 1)),
    ("result.json written (worker done)", find(w + r"out/result\.json$", 1)),
    ("run directory appears in runs/", find(r"/runs/run=[0-9a-f]+$")),
    ("hits.tsv written (export)", find(r"/\.result[^/]*/hits\.tsv$", 1)),
    ("hits.faa written (export)", find(r"/\.result[^/]*/hits\.faa$", 1)),
    ("neighbors.tsv written (export)", find(r"/\.result[^/]*/neighbors\.tsv$", 1)),
    ("loci/ first table (export)", find(r"/\.result[^/]*/loci/", 0)),
    ("loci/ last written (export)", max([v[1] for p, v in ev.items() if re.search(r"/\.result[^/]*/loci/", p)] or [0]) or None),
    ("unit exit line", meta.get("t_exit")),
]
events = [(n, v) for n, v in events if v]
print("run %s  unit %s  --mem %s  --mem-gb %s  threads %s  host %s" % (meta["label"], meta["unit"], meta["mem"], meta["search_mem_gb"], meta["threads"], meta["host"]))
print("launch %s; sampled every %ss; times are seconds after launch (resolution = the sampling interval)" % (meta["launch_iso"], meta["sample_s"]))
print("\n== timeline")
for n, v in sorted(events, key=lambda x: x[1]):
    print("%9.0f  %s" % (rel(v), n))

# the worker: the process of the unit with the most threads over time and the most read bytes
byproc = {}
for r in pr:
    byproc.setdefault(r["pid"], []).append(r)


def series(rows, col):
    return [(float(r["ts"]), float(r[col] or 0)) for r in rows]


worker = None
cands = [p for p, rows in byproc.items() if any("job.json" in r["cmd"] for r in rows)]
pool = cands or list(byproc)
if pool:
    worker = max(pool, key=lambda p: max(int(r["nlwp"]) for r in byproc[p]))
shard_bytes = meta["target_shard_bytes"]
models_bytes = meta.get("models_bytes", 0)  # the worker reads the domain library once, for the seed's families, before pass 1
cross = {}
print("\n== the worker (pid %s): bytes it read (rchar) against the target's %0.2f GB of shards plus the %0.2f GB model library it reads first" % (worker, shard_bytes / gb, models_bytes / gb))
if worker:
    rc = series(byproc[worker], "rchar")
    base = rc[0][1]
    end = rc[-1]
    print("  read rate of the worker by 10-minute window (MB/s of rchar):")
    t_a, v_a = rc[0]
    line = []
    for t, v in rc:
        if t - t_a >= 600:
            line.append("%.0f-%.0f s: %.1f" % (rel(t_a), rel(t), (v - v_a) / (t - t_a) / 1e6))
            t_a, v_a = t, v
    print("    " + "; ".join(line))
    print("  worker rchar total %.2f GB (first sample at %.0f s); read_bytes (disk) %.2f GB; wchar %.2f GB; max threads %d" % (
        (end[1] - base) / gb, rel(rc[0][0]), float(byproc[worker][-1]["read_bytes"] or 0) / gb, float(byproc[worker][-1]["wchar"] or 0) / gb,
        max(int(r["nlwp"]) for r in byproc[worker])))

# the reader of each pass: one `biobox-prefetch` thread per pass over the target (engine.prefetch), alive for the pass
th_all = T("threads.tsv")
readers = []
if worker:
    bt = {}
    for r in th_all:
        if r["pid"] == worker and r["comm"] == "biobox-prefetch":
            bt.setdefault(r["tid"], []).append(r)
    for tid, rs in bt.items():
        st = {}
        for r in rs:
            st[r["state"]] = st.get(r["state"], 0) + 1
        readers.append((tid, float(rs[0]["ts"]), float(rs[-1]["ts"]), (float(rs[-1]["utime"]) + float(rs[-1]["stime"])) / os.sysconf("SC_CLK_TCK"), st))
    readers.sort(key=lambda x: x[1])
    print("\n== reader threads of the worker (biobox-prefetch: zstd + Easel parse; one per pass over the target)")
    for k, (tid, first, last, cpu_s, stt) in enumerate(readers, 1):
        print("  pass %d: thread %s from %.0f s to %.0f s (%.0f s wall), %.0f s CPU = %.2f cpu; samples by state %s" % (
            k, tid, rel(first), rel(last), last - first, cpu_s, cpu_s / (last - first) if last > first else 0, dict(sorted(stt.items()))))

# phases: consecutive events chosen by name
want = ["unit started (first cgroup sample)", "pending record written", "first shard staged (copy starts, lower bound)",
        "job.json written (stage and sha256 done)", "worker.pid written (worker started)", "hits.parquet first written (round 1 done)",
        "neighborhoods.parquet written", "result.json written (worker done)", "run directory appears in runs/", "unit exit line"]
ed = dict(events)
marks = [(n, ed[n]) for n in want if n in ed]
for k, (tid, first, last, cpu_s, stt) in enumerate(readers, 1):
    marks.append(("pass %d: reader thread starts" % k, first))
    marks.append(("pass %d: reader thread ends" % k, last))
for n in ("hits.tsv", "hits.faa", "neighbors.tsv"):
    v = find(r"/\.result[^/]*/" + re.escape(n) + "$", 1)
    if v:
        marks.append((n + " written (export)", v))
marks.sort(key=lambda x: x[1])
print("\n== by phase (from one event to the next)")
print("%-52s %7s %8s %6s %9s %9s %8s %8s %8s %7s" % ("phase (ends at)", "wall s", "cpu s", "cpus", "rd GB", "wr GB", "anon GB", "file GB", "peak GB", "thr s"))
# I/O of every process of the unit, from per-pid deltas of read_bytes and write_bytes (a process that lived less than one
# sample interval is missed)
def io_between(a, b):
    rb = wb = 0.0
    for pid, rows in byproc.items():
        prev = None
        for r in rows:
            t = float(r["ts"])
            cur = (float(r["read_bytes"] or 0), float(r["write_bytes"] or 0))
            if prev is not None and a < t <= b + 1e-9:
                rb += max(0.0, cur[0] - prev[0])
                wb += max(0.0, cur[1] - prev[1])
            prev = cur
    return rb, wb


prev_t, prev_n = marks[0][1], marks[0][0]
for n, t in marks[1:]:
    wall = t - prev_t
    cpu = (at(cg, t, "cpu_usage_us") - at(cg, prev_t, "cpu_usage_us")) / 1e6
    rb, wb = io_between(prev_t, t)
    win = [r for r in cg if prev_t <= float(r["ts"]) <= t]
    anon = max((float(r["anon"]) for r in win), default=0) / gb
    fil = max((float(r["file"]) for r in win), default=0) / gb
    pk = max((float(r["mem_current"]) for r in win), default=0) / gb
    thr = (at(cg, t, "throttled_us") - at(cg, prev_t, "throttled_us")) / 1e6
    print("%-52s %7.0f %8.0f %6.2f %9.2f %9.2f %8.1f %8.1f %8.1f %7.0f" % (n[:52], wall, cpu, cpu / wall if wall else 0, rb / gb, wb / gb, anon, fil, pk, thr))
    prev_t = t
tot = float(cg[-1]["ts"]) - float(cg[0]["ts"])
tcpu = (float(cg[-1]["cpu_usage_us"]) - float(cg[0]["cpu_usage_us"])) / 1e6
print("%-52s %7.0f %8.0f %6.2f" % ("total sampled", tot, tcpu, tcpu / tot))
print("  (anon, file, peak are the largest sampled in the phase; cpus = cpu s / wall s; thr s = CFS-throttled time of the unit)")

print("\n== memory at the end of the sampling, and over the run")
last = cg[-1]
print("  the unit's own totals (pod_run.sh's last lines): %s" % (usage or "none"))
print("  max sampled memory.current %.2f GB; max anon %.2f GB; max file %.2f GB" % (
    max(float(r["mem_current"]) for r in cg) / gb, max(float(r["anon"]) for r in cg) / gb,
    max(float(r["file"]) for r in cg) / gb))
print("  memory.events high/max/oom/oom_kill: %s/%s/%s/%s; pgscan %s, pgsteal %s, workingset_refault_file %s, pgmajfault %s" % (
    last["ev_high"], last["ev_max"], last["ev_oom"], last["ev_oom_kill"], last["pgscan"], last["pgsteal"], last["refault_file"], last["pgmajfault"]))
print("  memory pressure total (some / full): %.0f s / %.0f s; CFS throttled %.0f s in %s periods" % (
    float(last["psi_some_total_us"]) / 1e6, float(last["psi_full_total_us"]) / 1e6, float(last["throttled_us"]) / 1e6, last["nr_throttled"]))

# threads of the worker, per phase: how many CPUs each of the busiest threads used
th = T("threads.tsv")
if worker and th:
    wt = [r for r in th if r["pid"] == worker]
    bytid = {}
    for r in wt:
        bytid.setdefault(r["tid"], []).append(r)
    print("\n== worker threads: CPU seconds by thread (utime+stime), in each phase between the events above")
    bounds = [m for m in marks if "worker.pid" in m[0] or "reader thread" in m[0] or "hits.parquet" in m[0] or "run directory" in m[0]
              or "unit exit" in m[0]]
    cuts = [b[1] for b in bounds]
    for i in range(len(cuts) - 1):
        a, b = cuts[i], cuts[i + 1]
        rows = []
        for tid, rs in bytid.items():
            ra = [r for r in rs if float(r["ts"]) <= a]
            rb = [r for r in rs if float(r["ts"]) <= b]
            ua = (float(ra[-1]["utime"]) + float(ra[-1]["stime"])) if ra else 0.0
            ub = (float(rb[-1]["utime"]) + float(rb[-1]["stime"])) if rb else 0.0
            if ub - ua > 0:
                st = {}
                for r in rs:
                    if a < float(r["ts"]) <= b:
                        st[r["state"]] = st.get(r["state"], 0) + 1
                rows.append(((ub - ua) / os.sysconf("SC_CLK_TCK"), tid, rs[0]["comm"], st))
        rows.sort(key=lambda x: -x[0])
        total = sum(x[0] for x in rows)
        print("  %s -> %s: %.0f s wall, %d threads with CPU, total %.0f s" % (bounds[i][0][:30], bounds[i + 1][0][:30], b - a, len(rows), total))
        for x in rows[:4]:
            print("      thread %s (%s): %.0f s CPU = %.2f cpu; samples by state %s" % (x[1], x[2], x[0], x[0] / (b - a), dict(sorted(x[3].items()))))
        pw = [(float(r["ts"]), (float(r["utime"]) + float(r["stime"])) / os.sysconf("SC_CLK_TCK")) for r in byproc[worker]]
        pa_ = [v for t, v in pw if t <= a] or [0.0]
        pb_ = [v for t, v in pw if t <= b] or [0.0]
        whole = pb_[-1] - pa_[-1]
        print("      the worker process as a whole: %.0f s CPU (%.2f cpu); threads that lived through the interval hold %.0f s of it, "
              "the rest is in threads that ended inside it (a search's pool threads end with each block)" % (whole, whole / (b - a), total))

dk = T("disk.tsv")
if dk:
    print("\n== the work directory's disk (whole host, /proc/diskstats, includes other users): totals over the sampling")
    dev = sorted({r["dev"] for r in dk})[0]
    rows = [r for r in dk if r["dev"] == dev]
    sr = (float(rows[-1]["sectors_read"]) - float(rows[0]["sectors_read"])) * 512 / gb
    sw = (float(rows[-1]["sectors_written"]) - float(rows[0]["sectors_written"])) * 512 / gb
    busy = (float(rows[-1]["ms_io"]) - float(rows[0]["ms_io"])) / 1000
    print("  %s: read %.1f GB, written %.1f GB, busy %.0f s of %.0f s" % (dev, sr, sw, busy, tot))
PY

if [ "$mode" = reader ]; then  # the reader alone on one real shard: decompress only (cold), then fastz.blocks (warm), one CPU
  [ $# -eq 1 ] || die "usage: $0 reader SHARD"
  : "${TREE:?set TREE}" "${IMAGE:?set IMAGE}" "${ROOT:?set ROOT}" "${HMM:?set HMM}"
  BIND=${BIND:-/tmp/if2453}
  READER_THREADS=${READER_THREADS:-"1 4 16"}
  MAXT=1
  for t in $READER_THREADS; do [ "$t" -le "$MAXT" ] || MAXT=$t; done
  THREADS=$MAXT
  ME=search_phase_profile
  . "$TREE/examples/_shared/launch.sh"
  [ ! -e "$ROOT/STOP" ] || die "a STOP file exists in $ROOT; not starting (AGENTS 7.4)"
  room
  python3 -I - "$1" <<'PY'
import os, sys
fd = os.open(sys.argv[1], os.O_RDONLY)
os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)
os.close(fd)
PY
  READER=$(mktemp)
  trap 'rm -f "$SAMPLER" "$REPORT" "$READER"' EXIT
  cat > "$READER" <<'PY'
import sys, time
from pathlib import Path
import pyarrow as pa
from biobox.search import engine, fastz

p = Path(sys.argv[1])
size = p.stat().st_size
c0, p0 = time.perf_counter(), time.process_time()
n = 0
with pa.CompressedInputStream(pa.OSFile(str(p)), "zstd") as f:
    while True:
        chunk = f.read(1 << 20)
        if not chunk:
            break
        n += len(chunk)
c1, p1 = time.perf_counter(), time.process_time()
print("decompress only (cold file): %d bytes compressed -> %d bytes text; wall %.1f s, cpu %.1f s; %.1f MB/s compressed, %.1f MB/s text"
      % (size, n, c1 - c0, p1 - p0, size / (c1 - c0) / 1e6, n / (c1 - c0) / 1e6))
it = fastz.blocks(p, engine.AMINO, engine.BLOCK_RESIDUES)
wall = cpu = 0.0
seqs = res = blocks = 0
while True:
    a, b = time.perf_counter(), time.process_time()
    blk = next(it, None)
    wall += time.perf_counter() - a
    cpu += time.process_time() - b
    if blk is None:
        break
    blocks += 1
    seqs += len(blk)
    res += sum(len(s) for s in blk)
    del blk
print("fastz.blocks (warm file; zstd + Easel parse; the block counting is outside the timer): %d blocks, %d sequences, %d residues; "
      "wall %.1f s, cpu %.1f s; %.1f MB/s compressed, %.1f MB/s text, %.2f M residues/s, %.2f us per sequence"
      % (blocks, seqs, res, wall, cpu, size / wall / 1e6, n / wall / 1e6, res / wall / 1e6, wall / seqs * 1e6))

# the same shard through engine.search (the worker's own call: a prefetch thread reads and parses, pyhmmer searches each block
# across `threads`), at each thread count; the reader's own CPU is counted inside the prefetch thread
import os
hmm = engine.read_hmm_file(open(os.environ["HMM"], "rb").read(), None)
orig = fastz.blocks
acc = {"cpu": 0.0}


def timed(path, alphabet, residues):
    inner = orig(path, alphabet, residues)
    while True:
        c = time.thread_time()
        blk = next(inner, None)
        acc["cpu"] += time.thread_time() - c
        if blk is None:
            return
        yield blk


fastz.blocks = timed
for t in os.environ["READER_THREADS"].split():
    acc["cpu"] = 0.0
    tgt = engine.stream_target("protein", [p], seqs)
    a, b = time.perf_counter(), time.process_time()
    hits = engine.search(hmm, tgt, 27.0, 27.0, int(t))
    wall, cpu = time.perf_counter() - a, time.process_time() - b
    print("engine.search of the shard at %2d threads: wall %.1f s, process cpu %.1f s (%.2f cpus), reader thread cpu %.1f s (%.2f of wall), "
          "%.2f M residues/s, %d hits" % (int(t), wall, cpu, cpu / wall, acc["cpu"], acc["cpu"] / wall, res / wall / 1e6, len(hits)))
PY
  systemd-run --user --scope --quiet -p MemoryMax=16G -p MemorySwapMax=0 -p CPUQuota=$((MAXT * 100))% nice -n 19 \
    singularity exec --cleanenv --env PYTHONPATH="$TREE/src" --env HMM="$HMM" --env READER_THREADS="$READER_THREADS" \
    --bind "$BIND:$BIND:ro" --bind "$READER:$READER:ro" "$IMAGE" python "$READER" "$1"
  exit 0
fi

if [ "$mode" = report ]; then
  [ $# -eq 1 ] || die "usage: $0 report DIR"
  python3 "$REPORT" "$1"
  exit 0
fi

# ---------------------------------------------------------------------------------------------------------- run
[ $# -eq 3 ] || die "usage: $0 run LABEL UNIT_MEM SEARCH_MEM_GB"
LABEL=$1 MEM=$2 SEARCH_MEM_GB=$3
: "${TREE:?set TREE}" "${ROOT:?set ROOT}" "${RELEASE:?set RELEASE}" "${IMAGE:?set IMAGE}" "${DIGEST:?set DIGEST}" "${HMM:?set HMM}"
PROFILE=${PROFILE:-$TREE/profiles/wilkcomp02.yaml}
W=${W:-/tmp/if2453/w52}
THREADS=${THREADS:-16}
SAMPLE_S=${SAMPLE_S:-10}
BIND=${BIND:-/tmp/if2453}
EVICT=${EVICT:-1}
WAIT_S=${WAIT_S:-21600}
POSITIVE=${POSITIVE:-NZ_AP026781.1:426340-427525}
export USER=${USER:-$(id -un)}
OUT="$W/$LABEL"
UNIT="w52-$LABEL"
ME=search_phase_profile
case "$OUT/" in "$ROOT"/*) die "OUT is under ROOT" ;; esac
case "$OUT/" in /stor/*) die "OUT is under /stor" ;; esac
[ ! -e "$ROOT/STOP" ] || die "a STOP file exists in $ROOT; not starting (AGENTS 7.4)"
[ ! -e "$OUT" ] || die "$OUT exists: a profile run is written once"
[ -f "$HMM" ] || die "no HMM file $HMM"
. "$TREE/examples/_shared/launch.sh"
mkdir -p "$OUT/logs" "$OUT/hmm" "$OUT/tmp" "$OUT/runs" "$OUT/work"
cp "$HMM" "$OUT/hmm/model.hmm"
sha256sum "$OUT/hmm/model.hmm" > "$OUT/hmm/SHA256SUMS"
BITS=$(sed -n 's/^GA  *\([0-9.]*\) .*/\1/p' "$OUT/hmm/model.hmm")
[ -n "$BITS" ] || die "no GA line in $HMM"

# the pack the search will read, and the bytes of the target's shards (for the pass boundaries of the report)
PACKS=$(sed -n 's/^tmp:[[:space:]]*\([^#[:space:]]*\).*/\1/p' "$PROFILE")/packs
python3 -I - "$PACKS" "$RELEASE" "$OUT/pack_info.json" <<'PY'
import json, os, sys
packs, release, dest = sys.argv[1:4]
d = os.path.join(packs, "release=" + release)
(pid,) = os.listdir(d)
m = json.load(open(os.path.join(d, pid, "pack_manifest.json")))
shards = [s for s in m["shards"] if s["target"] == "unique"]
json.dump({"pack": os.path.join(d, pid), "n_shards": len(shards), "bytes": sum(s["bytes"] for s in shards),
           "models_bytes": sum(s["bytes"] for s in m["shards"] if s["target"] == "models"),
           "files": [os.path.join(d, pid, s["path"]) for s in shards + [x for x in m["shards"] if x["target"] == "models"]],
           "n_seq": m["targets"]["unique"]["n_seq"]}, open(dest, "w"))
PY

if [ "$EVICT" = 1 ]; then  # start cold: posix_fadvise(DONTNEED) on the pack's files (read-only opens; clean pages only)
  python3 -I - "$OUT/pack_info.json" <<'PY'
import json, os, sys
for p in json.load(open(sys.argv[1]))["files"]:
    fd = os.open(p, os.O_RDONLY)
    os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)
    os.close(fd)
PY
fi
grep -E '^(Cached|MemFree|MemAvailable):' /proc/meminfo > "$OUT/meminfo_before.txt"

THREADS=$THREADS
room
T_LAUNCH=$(date +%s.%N)
LOG="$OUT/logs/search.log"
S="--root $ROOT --release $RELEASE --profile $PROFILE --runs $OUT/runs --work $OUT/work --neighbors 10"
S="$S --cpus $THREADS --mem-gb $SEARCH_MEM_GB --threads $THREADS"
# shellcheck disable=SC2086
bash "$TREE/scripts/pod_run.sh" --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" --mem "$MEM" \
  --threads "$THREADS" --bind "$BIND" --bind "$ROOT:$ROOT:ro" --env PYTHONPATH="$TREE/src" \
  --env TMPDIR="$OUT/tmp" --log "$LOG" "$UNIT" search hmm $S --hmm "$OUT/hmm/model.hmm" --bits "$BITS" \
  --positive "$POSITIVE" --out "$OUT/result" > "$OUT/logs/search.launch"

MARK="$OUT/.stop_sampler"
nice -n 19 python3 -I "$SAMPLER" "$OUT" "$UNIT" "$SAMPLE_S" /tmp "$MARK" > "$OUT/logs/sampler.log" 2>&1 &
SAMPLER_PID=$!

note "launched $UNIT (--mem $MEM, --mem-gb $SEARCH_MEM_GB, $THREADS threads); sampling every ${SAMPLE_S}s into $OUT"
deadline=$(($(date +%s) + WAIT_S))
until grep -q "^pod_run: $UNIT exited" "$LOG" 2> /dev/null; do
  [ "$(date +%s)" -lt "$deadline" ] || { touch "$MARK"; die "no exit line in $LOG after ${WAIT_S}s; the unit $UNIT is still running (systemctl --user stop $UNIT to end it)"; }
  [ ! -e "$ROOT/STOP" ] || { systemctl --user stop "$UNIT" || true; touch "$MARK"; die "a STOP file appeared in $ROOT; $UNIT stopped"; }
  sleep 5
done
T_EXIT=$(stat -c %.3Y "$LOG")
sleep "$SAMPLE_S"
touch "$MARK"
wait "$SAMPLER_PID" || true

RUN_ID=$(sed -n '/search run: [0-9a-f]\{32\}/{s/.*search run: \([0-9a-f]\{32\}\).*/\1/p;q;}' "$LOG")
python3 -I - "$OUT" "$LABEL" "$UNIT" "$MEM" "$SEARCH_MEM_GB" "$THREADS" "$SAMPLE_S" "$T_LAUNCH" "$T_EXIT" "$RUN_ID" <<'PY'
import datetime, json, os, socket, sys
out, label, unit, mem, smem, threads, sample_s, t_launch, t_exit, run_id = sys.argv[1:11]
info = json.load(open(os.path.join(out, "pack_info.json")))
json.dump({"label": label, "unit": unit, "mem": mem, "search_mem_gb": smem, "threads": threads, "sample_s": sample_s,
           "t_launch": float(t_launch), "t_exit": float(t_exit), "run_id": run_id, "host": socket.gethostname(),
           "launch_iso": datetime.datetime.fromtimestamp(float(t_launch)).isoformat(timespec="seconds"),
           "target_shard_bytes": info["bytes"], "models_bytes": info["models_bytes"], "target_n_shards": info["n_shards"], "target_n_seq": info["n_seq"]},
          open(os.path.join(out, "meta.json"), "w"))
PY
grep -q "^pod_run: $UNIT exited 0$" "$LOG" || die "the search failed; see $LOG"
python3 "$REPORT" "$OUT" | tee "$OUT/report.txt"
