#!/usr/bin/env python3
"""Host utilization log for a headless OCI build (card A-44, from r26.12.1's logger; PI 2026-12-08: "log everything
with this release on OCI so that eventually we can optimize compute on this resource and how we can accelerate
releases on oci").

    python3 -I oci_metrics.py --pipeline P [--stages-home DIR] [--c46 DIR] [--train-dir DIR ...] [--disk nvme0n1]
                              [--max-hours 96] [--step-s 30]

Every --step-s seconds one JSON line to P/metrics/samples.jsonl: CPU split (/proc/stat), CPUs more than half busy,
load, memory, NVMe throughput and busy share (/proc/diskstats), network bytes, /tmp use, each active user unit's CPU
time and memory (systemd cgroup accounting), the wave's current stage (P/wave.log) and the stage driver's live steps.
Every 10 samples the top processes to procs.jsonl. Every 20 samples the stages' small records (driver logs,
estimates, run records; no tmp/, no rh/, no file over 64 MB) to P/stage_records/, with each --train-dir's small
records and the .log and .sh files of --c46, so tower's relay (which copies P) carries them. Runs until P/RELAYED
exists (then one last copy) or --max-hours. Host python only; reads /proc and systemctl, writes only under P.
"""
import argparse
import json
import os
import re
import subprocess
import time


def cpu_times():
    per = {}
    with open("/proc/stat") as f:
        for ln in f:
            if ln.startswith("cpu"):
                p = ln.split()
                per[p[0]] = [int(x) for x in p[1:9]]  # user nice system idle iowait irq softirq steal
    return per


def disk(name):
    with open("/proc/diskstats") as f:
        for ln in f:
            p = ln.split()
            if p[2] == name:
                return int(p[5]), int(p[9]), int(p[12])  # sectors read, sectors written, ms doing I/O
    return 0, 0, 0


def net():
    rx = tx = 0
    with open("/proc/net/dev") as f:
        for ln in f.readlines()[2:]:
            name, rest = ln.split(":", 1)
            if name.strip() != "lo":
                v = rest.split()
                rx += int(v[0])
                tx += int(v[8])
    return rx, tx


def meminfo():
    m = {}
    with open("/proc/meminfo") as f:
        for ln in f:
            k, v = ln.split(":", 1)
            m[k] = int(v.split()[0]) * 1024
    return m


def units():
    try:
        names = subprocess.run(["systemctl", "--user", "list-units", "--type=service", "--state=active", "--plain",
                                "--no-legend"], capture_output=True, text=True, timeout=20).stdout.split("\n")
        out = {}
        for ln in names:
            if not ln.strip():
                continue
            u = ln.split()[0]
            s = subprocess.run(["systemctl", "--user", "show", u, "-p", "CPUUsageNSec", "-p", "MemoryCurrent",
                                "-p", "MemoryPeak"], capture_output=True, text=True, timeout=20).stdout
            d = dict(x.split("=", 1) for x in s.split("\n") if "=" in x)
            out[u] = {k: (int(v) if v.isdigit() else None) for k, v in d.items()}
        return out
    except Exception as e:  # a slow bus must not stop the log
        return {"error": str(e)}


def tail(path, n=40):
    try:
        with open(path, "rb") as f:
            f.seek(0, 2)
            f.seek(max(0, f.tell() - 65536))
            return f.read().decode("utf-8", "replace").splitlines()[-n:]
    except OSError:
        return []


def wave_state(p, stages):
    stage = None
    for ln in tail(os.path.join(p, "wave.log"), 200):
        m = re.search(r"stage (\S+): (start|done|.*)$", ln)
        if m:
            stage = (m.group(1), m.group(2)[:80])
    live = None
    if stage:
        for ln in reversed(tail(os.path.join(stages, stage[0].lower(), "driver.log"), 60)):
            if "guard: {" in ln:
                try:
                    g = json.loads(ln.split("guard: ", 1)[1].split("; log:", 1)[0])
                    live = {"time": g.get("time"), "live": g.get("live"), "scratch_gb": g.get("scratch_gb"),
                            "scratch_peak_gb": g.get("scratch_peak_gb"), "tmp_free_gb": g.get("tmp_free_gb")}
                except (ValueError, IndexError):
                    pass
                break
    return {"stage": stage, "guard": live, "state": (tail(os.path.join(p, "state"), 1) or [None])[0]}


def procs():
    r = subprocess.run(["ps", "-eo", "pid,ni,pcpu,rss,etimes,comm,args", "--sort=-pcpu", "--no-headers", "-ww"],
                       capture_output=True, text=True, timeout=20).stdout.splitlines()[:15]
    return [ln[:400] for ln in r]


def sync(p, stages, c46, train_dirs):
    dst = os.path.join(p, "stage_records")
    os.makedirs(dst, exist_ok=True)
    subprocess.run(["rsync", "-a", "--exclude", "tmp/", "--exclude", "rh/", "--max-size=64m", stages + "/",
                    os.path.join(dst, "stages") + "/"], capture_output=True, timeout=600)
    for d in train_dirs:
        if os.path.isdir(d):
            subprocess.run(["rsync", "-a", "--exclude", "tmp/", "--exclude", "rh/root/", "--max-size=64m",
                            d.rstrip("/") + "/", os.path.join(dst, os.path.basename(d.rstrip("/"))) + "/"],
                           capture_output=True, timeout=600)
    if c46 and os.path.isdir(c46):
        for f in os.listdir(c46):
            if f.endswith((".log", ".sh")):
                subprocess.run(["cp", "-p", os.path.join(c46, f), dst], capture_output=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--pipeline", default="/tmp/if2453/c46/pipeline", help="the pipeline's directory (P)")
    ap.add_argument("--stages-home", default="/tmp/if2453/stages")
    ap.add_argument("--c46", default="/tmp/if2453/c46", help="whose .log and .sh files are copied")
    ap.add_argument("--train-dir", action="append", default=[], help="a train or rehearsal directory (repeatable)")
    ap.add_argument("--disk", default="nvme0n1")
    ap.add_argument("--max-hours", type=float, default=96.0)
    ap.add_argument("--step-s", type=float, default=30.0)
    a = ap.parse_args(argv)
    p = a.pipeline
    out = os.path.join(p, "metrics")
    os.makedirs(out, exist_ok=True)
    proc_every, sync_every, max_s = 10, 20, a.max_hours * 3600

    t0 = time.time()
    prev_c, prev_d, prev_n, prev_t = cpu_times(), disk(a.disk), net(), time.time()
    i = 0
    while True:
        time.sleep(a.step_s)
        i += 1
        now = time.time()
        c, d, n = cpu_times(), disk(a.disk), net()
        dt = (now - prev_t) or 1.0
        delta = [x - y for x, y in zip(c["cpu"], prev_c["cpu"])]
        tot = sum(delta) or 1
        busy_cpus = 0
        for k, v in c.items():
            if k != "cpu" and k in prev_c:
                dd = [x - y for x, y in zip(v, prev_c[k])]
                s = sum(dd) or 1
                if (s - dd[3] - dd[4]) / s > 0.5:
                    busy_cpus += 1
        m = meminfo()
        st = os.statvfs("/tmp")
        rec = {
            "t": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(now)),
            "cpu_pct": {"user": round(100 * delta[0] / tot, 2), "nice": round(100 * delta[1] / tot, 2),
                        "sys": round(100 * (delta[2] + delta[5] + delta[6]) / tot, 2),
                        "iowait": round(100 * delta[4] / tot, 2), "idle": round(100 * delta[3] / tot, 2),
                        "steal": round(100 * delta[7] / tot, 2)},
            "cpus_over_half_busy": busy_cpus, "ncpu": len(c) - 1,
            "load1": float(open("/proc/loadavg").read().split()[0]),
            "mem_gib": {"total": round(m["MemTotal"] / 2**30, 1), "available": round(m["MemAvailable"] / 2**30, 1),
                        "cached": round(m.get("Cached", 0) / 2**30, 1)},
            "disk": {"read_mb_s": round((d[0] - prev_d[0]) * 512 / 1e6 / dt, 1),
                     "write_mb_s": round((d[1] - prev_d[1]) * 512 / 1e6 / dt, 1),
                     "busy_pct": round(100 * (d[2] - prev_d[2]) / 1000 / dt, 1)},
            "net_mb_s": {"rx": round((n[0] - prev_n[0]) / 1e6 / dt, 2), "tx": round((n[1] - prev_n[1]) / 1e6 / dt, 2)},
            "tmp_gb": {"used": round((st.f_blocks - st.f_bfree) * st.f_frsize / 1e9, 1),
                       "free": round(st.f_bavail * st.f_frsize / 1e9, 1)},
            "units": units(),
            "wave": wave_state(p, a.stages_home),
        }
        with open(os.path.join(out, "samples.jsonl"), "a") as f:
            f.write(json.dumps(rec, separators=(",", ":")) + "\n")
        if i % proc_every == 1:
            with open(os.path.join(out, "procs.jsonl"), "a") as f:
                f.write(json.dumps({"t": rec["t"], "top": procs()}) + "\n")
        done = os.path.exists(os.path.join(p, "RELAYED"))
        if i % sync_every == 1 or done:
            sync(p, a.stages_home, a.c46, a.train_dir)
        if done or now - t0 > max_s:
            return 0
        prev_c, prev_d, prev_n, prev_t = c, d, n, now


if __name__ == "__main__":
    raise SystemExit(main())
