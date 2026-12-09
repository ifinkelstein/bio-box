"""Card B-86, design phase: summarise the yielding measurement (run on the pod with the host's python3 -I).

    python3 -I B-86_yield_summary.py results.jsonl results2.jsonl

Per condition: the foreground's wall seconds and CPU seconds of each repetition, their means, and the ratio of the
means to the unloaded condition of the same CPU set (A16 for the S16 conditions, A32 for the S32 ones). Rows of the
independent-process conditions (P16, PI16) are one per process; a repetition's wall is its slowest process's
(the makespan) and its CPU the sum.
"""

import json
import sys
from collections import defaultdict

BASE = {"W16": "A16", "I16": "A16", "N16": "A16", "D16": "A16", "T16": "A16", "Q16": "A16",
        "W32": "A32", "I32": "A32", "PI16": "P16"}


def main() -> None:
    reps = defaultdict(lambda: defaultdict(lambda: [0.0, 0.0]))  # cond -> rep -> [wall, cpu]
    for path in sys.argv[1:]:
        with open(path) as fh:
            for ln in fh:
                r = json.loads(ln)
                parts = r["label"].split(".")
                cond, rep = parts[0], parts[1]
                cell = reps[cond][f"{path}:{rep}"]
                cell[0] = max(cell[0], r["wall_s"])
                cell[1] += r["cpu_s"]
    mean = {}
    for cond, rr in reps.items():
        walls = [v[0] for v in rr.values()]
        cpus = [v[1] for v in rr.values()]
        mean[cond] = (sum(walls) / len(walls), sum(cpus) / len(cpus), walls, cpus)
    print("cond\tn\twall_s each\tmean wall_s\tcpu_s each\tmean cpu_s\twall ratio\tcpu ratio")
    for cond in sorted(mean, key=lambda c: (c[-2:], c)):
        w, c, walls, cpus = mean[cond]
        b = BASE.get(cond)
        wr = f"{w / mean[b][0]:.3f}" if b in mean else "-"
        cr = f"{c / mean[b][1]:.3f}" if b in mean else "-"
        print(f"{cond}\t{len(walls)}\t{', '.join(f'{x:.1f}' for x in walls)}\t{w:.1f}\t"
              f"{', '.join(f'{x:.0f}' for x in cpus)}\t{c:.0f}\t{wr}\t{cr}")


if __name__ == "__main__":
    main()
