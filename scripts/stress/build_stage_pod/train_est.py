"""Card C-46: release-train estimates before launch and rate guard (DEC-43, DEC-53, DEC-64, AGENTS §6).

    python train_est.py before --root ROOT --release R --stages S0,S1 --profile P
                               [--earlier PREV] [--parts K] [--jobs J] [--cpus C] [--tmp D]
    python3 -I train_est.py rates --root ROOT --release R --est BEFORE.json [--out OUT.json]

`before` runs in the runtime image (read-only on the root):
- Counts `protein_seq` rows and `feature_protein` genes per stage from each stage's `genecall.json` outputs.
- Computes `stage.cluster_cpu_min(rows)` (*estimate*), the split/cut policy (`l2.cut_of`), and checks `B-49` reuse.
- When `--earlier` names an earlier release with run records (and optional `l2/cluster_plan/release=<PREV>/*.cut.json`),
  calibrates call-by-call factors from that earlier release and scales them to this release (*derived*).
  When no earlier calibrated release exists, uses cut estimates at factor 1.0 (*estimate*).

`rates` runs on the host with the standard library only:
- Judges every published step of `release` estimated at `>= 24` CPU-minutes (DEC-43).
- `ratio > 1.20` (`RECORD_ABOVE`): outside 20%, listed in `outside_20pct` (DEC-53).
- Card A-16 (DEC-64): a judged step whose reported three-decimal ratio is over 1.50 (`STOP_ABOVE`) is listed in
  `over_20pct` and exits 3 (stop unit at once), as a step over 1.20 did before; one over 1.20 and at or under 1.50 is
  listed under `recorded_over_20pct` (its row: step, ratio, estimate, basis), stays in `outside_20pct`, and exits 0.
- `ratio < 0.80` (`under_20pct`): recorded and reported, exit 0 (does not stop; DEC-53).
- Card A-13: a judged step over 1.20 that an entry of `ACCEPTED` matches (its release exactly, its step by
  `fnmatchcase`, its reported three-decimal ratio at or under the entry's bound) is listed under `accepted_over_20pct`
  with the entry's decision row and stays in `outside_20pct`; `over_20pct` and `worst_over` hold only what is not
  accepted. Since DEC-64 an entry decides only above 1.50: a step it matches at or under 1.50 is in
  `recorded_over_20pct` too, and goes on with or without the entry. Where two entries match a step, the tighter bound
  decides. A step over 1.50 and over the bound of the entry that matches it stops, its row naming the entry under
  `accepted_bound_exceeded`. The key `accepted_over_20pct` appears only for a release an entry names.
  A malformed table is refused with exit 3, the one status on which `release_train.sh` stopped the unit before card
  A-14 (it now stops on any status but 0).
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
import tarfile
from fnmatch import fnmatchcase
from pathlib import Path
from typing import NamedTuple

TOL = 0.20
MIN_JUDGED_CPU_MIN = 24.0  # DEC-43
RECORD_ABOVE = 1.20  # DEC-64 (amending DEC-53): a judged step over this ratio is outside 20% and recorded
STOP_ABOVE = 1.50  # DEC-64: a judged step whose reported (three-decimal) ratio is over this stops the train
CALIBRATION_DEADBAND = 0.15  # Card B-64: within ±15% of current B-54 model, keep factor=1.0 instead of amplifying noise
GENE_SCALED_STEPS = ("tokens", "postings", "dim", "manifest", "catalog")
CLUSTERING_MODES = ("cascade", "hybrid-a", "hybrid-b1", "linclust")  # card B-71 / A-27 (DEC-77)
DEFAULT_TRAIN_CLUSTER_METHOD = "hybrid-b1"
FINISH_LEVEL_STEPS = ("cluster.finish.nr90", "cluster.finish.nr50")  # card B-72 (DEC-77)
_FINISH_STEP_RE = re.compile(  # card B-78b / A-43 (biobox.l2.cluster._FINISH_NAME)
    r"cluster\.finish\.(?P<level>nr90|nr50)"
    r"(?:\.(?P<pre>tsv|aln)|\.(?P<phase>reps|tables)\.part-(?P<k>\d{5}))?"
)
# Card B-79a: postings in parts. The plan and each part publish a record of `postings_plan` holding its own CPU
# estimate (`cpu_min_estimate`; the plan's also the merge's, under `merge`); `rates` judges `postings.<part>` and the
# merge `postings` against those, not against the earlier release's record.
POSTINGS_PART_PREFIX = "postings."
POSTINGS_PLAN_DIR = ("l3", "postings_plan")
# Card B-79b: tokens in parts, as postings: the plan and each part publish a record of `tokens_plan` holding its own CPU
# estimate (the plan's also the merge's); `rates` judges `tokens.<part>` and the merge `tokens` against those.
TOKENS_PART_PREFIX = "tokens."
TOKENS_PLAN_DIR = ("l3", "tokens_plan")
PARTED_STEPS = {"postings": (POSTINGS_PART_PREFIX, POSTINGS_PLAN_DIR), "tokens": (TOKENS_PART_PREFIX, TOKENS_PLAN_DIR)}

# Card B-68: stdlib-only model for shared-index `.cut` (`mmseqs createindex`, 18 threads) fitted across the
# 5 measured records of r26.11.1, r26.11.2, and r26.11.3 (CPU-min per 10^9 residues at 10M targets).
CREATEINDEX_T0 = 10_000_000
CREATEINDEX_GROWTH = 0.48
CREATEINDEX_RATE_BY_SENS: dict[str, float] = {"2": 11.80, "3": 15.75}
SHARED_INDEX_PREFILTER_SENS: dict[str, str] = {
    "cluster.nr50.15.prefilter": "2",
    "cluster.nr50.19.prefilter": "3",
}


def createindex_cpu_min(residues: int, targets: int, sensitivity: str = "2") -> float:
    """Estimated CPU-minutes for one shared-index `mmseqs createindex` `.cut` step (card B-68)."""
    if residues <= 0 or targets <= 0:
        return 0.0
    s = str(sensitivity)
    rate = CREATEINDEX_RATE_BY_SENS.get(s)
    if rate is None:
        try:
            s_val = float(s)
            rate = CREATEINDEX_RATE_BY_SENS["2"] * (s_val / 2.0) if s_val > 0 else CREATEINDEX_RATE_BY_SENS["2"]
        except ValueError:
            rate = CREATEINDEX_RATE_BY_SENS["2"]
    return rate * 1e-9 * residues * (targets / CREATEINDEX_T0) ** CREATEINDEX_GROWTH


def _cut_index_sens(name: str, cut_doc: dict) -> str:
    """Extract `-s` sensitivity from `<call>.cut.json`'s `index.argv`, falling back by call name."""
    argv = (cut_doc.get("index") or {}).get("argv") or ()
    for i, tok in enumerate(argv):
        if tok == "-s" and i + 1 < len(argv):
            return str(argv[i + 1])
    return "3" if ".19." in name else "2"


class Accept(NamedTuple):
    """One record class the PI accepted over 20%: a release, a step pattern, the greatest ratio, the decision row."""

    release: str
    step: str
    max_ratio: float
    decision: str


# Card A-13: records accepted over 20% by a decision row of planning/DECISIONS.md. An entry is added only in the
# commit that adds its row, and only here: no flag, no variable of the shell and no file adds one. Empty: every
# judged step more than 1.50 times its estimate stops the train (DEC-43, DEC-64). Since DEC-64 a new entry's bound
# must be over STOP_ABOVE: at or under it, the rule already lets the step go on.
ACCEPTED: tuple[Accept, ...] = (
    # DEC-61 (PI, 2026-11-21: "accept up to 1.5"): the parts of the last NR50 alignment of r26.11.2; part-00001 ran at
    # 1.215 of an estimate whose factor card B-54 fitted on r26.11.1 alone.
    Accept("r26.11.2", "cluster.nr50.20.align.part-*", 1.50, "DEC-61"),
)

# The greatest bound an entry may carry: DEC-55's 1.60, the largest ratio the PI has accepted (NR50 parts of about
# 56 CPU-minutes against 45, far under the 280 CPU-minute process cap). A step further off than that needs its
# estimate refitted, not an entry in this table.
ACCEPT_CEILING = 1.60

# Card A-16: the entries of ACCEPTED made before DEC-64, each exactly as its decision row gave it, kept as the record
# of that decision. Only these may carry a bound over RECORD_ABOVE and at or under STOP_ABOVE; every other entry's
# bound must be over STOP_ABOVE. DEC-61's bound is STOP_ABOVE itself, so it accepts no step that the rule does not
# already let go on (a step it matches at or under 1.50 is in the band; one over 1.50 is over its bound and stops).
KEPT_BEFORE_DEC64: tuple[Accept, ...] = (
    Accept("r26.11.2", "cluster.nr50.20.align.part-*", 1.50, "DEC-61"),
)
_DECISION = re.compile(r"DEC-[1-9][0-9]*")


class AcceptedTableError(ValueError):
    """`ACCEPTED` holds an entry the guard refuses to read."""


def accepted_table_problems(table) -> list[str]:
    """Every reason the table is refused, or an empty list."""
    problems: list[str] = []
    seen: set[tuple[str, str]] = set()
    for k, e in enumerate(table):
        if not isinstance(e, tuple) or len(e) != 4:
            problems.append(f"entry {k}: {e!r} is not (release, step pattern, greatest ratio, decision row)")
            continue
        rel, pat, bound, dec = e
        if not isinstance(rel, str) or not rel or any(c in rel for c in "*?[]"):
            problems.append(f"entry {k}: release {rel!r} must be one release's exact name")
        if not isinstance(pat, str) or not pat.strip("*?"):
            problems.append(f"entry {k}: step pattern {pat!r} must name steps, not be empty or wildcards alone")
        if isinstance(bound, bool) or not isinstance(bound, (int, float)) or not math.isfinite(bound):
            problems.append(f"entry {k}: greatest ratio {bound!r} is not a finite number")
        elif not (RECORD_ABOVE < bound <= ACCEPT_CEILING):
            problems.append(f"entry {k}: greatest ratio {bound!r} must be over {STOP_ABOVE:.2f} (DEC-64: at or under "
                            f"it the rule already lets a step go on) and at most {ACCEPT_CEILING:.2f} (DEC-55)")
        elif bound <= STOP_ABOVE and not any(e == kept for kept in KEPT_BEFORE_DEC64):
            problems.append(f"entry {k}: greatest ratio {bound!r} must be over {STOP_ABOVE:.2f} (DEC-64: at or under "
                            f"it the rule already lets a step go on; only an entry made before DEC-64, as its row "
                            f"gave it, keeps a lower bound)")
        if not isinstance(dec, str) or not _DECISION.fullmatch(dec):
            problems.append(f"entry {k}: decision {dec!r} must be a row's name, DEC-<number>")
        if isinstance(rel, str) and isinstance(pat, str):
            if (rel, pat) in seen:
                problems.append(f"entry {k}: release {rel} and step pattern {pat} are named twice")
            seen.add((rel, pat))
    return problems


def _check_accepted() -> None:
    problems = accepted_table_problems(ACCEPTED)
    if problems:
        raise AcceptedTableError("; ".join(problems))


def _matching(release: str, step: str) -> list[Accept]:
    """The entries that match `step` of `release`, the tightest bound first (table order among equal bounds)."""
    return sorted((Accept(*e) for e in ACCEPTED if e[0] == release and fnmatchcase(step, e[1])),
                  key=lambda e: e.max_ratio)


def _load_json(p: Path) -> dict | None:
    try:
        return json.loads(p.read_text())
    except (OSError, ValueError):
        return None


def _resolve_stage_path(root: Path, rel_path: str) -> Path:
    """Resolve canonical root-relative `rel_path` to `<root>/<rel_path>` when hot, else `<cold_dir>/<rel_path>`
    from `<root>/archived/stage=<S>.json` using stdlib only (DEC-98 (2), card A-35)."""
    hot = root / rel_path
    if hot.is_file():
        return hot
    stage = None
    for seg in rel_path.split("/")[:-1]:
        if seg.startswith("stage="):
            stage = seg[len("stage="):]
            break
    if stage:
        rec = _load_json(root / "archived" / f"stage={stage}.json")
        if isinstance(rec, dict) and isinstance(rec.get("cold_dir"), str) and rec["cold_dir"]:
            for item in rec.get("tiered_files") or ():
                if isinstance(item, dict) and item.get("path") == rel_path:
                    return Path(rec["cold_dir"]) / rel_path
    return hot


def _gene_call_outputs(root: Path, stage: str, table: str, gcv: str) -> list[Path]:
    rec = _load_json(root / "runs" / f"stage={stage}" / "genecall.json")
    if not rec:
        return []
    prefix = f"{table}/gene_call_version={gcv}/stage={stage}/"
    return [_resolve_stage_path(root, o["path"]) for o in rec.get("outputs", ())
            if o["path"].startswith(prefix) and o["path"].endswith(".parquet")]


def _argv_threads(argv: list | None) -> int | None:
    if not argv:
        return None
    for i, tok in enumerate(argv):
        if tok == "--threads" and i + 1 < len(argv):
            try:
                return int(argv[i + 1])
            except ValueError:
                return None
    return None


def _norm_tar_path(name: str) -> str:
    while name.startswith("./"):
        name = name[2:]
    return name


def _load_archived_plan_docs(root: Path, release: str) -> dict[str, dict]:
    """Stream `l2/cluster_plan/release=<release>/*.json` from `archived/release=<release>.json`'s tars (card A-34)."""
    apath = root / "archived" / f"release={release}.json"
    if not apath.is_file():
        return {}
    arch = _load_json(apath)
    if not isinstance(arch, dict):
        return {}
    prefix = f"l2/cluster_plan/release={release}/"
    wanted: set[str] = set()
    for item in arch.get("removed_plan_files") or ():
        raw_p = item.get("path") if isinstance(item, dict) else None
        if not isinstance(raw_p, str):
            continue
        norm = _norm_tar_path(raw_p)
        if norm.startswith(prefix) and norm.endswith(".json"):
            fname = norm[len(prefix):]
            if fname and "/" not in fname:
                wanted.add(norm)
    if not wanted:
        return {}
    found: dict[str, dict] = {}
    seen: set[str] = set()
    for t in arch.get("tars") or ():
        tar_raw = t.get("path") if isinstance(t, dict) else (t if isinstance(t, str) else None)
        if not isinstance(tar_raw, str) or not tar_raw.strip():
            continue
        tp = Path(tar_raw)
        if not tp.is_file():
            continue
        try:
            with open(tp, "rb") as fh, tarfile.open(fileobj=fh, mode="r|*") as tf:
                while True:
                    m = tf.next()
                    if m is None:
                        break
                    tf.members.clear()
                    name = _norm_tar_path(m.name)
                    if name not in wanted or name in seen or not m.isreg():
                        continue
                    mf = tf.extractfile(m)
                    if mf is None:
                        continue
                    data = mf.read()
                    try:
                        doc = json.loads(data.decode("utf-8"))
                    except (UnicodeDecodeError, ValueError):
                        doc = {}
                    found[name[len(prefix):]] = doc if isinstance(doc, dict) else {}
                    seen.add(name)
                    if seen >= wanted:
                        break
        except (tarfile.TarError, OSError, EOFError, ValueError):
            continue
        if seen >= wanted:
            break
    return found


def calibrate_earlier(root: Path, release: str) -> dict:
    """Summarize an earlier release's clustering calls and other release steps from its run records."""
    runs = root / "runs" / f"stage={release}"
    plans = root / "l2" / "cluster_plan" / f"release={release}"
    disk_jsons = sorted(p for p in plans.glob("*.json") if p.is_file()) if plans.is_dir() else []
    plan_docs: dict[str, dict] = {}
    if disk_jsons:
        for jf in disk_jsons:
            doc = _load_json(jf)
            plan_docs[jf.name] = doc if isinstance(doc, dict) else {}
    else:
        plan_docs = _load_archived_plan_docs(root, release)
    plan = plan_docs.get("cluster.plan.json") or {}
    seen: set[str] = set()
    calls = []
    part_rows: dict[str, list[dict]] = {}
    for cut_name in sorted(k for k in plan_docs if k.endswith(".cut.json")):
        call = cut_name[:-len(".cut.json")]
        cut = plan_docs[cut_name] or {}
        parts = cut.get("parts") or []
        rows = []
        for p, part in enumerate(parts):
            name = f"{call}.part-{p:05d}" if len(parts) > 1 else call
            r = _load_json(runs / f"{name}.json")
            seen.add(name)
            row = {"part": p, "estimate": round(part["cpu_min"], 3), "units": part.get("units"),
                   "keys": part.get("keys")}
            if r is not None:
                row["cpu_min"] = round(r["cpu_min"], 3)
                row["peak_rss_gb"] = round((r.get("peak_rss_bytes") or 0) / 1e9, 2)
            rows.append(row)
        meas = [x["cpu_min"] for x in rows if "cpu_min" in x]
        est = sum(x["estimate"] for x in rows)
        part_rows[call] = rows
        calls.append({
            "call": call,
            "parts": len(parts),
            "overhead_estimate": cut.get("overhead_cpu_min"),
            "keys_sum": sum(x["keys"] or 0 for x in rows),
            "units_sum": sum(x["units"] or 0 for x in rows),
            "estimate_sum": round(est, 2),
            "measured_sum": round(sum(meas), 2),
            "max_part_cpu_min": max(meas) if meas else None,
            "max_peak_rss_gb": max((x["peak_rss_gb"] for x in rows if "peak_rss_gb" in x), default=None),
        })
    others = []
    if runs.is_dir():
        for f in sorted(runs.glob("*.json")):
            name = f.name[:-len(".json")]
            if name.endswith(".publishing") or name in seen:
                continue
            r = _load_json(f)
            if r is not None and "cpu_min" in r:
                others.append({"step": name, "cpu_min": round(r["cpu_min"], 3),
                               "threads": _argv_threads(r.get("argv"))})
    return {"release": release, "proteins": plan.get("proteins"), "calls": calls, "others": others,
            "part_rows": part_rows}


def before(a) -> int:
    import duckdb
    import pyarrow.parquet as pq

    from biobox import catalog, profile as bprofile, stage as bs
    from biobox.l1.genecall import GENE_CALL_VERSION as GCV
    from biobox.l2 import cluster as l2

    root = Path(a.root)
    stages = [s for s in a.stages.split(",") if s]
    prof = bprofile.load(a.profile)
    mode = getattr(a, "cluster_method", None) or l2.DEFAULT_CLUSTERING_MODE
    l2._check_mode(mode)
    active_calls = {c.name for c in l2.calls(mode)}
    active_split_calls = {c.name for c in l2.calls(mode) if c.split}
    active_shared_index_calls = {c.name for c in l2.calls(mode) if c.shares_index}

    per_stage: dict[str, dict] = {}
    files_of: dict[str, list[Path]] = {}
    for s in stages:
        ps = _gene_call_outputs(root, s, "l0seq/protein_seq", GCV)
        fp = _gene_call_outputs(root, s, "l1/feature_protein", GCV)
        files_of[s] = ps
        per_stage[s] = {
            "protein_seq_rows": sum(pq.read_metadata(p).num_rows for p in ps if p.is_file()),
            "genes": sum(pq.read_metadata(p).num_rows for p in fp if p.is_file()),
        }

    rows, missing = bs.release_proteins(root, stages, GCV)
    if missing is not None or rows is None:
        raise SystemExit(f"release_proteins: missing gene-call record for stage {missing}")

    t_one = bs.cluster_cpu_min(rows)
    split = a.parts is not None or t_one > bs.SHARD_MARGIN * prof.cpu_min_per_process
    cut = l2.cut_of(
        a.parts,
        None if a.parts is not None else float(repr(bs.SHARD_MARGIN * prof.cpu_min_per_process)),
        None if prof.cluster_cpu_min_max is None else float(prof.cluster_cpu_min_max),
    )

    reuse_source = None
    reuse_reasons: dict[str, str] = {}
    plan_rels = l2._plan_releases(root)
    if plan_rels:
        inputs = l2.plan_inputs(root, a.release, GCV, stages, cut, mode=mode)
        for src in plan_rels:
            why = l2._source_problem(root, a.release, src, inputs)
            reuse_reasons[src] = "qualifies" if why is None else why
            if why is None and reuse_source is None:
                reuse_source = src

    genes_all = sum(per_stage[s]["genes"] for s in stages)
    earlier = a.earlier
    estages: list[str] = []
    if earlier:
        estages = catalog.read_release_def(root, earlier) or []

    factors: dict[str, float | None] = {}
    steps: dict[str, float] = {}
    calls_out: list[dict] = []
    part_max = 0.0
    total_proj = 0.0
    n_all: int | None = None
    n_old: int | None = None

    if earlier and estages and all(s in per_stage for s in estages):
        calib = calibrate_earlier(root, earlier)
        if any(files_of[s] for s in stages):
            Path(a.tmp).mkdir(parents=True, exist_ok=True)
            con = duckdb.connect(config={
                "threads": a.duck_threads, "memory_limit": "4GB",
                "temp_directory": str(a.tmp), "preserve_insertion_order": False,
            })

            def distinct(ss: list[str]) -> int:
                lit = "[" + ", ".join("'" + str(p).replace("'", "''") + "'" for s in ss for p in files_of[s]) + "]"
                return con.execute(
                    f"SELECT count(DISTINCT protein_uid) FROM read_parquet({lit}, hive_partitioning = false)"
                ).fetchone()[0]

            n_all = distinct(stages)
            n_old = distinct(estages)
            con.close()

        r = (n_all / n_old) if (n_all and n_old) else (rows / max(1, sum(per_stage[s]["protein_seq_rows"] for s in estages)))
        genes_old = max(1, sum(per_stage[s]["genes"] for s in estages))
        rg = genes_all / genes_old

        budget = cut.get("part_cpu_min") if a.parts is None else None
        projected_calls: dict[str, tuple[int, int, int, int]] = {}
        for c in calib["calls"]:
            name = c["call"]
            if name not in active_calls:
                continue
            rows_ = calib["part_rows"][name]
            k_old = len(rows_)
            u_old = sum(x["units"] or 0 for x in rows_)
            t_old = sum(x["keys"] or 0 for x in rows_)
            u_new = round(u_old * r)
            t_new = round(t_old * r)
            o_old = c["overhead_estimate"] or 0.0
            p_old = n_old or calib.get("proteins")
            # Card B-64: recompute the earlier release's expected cost under the current B-54 model so a
            # pre-B-54 earlier release (`rM.2`, `r26.11.1`) is calibrated on the same basis as post-B-54 cuts.
            if p_old and name in l2.CALL_FIT and u_old > 0:
                m_old = l2.call_cpu_min(name, p_old, u_old, targets=t_old or None) + k_old * o_old
            else:
                m_old = c["estimate_sum"]
            if n_all and n_old and name in l2.CALL_FIT and u_old > 0:
                work_new = l2.call_cpu_min(name, n_all, u_new, targets=t_new if t_old else None)
                oh_new = o_old * r
                if a.parts is not None:
                    k = a.parts
                elif budget is not None and budget > oh_new:
                    k = max(1, math.ceil(work_new / (budget - oh_new)))
                elif budget is not None:
                    k = 1
                else:
                    k = k_old
                m_new = work_new + k * oh_new
                g = m_new / m_old if m_old else r
            else:
                k = k_old if a.parts is None else a.parts
                g = r
            projected_calls[name] = (u_new, t_new, k, k_old)
            proj = c["measured_sum"] * g
            skew = (c["max_part_cpu_min"] / (c["measured_sum"] / k_old)) if (
                c["max_part_cpu_min"] and c["measured_sum"] and k_old
            ) else 1.0
            largest = (proj / max(1, k)) * skew
            raw_factor = (c["measured_sum"] / m_old) if m_old else 1.0
            # Do not calibrate tiny unjudged calls (< 24 CPU-min, e.g. 24-part rescorediagonal startup) or chase
            # single-release noise within ±15% of the B-54 model.
            if m_old < MIN_JUDGED_CPU_MIN or abs(raw_factor - 1.0) <= CALIBRATION_DEADBAND:
                factors[name] = 1.0
            else:
                factors[name] = round(raw_factor, 6)
            part_max = max(part_max, largest)
            total_proj += proj
            calls_out.append({
                "call": name, "parts": k, "measured_earlier": c["measured_sum"],
                "growth": round(g, 4), "projected": round(proj, 1),
                "largest_part_projected": round(largest, 1),
                "calibration_factor": factors[name],
                "raw_calibration_factor": round(raw_factor, 6),
                "peak_rss_gb_projected": round((c["max_peak_rss_gb"] or 0) * r, 1),
            })
        earlier_other_steps = {o["step"] for o in calib["others"]}
        earlier_has_level_finish = any(_FINISH_STEP_RE.fullmatch(s) is not None for s in earlier_other_steps)
        # Card B-79a: postings built in parts are one step for the projection: their records (`postings.<part>`
        # and the merge `postings`) summed under `postings`; `rates` judges each part against its own record.
        # Card B-79b: tokens built in parts likewise, under `tokens`.
        # Card A-43 (B-78b): a level's finish built in buckets (`cluster.finish.<level>.{tsv,aln,reps.part-*,
        # tables.part-*}` and the gather `cluster.finish.<level>`) likewise, under `cluster.finish.<level>` (scaled
        # by `r`).
        parted = set()
        for umbrella, (prefix, _) in PARTED_STEPS.items():
            got = [o for o in calib["others"] if o["step"].startswith(prefix)]
            if got:
                parted.add(umbrella)
                merge = next((o for o in calib["others"] if o["step"] == umbrella), None)
                steps[umbrella] = round((sum(o["cpu_min"] for o in got) + (merge["cpu_min"] if merge else 0.0)) * rg,
                                        3)
        for fs in FINISH_LEVEL_STEPS:
            got = [o for o in calib["others"] if _is_finish_substep(o["step"], fs)]
            if got:
                parted.add(fs)
                gather = next((o for o in calib["others"] if o["step"] == fs), None)
                steps[fs] = round((sum(o["cpu_min"] for o in got) + (gather["cpu_min"] if gather else 0.0)) * r, 3)
        for o in calib["others"]:
            step = o["step"]
            if (
                any(step.startswith(PARTED_STEPS[u][0]) for u in PARTED_STEPS)
                or any(_is_finish_substep(step, fs) for fs in FINISH_LEVEL_STEPS)
                or step in parted
            ):
                continue
            if step.startswith("cluster"):
                if step == "cluster":
                    if not earlier_has_level_finish:
                        # Card B-72 / A-27: unsplit earlier `cluster` splits ~50/50 across level finish steps;
                        # omit `cluster` so the lightweight B-72 publish step is not misjudged against unsplit finish.
                        half = round(0.5 * o["cpu_min"] * r, 3)
                        for fs in FINISH_LEVEL_STEPS:
                            steps[fs] = half
                        continue
                elif step == "cluster.plan" or step in FINISH_LEVEL_STEPS or step in active_calls:
                    pass
                elif step.endswith(".cut") and step[:-len(".cut")] in active_split_calls:
                    pass
                else:
                    continue
            if step.endswith(".cut"):
                call_name = step[:-len(".cut")]
                if call_name in SHARED_INDEX_PREFILTER_SENS and call_name in projected_calls:
                    u_new, t_new, k_new, k_old = projected_calls[call_name]
                    if k_new > 1:
                        steps[step] = round(
                            l2.createindex_cpu_min(u_new, t_new, SHARED_INDEX_PREFILTER_SENS[call_name]), 3
                        )
                    else:
                        steps[step] = round(o["cpu_min"] * r, 3) if k_old == 1 else 1.0
                    continue
            if step in GENE_SCALED_STEPS:
                scale = rg
            elif step.endswith(".kmermatcher") and o.get("threads") and a.cpus:
                scale = r * (
                    l2.kmermatcher_cpu_min(10_000_000, threads=a.cpus)
                    / l2.kmermatcher_cpu_min(10_000_000, threads=o["threads"])
                )
            else:
                scale = r
            steps[step] = round(o["cpu_min"] * scale, 3)
        for call_name, sens in SHARED_INDEX_PREFILTER_SENS.items():
            if call_name not in active_shared_index_calls:
                continue
            cut_step = f"{call_name}.cut"
            if cut_step not in steps and call_name in projected_calls:
                u_new, t_new, k_new, _ = projected_calls[call_name]
                if k_new > 1:
                    steps[cut_step] = round(l2.createindex_cpu_min(u_new, t_new, sens), 3)

    others_total = sum(v for k_, v in steps.items() if k_.startswith("cluster"))
    doc = {
        "release": a.release,
        "cluster_method": mode,
        "stages": stages,
        "earlier": earlier,
        "earlier_stages": estages,
        "measured": {
            "per_stage": per_stage,
            "protein_seq_rows": rows,
            "distinct_proteins": n_all,
            "distinct_proteins_earlier": n_old,
            "genes": genes_all,
            "label": "measured: Parquet footers and DuckDB count(DISTINCT) over genecall outputs",
        },
        "code": {
            "cluster_cpu_min_one_process": round(t_one, 2),
            "margin_cpu_min": round(bs.SHARD_MARGIN * prof.cpu_min_per_process, 2),
            "clusters_in_parts": split,
            "cut": cut,
            "reuse_source": reuse_source,
            "reuse_reasons": reuse_reasons,
            "label": "estimate: biobox.stage and biobox.l2.cluster",
        },
        "projection": {
            "cluster_cpu_min": 0.0 if reuse_source else round(total_proj + others_total if calls_out else t_one, 1),
            "largest_part_cpu_min": 0.0 if reuse_source else round(part_max, 1),
            "every_part_under_240": True if reuse_source else (part_max < 240),
            "calls": calls_out,
            "steps": steps,
            "factors": factors,
            "label": (
                f"derived: B-49 clustering reuse from {reuse_source}" if reuse_source
                else ("derived: scaled from earlier release" if calls_out else "estimate: uncalibrated cut estimates")
            ),
        },
    }
    print(json.dumps(doc, indent=1, sort_keys=True))
    return 0


def _parted_estimate(root: Path, release: str, step: str, umbrella: str) -> tuple[float | None, str | None]:
    """The estimate of a step of `umbrella` (postings, card B-79a; tokens, card B-79b) built in parts from its plan
    record (the first tape version by name that has it): `<umbrella>.plan` and the merge `<umbrella>` from the plan,
    a part from its own record. (None, None) when the release's step ran in one process (no plan)."""
    prefix, plan_dir = PARTED_STEPS[umbrella]
    base = Path(root).joinpath(*plan_dir, f"release={release}")
    if not base.is_dir():
        return None, None
    for tv_dir in sorted(p for p in base.iterdir() if p.is_dir()):
        plan = _load_json(tv_dir / "plan.json")
        if plan is None:
            continue
        est = plan.get("cpu_min_estimate") or {}
        if step in (umbrella, f"{umbrella}.plan"):
            key = "merge" if step == umbrella else "plan"
            if key in est:
                return float(est[key]), f"{umbrella} plan estimate ({key})"
            continue
        rec = _load_json(tv_dir / f"{step[len(prefix):]}.json")
        if rec is not None and "cpu_min_estimate" in rec:
            return float(rec["cpu_min_estimate"]), f"{umbrella} plan estimate (part record)"
    return None, None


def _postings_estimate(root: Path, release: str, step: str) -> tuple[float | None, str | None]:
    """Card B-79a: the estimate of a step of postings in parts (`_parted_estimate`)."""
    return _parted_estimate(root, release, step, "postings")


def _is_finish_substep(step: str, umbrella: str) -> bool:
    m = _FINISH_STEP_RE.fullmatch(step)
    return m is not None and f"cluster.finish.{m['level']}" == umbrella and step != umbrella


def _finish_estimate(plans: Path, step: str, cache: dict[str, dict]) -> tuple[float | None, str | None]:
    """Card A-43 (B-78b): the estimate of a parted `cluster.finish.<level>` step (`.tsv`, `.aln`,
    `.reps.part-<k>`, `.tables.part-<k>`, or the gather `cluster.finish.<level>`) from
    `l2/cluster_plan/release=<release>/cluster.finish.<level>.tsv.json` when `buckets > 1`.
    Returns `(None, None)` when the level ran in one process (`K == 1`, no `.tsv.json`)."""
    m = _FINISH_STEP_RE.fullmatch(step)
    if m is None:
        return None, None
    level = m["level"]
    if level not in cache:
        doc = _load_json(plans / f"cluster.finish.{level}.tsv.json")
        cache[level] = doc if isinstance(doc, dict) else {}
    tsv = cache[level]
    buckets = tsv.get("buckets")
    cpu_map = tsv.get("cpu_min")
    if (
        isinstance(buckets, bool)
        or not isinstance(buckets, int)
        or buckets <= 1
        or not isinstance(cpu_map, dict)
    ):
        return None, None
    if m["pre"]:
        key, kind = step, m["pre"]
    elif m["phase"]:
        k = int(m["k"])
        if k < 0 or k >= buckets:
            return None, None
        key, kind = f"cluster.finish.{level}.{m['phase']}", m["phase"]
    else:
        key, kind = step, "gather"
    val = cpu_map.get(key)
    if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
        return None, None
    return float(val), f"finish plan estimate ({kind}, {buckets} buckets)"


def check_rates(root: Path, release: str, est_path: Path, *, out_path: Path | None = None) -> dict:
    """Judge published run records of `release` under DEC-43 (>= 24 CPU-min), DEC-53 (outside 20%: over 1.20 or
    under 0.80) and DEC-64 (over 1.50 stops; over 1.20 and at or under 1.50 is recorded), less the records `ACCEPTED`
    names (card A-13)."""
    _check_accepted()
    named = any(e[0] == release for e in ACCEPTED)
    est = json.loads(Path(est_path).read_text())
    proj = est.get("projection", {})
    factors = proj.get("factors", {})
    steps = proj.get("steps", {})
    runs = Path(root) / "runs" / f"stage={release}"
    plans = Path(root) / "l2" / "cluster_plan" / f"release={release}"

    rows, over_bad, under_bad, bad, unknown, accepted, recorded = [], [], [], [], [], [], []
    cuts: dict[str, dict] = {}
    finish_tsvs: dict[str, dict] = {}
    run_files = sorted(runs.glob("*.json")) if runs.is_dir() else []
    run_names = {f.name[:-len(".json")] for f in run_files if not f.name.endswith(".publishing.json")}
    has_level_finish_runs = any(_FINISH_STEP_RE.fullmatch(rn) is not None for rn in run_names)
    legacy_unsplit_finish_est = (
        has_level_finish_runs
        and "cluster" in steps
        and not any(fs in steps for fs in FINISH_LEVEL_STEPS)
    )
    for f in run_files:
        if f.name.endswith(".publishing.json"):
            continue
        name = f.name[:-len(".json")]
        r = _load_json(f)
        if r is None or "cpu_min" not in r:
            continue
        e, basis = None, None
        call, _, part = name.partition(".part-")
        if part:
            if call not in cuts:
                cp = plans / f"{call}.cut.json"
                cuts[call] = _load_json(cp) or {}
            parts = cuts[call].get("parts", [])
            if parts and int(part) < len(parts):
                fac = factors.get(call) or 1.0
                e = parts[int(part)]["cpu_min"] * fac
                basis = f"cut estimate {parts[int(part)]['cpu_min']:.3f} x factor {fac}"
        elif name.endswith(".cut"):
            cut_doc = _load_json(plans / f"{name}.json") or {}
            parts = cut_doc.get("parts") or ()
            if ("index" in cut_doc or "index_cpu_min" in cut_doc) and len(parts) > 1:
                s = _cut_index_sens(name, cut_doc)
                residues = sum(p.get("units") or 0 for p in parts)
                targets = sum(p.get("keys") or 0 for p in parts)
                e = createindex_cpu_min(residues, targets, s)
                basis = f"cut createindex (-s {s}, {targets:,} targets)"
        elif (plans / f"{name}.cut.json").is_file() and name not in cuts:
            cut = _load_json(plans / f"{name}.cut.json") or {}
            if len(cut.get("parts", [])) == 1:
                fac = factors.get(name) or 1.0
                e = cut["parts"][0]["cpu_min"] * fac
                basis = f"one part: cut estimate x factor {fac}"
        for umbrella, (prefix, _) in PARTED_STEPS.items():
            if e is None and (name == umbrella or name.startswith(prefix)):
                e, basis = _parted_estimate(root, release, name, umbrella)
        if e is None:
            e, basis = _finish_estimate(plans, name, finish_tsvs)
        if e is None:
            if legacy_unsplit_finish_est and name in FINISH_LEVEL_STEPS:
                e, basis = 0.5 * steps["cluster"], "unsplit earlier cluster x 0.5"
            elif legacy_unsplit_finish_est and name == "cluster":
                pass  # lightweight B-72 publish step; not judged against legacy unsplit `cluster` estimate
            elif name in steps:
                e, basis = steps[name], "earlier record x ratio"

        row = {
            "step": name,
            "cpu_min": round(r["cpu_min"], 3),
            "wall_s": r.get("wall_s"),
            "peak_rss_gb": round((r.get("peak_rss_bytes") or 0) / 1e9, 2),
        }
        if e is None:
            unknown.append(name)
        else:
            ratio = r["cpu_min"] / e if e > 0 else float("inf")
            judged = e >= MIN_JUDGED_CPU_MIN
            row.update({"estimate": round(e, 3), "ratio": round(ratio, 3), "judged": judged, "basis": basis})
            if judged and ratio > RECORD_ABOVE:
                match = _matching(release, name) if named else []
                if match and row["ratio"] <= match[0].max_ratio:  # the reported ratio, as the decision row reads it
                    row["accepted"] = match[0].decision
                    accepted.append(row)
                if row["ratio"] <= STOP_ABOVE:  # DEC-64, on the reported ratio: recorded, the train goes on
                    recorded.append(row)
                elif "accepted" not in row:
                    if match:
                        row["accepted_bound_exceeded"] = {"decision": match[0].decision, "step": match[0].step,
                                                          "max_ratio": match[0].max_ratio}
                    over_bad.append(row)
                bad.append(row)
            elif judged and ratio < 1 - TOL:
                under_bad.append(row)
                bad.append(row)
        rows.append(row)

    judged = [x for x in rows if x.get("judged")]
    out = {
        "release": release,
        "records": len(rows),
        "judged": len(judged),
        "cpu_min": round(sum(x["cpu_min"] for x in rows), 2),
        "estimate_of_recorded": round(sum(x.get("estimate", 0) for x in rows), 2),
        "worst_over": max((x for x in judged if "accepted" not in x), key=lambda x: x["ratio"], default=None),
        "largest": max(rows, key=lambda x: x["cpu_min"], default=None),
        "over_20pct": over_bad,
        "recorded_over_20pct": recorded,
        "under_20pct": under_bad,
        "outside_20pct": bad,
        "no_estimate": unknown[-8:],
        "no_estimate_n": len(unknown),
        "exit_code": 3 if over_bad else 0,
    }
    if named:
        out["accepted_over_20pct"] = accepted
    if out_path is not None:
        Path(out_path).write_text(json.dumps({**out, "rows": rows}, indent=1, sort_keys=True))
    return out


def rates(a) -> int:
    try:
        _check_accepted()
    except AcceptedTableError as exc:
        print(f"train_est.py rates: the ACCEPTED table is refused, the train stops: {exc}", file=sys.stderr)
        print(json.dumps({"release": a.release, "accepted_table_error": str(exc)}, sort_keys=True))
        return 3
    out = check_rates(Path(a.root), a.release, Path(a.est), out_path=Path(a.out) if a.out else None)
    print(json.dumps({k: v for k, v in out.items() if k != "exit_code"}, sort_keys=True))
    return out["exit_code"]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Card C-46: release-train estimates and rate guard")
    ap.add_argument("mode", choices=("before", "rates"))
    ap.add_argument("--root", required=True)
    ap.add_argument("--release", required=True)
    ap.add_argument("--stages", default="")
    ap.add_argument("--earlier", default=None)
    ap.add_argument("--parts", type=int, default=None)
    ap.add_argument("--cluster-method", choices=CLUSTERING_MODES, default=DEFAULT_TRAIN_CLUSTER_METHOD)
    ap.add_argument("--profile")
    ap.add_argument("--jobs", type=int, default=None)
    ap.add_argument("--cpus", type=int, default=None)
    ap.add_argument("--tmp", default="/tmp/if2453/train/tmp/est")
    ap.add_argument("--duck-threads", type=int, default=2)
    ap.add_argument("--est")
    ap.add_argument("--out")
    a = ap.parse_args(argv)
    return {"before": before, "rates": rates}[a.mode](a)


if __name__ == "__main__":
    sys.exit(main())
