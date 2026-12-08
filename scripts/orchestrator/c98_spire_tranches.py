"""Card C-98 (DEC-106 (1)): cut SPIRE's samples not yet taken into tranches, highest-yield habitats first, and write
the job lists `fetch_to_tower.sh` reads.

    python c98_spire_tranches.py run --tables-dir /tmp/if2453/s3/spire/tables \
        --pilot-stats planning/measurements/2026-11-18_spire_pilot/contigs/sample_contig_stats.tsv \
        --yields planning/measurements/2026-11-18_spire_pilot/novelty/novelty_by_habitat1.tsv \
        --exclude planning/measurements/2026-11-20_spire_tranche_1/select/selection.tsv \
        --exclude planning/measurements/2026-11-18_spire_pilot/select/pilot_selection.tsv \
        --max-bp 350000000000 --max-wire-bytes 1000000000000 --out-dir DIR
    python c98_spire_tranches.py jobs --selection DIR/tranche_2/selection.tsv --name SPIRE_SPX/tranche_2 \
        --licence "CC BY-SA 4.0" --out scripts/orchestrator/tower_jobs/28_spx2_tranche_2.tsv

The rule:
1. Universe: SPIRE v1 study samples (`c42_select.merge_sample_tables`, rows with `in_study_tsv`), as tranche 1.
2. Level-1 habitats in order of card C-42's measured novel NR50 clusters per Gbp (`novelty_by_habitat1.tsv`,
   column `novel_per_gbp`), highest first (ties by name); a habitat without a figure comes after all that have one,
   by name.
3. Within a habitat, the order of tranche 1 (`c48e_select.tranche_order` on that habitat alone, seed 20261120):
   studies in turn within a level-2 stratum, strata interleaved by Webster's divisor method on sqrt(N_h). Webster's
   sequence restricted to some strata is the sequence of those strata alone, so for aquatic and terrestrial this is
   tranche 1's joint order with the other habitat's samples left out. A sample without a published assembly size is
   not ordered: it is listed apart (`no_assembly_size.tsv`), as tranche 1 did.
4. Contigs and bases at >= 5 kb per sample (*estimate*): `c48e_select.estimate_5k` (the k = 15 pilot samples nearest
   in ln(N50), ratio of sums, times the published assembly size). The pilot samples it learns from: for aquatic and
   terrestrial the pilot's aquatic and terrestrial samples together (tranche 1's pool, so the estimates equal tranche
   1's remainder file); for any other habitat the pilot's samples of that habitat alone.
5. Download bytes per sample (*estimate*): the published assembly size times SPX1's measured gzip bytes per assembled
   base (75,267,693,104 / 243,047,507,220).
6. Samples of `--exclude` lists (SPX1's selection, the pilot's) are skipped; the order is not recomputed. Tranches are
   numbered from 2 (tranche 1 is SPX1). Each tranche is the longest run of the order, from where the previous one
   ended, whose estimated bases at >= 5 kb stay within `--max-bp` and estimated download bytes within
   `--max-wire-bytes`; a sample larger than a cap alone is refused.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import importlib.util
import io
import json
import sys
import urllib.parse
from collections import defaultdict
from collections.abc import Iterable
from pathlib import Path

SEED = 20261120
K = 15
FIRST_TRANCHE = 2
SPX1_WIRE_BYTES = 75_267_693_104  # measured, sources.yaml spire_tranche_1
SPX1_ASSEMBLED_BP = 243_047_507_220  # measured, 2026-11-20_spire_tranche_1.md section 4
WIRE_PER_BP = SPX1_WIRE_BYTES / SPX1_ASSEMBLED_BP
URL = "https://spire.embl.de/download_assembly/{sample_id}"
POOLED = ("aquatic", "terrestrial")
FILE_OK = set("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_.,=+()-")

STAGE_DIR = Path(__file__).resolve().parents[1] / "stress" / "build_stage_pod"


def _c48e():
    name = "c48e_select"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, STAGE_DIR / f"{name}.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def habitat_order(habitats: Iterable[str], yields: dict[str, float]) -> list[str]:
    """Habitats by yield, highest first (ties by name); those without a figure last, by name."""
    hs = sorted(set(habitats))
    have = sorted((h for h in hs if h in yields), key=lambda h: (-float(yields[h]), h))
    return have + [h for h in hs if h not in yields]


def order_all(samples: Iterable[dict], yields: dict[str, float], seed: int = SEED) -> tuple[list[dict], list[dict]]:
    """(ordered sized samples of every habitat, samples without a published size), a pure function of the rows."""
    c48e = _c48e()
    rows = sorted((dict(r) for r in samples), key=lambda r: r["sample_id"])
    out: list[dict] = []
    unsized: list[dict] = []
    for rank, h in enumerate(habitat_order({r["habitat"] for r in rows}, yields), 1):
        order, uns = c48e.tranche_order(rows, (h,), seed)
        y = yields.get(h)
        for r in order:
            out.append({**r, "habitat_rank": rank, "habitat_novel_nr50_per_gbp": y})
        unsized.extend({**r, "habitat_rank": rank} for r in uns)
    for i, r in enumerate(out, 1):
        r["order_rank"] = i
    unsized.sort(key=lambda r: (r["habitat_rank"], r["habitat2"], r["sample_id"]))
    return out, unsized


def pool_of(habitat: str) -> str:
    return "+".join(POOLED) if habitat in POOLED else habitat


def estimate(ordered: list[dict], train: list[dict], k: int = K) -> list[dict]:
    """`c48e_select.estimate_5k` per habitat pool (module docstring, item 4); rows keep the order."""
    c48e = _c48e()
    by_pool: dict[str, list[dict]] = defaultdict(list)
    for t in sorted(train, key=lambda t: t["sample_id"]):
        by_pool[pool_of(t["habitat"])].append(t)
    rows_by_pool: dict[str, list[dict]] = defaultdict(list)
    for r in ordered:
        rows_by_pool[pool_of(r["habitat"])].append(r)
    done: dict[str, dict] = {}
    for p in sorted(rows_by_pool):
        for e in c48e.estimate_5k(rows_by_pool[p], by_pool.get(p, []), k):
            done[e["sample_id"]] = {**e, "estimate_pool": p}
    return [done[r["sample_id"]] for r in ordered]


def cut(est: list[dict], exclude: set[str], max_bp: int, max_wire_bytes: int, wire_per_bp: float = WIRE_PER_BP
        ) -> list[list[dict]]:
    """Tranches (module docstring, items 5 and 6)."""
    tranches: list[list[dict]] = []
    cur: list[dict] = []
    bp = wire = 0
    for r in est:
        if r["sample_id"] in exclude:
            continue
        rb = int(r["est_bp_ge_5000"])
        rw = round(int(r["assembly_bp"]) * wire_per_bp)
        if rb > max_bp or rw > max_wire_bytes:
            raise ValueError(f"sample {r['sample_id']} alone exceeds a cap ({rb} bp at >= 5 kb, {rw} bytes)")
        if cur and (bp + rb > max_bp or wire + rw > max_wire_bytes):
            tranches.append(cur)
            cur, bp, wire = [], 0, 0
        bp, wire = bp + rb, wire + rw
        cur.append({**r, "tranche": FIRST_TRANCHE + len(tranches), "est_wire_bytes": rw,
                    "cum_est_bp_ge_5000": bp, "cum_est_wire_bytes": wire})
    if cur:
        tranches.append(cur)
    return tranches


# --- files -------------------------------------------------------------------------------------------------------

SEL_COLS = ["order_rank", "sample_id", "study", "habitat", "habitat2", "habitat_rank", "habitat_novel_nr50_per_gbp",
            "stratum_n", "stratum_rank", "assembly_bp", "assembly_n50", "est_n_ge_5000", "est_bp_ge_5000",
            "est_source", "estimate_pool", "est_wire_bytes", "tranche", "cum_est_bp_ge_5000", "cum_est_wire_bytes"]
UNSIZED_COLS = ["sample_id", "study", "habitat", "habitat2", "habitat_rank", "stratum_n"]


def _tsv(rows: list[dict], cols: list[str]) -> bytes:
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
    w.writeheader()
    for r in rows:
        w.writerow({c: ("" if r.get(c) is None else r.get(c)) for c in cols})
    return buf.getvalue().encode()


def _put(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp")
    tmp.write_bytes(data)
    tmp.replace(path)


def tranche_rows(tranches: list[list[dict]]) -> list[dict]:
    """One summary row per tranche."""
    out = []
    for t in tranches:
        habs: dict[str, int] = {}  # in the order the tranche reaches them
        for r in t:
            habs[r["habitat"]] = habs.get(r["habitat"], 0) + 1
        out.append({
            "tranche": t[0]["tranche"], "samples": len(t), "first_order_rank": t[0]["order_rank"],
            "last_order_rank": t[-1]["order_rank"],
            "habitats": ",".join(f"{h}:{n}" for h, n in habs.items()),
            "strata": len({r["habitat2"] for r in t}), "studies": len({r["study"] for r in t}),
            "assembly_bp": sum(int(r["assembly_bp"]) for r in t),
            "est_n_ge_5000": sum(int(r["est_n_ge_5000"]) for r in t),
            "est_bp_ge_5000": sum(int(r["est_bp_ge_5000"]) for r in t),
            "est_wire_bytes": sum(int(r["est_wire_bytes"]) for r in t),
        })
    return out


TRANCHE_COLS = ["tranche", "samples", "first_order_rank", "last_order_rank", "habitats", "strata", "studies",
                "assembly_bp", "est_n_ge_5000", "est_bp_ge_5000", "est_wire_bytes"]


def write_plan(out_dir: Path, tranches: list[list[dict]], unsized: list[dict], summary: dict) -> None:
    """`tranche_<k>/selection.tsv` per tranche, `tranches.tsv`, `no_assembly_size.tsv`, `summary.json`, and
    `SHA256SUMS` over all of them (no time, host or path in any)."""
    out_dir = Path(out_dir)
    files: dict[str, bytes] = {}
    for t in tranches:
        files[f"tranche_{t[0]['tranche']}/selection.tsv"] = _tsv(t, SEL_COLS)
    files["tranches.tsv"] = _tsv(tranche_rows(tranches), TRANCHE_COLS)
    files["no_assembly_size.tsv"] = _tsv(unsized, UNSIZED_COLS)
    files["summary.json"] = (json.dumps(summary, indent=2, sort_keys=True) + "\n").encode()
    for name in sorted(files):
        _put(out_dir / name, files[name])
    sums = "".join(f"{hashlib.sha256(files[n]).hexdigest()}  {n}\n" for n in sorted(files))
    _put(out_dir / "SHA256SUMS", sums.encode())


def job_list(rows: list[dict], name: str, licence: str, header: Iterable[str] = ()) -> str:
    """The five-field job list of `fetch_to_tower.sh`: `<name> <file> <url> - <licence>`, one line per sample."""
    lines = [f"# {h}" for h in header]
    for r in rows:
        sid = r["sample_id"]
        f = f"{sid}.fa.gz"
        if not sid or sid[0] == "-" or set(sid) - FILE_OK:
            raise ValueError(f"sample id {sid!r} is unfit for a file name")
        lines.append("\t".join([name, f, URL.format(sample_id=urllib.parse.quote(sid, safe="")), "-", licence]))
    return "\n".join(lines) + "\n"


# --- the commands ------------------------------------------------------------------------------------------------


def _read_ids(path: Path) -> set[str]:
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="") as fh:
        return {r["sample_id"] for r in csv.DictReader(fh, delimiter="\t")}


def load_yields(path: Path) -> dict[str, float]:
    with open(path, newline="") as fh:
        return {r["habitat"]: float(r["novel_per_gbp"]) for r in csv.DictReader(fh, delimiter="\t")}


def cmd_run(a: argparse.Namespace) -> int:
    c48e = _c48e()
    c42 = c48e._sibling("c42_select")
    tdir = Path(a.tables_dir)
    merged = c42.merge_sample_tables(c42._load_study_tsvs(tdir / "study_tsv", tdir / "studies.html"),
                                     c42._load_api_samples(tdir / "api_samples"),
                                     c42._load_mag_bp(tdir / "spire_v1_genome_metadata.tsv.gz"))
    spire = [r for r in merged if r["in_study_tsv"]]
    by_id = {r["sample_id"]: r for r in spire}
    yields = load_yields(Path(a.yields))

    train = []
    with open(a.pilot_stats, newline="") as fh:
        for s in sorted(csv.DictReader(fh, delimiter="\t"), key=lambda r: r["sample_id"]):
            r = by_id.get(s["sample_id"])
            if r is None or int(s["total_bp"]) <= 0:
                continue
            train.append({"sample_id": s["sample_id"], "habitat": r["habitat"], "assembly_n50": r["assembly_n50"],
                          "total_bp": int(s["total_bp"]), "bp_ge_5000": int(s["bp_ge_5000"]),
                          "n_ge_5000": int(s["n_ge_5000"])})

    excl_by_list = {}
    exclude: set[str] = set()
    for p in a.exclude or []:
        ids = _read_ids(Path(p))
        excl_by_list[Path(p).name] = len(ids)
        exclude |= ids

    order, unsized = order_all(spire, yields, a.seed)
    est = estimate(order, train, a.k)
    tranches = cut(est, exclude, a.max_bp, a.max_wire_bytes, WIRE_PER_BP)
    unsized_left = [r for r in unsized if r["sample_id"] not in exclude]

    by_hab: dict[str, dict] = {}
    for h in habitat_order({r["habitat"] for r in spire}, yields):
        rows = [r for r in est if r["habitat"] == h and r["sample_id"] not in exclude]
        by_hab[h] = {
            "novel_nr50_per_gbp": yields.get(h),
            "study_samples": sum(1 for r in spire if r["habitat"] == h),
            "excluded": sum(1 for r in spire if r["habitat"] == h and r["sample_id"] in exclude),
            "ordered_left": len(rows),
            "no_assembly_size_left": sum(1 for r in unsized_left if r["habitat"] == h),
            "assembly_bp_left": sum(int(r["assembly_bp"]) for r in rows),
            "est_n_ge_5000_left": sum(int(r["est_n_ge_5000"]) for r in rows),
            "est_bp_ge_5000_left": sum(int(r["est_bp_ge_5000"]) for r in rows),
            "est_wire_bytes_left": round(sum(int(r["assembly_bp"]) for r in rows) * WIRE_PER_BP),
            "pilot_train_samples": sum(1 for t in train if pool_of(t["habitat"]) == pool_of(h)),
        }
    left = [r for t in tranches for r in t]
    summary = {
        "card": "C-98",
        "rule": __doc__.split("The rule:", 1)[1].strip(),
        "seed": a.seed,
        "k_nearest_n50": a.k,
        "caps": {"max_bp_ge_5000": a.max_bp, "max_wire_bytes": a.max_wire_bytes},
        "wire_bytes_per_assembled_bp": {"value": WIRE_PER_BP, "numerator": SPX1_WIRE_BYTES,
                                        "denominator": SPX1_ASSEMBLED_BP},
        "spire_study_samples": len(spire),
        "excluded_lists": excl_by_list,
        "excluded_distinct": len(exclude),
        "excluded_in_universe": sum(1 for r in spire if r["sample_id"] in exclude),
        "train_pilot_samples": len(train),
        "habitat_order": list(by_hab),
        "by_habitat": by_hab,
        "tranches": len(tranches),
        "samples_in_tranches": len(left),
        "assembly_bp_in_tranches": sum(int(r["assembly_bp"]) for r in left),
        "est_n_ge_5000_in_tranches": sum(int(r["est_n_ge_5000"]) for r in left),
        "est_bp_ge_5000_in_tranches": sum(int(r["est_bp_ge_5000"]) for r in left),
        "est_wire_bytes_in_tranches": sum(int(r["est_wire_bytes"]) for r in left),
        "no_assembly_size_left": len(unsized_left),
        "tranche_rows": tranche_rows(tranches),
    }
    write_plan(Path(a.out_dir), tranches, unsized_left, summary)
    print(json.dumps({k: v for k, v in summary.items() if k not in ("rule", "tranche_rows")}))
    return 0


def cmd_jobs(a: argparse.Namespace) -> int:
    with open(a.selection, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    sel_sha = hashlib.sha256(Path(a.selection).read_bytes()).hexdigest()
    header = list(a.header or []) + [f"selection {Path(a.selection).name} sha256 {sel_sha}, {len(rows)} samples"]
    _put(Path(a.out), job_list(rows, a.name, a.licence, header).encode())
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("run")
    p.add_argument("--tables-dir", required=True)
    p.add_argument("--pilot-stats", required=True)
    p.add_argument("--yields", required=True)
    p.add_argument("--exclude", action="append")
    p.add_argument("--max-bp", type=int, required=True)
    p.add_argument("--max-wire-bytes", type=int, required=True)
    p.add_argument("--seed", type=int, default=SEED)
    p.add_argument("--k", type=int, default=K)
    p.add_argument("--out-dir", required=True)
    j = sub.add_parser("jobs")
    j.add_argument("--selection", required=True)
    j.add_argument("--name", required=True)
    j.add_argument("--licence", required=True)
    j.add_argument("--header", action="append")
    j.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    return cmd_run(a) if a.cmd == "run" else cmd_jobs(a)


if __name__ == "__main__":
    sys.exit(main())
