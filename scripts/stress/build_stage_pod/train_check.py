"""Card C-46: post-release verification, durable-backup file list (`root_added.tsv`), and announcement draft.

Host or image, standard library only; read-only on the data root:

    python3 -I train_check.py --root ROOT --before BEFORE.tsv --after AFTER.tsv \
        --release R --stages S0,S1 [--earlier PREV] [--manifest-hash HASH] \
        [--pack-id ID] [--examples-summary FILE] [--saturation-summary FILE] [--admitted ADMITTED.TSV] --out DIR

Card B-86d (DEC-109; planning/design/B-86_idle_backfill.md §3.3, §6): `--admitted` is the train's `admitted.tsv`, the
stage-libraries `bio-box backfill admit` published into the root at the train's start, before its before listing (so
they are not new in it). The check reports them under their own heading, apart from the build, with the backfill's
CPU-minutes; each one's run record must be admission's (its argv runs `biobox.backfill admit`) and list files that are
in the root with their bytes and sha256, and its domain files and ledger must be in the release's manifest (the
admitted stages are the train's). Their record and files are added to `root_added.tsv`, for the durable copy.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_listing(p: Path) -> dict[str, tuple[int, str]]:
    out: dict[str, tuple[int, str]] = {}
    for line in p.read_text().splitlines():
        if not line.strip():
            continue
        path, size, mtime = line.split("\t")
        out[path] = (int(size), mtime)
    return out


def names_release(path: str, rel: str) -> bool:
    parts = path.split("/")
    return (
        f"release={rel}" in parts
        or f"stage={rel}" in parts
        or any(p.startswith(f"release={rel}.") for p in parts)
    )


def read_admitted(path: Path, release: str) -> list[dict]:
    """The rows of `release` in the train's `admitted.tsv` (card B-86d), as dicts by its header."""
    lines = Path(path).read_text().splitlines()
    head = lines[0].split("\t") if lines else []
    rows = [dict(zip(head, ln.split("\t"))) for ln in lines[1:] if ln.strip()]
    return [r for r in rows if r.get("release") == release]


def admitted_by_backfill(rec: dict) -> bool:
    """`biobox.backfill.admitted_by_backfill`, with the standard library only: the argv runs `biobox.backfill admit`."""
    argv = [str(x) for x in (rec.get("argv") or [])]
    return any(argv[i:i + 2] == ["biobox.backfill", "admit"] for i in range(len(argv) - 1))


def summarize_saturation(sat: dict) -> str:
    tot = sat.get("totals", {})
    comp = tot.get("complete_orf", {})
    pairs = tot.get("syntenic_pairs", {})
    parts = [
        f"complete-ORF NR50 `{int(comp.get('s_obs', 0)):,}` "
        f"(`k>=3`: `{int(comp.get('ge3', 0)):,}`, `k>=5`: `{int(comp.get('ge5', 0)):,}`, "
        f"`C_hat={float(comp.get('c_hat', 1.0)):.4f}`, Chao1 `{float(comp.get('chao1', 0.0)):,.0f}`)",
        f"syntenic pairs `k>=3`: `{int(pairs.get('pairs_ge3', 0)):,}` "
        f"(`C_hat={float(pairs.get('c_hat_pairs', 1.0)):.4f}`)",
    ]
    se = sat.get("since_earlier")
    if isinstance(se, dict) and se.get("new_stages"):
        stages_str = ",".join(se["new_stages"])
        gbp = float(se.get("new_stored_gbp", 0.0))
        r3 = se.get("net_new_ge3_per_gbp")
        r3_str = f"`{float(r3):,.0f}`/Gbp: " if r3 is not None else ""
        pr3 = se.get("net_new_pairs_ge3_per_gbp")
        pr3_str = f" (`{float(pr3):,.0f}`/Gbp)" if pr3 is not None else ""
        parts.append(
            f"new over `{stages_str}` (`+{gbp:.2f}` Gbp): "
            f"`+{int(se.get('net_new_ge3', 0)):,}` `k>=3` NR50 "
            f"({r3_str}`{int(se.get('brand_new_ge3', 0)):,}` brand-new + "
            f"`{int(se.get('promoted_to_ge3', 0)):,}` promoted), "
            f"`+{int(se.get('net_new_pairs_ge3', 0)):,}` `k>=3` pairs{pr3_str}"
        )
    return "; ".join(parts)


def format_announcement(
    *,
    release: str,
    stages: list[str],
    earlier: str | None,
    manifest_hash: str | None,
    added_files: int,
    added_bytes: int,
    pack_id: str | None = None,
    examples_verdict: str | None = None,
    saturation_line: str | None = None,
    admitted_line: str | None = None,
) -> str:
    lines = [
        f"# Release `{release}` announcement draft",
        "",
        f"- **Release:** `{release}` (`--release latest` resolves here once verified with a search pack)",
        f"- **Stages ({len(stages)}):** `{','.join(stages)}`",
        f"- **Previous release:** `{earlier or 'none'}` (verified unchanged)",
        f"- **Manifest hash:** `{manifest_hash or '(see verify log)'}`",
        f"- **Files added to root:** `{added_files}` files, `{added_bytes:,}` bytes (listed in `root_added.tsv` for durable backup)",
    ]
    if pack_id:
        lines.append(f"- **Search pack:** `{pack_id}` (verified)")
    if examples_verdict:
        lines.append(f"- **Worked examples (`scripts/release_examples.sh`):** {examples_verdict}")
    if saturation_line:
        lines.append(f"- **Saturation (`release_saturation.py`):** {saturation_line}")
    if admitted_line:
        lines.append(f"- **Admitted from the backfill (card B-86d, apart from the build):** {admitted_line}")
    lines.extend([
        "",
        "## Suggested summary line",
        "",
        f"Release `{release}` is live over `{','.join(stages)}` (`{added_files}` files added, "
        f"`{added_bytes:,}` bytes, manifest hash `{manifest_hash or 'TBD'}`). "
        "All earlier releases verified unchanged; use `--release latest`.",
        "",
    ])
    return "\n".join(lines)


def run_check(
    *,
    root: Path,
    before: Path,
    after: Path,
    release: str,
    stages: list[str],
    earlier: str | None = None,
    manifest_hash: str | None = None,
    pack_id: str | None = None,
    examples_summary: Path | None = None,
    saturation_summary: Path | None = None,
    admitted: Path | None = None,
    out: Path,
) -> int:
    root = Path(root)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    report: list[str] = []
    failed: list[str] = []

    def say(s: str) -> None:
        report.append(s)
        print(s, flush=True)

    b0, b1 = read_listing(Path(before)), read_listing(Path(after))
    gone = sorted(p for p in b0 if p not in b1)
    changed = sorted(p for p in b0 if p in b1 and b0[p] != b1[p])
    new = sorted(p for p in b1 if p not in b0)
    stray = [p for p in new if not names_release(p, release)]

    say(
        f"1. listing: {len(b0)} files before, {len(b1)} after; {len(new)} new, "
        f"{len(gone)} gone, {len(changed)} changed in size or mtime; "
        f"{len(stray)} new files not naming {release}"
    )
    for p in (gone + changed + stray)[:20]:
        say(f"   PROBLEM: {p}")
    if gone or changed or stray:
        failed.append("listing")

    adm_rows = read_admitted(Path(admitted), release) if admitted and Path(admitted).is_file() else []
    adm_paths: list[str] = []  # card B-86d: each admitted record and the files it lists, for root_added.tsv
    adm_problems: list[str] = []
    adm_owned: list[tuple[str, list[str]]] = []  # (stage, domain and ledger files) to find in the manifest
    for r in adm_rows:
        rel = f"runs/stage={r.get('stage')}/domains-{r.get('library')}.json"
        try:
            rec = json.loads((root / rel).read_text())
        except (OSError, ValueError) as e:
            adm_problems.append(f"{rel}: cannot be read ({e})")
            continue
        if not admitted_by_backfill(rec):
            adm_problems.append(f"{rel}: not a record of `bio-box backfill admit` (its argv)")
        outs = rec.get("outputs") or []
        if str(len(outs)) != r.get("files"):
            adm_problems.append(f"{rel}: lists {len(outs)} files, admitted.tsv {r.get('files')}")
        adm_paths.append(rel)
        for o in outs:
            fp = root / o["path"]
            if not fp.is_file() or fp.stat().st_size != o["bytes"] or sha256_file(fp) != o.get("sha256"):
                adm_problems.append(f"{o['path']}: missing, or its bytes or sha256 differ from {rel}")
                continue
            adm_paths.append(o["path"])
        adm_owned.append((str(r.get("stage")), [o["path"] for o in outs if o["path"].startswith(("l1/domains/",
                                                                                               "ledger/"))]))

    total_bytes = 0
    tsv_path = out / "root_added.tsv"
    with open(tsv_path, "w") as fh:
        fh.write("path\tbytes\tsha256\n")
        for p in new:
            fp = root / p
            sz = fp.stat().st_size
            total_bytes += sz
            fh.write(f"{p}\t{sz}\t{sha256_file(fp)}\n")
        for p in sorted(set(adm_paths) - set(new)):
            fp = root / p
            fh.write(f"{p}\t{fp.stat().st_size}\t{sha256_file(fp)}\n")
    say(f"2. root_added.tsv: {len(new)} files, {total_bytes:,} bytes"
        + (f"; and the {len(set(adm_paths) - set(new))} files admitted from the backfill" if adm_paths else ""))

    man_path = root / "manifests" / f"release={release}.json"
    man_info: dict = {}
    if not man_path.is_file():
        say(f"3. manifest: MISSING ({man_path})")
        failed.append("manifest_missing")
    else:
        man = json.loads(man_path.read_text())
        man_info = {
            "stages": man.get("stages"),
            "files": len(man.get("files", ())),
            "artifacts": len(man.get("artifacts", ())),
        }
        say(f"3. manifest: stages {man_info['stages']}, {man_info['files']} table files, {man_info['artifacts']} artifacts")
        if man.get("stages") != stages:
            say(f"   PROBLEM: manifest stages {man.get('stages')} != expected {stages}")
            failed.append("manifest_stages")

    admitted_line = None
    if adm_rows:
        in_man = {f.get("path") for f in man.get("files", ())} if man_info else set()
        for st, paths in adm_owned:
            if st not in stages:
                adm_problems.append(f"stage {st} was admitted but is not a stage of {release}")
            for q in paths:
                if man_info and q not in in_man:
                    adm_problems.append(f"{q}: admitted, not in the manifest of {release}")
        cpu = sum(float(r.get("backfill_cpu_min") or 0) for r in adm_rows)
        n_files = sum(int(r.get("files") or 0) for r in adm_rows)
        n_bytes = sum(int(r.get("bytes") or 0) for r in adm_rows)
        say(f"4. admitted from the backfill (card B-86d, apart from the build): {len(adm_rows)} stage-libraries, "
            f"{n_files} files, {n_bytes:,} bytes, {cpu:,.2f} CPU-minutes of the backfill")
        for r in adm_rows:
            say(f"   {r.get('stage')} {r.get('library')}: {r.get('files')} files, {int(r.get('bytes') or 0):,} bytes, "
                f"{float(r.get('backfill_cpu_min') or 0):,.2f} CPU-minutes")
        for q in adm_problems[:20]:
            say(f"   PROBLEM: {q}")
        if adm_problems:
            failed.append("admitted")
        admitted_line = (", ".join(f"`{r.get('stage')}` `{r.get('library')}`" for r in adm_rows)
                         + f" ({n_files} files, {n_bytes:,} bytes, {cpu:,.2f} CPU-minutes of the backfill)")

    examples_verdict = None
    if examples_summary and Path(examples_summary).is_file():
        rows = [ln.split("\t") for ln in Path(examples_summary).read_text().splitlines()[1:] if ln.strip()]
        counts: dict[str, int] = {}
        for r in rows:
            if len(r) >= 6:
                counts[r[5]] = counts.get(r[5], 0) + 1
        examples_verdict = ", ".join(f"{v} {k}" for k, v in sorted(counts.items()))

    saturation_line = None
    if saturation_summary and Path(saturation_summary).is_file():
        saturation_line = summarize_saturation(json.loads(Path(saturation_summary).read_text()))

    ann_text = format_announcement(
        release=release,
        stages=stages,
        earlier=earlier,
        manifest_hash=manifest_hash,
        added_files=len(new),
        added_bytes=total_bytes,
        pack_id=pack_id,
        examples_verdict=examples_verdict,
        saturation_line=saturation_line,
        admitted_line=admitted_line,
    )
    (out / "announcement.md").write_text(ann_text)

    summary = {
        "release": release,
        "stages": stages,
        "earlier": earlier,
        "manifest_hash": manifest_hash,
        "pack_id": pack_id,
        "added": {"files": len(new), "bytes": total_bytes},
        "gone": len(gone),
        "changed": len(changed),
        "stray": len(stray),
        "manifest": man_info,
        "admitted": adm_rows or None,
        "admitted_problems": adm_problems,
        "failed": failed,
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=1, sort_keys=True))
    say(f"checks: {'all pass' if not failed else 'FAILED: ' + ', '.join(failed)}")
    (out / "report.txt").write_text("\n".join(report) + "\n")
    return 0 if not failed else 1


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Card C-46: post-release check, root_added.tsv, and announcement draft")
    ap.add_argument("--root", required=True, type=Path)
    ap.add_argument("--before", required=True, type=Path)
    ap.add_argument("--after", required=True, type=Path)
    ap.add_argument("--release", required=True)
    ap.add_argument("--stages", required=True)
    ap.add_argument("--earlier", default=None)
    ap.add_argument("--manifest-hash", default=None)
    ap.add_argument("--pack-id", default=None)
    ap.add_argument("--examples-summary", type=Path, default=None)
    ap.add_argument("--saturation-summary", type=Path, default=None)
    ap.add_argument("--admitted", type=Path, default=None, help="the train's admitted.tsv (card B-86d)")
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args(argv)
    stages = [s for s in a.stages.split(",") if s]
    return run_check(
        root=a.root,
        before=a.before,
        after=a.after,
        release=a.release,
        stages=stages,
        earlier=a.earlier,
        manifest_hash=a.manifest_hash,
        pack_id=a.pack_id,
        examples_summary=a.examples_summary,
        saturation_summary=a.saturation_summary,
        admitted=a.admitted,
        out=a.out,
    )


if __name__ == "__main__":
    sys.exit(main())
