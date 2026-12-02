"""Ring R2: hermetic HTTP Range + seekable zstd + external hmmsearch oracle + SQL pruning + 100x RSS tests (card W-48)."""

from __future__ import annotations

import gzip
import hashlib
import http.server
import io
import json
import os
import random
import re
import shutil
import subprocess
import sys
import threading
import urllib.parse
from compression import zstd
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from biobox import catalog, cli, dim, ids
from biobox import io as bio
from biobox.l0seq import SourceObject, ingest
from biobox.l0seq.inputs import GenomeInput, write_genome_input
from biobox.l1 import genecall, igr
from biobox.l1.genecall import GENE_CALL_VERSION as V
from biobox.l3 import postings, tapes, tokens
from biobox.registry.schemas import table
from biobox.search import engine, logan, pack, results

pytestmark = [pytest.mark.r2, pytest.mark.covers("W-48", "C-64", "W-28", "W-29", "S-03")]

REPO = Path(__file__).resolve().parents[2]

_CODON = {
    "A": "GCT", "C": "TGC", "D": "GAT", "E": "GAA", "F": "TTC", "G": "GGT", "H": "CAT", "I": "ATC",
    "K": "AAA", "L": "CTG", "M": "ATG", "N": "AAC", "P": "CCG", "Q": "CAG", "R": "CGT", "S": "TCT",
    "T": "ACT", "V": "GTT", "W": "TGG", "Y": "TAC",
}


def _rand_aa(seed: int, length: int) -> str:
    rng = random.Random(seed)
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    return "M" + "".join(rng.choice(alphabet) for _ in range(length - 1))


def _to_dna(aa: str) -> str:
    return "".join(_CODON[c] for c in aa) + "TAA"


def _spacer_dna(seed: int, bp: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(bp))


def _make_contig_dna(proteins: list[str], *, gap_bp: int = 120, pad_bp: int = 450, seed: int = 1) -> str:
    parts = [_spacer_dna(seed, pad_bp)]
    for i, aa in enumerate(proteins):
        parts.append("AGGAGGTAAAAAAA" + _to_dna(aa))
        parts.append(_spacer_dna(seed + 100 + i, gap_bp))
    parts.append(_spacer_dna(seed + 999, pad_bp))
    return "".join(parts)


def _hmm_bytes(name: str, seq: str, *, acc: str | None = None, ga: tuple[float, float] | None = None) -> bytes:
    hmm = engine.build_from_sequence(name, seq)
    if acc is not None:
        hmm.accession = acc.encode()
    if ga is not None:
        hmm.cutoffs.gathering = ga
    buf = io.BytesIO()
    hmm.write(buf)
    return buf.getvalue()


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _build_stage(root: Path, stage: str, contigs: list[tuple[str, str, bool, str]], tmp: Path) -> None:
    fa = tmp / f"{stage}.fna"
    lines = []
    for acc, dna, _, _ in contigs:
        lines += [f">{acc}", dna]
    fa.write_text("\n".join(lines) + "\n", encoding="utf-8")
    ingest([SourceObject(fa, "w48syn", "1")], root, stage)
    genomes = []
    for _, dna, circ, kind in contigs:
        cu = ids.contig_uid(dna.encode("ascii"))
        genomes.append(GenomeInput((cu,), 11, kind=kind, circular=(cu,) if circ else ()))
    write_genome_input(root, stage, genomes)
    genecall.run(root, stage)
    igr.run(root, stage)
    tapes.run(root, stage)


def _finalize_release(root: Path, release: str, stages: list[str], packs: Path) -> None:
    catalog.define_release(root, release, stages)
    dim.run(root, release, stages)
    tokens.run(root, release, stages, V, without_clusters=True)
    postings.run(root, release, stages, V)
    man = catalog.build_manifest(root, release, stages)
    catalog.write_manifest(man, catalog.manifest_path(root, release))
    catalog.generate_catalog(man, catalog.catalog_path(root, release))
    pack.build(root, release, packs=packs)


def _external_hmmsearch_oracle(hmm_files: list[Path], faa: Path, out_domtbl: Path) -> set[tuple[str, str, int, int]]:
    hmmsearch = shutil.which("hmmsearch")
    if not hmmsearch:
        pytest.skip("hmmsearch binary not on PATH")
    combined = out_domtbl.parent / "oracle_combined.hmm"
    combined.write_bytes(b"".join(p.read_bytes() for p in hmm_files))
    subprocess.run(
        [
            hmmsearch, "--cpu", "1", "-Z", "100000000", "--domZ", "100000000", "--cut_ga",
            "--domtblout", str(out_domtbl), "-o", os.devnull, str(combined), str(faa),
        ],
        check=True,
    )
    hits = set()
    for line in out_domtbl.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("#"):
            continue
        f = line.split()
        tname, qname, qacc = f[0], f[3], f[4]
        qkey = qacc if qacc != "-" else qname
        hits.add((tname, qkey, int(f[19]) - 1, int(f[20])))
    return hits


@pytest.fixture(scope="module")
def w48_world(tmp_path_factory):
    """Hermetic micro release + multi-frame seekable zstd Logan store + loopback HTTP Range/Pebblescout/ENA server."""
    base = tmp_path_factory.mktemp("w48_world")
    root = base / "root"
    packs = base / "packs"
    runs = base / "runs"
    work = base / "work"
    hmms_dir = base / "hmms"
    logan_dir = base / "logan_pub"
    hmms_dir.mkdir()
    (logan_dir / "p").mkdir(parents=True)
    (logan_dir / "c").mkdir(parents=True)

    seq_m1 = _rand_aa(1101, 155)
    seq_m2 = _rand_aa(2202, 155)
    seq_partner = _rand_aa(3303, 150)
    seq_decoy = _rand_aa(4404, 155)
    seq_bg1 = _rand_aa(5505, 160)
    seq_bg2 = _rand_aa(6606, 160)

    # S0 contigs in release rW48.1:
    # 1. C_TRUNC: truncated linear fragment carrying ONLY M1 (missing M2!)
    c_trunc_dna = _make_contig_dna([seq_m1, seq_bg1], pad_bp=400, seed=10)
    # 2. C_SHARED: circular contig carrying M1 + M2 already in release rW48.1
    c_shared_dna = _make_contig_dna([seq_bg2, seq_m1, seq_m2], pad_bp=400, seed=20)

    _build_stage(
        root, "S0",
        [("C_TRUNC", c_trunc_dna, False, "prokaryote"), ("C_SHARED", c_shared_dna, True, "plasmid")],
        base,
    )
    _finalize_release(root, "rW48.1", ["S0"], packs)

    # HMMs: target panel (M1 + M2), decoy (DECOY1), and neighbor annotation library (PF99999.1 PartnerX)
    hmm_m12 = hmms_dir / "panel_m12.hmm"
    hmm_m12.write_bytes(
        _hmm_bytes("Model1", seq_m1, acc="M1", ga=(30.0, 25.0))
        + _hmm_bytes("Model2", seq_m2, acc="M2", ga=(30.0, 25.0))
    )
    hmm_decoy = hmms_dir / "decoy.hmm"
    hmm_decoy.write_bytes(_hmm_bytes("DecoyRdRP", seq_decoy, acc="DECOY1", ga=(30.0, 25.0)))
    hmm_annot = hmms_dir / "partner_annot.hmm"
    hmm_annot.write_bytes(_hmm_bytes("PartnerX", seq_partner, acc="PF99999.1", ga=(28.0, 24.0)))

    # Logan SRA run assemblies:
    # SRR100001_1: net-new circular contig with a 60 bp exact terminal DTR!
    # Shares exact M1 CDS + upstream sequence with C_TRUNC, AND expands it into full [M1, M2, PartnerX] operon!
    dtr60 = _spacer_dna(777, 60).encode("ascii")
    srr1_clean_dna = _make_contig_dna([seq_m1, seq_m2, seq_partner], pad_bp=450, seed=10)
    srr1_raw_with_dtr = dtr60.decode("ascii") + srr1_clean_dna[60:] + dtr60.decode("ascii")
    # Verify DTR math: trimming trailing 60 bp gives dtr60 + srr1_clean_dna[60:]
    srr1_trimmed_expected = (dtr60.decode("ascii") + srr1_clean_dna[60:]).encode("ascii")
    srr1_short_dna = _spacer_dna(888, 1200)  # < 2000 bp -> dropped!

    # SRR100002_1: exact duplicate of C_SHARED (already_in_release == True!)
    # SRR100002_2: linear contig carrying only DecoyRdRP + background
    srr2_decoy_dna = _make_contig_dna([seq_decoy, seq_bg1], pad_bp=450, seed=30)

    def _write_run_contigs(acc: str, records: list[tuple[str, str]]) -> Path:
        p = logan_dir / "c" / acc / f"{acc}.contigs.fa.zst"
        p.parent.mkdir(parents=True, exist_ok=True)
        txt = "".join(f">{h}\n{s}\n" for h, s in records).encode("ascii")
        p.write_bytes(zstd.compress(txt))
        return p

    _write_run_contigs(
        "SRR100001",
        [
            ("SRR100001_1 circular=true LN:i:" + str(len(srr1_raw_with_dtr)), srr1_raw_with_dtr),
            ("SRR100001_2 LN:i:1200", srr1_short_dna),
        ],
    )
    _write_run_contigs(
        "SRR100002",
        [
            ("SRR100002_1 circular=true", c_shared_dna),
            ("SRR100002_2", srr2_decoy_dna),
        ],
    )
    # SRR100003: large archive (> 50 KB in test with --max-run-mb 0.02) to exercise deferred_runs.tsv
    p_large = logan_dir / "c" / "SRR100003" / "SRR100003.contigs.fa.zst"
    p_large.parent.mkdir(parents=True, exist_ok=True)
    # High-entropy random DNA so zstd output exceeds 30 KB
    rng_big = random.Random(9999)
    big_dna = "".join(rng_big.choice("ACGT") for _ in range(140_000))
    p_large.write_bytes(zstd.compress(f">SRR100003_1\n{big_dna}\n".encode("ascii")))

    # Multi-frame logan50_c1.0_nonhuman_complete.fa.zst (4 concatenated zstd frames)
    l50_groups = [
        [(f"ERR0001_{i}_1 CL:ERR0001_{i}_1", _rand_aa(7000 + i, 120)) for i in range(4)],
        [("CL:CL_M1_REP ERR9001_1_1", seq_m1), ("ERR0002_1_1 CL:ERR0002_1_1", _rand_aa(7100, 120))],
        [("CL:CL_DECOY_REP ERR9002_1_1", seq_decoy), ("ERR0003_1_1 CL:ERR0003_1_1", _rand_aa(7200, 120))],
        [("CL:CL_M2_REP ERR9003_1_1", seq_m2), ("ERR0004_1_1 CL:ERR0004_1_1", _rand_aa(7300, 120))],
    ]
    l50_frames = [
        zstd.compress("".join(f">{h}\n{s}\n" for h, s in grp).encode("ascii"))
        for grp in l50_groups
    ]
    l50_path = logan_dir / "p" / "logan50_c1.0_nonhuman_complete.fa.zst"
    l50_path.write_bytes(b"".join(l50_frames))
    l50_split_byte = len(l50_frames[0]) + len(l50_frames[1])

    # Multi-frame seekable cluster-to-protein.tsv.zst + cluster-to-protein.index.tsv (sorted by cluster_id!)
    c2p_frame_lines = [
        # Frame 0: CL_A.. -> CL_DECOY_REP
        "CL_AAA_1_1\tERR0001_0_1\n"
        "CL_DECOY_REP\tSRR100002_2_1\n",
        # Frame 1: CL_M1_REP
        "CL_M1_REP\tSRR100001_1_1\n"
        "CL_M1_REP\tSRR100001_2_1\n"
        "CL_M1_REP\tSRR100002_1_2\n"
        "CL_M1_REP\tSRR100003_1_1\n",
        # Frame 2: CL_M2_REP..ZZZ
        "CL_M2_REP\tSRR100001_1_2\n"
        "CL_M2_REP\tSRR100002_1_3\n"
        "CL_ZZZ_1_1\tERR0004_1_1\n",
    ]
    c2p_first_keys = ["CL_AAA_1_1", "CL_M1_REP", "CL_M2_REP"]
    c2p_frames = [zstd.compress(txt.encode("ascii")) for txt in c2p_frame_lines]
    c2p_path = logan_dir / "p" / "logan50_c1.0_nonhuman_complete_cluster-to-protein.tsv.zst"
    c2p_path.write_bytes(b"".join(c2p_frames))

    idx_lines = []
    offset = 0
    for key, fb in zip(c2p_first_keys, c2p_frames):
        idx_lines.append(f"{key}\t{offset}\n")
        offset += len(fb)
    idx_path = logan_dir / "p" / "logan50_c1.0_nonhuman_complete_cluster-to-protein.index.tsv"
    idx_path.write_text("".join(idx_lines), encoding="utf-8")

    # Start hermetic loopback HTTP server supporting HEAD, GET (with Range: bytes=...), Pebblescout, ENA, and 429 fault
    server_log = {
        "pebblescout_posts": [],
        "range_requests": [],
        "user_agents": set(),
        "run_fetches": [],
    }
    log_lock = threading.Lock()

    class HermeticLoganHandler(http.server.BaseHTTPRequestHandler):
        def log_message(self, fmt, *args):
            return

        def _record_ua(self):
            with log_lock:
                server_log["user_agents"].add(self.headers.get("User-Agent", ""))

        def do_POST(self):
            self._record_ua()
            parsed = urllib.parse.urlparse(self.path)
            length = int(self.headers.get("Content-Length", "0"))
            body = self.rfile.read(length)
            if parsed.path == "/pebblescout/submit":
                with log_lock:
                    server_log["pebblescout_posts"].append({
                        "body": body,
                        "headers": dict(self.headers.items()),
                    })
                host, port = self.server.server_address
                payload = json.dumps({
                    "request_id": "req_w48_1",
                    "status": "queued",
                    "status_url": f"http://{host}:{port}/pebblescout/status/req_w48_1",
                }).encode("utf-8")
                self.send_response(200)
                self.send_header("Content-Type", "application/json")
                self.send_header("Content-Length", str(len(payload)))
                self.end_headers()
                self.wfile.write(payload)
                return
            if parsed.path.startswith("/fault429"):
                self.send_response(429)
                self.end_headers()
                self.wfile.write(b"rate limited")
                return
            self.send_response(404)
            self.end_headers()

        def _serve_file(self, fpath: Path, head_only: bool):
            if not fpath.is_file():
                self.send_response(404)
                self.end_headers()
                return
            data = fpath.read_bytes()
            total = len(data)
            rng = self.headers.get("Range")
            if rng and rng.startswith("bytes="):
                spec = rng[len("bytes="):].strip()
                lo_s, hi_s = spec.split("-", 1)
                lo = int(lo_s) if lo_s else 0
                hi = int(hi_s) if hi_s else (total - 1)
                hi = min(hi, total - 1)
                if lo >= total or lo > hi:
                    self.send_response(416)
                    self.send_header("Content-Range", f"bytes */{total}")
                    self.end_headers()
                    return
                chunk = data[lo : hi + 1]
                with log_lock:
                    server_log["range_requests"].append((fpath.name, lo, hi))
                self.send_response(206)
                self.send_header("Content-Type", "application/octet-stream")
                self.send_header("Accept-Ranges", "bytes")
                self.send_header("Content-Range", f"bytes {lo}-{hi}/{total}")
                self.send_header("Content-Length", str(len(chunk)))
                self.end_headers()
                if not head_only:
                    self.wfile.write(chunk)
                return

            if not head_only and fpath.name.endswith(".contigs.fa.zst"):
                with log_lock:
                    server_log["run_fetches"].append(fpath.name)
            self.send_response(200)
            self.send_header("Content-Type", "application/octet-stream")
            self.send_header("Accept-Ranges", "bytes")
            self.send_header("Content-Length", str(total))
            self.end_headers()
            if not head_only:
                self.wfile.write(data)

        def do_HEAD(self):
            self._record_ua()
            parsed = urllib.parse.urlparse(self.path)
            if parsed.path.startswith("/fault429"):
                self.send_response(429)
                self.end_headers()
                return
            rel = parsed.path.lstrip("/")
            self._serve_file(logan_dir / rel, head_only=True)

        def do_GET(self):
            self._record_ua()
            parsed = urllib.parse.urlparse(self.path)
            host, port = self.server.server_address
            if parsed.path.startswith("/fault429"):
                self.send_response(429)
                self.end_headers()
                self.wfile.write(b"too many requests")
                return
            if parsed.path == "/pebblescout/status/req_w48_1":
                payload = json.dumps({
                    "request_id": "req_w48_1",
                    "status": "done",
                    "results_url": f"http://{host}:{port}/pebblescout/results/req_w48_1",
                }).encode("utf-8")
                self.send_response(200)
                self.send_header("Content-Type", "application/json")
                self.send_header("Content-Length", str(len(payload)))
                self.end_headers()
                self.wfile.write(payload)
                return
            if parsed.path == "/pebblescout/results/req_w48_1":
                tsv = (
                    "run_accession\tkmer_score\n"
                    "SRR100001\t94.5\n"
                    "SRR100002\t88.0\n"
                ).encode("utf-8")
                self.send_response(200)
                self.send_header("Content-Type", "text/tab-separated-values")
                self.send_header("Content-Length", str(len(tsv)))
                self.end_headers()
                self.wfile.write(tsv)
                return
            if parsed.path == "/ena/search":
                tsv = (
                    "run_accession\tsample_accession\tstudy_accession\tscientific_name\ttax_id\t"
                    "library_source\tlibrary_strategy\tinstrument_platform\tbase_count\n"
                    "SRR100001\tSAMN1\tPRJNA1\thydrothermal vent metagenome\t652676\tMETAGENOMIC\tWGS\tILLUMINA\t5000000\n"
                    "SRR100002\tSAMN2\tPRJNA2\tsoil metagenome\t410658\tMETATRANSCRIPTOMIC\tRNA-Seq\tILLUMINA\t3000000\n"
                ).encode("utf-8")
                self.send_response(200)
                self.send_header("Content-Type", "text/tab-separated-values")
                self.send_header("Content-Length", str(len(tsv)))
                self.end_headers()
                self.wfile.write(tsv)
                return
            rel = parsed.path.lstrip("/")
            self._serve_file(logan_dir / rel, head_only=False)

    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), HermeticLoganHandler)
    port = srv.server_address[1]
    thread = threading.Thread(target=srv.serve_forever, daemon=True)
    thread.start()

    yield {
        "base": base,
        "root": root,
        "packs": packs,
        "runs": runs,
        "work": work,
        "logan_dir": logan_dir,
        "http_base": f"http://127.0.0.1:{port}",
        "pebblescout_url": f"http://127.0.0.1:{port}/pebblescout/submit",
        "ena_url": f"http://127.0.0.1:{port}/ena/search",
        "fault429_url": f"http://127.0.0.1:{port}/fault429",
        "hmm_m12": hmm_m12,
        "hmm_decoy": hmm_decoy,
        "hmm_annot": hmm_annot,
        "l50_split_byte": l50_split_byte,
        "l50_total_bytes": l50_path.stat().st_size,
        "srr1_trimmed_uid": ids.contig_uid(srr1_trimmed_expected),
        "c_shared_uid": ids.contig_uid(c_shared_dna.encode("ascii")),
        "server_log": server_log,
        "log_lock": log_lock,
    }
    srv.shutdown()
    srv.server_close()


def test_w48_mode_kmer_contig_slice_payload_hygiene_and_offline_runs_tsv(w48_world, tmp_path):
    """`--mode kmer` slices `--contig` from release, scrubs Pebblescout POST to ACGTN only, dedups S0, and calls operon."""
    with w48_world["log_lock"]:
        w48_world["server_log"]["pebblescout_posts"].clear()

    out = tmp_path / "kmer_out"
    rc = cli.main([
        "search", "logan",
        "--root", str(w48_world["root"]),
        "--release", "rW48.1",
        "--runs", str(w48_world["runs"]),
        "--work", str(w48_world["work"]),
        "--mode", "kmer",
        "--contig", "C_TRUNC:400-950",
        "--hmm", str(w48_world["hmm_m12"]),
        "--decoy-hmm", f"decoy:{w48_world['hmm_decoy']}",
        "--annotate-library", str(w48_world["hmm_annot"]),
        "--cutoff", "gathering",
        "--pebblescout-url", w48_world["pebblescout_url"],
        "--logan-base", w48_world["http_base"],
        "--ena",
        "--ena-url", w48_world["ena_url"],
        "--min-models", "2",
        "--neighbors", "5",
        "--cpus", "1",
        "--jobs", "1",
        "--out", str(out),
    ])
    assert rc == 0

    # 1. Outbound Pebblescout POST payload strictly raw uppercase ACGTN (zero headers, accessions, or paths)
    with w48_world["log_lock"]:
        posts = list(w48_world["server_log"]["pebblescout_posts"])
        uas = set(w48_world["server_log"]["user_agents"])
    assert len(posts) == 1
    body = posts[0]["body"]
    assert re.fullmatch(rb"[ACGTN]+", body) is not None
    assert len(body) == 550
    assert b"C_TRUNC" not in body
    assert uas == {"curl/8.5.0"}

    # 2. Verify all materialized files exist
    for fname in (
        "logan_runs.parquet", "logan_runs.tsv",
        "logan_contigs.parquet", "logan_contigs.tsv", "contigs.fna.gz",
        "protein_hits.parquet", "orf_hits.parquet", "orf_hits.tsv",
        "loci_summary.parquet", "loci_summary.tsv", "coverage.json", "RUN",
    ):
        assert (out / fname).is_file(), f"missing {fname}"
    assert len(list((out / "loci").glob("locus_*.tsv"))) == 1

    # 3. Verify deduplication (C_SHARED in SRR100002 dropped by default) & DEC-65 60 bp DTR trim on SRR100001_1
    runs_rows = pq.read_table(out / "logan_runs.parquet").to_pylist()
    assert [r["run_accession"] for r in runs_rows] == ["SRR100001", "SRR100002"]
    by_run = {r["run_accession"]: r for r in runs_rows}
    assert by_run["SRR100001"]["n_contigs_kept"] == 1
    assert by_run["SRR100001"]["n_contigs_short"] == 1
    assert by_run["SRR100001"]["biome"] == "hydrothermal vent metagenome"
    assert by_run["SRR100002"]["n_contigs_in_release"] == 1

    ctgs = pq.read_table(out / "logan_contigs.parquet").to_pylist()
    assert len(ctgs) == 1
    c0 = ctgs[0]
    assert c0["contig_uid"] == w48_world["srr1_trimmed_uid"]
    assert c0["logan_contig_id"] == "SRR100001_1"
    assert c0["is_circular"] is True
    assert c0["dtr_trimmed_bp"] == 60
    assert c0["already_in_release"] is False
    assert c0["kmer_hits"] > 0

    # 4. Truncated C_TRUNC (M1 only) expanded into complete 2-model M1+M2 operon + PartnerX neighbor architecture!
    loci = pq.read_table(out / "loci_summary.parquet").to_pylist()
    assert len(loci) == 1
    assert loci[0]["models_present"] == "M1,M2"
    assert loci[0]["is_circular"] is True
    locus_txt = next((out / "loci").glob("locus_*.tsv")).read_text(encoding="utf-8")
    assert "PF99999.1" in locus_txt or "PartnerX" in locus_txt

    # 5. AGENTS §3.3: feature_uid beside ordinal in orf_hits
    oh_schema = pq.read_schema(out / "orf_hits.parquet")
    assert "feature_uid" in oh_schema.names and "ordinal" in oh_schema.names

    # 6. Offline `--runs-tsv` + `--fasta` + local `--logan-base` makes ZERO Pebblescout or HTTP calls
    with w48_world["log_lock"]:
        posts_before = len(w48_world["server_log"]["pebblescout_posts"])
    q_fa = tmp_path / "query.fna"
    with gzip.open(out / "contigs.fna.gz", "rt", encoding="utf-8") as gz:
        q_fa.write_text(gz.read(), encoding="utf-8")
    runs_tsv = tmp_path / "runs.tsv"
    runs_tsv.write_text("run_accession\tkmer_score\nSRR100001\t99.0\n", encoding="utf-8")
    out_off = tmp_path / "kmer_offline"
    rc_off = cli.main([
        "search", "logan",
        "--root", str(w48_world["root"]),
        "--release", "rW48.1",
        "--runs", str(w48_world["runs"]),
        "--work", str(w48_world["work"]),
        "--mode", "kmer",
        "--fasta", str(q_fa),
        "--runs-tsv", str(runs_tsv),
        "--logan-base", str(w48_world["logan_dir"]),
        "--min-kmer-frac", "0.2",
        "--cpus", "1",
        "--out", str(out_off),
    ])
    assert rc_off == 0
    with w48_world["log_lock"]:
        assert len(w48_world["server_log"]["pebblescout_posts"]) == posts_before
    assert pq.read_table(out_off / "logan_contigs.parquet").num_rows == 1


def test_w48_mode_hmm_range_slices_external_hmmsearch_oracle_and_keep_existing(w48_world, tmp_path):
    """`--mode hmm` streams HTTP Range slices, binary-searches zstd c2p frames, defers large runs, and matches hmmsearch."""
    with w48_world["log_lock"]:
        w48_world["server_log"]["range_requests"].clear()

    # Slice 1: [0, split_byte) covers M1 cluster -> pulls SRR100001 & SRR100002, defers SRR100003 (> 0.02 MB)
    out_s1 = tmp_path / "hmm_slice1"
    rc1 = cli.main([
        "search", "logan",
        "--root", str(w48_world["root"]),
        "--release", "rW48.1",
        "--runs", str(w48_world["runs"]),
        "--work", str(w48_world["work"]),
        "--mode", "hmm",
        "--hmm", str(w48_world["hmm_m12"]),
        "--decoy-hmm", f"decoy:{w48_world['hmm_decoy']}",
        "--cutoff", "gathering",
        "--logan-base", w48_world["http_base"],
        "--start-byte", "0",
        "--max-compressed-bytes", str(w48_world["l50_split_byte"]),
        "--max-run-mb", "0.02",
        "--min-models", "2",
        "--cpus", "1",
        "--out", str(out_s1),
    ])
    assert rc1 == 0
    cov1 = json.loads((out_s1 / "coverage.json").read_text(encoding="utf-8"))
    assert cov1["logan50_next_byte"] == w48_world["l50_split_byte"]

    # Verify HTTP Range requests were used for both logan50 and cluster-to-protein.tsv.zst (only frame 1 fetched, not all 3!)
    with w48_world["log_lock"]:
        rreqs = list(w48_world["server_log"]["range_requests"])
    c2p_rreqs = [r for r in rreqs if "cluster-to-protein.tsv.zst" in r[0]]
    assert len(c2p_rreqs) == 1  # only CL_M1_REP's single frame!
    assert any("logan50_c1.0_nonhuman_complete.fa.zst" in r[0] for r in rreqs)

    # Verify oversized SRR100003 was deferred into deferred_runs.tsv without downloading full contigs
    def_tsv = (out_s1 / "deferred_runs.tsv").read_text(encoding="utf-8")
    assert "SRR100003" in def_tsv

    # Slice 2: resume from cov1["logan50_next_byte"] through end of archive, with --keep-existing
    out_s2 = tmp_path / "hmm_slice2_keep"
    rc2 = cli.main([
        "search", "logan",
        "--root", str(w48_world["root"]),
        "--release", "rW48.1",
        "--runs", str(w48_world["runs"]),
        "--work", str(w48_world["work"]),
        "--mode", "hmm",
        "--hmm", str(w48_world["hmm_m12"]),
        "--decoy-hmm", f"decoy:{w48_world['hmm_decoy']}",
        "--cutoff", "gathering",
        "--logan-base", w48_world["http_base"],
        "--start-byte", str(cov1["logan50_next_byte"]),
        "--max-run-mb", "0.02",
        "--keep-existing",
        "--include-decoys",
        "--genecall-mode", "default",
        "--min-models", "2",
        "--cpus", "1",
        "--out", str(out_s2),
    ])
    assert rc2 == 0
    ctgs2 = pq.read_table(out_s2 / "logan_contigs.parquet").to_pylist()
    by_uid = {r["contig_uid"]: r for r in ctgs2}
    # Both SRR100001_1 (already_in_release=False) and SRR100002_1 == C_SHARED (already_in_release=True) retained!
    assert w48_world["srr1_trimmed_uid"] in by_uid
    assert by_uid[w48_world["srr1_trimmed_uid"]]["already_in_release"] is False
    assert w48_world["c_shared_uid"] in by_uid
    assert by_uid[w48_world["c_shared_uid"]]["already_in_release"] is True

    # External standalone `hmmsearch` binary oracle 1:1 domain-hit parity on all called proteins of kept contigs
    faa = tmp_path / "called_logan.faa"
    called_prots = logan.extract_called_proteins_fasta(out_s2 / "contigs.fna.gz", ctgs2, genecall_mode="default")
    faa.write_text("".join(f">{u.hex()}\n{s}\n" for u, s in sorted(called_prots.items())), encoding="utf-8")
    oracle_hits = _external_hmmsearch_oracle([w48_world["hmm_m12"]], faa, tmp_path / "oracle_logan.domtbl")

    ph = pq.read_table(out_s2 / "protein_hits.parquet").to_pylist()
    got_hits = {
        (r["protein_uid"].hex(), r["model_key"], r["env_start"], r["env_end"])
        for r in ph if not r["is_decoy"]
    }
    assert got_hits == oracle_hits


def test_w48_circuit_breaker_stop_file_crash_resume_and_jobs_byte_identity(w48_world, tmp_path, monkeypatch, capsys):
    """5 consecutive HTTP 429s exit 2; `<root>/STOP` exits 75; `--jobs 1` vs `--jobs 2` & crash resume are byte-identical."""
    # 1. HTTP 429 5-refusal circuit breaker -> exit 2
    out_429 = tmp_path / "out_429"
    rc_429 = cli.main([
        "search", "logan",
        "--root", str(w48_world["root"]),
        "--release", "rW48.1",
        "--runs", str(w48_world["runs"]),
        "--work", str(w48_world["work"]),
        "--mode", "hmm",
        "--hmm", str(w48_world["hmm_m12"]),
        "--cutoff", "gathering",
        "--logan-base", w48_world["fault429_url"],
        "--out", str(out_429),
    ])
    assert rc_429 == 2
    err_429 = capsys.readouterr().err
    assert "refused:" in err_429

    # 2. `<root>/STOP` check -> exit 75
    stop_file = w48_world["root"] / "STOP"
    stop_file.write_text("maintenance\n", encoding="utf-8")
    try:
        rc_stop = cli.main([
            "search", "logan",
            "--root", str(w48_world["root"]),
            "--release", "rW48.1",
            "--runs", str(w48_world["runs"]),
            "--work", str(w48_world["work"]),
            "--mode", "hmm",
            "--hmm", str(w48_world["hmm_m12"]),
            "--cutoff", "gathering",
            "--logan-base", str(w48_world["logan_dir"]),
            "--out", str(tmp_path / "out_stop"),
        ])
        assert rc_stop == 75
    finally:
        stop_file.unlink(missing_ok=True)

    # 3. `--jobs 1` vs `--jobs 2` byte identity AND tools-hidden `PATH=/usr/bin:/bin`
    out_j1 = tmp_path / "j1"
    out_j2 = tmp_path / "j2"
    runs_j1 = tmp_path / "runs_j1"
    runs_j2 = tmp_path / "runs_j2"
    common = [
        "search", "logan",
        "--root", str(w48_world["root"]),
        "--release", "rW48.1",
        "--work", str(w48_world["work"]),
        "--mode", "hmm",
        "--hmm", str(w48_world["hmm_m12"]),
        "--cutoff", "gathering",
        "--logan-base", w48_world["http_base"],
        "--max-run-mb", "0.02",
        "--min-models", "1",
        "--cpus", "1",
    ]
    assert cli.main([*common, "--runs", str(runs_j1), "--jobs", "1", "--out", str(out_j1)]) == 0
    monkeypatch.setenv("PATH", "/usr/bin:/bin")
    assert cli.main([*common, "--runs", str(runs_j2), "--jobs", "2", "--out", str(out_j2)]) == 0

    for fname in (
        "logan_runs.parquet", "logan_runs.tsv",
        "logan_contigs.parquet", "logan_contigs.tsv", "contigs.fna.gz",
        "protein_hits.parquet", "orf_hits.parquet", "orf_hits.tsv",
        "loci_summary.parquet", "loci_summary.tsv",
    ):
        assert _sha256(out_j1 / fname) == _sha256(out_j2 / fname), f"jobs 1 vs 2 mismatch on {fname}"

    # 4. Crash/resume byte identity: copy shards/ from runs_j1 into a fresh runs_resume (without run.parquet),
    # verify already-checkpointed SRA runs are NOT re-downloaded over HTTP, and outputs match byte-for-byte!
    runs_res = tmp_path / "runs_resume"
    src_rdir = next(runs_j1.glob("run=*"))
    dst_rdir = runs_res / src_rdir.name
    shutil.copytree(src_rdir / "shards", dst_rdir / "shards")
    with w48_world["log_lock"]:
        w48_world["server_log"]["run_fetches"].clear()
    out_res = tmp_path / "out_resume"
    assert cli.main([*common, "--runs", str(runs_res), "--jobs", "1", "--out", str(out_res)]) == 0
    with w48_world["log_lock"]:
        assert w48_world["server_log"]["run_fetches"] == []
    for fname in ("logan_runs.parquet", "logan_contigs.parquet", "protein_hits.parquet", "orf_hits.parquet", "loci_summary.parquet"):
        assert _sha256(out_j1 / fname) == _sha256(out_res / fname), f"resume mismatch on {fname}"


def test_w48_results_archive_export_stage_sources_ledger_and_sql_logan_pruning(w48_world, tmp_path):
    """`results archive` round-trip, `--export-stage` passes `s2_check_inputs.py`, `sources.yaml` verifies, and SQL prunes."""
    out = tmp_path / "lg_out"
    stage_dir = tmp_path / "stage_LGTEST1"
    runs_dir = tmp_path / "runs_arc"
    rc = cli.main([
        "search", "logan",
        "--root", str(w48_world["root"]),
        "--release", "rW48.1",
        "--runs", str(runs_dir),
        "--work", str(w48_world["work"]),
        "--mode", "hmm",
        "--hmm", str(w48_world["hmm_m12"]),
        "--cutoff", "gathering",
        "--logan-base", str(w48_world["logan_dir"]),
        "--max-run-mb", "0.02",
        "--min-models", "2",
        "--export-stage", str(stage_dir),
        "--cpus", "1",
        "--out", str(out),
    ])
    assert rc == 0

    # 1. `RUN` + `run.parquet` (`logan.v1`) + `results.archive` / `results.get` round-trip
    run_id, rel = results.read_run_file(out)
    assert rel == "rW48.1"
    rdir = runs_dir / f"run={run_id}"
    run_row = pq.read_table(rdir / "run.parquet").to_pylist()[0]
    assert run_row["status"] == "ok"
    assert "logan.v1" in run_row["recipe_yaml"]
    assert "command" in json.loads(run_row["limits_json"])

    bulk = tmp_path / "bulk"
    bulk.mkdir()
    where = results.Places(spool=tmp_path / "spool", area=bulk / "results", bulk=bulk, floor=64 * 1024 * 1024)
    _, state = results.archive(rdir, [out], where)
    assert state == "spooled"
    restored = tmp_path / "restored"
    _, n_files = results.get(where, run_id, restored)
    assert n_files > 0
    assert (restored / "outputs" / out.name / "logan_contigs.parquet").is_file()

    # 2. `--export-stage` passes `s2_check_inputs.py` cleanly!
    assert (stage_dir / "genomes.json").is_file()
    assert (stage_dir / "objects.json").is_file()
    objs = json.loads((stage_dir / "objects.json").read_text(encoding="utf-8"))
    assert objs[0]["source_name"] == "logan_contigs_baited"
    chk = subprocess.run(
        [
            sys.executable,
            str(REPO / "scripts" / "stress" / "build_stage_pod" / "s2_check_inputs.py"),
            "LGTEST1",
            str(stage_dir / "genomes.json"),
            str(stage_dir / "objects.json"),
        ],
        capture_output=True, text=True, check=False,
    )
    assert chk.returncode == 0, f"s2_check_inputs failed: {chk.stdout}\n{chk.stderr}"
    chk_rep = json.loads(chk.stdout)
    assert chk_rep["problems"] == []
    assert chk_rep["genomes"] == 1

    # 3. `r26_sync_sources_ledger.py verify` exits 0 and `ncbi_pebblescout_api` is registered in `sources.yaml`
    # (`sources.yaml` is omitted from `container/Dockerfile` `/opt/bio-box`, so guard on `is_file()`)
    sources_path = Path(__file__).resolve().parents[2].joinpath("sources.yaml")
    if sources_path.is_file():
        src_txt = sources_path.read_text(encoding="utf-8")
        assert "ncbi_pebblescout_api" in src_txt
        assert "pebblescout.ncbi.nlm.nih.gov" in src_txt
        ver = subprocess.run(
            [
                sys.executable,
                str(REPO / "scripts" / "orchestrator" / "r26_sync_sources_ledger.py"),
                "verify",
                "--sources", str(sources_path),
            ],
            capture_output=True, text=True, check=False,
        )
        assert ver.returncode == 0, f"r26_sync_sources_ledger verify failed: {ver.stdout}\n{ver.stderr}"

    # 4. `bio-box sql --logan lg=DIR` views, collision/write refusal, and O(1) row-group pruning
    q_tsv = tmp_path / "sql_lg.tsv"
    assert cli.main([
        "sql", "--root", str(w48_world["root"]), "--release", "rW48.1",
        "--logan", f"lg={out}",
        "-e", (
            "SELECT r.run_accession, c.is_circular, c.dtr_trimmed_bp, l.models_present, count(h.feature_uid) AS n_hits "
            "FROM lg_runs r "
            "JOIN lg_contigs c USING (run_accession) "
            "JOIN lg_loci l USING (contig_uid) "
            "JOIN lg_orf_hits h USING (contig_uid) "
            "GROUP BY 1, 2, 3, 4"
        ),
        "--out", str(q_tsv),
    ]) == 0
    lines = q_tsv.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 2
    assert "SRR100001\ttrue\t60\tM1,M2" in lines[1]

    # Colliding table name & non-SELECT refused with exit 2
    assert cli.main([
        "sql", "--root", str(w48_world["root"]), "--release", "rW48.1",
        "--logan", f"contig_dim={out}", "-e", "SELECT 1",
    ]) == 2
    assert cli.main([
        "sql", "--root", str(w48_world["root"]), "--release", "rW48.1",
        "--logan", f"lg={out}", "-e", "CREATE TABLE bad AS SELECT 1",
    ]) == 2

    # O(1) row-group pruning (`1 of 5` row groups) on both literal and joined keys via catalog.profile_query
    rg_dir = tmp_path / "lg_rg"
    shutil.copytree(out, rg_dir)
    ctg_schema = pq.read_schema(rg_dir / "logan_contigs.parquet")
    base_ctg = pq.read_table(rg_dir / "logan_contigs.parquet").to_pylist()[0]
    with pq.ParquetWriter(rg_dir / "logan_contigs.parquet", ctg_schema, compression="zstd", write_statistics=True) as w:
        for g in range(5):
            rows = [{**base_ctg, "contig_uid": bytes([g * 10 + i]) + b"\x00" * 15} for i in range(4)]
            w.write_table(pa.Table.from_pylist(rows, schema=ctg_schema))

    con, scratch = cli.sql_connection(w48_world["root"], "rW48.1", logans=[("lg", rg_dir)])
    try:
        target_hex = (bytes([20]) + b"\x00" * 15).hex()
        prof = catalog.profile_query(
            con,
            f"WITH k AS (SELECT unhex('{target_hex}')::BLOB AS contig_uid) "
            f"SELECT count(*) FROM lg_contigs JOIN k USING (contig_uid)",
            profile_dir=scratch / "duckdb" / "profile",
        )
        assert prof["result"][0][0] == 1
        scans = [s for s in prof["scans"] if any("logan_contigs.parquet" in f for f in s["files"])]
        assert scans and scans[0]["row_groups_scanned"] == 1
        assert scans[0]["row_groups_total"] == 5
    finally:
        con.close()
        shutil.rmtree(scratch, ignore_errors=True)


def test_w48_100x_synthetic_contig_index_dedup_memory_bound(w48_world, tmp_path):
    """Deduplicating Logan contigs against a 100x synthetic `contig_index` (200k rows) stays well under 1.5 GB RSS."""
    ci_spec = table("contig_index")
    ci_dir = tmp_path / "synth_root" / "l0seq" / "contig_index" / "stage=SYN100X"
    ci_dir.mkdir(parents=True)
    ci_file = ci_dir / "part-0.parquet"

    # Write 200,000 sorted contig_index rows across multiple row groups without holding them all at once
    known_uid = w48_world["c_shared_uid"]
    all_uids = [hashlib.blake2b(i.to_bytes(8, "big"), digest_size=16).digest() for i in range(200_000)]
    all_uids[0] = known_uid
    all_uids.sort()

    with pq.ParquetWriter(ci_file, ci_spec.schema, compression="zstd", write_statistics=True) as w:
        chunk = 50_000
        for off in range(0, len(all_uids), chunk):
            sub = all_uids[off : off + chunk]
            n = len(sub)
            tbl = pa.table({
                "contig_uid": pa.array(sub, pa.binary(16)),
                "raw_digest": pa.array([b"\x11" * 32] * n, pa.binary(32)),
                "is_default_variant": pa.array([True] * n, pa.bool_()),
                "contig_len": pa.array([2500] * n, pa.int64()),
                "gc": pa.array([0.5] * n, pa.float32()),
                "n_ambig": pa.array([0] * n, pa.int64()),
                "shard_file": pa.array(["shard-0.fa.bgz"] * n, pa.string()),
                "fai_offset": pa.array(list(range(n)), pa.int64()),
                "fai_line_bases": pa.array([80] * n, pa.int32()),
                "fai_line_width": pa.array([81] * n, pa.int32()),
            }, schema=ci_spec.schema)
            w.write_table(tbl)

    child = (
        "import json, os, resource, sys\n"
        "from pathlib import Path\n"
        "from biobox.search import logan\n"
        "ci = Path(sys.argv[1])\n"
        "known = bytes.fromhex(sys.argv[2])\n"
        "fresh = bytes.fromhex(sys.argv[3])\n"
        "dedup = logan.ReleaseContigDedup([ci])\n"
        "hit_known = dedup.contains(known)\n"
        "rg_known = dedup._lookup.row_groups_read\n"
        "hit_fresh = dedup.contains(fresh)\n"
        "rg_total = dedup._lookup.row_groups_read\n"
        "dedup.close()\n"
        "rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss\n"
        "maxrss = rss if sys.platform == 'darwin' else rss * 1024\n"
        "st = '/proc/self/status'\n"
        "hwm = (next(int(x.split()[1]) * 1024 for x in open(st) if x.startswith('VmHWM:'))\n"
        "       if os.path.exists(st) else None)\n"
        "print(json.dumps({'hit_known': hit_known, 'hit_fresh': hit_fresh, 'rg_known': rg_known, 'rg_total': rg_total, 'hwm_bytes': hwm, 'maxrss_bytes': maxrss}))\n"
    )
    p = subprocess.run(
        [
            sys.executable, "-c", child,
            str(ci_file), known_uid.hex(), w48_world["srr1_trimmed_uid"].hex(),
        ],
        capture_output=True, text=True, check=True, timeout=120,
    )
    info = json.loads(p.stdout.strip().splitlines()[-1])
    peak = info["hwm_bytes"] if info["hwm_bytes"] is not None else info["maxrss_bytes"]
    print(f"\nw48 100x contig_index dedup in a child: VmHWM {info['hwm_bytes']} B, "
          f"ru_maxrss {info['maxrss_bytes']} B, row_groups_read {info['rg_total']}")
    assert info["hit_known"] is True
    assert info["hit_fresh"] is False
    assert info["rg_known"] == 1
    assert info["rg_total"] <= 2
    assert peak < int(1.5 * 1024**3), f"peak RSS {peak} >= 1.5 GiB"
