"""Ring R1: unit tests for `bio-box search logan` & `bio-box sql --logan` (card W-48; C-64, S-03)."""

from __future__ import annotations

import concurrent.futures
import http.server
import re
import struct
import threading
import time
from compression import zstd
from pathlib import Path

import pytest

from biobox.search import logan

pytestmark = [pytest.mark.covers("W-48", "C-64", "S-03")]


def test_scrub_dna_payload_strips_headers_normalizes_iupac_and_refuses_leakage():
    """Outbound k-mer query scrubbing strips FASTA headers/paths/comments and emits uppercase ACGTN only."""
    raw = (
        "# internal comment /Users/alice/secret_project/notes.txt\n"
        ">contig_secret_1 /stor/work/if2453/private_sample user=alice@utexas.edu\n"
        "acgtu ryswk mbdhv nnnACGT\n"
        ">contig_secret_2 path=/tmp/biobox-wt/W-48\n"
        "ggccaatt\n"
    )
    scrubbed = logan.scrub_dna_payload(raw)
    assert isinstance(scrubbed, bytes)
    assert re.fullmatch(rb"[ACGTN]+", scrubbed) is not None
    assert b"alice" not in scrubbed.lower()
    assert b"contig" not in scrubbed.lower()
    assert b"stor" not in scrubbed.lower()
    # Record 1: ACGT + T (from U) + 10 N (from RYSWKMBDHV) + NNN + ACGT, joined by 50 Ns, then GGCCAATT
    expected = b"ACGTT" + (b"N" * 10) + b"NNNACGT" + (b"N" * 50) + b"GGCCAATT"
    assert scrubbed == expected

    # Non-IUPAC characters (paths, digits, gaps, FASTQ '@') or empty sequences must be refused
    for bad in ("", ">only_header\n# comment\n", "/tmp/query.fna", "ACGT-ACGT", "ACGT123", "@SEQ_ID\nACGT\n+\n!!!!"):
        with pytest.raises(logan.LoganError):
            logan.scrub_dna_payload(bad)


def test_canonical_kmers_and_contig_scoring_strand_invariant():
    """Canonical k-mer extraction and contig hit scoring are reverse-complement invariant and skip N windows."""
    comp = bytes.maketrans(b"ACGT", b"TGCA")
    motif_a = b"ACGTACGTACGTACGTACGTACGTA"  # 25 bp
    motif_b = b"TGCATGCATGCATGCATGCATGCAT"  # 25 bp
    query = motif_a + b"NNNNN" + motif_b
    q_kmers = logan.canonical_kmers(query, k=25)
    assert len(q_kmers) == 2

    contig_fwd = b"GGGGGGGGGG" + motif_a + b"CCCCCCCCCC" + motif_b + b"TTTTTTTTTT"
    contig_rev = contig_fwd.translate(comp)[::-1]

    hits_f, frac_f = logan.score_contig_kmers(contig_fwd, q_kmers, k=25)
    hits_r, frac_r = logan.score_contig_kmers(contig_rev, q_kmers, k=25)
    assert (hits_f, frac_f) == (2, pytest.approx(1.0))
    assert (hits_r, frac_r) == (2, pytest.approx(1.0))

    hits_half, frac_half = logan.score_contig_kmers(b"AAAA" + motif_a + b"TTTT", q_kmers, k=25)
    assert (hits_half, frac_half) == (1, pytest.approx(0.5))

    hits_none, frac_none = logan.score_contig_kmers(b"A" * 80, q_kmers, k=25)
    assert (hits_none, frac_none) == (0, 0.0)


def test_logan_header_parsing_and_cluster_frame_binary_search(tmp_path):
    """Logan50 FASTA headers (`CL:` tags and bare IDs) and seekable zstd cluster index binary search."""
    h1 = logan.parse_logan_protein_header(">CL:SRR100_12_3 ERR200_4_1 # 1 # 300 # 1")
    assert h1["cluster_id"] == "SRR100_12_3"
    assert h1["protein_id"] == "ERR200_4_1"
    assert h1["run_acc"] == "ERR200_4_1".rsplit("_", 2)[0]
    assert h1["contig_id"] == "ERR200_4"
    assert h1["gene_idx"] == 1

    h2 = logan.parse_logan_protein_header(">DRR555_88_7 # 10 # 400 # -1 # ID=88_7;CL:SRR999_1_1;partial=00")
    assert h2["cluster_id"] == "SRR999_1_1"
    assert h2["protein_id"] == "DRR555_88_7"
    assert h2["run_acc"] == "DRR555"
    assert h2["contig_id"] == "DRR555_88"

    idx_file = tmp_path / "cluster-to-protein.index.tsv"
    idx_file.write_text(
        "DRR100_1_1\t0\n"
        "ERR200_1_1\t1000\n"
        "SRR300_1_1\t2500\n",
        encoding="utf-8",
    )
    index = logan.load_cluster_index(idx_file)
    frames = logan.locate_cluster_frames(index, ["ERR200_5_2", "ERR200_1_1", "SRR900_3_1"], total_bytes=4000)
    assert frames == [
        (1000, 2499, {"ERR200_1_1", "ERR200_5_2"}),
        (2500, 3999, {"SRR900_3_1"}),
    ]

    lines = [
        "ERR200_1_1\tERR200_1_1\n",
        "ERR200_1_1\tSRR777_9_2\n",
        "ERR200_1_1\tSRR111_3_4\n",
        "OTHER_1_1\tSRR888_1_1\n",
    ]
    resolved = logan.resolve_cluster_members_from_lines(lines, {"ERR200_1_1"}, max_members_per_cluster=2)
    assert resolved == {"ERR200_1_1": ["ERR200_1_1", "SRR111_3_4"]}


def test_in_process_multiframe_zstd_slice_bijection_and_tools_hidden_path(tmp_path, monkeypatch):
    """Multi-frame `.fa.zst` byte-range slicing reconstructs every record 1:1 without external `zstd` on PATH."""
    records = [
        (f"SRR1000_{i}_1 CL:SRR1000_{i}_1", f"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVG{i:04d}")
        for i in range(24)
    ]
    raw_fasta = "".join(f">{h}\n{s}\n" for h, s in records).encode("ascii")

    # Split deliberately mid-record, mid-header, and on exact newline boundaries across 4 frames + skippable seek table
    c1 = raw_fasta[:213]  # mid-sequence
    c2 = raw_fasta[213:509]  # mid-header / sequence
    nl_pos = raw_fasta.index(b"\n>", 700) + 1  # exact record boundary (`>` starts next frame!)
    c3 = raw_fasta[509:nl_pos]
    c4 = raw_fasta[nl_pos:]

    frames_b = [zstd.compress(chunk) for chunk in (c1, c2, c3, c4)]
    skippable_seek_table = struct.pack("<II", 0x184D2A5E, 8) + b"\x00" * 8
    zst_path = tmp_path / "multi.fa.zst"
    zst_bytes = b"".join(frames_b) + skippable_seek_table
    zst_path.write_bytes(zst_bytes)

    # Hide external tools (no `zstd` binary on PATH)
    monkeypatch.setenv("PATH", "/usr/bin:/bin")

    # Walk slices with small max_compressed_bytes so we cross every frame boundary
    step = max(len(frames_b[0]) + 5, len(zst_bytes) // 3)
    collected: list[tuple[str, str]] = []
    pos = 0
    seen_starts: list[int] = []
    while pos < len(zst_bytes):
        seen_starts.append(pos)
        slice_recs, next_byte, comp_read = logan.read_zstd_fasta_slice(
            zst_path, start_byte=pos, max_compressed_bytes=step,
        )
        collected.extend((hdr, seq.decode("ascii")) for hdr, seq in slice_recs)
        assert next_byte > pos
        pos = next_byte

    assert len(seen_starts) >= 2
    assert collected == records


def test_dec65_dtr_trimming_and_low_complexity_rejection():
    """DEC-65 exact 20..1,000 bp terminal repeat trimming on circular/minia3 self-loop contigs vs low-complexity."""
    dtr55 = b"ACGTACGTAGCTAGCTAGCTGATCGATCGATCGATCGATCGATCGATCGATCGAT"  # 55 bp, 4 bases, non-homopolymer
    assert len(dtr55) == 55
    body = b"TTAA" * 600  # 2,400 bp
    raw_circ_dtr = dtr55 + body + dtr55

    # 1. Explicit circular=true with 55 bp DTR -> trimmed once, is_circular=True
    trimmed, is_circ, k = logan.trim_logan_contig(">SRR1_10 circular=true", raw_circ_dtr)
    assert is_circ is True
    assert k == 55
    assert trimmed == dtr55 + body

    # 2. Logan minia3 unitig self-link `L:+:10:+` with 55 bp DTR -> trimmed once, is_circular=True
    trimmed2, is_circ2, k2 = logan.trim_logan_contig(">SRR1_10 LN:i:2510 KC:i:5000 L:+:10:+", raw_circ_dtr)
    assert is_circ2 is True
    assert k2 == 55
    assert trimmed2 == dtr55 + body

    # 3. Circular-flagged with 0 bp repeat -> untrimmed, is_circular=True
    no_rep = b"ACGTTGCA" * 300 + b"GGGCCCAAATTT"
    trimmed3, is_circ3, k3 = logan.trim_logan_contig(">SRR1_11 topology=circular", no_rep)
    assert is_circ3 is True
    assert k3 == 0
    assert trimmed3 == no_rep

    # 4. Circular-flagged with low-complexity homopolymer repeat -> DEC-65 stages linear & untrimmed
    low_comp = (b"A" * 45) + body + (b"A" * 45)
    trimmed4, is_circ4, k4 = logan.trim_logan_contig(">SRR1_12 circular=true", low_comp)
    assert is_circ4 is False
    assert k4 == 0
    assert trimmed4 == low_comp

    # 5. Unflagged linear contig -> untrimmed, is_circular=False
    trimmed5, is_circ5, k5 = logan.trim_logan_contig(">SRR1_13 LN:i:2510", raw_circ_dtr)
    assert is_circ5 is False
    assert k5 == 0
    assert trimmed5 == raw_circ_dtr


def test_http_hygiene_user_agent_concurrency_cap_and_circuit_breaker():
    """HTTP client enforces `User-Agent: curl/8.5.0`, <= 4 concurrent requests, and 5-refusal circuit breaker."""
    lock = threading.Lock()
    state = {"active": 0, "peak_active": 0, "user_agents": [], "mode": "ok", "calls": 0}

    class Handler(http.server.BaseHTTPRequestHandler):
        def log_message(self, fmt, *args):
            return

        def do_GET(self):
            with lock:
                state["calls"] += 1
                state["active"] += 1
                if state["active"] > state["peak_active"]:
                    state["peak_active"] = state["active"]
                state["user_agents"].append(self.headers.get("User-Agent", ""))
                mode = state["mode"]
                call_no = state["calls"]
            try:
                if mode == "slow_ok":
                    time.sleep(0.03)
                    self.send_response(200)
                    self.end_headers()
                    self.wfile.write(b"ok")
                elif mode == "4_then_ok":
                    code = 429 if call_no <= 4 else 200
                    self.send_response(code)
                    self.end_headers()
                    self.wfile.write(b"x")
                elif mode == "5_refusals":
                    self.send_response(503 if call_no % 2 == 0 else 429)
                    self.end_headers()
                    self.wfile.write(b"busy")
            finally:
                with lock:
                    state["active"] -= 1

    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    port = srv.server_address[1]
    t = threading.Thread(target=srv.serve_forever, daemon=True)
    t.start()
    try:
        url = f"http://127.0.0.1:{port}/ping"
        client = logan.LoganHttpClient(max_concurrency=8)  # must clamp to MAX_HTTP_CONCURRENCY == 4
        state["mode"] = "slow_ok"
        with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
            res = list(ex.map(lambda _: client.get_bytes(url), range(12)))
        assert all(r == b"ok" for r in res)
        assert state["peak_active"] <= 4
        assert set(state["user_agents"]) == {"curl/8.5.0"}

        # 4 refusals followed by 200 resets consecutive counter
        state["calls"] = 0
        state["mode"] = "4_then_ok"
        client2 = logan.LoganHttpClient(max_concurrency=1)
        for _ in range(4):
            with pytest.raises(logan.LoganHttpStatusError):
                client2.get_bytes(url)
        assert client2.get_bytes(url) == b"x"  # 5th is 200 -> streak reset!
        with pytest.raises(logan.LoganHttpStatusError):
            # Next single refusal (if switched back) is refusal #1, NOT #5
            state["mode"] = "5_refusals"
            state["calls"] = 0
            client2.get_bytes(url)

        # 5 consecutive 429/503 responses trip circuit breaker with LoganError and stop further calls
        state["calls"] = 0
        state["mode"] = "5_refusals"
        client3 = logan.LoganHttpClient(max_concurrency=1)
        for _ in range(4):
            with pytest.raises(logan.LoganHttpStatusError):
                client3.get_bytes(url)
        with pytest.raises(logan.LoganError, match="refusal|circuit|consecutive"):
            client3.get_bytes(url)
        assert state["calls"] == 5
        # Any subsequent attempt fails immediately before hitting network
        with pytest.raises(logan.LoganError):
            client3.get_bytes(url)
        assert state["calls"] == 5
    finally:
        srv.shutdown()
        srv.server_close()


def test_validate_logan_name_and_mount_refusals(tmp_path):
    """SQL mount names validate identifier syntax and refuse collisions with schemas.TABLES."""
    assert logan.validate_logan_name("lg") == "lg"
    assert logan.validate_logan_name("logan_rt1") == "logan_rt1"

    for bad in ("", "1lg", "lg-1", "contig_dim", "search_run"):
        with pytest.raises(ValueError):
            logan.validate_logan_name(bad)

    with pytest.raises(ValueError, match="NAME=DIR"):
        logan.resolve_logan_mount("missing_equals")

    empty_dir = tmp_path / "empty_lg"
    empty_dir.mkdir()
    with pytest.raises(ValueError, match="logan_runs.parquet"):
        logan.resolve_logan_mount(f"lg={empty_dir}")
