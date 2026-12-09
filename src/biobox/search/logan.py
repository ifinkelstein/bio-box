"""Post-hit Logan SRA contig expansion & neighborhood caller (card W-48).

Provides `bio-box search logan` (`--mode kmer|hmm`) and `bio-box sql --logan NAME=DIR`:
  1. `--mode kmer`: discovers candidate SRA runs (`SRR`/`ERR`/`DRR`) via pre-registered NCBI Pebblescout
     (`sources.yaml` `ncbi_pebblescout_api`, sending strictly scrubbed uppercase `A/C/G/T/N` sequence bytes)
     or offline `--runs-tsv`, pulls `<logan-base>/c/{acc}/{acc}.contigs.fa.zst`, and keeps contigs matching
     query canonical k-mers (and/or optional HMM hits).
  2. `--mode hmm`: streams resumable compressed byte-range slices (`--start-byte`, `--max-compressed-bytes`,
     <= 200 CPU-min per slice, 0 persistent archive bytes on `/tmp`) of `p/logan50_c1.0_nonhuman_complete.fa.zst`,
     binary-searches `cluster-to-protein.index.tsv`, fetches only matching seekable zstd frames of
     `cluster-to-protein.tsv.zst`, and pulls hit SRA contigs.
  3. Applies `DEC-65` exact `20..1,000` bp terminal repeat circularization/trimming, deduplicates `contig_uid`
     against `--release`'s `contig_index` in O(1) row groups via `KeyLookup`, calls ORFs deterministically via
     `pyrodigal` / `pyrodigal_gv` (`default` or `gv-meta`), runs decoy/overlap competition and circular-aware
     operon clustering, and writes sorted Parquet + TSV outputs, `RUN` + `run.parquet` (`recipe = "logan.v1"`),
     and optional `--export-stage` (`s2_check_inputs.py`-compatible `logan_baited.fna.gz`, `objects.json`,
     `genomes.json`).
"""

from __future__ import annotations

import bisect
import concurrent.futures
import csv
import gzip
import hashlib
import io
import json
import os
import re
import resource
import shutil
import socket
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import defaultdict
from collections.abc import Iterable, Iterator
from compression import zstd
from datetime import datetime, timezone
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pyhmmer
from blake3 import blake3

from biobox import catalog, fasta, ids, provenance
from biobox.l0seq.inputs import GenomeInput
from biobox.l0seq.lookup import KeyLookup
from biobox.l1 import genecall
from biobox.l1.domains import DOM_Z, Z_PROT
from biobox.l1.genecall import GENE_CALL_VERSION
from biobox.registry.schemas import TABLES, UID, table
from biobox.search import engine, export, pack, panel

LOGAN_RECIPE = "logan.v1"
DEFAULT_LOGAN_BASE = "https://logan-pub.s3.amazonaws.com"
LOGAN50_FASTA_KEY = "p/logan50_c1.0_nonhuman_complete.fa.zst"
LOGAN50_C2P_KEY = "p/logan50_c1.0_nonhuman_complete_cluster-to-protein.tsv.zst"
LOGAN50_C2P_INDEX_KEY = "p/logan50_c1.0_nonhuman_complete_cluster-to-protein.index.tsv"
DEFAULT_PEBBLESCOUT_URL = "https://pebblescout.ncbi.nlm.nih.gov/api/v1/submit"
DEFAULT_ENA_URL = "https://www.ebi.ac.uk/ena/portal/api/search"

USER_AGENT = "curl/8.5.0"
MAX_HTTP_CONCURRENCY = 4
CIRCUIT_BREAKER_REFUSALS = 5
REFUSAL_STATUS_CODES = frozenset({403, 429, 503})
ROW_GROUP_ROWS = 122_880
MIN_STOR_FILE_BYTES = 64 * 1024 * 1024
LOGAN_BLOCK_RESIDUES = 5_000_000
DEFAULT_SLICE_BYTES = 512 * 1024 * 1024  # 512 MiB compressed slice (~4 CPU-min at 6 CPUs)
ZSTD_MAGIC = b"\x28\xb5\x2f\xfd"

LOGAN_NAME_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
_CL_TAG_RE = re.compile(r"(?:^|\s|;)CL:([^\s#;]+)")
_CIRCULAR_RE = re.compile(
    r"(?:(?:^|[\s|;,])(?:circular\s*=\s*(?:true|yes|y|1)|circ\s*=\s*(?:true|yes|y|1)|"
    r"is_circular\s*=\s*(?:true|yes|y|1)|topology\s*=\s*circular|circular_contig|dtr\b))",
    re.IGNORECASE,
)
_MINIA_LINK_RE = re.compile(r"(?:^|\s)L:([+-]):([^:\s]+):([+-])(?=\s|$)")

_DNA_COMP = bytes.maketrans(b"ACGT", b"TGCA")
_ALLOWED_QUERY_CHARS = frozenset("ACGTUNRYSWKMBDHV")
_AMBIG_TO_N = str.maketrans({c: "N" for c in "RYSWKMBDHV"})


class LoganError(ValueError):
    """Refusal or HTTP circuit-breaker stop (exit 2)."""


class LoganStop(RuntimeError):
    """`<root>/STOP` appeared before or during a sub-step (AGENTS §7.4, exit 75)."""


class LoganHttpStatusError(OSError):
    """Single non-2xx HTTP response before the 5-refusal circuit breaker trips."""

    def __init__(self, status: int, url: str, message: str = "") -> None:
        super().__init__(f"HTTP {status} for {url}" + (f": {message}" if message else ""))
        self.status = status
        self.url = url


# --- Explicit PyArrow schemas (never modifying src/biobox/registry/schemas.py) ---------------------------

LOGAN_RUNS_SCHEMA = pa.schema([
    pa.field("run_accession", pa.string(), nullable=False),
    pa.field("discovery_mode", pa.string(), nullable=False),
    pa.field("kmer_score", pa.float32(), nullable=True),
    pa.field("n_seed_clusters", pa.uint32(), nullable=False),
    pa.field("n_wanted_contigs", pa.uint32(), nullable=False),
    pa.field("compressed_bytes", pa.int64(), nullable=False),
    pa.field("status", pa.string(), nullable=False),
    pa.field("n_contigs_kept", pa.uint32(), nullable=False),
    pa.field("n_contigs_in_release", pa.uint32(), nullable=False),
    pa.field("n_contigs_short", pa.uint32(), nullable=False),
    pa.field("biome", pa.string(), nullable=True),
    pa.field("library_source", pa.string(), nullable=True),
])

LOGAN_CONTIGS_SCHEMA = pa.schema([
    pa.field("contig_uid", UID, nullable=False),
    pa.field("logan_contig_id", pa.string(), nullable=False),
    pa.field("run_accession", pa.string(), nullable=False),
    pa.field("contig_len", pa.int64(), nullable=False),
    pa.field("raw_len", pa.int64(), nullable=False),
    pa.field("is_circular", pa.bool_(), nullable=False),
    pa.field("dtr_trimmed_bp", pa.uint32(), nullable=False),
    pa.field("already_in_release", pa.bool_(), nullable=False),
    pa.field("kmer_hits", pa.uint32(), nullable=False),
    pa.field("kmer_frac", pa.float32(), nullable=False),
    pa.field("n_orfs", pa.uint32(), nullable=False),
    pa.field("n_hit_orfs", pa.uint32(), nullable=False),
    pa.field("n_loci", pa.uint32(), nullable=False),
    pa.field("models_hit", pa.string(), nullable=False),
    pa.field("biome", pa.string(), nullable=True),
])

PROTEIN_HITS_SCHEMA = panel.PROTEIN_HITS_SCHEMA
ORF_HITS_SCHEMA = panel.ORF_HITS_SCHEMA
LOCI_SUMMARY_SCHEMA = panel.LOCI_SUMMARY_SCHEMA

LOGAN_VIEW_FILES = (
    ("runs", "logan_runs.parquet"),
    ("contigs", "logan_contigs.parquet"),
    ("protein_hits", "protein_hits.parquet"),
    ("orf_hits", "orf_hits.parquet"),
    ("loci", "loci_summary.parquet"),
)


# --- Outbound DNA payload scrubbing & canonical k-mers (AGENTS §8) --------------------------------------


def scrub_dna_payload(raw_input: str | bytes) -> bytes:
    """Strip FASTA headers (`>`) and `#` comments, normalize IUPAC to uppercase `ACGTN`, and refuse any other byte."""
    text = raw_input.decode("utf-8", "strict") if isinstance(raw_input, (bytes, bytearray)) else str(raw_input)
    records: list[list[str]] = []
    cur: list[str] = []
    for lineno, raw_line in enumerate(text.splitlines(), 1):
        stripped = raw_line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        if stripped.startswith(">"):
            if cur:
                records.append(cur)
                cur = []
            continue
        compact = "".join(stripped.split()).upper()
        bad = next((ch for ch in compact if ch not in _ALLOWED_QUERY_CHARS), None)
        if bad is not None:
            raise LoganError(
                f"query sequence contains non-IUPAC character {bad!r} on line {lineno}; "
                "refusing outbound query (only IUPAC nucleotide letters are permitted)"
            )
        norm = compact.replace("U", "T").translate(_AMBIG_TO_N)
        cur.append(norm)
    if cur:
        records.append(cur)
    non_empty = ["".join(r) for r in records if "".join(r)]
    if not non_empty:
        raise LoganError("query sequence is empty after stripping headers and comments")
    joined = ("N" * 50).join(non_empty).encode("ascii")
    if not re.fullmatch(rb"[ACGTN]+", joined):
        raise LoganError("internal error: scrubbed query payload contained bytes outside ACGTN")
    return joined


def canonical_kmers(seq: bytes | str, k: int = 25) -> set[bytes]:
    """Return distinct canonical k-mers (`min(w, revcomp(w))`) across contiguous `ACGT` runs."""
    if k < 1:
        raise ValueError(f"k must be >= 1, got {k}")
    raw = seq.encode("ascii") if isinstance(seq, str) else bytes(seq)
    upper = raw.upper().replace(b"U", b"T")
    out: set[bytes] = set()
    for part in re.split(rb"[^ACGT]+", upper):
        n = len(part)
        if n < k:
            continue
        rc_part = part.translate(_DNA_COMP)[::-1]
        for i in range(n - k + 1):
            f_mer = part[i : i + k]
            r_mer = rc_part[n - i - k : n - i]
            out.add(f_mer if f_mer <= r_mer else r_mer)
    return out


def score_contig_kmers(contig_seq: bytes | str, query_kmers: set[bytes], k: int = 25) -> tuple[int, float]:
    """Return `(matched_query_kmers, matched_fraction_of_query_kmers)` for `contig_seq`."""
    if not query_kmers:
        return 0, 0.0
    raw = contig_seq.encode("ascii") if isinstance(contig_seq, str) else bytes(contig_seq)
    upper = raw.upper().replace(b"U", b"T")
    matched: set[bytes] = set()
    q_total = len(query_kmers)
    for part in re.split(rb"[^ACGT]+", upper):
        n = len(part)
        if n < k:
            continue
        rc_part = part.translate(_DNA_COMP)[::-1]
        for i in range(n - k + 1):
            f_mer = part[i : i + k]
            r_mer = rc_part[n - i - k : n - i]
            canon = f_mer if f_mer <= r_mer else r_mer
            if canon in query_kmers:
                matched.add(canon)
                if len(matched) == q_total:
                    return q_total, 1.0
    hits = len(matched)
    return hits, hits / q_total


# --- HTTP client with <= 4 concurrency, curl UA, and 5-refusal circuit breaker --------------------------


class LoganHttpClient:
    """Bounded HTTP client (`<= 4` concurrent requests, `User-Agent: curl/8.5.0`, 5-refusal circuit breaker)."""

    def __init__(self, *, max_concurrency: int = MAX_HTTP_CONCURRENCY, timeout: float = 120.0) -> None:
        eff = max(1, min(int(max_concurrency), MAX_HTTP_CONCURRENCY))
        self.max_concurrency = eff
        self.timeout = float(timeout)
        self._sem = threading.BoundedSemaphore(eff)
        self._lock = threading.Lock()
        self._consecutive_refusals = 0
        self._tripped_error: str | None = None

    def _check_not_tripped(self) -> None:
        with self._lock:
            if self._tripped_error is not None:
                raise LoganError(self._tripped_error)

    def _record_success(self) -> None:
        with self._lock:
            self._consecutive_refusals = 0

    def _record_status(self, code: int, url: str) -> None:
        if code in REFUSAL_STATUS_CODES:
            with self._lock:
                self._consecutive_refusals += 1
                if self._consecutive_refusals >= CIRCUIT_BREAKER_REFUSALS:
                    self._tripped_error = (
                        f"HTTP circuit breaker tripped after {self._consecutive_refusals} consecutive "
                        f"refusals (last HTTP {code} from {url})"
                    )
                    raise LoganError(self._tripped_error)

    def request(
        self,
        url: str,
        *,
        method: str = "GET",
        data: bytes | None = None,
        extra_headers: dict[str, str] | None = None,
    ) -> tuple[int, dict[str, str], bytes]:
        self._check_not_tripped()
        hdrs = {"User-Agent": USER_AGENT}
        if extra_headers:
            hdrs.update(extra_headers)
        req = urllib.request.Request(url, data=data, headers=hdrs, method=method)
        with self._sem:
            self._check_not_tripped()
            try:
                with urllib.request.urlopen(req, timeout=self.timeout) as resp:
                    status = int(getattr(resp, "status", 200))
                    resp_headers = {k.lower(): v for k, v in resp.headers.items()}
                    body = b"" if method == "HEAD" else resp.read()
                self._record_success()
                return status, resp_headers, body
            except urllib.error.HTTPError as exc:
                code = int(exc.code)
                try:
                    exc.read()
                except Exception:
                    pass
                self._record_status(code, url)
                raise LoganHttpStatusError(code, url, str(exc.reason)) from exc
            except urllib.error.URLError as exc:
                raise LoganError(f"network error fetching {url}: {exc}") from exc

    def head_content_length(self, url: str) -> int | None:
        _, hdrs, _ = self.request(url, method="HEAD")
        cl = hdrs.get("content-length")
        return int(cl) if cl and cl.isdigit() else None

    def get_bytes(self, url: str, *, byte_range: tuple[int, int] | None = None) -> bytes:
        extra = {}
        if byte_range is not None:
            lo, hi = byte_range
            extra["Range"] = f"bytes={lo}-{hi}"
        _, _, body = self.request(url, method="GET", extra_headers=extra)
        return body

    def post_raw_dna(self, url: str, scrubbed_dna: bytes) -> tuple[dict[str, str], bytes]:
        if not re.fullmatch(rb"[ACGTN]+", scrubbed_dna):
            raise LoganError("refusing to POST un-scrubbed nucleotide payload")
        _, hdrs, body = self.request(
            url,
            method="POST",
            data=scrubbed_dna,
            extra_headers={"Content-Type": "text/plain; charset=ascii"},
        )
        return hdrs, body


def _is_http_url(spec: str | Path) -> bool:
    s = str(spec)
    return s.startswith("http://") or s.startswith("https://")


def _join_logan_ref(base: str | Path, rel_key: str) -> str | Path:
    if _is_http_url(base):
        return str(base).rstrip("/") + "/" + rel_key.lstrip("/")
    return Path(base) / rel_key


# --- In-process multi-frame zstd streaming & byte-range slicing (no external zstd binary needed) ---------


def _new_zstd_decompressor() -> zstd.ZstdDecompressor:
    return zstd.ZstdDecompressor(options={zstd.DecompressionParameter.window_log_max: 31})


def decompress_zstd_bytes(data: bytes) -> bytes:
    """Decompress one or more concatenated zstd frames (plus skippable seek tables) in memory."""
    out: list[bytes] = []
    mv = memoryview(data)
    pos = 0
    n = len(mv)
    while pos < n:
        if pos + 8 <= n:
            magic = int.from_bytes(mv[pos : pos + 4], "little")
            if 0x184D2A50 <= magic <= 0x184D2A5F:
                fsize = int.from_bytes(mv[pos + 4 : pos + 8], "little")
                pos += 8 + fsize
                continue
        d = _new_zstd_decompressor()
        chunk = d.decompress(mv[pos:])
        consumed = (n - pos) - len(d.unused_data)
        if not d.eof or consumed <= 0:
            raise LoganError("truncated zstd frame encountered while decompressing bytes")
        out.append(chunk)
        pos += consumed
    return b"".join(out)


class _SeekableByteSource:
    """Uniform random-access chunk reader over either a local `Path` or an HTTP `Range:` URL."""

    def __init__(self, source: str | Path, http_client: LoganHttpClient | None = None) -> None:
        self.source = source
        self.is_http = _is_http_url(source)
        self.http_client = http_client or (LoganHttpClient() if self.is_http else None)
        self._fh = None
        if self.is_http:
            assert self.http_client is not None
            cl = self.http_client.head_content_length(str(source))
            if cl is None:
                # Fallback probe of byte 0..0 for Content-Range
                _, hdrs, body = self.http_client.request(
                    str(source), method="GET", extra_headers={"Range": "bytes=0-0"}
                )
                cr = hdrs.get("content-range", "")
                if "/" in cr:
                    tot_s = cr.rsplit("/", 1)[-1].strip()
                    cl = int(tot_s) if tot_s.isdigit() else len(body)
                else:
                    cl = len(body)
            self.total_bytes = int(cl)
        else:
            p = Path(source)
            if not p.is_file():
                raise FileNotFoundError(f"Logan file does not exist: {p}")
            self.total_bytes = p.stat().st_size
            self._fh = p.open("rb")

    def read_range(self, lo: int, hi_excl: int) -> bytes:
        lo = max(0, lo)
        hi_excl = min(self.total_bytes, hi_excl)
        if lo >= hi_excl:
            return b""
        if self.is_http:
            assert self.http_client is not None
            return self.http_client.get_bytes(str(self.source), byte_range=(lo, hi_excl - 1))
        assert self._fh is not None
        self._fh.seek(lo)
        return self._fh.read(hi_excl - lo)

    def close(self) -> None:
        if self._fh is not None:
            self._fh.close()
            self._fh = None

    def __enter__(self) -> _SeekableByteSource:
        return self

    def __exit__(self, *exc) -> None:
        self.close()


def _is_skippable_magic(buf: bytes | memoryview, pos: int = 0) -> int | None:
    """If `buf[pos:]` starts with a zstd skippable frame header, return total skippable frame byte length."""
    if len(buf) - pos < 8:
        return None
    magic = int.from_bytes(buf[pos : pos + 4], "little")
    if 0x184D2A50 <= magic <= 0x184D2A5F:
        fsize = int.from_bytes(buf[pos + 4 : pos + 8], "little")
        return 8 + fsize
    return None


class _PrefetchBuf:
    """Sliding byte window `[base, base + len(data))` over a `_SeekableByteSource`."""

    __slots__ = ("data", "base")

    def __init__(self, data: bytes = b"", base: int = 0) -> None:
        self.data = bytearray(data)
        self.base = base


def _decompress_one_frame_at(src: _SeekableByteSource, offset: int, pbuf: _PrefetchBuf) -> tuple[bytes, int] | None:
    """Decompress a single zstd frame (or skip skippable frames) starting at `offset`.

    Returns `(decompressed_bytes, next_frame_offset)` or `None` if only skippable frames remain to EOF.
    Raises `zstd.ZstdError` if `offset` is not a valid frame start.
    """
    cur = offset
    fetch_step = 4 * 1024 * 1024  # 4 MiB HTTP Range window
    while cur < src.total_bytes:
        if cur < pbuf.base or cur + 8 > pbuf.base + len(pbuf.data):
            chunk = src.read_range(cur, min(src.total_bytes, cur + fetch_step))
            pbuf.data[:] = chunk
            pbuf.base = cur
        rel = cur - pbuf.base
        skip_total = _is_skippable_magic(pbuf.data, rel)
        if skip_total is not None:
            cur += skip_total
            continue
        if bytes(pbuf.data[rel : rel + 4]) != ZSTD_MAGIC:
            raise zstd.ZstdError("not at zstd frame magic")

        d = _new_zstd_decompressor()
        out_parts: list[bytes] = []
        feed_pos = cur
        while not d.eof:
            if feed_pos < pbuf.base or feed_pos >= pbuf.base + len(pbuf.data):
                if feed_pos >= src.total_bytes:
                    raise zstd.ZstdError("unexpected EOF inside zstd frame")
                chunk = src.read_range(feed_pos, min(src.total_bytes, feed_pos + fetch_step))
                if not chunk:
                    raise zstd.ZstdError("empty read inside zstd frame")
                pbuf.data[:] = chunk
                pbuf.base = feed_pos
            rel_f = feed_pos - pbuf.base
            avail = memoryview(pbuf.data)[rel_f:]
            dec = d.decompress(avail)
            consumed = len(avail) - len(d.unused_data)
            if dec:
                out_parts.append(dec)
            if consumed == 0 and not d.eof:
                end_now = pbuf.base + len(pbuf.data)
                more = src.read_range(end_now, min(src.total_bytes, end_now + fetch_step))
                if not more:
                    raise zstd.ZstdError("truncated zstd frame")
                pbuf.data.extend(more)
                continue
            feed_pos += consumed
        nxt = feed_pos
        while nxt < src.total_bytes:
            if nxt < pbuf.base or nxt + 8 > pbuf.base + len(pbuf.data):
                chunk = src.read_range(nxt, min(src.total_bytes, nxt + 65536))
                pbuf.data[:] = chunk
                pbuf.base = nxt
            sk = _is_skippable_magic(pbuf.data, nxt - pbuf.base)
            if sk is not None:
                nxt += sk
            else:
                break
        return b"".join(out_parts), nxt
    return None


def _find_first_frame_offset(src: _SeekableByteSource, start_byte: int, pbuf: _PrefetchBuf) -> int:
    """Find `first_valid_frame_offset` at or after `start_byte` and populate `pbuf`."""
    if start_byte <= 0:
        chunk = src.read_range(0, min(src.total_bytes, 4 * 1024 * 1024))
        pbuf.data[:] = chunk
        pbuf.base = 0
        return 0

    pos = start_byte
    scan_step = 4 * 1024 * 1024
    while pos < src.total_bytes:
        chunk = src.read_range(pos, min(src.total_bytes, pos + scan_step))
        if not chunk:
            break
        idx = 0
        while idx < len(chunk):
            sk = _is_skippable_magic(chunk, idx)
            if sk is not None and pos + idx + sk <= src.total_bytes:
                pbuf.data[:] = chunk[idx:]
                pbuf.base = pos + idx
                return pos + idx
            m_pos = chunk.find(ZSTD_MAGIC, idx)
            if m_pos < 0:
                break
            cand = pos + m_pos
            try:
                _decompress_one_frame_at(src, cand, _PrefetchBuf(chunk[m_pos:], cand))
                pbuf.data[:] = chunk[m_pos:]
                pbuf.base = cand
                return cand
            except zstd.ZstdError:
                idx = m_pos + 1
        if pos + len(chunk) >= src.total_bytes:
            break
        pos += max(1, len(chunk) - 3)
    return src.total_bytes


def iter_zstd_fasta_slice(
    source: str | Path,
    *,
    start_byte: int = 0,
    max_compressed_bytes: int = 0,
    http_client: LoganHttpClient | None = None,
) -> tuple[Iterator[tuple[str, bytes]], dict[str, int]]:
    """Stream FASTA `(header, seq_bytes)` from a frame-aligned byte slice of a multi-frame `.fa.zst`.

    Returns `(records_iterator, progress_dict)` where `progress_dict` populates `next_byte`,
    `compressed_bytes_read`, and `total_bytes` as the iterator runs to completion.
    Every FASTA record is owned by the unique slice owning the zstd frame where its `>` byte starts.
    """
    src = _SeekableByteSource(source, http_client=http_client)
    info = {
        "start_byte": int(start_byte),
        "next_byte": int(start_byte),
        "compressed_bytes_read": 0,
        "total_bytes": src.total_bytes,
    }

    def _gen() -> Iterator[tuple[str, bytes]]:
        try:
            if start_byte >= src.total_bytes:
                info["next_byte"] = src.total_bytes
                return
            pbuf = _PrefetchBuf()
            first_off = _find_first_frame_offset(src, start_byte, pbuf)
            if first_off >= src.total_bytes:
                info["next_byte"] = src.total_bytes
                return

            raw_stop = src.total_bytes if max_compressed_bytes <= 0 else min(src.total_bytes, start_byte + max_compressed_bytes)
            eff_stop = max(raw_stop, first_off + 1)

            cur_off = first_off
            skip_leading_fragment = first_off > 0
            first_owned_seen = False
            carry = bytearray()
            cur_hdr: str | None = None
            cur_seq: list[bytes] = []

            def _feed_fasta_bytes(data: bytes) -> Iterator[tuple[str, bytes]]:
                nonlocal cur_hdr, cur_seq
                carry.extend(data)
                lines = carry.split(b"\n")
                tail = lines.pop()
                carry.clear()
                carry.extend(tail)
                for raw_line in lines:
                    line = raw_line.rstrip(b"\r")
                    if not line:
                        continue
                    if line.startswith(b">"):
                        if cur_hdr is not None:
                            yield cur_hdr, b"".join(cur_seq)
                        cur_hdr = line[1:].decode("utf-8", "replace").strip()
                        cur_seq = []
                    elif cur_hdr is not None:
                        cur_seq.append(line.strip())

            while cur_off < eff_stop and cur_off < src.total_bytes:
                res = _decompress_one_frame_at(src, cur_off, pbuf)
                if res is None:
                    cur_off = src.total_bytes
                    break
                dec_bytes, nxt_off = res
                cur_off = nxt_off
                if not dec_bytes:
                    continue
                if not first_owned_seen:
                    first_owned_seen = True
                    if skip_leading_fragment and not dec_bytes.startswith(b">"):
                        nl_gt = dec_bytes.find(b"\n>")
                        if nl_gt < 0:
                            first_owned_seen = False
                            continue
                        dec_bytes = dec_bytes[nl_gt + 1 :]
                yield from _feed_fasta_bytes(dec_bytes)

            next_slice_byte = cur_off
            info["next_byte"] = next_slice_byte
            info["compressed_bytes_read"] = max(0, next_slice_byte - start_byte)

            spill_off = cur_off
            if cur_hdr is not None or carry:
                first_spill = True
                while spill_off < src.total_bytes:
                    res = _decompress_one_frame_at(src, spill_off, pbuf)
                    if res is None:
                        break
                    dec_bytes, nxt_off = res
                    spill_off = nxt_off
                    if not dec_bytes:
                        continue
                    if first_spill:
                        first_spill = False
                        if not carry and dec_bytes.startswith(b">"):
                            break
                    combined_probe = bytes(carry) + dec_bytes
                    nl_gt = combined_probe.find(b"\n>")
                    if nl_gt >= 0:
                        take_from_dec = nl_gt + 1 - len(carry)
                        if take_from_dec > 0:
                            yield from _feed_fasta_bytes(dec_bytes[:take_from_dec])
                        break
                    yield from _feed_fasta_bytes(dec_bytes)

            # Flush any remaining trailing line without newline
            if carry:
                rem = bytes(carry).rstrip(b"\r\n")
                carry.clear()
                if rem:
                    if rem.startswith(b">"):
                        if cur_hdr is not None:
                            yield cur_hdr, b"".join(cur_seq)
                        cur_hdr = rem[1:].decode("utf-8", "replace").strip()
                        cur_seq = []
                    elif cur_hdr is not None:
                        cur_seq.append(rem.strip())
            if cur_hdr is not None:
                yield cur_hdr, b"".join(cur_seq)
        finally:
            src.close()

    return _gen(), info


def read_zstd_fasta_slice(
    source: str | Path,
    *,
    start_byte: int = 0,
    max_compressed_bytes: int = 0,
    http_client: LoganHttpClient | None = None,
) -> tuple[list[tuple[str, bytes]], int, int]:
    """Materialize `(records, next_byte, compressed_bytes_read)` for a `.fa.zst` slice."""
    gen, info = iter_zstd_fasta_slice(
        source, start_byte=start_byte, max_compressed_bytes=max_compressed_bytes, http_client=http_client,
    )
    records = list(gen)
    return records, info["next_byte"], info["compressed_bytes_read"]


# --- Logan headers, cluster-to-protein frame lookup, and DEC-65 DTR trimming ----------------------------


def parse_protein_id(protein_id: str) -> tuple[str, str, int]:
    """Parse `<run_acc>_<contig_num>_<gene_num>` -> `(run_acc, logan_contig_id, gene_idx)`."""
    tok = protein_id.strip()
    if tok.startswith("CL:"):
        tok = tok[3:]
    parts = tok.rsplit("_", 2)
    if len(parts) != 3 or not parts[2].isdigit():
        raise ValueError(f"unrecognized Logan protein_id format: {protein_id!r}")
    run_acc, contig_num, gene_str = parts
    return run_acc, f"{run_acc}_{contig_num}", int(gene_str)


def parse_logan_protein_header(header: str) -> dict:
    """Parse a `logan50` FASTA header (`>CL:<cid> <pid> ...`, `><pid> ... CL:<cid>`, or bare `><pid>`)."""
    raw = header.lstrip(">").strip()
    tokens = raw.split()
    if not tokens:
        raise ValueError(f"empty FASTA header: {header!r}")
    cl_match = _CL_TAG_RE.search(raw)
    first = tokens[0]
    if first.startswith("CL:"):
        cluster_id = first[3:]
        protein_id = tokens[1] if len(tokens) > 1 and not tokens[1].startswith("#") else cluster_id
    else:
        protein_id = first
        cluster_id = cl_match.group(1) if cl_match else protein_id
    try:
        run_acc, contig_id, gene_idx = parse_protein_id(protein_id)
    except ValueError:
        run_acc, contig_id, gene_idx = "", protein_id, 0
    return {
        "protein_id": protein_id,
        "cluster_id": cluster_id,
        "run_acc": run_acc,
        "contig_id": contig_id,
        "gene_idx": gene_idx,
    }


def load_cluster_index_text(text: str) -> list[tuple[str, int]]:
    entries: list[tuple[str, int]] = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t") if "\t" in line else line.split()
        if len(parts) >= 2:
            entries.append((parts[0], int(parts[1])))
    return entries


def load_cluster_index(index_path: Path) -> list[tuple[str, int]]:
    """Load Logan `cluster-to-protein.index.tsv` -> sorted list of `(first_cluster_id, byte_offset)`."""
    return load_cluster_index_text(Path(index_path).read_text(encoding="utf-8", errors="replace"))


def locate_cluster_frames(
    index: list[tuple[str, int]],
    cluster_ids: Iterable[str],
    total_bytes: int,
) -> list[tuple[int, int, set[str]]]:
    """Binary-search `index` to map `cluster_ids` to sorted `(start_byte, end_byte, wanted_set)` frames."""
    if not index:
        return []
    keys = [k for k, _ in index]
    by_frame: dict[int, set[str]] = defaultdict(set)
    for cid in cluster_ids:
        pos = bisect.bisect_right(keys, cid) - 1
        if pos < 0:
            pos = 0
        by_frame[pos].add(cid)
    frames: list[tuple[int, int, set[str]]] = []
    for pos in sorted(by_frame):
        start_b = index[pos][1]
        end_b = (index[pos + 1][1] - 1) if (pos + 1 < len(index)) else (total_bytes - 1)
        frames.append((start_b, end_b, by_frame[pos]))
    return frames


def resolve_cluster_members_from_lines(
    lines: Iterable[str],
    wanted_clusters: set[str],
    *,
    max_members_per_cluster: int | None = None,
) -> dict[str, list[str]]:
    """Parse `<cluster_rep>\t<member_protein_id>` lines for `wanted_clusters`."""
    members: dict[str, set[str]] = defaultdict(set)
    for raw in lines:
        line = raw.strip()
        if not line:
            continue
        parts = line.split()
        if len(parts) < 2:
            continue
        cid, mid = parts[0], parts[1]
        if cid in wanted_clusters:
            members[cid].add(mid)
    out: dict[str, list[str]] = {}
    for cid in sorted(members):
        mset = members[cid]
        ordered: list[str] = []
        if cid in mset:
            ordered.append(cid)
        ordered.extend(sorted(x for x in mset if x != cid))
        if max_members_per_cluster is not None and max_members_per_cluster > 0 and len(ordered) > max_members_per_cluster:
            ordered = ordered[:max_members_per_cluster]
        out[cid] = ordered
    return out


def _is_logan_header_circular(header: str) -> bool:
    raw = header.lstrip(">").strip()
    if _CIRCULAR_RE.search(raw):
        return True
    tok0 = raw.split()[0] if raw else ""
    ctg_num = tok0.rsplit("_", 1)[-1] if "_" in tok0 else tok0
    for m in _MINIA_LINK_RE.finditer(raw):
        s1, target, s2 = m.group(1), m.group(2), m.group(3)
        if s1 == s2 and (target == ctg_num or target == tok0):
            return True
    return False


def _is_low_complexity_repeat(rep: bytes) -> bool:
    k = len(rep)
    if k == 0 or len(set(rep)) <= 2:
        return True
    max_base = max(rep.count(b) for b in b"ACGTN")
    if max_base / k > 0.80:
        return True
    if k >= 4 and rep == (rep[:2] * ((k + 1) // 2))[:k]:
        return True
    return False


def trim_logan_contig(
    header: str,
    raw_seq: bytes,
    *,
    trim_dtr: bool = True,
    min_dtr_bp: int = 20,
    max_dtr_bp: int = 1000,
) -> tuple[bytes, bool, int]:
    """Apply `DEC-65 (1)` terminal-repeat circularization/trimming to a metagenomic Logan contig.

    Returns `(final_uppercase_seq, is_circular, dtr_trimmed_bp)`:
      - Unflagged contig -> `(upper_seq, False, 0)`
      - Circular/self-loop-flagged contig:
        - Exact repeat `> max_dtr_bp` (`long`) -> `(upper_seq, False, 0)`
        - Exact repeat in `min_dtr_bp..max_dtr_bp`:
          - Low-complexity -> `(upper_seq, False, 0)`
          - Complex -> `(upper_seq[:-k], True, k)` (or `(upper_seq, True, 0)` if `trim_dtr=False`)
        - No terminal repeat -> `(upper_seq, True, 0)`
    """
    upper = raw_seq.strip().upper()
    if not _is_logan_header_circular(header):
        return upper, False, 0

    n = len(upper)
    if n < 2 * min_dtr_bp + 1:
        return upper, True, 0

    # Check for long (> max_dtr_bp) repeat up to 2,000 bp per DEC-65 (1)
    long_hi = min(2000, n // 2 - 1)
    for k in range(long_hi, max_dtr_bp, -1):
        if upper[:k] == upper[n - k :]:
            return upper, False, 0

    hi = min(max_dtr_bp, n // 2 - 1)
    for k in range(hi, min_dtr_bp - 1, -1):
        if upper[:k] == upper[n - k :]:
            rep = upper[:k]
            if _is_low_complexity_repeat(rep):
                return upper, False, 0
            if trim_dtr:
                return upper[:-k], True, k
            return upper, True, 0

    return upper, True, 0


# --- Bounded O(1) release `contig_uid` deduplicator (AGENTS §4.1, §4.4) ----------------------------------


class ReleaseContigDedup:
    """Bounded-memory `O(1)` row-group-pruning `contig_uid` lookup against a release's `contig_index`."""

    def __init__(self, contig_index_files: list[Path]) -> None:
        self._files = list(contig_index_files)
        self._lookup = (
            KeyLookup(self._files, "contig_uid", ["contig_uid", "is_default_variant"])
            if self._files
            else None
        )
        self._cache: dict[bytes, bool] = {}

    @classmethod
    def from_release(cls, root: Path, release: str, manifest: dict | None = None) -> ReleaseContigDedup:
        man = manifest if manifest is not None else export.release_manifest(root, release)
        files = export.release_files(root, release, man)
        ci_files = list(files.table("contig_index"))
        return cls(ci_files)

    def contains(self, contig_uid: bytes) -> bool:
        cached = self._cache.get(contig_uid)
        if cached is not None:
            return cached
        if self._lookup is None:
            return False
        hit = self._lookup.find_first(contig_uid, lambda r: bool(r["is_default_variant"])) is not None
        if len(self._cache) < 100_000:
            self._cache[contig_uid] = hit
        return hit

    def close(self) -> None:
        self._lookup = None
        self._cache.clear()

    def __enter__(self) -> ReleaseContigDedup:
        return self

    def __exit__(self, *exc) -> None:
        self.close()


# --- Pebblescout & `--runs-tsv` run discovery + ENA biome metadata ---------------------------------------


def parse_runs_tsv_text(text: str) -> list[tuple[str, float | None]]:
    """Parse `run_accession` + optional `kmer_score` from TSV or whitespace-delimited lines."""
    runs: dict[str, float | None] = {}
    lines = [ln.strip() for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    if not lines:
        return []
    delim = "\t" if "\t" in lines[0] else None
    first_cols = [c.strip() for c in (lines[0].split(delim) if delim else lines[0].split())]
    header_names = {c.lower() for c in first_cols}
    has_header = bool(header_names & {"run_accession", "run", "acc", "accession", "srr", "score", "kmer_score", "pbsscore"})
    acc_idx = 0
    score_idx: int | None = 1 if len(first_cols) >= 2 else None
    start_row = 0
    if has_header:
        start_row = 1
        lower_cols = [c.lower() for c in first_cols]
        for cand in ("run_accession", "run", "acc", "accession"):
            if cand in lower_cols:
                acc_idx = lower_cols.index(cand)
                break
        score_idx = None
        for cand in ("kmer_score", "pbsscore", "score", "pct_kmers"):
            if cand in lower_cols:
                score_idx = lower_cols.index(cand)
                break

    for ln in lines[start_row:]:
        cols = [c.strip() for c in (ln.split(delim) if delim else ln.split())]
        if len(cols) <= acc_idx:
            continue
        acc = cols[acc_idx]
        if not acc:
            continue
        sc: float | None = None
        if score_idx is not None and len(cols) > score_idx and cols[score_idx] not in ("", "-", "NA", "null"):
            try:
                sc = float(cols[score_idx])
            except ValueError:
                sc = None
        if acc not in runs or (sc is not None and (runs[acc] is None or sc > runs[acc])):
            runs[acc] = sc

    return sorted(runs.items(), key=lambda kv: (-(kv[1] if kv[1] is not None else -1e9), kv[0]))


def _extract_runs_from_json(payload: object) -> list[tuple[str, float | None]]:
    items: list = []
    if isinstance(payload, list):
        items = payload
    elif isinstance(payload, dict):
        for key in ("runs", "matches", "results", "hits", "data"):
            if isinstance(payload.get(key), list):
                items = payload[key]
                break
    runs: dict[str, float | None] = {}
    for item in items:
        if isinstance(item, str):
            runs.setdefault(item.strip(), None)
        elif isinstance(item, dict):
            acc = str(
                item.get("run_accession")
                or item.get("run")
                or item.get("acc")
                or item.get("accession")
                or ""
            ).strip()
            if not acc:
                continue
            sc_raw = item.get("kmer_score", item.get("pbsscore", item.get("score")))
            sc = float(sc_raw) if sc_raw is not None else None
            if acc not in runs or (sc is not None and (runs[acc] is None or sc > runs[acc])):
                runs[acc] = sc
    return sorted(runs.items(), key=lambda kv: (-(kv[1] if kv[1] is not None else -1e9), kv[0]))


def query_pebblescout_runs(
    scrubbed_dna: bytes,
    http_client: LoganHttpClient,
    *,
    pebblescout_url: str = DEFAULT_PEBBLESCOUT_URL,
    max_runs: int = 200,
    poll_timeout_s: float = 120.0,
) -> list[tuple[str, float | None]]:
    """Submit strictly scrubbed `ACGTN` bytes to Pebblescout (supporting async submit+poll and sync JSON/TSV)."""
    hdrs, body = http_client.post_raw_dna(pebblescout_url, scrubbed_dna)
    ctype = hdrs.get("content-type", "").lower()
    text = body.decode("utf-8", "replace").strip()
    if not text:
        return []

    parsed_json = None
    if "json" in ctype or text.startswith("{") or text.startswith("["):
        try:
            parsed_json = json.loads(text)
        except json.JSONDecodeError:
            parsed_json = None

    if parsed_json is None:
        ranked = parse_runs_tsv_text(text)
        return ranked[:max_runs] if max_runs > 0 else ranked

    if isinstance(parsed_json, dict) and (
        "status_url" in parsed_json or ("request_id" in parsed_json and not any(k in parsed_json for k in ("runs", "matches", "results", "hits")))
    ):
        req_id = str(parsed_json.get("request_id", ""))
        base_root = pebblescout_url.rsplit("/submit", 1)[0]
        status_url = str(parsed_json.get("status_url") or f"{base_root}/status/{req_id}")
        deadline = time.monotonic() + poll_timeout_s
        poll_delay = 0.05
        results_url: str | None = parsed_json.get("results_url")
        final_obj: object = parsed_json
        while time.monotonic() < deadline:
            st_bytes = http_client.get_bytes(status_url)
            st_obj = json.loads(st_bytes.decode("utf-8", "replace"))
            st_str = str(st_obj.get("status", "")).lower()
            if st_str in ("done", "complete", "completed", "succeeded", "ok", "finished"):
                final_obj = st_obj
                results_url = st_obj.get("results_url") or results_url
                break
            if st_str in ("failed", "error"):
                raise LoganError(f"Pebblescout request {req_id} failed: {st_obj}")
            time.sleep(min(poll_delay, max(0.01, deadline - time.monotonic())))
            poll_delay = min(1.0, poll_delay * 1.5)
        else:
            raise LoganError(f"timed out polling Pebblescout status at {status_url}")

        inline = _extract_runs_from_json(final_obj)
        if inline:
            return inline[:max_runs] if max_runs > 0 else inline
        if not results_url and req_id:
            results_url = f"{base_root}/results/{req_id}"
        if results_url:
            res_bytes = http_client.get_bytes(str(results_url))
            res_txt = res_bytes.decode("utf-8", "replace").strip()
            if res_txt.startswith("{") or res_txt.startswith("["):
                ranked = _extract_runs_from_json(json.loads(res_txt))
            else:
                ranked = parse_runs_tsv_text(res_txt)
            return ranked[:max_runs] if max_runs > 0 else ranked
        return []

    ranked = _extract_runs_from_json(parsed_json)
    return ranked[:max_runs] if max_runs > 0 else ranked


def fetch_ena_biomes(
    run_accs: list[str],
    http_client: LoganHttpClient,
    *,
    ena_url: str = DEFAULT_ENA_URL,
    batch_size: int = 40,
) -> dict[str, tuple[str | None, str | None]]:
    """Query ENA Portal API for `(biome, library_source)` per run accession."""
    out: dict[str, tuple[str | None, str | None]] = {}
    fields = (
        "run_accession,sample_accession,study_accession,scientific_name,tax_id,"
        "library_source,library_strategy,instrument_platform,base_count"
    )
    for i in range(0, len(run_accs), batch_size):
        chunk = run_accs[i : i + batch_size]
        query = " OR ".join(f'run_accession="{r}"' for r in chunk)
        sep = "&" if "?" in ena_url else "?"
        url = f"{ena_url}{sep}" + urllib.parse.urlencode({
            "result": "read_run",
            "query": query,
            "fields": fields,
            "limit": "0",
            "format": "tsv",
        })
        try:
            body = http_client.get_bytes(url)
        except LoganHttpStatusError:
            continue
        reader = csv.DictReader(io.StringIO(body.decode("utf-8", "replace")), delimiter="\t")
        for row in reader:
            ra = (row.get("run_accession") or "").strip()
            if not ra:
                continue
            sci = (row.get("scientific_name") or "").strip() or None
            lsrc = (row.get("library_source") or "").strip() or None
            out[ra] = (sci, lsrc)
    return out


# --- Gene calling, protein scanning, and local locus rendering -------------------------------------------


def call_orfs_on_contig(
    contig_uid: bytes,
    seq: bytes,
    *,
    is_circular: bool,
    genecall_mode: str = "gv-meta",
) -> list[dict]:
    """Deterministically call ORFs on one Logan contig with 0-based half-open coordinates (`AGENTS.md` §3.1–3.3)."""
    genome = GenomeInput((contig_uid,), 11, kind="prokaryote", circular=(contig_uid,) if is_circular else ())
    raw_calls = genecall._call(genome, {contig_uid: seq.upper().decode("ascii")}, genecall_mode=genecall_mode)
    cds_kind = ids.KIND["cds"]
    orfs: list[dict] = []
    for idx, c in enumerate(raw_calls):
        fu = ids.feature_uid(contig_uid, int(c["start"]), int(c["end"]), int(c["strand"]), cds_kind)
        pu = ids.protein_uid(c["aa"])
        orfs.append({
            "ordinal": idx,
            "contig_uid": contig_uid,
            "feature_uid": fu,
            "protein_uid": pu,
            "start": int(c["start"]),
            "end": int(c["end"]),
            "strand": int(c["strand"]),
            "aa": c["aa"],
            "length_aa": len(c["aa"]),
            "genetic_code": int(c["genetic_code"]),
        })
    return orfs


def extract_called_proteins_fasta(
    contigs_fna_gz: Path,
    contigs_rows: list[dict],
    *,
    genecall_mode: str = "gv-meta",
) -> dict[bytes, str]:
    """Call ORFs across `contigs_fna_gz` using `contigs_rows` topology and return `{protein_uid: aa_seq}`."""
    circ_by_uid = {
        (bytes.fromhex(r["contig_uid"]) if isinstance(r["contig_uid"], str) else r["contig_uid"]): bool(r["is_circular"])
        for r in contigs_rows
    }
    prots: dict[bytes, str] = {}
    for rec in fasta.iter_records(contigs_fna_gz):
        seq = rec.seq.strip().upper()
        cu = ids.contig_uid(seq)
        is_circ = circ_by_uid.get(cu, False)
        for o in call_orfs_on_contig(cu, seq, is_circular=is_circ, genecall_mode=genecall_mode):
            prots[o["protein_uid"]] = o["aa"]
    return prots


def _scan_protein_dict(
    proteins: dict[bytes, str],
    models: list[panel.ModelSpec],
    *,
    cpus: int = 1,
) -> list[dict]:
    """Scan `{protein_uid: aa}` in deterministic `protein_uid` order at fixed `Z_PROT`, `DOM_Z`."""
    if not proteins or not models:
        return []
    rows: list[dict] = []
    batch_seqs: list[pyhmmer.easel.TextSequence] = []
    n_res = 0
    for pu in sorted(proteins):
        clean = proteins[pu].replace("*", "")
        if not clean:
            continue
        batch_seqs.append(pyhmmer.easel.TextSequence(name=pu.hex().encode("ascii"), sequence=clean))
        n_res += len(clean)
        if n_res >= LOGAN_BLOCK_RESIDUES:
            blk = pyhmmer.easel.TextSequenceBlock(batch_seqs).digitize(engine.AMINO)
            panel._scan_block_multi(blk, models, cpus, rows)
            batch_seqs, n_res = [], 0
    if batch_seqs:
        blk = pyhmmer.easel.TextSequenceBlock(batch_seqs).digitize(engine.AMINO)
        panel._scan_block_multi(blk, models, cpus, rows)
    rows.sort(key=lambda r: (r["protein_uid"], r["model_key"], r["env_start"]))
    panel.annotate_overlap_competition(rows)
    rows.sort(key=lambda r: (r["protein_uid"], r["model_key"], r["env_start"]))
    return rows


def _build_contig_igrs(contig_uid: bytes, contig_len: int, is_circular: bool, orfs: list[dict]) -> list[dict]:
    """Compute positive-length intergenic intervals between adjacent called ORFs on a contig."""
    if not orfs:
        return []
    igrs: list[dict] = []
    n = len(orfs)
    for i in range(n - 1):
        left, right = orfs[i], orfs[i + 1]
        if right["start"] > left["end"]:
            igrs.append({
                "contig_uid": contig_uid,
                "start": int(left["end"]),
                "end": int(right["start"]),
                "strand": 1,
                "left_feature_uid": left["feature_uid"],
                "right_feature_uid": right["feature_uid"],
            })
    if is_circular and n >= 1:
        last, first = orfs[-1], orfs[0]
        wrap_end = int(first["start"]) + contig_len
        if wrap_end > int(last["end"]) and int(last["end"]) < contig_len:
            igrs.append({
                "contig_uid": contig_uid,
                "start": int(last["end"]),
                "end": wrap_end,
                "strand": 1,
                "left_feature_uid": last["feature_uid"],
                "right_feature_uid": first["feature_uid"],
            })
    return igrs


def _format_local_locus_tsv(
    contig_info: dict,
    orfs: list[dict],
    locus_row: dict,
    *,
    neighbors: int,
    hit_bits_by_prot: dict[bytes, float],
    arch_by_prot: dict[bytes, str],
    dstate_by_prot: dict[bytes, str],
) -> tuple[str, list[str]]:
    """Render a `GUIDE.md`-compatible `loci/locus_<id>_<anchor_fu12>.tsv` table for a called Logan contig."""
    cu: bytes = contig_info["contig_uid"]
    acc = contig_info["logan_contig_id"]
    contig_len = int(contig_info["contig_len"])
    is_circ = bool(contig_info["is_circular"])
    afu: bytes = locus_row["anchor_feature_uid"]
    n_slots = len(orfs)
    anchor_idx = next((i for i, o in enumerate(orfs) if o["feature_uid"] == afu), 0)
    anchor_orf = orfs[anchor_idx]
    anchor_strand = int(anchor_orf["strand"])

    lines = [
        f"# >{acc} run_accession={contig_info['run_accession']} contig_uid={cu.hex()} "
        f"length={contig_len} circular={'true' if is_circ else 'false'}",
        (
            f"# anchor_feature_uid={afu.hex()}\tanchor_ordinal={anchor_idx}\t"
            f"anchor_protein_uid={anchor_orf['protein_uid'].hex()}\t"
            f"models_present={locus_row['models_present']}\tmodels_ordered={locus_row['models_ordered']}\t"
            f"censored={'true' if locus_row['censored'] else 'false'}"
        ),
        "\t".join([
            "offset", "offset_rel", "ordinal", "feature_uid", "start", "end", "strand",
            "protein_uid", "length_aa", "pfam_architecture", "domain_state", "hit_seq_bitscore",
            "delta_bp", "crosses_origin",
        ]),
    ]

    seen_slots: set[int] = set()
    for off in range(-neighbors, neighbors + 1):
        if is_circ:
            idx = (anchor_idx + off) % n_slots
            crosses = (anchor_idx + off < 0) or (anchor_idx + off >= n_slots)
        else:
            idx = anchor_idx + off
            if idx < 0 or idx >= n_slots:
                continue
            crosses = False
        if idx in seen_slots:
            continue
        seen_slots.add(idx)
        o = orfs[idx]
        pu = o["protein_uid"]
        off_rel = off if anchor_strand == 1 else -off
        if off == 0:
            delta_s = ""
        elif off > 0:
            s_pos = int(o["start"]) + (contig_len if crosses else 0)
            delta_s = str(s_pos - int(anchor_orf["end"]))
        else:
            e_pos = int(o["end"]) - (contig_len if crosses else 0)
            delta_s = str(int(anchor_orf["start"]) - e_pos)
        hb = hit_bits_by_prot.get(pu)
        hb_s = f"{hb:.1f}" if hb is not None else ""
        arch = arch_by_prot.get(pu, "?")
        dst = dstate_by_prot.get(pu, "unscanned")
        strand_s = "+1" if int(o["strand"]) == 1 else "-1"
        lines.append("\t".join([
            str(off),
            str(off_rel),
            str(o["ordinal"]),
            o["feature_uid"].hex(),
            str(o["start"]),
            str(o["end"]),
            strand_s,
            pu.hex(),
            str(o["length_aa"]),
            arch,
            dst,
            hb_s,
            delta_s,
            "true" if crosses else "false",
        ]))

    safe_acc = re.sub(r"[^A-Za-z0-9_.-]+", "_", acc)
    fname = f"locus_{safe_acc}_{afu.hex()[:12]}.tsv"
    return fname, lines


def _write_deterministic_fna_gz(records: list[tuple[str, bytes]], path: Path) -> int:
    """Write 80-column gzipped FASTA with `mtime=0` so identical inputs produce byte-identical `.fna.gz`."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp-{os.getpid()}")
    try:
        with tmp.open("wb") as raw_fh:
            with gzip.GzipFile(filename="", mode="wb", fileobj=raw_fh, mtime=0) as gz:
                for hdr, seq in records:
                    gz.write(b">" + hdr.encode("utf-8") + b"\n")
                    for i in range(0, len(seq), 80):
                        gz.write(seq[i : i + 80] + b"\n")
        os.replace(tmp, path)
        return path.stat().st_size
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def _export_stage_bundle(
    stage_dir: Path,
    kept_contigs: list[dict],
    seq_by_uid: dict[bytes, bytes],
) -> dict:
    """Write `logan_baited.fna.gz`, `genomes.json`, and `objects.json` compatible with `s2_check_inputs.py`."""
    stage_dir.mkdir(parents=True, exist_ok=True)
    fasta_name = "logan_baited.fna.gz"
    fasta_path = stage_dir / fasta_name

    # Export distinct contigs sorted by contig_uid (net-new contigs first; if all were --keep-existing, export kept)
    net_new = [c for c in kept_contigs if not c["already_in_release"]]
    export_list = net_new if net_new else list(kept_contigs)
    export_list.sort(key=lambda c: c["contig_uid"])

    fna_records: list[tuple[str, bytes]] = []
    genomes_out: list[dict] = []
    seen: set[bytes] = set()
    for c in export_list:
        cu: bytes = c["contig_uid"]
        if cu in seen:
            continue
        seen.add(cu)
        uhex = cu.hex()
        hdr = f"{uhex} logan_contig_id={c['logan_contig_id']} run_accession={c['run_accession']}"
        fna_records.append((hdr, seq_by_uid[cu]))
        genomes_out.append({
            "contig_uids": [uhex],
            "genetic_code": 11,
            "kind": "prokaryote",
            "circular": [uhex] if c["is_circular"] else [],
            "assembly_quality": "contig",
        })

    fna_bytes = _write_deterministic_fna_gz(fna_records, fasta_path)
    if str(fasta_path.resolve()).startswith("/stor/") and fna_bytes < MIN_STOR_FILE_BYTES:
        fasta_path.unlink(missing_ok=True)
        raise LoganError(
            f"refusing to write {fna_bytes} B (< 64 MiB) under /stor at {fasta_path} (AGENTS.md §7.3)"
        )

    genomes_path = stage_dir / "genomes.json"
    genomes_path.write_text(json.dumps(genomes_out, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    objects_out = [{
        "path": fasta_name,
        "source_name": "logan_contigs_baited",
        "source_release": "logan-v1.0",
        "license": "INSDC / AWS Open Data",
        "redistributable": True,
        "retrieved_at": "2026-12-01T00:00:00+00:00",
    }]
    objects_path = stage_dir / "objects.json"
    objects_path.write_text(json.dumps(objects_out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return {
        "stage_dir": str(stage_dir),
        "genomes": len(genomes_out),
        "fasta_bytes": fna_bytes,
    }


# --- SQL `--logan NAME=DIR` validation & read-only DuckDB view registration ------------------------------


def validate_logan_name(name: str) -> str:
    """Validate `--logan NAME=DIR` SQL prefix and refuse collision with `schemas.TABLES`."""
    if not LOGAN_NAME_RE.match(name):
        raise ValueError(f"invalid logan mount name {name!r}: must match ^[A-Za-z_][A-Za-z0-9_]*$")
    if name in TABLES:
        raise ValueError(f"logan mount name {name!r} collides with a release table in schemas.TABLES")
    for suffix, _ in LOGAN_VIEW_FILES:
        if f"{name}_{suffix}" in TABLES:
            raise ValueError(f"logan view {name}_{suffix!r} collides with a release table in schemas.TABLES")
    return name


def resolve_logan_mount(spec: str) -> tuple[str, Path]:
    """Parse and validate `--logan NAME=DIR`."""
    if "=" not in spec:
        raise ValueError(f"--logan {spec!r}: expected NAME=DIR")
    name, d = spec.split("=", 1)
    validate_logan_name(name)
    ldir = Path(d)
    if not ldir.is_dir():
        raise ValueError(f"--logan {name}: directory {ldir} does not exist")
    for _, fname in LOGAN_VIEW_FILES:
        if not (ldir / fname).is_file():
            raise ValueError(f"--logan {name}: {ldir} is missing {fname}")
    return name, ldir


def logan_parquet_paths(logans: list[tuple[str, Path]]) -> list[Path]:
    out: list[Path] = []
    for _, ldir in logans:
        for _, fname in LOGAN_VIEW_FILES:
            out.append(ldir / fname)
    return out


def register_logan_views(con, logans: list[tuple[str, Path]], release: str) -> None:
    """Register read-only DuckDB views `<NAME>_runs`, `<NAME>_contigs`, `<NAME>_protein_hits`, `<NAME>_orf_hits`, `<NAME>_loci`."""
    for name, ldir in logans:
        cov_path = ldir / "coverage.json"
        if cov_path.is_file():
            try:
                cov = json.loads(cov_path.read_text(encoding="utf-8"))
                l_rel = cov.get("release")
                if l_rel and l_rel != release:
                    print(
                        f"note: logan {name} ({ldir}) was deduplicated against release {l_rel}, not {release}",
                        file=sys.stderr,
                    )
            except (OSError, ValueError):
                pass
        for suffix, fname in LOGAN_VIEW_FILES:
            fpath = str((ldir / fname).resolve())
            con.execute(
                f'CREATE TEMP VIEW "{name}_{suffix}" AS '
                f"SELECT * FROM read_parquet([{export._q(fpath)}], hive_partitioning = false)"
            )


# --- Main orchestrator (`run_logan`) ---------------------------------------------------------------------


def _check_stop(root: Path) -> None:
    if (Path(root) / "STOP").exists():
        raise LoganStop(f"STOP file present in {root} (AGENTS §7.4)")


def _atomic_write_json(data: object, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp-{os.getpid()}-{threading.get_ident()}")
    try:
        tmp.write_text(json.dumps(data, sort_keys=True) + "\n", encoding="utf-8")
        os.replace(tmp, path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def _load_annotation_models(
    spec: str,
    *,
    root: Path,
    refdb_dirs: Iterable[Path],
    release_versions: dict[str, list[str]] | None = None,
    release: str | None = None,
) -> list[panel.ModelSpec]:
    p = Path(spec)
    if p.is_file():
        return panel.load_panel_specs(
            hmm_specs=[str(p)], library_specs=[], decoy_hmm_specs=[], decoy_library_specs=[],
            cutoff="gathering", fallback_bits=25.0, root=root, refdb_dirs=refdb_dirs,
        )
    # card R-29 (DEC-109): a plain name resolves to the searched release's version, never the newest on disk
    lib_path = panel._resolve_library_path(spec, None, root, refdb_dirs, release_versions, release)
    return panel.load_panel_specs(
        hmm_specs=[str(lib_path)], library_specs=[], decoy_hmm_specs=[], decoy_library_specs=[],
        cutoff="gathering", fallback_bits=25.0, root=root, refdb_dirs=refdb_dirs,
    )


def _logan_readme() -> str:
    return (
        "Files written by `bio-box search logan` (card W-48)\n\n"
        "logan_runs.parquet / .tsv      SRA runs inspected, status, kmer_score / seed clusters, ENA biome.\n"
        "logan_contigs.parquet / .tsv   Deduplicated >= min-contig-bp contigs, DEC-65 DTR trim, ORF & locus counts.\n"
        "contigs.fna.gz                 Assembled nucleotide sequences of kept contigs (0-based, DTR-trimmed).\n"
        "protein_hits.parquet           Domain hits at fixed Z_PROT=1e8, DOM_Z=1e8 with decoy competition.\n"
        "orf_hits.parquet / .tsv        Per-ORF hits (sorted by contig_uid, start, feature_uid, model_key, env_start).\n"
        "loci_summary.parquet / .tsv    Co-occurring multi-gene operons on kept Logan contigs.\n"
        "loci/locus_*.tsv               Flanking gene neighborhood tables per called locus.\n"
        "coverage.json                  Release, byte-range slice progress (`logan50_next_byte`), and provenance.\n"
        "RUN                            Run ID and release marker for `bio-box results archive`.\n"
    )


def run_logan(
    root: Path,
    release: str,
    *,
    mode: str,
    out_dir: Path,
    runs_dir: Path,
    work_base: Path,
    query_dna_raw: str | bytes | None = None,
    runs_tsv: Path | None = None,
    hmm_specs: list[str] = (),
    library_specs: list[str] = (),
    decoy_hmm_specs: list[str] = (),
    decoy_library_specs: list[str] = (),
    annotate_library: str | None = None,
    cutoff: str | None = None,
    fallback_bits: float | None = None,
    bits: float | None = None,
    dom_bits: float | None = None,
    cutoffs_tsv: Path | None = None,
    logan_base: str | Path = DEFAULT_LOGAN_BASE,
    pebblescout_url: str = DEFAULT_PEBBLESCOUT_URL,
    ena: bool = False,
    ena_url: str = DEFAULT_ENA_URL,
    start_byte: int = 0,
    max_compressed_bytes: int = 0,
    max_members_per_cluster: int = 50,
    max_frames: int = 200,
    max_runs: int = 200,
    max_run_mb: float = 100.0,
    min_contig_bp: int = 2000,
    kmer_size: int = 25,
    min_kmer_hits: int = 1,
    min_kmer_frac: float = 0.05,
    trim_dtr: bool = True,
    keep_existing: bool = False,
    genecall_mode: str = "gv-meta",
    max_gap_genes: int = 5,
    max_gap_bp: int = 10000,
    min_models: int | None = None,
    distinct_orfs: bool = False,
    require: Iterable[str] = (),
    forbid: Iterable[str] = (),
    all_overlaps: bool = False,
    include_decoys: bool = False,
    neighbors: int = 5,
    export_stage_dir: Path | None = None,
    cpus: int = 1,
    jobs: int = 1,
    gene_call_version: str = GENE_CALL_VERSION,
    packs_dir: Path | None = None,
    refdb_dirs: Iterable[Path] = (),
    user_command: list[str] | None = None,
) -> tuple[dict, Path]:
    """Execute post-hit Logan SRA contig expansion and neighborhood calling."""
    t0 = time.monotonic()
    root = Path(root)
    out_dir = Path(out_dir)
    runs_dir = Path(runs_dir)
    work_base = Path(work_base)

    for label, p in (("--out", out_dir), ("--runs", runs_dir), ("--work", work_base)):
        pack.outside_root(root, p, label)
    if export_stage_dir is not None:
        pack.outside_root(root, Path(export_stage_dir), "--export-stage")
    if out_dir.exists() and (not out_dir.is_dir() or any(out_dir.iterdir())):
        raise LoganError(f"--out {out_dir} exists and is not an empty directory")

    _check_stop(root)
    catalog.require_not_archived(root, release)
    manifest = export.release_manifest(root, release)
    if manifest is None:
        raise LoganError(f"release {release} has no manifest at {catalog.manifest_path(root, release)}")

    if mode not in ("kmer", "hmm"):
        raise LoganError(f"--mode must be 'kmer' or 'hmm', got {mode!r}")
    if genecall_mode not in genecall.GENECALL_MODES:
        raise LoganError(f"--genecall-mode must be one of {genecall.GENECALL_MODES}, got {genecall_mode!r}")

    has_hmm_inputs = bool(hmm_specs or library_specs or decoy_hmm_specs or decoy_library_specs)
    # card R-29 (DEC-109): the versions of the release's domain libraries, which a plain library name resolves to
    release_versions = panel.release_library_versions(catalog.ReleaseFiles.of(root, release, manifest))
    models: list[panel.ModelSpec] = []
    if has_hmm_inputs:
        try:
            models = panel.load_panel_specs(
                hmm_specs=hmm_specs,
                library_specs=library_specs,
                decoy_hmm_specs=decoy_hmm_specs,
                decoy_library_specs=decoy_library_specs,
                cutoff=cutoff,
                fallback_bits=fallback_bits,
                bits=bits,
                dom_bits=dom_bits,
                cutoffs_tsv=cutoffs_tsv,
                pack_dir=None,
                root=root,
                refdb_dirs=refdb_dirs,
                release_versions=release_versions,
                release=release,
            )
        except panel.PanelError as exc:
            raise LoganError(str(exc)) from exc

    target_models = [m for m in models if not m.is_decoy]
    if mode == "hmm" and not target_models:
        raise LoganError("--mode hmm requires at least one target --hmm or --library")

    scrubbed_query: bytes | None = None
    query_kmers: set[bytes] = set()
    if query_dna_raw is not None:
        scrubbed_query = scrub_dna_payload(query_dna_raw)
        query_kmers = canonical_kmers(scrubbed_query, k=kmer_size)

    if mode == "kmer":
        if scrubbed_query is None and runs_tsv is None:
            raise LoganError("--mode kmer requires --fasta, --contig, or --runs-tsv")
        if not query_kmers and not target_models:
            raise LoganError(
                f"--mode kmer query holds no contiguous {kmer_size}-mers and no --hmm was given to filter contigs"
            )

    annot_models: list[panel.ModelSpec] = []
    if annotate_library:
        try:
            annot_models = _load_annotation_models(annotate_library, root=root, refdb_dirs=refdb_dirs,
                                                   release_versions=release_versions, release=release)
        except panel.PanelError as exc:
            raise LoganError(str(exc)) from exc

    eff_min_models = min_models if min_models is not None else (2 if len(target_models) >= 2 else 1)

    # Deterministic recipe identity for crash-safe resumption under <runs>/run=<det_id>/shards/
    query_sha = hashlib.sha256(scrubbed_query or b"").hexdigest()
    runs_tsv_sha = hashlib.sha256(Path(runs_tsv).read_bytes()).hexdigest() if runs_tsv else ""
    cfg_obj = {
        "recipe": LOGAN_RECIPE,
        "release": release,
        "mode": mode,
        "query_sha256": query_sha,
        "runs_tsv_sha256": runs_tsv_sha,
        "models": [m.signature() for m in models],
        "logan_base": str(logan_base),
        "start_byte": int(start_byte),
        "max_compressed_bytes": int(max_compressed_bytes),
        "max_members_per_cluster": int(max_members_per_cluster),
        "max_frames": int(max_frames),
        "max_runs": int(max_runs),
        "max_run_mb": float(max_run_mb),
        "min_contig_bp": int(min_contig_bp),
        "kmer_size": int(kmer_size),
        "min_kmer_hits": int(min_kmer_hits),
        "min_kmer_frac": round(float(min_kmer_frac), 6),
        "trim_dtr": bool(trim_dtr),
        "keep_existing": bool(keep_existing),
        "genecall_mode": genecall_mode,
    }
    cfg_text = json.dumps(cfg_obj, sort_keys=True)
    rh = hashlib.sha256(cfg_text.encode("utf-8")).hexdigest()

    # Resolve pack_id if a pack exists for this release, else deterministic digest of manifest
    pid = blake3(f"logan-pack\0{release}".encode("utf-8")).digest(length=16)
    if packs_dir is not None:
        try:
            pdir = pack.find(Path(packs_dir), release, root=root)
            pman, _ = pack.read_manifest(pdir)
            pid = bytes.fromhex(pman["pack_id"])
        except Exception:
            pass

    submitted = datetime.now(timezone.utc)
    det_run_id = blake3(f"{LOGAN_RECIPE}\0{rh}\0{release}".encode("utf-8")).digest(length=16)
    det_rdir = runs_dir / f"run={det_run_id.hex()}"
    if not (det_rdir / "run.parquet").exists():
        run_id = det_run_id
        rdir = det_rdir
    else:
        # Closed run already exists for this exact config in runs_dir -> mint a fresh run_id
        run_id = blake3(
            f"{LOGAN_RECIPE}\0{rh}\0{release}\0{submitted.isoformat()}\0{os.getpid()}".encode("utf-8")
        ).digest(length=16)
        rdir = runs_dir / f"run={run_id.hex()}"

    shards_dir = rdir / "shards"
    shards_dir.mkdir(parents=True, exist_ok=True)
    http_client = LoganHttpClient(max_concurrency=min(max(1, jobs), MAX_HTTP_CONCURRENCY))

    # --- Phase 1: Discover candidate SRA runs (`run_plan`: acc -> {kmer_score, seed_clusters, wanted_contigs}) ---
    run_plan: dict[str, dict] = {}
    deferred_runs_rows: list[dict] = []
    logan50_next_byte = int(start_byte)
    logan50_comp_read = 0
    logan50_prots_scanned = 0
    c2p_frames_fetched = 0

    if mode == "kmer":
        _check_stop(root)
        disc_ckpt = shards_dir / "discovery_kmer.json"
        if disc_ckpt.is_file():
            saved = json.loads(disc_ckpt.read_text(encoding="utf-8"))
            ranked_runs = [(r[0], r[1]) for r in saved["ranked_runs"]]
            disc_label = saved["discovery_mode"]
        else:
            if runs_tsv is not None:
                ranked_runs = parse_runs_tsv_text(Path(runs_tsv).read_text(encoding="utf-8"))
                disc_label = "runs_tsv"
            else:
                assert scrubbed_query is not None
                ranked_runs = query_pebblescout_runs(
                    scrubbed_query, http_client, pebblescout_url=pebblescout_url, max_runs=max_runs,
                )
                disc_label = "kmer"
            if max_runs > 0 and len(ranked_runs) > max_runs:
                ranked_runs = ranked_runs[:max_runs]
            _atomic_write_json({"discovery_mode": disc_label, "ranked_runs": ranked_runs}, disc_ckpt)

        for acc, kscore in ranked_runs:
            run_plan[acc] = {
                "discovery_mode": disc_label,
                "kmer_score": float(kscore) if kscore is not None else None,
                "seed_clusters": set(),
                "wanted_contigs": None,  # None => inspect all >= min_contig_bp contigs in run
            }
    else:
        # `--mode hmm`: stream resumable byte-range slices of logan50_c1.0_nonhuman_complete.fa.zst
        l50_ref = _join_logan_ref(logan_base, LOGAN50_FASTA_KEY)
        with _SeekableByteSource(l50_ref, http_client=http_client) as probe:
            l50_total = probe.total_bytes

        target_end = l50_total if max_compressed_bytes <= 0 else min(l50_total, start_byte + max_compressed_bytes)
        cur_pos = int(start_byte)
        hit_clusters: dict[str, float] = {}

        while cur_pos < target_end:
            _check_stop(root)
            rem = target_end - cur_pos
            step_bytes = min(rem, DEFAULT_SLICE_BYTES)
            slice_ckpt = shards_dir / f"logan50_slice_{cur_pos}_{step_bytes}.json"
            if slice_ckpt.is_file():
                sdata = json.loads(slice_ckpt.read_text(encoding="utf-8"))
                nxt = int(sdata["next_byte"])
                logan50_comp_read += int(sdata["compressed_bytes_read"])
                logan50_prots_scanned += int(sdata["proteins_scanned"])
                for cid, sc in sdata["hit_clusters"].items():
                    if float(sc) > hit_clusters.get(cid, 0.0):
                        hit_clusters[cid] = float(sc)
                if nxt <= cur_pos:
                    break
                cur_pos = nxt
                logan50_next_byte = cur_pos
                continue

            rec_iter, s_info = iter_zstd_fasta_slice(
                l50_ref, start_byte=cur_pos, max_compressed_bytes=step_bytes, http_client=http_client,
            )
            slice_hits: dict[str, float] = {}
            scanned_here = 0
            batch_meta: list[tuple[str, str]] = []
            batch_seqs: list[pyhmmer.easel.TextSequence] = []
            batch_res = 0

            def _flush_l50_batch() -> None:
                if not batch_seqs:
                    return
                blk = pyhmmer.easel.TextSequenceBlock(batch_seqs).digitize(engine.AMINO)
                b_rows: list[dict] = []
                # Map temporary synthetic 16-byte index UIDs back to cluster_ids
                panel._scan_block_multi(blk, models, cpus, b_rows)
                if b_rows:
                    panel.annotate_overlap_competition(b_rows)
                    for r in b_rows:
                        if not r["is_decoy"] and not r["vetoed_by_decoy"]:
                            idx_int = int.from_bytes(r["protein_uid"][:8], "big")
                            cid = batch_meta[idx_int][1]
                            sc = float(r["seq_bitscore"])
                            if sc > slice_hits.get(cid, 0.0):
                                slice_hits[cid] = sc

            for hdr, seq_b in rec_iter:
                parsed = parse_logan_protein_header(hdr)
                clean_aa = seq_b.decode("ascii", "replace").replace("*", "").strip()
                if not clean_aa:
                    continue
                idx_uid = (len(batch_meta).to_bytes(8, "big") + b"\x00" * 8).hex().encode("ascii")
                batch_meta.append((parsed["protein_id"], parsed["cluster_id"]))
                batch_seqs.append(pyhmmer.easel.TextSequence(name=idx_uid, sequence=clean_aa))
                batch_res += len(clean_aa)
                scanned_here += 1
                if batch_res >= LOGAN_BLOCK_RESIDUES:
                    _flush_l50_batch()
                    batch_meta, batch_seqs, batch_res = [], [], 0
            if batch_seqs:
                _flush_l50_batch()

            nxt = int(s_info["next_byte"])
            comp_here = int(s_info["compressed_bytes_read"])
            _atomic_write_json(
                {
                    "start_byte": cur_pos,
                    "next_byte": nxt,
                    "compressed_bytes_read": comp_here,
                    "proteins_scanned": scanned_here,
                    "hit_clusters": slice_hits,
                },
                slice_ckpt,
            )
            logan50_comp_read += comp_here
            logan50_prots_scanned += scanned_here
            for cid, sc in slice_hits.items():
                if sc > hit_clusters.get(cid, 0.0):
                    hit_clusters[cid] = sc
            if nxt <= cur_pos:
                break
            cur_pos = nxt
            logan50_next_byte = cur_pos

        # Resolve hit clusters via seekable zstd frames of cluster-to-protein.tsv.zst
        if hit_clusters:
            _check_stop(root)
            res_ckpt = shards_dir / "resolved_c2p.json"
            if res_ckpt.is_file():
                rdata = json.loads(res_ckpt.read_text(encoding="utf-8"))
                c2p_frames_fetched = int(rdata["frames_fetched"])
                deferred_runs_rows.extend(rdata["deferred_runs"])
                for acc, info in rdata["runs"].items():
                    run_plan[acc] = {
                        "discovery_mode": "hmm",
                        "kmer_score": None,
                        "seed_clusters": set(info["clusters"]),
                        "wanted_contigs": set(info["contigs"]),
                    }
            else:
                idx_ref = _join_logan_ref(logan_base, LOGAN50_C2P_INDEX_KEY)
                c2p_ref = _join_logan_ref(logan_base, LOGAN50_C2P_KEY)
                if _is_http_url(idx_ref):
                    idx_text = http_client.get_bytes(str(idx_ref)).decode("utf-8", "replace")
                else:
                    idx_text = Path(idx_ref).read_text(encoding="utf-8", errors="replace")
                c2p_index = load_cluster_index_text(idx_text)
                with _SeekableByteSource(c2p_ref, http_client=http_client) as c2p_src:
                    frames = locate_cluster_frames(c2p_index, hit_clusters.keys(), c2p_src.total_bytes)
                    if max_frames > 0 and len(frames) > max_frames:
                        frames.sort(key=lambda f: (-len(f[2]), -max(hit_clusters[c] for c in f[2]), f[0]))
                        frames = sorted(frames[:max_frames], key=lambda f: f[0])

                    resolved_members: dict[str, list[str]] = {}
                    for lo_b, hi_b, wanted_cids in frames:
                        _check_stop(root)
                        comp_frame = c2p_src.read_range(lo_b, hi_b + 1)
                        dec_frame = decompress_zstd_bytes(comp_frame).decode("utf-8", "replace")
                        f_res = resolve_cluster_members_from_lines(
                            dec_frame.splitlines(), wanted_cids, max_members_per_cluster=max_members_per_cluster,
                        )
                        resolved_members.update(f_res)
                        c2p_frames_fetched += 1

                for cid in sorted(hit_clusters):
                    if cid not in resolved_members:
                        resolved_members[cid] = [cid]

                by_run_tmp: dict[str, dict[str, set[str]]] = defaultdict(lambda: {"clusters": set(), "contigs": set()})
                for cid, mlist in resolved_members.items():
                    for mid in mlist:
                        try:
                            r_acc, ctg_id, _ = parse_protein_id(mid)
                        except ValueError:
                            continue
                        by_run_tmp[r_acc]["clusters"].add(cid)
                        by_run_tmp[r_acc]["contigs"].add(ctg_id)

                ordered_accs = sorted(
                    by_run_tmp.keys(),
                    key=lambda r: (-len(by_run_tmp[r]["clusters"]), -len(by_run_tmp[r]["contigs"]), r),
                )
                if max_runs > 0 and len(ordered_accs) > max_runs:
                    for extra_acc in ordered_accs[max_runs:]:
                        deferred_runs_rows.append({
                            "run_accession": extra_acc,
                            "compressed_bytes": 0,
                            "n_wanted_contigs": len(by_run_tmp[extra_acc]["contigs"]),
                            "reason": "over_max_runs",
                        })
                    ordered_accs = ordered_accs[:max_runs]

                serial_runs = {}
                for r_acc in ordered_accs:
                    run_plan[r_acc] = {
                        "discovery_mode": "hmm",
                        "kmer_score": None,
                        "seed_clusters": set(by_run_tmp[r_acc]["clusters"]),
                        "wanted_contigs": set(by_run_tmp[r_acc]["contigs"]),
                    }
                    serial_runs[r_acc] = {
                        "clusters": sorted(by_run_tmp[r_acc]["clusters"]),
                        "contigs": sorted(by_run_tmp[r_acc]["contigs"]),
                    }
                _atomic_write_json(
                    {
                        "frames_fetched": c2p_frames_fetched,
                        "deferred_runs": deferred_runs_rows,
                        "runs": serial_runs,
                    },
                    res_ckpt,
                )

    # --- Phase 2: Optional ENA biome lookup + crash-safe per-run contig assembly pull --------------------
    ordered_run_accs = sorted(run_plan.keys())
    ena_map: dict[str, tuple[str | None, str | None]] = {}
    if ena and ordered_run_accs:
        ena_ckpt = shards_dir / "ena_biomes.json"
        if ena_ckpt.is_file():
            raw_ena = json.loads(ena_ckpt.read_text(encoding="utf-8"))
            ena_map = {k: (v[0], v[1]) for k, v in raw_ena.items()}
        else:
            ena_map = fetch_ena_biomes(ordered_run_accs, http_client, ena_url=ena_url)
            _atomic_write_json({k: [v[0], v[1]] for k, v in ena_map.items()}, ena_ckpt)

    max_run_bytes = int(float(max_run_mb) * 1_000_000) if max_run_mb > 0 else 0

    def _pull_single_run(acc: str) -> dict:
        _check_stop(root)
        r_ckpt = shards_dir / f"run_{acc}.json"
        if r_ckpt.is_file():
            return json.loads(r_ckpt.read_text(encoding="utf-8"))

        plan_entry = run_plan[acc]
        wanted_set: set[str] | None = plan_entry["wanted_contigs"]
        ctg_ref = _join_logan_ref(logan_base, f"c/{acc}/{acc}.contigs.fa.zst")

        comp_bytes = 0
        if _is_http_url(ctg_ref):
            try:
                cl = http_client.head_content_length(str(ctg_ref))
                comp_bytes = int(cl or 0)
            except LoganHttpStatusError as exc:
                if exc.status == 404:
                    res = {
                        "run_accession": acc,
                        "status": "missing",
                        "compressed_bytes": 0,
                        "n_short": 0,
                        "candidates": [],
                    }
                    _atomic_write_json(res, r_ckpt)
                    return res
                raise
        else:
            p_local = Path(ctg_ref)
            if not p_local.is_file():
                res = {
                    "run_accession": acc,
                    "status": "missing",
                    "compressed_bytes": 0,
                    "n_short": 0,
                    "candidates": [],
                }
                _atomic_write_json(res, r_ckpt)
                return res
            comp_bytes = p_local.stat().st_size

        if max_run_bytes > 0 and comp_bytes > max_run_bytes:
            res = {
                "run_accession": acc,
                "status": "deferred_large",
                "compressed_bytes": comp_bytes,
                "n_short": 0,
                "candidates": [],
            }
            _atomic_write_json(res, r_ckpt)
            return res

        rec_iter, _ = iter_zstd_fasta_slice(ctg_ref, start_byte=0, max_compressed_bytes=0, http_client=http_client)
        n_short = 0
        cands: list[dict] = []
        for hdr, raw_seq in rec_iter:
            cid = hdr.split()[0] if hdr.strip() else ""
            if wanted_set is not None and cid not in wanted_set:
                continue
            raw_len = len(raw_seq.strip())
            if raw_len < min_contig_bp:
                n_short += 1
                continue
            seq_trimmed, is_circ, trimmed_k = trim_logan_contig(hdr, raw_seq, trim_dtr=trim_dtr)
            if len(seq_trimmed) < min_contig_bp:
                n_short += 1
                continue
            khits, kfrac = score_contig_kmers(seq_trimmed, query_kmers, k=kmer_size) if query_kmers else (0, 0.0)
            if mode == "kmer" and query_kmers:
                if khits < min_kmer_hits or kfrac < min_kmer_frac:
                    continue
            cands.append({
                "logan_contig_id": cid,
                "raw_len": raw_len,
                "is_circular": is_circ,
                "dtr_trimmed_bp": trimmed_k,
                "kmer_hits": khits,
                "kmer_frac": round(float(kfrac), 6),
                "seq_ascii": seq_trimmed.decode("ascii"),
            })

        res = {
            "run_accession": acc,
            "status": "fetched",
            "compressed_bytes": comp_bytes,
            "n_short": n_short,
            "candidates": cands,
        }
        _atomic_write_json(res, r_ckpt)
        return res

    pulled_by_acc: dict[str, dict] = {}
    eff_workers = max(1, min(int(jobs), MAX_HTTP_CONCURRENCY))
    if eff_workers <= 1 or len(ordered_run_accs) <= 1:
        for acc in ordered_run_accs:
            pulled_by_acc[acc] = _pull_single_run(acc)
    else:
        with concurrent.futures.ThreadPoolExecutor(max_workers=eff_workers) as ex:
            fut_map = {ex.submit(_pull_single_run, acc): acc for acc in ordered_run_accs}
            for fut in concurrent.futures.as_completed(fut_map):
                acc = fut_map[fut]
                pulled_by_acc[acc] = fut.result()

    # --- Phase 3: Deterministic `contig_uid` deduplication against release (`O(1)` KeyLookup) -------------
    _check_stop(root)
    runs_rows: list[dict] = []
    # Deduplicate identical contig_uids across runs in deterministic `(run_accession, logan_contig_id)` order
    unique_contigs: dict[bytes, dict] = {}
    seq_by_uid: dict[bytes, bytes] = {}

    with ReleaseContigDedup.from_release(root, release, manifest) as dedup:
        for acc in ordered_run_accs:
            pinfo = pulled_by_acc[acc]
            plan_entry = run_plan[acc]
            wanted_n = len(plan_entry["wanted_contigs"]) if plan_entry["wanted_contigs"] is not None else 0
            biome, lib_src = ena_map.get(acc, (None, None))
            status_s = pinfo["status"]
            if status_s == "deferred_large":
                deferred_runs_rows.append({
                    "run_accession": acc,
                    "compressed_bytes": int(pinfo["compressed_bytes"]),
                    "n_wanted_contigs": wanted_n,
                    "reason": "over_max_run_mb",
                })

            n_kept_run = 0
            n_in_rel_run = 0
            cands_sorted = sorted(pinfo["candidates"], key=lambda c: c["logan_contig_id"])
            for c in cands_sorted:
                seq_b = c["seq_ascii"].encode("ascii")
                cu = ids.contig_uid(seq_b)
                in_rel = dedup.contains(cu)
                if in_rel:
                    n_in_rel_run += 1
                    if not keep_existing:
                        continue
                n_kept_run += 1
                if cu not in unique_contigs:
                    unique_contigs[cu] = {
                        "contig_uid": cu,
                        "logan_contig_id": c["logan_contig_id"],
                        "run_accession": acc,
                        "contig_len": len(seq_b),
                        "raw_len": int(c["raw_len"]),
                        "is_circular": bool(c["is_circular"]),
                        "dtr_trimmed_bp": int(c["dtr_trimmed_bp"]),
                        "already_in_release": bool(in_rel),
                        "kmer_hits": int(c["kmer_hits"]),
                        "kmer_frac": float(c["kmer_frac"]),
                        "biome": biome,
                    }
                    seq_by_uid[cu] = seq_b

            runs_rows.append({
                "run_accession": acc,
                "discovery_mode": plan_entry["discovery_mode"],
                "kmer_score": plan_entry["kmer_score"],
                "n_seed_clusters": len(plan_entry["seed_clusters"]),
                "n_wanted_contigs": wanted_n,
                "compressed_bytes": int(pinfo["compressed_bytes"]),
                "status": status_s,
                "n_contigs_kept": n_kept_run,
                "n_contigs_in_release": n_in_rel_run,
                "n_contigs_short": int(pinfo["n_short"]),
                "biome": biome,
                "library_source": lib_src,
            })

    # Include any over-cap deferred runs in `logan_runs` as status='over_run_cap' if not already present
    seen_run_accs = {r["run_accession"] for r in runs_rows}
    for dr in deferred_runs_rows:
        r_acc = dr["run_accession"]
        if r_acc not in seen_run_accs:
            seen_run_accs.add(r_acc)
            runs_rows.append({
                "run_accession": r_acc,
                "discovery_mode": mode,
                "kmer_score": None,
                "n_seed_clusters": 0,
                "n_wanted_contigs": int(dr["n_wanted_contigs"]),
                "compressed_bytes": int(dr["compressed_bytes"]),
                "status": "over_run_cap",
                "n_contigs_kept": 0,
                "n_contigs_in_release": 0,
                "n_contigs_short": 0,
                "biome": None,
                "library_source": None,
            })
    runs_rows.sort(key=lambda r: r["run_accession"])

    # --- Phase 4: Local gene calling, protein HMM + annotation scanning, and circular-aware locus calling ---
    _check_stop(root)
    orfs_by_contig: dict[bytes, list[dict]] = {}
    all_proteins: dict[bytes, str] = {}
    prot_lengths: dict[bytes, int] = {}

    for cu in sorted(unique_contigs):
        cmeta = unique_contigs[cu]
        orfs = call_orfs_on_contig(cu, seq_by_uid[cu], is_circular=cmeta["is_circular"], genecall_mode=genecall_mode)
        orfs_by_contig[cu] = orfs
        for o in orfs:
            all_proteins[o["protein_uid"]] = o["aa"]
            prot_lengths[o["protein_uid"]] = o["length_aa"]

    protein_hits = _scan_protein_dict(all_proteins, models, cpus=cpus) if models else []

    # Optional neighbor domain annotation (`--annotate-library`)
    arch_by_prot: dict[bytes, str] = {}
    dstate_by_prot: dict[bytes, str] = {}
    prot_domains: dict[bytes, set[str]] = defaultdict(set)
    if annot_models and all_proteins:
        annot_hits = _scan_protein_dict(all_proteins, annot_models, cpus=cpus)
        best_annot_by_prot: dict[bytes, list[dict]] = defaultdict(list)
        for ah in annot_hits:
            if ah["best_on_overlap"] and not ah["is_decoy"]:
                best_annot_by_prot[ah["protein_uid"]].append(ah)
                prot_domains[ah["protein_uid"]].add(ah["model_name"])
                if ah["model_acc"]:
                    prot_domains[ah["protein_uid"]].add(ah["model_acc"])
        for pu in all_proteins:
            doms = sorted(best_annot_by_prot.get(pu, []), key=lambda x: (int(x["env_start"]), x["model_name"]))
            if doms:
                labels: list[str] = []
                for d in doms:
                    lbl = f"{d['model_acc']}:{d['model_name']}" if d["model_acc"] else d["model_name"]
                    if not labels or labels[-1] != lbl:
                        labels.append(lbl)
                arch_by_prot[pu] = "+".join(labels)
                dstate_by_prot[pu] = "annotated"
            else:
                arch_by_prot[pu] = "-"
                dstate_by_prot[pu] = "annotated_empty"

    hits_by_prot: dict[bytes, list[dict]] = defaultdict(list)
    hit_bits_by_prot: dict[bytes, float] = {}
    for ph in protein_hits:
        hits_by_prot[ph["protein_uid"]].append(ph)
        if not ph["is_decoy"] and not ph["vetoed_by_decoy"]:
            hit_bits_by_prot[ph["protein_uid"]] = max(
                hit_bits_by_prot.get(ph["protein_uid"], 0.0), float(ph["seq_bitscore"])
            )

    # In `--mode hmm` (or `--mode kmer` without nucleotide k-mers), keep only contigs with >= 1 non-vetoed target hit
    # unless `--include-decoys` was explicitly requested (which retains decoy-bearing contigs for inspection).
    require_hmm_hit_on_contig = (mode == "hmm") or (mode == "kmer" and not query_kmers)
    kept_contig_uids: list[bytes] = []
    for cu in sorted(unique_contigs):
        if not require_hmm_hit_on_contig:
            kept_contig_uids.append(cu)
            continue
        has_valid_hit = False
        for o in orfs_by_contig[cu]:
            for ph in hits_by_prot.get(o["protein_uid"], ()):
                if include_decoys or (not ph["is_decoy"] and not ph["vetoed_by_decoy"]):
                    has_valid_hit = True
                    break
            if has_valid_hit:
                break
        if has_valid_hit:
            kept_contig_uids.append(cu)

    # Filter `protein_hits` to proteins occurring on `kept_contig_uids`
    kept_puids = {o["protein_uid"] for cu in kept_contig_uids for o in orfs_by_contig[cu]}
    protein_hits = [r for r in protein_hits if r["protein_uid"] in kept_puids]
    protein_hits.sort(key=lambda r: (r["protein_uid"], r["model_key"], r["env_start"]))

    tape_ver = f"{gene_call_version}:{genecall_mode}"
    orf_hits: list[dict] = []
    loci_rows: list[dict] = []
    locus_files: list[tuple[str, list[str]]] = []
    contigs_rows: list[dict] = []
    req_set = {x for x in require if x}
    forb_set = {x for x in forbid if x}

    for cu in kept_contig_uids:
        cmeta = unique_contigs[cu]
        orfs = orfs_by_contig[cu]
        contig_orf_hits: list[dict] = []
        hit_orf_fus: set[bytes] = set()
        models_on_contig: set[str] = set()

        for o in orfs:
            pu = o["protein_uid"]
            dstate = dstate_by_prot.get(pu, "unscanned")
            arch = arch_by_prot.get(pu)
            for ph in hits_by_prot.get(pu, ()):
                if not include_decoys and ph["is_decoy"]:
                    continue
                if not ph["is_decoy"] and not ph["vetoed_by_decoy"]:
                    hit_orf_fus.add(o["feature_uid"])
                    models_on_contig.add(ph["model_key"])
                row = {
                    "contig_uid": cu,
                    "start": o["start"],
                    "end": o["end"],
                    "strand": o["strand"],
                    "feature_uid": o["feature_uid"],
                    "ordinal": o["ordinal"],
                    "tape_version": tape_ver,
                    "contig_accession": cmeta["logan_contig_id"],
                    "contig_len": cmeta["contig_len"],
                    "is_circular": cmeta["is_circular"],
                    "genetic_code": o["genetic_code"],
                    "stage": "logan",
                    "genome_kind": "prokaryote",
                    "taxonomy": cmeta["biome"],
                    "protein_uid": pu,
                    "nr90_uid": None,
                    "nr50_uid": None,
                    "domain_state": dstate,
                    "pfam_architecture": arch,
                    "model_key": ph["model_key"],
                    "namespace": ph["namespace"],
                    "model_name": ph["model_name"],
                    "model_acc": ph["model_acc"],
                    "model_len": ph["model_len"],
                    "is_decoy": ph["is_decoy"],
                    "seq_bitscore": ph["seq_bitscore"],
                    "seq_evalue_zref": ph["seq_evalue_zref"],
                    "bitscore": ph["bitscore"],
                    "i_evalue_zref": ph["i_evalue_zref"],
                    "env_start": ph["env_start"],
                    "env_end": ph["env_end"],
                    "ali_start": ph["ali_start"],
                    "ali_end": ph["ali_end"],
                    "hmm_from": ph["hmm_from"],
                    "hmm_to": ph["hmm_to"],
                    "hmm_cov": ph["hmm_cov"],
                    "n_model_domains": ph["n_model_domains"],
                    "dom_seq_frac": ph["dom_seq_frac"],
                    "best_on_overlap": ph["best_on_overlap"],
                    "best_in_namespace": ph["best_in_namespace"],
                    "vetoed_by_decoy": ph["vetoed_by_decoy"],
                }
                contig_orf_hits.append(row)

        contig_orf_hits.sort(
            key=lambda r: (r["contig_uid"], r["start"], r["feature_uid"], r["model_key"], r["env_start"])
        )
        orf_hits.extend(contig_orf_hits)

        c_loci: list[dict] = []
        if contig_orf_hits and orfs:
            tape_dict = {
                "contig_uid": cu,
                "contig_len": cmeta["contig_len"],
                "is_circular": cmeta["is_circular"],
                "n_slots": len(orfs),
                "start_bps": [o["start"] for o in orfs],
                "end_bps": [o["end"] for o in orfs],
                "strands": [o["strand"] for o in orfs],
                "feature_uids": [o["feature_uid"] for o in orfs],
                "protein_uids": [o["protein_uid"] for o in orfs],
            }
            c_igrs = _build_contig_igrs(cu, cmeta["contig_len"], cmeta["is_circular"], orfs)
            c_loci = panel.call_loci_for_contig(
                tape_dict,
                contig_orf_hits,
                max_gap_genes=max_gap_genes,
                max_gap_bp=max_gap_bp,
                min_models=eff_min_models,
                distinct_orfs=distinct_orfs,
                require=req_set,
                forbid=forb_set,
                all_overlaps=all_overlaps,
                neighbors=neighbors,
                igrs=c_igrs,
                protein_lengths=prot_lengths,
                protein_domains=prot_domains,
                crispr_arrays=[],
            )
            loci_rows.extend(c_loci)
            for lr in c_loci:
                locus_files.append(_format_local_locus_tsv(
                    cmeta, orfs, lr,
                    neighbors=neighbors,
                    hit_bits_by_prot=hit_bits_by_prot,
                    arch_by_prot=arch_by_prot,
                    dstate_by_prot=dstate_by_prot,
                ))

        contigs_rows.append({
            "contig_uid": cu,
            "logan_contig_id": cmeta["logan_contig_id"],
            "run_accession": cmeta["run_accession"],
            "contig_len": cmeta["contig_len"],
            "raw_len": cmeta["raw_len"],
            "is_circular": cmeta["is_circular"],
            "dtr_trimmed_bp": cmeta["dtr_trimmed_bp"],
            "already_in_release": cmeta["already_in_release"],
            "kmer_hits": cmeta["kmer_hits"],
            "kmer_frac": cmeta["kmer_frac"],
            "n_orfs": len(orfs),
            "n_hit_orfs": len(hit_orf_fus),
            "n_loci": len(c_loci),
            "models_hit": ",".join(sorted(models_on_contig)),
            "biome": cmeta["biome"],
        })

    contigs_rows.sort(key=lambda r: r["contig_uid"])
    orf_hits.sort(key=lambda r: (r["contig_uid"], r["start"], r["feature_uid"], r["model_key"], r["env_start"]))
    loci_rows.sort(key=lambda r: (r["contig_uid"], r["anchor_feature_uid"]))
    locus_files.sort(key=lambda x: x[0])
    deferred_runs_rows.sort(key=lambda r: (r["run_accession"], r["reason"]))

    # --- Phase 5: Write output bundle atomically + optional `--export-stage` + `run.parquet` -------------
    tmp_out = out_dir.parent / f".{out_dir.name}.tmp-{os.getpid()}"
    shutil.rmtree(tmp_out, ignore_errors=True)
    tmp_out.mkdir(parents=True, exist_ok=True)
    try:
        panel._write_parquet_sorted(runs_rows, LOGAN_RUNS_SCHEMA, tmp_out / "logan_runs.parquet")
        panel._write_tsv(runs_rows, LOGAN_RUNS_SCHEMA.names, tmp_out / "logan_runs.tsv")
        panel._write_parquet_sorted(contigs_rows, LOGAN_CONTIGS_SCHEMA, tmp_out / "logan_contigs.parquet")
        panel._write_tsv(contigs_rows, LOGAN_CONTIGS_SCHEMA.names, tmp_out / "logan_contigs.tsv")
        panel._write_parquet_sorted(protein_hits, PROTEIN_HITS_SCHEMA, tmp_out / "protein_hits.parquet")
        panel._write_parquet_sorted(orf_hits, ORF_HITS_SCHEMA, tmp_out / "orf_hits.parquet")
        panel._write_tsv(orf_hits, ORF_HITS_SCHEMA.names, tmp_out / "orf_hits.tsv")
        panel._write_parquet_sorted(loci_rows, LOCI_SUMMARY_SCHEMA, tmp_out / "loci_summary.parquet")
        panel._write_tsv(loci_rows, LOCI_SUMMARY_SCHEMA.names, tmp_out / "loci_summary.tsv")
        panel._write_tsv(
            deferred_runs_rows,
            ["run_accession", "compressed_bytes", "n_wanted_contigs", "reason"],
            tmp_out / "deferred_runs.tsv",
        )

        fna_records = [
            (
                f"{c['logan_contig_id']} contig_uid={c['contig_uid'].hex()} "
                f"run_accession={c['run_accession']} length={c['contig_len']} "
                f"circular={'true' if c['is_circular'] else 'false'} dtr_trimmed_bp={c['dtr_trimmed_bp']}",
                seq_by_uid[c["contig_uid"]],
            )
            for c in contigs_rows
        ]
        _write_deterministic_fna_gz(fna_records, tmp_out / "contigs.fna.gz")

        loci_dir = tmp_out / "loci"
        loci_dir.mkdir(exist_ok=True)
        for fname, llines in locus_files:
            export.write_lines(llines, loci_dir / fname)

        cov = {
            "schema_version": 1,
            "recipe": LOGAN_RECIPE,
            "release": release,
            "mode": mode,
            "genecall_mode": genecall_mode,
            "gene_call_version": gene_call_version,
            "Z_PROT": Z_PROT,
            "DOM_Z": DOM_Z,
            "logan50_start_byte": int(start_byte),
            "logan50_next_byte": int(logan50_next_byte),
            "logan50_compressed_bytes_read": int(logan50_comp_read),
            "logan50_proteins_scanned": int(logan50_prots_scanned),
            "c2p_frames_fetched": int(c2p_frames_fetched),
            "n_runs": len(runs_rows),
            "n_contigs": len(contigs_rows),
            "n_protein_hits": len(protein_hits),
            "n_orf_hits": len(orf_hits),
            "n_loci": len(loci_rows),
            "tool_versions": provenance.tool_versions("pyhmmer", "pyarrow", "pyrodigal", "pyrodigal_gv"),
        }
        (tmp_out / "coverage.json").write_text(json.dumps(cov, sort_keys=True, indent=2) + "\n", encoding="utf-8")
        (tmp_out / "README.txt").write_text(_logan_readme(), encoding="utf-8")
        export.write_run_file(tmp_out, run_id.hex(), release)
        os.replace(tmp_out, out_dir)
    finally:
        shutil.rmtree(tmp_out, ignore_errors=True)

    if export_stage_dir is not None:
        _export_stage_bundle(Path(export_stage_dir), contigs_rows, seq_by_uid)

    wall_s = time.monotonic() - t0
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    rss_bytes = rss if sys.platform == "darwin" else rss * 1024
    run_row = {
        "run_id": run_id,
        "recipe_hash": rh,
        "recipe_yaml": cfg_text,
        "argv": list(user_command or []),
        "tool_versions_json": json.dumps(
            provenance.tool_versions("bio-box", "pyhmmer", "pyarrow", "pyrodigal", "pyrodigal_gv"),
            sort_keys=True,
        ),
        "runtime_image_digest": os.environ.get("BIOBOX_IMAGE_DIGEST", "none"),
        "written_against": release,
        "ran_against": release,
        "pack_id": pid,
        "shard_sha256": [],
        "z_prot": float(Z_PROT),
        "z_nt_mb": float(pack.Z["z_nt_mb"]),
        "query_hash": rh,
        "submitted_at": submitted,
        "wall_s": wall_s,
        "peak_rss_bytes": rss_bytes,
        "cpu_min_max_pid": None,
        "host": socket.gethostname(),
        "exit_code": 0,
        "status": "ok",
        "partial_policy": "flag",
        "max_output_gb": 25.0,
        "target": f"logan:{mode}",
        "target_size": max(len(all_proteins), logan50_prots_scanned),
        "rounds": 1,
        "final_round": 1,
        "rounds_json": json.dumps([{
            "round": 1,
            "mode": mode,
            "n_runs": len(runs_rows),
            "n_contigs": len(contigs_rows),
            "n_protein_hits": len(protein_hits),
            "n_orf_hits": len(orf_hits),
            "n_loci": len(loci_rows),
        }]),
        "stop_reason": "logan_complete",
        "controls_json": json.dumps([], sort_keys=True),
        "warnings_json": json.dumps([]),
        "limits_json": json.dumps({
            "command": list(user_command or []),
            "mode": mode,
            "cpus": cpus,
            "jobs": jobs,
        }, sort_keys=True),
        "error": None,
        "seed_json": json.dumps({
            "recipe": LOGAN_RECIPE,
            "mode": mode,
            "model_keys": [m.model_key for m in models],
        }, sort_keys=True),
    }
    panel._write_parquet_sorted([run_row], table("search_run").schema, rdir / "run.parquet")
    shutil.copyfile(out_dir / "protein_hits.parquet", rdir / "logan_protein_hits.parquet")
    return run_row, rdir
