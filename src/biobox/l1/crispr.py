"""CRISPR arrays as features, called by MinCED (card E-12, `PLAN.md` step 4; operation O-ARRAY).

The tool. MinCED 0.4.2 (pinned as `minced=0.4.2` in `container/environment.yml`), a Java program derived from CRT
(Bland et al. 2007): it scans each FASTA record for runs of a direct repeat separated by spacers. It has no threads,
no random seed and no notion of topology. It is run as `java <JVM_OPTIONS> -jar minced.jar <MINCED_ARGS> -gffFull
batch.fna batch.txt batch.gff`; the jar is the one the conda wrapper `minced` runs (the wrapper's own directory,
symlinks resolved), and `java` is `$JAVA_HOME/bin/java` when it exists, else the one on PATH, as the wrapper chooses.
Calling java directly is what lets the JVM's settings be fixed (below); the wrapper takes none.

Parameters (`MINCED_ARGS`, given explicitly, so a change of MinCED's defaults cannot change the calls silently; they
are MinCED's and CRT's own defaults, which Prokka also runs):

- `-minNR 3`: at least three repeats (two spacers). Two copies of a 23 to 47 base direct repeat at spacer distance
  occur by chance and in repeated genes; a two-repeat array is not called by MinCED's default. The minimum is the
  one parameter a caller may choose (`run(..., min_repeats=k)`, card E-13; default 3, at least 2): it is written in
  the producer name (`nr<k>`), so a minimum of 2 is another producer with partitions of its own and the default's
  name, arguments and bytes do not change. Its false-positive rate at 2 is measured in
  `planning/measurements/2026-11-14_crispr_min_repeats.md`; which minimum a release uses is the PI's.
- `-minRL 23 -maxRL 47`: repeat length range, CRT's range from the repeats of CRISPRdb.
- `-minSL 26 -maxSL 50`: spacer length range, CRT's. Spacers of type III systems up to about 70 bases fall outside it
  (stated as a limit; a later card may widen it with the false-positive rate measured).
- `-searchWL 8`: the length of the k-mer search window that seeds repeat candidates (range 6 to 9).

The producer is `minced-<version>-w8-nr3-r23x47-s26x50` (`PARAM_TAG`; `param_tag(k)` for a minimum of k repeats):
MinCED's version, read from the jar (`--version`), and the parameters; a change of either, or of the origin rule
below, is a new producer, so new partitions and, should arrays go on a tape, a new tape version.

Output format. With `-gffFull` MinCED writes a GFF3 file: per array a `repeat_region` line (1-based inclusive range,
score = repeats, `ID=CRISPR<k>`, `rpt_unit_seq` the consensus repeat) followed by one `repeat_unit` line per repeat
(`Parent=CRISPR<k>`); `##gff-version 3` is repeated before each record's lines. That file is parsed (`parse_gff`):
it has the record name on every line, no timing and no layout. The text report (the first output file, a scratch file
deleted after; MinCED deletes an existing output file before it writes, so it cannot be `/dev/null`) is not parsed:
with `-gffFull` it carries no record names at all, and without it, it carries the time each record took (`Time to
find repeats: 456 ms`), so it is neither machine-readable nor byte-stable. Spacers are the gaps
between consecutive repeat units, which is how CRT defines them (its text report prints the same bases, as the test
oracle checks); repeat and spacer sequences are cut from the bases the producer gave MinCED.

Coordinates. MinCED reports 1-based inclusive positions; a range `[a, b]` is `[a - 1, b)` here (0-based half-open,
AGENTS §3.1), checked on a hand-made contig (`tests/r1/test_crispr_parse.py`).

Circular contigs (MinCED knows no topology). A linear contig is one record. A circular contig of length n is one
record holding F bases of its end, the contig, and F bases of its start, F = min(n, `CIRC_FLANK`), as the ncRNA
producer searches a circular whole contig; an array is kept when its leftmost base lies on the contig itself (record
offsets [F, F + n)), so each array, also one across the origin, is found once with its whole context. An array across
the origin has start < n < end (AGENTS §3.1); an element (repeat or spacer) of it that lies wholly past the origin is
stored at its position on the contig (start - n), and one that crosses the origin has end > n, as an ncRNA hit is.
An array longer than the circle is impossible on the molecule and is counted in the ledger as rejected
(`exceeds_circle`). An array kept on a circular record whose end comes within one repeat and one spacer of the
record's end may have been cut by the record; when F = n it is an array as long as the circle (rejected as above),
when F < n the run fails (RuntimeError): no array of `CIRC_FLANK` bases is known (*estimate*: the longest arrays
reported hold a few hundred repeats, under 50 kb), so it is a finding, not a case to absorb. CRT's scan works left to
right on each record and finds an array from its own bases and its neighbours', so an array's call does not depend on
where in the record it lies or on the other records of the batch (tested: a contig alone and in a batch, a planted
array on a linear contig and rotated across the origin of a circular one give the same elements).

Strand. MinCED reports repeats as they read on the + strand of the record and does not say which way the array is
transcribed. Every array is stored with strand +1 (the strand its repeat and spacer sequences are read on), and so
is each element. The orientation (CRISPRDirection, PLAN.md step 4) is a later card; it would be a new nullable column
of `l1_crispr` (LY-09), not a change of strand, so a `feature_uid` (which hashes the strand, DEC-18) does not change
when the orientation becomes known. A spacer as a search target is the + strand sequence and its reverse complement.

Determinism (AGENTS §4.3). MinCED's GFF depends only on the records (tested: byte-identical across runs). The JVM is
given a fixed heap (`-Xms` = `-Xmx` = `JAVA_HEAP`), the serial collector, one active processor, no perf-data file
(which it would write under /tmp) and the scratch directory as its temporary directory (`JVM_OPTIONS`); none of
these changes MinCED's output, they fix its footprint. Up to `cpus` MinCED processes run at once, each on its own
batch file; the rows go to unsorted scratch Parquet files and one DuckDB connection (one thread) sorts them into the
outputs, so the bytes depend neither on `cpus`, nor on the batches, nor on the genome order.

Feeding (card B-84). The contigs are read, written into batch files and searched in up to `cpus` worker processes
(`_Feeders`, `_feed_main`), not in the calling process: one thread reading every sequence (a `SeqStore` point lookup,
its decompression, the owner check) and parsing MinCED's GFF kept MinCED from using the processes it was given
(`planning/measurements/2026-12-08_b84_crispr_parallel.md`). The caller streams the contigs, in contig_uid order, in
chunks of `CHUNK_CONTIGS` to whichever worker asks for more; each worker reads its chunks from a `SeqStore` of its own,
cuts its own batches at `batch_bases` and runs their MinCED processes one at a time (so `cpus` workers use at most
`cpus` CPUs and run at most `cpus` MinCED processes), writes its rows to scratch files of its own and at the end hands
them back; the caller appends them to the scan's scratch files, which are sorted as above. Which worker searched a
contig and in which batch changes no byte (tested: `cpus` 1 and 16).

Writes, under the output root `out` (the data root by default; `$BIOBOX_STAGING` under run-step, card C-08), through
`biobox.io.write_parts`:

    l1/feature/producer=<p>/stage=<S>/part-<k>.parquet   kind crispr_array, one row per array, sorted by
                                                          (contig_uid, start, end, strand)
    l1/crispr/producer=<p>/stage=<S>/part-<k>.parquet    one row per repeat and per spacer (registry
                                                          `l1_crispr`), sorted by (contig_uid, feature_uid, ordinal)
    ledger/stage=<S>/step=crispr-<p>/part-0.parquet       per contig: arrays in, kept, rejected (longer than a
                                                          circular contig); tool versions: minced, java, pyarrow
                                                          and the arguments (`minced_args`)

`l1_crispr` rows: the array's `feature_uid` (the stable key), the element's `region_uid` (`ids.region_uid` of its
contig, start, end and strand: the key a spacer will have as a search target, spec invariant 16), `element`
(`repeat` or `spacer`), `ordinal` (its position in the array from 0, repeats even and spacers odd; valid only beside
the array's `feature_uid`, never a key, AGENTS §3.3), start, end, strand, `seq` (the element's bases, uppercase, on
the stored strand) and `contig_len`. The sequence is stored, not only its coordinates or a digest: a spacer is 26 to
50 bases, so a row is small (*estimate* 80 bytes zstd), and the spacer corpus and any protospacer search read the
spacers without opening the sequence store; the test checks every `seq` against the contig's bases.

A contig that another stage stored first (DEC-26, card C-20) is that stage's: it is not searched here and has one
ledger row, reason `owned_by:<stage>`, counts 0. A contig in several genomes of the stage (`genome_input` lists it
once per genome, DEC-27, card C-21a) is searched once, for the genome with the least `genome_uid`; beside its `ok` row
it has a ledger row with reason `owned_by:<stage>/<genome_uid>` and the same counts, and the result lists it with
`owner_genome`. As the ncRNA producer does (its helpers are used).

Tapes. Arrays are `feature` rows of their own producer and go on a tape only when the tape step is given that
producer (`--producers <gene caller>,<this producer>`), which makes a tape version of its own, as the ncRNA producer's
features do (tested). `build-stage --crispr` does not pass it yet: the C-08 provenance check
(`biobox.provenance._producer_problems`) knows only gene-call and ncRNA producer names, so a release whose tape
version lists this producer would fail it; that and what arrays as slots mean for `nbr` windows are a later card.

Bounded memory (AGENTS §4.1): contigs are streamed in `contig_uid` order from the stage's `genome_input`, one contig's
sequence at a time in each feeding worker, appended to a FASTA batch file in a private scratch directory; a batch of
at least `batch_bases` bases (or a worker's last) is one MinCED process with the fixed heap. Only a batch's parsed
rows are held (its arrays, a few hundred rows), then appended to the scratch Parquet files, which the caller reads
back one row group at a time. Nothing is published if a batch or a worker fails.

The second producer: two-repeat arrays beside Cas genes (card E-15, DEC-40; `run_near_cas`). MinCED's minimum stays 3
for the default producer above. A second producer runs MinCED exactly as above but at a minimum of 2 repeats
(`-minNR 2`, `NEAR_CAS_MIN_REPEATS`) and keeps a call only when all three rules hold; the rest are counted in its ledger
by the first rule they fail, in this order:

(a) `overlaps_default`: it shares no base with an array of the default producer (`producer()`, the same MinCED version
    and parameters at 3 repeats) on the same contig. Read from that producer's `feature` files of the stage in the
    root, which must exist (the default step runs first); they are read, never written. "Shares a base": [s, e) and
    [s', e') with s' < e and s < e'.
(b) `far_from_cas`: it lies within `CAS_BP` (1,000) bases of a Cas gene. The distance is the gap in bases between the
    array's span [s, e) and the gene's [gs, ge): max(0, gs - e, s - ge), so 0 when they share a base; "within" is a
    gap of at most 1,000. A Cas gene is a called gene of the stage (its `feature_protein` rows of `gene_call_version`,
    by default `biobox.l1.genecall.GENE_CALL_VERSION`) whose protein has at least one row in the stage's domain scan
    of library `pfam-<library_version>` (`l1_domains`, partition `library=pfam-<version>`) whose `model_acc`, without
    its `.version` suffix, is one of the Cas families of the frozen list `cas-pfam-1` (`CAS_SET`): the 31 Pfam families
    of the CRISPR worked example's `cas` roles (`examples/crispr_cas_neighbourhoods/sql/q01_loci_by_domains.sql`), the
    ones card E-13 measured its rule A5 with. The list lives in `src/biobox/l1/cas_families/cas-pfam-1.tsv`, frozen by
    its sha256 (`CAS_FAMILY_SETS`); a change of the list is a new file with a new name, so a new producer.
(c) `inside_gene`: it does not lie wholly inside a called gene of the stage (any gene, Cas or not): wholly inside is
    gs <= s and e <= ge (an array exactly a gene's span is inside).

On a circular contig of length n every rule is read round the circle: each gene and each default array is also taken
shifted by -n and +n (positions as stored: a gene or array across the origin has end > n), and a rule holds when it
holds at one of the three shifts; so a Cas gene just after the origin is 80 bases from an array that ends 50 bases
before it, and an array across the origin overlaps a default array at the start of the contig. On a linear contig
there is no shift. A call longer than the circle is rejected (`exceeds_circle`) before the rules, as in the default.

The producer's name is `minced-<version>-w8-nr2-r23x47-s26x50-cas1kb-caspfam1-pfam-<library version>`
(`near_cas_producer`): MinCED's version and parameters at 2 repeats, then `near_cas_tag`: the filter (`FILTER_TAG`,
`cas1kb`: rules (a) to (c) with the 1 kb gap; a change of any rule, of the gap or of the default producer it overlaps
is a new tag), the family list (`caspfam1`, the list's name without hyphens) and the domain library read (`pfam-<v>`,
its `library=` partition). The gene-call version is in the ledger, not the name (one release has one). Its files are
`feature` and `l1_crispr` rows under `producer=<name>` and the ledger `step=crispr-<name>`, written as the default's;
its ledger rows record `minced`, `java`, `pyarrow`, `minced_args` (`-minNR 2`), `gene_call_version`, `domain_library`
(`pfam-<v>`), `cas_families` (`cas-pfam-1`), `cas_filter` (`cas1kb`) and `overlap_producer` (the default producer's
name). Per contig: arrays in (calls at 2 placed on the contig), kept, and one row per reason a call was rejected.

The filter's reads (AGENTS §4.4): the contigs with a call go into a table, and the default producer's `feature` files
and the gene calls (`feature_protein`, both sorted by contig_uid) are read with `contig_uid IN (SELECT ...)`, so a scan
reads the row groups that hold those contigs (`catalog.set_join_key_filter`); the domain scan (sorted by protein_uid) is
read for the proteins of the genes within 1 kb of a call only, by the same join filter. Each read is profiled
(`catalog.profile_query`) and, with `report`, listed in `report["scans"]`. The candidate calls, the genes and default
arrays of their contigs and the rules live in one DuckDB connection (one thread, `DUCK_MEMORY_LIMIT`, spilling to the
scratch directory), never in Python objects.
"""

from __future__ import annotations

import contextlib
import os
import pickle
import queue
import re
import shutil
import subprocess
import sys
import threading
import traceback
from collections.abc import Iterable, Iterator
from concurrent.futures import FIRST_COMPLETED, Future, ThreadPoolExecutor, wait
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq

from biobox import ids, io, layout, ledger, provenance
from biobox.l0seq.inputs import GenomeInput
from biobox.l0seq.store import OWNER_SEP, ContigOwners, SeqStore, skipped_entry
from biobox.l0seq.store import OWNED_BY as SKIP_REASON
from biobox.l1.genecall import GENE_CALL_VERSION
from biobox.l1.ncrna import _distinct, _genome_input_files, _mkscratch, _range_rows, _sql_files
from biobox.registry.schemas import table

__all__ = ["CAS_BP", "CAS_FAMILY_SETS", "CAS_LIBRARY", "CAS_SET", "CIRC_FLANK", "FILTER_TAG", "JAVA_HEAP",
           "MINCED_ARGS", "MIN_REPEATS", "NEAR_CAS_MIN_REPEATS", "PARAM_TAG", "Array", "cas_families", "elements",
           "minced_version", "near_cas_producer", "near_cas_tag", "param_tag", "parse_gff", "place", "producer", "run",
           "run_near_cas"]

KIND_CRISPR = ids.KIND["crispr_array"]
STRAND = 1  # every array and element: the strand its sequences are read on (module docstring)
# MinCED's parameters, in the order they are passed (module docstring). Its defaults, given explicitly
MINCED_ARGS = (("-searchWL", 8), ("-minNR", 3), ("-minRL", 23), ("-maxRL", 47), ("-minSL", 26), ("-maxSL", 50))
PARAM_TAG = "w8-nr3-r23x47-s26x50"  # the parameters above in the producer name
MIN_REPEATS = dict(MINCED_ARGS)["-minNR"]  # the default minimum of repeats (3); `run(min_repeats=k)` chooses another
MAX_UNIT = 47 + 50  # the longest repeat plus the longest spacer MinCED reports with MINCED_ARGS
# bases of each circular contig's end and start around it in its record (module docstring); an estimate of a bound,
# not measured: no reported CRISPR array is half as long
CIRC_FLANK = 100_000
JAVA_HEAP = "512m"  # MinCED's fixed heap. A 13.4 Mbp genome ran in 256 MiB (147 MB RSS; measured, wilkcomp02,
# 2026-11-13, GCA_037157765.1 of stage P2), and the GFF was byte-identical to a run with 1 GiB; 512 MiB leaves room
JVM_OPTIONS = (f"-Xms{JAVA_HEAP}", f"-Xmx{JAVA_HEAP}", "-XX:+UseSerialGC", "-XX:ActiveProcessorCount=1",
               "-XX:-UsePerfData")
# bases of records per MinCED process: chosen, not tuned. A process costs a JVM start (about 0.5 CPU-s, measured in
# the note), so a batch should be large beside that; one record is held at a time, whatever the batch
BATCH_BASES = 50_000_000
# contigs per message to a feeding worker (card B-84, `_scan`): chosen, not tuned. Small, so the workers share a
# stage's contigs evenly to the end (64 contigs of a MAG stage's mean 7 kb are about 0.45 Mbp, of 5 Mbp genomes 320
# Mbp, about a CPU-minute at `stage.CRISPR_CPU_S_PER_GBP`; *derived*); large beside the cost of a message (a pickle of
# 64 short tuples). A worker cuts its own MinCED batches at `batch_bases` across the chunks it is given
CHUNK_CONTIGS = 64
DUCK_MEMORY_LIMIT = "2GB"  # the sorting connection's cap; larger sorts spill into the scratch directory
# estimated zstd bytes per row; they only cut parts at `max_file_bytes` (card B-19). Not measured
EST_FEATURE_ROW = 24  # estimate: feature_uid 16 + delta-coded coordinates (as genecall's)
EST_ELEMENT_ROW = 80  # estimate: two UIDs 32 + coordinates + a 26 to 50 base sequence
REJECT_CIRCLE = "exceeds_circle"

# The producer of two-repeat arrays beside Cas genes (card E-15, DEC-40; module docstring)
NEAR_CAS_MIN_REPEATS = 2
CAS_BP = 1000  # the largest gap in bases between a kept call and a Cas gene (DEC-40; card E-13's rule A5)
FILTER_TAG = "cas1kb"  # rules (a) to (c) with CAS_BP; any change of them is a new tag, so a new producer
CAS_LIBRARY = "pfam"  # the domain library whose families the list names
CAS_FAMILY_DIR = Path(__file__).resolve().parent / "cas_families"
CAS_SET = "cas-pfam-1"
CAS_FAMILY_SETS = {"cas-pfam-1": "fc15d2f6f721d0077dfce052b96295ed0e8df709027e34bb8b2e126848e73a75"}  # name -> sha256
REJECT_OVERLAP, REJECT_FAR, REJECT_INSIDE = "overlaps_default", "far_from_cas", "inside_gene"
NEAR_CAS_REASONS = (REJECT_CIRCLE, REJECT_FAR, REJECT_INSIDE, REJECT_OVERLAP)  # the ledger's rejection reasons

_ELEMENT_SCRATCH = pa.schema([f for f in table("l1_crispr").schema])
_ARRAY_SCRATCH = pa.schema([("feature_uid", pa.binary(16)), ("contig_uid", pa.binary(16)), ("start", pa.int64()),
                            ("end", pa.int64()), ("strand", pa.int8())])
_CONTIG_SCRATCH = pa.schema([("contig_uid", pa.binary(16)), ("n_in", pa.int64()), ("n_rejected", pa.int64()),
                             ("reason", pa.string())])
# the length and topology of each contig searched, for the filter of `run_near_cas` (rows buffered, then written)
_TOPO_SCRATCH = pa.schema([("contig_uid", pa.binary(16)), ("contig_len", pa.int64()), ("is_circular", pa.bool_())])
_TOPO_ROWS = io.ROW_GROUP_ROWS
_VERSION_RE = re.compile(r"^minced (\S+)", re.M)
_JAVA_RE = re.compile(r'version "([^"]+)"')


# --- the tool ---------------------------------------------------------------------------------------------------


def _tool() -> tuple[str, Path]:
    """(java, minced.jar): the jar beside the conda wrapper `minced` (symlinks resolved), and `$JAVA_HOME/bin/java`
    when it exists, else `java` on PATH, as the wrapper picks them."""
    wrapper = shutil.which("minced")
    if wrapper is None:
        raise FileNotFoundError("minced not on PATH (it is in the bio-box image, container/environment.yml)")
    jar = Path(os.path.realpath(wrapper)).parent / "minced.jar"
    if not jar.is_file():
        raise FileNotFoundError(f"{jar}: no minced.jar beside the minced wrapper {wrapper}")
    home = os.environ.get("JAVA_HOME")
    java = str(Path(home) / "bin" / "java") if home and (Path(home) / "bin" / "java").exists() else shutil.which("java")
    if java is None:
        raise FileNotFoundError("java not on PATH (MinCED is a Java program)")
    return java, jar


@lru_cache(maxsize=4)
def _versions(java: str, jar: str) -> tuple[str, str]:
    """(MinCED's version from `--version`, the JVM's from `java -version`), once per process."""
    m = subprocess.run([java, *JVM_OPTIONS, "-jar", jar, "--version"], capture_output=True, text=True,
                       stdin=subprocess.DEVNULL)
    v = _VERSION_RE.search(m.stdout + m.stderr)
    if v is None:
        raise ValueError(f"{jar}: no `minced <version>` line in the output of --version")
    j = subprocess.run([java, "-version"], capture_output=True, text=True, stdin=subprocess.DEVNULL)
    jv = _JAVA_RE.search(j.stderr + j.stdout)
    return v[1], (jv[1] if jv else "unknown")


def minced_version() -> str:
    java, jar = _tool()
    return _versions(java, str(jar))[0]


def _check_min_repeats(min_repeats: int) -> int:
    if not isinstance(min_repeats, int) or isinstance(min_repeats, bool) or min_repeats < 2:
        raise ValueError(f"min_repeats {min_repeats!r}: give an integer of at least 2 (MinCED's -minNR; default "
                         f"{MIN_REPEATS})")
    return min_repeats


def _params(min_repeats: int = MIN_REPEATS) -> tuple[tuple[str, int], ...]:
    """MINCED_ARGS with `-minNR` set to `min_repeats` (in place, so the order of the arguments does not change)."""
    k = _check_min_repeats(min_repeats)
    return tuple((name, k if name == "-minNR" else v) for name, v in MINCED_ARGS)


def param_tag(min_repeats: int = MIN_REPEATS) -> str:
    """The parameters in the producer name: `PARAM_TAG` at the default, `nr<k>` in its place for a minimum of k."""
    p = dict(_params(min_repeats))
    return f"w{p['-searchWL']}-nr{p['-minNR']}-r{p['-minRL']}x{p['-maxRL']}-s{p['-minSL']}x{p['-maxSL']}"


def producer(min_repeats: int = MIN_REPEATS) -> str:
    """`minced-<version>-<param_tag(min_repeats)>` (module docstring)."""
    tag = param_tag(min_repeats)
    return f"minced-{minced_version()}-{tag}"


def minced_args(min_repeats: int = MIN_REPEATS) -> list[str]:
    return [str(x) for kv in _params(min_repeats) for x in kv]


def _argv(java: str, jar: Path, fna: Path, txt: Path, gff: Path, scratch: Path,
          min_repeats: int = MIN_REPEATS) -> list[str]:
    return [java, *JVM_OPTIONS, f"-Djava.io.tmpdir={scratch}", "-jar", str(jar), *minced_args(min_repeats),
            "-gffFull", str(fna), str(txt), str(gff)]


def _tools(java: str, jar: Path, min_repeats: int = MIN_REPEATS) -> dict[str, str]:
    """The ledger's tool versions: MinCED's, the JVM's, pyarrow's, and MinCED's arguments."""
    mv, jv = _versions(java, str(jar))
    return {"minced": mv, "java": jv, **provenance.tool_versions("pyarrow"),
            "minced_args": " ".join(minced_args(min_repeats))}


# --- parsing and placing ----------------------------------------------------------------------------------------


@dataclass(frozen=True)
class Array:
    """One array as MinCED reports it on a record: 0-based half-open record offsets of the array and of each repeat
    unit, in order."""
    record: str
    start: int
    end: int
    units: tuple[tuple[int, int], ...]


def _attrs(field: str) -> dict[str, str]:
    return dict(kv.split("=", 1) for kv in field.split(";") if "=" in kv)


def parse_gff(lines: Iterable[str]) -> Iterator[Array]:
    """The arrays of a MinCED `-gffFull` file, in file order. Each `repeat_region` line opens an array and the
    `repeat_unit` lines after it (`Parent=` its ID) are its repeats; positions 1-based inclusive become 0-based
    half-open. ValueError when a unit names another parent, units overlap or are out of order, the region's range is
    not from its first unit's start to its last unit's end, or its score is not its number of units."""
    cur: dict | None = None

    def close() -> Array:
        units = tuple(cur["units"])
        if not units:
            raise ValueError(f"array {cur['id']} on {cur['record']}: no repeat_unit")
        if len(units) != cur["score"]:
            raise ValueError(f"array {cur['id']} on {cur['record']}: score {cur['score']}, {len(units)} repeat units")
        if (units[0][0], units[-1][1]) != (cur["start"], cur["end"]):
            raise ValueError(f"array {cur['id']} on {cur['record']}: range [{cur['start']}, {cur['end']}) is not its "
                             f"units' [{units[0][0]}, {units[-1][1]})")
        for (a, b), (c, _) in zip(units, units[1:]):
            if c <= b:
                raise ValueError(f"array {cur['id']} on {cur['record']}: repeat units [{a}, {b}) and one at {c} "
                                 "overlap, touch or are out of order")
        return Array(cur["record"], cur["start"], cur["end"], units)

    for k, line in enumerate(lines, 1):
        line = line.rstrip("\n")
        if not line or line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) != 9:
            raise ValueError(f"GFF line {k}: {len(f)} fields, not 9: {line!r}")
        rec, kind, a, b, attrs = f[0], f[2], int(f[3]), int(f[4]), _attrs(f[8])
        if a < 1 or b < a:
            raise ValueError(f"GFF line {k}: range {a}..{b}")
        if kind == "repeat_region":
            if cur is not None:
                yield close()
            cur = {"record": rec, "id": attrs.get("ID"), "start": a - 1, "end": b, "score": int(f[5]), "units": []}
        elif kind == "repeat_unit":
            if cur is None or attrs.get("Parent") != cur["id"] or rec != cur["record"]:
                raise ValueError(f"GFF line {k}: a repeat_unit outside its repeat_region: {line!r}")
            cur["units"].append((a - 1, b))
        else:
            raise ValueError(f"GFF line {k}: feature type {kind!r}, not repeat_region or repeat_unit")
    if cur is not None:
        yield close()


def elements(units: tuple[tuple[int, int], ...]) -> list[tuple[str, int, int, int]]:
    """(element, ordinal, start, end) of an array's repeats and the spacers between them, in order: repeat i has
    ordinal 2i, the spacer after it 2i + 1; a spacer is the gap from one repeat's end to the next one's start."""
    out = []
    for i, (a, b) in enumerate(units):
        out.append(("repeat", 2 * i, a, b))
        if i + 1 < len(units):
            out.append(("spacer", 2 * i + 1, b, units[i + 1][0]))
    return out


@dataclass(frozen=True)
class Rec:
    """What one FASTA record is: its contig, the contig's length, the flank of a circular contig's record (the
    contig starts at record offset `flank`) and whether the contig is circular."""
    contig: bytes
    n: int
    flank: int
    circular: bool
    length: int  # bases in the record


def place(arr: Array, rec: Rec) -> tuple[int, int] | str | None:
    """Where an array of a record lies on its contig: (start, end) 0-based half-open, start < n, end > n for one
    across a circular contig's origin; None for a copy in a circular record's flank (the leftmost-base rule);
    `REJECT_CIRCLE` for an array longer than the circle. RuntimeError for an array a circular record may have cut
    (module docstring)."""
    start, end = arr.start - rec.flank, arr.end - rec.flank
    if not rec.circular:
        return start, end
    if not 0 <= start < rec.n:
        return None
    if end - start > rec.n or arr.end > rec.length - MAX_UNIT:
        if end - start > rec.n or rec.flank == rec.n:
            return REJECT_CIRCLE
        raise RuntimeError(f"contig {rec.contig.hex()}: an array at [{start}, {end}) reaches within {MAX_UNIT} bases "
                           f"of its record's end, so the record ({rec.flank} bases each side, CIRC_FLANK) may have cut "
                           "it; an array this long is not known, raise CIRC_FLANK in a new producer")
    return start, end


def extended(seq: bytes, flank: int) -> bytes:
    """`flank` bases of the circle's end, the contig, and `flank` bases of its start (flank <= len(seq))."""
    return seq if flank == 0 else seq[len(seq) - flank:] + seq + seq[:flank]


# --- one batch ---------------------------------------------------------------------------------------------------


class _Batch:
    """One FASTA scratch file of records, and what each record is."""

    def __init__(self, path: Path):
        self.path = path
        self.fh = open(path, "wb")
        self.recs: dict[str, Rec] = {}
        self.seqs: dict[str, tuple[int, int]] = {}  # record -> (byte offset of its sequence line, length)
        self.bases = 0
        self.at = 0

    def add(self, name: str, rec: bytes, what: Rec) -> None:
        if name in self.recs:
            return  # a contig named twice in the input is searched once
        head = b">" + name.encode() + b"\n"
        self.fh.write(head + rec + b"\n")
        self.seqs[name] = (self.at + len(head), len(rec))
        self.at += len(head) + len(rec) + 1
        self.recs[name] = what
        self.bases += len(rec)

    def close(self) -> None:
        self.fh.close()


def _search(java: str, jar: Path, batch: _Batch, scratch: Path, min_repeats: int = MIN_REPEATS
            ) -> tuple[pa.RecordBatch, pa.RecordBatch, pa.RecordBatch]:
    """MinCED on one batch file: its arrays (feature rows), their elements (`l1_crispr` rows) and per contig with an
    array the arrays in and rejected. Deletes the batch's files."""
    gff, txt = batch.path.with_suffix(".gff"), batch.path.with_suffix(".txt")
    try:
        done = subprocess.run(_argv(java, jar, batch.path, txt, gff, scratch, min_repeats), stdin=subprocess.DEVNULL,
                              stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, cwd=scratch)
        if done.returncode != 0:
            raise RuntimeError(f"minced exited with code {done.returncode}: "
                               f"{done.stderr.decode(errors='replace')[-2000:]}")
        with open(gff) as fh:
            arrays = list(parse_gff(fh))
        feats: list[dict] = []
        rows: list[dict] = []
        n_in: dict[bytes, int] = {}
        n_rej: dict[bytes, int] = {}
        with open(batch.path, "rb") as fna:
            for arr in arrays:
                rec = batch.recs.get(arr.record)
                if rec is None:
                    raise ValueError(f"minced reported an array on record {arr.record!r}, not in the batch")
                where = place(arr, rec)
                if where is None:
                    continue  # the copy, in a flank, of an array kept where its leftmost base lies on the contig
                n_in[rec.contig] = n_in.get(rec.contig, 0) + 1
                if where == REJECT_CIRCLE:
                    n_rej[rec.contig] = n_rej.get(rec.contig, 0) + 1
                    continue
                start, end = where
                off, length = batch.seqs[arr.record]
                if arr.end > length:
                    raise ValueError(f"minced reported [{arr.start}, {arr.end}) on a record of {length} bases")
                fna.seek(off + arr.start)
                bases = fna.read(arr.end - arr.start)
                fu = ids.feature_uid(rec.contig, start, end, STRAND, KIND_CRISPR)
                feats.append({"feature_uid": fu, "contig_uid": rec.contig, "start": start, "end": end,
                              "strand": STRAND})
                for kind, ordinal, a, b in elements(arr.units):
                    s, e = a - rec.flank, b - rec.flank
                    if rec.circular and s >= rec.n:  # wholly past the origin: its position on the contig
                        s, e = s - rec.n, e - rec.n
                    rows.append({"feature_uid": fu, "contig_uid": rec.contig, "region_uid": ids.region_uid(
                        rec.contig, s, e, STRAND), "element": kind, "ordinal": ordinal, "start": s, "end": e,
                        "strand": STRAND, "seq": bases[a - arr.start:b - arr.start].decode("ascii"),
                        "contig_len": rec.n})
        keys = sorted(n_in)
        contigs = pa.RecordBatch.from_arrays(
            [pa.array(keys, type=pa.binary(16)), pa.array([n_in[k] for k in keys], type=pa.int64()),
             pa.array([n_rej.get(k, 0) for k in keys], type=pa.int64()), pa.array([None] * len(keys), pa.string())],
            schema=_CONTIG_SCRATCH)
        return (pa.RecordBatch.from_pylist(feats, schema=_ARRAY_SCRATCH),
                pa.RecordBatch.from_pylist(rows, schema=_ELEMENT_SCRATCH), contigs)
    finally:
        for f in (batch.path, gff, txt):
            f.unlink(missing_ok=True)


class _ScratchWriter:
    """Buffered Parquet writer for one `_Scan` scratch table (card B-55; AGENTS §4.1, §4.6).

    Holds at most `row_group_rows` (`io.ROW_GROUP_ROWS`) rows in memory (either as Python column lists from single-row
    appends or as Arrow `RecordBatch` slices from batch appends) and flushes each full chunk with
    `write_batch(..., row_group_size=row_group_rows)`, so every scratch file has at most
    `max(1, ceil(num_rows / row_group_rows))` row groups.
    """

    def __init__(self, path: Path, schema: pa.Schema, row_group_rows: int = io.ROW_GROUP_ROWS):
        self.path = path
        self.schema = schema
        self.limit = row_group_rows
        self.writer = pq.ParquetWriter(path, schema, compression="zstd", write_statistics=False)
        self._pending: list[pa.RecordBatch] = []
        self._n_pend = 0
        self._cols: list[list] = [[] for _ in schema]
        self._n_rows = 0

    def _drain_rows(self) -> None:
        if not self._n_rows:
            return
        batch = pa.RecordBatch.from_arrays(
            [pa.array(col, type=field.type) for col, field in zip(self._cols, self.schema)],
            schema=self.schema)
        self._cols = [[] for _ in self.schema]
        self._n_rows = 0
        self._pending.append(batch)
        self._n_pend += batch.num_rows

    def _write_pending(self) -> None:
        if not self._n_pend:
            return
        if len(self._pending) == 1:
            batch = self._pending[0]
        else:
            tbl = pa.Table.from_batches(self._pending, schema=self.schema)
            batch = pa.RecordBatch.from_arrays([c.combine_chunks() for c in tbl.columns], schema=self.schema)
        self.writer.write_batch(batch, row_group_size=self.limit)
        self._pending.clear()
        self._n_pend = 0

    def append_row(self, *values) -> None:
        for col, v in zip(self._cols, values):
            col.append(v)
        self._n_rows += 1
        if self._n_pend + self._n_rows >= self.limit:
            self._drain_rows()
            self._write_pending()

    def append_batch(self, batch: pa.RecordBatch) -> None:
        n = batch.num_rows
        if not n:
            return
        if self._n_rows:
            self._drain_rows()
        off = 0
        while off < n:
            take = min(self.limit - self._n_pend, n - off)
            self._pending.append(batch.slice(off, take))
            self._n_pend += take
            off += take
            if self._n_pend >= self.limit:
                self._write_pending()

    def flush(self) -> None:
        if self._n_rows:
            self._drain_rows()
        self._write_pending()

    def close(self) -> None:
        self._pending.clear()
        self._n_pend = 0
        self._cols = [[] for _ in self.schema]
        self._n_rows = 0
        self.writer.close()


class _Scan:
    """The scan of a run of contigs into unsorted scratch Parquet files: arrays, elements and, per contig, arrays in
    and rejected (a row of zeros for each contig searched, the counts per batch, the reason for a contig another stage
    owns). Up to `cpus` MinCED processes at once; only this thread writes the scratch files. `inline` (card B-84, a
    feeding worker's scan): each batch's MinCED runs in this thread, so the scan never holds more than one CPU."""

    def __init__(self, java: str, jar: Path, cpus: int, scratch: Path, batch_bases: int,
                 min_repeats: int = MIN_REPEATS, topology: bool = False, inline: bool = False):
        self.java, self.jar, self.cpus, self.scratch, self.batch_bases = java, jar, cpus, scratch, batch_bases
        self.min_repeats, self.inline = min_repeats, inline
        self.feeders = 0  # card B-84: the worker processes that fed this scan (`_scan`)
        kinds = (("arrays", _ARRAY_SCRATCH), ("elements", _ELEMENT_SCRATCH), ("contigs", _CONTIG_SCRATCH),
                 *((("topology", _TOPO_SCRATCH),) if topology else ()))
        self.paths = {k: scratch / f"{k}.parquet" for k, _ in kinds}
        self.writers = {k: _ScratchWriter(self.paths[k], s, _TOPO_ROWS if k == "topology" else io.ROW_GROUP_ROWS)
                        for k, s in kinds}
        self.batch: _Batch | None = None
        self.pool = ThreadPoolExecutor(max_workers=cpus)
        self.running: set[Future] = set()
        self.stats = {"contigs": 0, "bases": 0, "batches": 0, "arrays": 0, "repeats": 0, "spacers": 0}
        self.shared: dict[bytes, str] = {}  # contig in several genomes of the stage -> its owner (DEC-27)
        self.k = 0

    def _collect(self, fut: Future) -> None:
        self._take(fut.result())

    def _take(self, result: tuple[pa.RecordBatch, pa.RecordBatch, pa.RecordBatch]) -> None:
        arrays, elements_, contigs = result
        self.writers["arrays"].append_batch(arrays)
        self.writers["elements"].append_batch(elements_)
        self.writers["contigs"].append_batch(contigs)
        self.stats["batches"] += 1
        self.stats["arrays"] += arrays.num_rows
        kinds = elements_.column("element").to_pylist()
        self.stats["repeats"] += kinds.count("repeat")
        self.stats["spacers"] += kinds.count("spacer")

    def _drain(self, keep: int) -> None:
        """Collect finished batches until at most `keep` run."""
        while len(self.running) > keep:
            done, _ = wait(self.running, return_when=FIRST_COMPLETED)
            for fut in done:  # in any order: the scratch rows are sorted before they are published
                self.running.discard(fut)
                self._collect(fut)

    def _flush(self) -> None:
        b, self.batch = self.batch, None
        if b is None:
            return
        b.close()
        if self.inline:
            self._take(_search(self.java, self.jar, b, self.scratch, self.min_repeats))
            return
        self._drain(self.cpus - 1)
        self.running.add(self.pool.submit(_search, self.java, self.jar, b, self.scratch, self.min_repeats))

    def absorb(self, rep: dict) -> None:
        """Card B-84: a feeding worker's scan (`_feed_main`): the rows of its scratch files appended to this scan's,
        one row group at a time, and its counts and shared contigs added."""
        for k, path in rep["paths"].items():
            w = self.writers[k]
            pf = pq.ParquetFile(path)
            for g in range(pf.num_row_groups):
                for batch in pf.read_row_group(g).to_batches():
                    w.append_batch(pa.RecordBatch.from_arrays(batch.columns, schema=w.schema))
        for k, v in rep["stats"].items():
            self.stats[k] += v
        self.shared.update(rep["shared"])

    def skip(self, cu: bytes, owner: str) -> None:
        self.writers["contigs"].append_row(cu, 0, 0, f"{SKIP_REASON}{owner}")

    def contig(self, cu: bytes, seq: bytes, circular: bool) -> None:
        n = len(seq)
        self.stats["contigs"] += 1
        self.stats["bases"] += n
        self.writers["contigs"].append_row(cu, 0, 0, None)
        if "topology" in self.writers:
            self.writers["topology"].append_row(cu, n, bool(circular))
        if n == 0:
            return
        f = min(CIRC_FLANK, n) if circular else 0
        rec = extended(seq, f)
        if self.batch is None:
            self.batch = _Batch(self.scratch / f"batch-{self.k:06d}.fna")
            self.k += 1
        self.batch.add(cu.hex(), rec, Rec(cu, n, f, circular, len(rec)))
        if self.batch.bases >= self.batch_bases:
            self._flush()

    def close(self, ok: bool) -> None:
        try:
            if ok:
                self._flush()
                self._drain(0)
                for w in self.writers.values():
                    w.flush()
        finally:
            for fut in self.running:
                fut.cancel()
            self.pool.shutdown(wait=True)
            if self.batch is not None:
                self.batch.close()
            for w in self.writers.values():
                w.close()


def _feed(root: Path, stage: str, contigs: Iterable[tuple[bytes, bool, bytes | None]], stages: list[str],
          sc: _Scan) -> dict[bytes, str]:
    """Read `contigs` ((contig_uid, circular, owner genome)) from the store and hand each to `sc`; a contig another
    stage owns is not searched (DEC-26) and is returned with its owner. A contig in several genomes of this stage
    (DEC-27) is searched once, for its owner genome, and `sc.shared` holds it with that owner (`<stage>/<genome_uid>`),
    which its contig row carries as the reason of the other genomes' skip."""
    store = SeqStore(root, stages)
    owners = ContigOwners(root, stage, stages)
    skipped: dict[bytes, str] = {}
    try:
        for cu, circ, genome in contigs:
            s = owners.owner(cu)
            if s != stage:
                skipped[cu] = s
                sc.skip(cu, s)
                continue
            if genome is not None:
                sc.shared[cu] = f"{stage}{OWNER_SEP}{genome.hex()}"
                sc.skip(cu, sc.shared[cu])
            sc.contig(cu, store.get(cu).upper(), circ)
    finally:
        store.close()
    return skipped


def _put(out, msg: tuple) -> None:
    out.write(pickle.dumps(msg, protocol=pickle.HIGHEST_PROTOCOL))
    out.flush()


def _feed_main() -> None:
    """A feeding worker (card B-84), run as `python -c ... <its scratch directory>` by `_Feeders`: its settings, then
    chunks of contigs, come on stdin as pickles (None ends them); it reads, batches and searches them into a scan of
    its own (`_Scan`, inline: one MinCED process at a time, never more than one CPU), asks for the next chunk with
    `("more",)` once a chunk is done, and at the end flushes its last batch and answers `("done", report)`: its
    scratch files, counts, shared and skipped contigs. A failure answers `("error", text)` and exits 1."""
    inp = sys.stdin.buffer
    out = os.fdopen(os.dup(1), "wb")  # the pipe; anything printed goes to stderr, never into the answers
    os.dup2(2, 1)
    cfg = pickle.load(inp)

    def contigs() -> Iterator[tuple[bytes, bool, bytes | None]]:
        while (chunk := pickle.load(inp)) is not None:
            yield from chunk
            _put(out, ("more",))

    try:
        sc = _Scan(cfg["java"], Path(cfg["jar"]), 1, Path(cfg["scratch"]), cfg["batch_bases"], cfg["min_repeats"],
                   cfg["topology"], inline=True)
        ok = False
        try:
            skipped = _feed(Path(cfg["root"]), cfg["stage"], contigs(), cfg["stages"], sc)
            ok = True
        finally:
            sc.close(ok)
        _put(out, ("done", {"paths": {k: str(p) for k, p in sc.paths.items()}, "stats": sc.stats,
                            "shared": sc.shared, "skipped": skipped}))
    except BaseException as e:  # noqa: BLE001 - told to the parent as text (an exception may not pickle)
        _put(out, ("error", f"{type(e).__name__}: {e}\n{traceback.format_exc()}"))
        sys.exit(1)


class _Feeders:
    """Up to `n` feeding worker processes (card B-84), each `python -c` running `_feed_main` in a scratch
    subdirectory of its own, started when a chunk finds none to take it (an idle stage of a few contigs starts one).
    Not `multiprocessing` (as `genecall._Workers`: its spawn and forkserver methods run the caller's main script again,
    fork is unsafe beside threads). Chunks go to a worker's stdin and its answers come back on stdout as pickles; one
    reader thread per worker drains stdout into one queue, so neither side blocks on a full pipe. Each worker has two
    chunks queued while there are chunks, so it never waits for this process. The workers are children in this
    process's group: a signal to the group reaches them and their MinCED processes."""

    def __init__(self, n: int, scratch: Path, cfg: dict):
        src = str(Path(__file__).resolve().parents[2])  # the directory that holds this `biobox`
        self._boot = f"import sys; sys.path.insert(0, {src!r}); from biobox.l1.crispr import _feed_main; _feed_main()"
        self._n, self._scratch, self._cfg = n, scratch, cfg
        self._q: queue.SimpleQueue = queue.SimpleQueue()
        self._procs: list[subprocess.Popen] = []
        self._readers: list[threading.Thread] = []

    def _drain(self, i: int, p: subprocess.Popen) -> None:
        try:
            while True:
                self._q.put((i, pickle.load(p.stdout)))
        except BaseException as e:  # noqa: BLE001 - EOF or a torn stream: the worker is gone
            self._q.put((i, ("eof", repr(e))))

    def _start(self) -> int:
        i = len(self._procs)
        d = self._scratch / f"feed-{i:03d}"
        d.mkdir()
        p = subprocess.Popen([sys.executable, "-c", self._boot, str(d)], stdin=subprocess.PIPE,
                             stdout=subprocess.PIPE)
        self._procs.append(p)
        t = threading.Thread(target=self._drain, args=(i, p), daemon=True, name=f"crispr-feed-reader-{i}")
        self._readers.append(t)
        t.start()
        self._send(i, {**self._cfg, "scratch": str(d)})
        return i

    def _send(self, i: int, msg) -> None:
        p = self._procs[i]
        try:
            p.stdin.write(pickle.dumps(msg, protocol=pickle.HIGHEST_PROTOCOL))
            p.stdin.flush()
        except BrokenPipeError:
            raise RuntimeError(f"CRISPR feeding worker {i} exited with code {p.wait()}") from None

    def run(self, chunks: Iterator[list]) -> Iterator[dict]:
        """Feed `chunks` to the workers and yield each worker's report as it ends. RuntimeError when one fails."""
        ended: set[int] = set()
        left = [True]

        def give(i: int) -> None:  # one more message to worker i: the next chunk, or the end once there is none
            if i in ended:
                return
            chunk = next(chunks, None) if left[0] else None
            if chunk is None:
                left[0] = False
                ended.add(i)
                self._send(i, None)
            else:
                self._send(i, chunk)

        while left[0] and len(self._procs) < self._n:
            chunk = next(chunks, None)
            if chunk is None:
                left[0] = False
                break
            i = self._start()
            self._send(i, chunk)
            give(i)
        for i in range(len(self._procs)):
            if not left[0]:
                give(i)
        done: set[int] = set()
        while len(done) < len(self._procs):
            i, msg = self._q.get()
            if msg[0] == "more":
                give(i)
            elif msg[0] == "done":
                done.add(i)
                yield msg[1]
            elif msg[0] == "eof" and i in done:
                continue  # a worker that answered and exited
            elif msg[0] == "error":
                raise RuntimeError(f"CRISPR feeding worker {i} failed: {msg[1]}")
            else:
                raise RuntimeError(f"CRISPR feeding worker {i} exited with code {self._procs[i].wait()} before it was "
                                   f"done ({msg[1]})")

    def close(self, kill: bool) -> None:
        for p in self._procs:
            if kill:
                p.kill()
            with contextlib.suppress(OSError):
                p.stdin.close()
        for p in self._procs:
            p.wait()
        for t in self._readers:
            t.join()
        for p in self._procs:
            p.stdout.close()


def _chunks(it: Iterable, n: int) -> Iterator[list]:
    chunk: list = []
    for x in it:
        chunk.append(x)
        if len(chunk) >= n:
            yield chunk
            chunk = []
    if chunk:
        yield chunk


def _scan(root: Path, stage: str, contigs: Iterator[tuple[bytes, bool, bytes | None]], stages: list[str], cpus: int,
          scratch: Path, batch_bases: int, java: str, jar: Path,
          min_repeats: int = MIN_REPEATS, topology: bool = False) -> tuple[_Scan, dict[bytes, str]]:
    """Search `contigs` ((contig_uid, circular, owner genome), sorted by contig_uid) into scratch (`_feed`: owners,
    DEC-26 and DEC-27, as there) in up to `cpus` feeding worker processes (card B-84, `_Feeders`), each reading its
    chunks of `CHUNK_CONTIGS` contigs from a `SeqStore` of its own and running its MinCED batches one at a time; their
    scratch rows are appended to this scan's files as each worker ends. Returns the scan and the contigs another
    stage owns, with their owners."""
    sc = _Scan(java, jar, cpus, scratch, batch_bases, min_repeats, topology)
    skipped: dict[bytes, str] = {}
    cfg = {"root": str(root), "stage": stage, "stages": list(stages), "java": java, "jar": str(jar),
           "batch_bases": batch_bases, "min_repeats": min_repeats, "topology": topology}
    feeders = _Feeders(cpus, Path(scratch), cfg)
    ok = False
    try:
        for rep in feeders.run(_chunks(contigs, CHUNK_CONTIGS)):
            sc.absorb(rep)
            skipped.update(rep["skipped"])
            shutil.rmtree(Path(next(iter(rep["paths"].values()))).parent, ignore_errors=True)
        ok = True
    finally:
        feeders.close(kill=not ok)
        sc.feeders = len(feeders._procs)
        sc.close(ok)
    return sc, skipped


def _paths(stage: str, prod: str) -> tuple[str, str, str]:
    return (f"l1/feature/producer={prod}/stage={stage}", f"{table('l1_crispr').location}/producer={prod}/stage={stage}",
            f"ledger/stage={stage}/step=crispr-{prod}")


def _check_args(cpus: int, batch_bases: int) -> None:
    if not isinstance(cpus, int) or isinstance(cpus, bool) or cpus < 1:
        raise ValueError(f"cpus {cpus!r}: give the number of MinCED processes at once explicitly (at least 1)")
    if not isinstance(batch_bases, int) or batch_bases < 1:
        raise ValueError(f"batch_bases must be a positive integer, got {batch_bases!r}")


def run(root: Path, stage: str, cpus: int, genomes: Iterable[GenomeInput] | None = None, *, tmp=None,
        out: Path | None = None, seq_stages: list[str] | None = None, batch_bases: int = BATCH_BASES,
        max_file_bytes: int = layout.MAX_FILE_BYTES, min_repeats: int = MIN_REPEATS) -> dict:
    """Call the CRISPR arrays of the stage's contigs with MinCED and write its features, elements and ledger (module
    docstring).

    `min_repeats`: MinCED's `-minNR`, at least 2 (card E-13); the default 3 is the producer
    `minced-<version>-w8-nr3-r23x47-s26x50`, any other value a producer of its own (`param_tag`).

    `cpus`: MinCED processes at once, given explicitly; the output bytes do not depend on it. `genomes`: any iterable,
    consumed once; None reads the stage's `genome_input` table (which also says which contigs are circular). Contigs
    are searched in contig_uid order. `seq_stages`: the stages whose sequences the genomes may name (card B-28),
    default the stage itself; a contig another stage stored first (DEC-26) is skipped and listed in the result
    (`skipped_contigs`) and the ledger, and one in several genomes of the stage is searched once (module docstring).
    `tmp` holds the private scratch directory (system temp by default) and may lie under neither the root nor `out`.
    `batch_bases`: bases per MinCED process; the output does not depend on it. `max_file_bytes`: each table is cut
    into parts of at most this many estimated bytes.

    Inputs are read from `root`; every output and the ledger are written under `out` (default `root`; card C-08).
    Refuses, before reading a sequence, when one of the producer's partitions of this stage already holds a file in
    `root` or `out`."""
    root = Path(root)
    out = root if out is None else Path(out)
    _check_args(cpus, batch_bases)
    _check_min_repeats(min_repeats)
    ledger.check_scratch(tmp, root, out)
    java, jar = _tool()
    prod = producer(min_repeats)
    ledger.refuse_written(root, out, list(_paths(stage, prod)), f"CRISPR arrays {prod} of stage {stage}")
    tools = _tools(java, jar, min_repeats)
    stages = list(dict.fromkeys([stage, *([] if seq_stages is None else seq_stages)]))
    scratch = _mkscratch("biobox-crispr-", tmp)
    try:
        if genomes is None:
            gi = _genome_input_files(root, stage)
            if not gi:
                raise FileNotFoundError(f"stage {stage}: no genome_input")
            contigs = _distinct(_range_rows(gi, ["contig_uid", "is_circular", "genome_uid"]))
        else:
            contigs = _distinct(iter(sorted({(cu, cu in set(g.circular), ids.genome_uid(list(g.contig_uids)))
                                             for g in genomes for cu in g.contig_uids})))
        sc, skipped = _scan(root, stage, contigs, stages, cpus, scratch, batch_bases, java, jar, min_repeats)
        rejected = _publish(out, stage, prod, sc, scratch, tools, max_file_bytes)
        return {**sc.stats, "producer": prod, "rejected": rejected, "minced_args": tools["minced_args"],
                "java": tools["java"], "feeders": sc.feeders,
                "skipped_contigs": [skipped_entry(cu, s) for cu, s in sorted({**skipped, **sc.shared}.items())]}
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


def _sql_path(p: Path) -> str:
    return "'" + str(p).replace("'", "''") + "'"


def _publish(out: Path, stage: str, prod: str, sc: _Scan, scratch: Path, tools: dict[str, str],
             max_file_bytes: int) -> int:
    """Sort the scratch rows into the producer's `feature` and `l1_crispr` files and write the ledger: per contig
    searched, arrays in, kept and rejected (longer than a circular contig); a contig owned by another stage (DEC-26)
    has one row, reason `owned_by:<stage>`, counts 0; one in several genomes of the stage (DEC-27) has a row, reason
    `owned_by:<stage>/<genome_uid>`, after its `ok` row and with its counts. Returns the arrays rejected."""
    feat_dir, el_dir, _ = _paths(stage, prod)
    con = duckdb.connect(config={"threads": 1, "memory_limit": io.duck_memory_limit(DUCK_MEMORY_LIMIT),
                                 "temp_directory": str(scratch / "duckdb"), "preserve_insertion_order": True})
    try:
        con.execute(f"CREATE VIEW arrays AS SELECT DISTINCT * FROM read_parquet({_sql_path(sc.paths['arrays'])})")
        con.execute(f"CREATE VIEW elements AS SELECT DISTINCT * FROM read_parquet({_sql_path(sc.paths['elements'])})")
        con.execute("CREATE VIEW contigs AS SELECT contig_uid, sum(n_in) AS n_in, sum(n_rejected) AS n_rejected, "
                    f"max(reason) AS reason FROM read_parquet({_sql_files([sc.paths['contigs']])}) GROUP BY contig_uid")
        spec = table("feature")
        io.write_parts(io.duck_batches(
            con, f'SELECT feature_uid, contig_uid, start, "end", strand, {KIND_CRISPR}::UTINYINT AS kind FROM arrays '
                 'ORDER BY contig_uid, start, "end", strand', spec),
            spec, out / feat_dir, EST_FEATURE_ROW, max_file_bytes)
        spec = table("l1_crispr")
        cols = ", ".join(f'"{c}"' for c in spec.schema.names)
        io.write_parts(io.duck_batches(
            con, f"SELECT {cols} FROM elements ORDER BY contig_uid, feature_uid, ordinal", spec),
            spec, out / el_dir, EST_ELEMENT_ROW, max_file_bytes)
        rejected = con.execute("SELECT coalesce(sum(n_rejected), 0) FROM contigs").fetchall()[0][0]

        def ledger_rows() -> Iterator[dict]:
            reader = con.sql("SELECT contig_uid, n_in, n_rejected, reason FROM contigs ORDER BY contig_uid"
                             ).to_arrow_reader(io.ROW_GROUP_ROWS)
            try:
                for b in reader:
                    for cu, n, rej, why in zip(*(b.column(i).to_pylist() for i in range(4))):
                        if why is not None and OWNER_SEP not in why.removeprefix(SKIP_REASON):
                            yield ledger.row(cu, "contig", 0, 0, reason=why, tools=tools)  # another stage's
                            continue
                        kept = n - rej
                        if rej:
                            yield ledger.row(cu, "contig", n, kept, n_rejected=rej, reason=REJECT_CIRCLE, tools=tools)
                        yield ledger.row(cu, "contig", n, kept, tools=tools)
                        if why is not None:  # searched once for the genome that owns it (DEC-27); its reason
                            # sorts after `ok` and repeats the contig's counts (L-01)
                            yield ledger.row(cu, "contig", n, kept, reason=why, tools=tools)
            finally:
                reader.close()

        ledger.write(out, stage, f"crispr-{prod}", ledger_rows())
        return int(rejected)
    finally:
        con.close()


# --- card E-15: two-repeat arrays beside Cas genes (module docstring) ------------------------------------------------

_LIBRARY_VERSION_RE = re.compile(r"[A-Za-z0-9_.]+")
_PFAM_RE = re.compile(r"PF\d{5}")


def cas_families(name: str = CAS_SET) -> dict[str, str]:
    """accession -> role of the frozen Cas family list `name` (`CAS_FAMILY_DIR/<name>.tsv`, module docstring).
    FileNotFoundError for a name that is not a frozen list; ValueError when the file's sha256 is not the frozen one
    (`CAS_FAMILY_SETS`) or a line is not `PFxxxxx<TAB>role`."""
    want = CAS_FAMILY_SETS.get(name)
    path = CAS_FAMILY_DIR / f"{name}.tsv"
    if want is None or not path.is_file():
        raise FileNotFoundError(f"Cas family list {name!r}: not one of the frozen lists {sorted(CAS_FAMILY_SETS)} "
                                f"in {CAS_FAMILY_DIR}")
    have = ids.sha256_file(path).hex()
    if have != want:
        raise ValueError(f"{path}: sha256 {have} is not the frozen list's {want}; a frozen list is never changed, "
                         "another list is a new file, a new name and so a new producer")
    out: dict[str, str] = {}
    for k, line in enumerate(path.read_text().splitlines(), 1):
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) != 2 or not _PFAM_RE.fullmatch(f[0]) or not f[1] or f[0] in out:
            raise ValueError(f"{path} line {k}: not `PFxxxxx<TAB>role`, or an accession given twice: {line!r}")
        out[f[0]] = f[1]
    return out


def _check_library_version(v) -> str:
    if not isinstance(v, str) or not _LIBRARY_VERSION_RE.fullmatch(v):
        raise ValueError(f"library version {v!r}: give the {CAS_LIBRARY} library's version as its domain scan names "
                         "it (38.2 for library=pfam-38.2): letters, digits, '.' and '_' only")
    return v


def near_cas_tag(library_version: str, cas_set: str = CAS_SET) -> str:
    """The tail of the filtered producer's name: `<FILTER_TAG>-<family list without hyphens>-pfam-<version>`."""
    return f"{FILTER_TAG}-{cas_set.replace('-', '')}-{CAS_LIBRARY}-{_check_library_version(library_version)}"


def near_cas_producer(library_version: str) -> str:
    """`minced-<version>-<param_tag(2)>-<near_cas_tag(library_version)>` (module docstring)."""
    return f"{producer(NEAR_CAS_MIN_REPEATS)}-{near_cas_tag(library_version)}"


def _near_cas_inputs(root: Path, stage: str, gene_call_version: str, library_version: str) -> dict[str, list[Path]]:
    """The files the filter reads, from the root: the default producer's `feature` files of the stage, the stage's
    gene calls (`feature_protein`) and its domain scan of `pfam-<version>`. FileNotFoundError naming the first that
    is missing."""
    lib = f"{CAS_LIBRARY}-{library_version}"
    want = (("default", Path(root) / f"l1/feature/producer={producer()}/stage={stage}",
             f"the default producer's arrays ({producer()}): run `bio-box stage crispr` without --near-cas first"),
            ("genes", Path(root) / table("feature_protein").location / f"gene_call_version={gene_call_version}"
             / f"stage={stage}", f"the gene calls ({gene_call_version})"),
            ("domains", Path(root) / table("l1_domains").location / f"library={lib}" / f"stage={stage}",
             f"the domain scan of library {lib}: run `bio-box stage domains` first"))
    out = {}
    for key, d, what in want:
        files = io.part_files(d)
        if not files:
            raise FileNotFoundError(f"stage {stage}: {what} not found ({d})")
        out[key] = files
    return out


def run_near_cas(root: Path, stage: str, cpus: int, *, library_version: str,
                 gene_call_version: str = GENE_CALL_VERSION, genomes: Iterable[GenomeInput] | None = None, tmp=None,
                 out: Path | None = None, seq_stages: list[str] | None = None, batch_bases: int = BATCH_BASES,
                 max_file_bytes: int = layout.MAX_FILE_BYTES, report: dict | None = None) -> dict:
    """The second CRISPR producer (card E-15, DEC-40; module docstring): MinCED at 2 repeats on the stage's contigs,
    calls kept only when they overlap no array of the default producer, lie within `CAS_BP` bases of a Cas gene of
    the stage's `pfam-<library_version>` scan and lie not wholly inside a called gene; written as `feature` and
    `l1_crispr` rows under the producer `near_cas_producer(library_version)`, with its ledger.

    The arguments are `run`'s, and: `library_version`, the Pfam scan's version (its partition `library=pfam-<v>`);
    `gene_call_version`, the gene calls read; `report`, when given, gets `scans`: the Parquet scans of the filter's
    three reads (`catalog.profile_query`). Inputs are read from `root` and must exist there (the default producer's
    files, the gene calls, the domain scan); every output goes under `out`. Refuses before reading a sequence when one
    of the producer's partitions of this stage already holds a file in `root` or `out`, or an input is missing."""
    root = Path(root)
    out = root if out is None else Path(out)
    _check_args(cpus, batch_bases)
    _check_library_version(library_version)
    ledger.check_scratch(tmp, root, out)
    families = cas_families()
    java, jar = _tool()
    prod = near_cas_producer(library_version)
    ledger.refuse_written(root, out, list(_paths(stage, prod)), f"CRISPR arrays {prod} of stage {stage}")
    inputs = _near_cas_inputs(root, stage, gene_call_version, library_version)
    lib = f"{CAS_LIBRARY}-{library_version}"
    tools = {**_tools(java, jar, NEAR_CAS_MIN_REPEATS), "gene_call_version": gene_call_version, "domain_library": lib,
             "cas_families": CAS_SET, "cas_filter": FILTER_TAG, "overlap_producer": producer()}
    stages = list(dict.fromkeys([stage, *([] if seq_stages is None else seq_stages)]))
    scratch = _mkscratch("biobox-crispr-", tmp)
    try:
        if genomes is None:
            gi = _genome_input_files(root, stage)
            if not gi:
                raise FileNotFoundError(f"stage {stage}: no genome_input")
            contigs = _distinct(_range_rows(gi, ["contig_uid", "is_circular", "genome_uid"]))
        else:
            contigs = _distinct(iter(sorted({(cu, cu in set(g.circular), ids.genome_uid(list(g.contig_uids)))
                                             for g in genomes for cu in g.contig_uids})))
        sc, skipped = _scan(root, stage, contigs, stages, cpus, scratch, batch_bases, java, jar,
                            NEAR_CAS_MIN_REPEATS, topology=True)
        counts, scans = _publish_near_cas(out, stage, prod, sc, scratch, tools, max_file_bytes, inputs, families)
        if report is not None:
            report["scans"] = scans
        return {**sc.stats, "producer": prod, "kept": counts["ok"], "rejected": counts[REJECT_CIRCLE],
                "feeders": sc.feeders,
                "rejected_by_reason": {r: counts[r] for r in NEAR_CAS_REASONS}, "minced_args": tools["minced_args"],
                "java": tools["java"], "gene_call_version": gene_call_version, "domain_library": lib,
                "cas_families": CAS_SET, "overlap_producer": producer(),
                "skipped_contigs": [skipped_entry(cu, s) for cu, s in sorted({**skipped, **sc.shared}.items())]}
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


def _parquet(files: list[Path]) -> str:
    """A read of explicit files (AGENTS §3.9), no partition key taken from a path."""
    return f"read_parquet({_sql_files(files)}, hive_partitioning = false)"


def _publish_near_cas(out: Path, stage: str, prod: str, sc: _Scan, scratch: Path, tools: dict[str, str],
                      max_file_bytes: int, inputs: dict[str, list[Path]], families: dict[str, str]
                      ) -> tuple[dict[str, int], list[dict]]:
    """Apply rules (a) to (c) to the scan's calls, write the kept ones as the producer's `feature` and `l1_crispr`
    files and the ledger: per contig searched, calls in, kept, and one row per reason with its rejected calls (a contig
    another stage owns: one row, its reason, counts 0; one in several genomes of the stage: also its `owned_by` row,
    as the default producer's). Returns (calls per verdict over the stage, the profiled scans of the three reads)."""
    from biobox import catalog  # heavy; only this producer needs it here

    feat_dir, el_dir, _ = _paths(stage, prod)
    con = duckdb.connect(config={"threads": 1, "memory_limit": io.duck_memory_limit(DUCK_MEMORY_LIMIT),
                                 "temp_directory": str(scratch / "duckdb"), "preserve_insertion_order": True})
    scans: list[dict] = []
    try:
        con.execute(f"CREATE VIEW arrays AS SELECT DISTINCT * FROM read_parquet({_sql_path(sc.paths['arrays'])})")
        con.execute(f"CREATE VIEW elements AS SELECT DISTINCT * FROM read_parquet({_sql_path(sc.paths['elements'])})")
        con.execute("CREATE VIEW contigs AS SELECT contig_uid, sum(n_in) AS n_in, sum(n_rejected) AS n_rejected, "
                    f"max(reason) AS reason FROM read_parquet({_sql_files([sc.paths['contigs']])}) GROUP BY contig_uid")
        con.execute("CREATE TEMP TABLE shifts AS SELECT * FROM (VALUES (-1), (0), (1)) k(s)")
        # the calls, with their contig's length and topology (on a circle the rules are read at shifts -n, 0, +n)
        con.execute('CREATE TEMP TABLE cand AS SELECT a.feature_uid, a.contig_uid, a.start, a."end", '
                    "t.contig_len AS n, t.is_circular AS circ FROM arrays a JOIN (SELECT DISTINCT * FROM "
                    f"read_parquet({_sql_path(sc.paths['topology'])})) t USING (contig_uid)")
        con.execute("CREATE TEMP TABLE cc AS SELECT DISTINCT contig_uid FROM cand ORDER BY contig_uid")
        catalog.set_join_key_filter(con, max(catalog.row_groups_of(fs) for fs in inputs.values()))

        def read(name: str, sql: str) -> None:
            prof = catalog.profile_query(con, sql, profile_dir=scratch)
            scans.extend({"table": name, **s} for s in prof["scans"] if s["files"])

        read("feature", f'CREATE TEMP TABLE d3 AS SELECT contig_uid, start, "end" FROM {_parquet(inputs["default"])} '
                        "WHERE contig_uid IN (SELECT contig_uid FROM cc)")
        read("feature_protein", f'CREATE TEMP TABLE g AS SELECT contig_uid, start, "end", protein_uid FROM '
                                f'{_parquet(inputs["genes"])} WHERE contig_uid IN (SELECT contig_uid FROM cc)')
        # every (call, gene, shift) within CAS_BP bases: the genes rules (b) and (c) can need (a gene a call lies
        # wholly inside is at gap 0), with the gene's span at that shift
        con.execute(f"""CREATE TEMP TABLE gnear AS
            SELECT c.feature_uid, c.start AS s, c."end" AS e, g.protein_uid,
                   g.start + k.s * c.n AS gs, g."end" + k.s * c.n AS ge
            FROM cand c JOIN g ON g.contig_uid = c.contig_uid JOIN shifts k ON k.s = 0 OR c.circ
            WHERE greatest(g.start + k.s * c.n - c."end", c.start - (g."end" + k.s * c.n)) <= {CAS_BP}""")
        con.execute("CREATE TEMP TABLE pk AS SELECT DISTINCT protein_uid FROM gnear ORDER BY protein_uid")
        fams = ", ".join(f"'{pf}'" for pf in sorted(families))  # PFxxxxx only (cas_families checks each)
        read("l1_domains", f"CREATE TEMP TABLE cas AS SELECT DISTINCT protein_uid FROM {_parquet(inputs['domains'])} "
                           "WHERE protein_uid IN (SELECT protein_uid FROM pk) "
                           f"AND split_part(model_acc, '.', 1) IN ({fams})")
        con.execute(f"""CREATE TEMP TABLE cls AS
            WITH ov AS (SELECT DISTINCT c.feature_uid FROM cand c JOIN d3 ON d3.contig_uid = c.contig_uid
                        JOIN shifts k ON k.s = 0 OR c.circ
                        WHERE d3.start + k.s * c.n < c."end" AND c.start < d3."end" + k.s * c.n),
                 near AS (SELECT DISTINCT feature_uid FROM gnear WHERE protein_uid IN (SELECT protein_uid FROM cas)),
                 ins AS (SELECT DISTINCT feature_uid FROM gnear WHERE gs <= s AND e <= ge)
            SELECT c.feature_uid, c.contig_uid,
                   CASE WHEN ov.feature_uid IS NOT NULL THEN '{REJECT_OVERLAP}'
                        WHEN near.feature_uid IS NULL THEN '{REJECT_FAR}'
                        WHEN ins.feature_uid IS NOT NULL THEN '{REJECT_INSIDE}' ELSE 'ok' END AS verdict
            FROM cand c LEFT JOIN ov ON ov.feature_uid = c.feature_uid
            LEFT JOIN near ON near.feature_uid = c.feature_uid LEFT JOIN ins ON ins.feature_uid = c.feature_uid""")
        n_cls, n_arrays = con.execute("SELECT (SELECT count(*) FROM cls), (SELECT count(*) FROM arrays)").fetchall()[0]
        if n_cls != n_arrays:
            raise RuntimeError(f"{n_arrays} calls but {n_cls} classified: a call's contig has no length")
        keep = "(SELECT feature_uid FROM cls WHERE verdict = 'ok')"
        spec = table("feature")
        io.write_parts(io.duck_batches(
            con, f'SELECT feature_uid, contig_uid, start, "end", strand, {KIND_CRISPR}::UTINYINT AS kind FROM arrays '
                 f'WHERE feature_uid IN {keep} ORDER BY contig_uid, start, "end", strand', spec),
            spec, out / feat_dir, EST_FEATURE_ROW, max_file_bytes)
        spec = table("l1_crispr")
        cols = ", ".join(f'"{c}"' for c in spec.schema.names)
        io.write_parts(io.duck_batches(
            con, f"SELECT {cols} FROM elements WHERE feature_uid IN {keep} ORDER BY contig_uid, feature_uid, ordinal",
            spec), spec, out / el_dir, EST_ELEMENT_ROW, max_file_bytes)
        verdicts = ("ok", REJECT_OVERLAP, REJECT_FAR, REJECT_INSIDE)
        con.execute("CREATE TEMP TABLE per AS SELECT contig_uid, "
                    + ", ".join(f"count(*) FILTER (WHERE verdict = '{v}') AS \"{v}\"" for v in verdicts)
                    + " FROM cls GROUP BY contig_uid")
        totals = dict(zip(verdicts, con.execute(
            "SELECT " + ", ".join(f'coalesce(sum("{v}"), 0)' for v in verdicts) + " FROM per").fetchall()[0]))
        totals[REJECT_CIRCLE] = con.execute("SELECT coalesce(sum(n_rejected), 0) FROM contigs").fetchall()[0][0]

        def ledger_rows() -> Iterator[dict]:
            sel = ", ".join(f'coalesce(p."{v}", 0)' for v in verdicts)
            reader = con.sql(f"SELECT c.contig_uid, c.n_in, c.n_rejected, c.reason, {sel} FROM contigs c "
                             "LEFT JOIN per p USING (contig_uid) ORDER BY c.contig_uid"
                             ).to_arrow_reader(io.ROW_GROUP_ROWS)
            try:
                for b in reader:
                    for cu, n, circle, why, ok, ov, far, ins in zip(*(b.column(i).to_pylist() for i in range(8))):
                        if why is not None and OWNER_SEP not in why.removeprefix(SKIP_REASON):
                            yield ledger.row(cu, "contig", 0, 0, reason=why, tools=tools)  # another stage's
                            continue
                        if n != ok + circle + ov + far + ins:
                            raise RuntimeError(f"contig {cu.hex()}: {n} calls in, {ok} kept and "
                                               f"{circle + ov + far + ins} rejected")
                        rows = [ledger.row(cu, "contig", n, ok, n_rejected=k, reason=r, tools=tools)
                                for r, k in ((REJECT_CIRCLE, circle), (REJECT_OVERLAP, ov), (REJECT_FAR, far),
                                             (REJECT_INSIDE, ins)) if k]
                        rows.append(ledger.row(cu, "contig", n, ok, tools=tools))
                        if why is not None:  # searched once for the genome that owns it (DEC-27)
                            rows.append(ledger.row(cu, "contig", n, ok, reason=why, tools=tools))
                        yield from sorted(rows, key=lambda r: r["reason_code"])
            finally:
                reader.close()

        ledger.write(out, stage, f"crispr-{prod}", ledger_rows())
        return {k: int(v) for k, v in totals.items()}, scans
    finally:
        con.close()
