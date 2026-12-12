"""Profile search rounds and the iteration controller (operations O-SEARCH, O-ITER; SEARCH_PLAN §4.1, SD-10).

Every round is an `hmmsearch` of one profile against the whole target at the fixed search
space (Z_prot = domZ = 1e8). Round 1 searches with the seed: an HMM as given (from a pack
library or a user's file), or a profile built from a sequence (what phmmer and the first round
of jackhmmer do), from an MSA, or from unaligned seed sequences (`build_from_sequences`).

The target is never held whole (card W-19): a search reads it from the pack's shards one block of
`BLOCK_RESIDUES` residues at a time (`stream_target`), each block searched across the run's threads while the next
one is read by a thread of its own (card W-21: two blocks in memory, never more), and keeps only the hits (and, for a round that builds a next profile, its hits' sequences). At the fixed Z a
target's scores and E-values do not depend on what it is searched with, so this is one search of the target.

A pass over a target read from a pack's shards (card B-100) runs its shards in several processes when the target is
large (`PARALLEL_MIN_BYTES`) and the search has the cpus (`pass_layout`): each process reads one shard at a time with
its own reader thread and searches its blocks with a few threads, and the caller takes their hits shard by shard in
pack order, so the hits, their order and the kept sequences are those of one process reading every shard. One reader
thread per process held a search to about one CPU of reading whatever its threads (`20–24 M` residues/s at `17` or
`35` threads, *measured*, OCI, 2026-12-11; `planning/measurements/2026-12-11_b100_example_search_threads.md`).

The negative control (MR-09: a composition-preserving shuffle of the seed, `control_profile`) is built from the seed
alone, so round 1 searches it beside its own profile in the same pass (card W-53: `search_together`, one
`pyhmmer.hmmsearch([hmm, control], block)` per block): each profile's hits are those of a search of its own, and the
target is read once for both, where a pass of its own for the control doubled the reading (card W-52).

Per round k:

  1. Keep targets whose sequence bitscore is >= `inclusion_bits`; for each, every domain
     with bitscore >= `domain_bits`, and always its best domain.
  2. Curation, as labels with reasons (never numbers): `query_coverage` when the best
     domain covers less than `min_query_coverage` of the profile; `partial` under the
     `exclude` policy. Dropped targets are logged and never enter the next profile.
  3. From round 2, checks on the targets new in this round:
       drift_alarm   a library family not on the seed takes more than `alarm_fraction` of
                     at least `alarm_min` new targets (stored library hits, l1_domains)
       context_lost  fewer than `context_retention` of the new targets have a neighbor
                     family seen around the round-1 targets
     Either reverts: round k is logged with label `drop`, and round k-1 is final.
  4. `no_new_reps` stops when a round adds no target; `iterations.max` bounds the rounds.
  5. The next profile is built from the kept domain envelopes only (aligned to this round's
     profile with hmmalign, trimmed to match states), plus the seed sequence, so a fused
     partner domain never enters the alignment.

At S0 there are no NR50 representatives, so "new representatives" are new targets.
"""

from __future__ import annotations

import contextlib
import io
import json
import math
import os
import queue
import random
import re
import threading
import time
import traceback
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Iterator

import pyhmmer
from pyhmmer.plan7 import Background, Builder, TraceAligner

from biobox.l1.domains import DOM_Z, Z_PROT, iter_hmms

AMINO = pyhmmer.easel.Alphabet.amino()
# residues per block of a target read from the pack (card W-19): about 100 to 150 MB of digitized sequences with
# their Easel records, for proteins of about 300 aa (estimate); a search holds two blocks at a time: the one it
# searches and the one read ahead (card W-21)
BLOCK_RESIDUES = 2**25
BUILDER_SEED = 42
FALLBACK_FAMILY_BITS = 25.0  # family calls on the seed for models without GA cutoffs

# Card B-100: how a pass over a pack's shards is split over processes. "t1": cpus // 2 processes of one search thread
# (each with its reader: two threads a process); "t2": cpus // 3 processes of two. Fewer than two processes is the
# one-process pass with every thread. The default is the faster of the two in the card's note.
PASS_LAYOUTS = ("t1", "t2")
PASS_LAYOUT = "t1"
# Below this many bytes of shards a pass stays in one process: starting the processes (about a second each, *estimate*)
# would cost more than they save. Real packs' shards are about 1.2 GB each (*measured*, `r26.12.1`, the note).
PARALLEL_MIN_BYTES = 64 << 20
PARALLEL_MIN_BYTES_VAR = "BIOBOX_SEARCH_PARALLEL_MIN_BYTES"  # test hook: overrides PARALLEL_MIN_BYTES in a worker
PASS_LOG_VAR = "BIOBOX_SEARCH_PASS_LOG"  # test hook: each pass's layout appended as a JSON line to this file
EXIT_ORPHAN = 87  # a search process whose caller died (as worker.EXIT_ORPHAN)


def pass_layout(n_shards: int, cpus: int, layout: str | None = None) -> tuple[int, int]:
    """(processes, search threads in each) for a pass over `n_shards` shards with `cpus` threads, by rule `layout`
    (default `PASS_LAYOUT`). At most one process a shard; fewer than two processes is (1, cpus): today's pass."""
    layout = layout or PASS_LAYOUT
    cpus, n = max(1, int(cpus)), max(0, int(n_shards))
    if layout == "t1":
        k, t = min(n, cpus // 2), 1
    elif layout == "t2":
        k, t = min(n, cpus // 3), 2
    else:
        raise ValueError(f"unknown pass layout {layout!r} (one of {', '.join(PASS_LAYOUTS)})")
    return (k, t) if k >= 2 else (1, cpus)


@dataclass
class Target:
    """What a search reads: `size` sequences, given as blocks of digitized sequences, read afresh by each call of
    `blocks()` (one pass over the target); `seqs` holds the text of the sequences a search kept
    (`search(keep_sequences=True)`: the hits of a round that builds the next profile), or all of them for a target
    loaded whole (`load_target`). `blocks_read` counts the blocks of the last pass, `passes` the passes begun."""
    kind: str  # protein | dark_orf
    size: int
    _blocks: Callable[[], Iterator[pyhmmer.easel.DigitalSequenceBlock]]
    seqs: dict[bytes, str] = field(default_factory=dict)
    blocks_read: int = 0
    passes: int = 0
    # a target read from a pack's shards (`stream_target`): the shards and the block size, for a pass over them in
    # several processes (card B-100); None for a target held in memory
    paths: list | None = None
    block_residues: int | None = None
    # each pass's layout: {"processes", "threads", "pids"} and, over several processes, "shard_pids" (B-100's tests)
    pass_log: list = field(default_factory=list)

    def blocks(self) -> Iterator[pyhmmer.easel.DigitalSequenceBlock]:
        """One pass over the target. The next block is read in a background thread while the caller searches the
        current one (`prefetch`, card W-21). A caller must drop each block before it asks for the next (it is not
        held here either), so at most two blocks are alive at once; close the generator to stop the reader."""
        self.passes += 1
        self.blocks_read = 0
        it = prefetch(self._blocks)
        try:
            while True:
                try:
                    box = [next(it)]  # a box, so that this frame holds no block while the caller has it
                except StopIteration:
                    return
                self.blocks_read += 1
                yield box.pop()
        finally:
            it.close()


def prefetch(make: Callable[[], Iterator], ahead: int = 2) -> Iterator:
    """The items of `make()`, read by a thread of its own (card W-21) so that whoever consumes them does not wait
    for the reading while it has an item to work on.

    Memory: at most `ahead` (two) items exist at once, counting the one the consumer works on, provided the
    consumer drops an item before it asks for the next. The reader takes a permit before it reads an item, and the
    permit comes back when the consumer asks for the item after it, so the reader is one item ahead and never more.

    An exception in the reader is raised in the consumer, at the place of the item it failed on, after the items
    before it. Closing the generator (or a consumer that raises, whose generator is closed) stops the reader: it
    wakes, closes the source iterator in its own thread and ends; `close` waits for it."""
    items: queue.Queue = queue.Queue()
    permits = threading.Semaphore(ahead)
    stop = threading.Event()
    done = object()

    def read() -> None:
        src = None
        try:
            src = make()
            while True:
                permits.acquire()
                if stop.is_set():
                    return
                try:
                    item = next(src)
                except StopIteration:
                    items.put((done, None))
                    return
                items.put((None, item))
                del item
        except BaseException as e:  # surfaced in the consumer
            items.put((e, None))
        finally:
            if src is not None and hasattr(src, "close"):
                with contextlib.suppress(Exception):
                    src.close()

    reader = threading.Thread(target=read, name="biobox-prefetch", daemon=True)
    reader.start()
    first = True
    try:
        while True:
            if not first:
                permits.release()  # the consumer is done with the item before this one
            first = False
            while True:
                try:
                    tag, item = items.get(timeout=1.0)
                    break
                except queue.Empty:
                    if not reader.is_alive() and items.empty():
                        raise RuntimeError("the target reader ended without a result")
            if tag is done:
                return
            if tag is not None:
                raise tag
            box = [item]
            del item
            yield box.pop()
    finally:
        stop.set()
        permits.release(ahead + 1)
        reader.join()


def load_target(kind: str, records: Iterator[tuple[str, str]]) -> Target:
    """A small target held whole, in one block (tests and small inputs; a search reads a pack's shards with
    `stream_target`)."""
    seqs = {bytes.fromhex(n): s for n, s in records}
    uids = sorted(seqs)
    block = pyhmmer.easel.TextSequenceBlock(
        pyhmmer.easel.TextSequence(name=u.hex().encode(), sequence=seqs[u]) for u in uids).digitize(AMINO)
    return Target(kind, len(uids), lambda: iter([block]), seqs)


def stream_target(kind: str, paths: list, size: int, block_residues: int | None = None) -> Target:
    """A target read from its pack shards (`paths`, in pack order) a block of about `block_residues` residues
    (default `BLOCK_RESIDUES`) at a time, never held whole (card W-19); `size` is its number of sequences (the pack
    manifest's `n_seq`: a searchable target holds each name once). A block is searched by pyhmmer across the
    search's threads, and at the fixed Z (`Z_PROT`, `DOM_Z`) a sequence's scores and E-values do not depend on the
    other sequences searched with it, so the hits are those of one search of the whole target."""
    from biobox.search import fastz

    n = int(block_residues or BLOCK_RESIDUES)

    def blocks():
        for p in paths:
            yield from fastz.blocks(p, AMINO, n)

    return Target(kind, size, blocks, paths=list(paths), block_residues=n)


def text(x) -> str:
    """pyhmmer names and accessions as str (0.12 returns str, earlier releases bytes)."""
    return x.decode() if isinstance(x, bytes) else (x or "")


def _digital(name: str, seq: str) -> pyhmmer.easel.DigitalSequence:
    return pyhmmer.easel.TextSequence(name=name.encode(), sequence=seq).digitize(AMINO)


def _hmm_text(hmm) -> bytes:
    buf = io.BytesIO()
    hmm.write(buf)
    # HMMER writes the build time (DATE) and command line (COM, naming the worker's job.json path; card W-55);
    # drop both header tags (never the COMPO score line) so a profile's bytes depend only on its content
    return b"".join(
        l for l in buf.getvalue().splitlines(keepends=True) if l.split(None, 1)[:1] not in ([b"DATE"], [b"COM"])
    )


def _msa_text(msa) -> bytes:
    buf = io.BytesIO()
    (msa.textize() if hasattr(msa, "textize") else msa).write(buf, "stockholm")
    return buf.getvalue()


def build_from_sequence(name: str, seq: str):
    hmm, _, _ = Builder(AMINO, seed=BUILDER_SEED).build(_digital(name, seq), Background(AMINO))
    hmm.name = name.encode()
    return hmm


def build_from_msa(name: str, msa):
    msa.name = name.encode()
    hmm, _, _ = Builder(AMINO, seed=BUILDER_SEED).build_msa(msa, Background(AMINO))
    hmm.name = name.encode()
    return hmm


def build_from_sequences(name: str, records: list[tuple[str, str]]):
    """A profile from unaligned seeds, as hmmalign + hmmbuild would make it with no multiple aligner:
    a single-sequence profile of the first seed, every seed aligned to it (trimmed to the model's
    match states) and the profile built from that alignment. Returns (profile, alignment)."""
    first = build_from_sequence(f"{name}_first", records[0][1])
    block = pyhmmer.easel.DigitalSequenceBlock(AMINO, [_digital(n, s) for n, s in records])
    msa = pyhmmer.hmmer.hmmalign(first, block, trim=True, digitize=True, cpus=1)
    return build_from_msa(name, msa), msa


def read_msa(path) -> pyhmmer.easel.DigitalMSA:
    with pyhmmer.easel.MSAFile(str(path), digital=True, alphabet=AMINO) as fh:
        return fh.read()


def _model_keys(hmm) -> set[str]:
    acc = text(hmm.accession)
    return {k for k in (acc, acc.split(".")[0], text(hmm.name)) if k}


def read_hmm_file(data: bytes, model: str | None = None):
    """The one HMMER3 profile in a user's file, or the one `model` names (name or accession, with or
    without version). ValueError says why when the file holds none, several, or a non-protein one."""
    try:
        with pyhmmer.plan7.HMMFile(io.BytesIO(data)) as fh:
            hmms = list(fh)
    except (ValueError, EOFError, OSError, RuntimeError) as e:
        raise ValueError(f"not an HMMER3 profile file ({e})") from None
    if not hmms:
        raise ValueError("not an HMMER3 profile file (no model in it)")
    names = [text(h.accession) or text(h.name) for h in hmms]
    if model is None:
        if len(hmms) > 1:
            raise ValueError(f"{len(hmms)} models in the file ({', '.join(names[:5])}"
                             f"{', ...' if len(names) > 5 else ''}); name one with `model:` (name or accession)")
        hmm = hmms[0]
    else:
        match = [h for h in hmms if model in _model_keys(h)]
        if not match:
            raise ValueError(f"no model {model!r} in the file (it holds {', '.join(names[:5])}"
                             f"{', ...' if len(names) > 5 else ''})")
        if len(match) > 1:
            raise ValueError(f"model {model!r} names {len(match)} models in the file; give a unique accession")
        hmm = match[0]
    if not hmm.alphabet.is_amino():
        raise ValueError(f"model {text(hmm.name)} is not an amino-acid profile; protein targets need an "
                         "amino-acid profile")
    return hmm


_NUCLEOTIDE = set("ACGTUN")


def read_seed_fasta(data: bytes) -> list[tuple[str, str]]:
    """(name, sequence) of a protein FASTA of seeds, in file order; ValueError says why it is unusable:
    fewer than 2 sequences, a duplicate name, an empty sequence, a character outside A-Z, or only
    nucleotide letters."""
    try:
        with pyhmmer.easel.SequenceFile(io.BytesIO(data), format="fasta") as fh:
            recs = [(text(s.name), s.sequence) for s in fh]
    except (ValueError, EOFError, OSError, RuntimeError) as e:
        raise ValueError(f"not a FASTA file ({e})") from None
    if len(recs) < 2:
        raise ValueError(f"{len(recs)} sequence(s); a profile from sequences needs at least 2 "
                         "(give one sequence as a `sequence` seed)")
    out, seen = [], set()
    for name, seq in recs:
        if name in seen:
            raise ValueError(f"duplicate sequence name {name!r}")
        seen.add(name)
        seq = re.sub(r"\s+", "", seq).upper().rstrip("*")
        if not seq:
            raise ValueError(f"sequence {name!r} is empty")
        if not re.fullmatch(r"[A-Z]+", seq):
            raise ValueError(f"sequence {name!r} has characters outside A-Z")
        out.append((name, seq))
    if set("".join(s for _, s in out)) <= _NUCLEOTIDE:
        raise ValueError("every sequence holds only nucleotide letters (ACGTUN); give protein sequences")
    return out


def find_model(paths: list, key: str):
    """A model by accession (with or without version) or name, from the pack's libraries."""
    for p in paths:
        # read each library to the end: leaving iter_hmms open while holding a model crashes pyhmmer
        for hmm in list(iter_hmms(p)):
            acc = text(hmm.accession)
            if key in (acc, acc.split(".")[0], text(hmm.name)):
                return hmm
    return None


def families_of(seq: str, model_paths: list, threads: int) -> set[str]:
    """Library families on one sequence, at each model's GA cutoff (25 bits without one)."""
    out = set()
    target = pyhmmer.easel.DigitalSequenceBlock(AMINO, [_digital("seed", seq)])
    for p in model_paths:
        for hits in pyhmmer.hmmsearch(list(iter_hmms(p)), target, cpus=threads, Z=Z_PROT, domZ=DOM_Z):
            q = hits.query
            ga = q.cutoffs.gathering if q.cutoffs.gathering_available() else None
            cut = ga[0] if ga else FALLBACK_FAMILY_BITS
            if any(h.score >= cut for h in hits):
                out.add(text(q.accession) or text(q.name))
    return out


def search(hmm, target: Target, inclusion_bits: float, domain_bits: float, threads: int, *,
           keep_sequences: bool = False) -> dict[bytes, dict]:
    """Included targets -> {seq_bitscore, seq_evalue_zref, domains: [...]} for one profile, one block of the
    target at a time (`Target.blocks`). With `keep_sequences`, the text of each included target's sequence is kept
    in `target.seqs` (for the next round's alignment), read from the block it was found in."""
    return search_together([hmm], target, inclusion_bits, domain_bits, threads, keep_sequences=keep_sequences)[0]


def search_together(hmms: list, target: Target, inclusion_bits: float, domain_bits: float, threads: int, *,
                    keep_sequences: bool = False, layout: str | None = None) -> list[dict[bytes, dict]]:
    """`search` of several profiles in one pass over the target (card W-53): each block is searched with all of them
    in one `pyhmmer.hmmsearch` call, and the i-th dict holds the hits of `hmms[i]`, as `search(hmms[i], ...)` gives
    them (at the fixed Z a sequence's scores do not depend on what else is searched; each profile runs in a pipeline
    of its own, cleared between queries, and is split over the threads alike). `keep_sequences` keeps the sequences
    of the first profile's hits only.

    A large target read from shards is searched in several processes (card B-100, `_search_shards`) when
    `pass_layout(shards, threads, layout)` gives more than one; the result is the same."""
    outs: list[dict[bytes, dict]] = [{} for _ in hmms]
    k, t = pass_layout(len(target.paths), threads, layout) if _parallel_target(target) else (1, threads)
    if k > 1:
        _search_shards(hmms, target, outs, inclusion_bits, domain_bits, k, t, keep_sequences)
        return outs
    _log_pass(target, {"processes": 1, "threads": threads, "pids": [os.getpid()]})
    with contextlib.closing(target.blocks()) as blocks:  # closing it stops the reader of a failed search
        for block in blocks:
            _search_block(hmms, block, target, outs, inclusion_bits, domain_bits, threads, keep_sequences)
            del block  # not held while the next one is asked for: two blocks at most (`Target.blocks`)
    return outs


def _search_block(hmms: list, block, target: Target, outs: list[dict], inclusion_bits: float, domain_bits: float,
                  threads: int, keep_sequences: bool) -> None:
    """One block against the profiles; the hits of `hmms[i]` into `outs[i]`. A function of its own so that nothing
    here (the hits of pyhmmer refer to the block) outlives the block.

    `parallel="targets"`: every profile is searched across the threads on the same slices of the block, one profile
    after the other, which is how pyhmmer searches a single profile on more than one thread anyway; without it two
    profiles on two threads would be searched one per thread instead. pyhmmer yields one TopHits per profile, in the
    order given."""
    found = []  # the first profile's hits in this block
    for q, hits in enumerate(pyhmmer.hmmsearch(list(hmms), block, cpus=threads, Z=Z_PROT, domZ=DOM_Z,
                                               T=inclusion_bits, incT=inclusion_bits, parallel="targets")):
        out = outs[q]
        for hit in hits:
            if hit.score < inclusion_bits:
                continue
            doms = sorted(hit.domains, key=lambda d: -d.score)
            keep = [d for i, d in enumerate(doms) if i == 0 or d.score >= domain_bits]
            uid = bytes.fromhex(text(hit.name))
            if q == 0:
                found.append(uid)
            out[uid] = {
                "seq_bitscore": hit.score, "seq_evalue_zref": hit.evalue,
                "domains": sorted(({"bitscore": d.score, "evalue_zref": d.i_evalue, "env_start": d.env_from - 1,
                                    "env_end": d.env_to, "ali_start": d.alignment.target_from - 1,
                                    "ali_end": d.alignment.target_to, "hmm_from": d.alignment.hmm_from - 1,
                                    "hmm_to": d.alignment.hmm_to} for d in keep), key=lambda d: d["env_start"]),
            }
    if keep_sequences:
        _keep(block, {u.hex() for u in found if u not in target.seqs}, target.seqs)


def _keep(block, names: set[str], seqs: dict[bytes, str]) -> None:
    """The text of the sequences of `block` named in `names`, into `seqs`."""
    if not names:
        return
    for s in block:
        n = text(s.name)
        if n in names:
            seqs[bytes.fromhex(n)] = s.textize().sequence


# --- card B-100: a pass over a pack's shards in several processes -------------------------------------------------

def _parallel_target(target: Target) -> bool:
    """Whether a pass over `target` may run in several processes: it is read from shards, and they hold at least
    `PARALLEL_MIN_BYTES` (the test hook `PARALLEL_MIN_BYTES_VAR` overrides it)."""
    if not target.paths or len(target.paths) < 2:
        return False
    floor = int(os.environ.get(PARALLEL_MIN_BYTES_VAR, PARALLEL_MIN_BYTES))
    return floor <= 0 or sum(Path(p).stat().st_size for p in target.paths) >= floor


def _log_pass(target: Target, rec: dict) -> None:
    target.pass_log.append(rec)
    path = os.environ.get(PASS_LOG_VAR)
    if path:
        with open(path, "a") as fh:
            fh.write(json.dumps(rec, sort_keys=True) + "\n")


@contextlib.contextmanager
def _thread_env(threads: int):
    """The thread variables (`worker.THREAD_VARS`) at `threads` while the search processes start, so that each
    process's pools are sized by its own threads, not by the caller's (a spawned process copies the environment)."""
    from biobox.search.worker import THREAD_VARS

    old = {v: os.environ.get(v) for v in THREAD_VARS}
    os.environ.update({v: str(threads) for v in THREAD_VARS})
    try:
        yield
    finally:
        for v, x in old.items():
            if x is None:
                os.environ.pop(v, None)
            else:
                os.environ[v] = x


def _search_shards(hmms: list, target: Target, outs: list[dict], inclusion_bits: float, domain_bits: float, k: int,
                   threads: int, keep_sequences: bool) -> None:
    """One pass over `target`'s shards in `k` processes of `threads` search threads each (card B-100).

    Each process (`_shard_process`, started by `spawn`: the caller has threads) is given one shard at a time and
    answers with that shard's hits, kept sequences and block count; the next shard goes to whichever process is free.
    Answers are taken into `outs`, `target.seqs` and `target.blocks_read` in shard order, as one process reading the
    shards in order would have them: a block never spans two shards, and at the fixed Z a hit does not depend on
    what else is searched. Memory: two blocks in each process, as in one (`Target.blocks`).

    An error in a process (an unreadable shard, a MemoryError) is raised here as itself, with a note naming the shard
    and its traceback; a process that ends without answering raises RuntimeError. Either way, and on any exception
    here, every process is ended before this returns; a process also ends when its caller dies."""
    import multiprocessing as mp
    from multiprocessing.connection import wait

    ctx = mp.get_context("spawn")
    paths = [str(p) for p in target.paths]
    br = int(target.block_residues or BLOCK_RESIDUES)
    target.passes += 1
    target.blocks_read = 0
    rec = {"processes": k, "threads": threads, "pids": [], "shard_pids": [None] * len(paths)}
    procs, conns = [], []
    try:
        with _thread_env(threads):
            for i in range(k):
                here, there = ctx.Pipe()
                p = ctx.Process(target=_shard_process, name=f"biobox-search-{i}", daemon=True,
                                args=(there, list(hmms), inclusion_bits, domain_bits, threads, br, keep_sequences,
                                      os.getpid()))
                p.start()
                there.close()
                procs.append(p)
                conns.append(here)
        rec["pids"] = [p.pid for p in procs]
        target.pass_log.append(rec)  # filled in as the shards are answered; the file's line is written at the end
        owner = {c: p for c, p in zip(conns, procs)}
        busy: dict = {}  # connection -> shard index
        done: dict[int, tuple] = {}
        todo = iter(range(len(paths)))
        nxt = 0

        def give(c) -> None:
            i = next(todo, None)
            if i is not None:
                c.send((i, paths[i]))
                busy[c] = i

        for c in conns:
            give(c)
        while busy:
            sentinels = {owner[c].sentinel: c for c in busy}
            for r in wait(list(busy) + list(sentinels)):
                c = sentinels.get(r, r)
                if c not in busy:
                    continue
                if not c.poll():
                    if owner[c].is_alive():
                        continue
                    raise RuntimeError(f"search process {owner[c].pid} ended (exit code {owner[c].exitcode}) "
                                       f"while searching {paths[busy[c]]}")
                try:
                    status, i, payload = c.recv()
                except EOFError:
                    raise RuntimeError(f"search process {owner[c].pid} ended (exit code {owner[c].exitcode}) "
                                       f"while searching {paths[busy[c]]}") from None
                del busy[c]
                if status != "ok":
                    raise payload
                done[i] = payload
                rec["shard_pids"][i] = owner[c].pid
                give(c)
                while nxt in done:
                    _merge_shard(done.pop(nxt), outs, target)
                    nxt += 1
        assert nxt == len(paths), (nxt, len(paths))
        for c in conns:
            c.send(None)
        for p in procs:
            p.join(timeout=60)
    finally:
        for p in procs:
            if p.is_alive():
                p.terminate()
        for p in procs:
            p.join()
        for c in conns:
            c.close()
        if os.environ.get(PASS_LOG_VAR):
            with open(os.environ[PASS_LOG_VAR], "a") as fh:
                fh.write(json.dumps(rec, sort_keys=True) + "\n")


def _merge_shard(payload: tuple, outs: list[dict], target: Target) -> None:
    """One shard's answer into the pass's results, as `_search_block` would have put it there, block by block."""
    shard_outs, seqs, blocks = payload
    for out, got in zip(outs, shard_outs):
        out.update(got)
    for u, s in seqs.items():
        if u not in target.seqs:
            target.seqs[u] = s
    target.blocks_read += blocks


def _shard_process(conn, hmms: list, inclusion_bits: float, domain_bits: float, threads: int, block_residues: int,
                   keep_sequences: bool, caller: int) -> None:
    """A search process of `_search_shards`: answers each (index, shard) it is sent with ("ok", index, (hits per
    profile, kept sequences, blocks)) or ("error", index, exception) and then stops; stops at None, when its caller
    closes the connection, or (`EXIT_ORPHAN`) when its caller dies."""
    import pyarrow as pa

    def watch() -> None:
        while True:
            time.sleep(0.5)
            if os.getppid() != caller:
                os._exit(EXIT_ORPHAN)

    threading.Thread(target=watch, name="biobox-search-watch", daemon=True).start()
    pa.set_cpu_count(threads)
    pa.set_io_thread_count(threads)
    while True:
        try:
            job = conn.recv()
        except (EOFError, OSError):
            return
        if job is None:
            return
        i, path = job
        try:
            conn.send(("ok", i, _search_shard(hmms, path, inclusion_bits, domain_bits, threads, block_residues,
                                              keep_sequences)))
        except BaseException as e:  # noqa: BLE001 - every error goes to the caller, as itself
            note = f"in search process {os.getpid()}, shard {path}:\n{traceback.format_exc()}"
            try:
                e.add_note(note)
                conn.send(("error", i, e))
            except BaseException:  # noqa: BLE001 - an exception that does not pickle
                conn.send(("error", i, RuntimeError(f"{type(e).__name__}: {e}\n{note}")))
            return


def _search_shard(hmms: list, path: str, inclusion_bits: float, domain_bits: float, threads: int,
                  block_residues: int, keep_sequences: bool) -> tuple[list[dict], dict[bytes, str], int]:
    """One shard searched as `search_together` searches a target: its blocks read ahead by a thread of their own."""
    from biobox.search import fastz

    shard = Target("shard", 0, lambda: fastz.blocks(Path(path), AMINO, block_residues))
    outs: list[dict[bytes, dict]] = [{} for _ in hmms]
    with contextlib.closing(shard.blocks()) as blocks:
        for block in blocks:
            _search_block(hmms, block, shard, outs, inclusion_bits, domain_bits, threads, keep_sequences)
            del block
    return outs, shard.seqs, shard.blocks_read


def tail_expectation(hmm, bits: float, size: int) -> float:
    """Expected number of chance targets scoring >= bits: size * P(S >= bits) from the profile's
    forward-score exponential tail (HMMER's tau, lambda)."""
    ep = hmm.evalue_parameters
    return size * min(1.0, math.exp(-ep.f_lambda * (bits - ep.f_tau)))


@dataclass
class Settings:
    inclusion_bits: float
    domain_bits: float
    max_rounds: int
    stop: tuple[str, ...]
    min_query_coverage: float = 0.0
    alarm_fraction: float = 0.5
    alarm_min: int = 3
    context_retention: float = 0.5
    partial_policy: str = "flag"
    cpus: int = 1


@dataclass
class Round:
    k: int
    hmm_text: bytes
    msa_text: bytes | None
    n_seq: int
    n_eff: float | None
    hits: dict[bytes, dict]
    labels: dict[bytes, tuple[str, str | None]]
    new: list[bytes]
    checks: dict = field(default_factory=dict)
    control_hits: dict[bytes, dict] | None = None  # round 1 with a control: the control profile's hits (card W-53)


def _label(uid: bytes, hit: dict, model_len: int, s: Settings, partial: set[bytes]) -> tuple[str, str | None]:
    if s.partial_policy == "exclude" and uid in partial:
        return "drop", "partial"
    best = max(hit["domains"], key=lambda d: d["bitscore"])
    cov = (best["hmm_to"] - best["hmm_from"]) / model_len if model_len else 0
    if cov < s.min_query_coverage:
        return "drop", f"query_coverage {cov:.2f} < {s.min_query_coverage:.2f}"
    return "keep", None


def iterate(seed_hmm, seed_msa_text: bytes | None, seed_seq: str | None, target: Target, s: Settings,
            seed_families: set[str], families: Callable[[list[bytes]], dict[bytes, set[str]]] | None,
            context: Callable[[list[bytes]], dict[bytes, set[str]]] | None,
            partial: set[bytes], name: str, *, control=None) -> Iterator[Round]:
    """Yield each round; the caller reads `.checks` on the last one for the stop reason. A `control` profile (the
    negative control's, `control_profile`) is searched beside round 1's profile in round 1's pass over the target,
    and its hits are round 1's `control_hits` (card W-53); nothing of the rounds depends on it."""
    hmm, msa_text = seed_hmm, seed_msa_text
    seen: set[bytes] = set()
    round1_context: set[str] | None = None
    for k in range(1, s.max_rounds + 1):
        # a round that may build a next profile keeps its hits' sequences: the alignment reads them
        ctl_hits = None
        if k == 1 and control is not None:
            hits, ctl_hits = search_together([hmm, control], target, s.inclusion_bits, s.domain_bits, threads=s.cpus,
                                             keep_sequences=k < s.max_rounds)
        else:
            hits = search(hmm, target, s.inclusion_bits, s.domain_bits, threads=s.cpus,
                          keep_sequences=k < s.max_rounds)
        labels = {u: _label(u, h, hmm.M, s, partial) for u, h in hits.items()}
        kept = sorted(u for u, (lab, _) in labels.items() if lab == "keep")
        new = [u for u in kept if u not in seen]
        rnd = Round(k, _hmm_text(hmm), msa_text, int(hmm.nseq or 1), float(hmm.nseq_effective or 1.0),
                    hits, labels, new, control_hits=ctl_hits)
        checks = rnd.checks
        if k == 1 and context is not None and "context_lost" in s.stop:
            round1_context = set().union(*context(kept).values()) if kept else set()
        if k > 1:
            if "drift_alarm" in s.stop and families is not None and len(new) >= s.alarm_min:
                fam = families(new)
                counts: dict[str, int] = {}
                for u in new:
                    for f in fam.get(u, ()):
                        counts[f] = counts.get(f, 0) + 1
                foreign = {f: c / len(new) for f, c in counts.items() if f not in seed_families}
                worst = max(foreign.items(), key=lambda x: (x[1], x[0]), default=None)
                checks["foreign_share"] = worst
                if worst and worst[1] > s.alarm_fraction:
                    checks["stop"] = f"drift_alarm: {worst[0]} in {worst[1]:.2f} of {len(new)} new targets"
            if "stop" not in checks and round1_context is not None and new:
                ctx = context(new)
                retained = sum(1 for u in new if ctx.get(u, set()) & round1_context) / len(new)
                checks["context_retention"] = retained
                if retained < s.context_retention:
                    checks["stop"] = f"context_lost: {retained:.2f} of {len(new)} new targets keep round-1 context"
            if "stop" in checks:
                checks["revert"] = True
                rnd.labels = {u: ("drop", checks["stop"].split(":")[0]) for u in hits}
                yield rnd
                return
            if not new and "no_new_reps" in s.stop:
                checks["stop"] = "no_new_reps"
                yield rnd
                return
        seen |= set(kept)
        if k == s.max_rounds:
            checks["stop"] = "max_rounds"
            yield rnd
            return
        if not kept:
            checks["stop"] = "no_hits"
            yield rnd
            return
        yield rnd
        # next profile: kept envelopes only, aligned to this round's profile
        seqs = []
        for u in kept:
            for d in hits[u]["domains"]:
                seqs.append(_digital(f"{u.hex()}/{d['env_start']}-{d['env_end']}",
                                     target.seqs[u][d["env_start"]:d["env_end"]]))
        if seed_seq is not None:
            seqs.append(_digital("seed", seed_seq))
        block = pyhmmer.easel.DigitalSequenceBlock(AMINO, seqs)
        aligner = TraceAligner()
        msa = aligner.align_traces(hmm, block, aligner.compute_traces(hmm, block), trim=True, digitize=True)
        msa_text = _msa_text(msa)
        hmm = build_from_msa(f"{name}_r{k + 1}", msa)


def shuffled(seq: str, seed: int) -> str:
    aa = list(seq)
    random.Random(seed).shuffle(aa)
    return "".join(aa)


def control_profile(seed_seq: str, seed: int):
    """MR-09: the negative control's profile, from a composition-preserving shuffle of the seed (`seed` from
    `runner.negative_seed`, card W-54). It depends on the seed only, so round 1 can search it (`iterate(control=)`)."""
    return build_from_sequence("shuffled_seed", shuffled(seed_seq, seed))


def control_result(hmm, n_hits: int, s: Settings, size: int) -> dict:
    """The negative control's verdict: `n_hits` targets of `size` included by the control profile `hmm`, against
    the number expected by chance at the inclusion threshold (`tail_expectation`), rounded up."""
    exp = tail_expectation(hmm, s.inclusion_bits, size)
    return {"kind": "shuffled_seed", "n_hits": n_hits, "expectation": exp, "allowed": math.ceil(exp),
            "pass": n_hits <= math.ceil(exp)}


def negative_control(seed_seq: str, target: Target, s: Settings, seed: int) -> dict:
    """MR-09: a composition-preserving shuffle of the seed, searched as round 1, in a pass of its own (a run searches
    it in round 1's pass instead: `iterate(control=)`, card W-53)."""
    hmm = control_profile(seed_seq, seed)
    return control_result(hmm, len(search(hmm, target, s.inclusion_bits, s.domain_bits, threads=s.cpus)), s,
                          target.size)
