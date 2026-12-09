"""Ring R2: long genomes called in worker processes, byte for byte the one-process call (card B-83).

The fixture is MAG-like: prokaryote genomes of 1 to 5 Mbp (single mode, code 4), each cut into many contigs of a few
kb, as the MAGs of stage GRARE1 are (4,779 genomes, 1,659,970 contigs, 11.58 Gbp: about 347 contigs of about 7 kb per
genome, *measured*, card C-75, `planning/CATALOG_GOAL.md`). Every genome is made from copies of the micro-S0
*M. genitalium* chromosome, each copy with its own seeded point substitutions and rotation, so that no two contigs are
equal (no contig is shared, DEC-27) and the genes are real genes. A fixed seed makes the fixture the same on every
host.

Runs with no external tools (only pyrodigal and pyrodigal-gv), so it passes where MinCED, MMseqs2, hmmsearch and
samtools are absent (GitHub Actions).
"""

from __future__ import annotations

import hashlib
import os
import time
from pathlib import Path

import numpy as np
import pytest

from biobox import fasta, ids
from biobox.l0seq import SourceObject, ingest
from biobox.l0seq.inputs import GenomeInput, write_genome_input
from biobox.l1 import genecall

pytestmark = [pytest.mark.r2, pytest.mark.covers("B-83", "D-01")]

FIX = Path(__file__).resolve().parents[1] / "fixtures" / "micro_s0"
STAGE = "MAGT"
SUBST_RATE = 0.002  # point substitutions per base of each copy: about 14 in a 7 kb contig, so contigs are distinct
CONTIG_MEDIAN = 5_000  # lognormal contig lengths: median 5 kb, sigma 0.8, so a mean near 6.9 kb (GRARE1: about 7 kb)
CONTIG_SIGMA = 0.8
CONTIG_MIN, CONTIG_MAX = 1_500, 60_000


def _mycoplasma() -> np.ndarray:
    return np.frombuffer(fasta.read(FIX / "NC_000908.2.fna.gz")[0].seq.upper(), dtype=np.uint8)


def mag_contigs(rng: np.random.Generator, base: np.ndarray, bases: int) -> list[bytes]:
    """One MAG-like genome of about `bases` bases: mutated, rotated copies of `base` end to end, cut into contigs of
    lognormal length (the last piece joins the one before it when it is shorter than `CONTIG_MIN`)."""
    acgt = np.frombuffer(b"ACGT", dtype=np.uint8)
    copies = []
    held = 0
    while held < bases:
        c = base.copy()
        hit = np.flatnonzero(rng.random(len(c)) < SUBST_RATE)
        c[hit] = acgt[rng.integers(0, 4, len(hit))]
        copies.append(np.roll(c, int(rng.integers(0, len(c)))))
        held += len(c)
    seq = np.concatenate(copies)[:bases]
    cuts = []
    pos = 0
    while pos < len(seq):
        n = int(np.clip(rng.lognormal(np.log(CONTIG_MEDIAN), CONTIG_SIGMA), CONTIG_MIN, CONTIG_MAX))
        cuts.append((pos, min(pos + n, len(seq))))
        pos += n
    if len(cuts) > 1 and cuts[-1][1] - cuts[-1][0] < CONTIG_MIN:
        cuts[-2:] = [(cuts[-2][0], cuts[-1][1])]
    return [seq[a:b].tobytes() for a, b in cuts]


def mag_world(d: Path, n_genomes: int, seed: int, lo: int = 1_000_000, hi: int = 5_000_000,
              contigs: str = "many", complete: tuple[int, int, int] = (0, 0, 0)) -> dict:
    """`n_genomes` MAG-like genomes of `lo` to `hi` bases ingested as stage `STAGE` of a root under `d`, with their
    genome inputs. `contigs="one"` makes each genome one contig instead (a complete genome, for the routing rule).
    `complete` = (count, lo, hi) adds that many one-contig genomes of `lo` to `hi` bases after them (`"complete"` in
    the result)."""
    rng = np.random.default_rng(seed)
    base = _mycoplasma()
    d.mkdir(parents=True, exist_ok=True)
    fna = d / "mags.fna"
    genomes: list[GenomeInput] = []
    seen: set[bytes] = set()
    n_contigs = n_bases = 0
    specs = [(lo, hi, contigs)] * n_genomes + [(complete[1], complete[2], "one")] * complete[0]
    with fna.open("wb") as f:
        for gi, (a, b, how) in enumerate(specs):
            size = int(rng.integers(a, b + 1))
            seqs = mag_contigs(rng, base, size) if how == "many" else [b"".join(mag_contigs(rng, base, size))]
            cus = tuple(ids.contig_uid(s) for s in seqs)
            assert not seen & set(cus) and len(set(cus)) == len(cus)  # no contig shared (DEC-27 stays out of it)
            seen.update(cus)
            for ci, s in enumerate(seqs):
                f.write(b"\n".join(fasta.format_record(f"mag{gi}_c{ci}", s, 80)) + b"\n")
            genomes.append(GenomeInput(cus, 4, kind="prokaryote", assembly_quality="mag"))
            n_contigs += len(seqs)
            n_bases += sum(map(len, seqs))
    root = d / "root"
    write_genome_input(root, STAGE, genomes)
    ingest([SourceObject(fna, "b83_fixture", "1", "INSDC (public)", True)], root, STAGE)
    fna.unlink()
    return {"root": root, "genomes": genomes[:n_genomes], "complete": genomes[n_genomes:], "contigs": n_contigs,
            "bases": n_bases}


def tree(root: Path) -> dict[str, str]:
    return {p.relative_to(root).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(Path(root).rglob("*")) if p.is_file()}


def _guids(genomes) -> list[bytes]:
    return sorted(ids.genome_uid(list(g.contig_uids)) for g in genomes)


def spy_routes(m: pytest.MonkeyPatch) -> tuple[list[GenomeInput], list[GenomeInput]]:
    """The genomes handed to worker processes (`_Workers.send`) and those called in worker threads (`_call_read`),
    recorded as `genecall.run` calls them."""
    sent: list[GenomeInput] = []
    threaded: list[GenomeInput] = []
    real_send, real_read = genecall._Workers.send, genecall._call_read

    def send(self, seq, batch):
        sent.extend(batch)
        return real_send(self, seq, batch)

    def read(genome, seqs, *a, **kw):
        threaded.append(genome)
        return real_read(genome, seqs, *a, **kw)

    m.setattr(genecall._Workers, "send", send)
    m.setattr(genecall, "_call_read", read)
    return sent, threaded


@pytest.fixture(scope="module")
def mags(tmp_path_factory):
    """Four MAG-like genomes of 1.0 to 1.4 Mbp, each in a few hundred contigs."""
    w = mag_world(tmp_path_factory.mktemp("b83"), 4, 20261208, lo=1_000_000, hi=1_400_000)
    assert all(len(g.contig_uids) >= 100 for g in w["genomes"])
    return w


@pytest.mark.parametrize("mode", ["default", "gv-meta"])
def test_b83_long_mags_called_in_worker_processes_publish_the_one_process_bytes(mags, tmp_path, mode):
    """With `workers` > 1 every MAG-like genome goes to a worker process (none to a thread of the caller), and the
    published files (feature, feature_protein, protein_occurrence, protein_seq), the ledger and the result are those
    of `workers=1` (the calling process alone), byte for byte, at 2 and 4 workers, in the default mode (single mode,
    trained per genome) and in gv-meta."""
    one = genecall.run(mags["root"], STAGE, out=tmp_path / "w1", tmp=tmp_path, workers=1, genecall_mode=mode)
    want = tree(tmp_path / "w1")
    assert len(want) == 5 and one["genes"] > 1_000
    assert one["modes"] == (["single"] if mode == "default" else ["gv-meta"])
    for w in (2, 4):
        with pytest.MonkeyPatch.context() as m:
            sent, threaded = spy_routes(m)
            res = genecall.run(mags["root"], STAGE, out=tmp_path / f"w{w}", tmp=tmp_path, workers=w,
                               genecall_mode=mode)
        assert threaded == [], f"{len(threaded)} genomes called in threads at workers={w}"
        assert _guids(sent) == _guids(mags["genomes"])
        assert res == one
        assert tree(tmp_path / f"w{w}") == want


def test_b83_a_genome_of_few_contigs_stays_in_a_thread_and_the_bytes_agree(tmp_path):
    """The routing rule: a long genome of at most `THREAD_MAX_CONTIGS` contigs (a complete genome) is called in a
    thread of the caller, where the measurement shows threads win (no process start); with MAGs beside it, each MAG
    goes to a process. Either way the bytes are those of `workers=1`."""
    w = mag_world(tmp_path / "mix", 3, 20261212, lo=1_000_000, hi=1_200_000, complete=(2, 300_000, 500_000))
    root = w["root"]
    res1 = genecall.run(root, STAGE, out=tmp_path / "w1", tmp=tmp_path, workers=1)
    with pytest.MonkeyPatch.context() as m:
        sent, threaded = spy_routes(m)
        res3 = genecall.run(root, STAGE, out=tmp_path / "w3", tmp=tmp_path, workers=3)
    assert genecall.THREAD_MAX_CONTIGS >= 1
    assert _guids(threaded) == _guids(w["complete"])
    assert _guids(sent) == _guids(w["genomes"])
    assert res3 == res1
    assert tree(tmp_path / "w3") == tree(tmp_path / "w1")


@pytest.mark.skipif((os.cpu_count() or 1) < 32, reason="a timing test of 16 workers needs a host of 32 CPUs or more")
def test_b83_timing_wall_time_falls_with_workers_in_processes_not_in_threads(tmp_path):
    """Timing (seeded fixture; generous bounds; run where 16 workers fit): 48 MAG-like genomes of 1 to 2 Mbp. Today's
    route (every long genome in a thread of the caller, `THREAD_MAX_CONTIGS` raised so that no MAG leaves it) is bound
    by the caller's sequence reads; in worker processes the wall time falls with the workers: at 16 workers it is at
    most 0.65 of its value at 4, and no slower than today's route at 16 (measured on the pod, card B-83's note: 0.43
    and 0.72 on 64 genomes; the second bound was 0.9 until a run under the load of eight test shards measured 0.917,
    and the PI loosened it to 1.0 on 2026-12-09, DEC-110). The bytes are the same on every route."""
    w = mag_world(tmp_path / "t", 48, 20261214, lo=1_000_000, hi=2_000_000)
    walls, trees = {}, {}
    for name, workers, thread_max in (("threads16", 16, 10**9), ("processes4", 4, None), ("processes16", 16, None)):
        with pytest.MonkeyPatch.context() as m:
            if thread_max is not None:
                m.setattr(genecall, "THREAD_MAX_CONTIGS", thread_max)
            t0 = time.perf_counter()
            genecall.run(w["root"], STAGE, out=tmp_path / name, tmp=tmp_path, workers=workers)
            walls[name] = time.perf_counter() - t0
        trees[name] = tree(tmp_path / name)
    assert trees["threads16"] == trees["processes4"] == trees["processes16"]
    assert walls["processes16"] <= 0.65 * walls["processes4"], walls
    assert walls["processes16"] <= 1.0 * walls["threads16"], walls
