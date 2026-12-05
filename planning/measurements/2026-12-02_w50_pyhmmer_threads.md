# W-50: does a one-model `hmmsearch` use its threads?

Date: 2026-12-02  
Host: `wilkcomp02.ccbb.utexas.edu`, in the pod test image (`bio-box-test_faec1f4.sif`), at `nice 19` in the 32 GB scope of `scripts/pod_pytest.sh`, while the `r26.11.4` release train and other work of ours ran beside it (so the ratios are lower bounds on an idle host)  
Task card: `W-50` (first version; re-scoped the same night after this finding)

## 1. Source finding: pyhmmer 0.12.3 already threads one model over the targets

The first version of card W-50 said that `engine.py:342`, `pyhmmer.hmmsearch([hmm], block, cpus=threads, ...)`, runs
one worker for one query model. The installed pyhmmer (`0.12.3`, `uv.lock`; `pyproject.toml` asks for `>=0.12.3`)
says otherwise (read-only, `pyhmmer/hmmer/_hmmsearch.py` of the locked environment):

- `hmmsearch` takes `parallel=None` by default. When `operator.length_hint(queries)` is non-zero and below `cpus`
  (here `1 < threads`) and the targets are a `DigitalSequenceBlock` (they are: `fastz.blocks` and
  `engine.load_target` yield digitized blocks), it picks `parallel = "targets"` and dispatches to
  `_ReverseSEARCHDispatcher`.
- `_ReverseSEARCHDispatcher` sets `cpus = max(1, min(cpus, len(targets)))`, cuts the block into `cpus` chunks balanced
  by residues (`_make_chunks`, slices that do not copy), and runs one `_SEARCHThread` per chunk. Each thread runs
  `Pipeline.search_hmm`, whose search loop runs `with nogil` (`plan7.pyx`). The chunks' `TopHits` are merged with
  `TopHits.merge`.

So the search already does what the first card asked for: it splits each block into `threads` sub-blocks searched in
threads.

## 2. Measurements

Command (*measured*, `wilkcomp02`, 2026-12-02, tree `task/W-50` at the evidence commit `76c8fa9`, test file since
deleted by card W-50):

```
env BIOBOX_TREE=/tmp/biobox-wt/W-50 sh scripts/pod_pytest.sh W-50 tests/r2/test_w50_search_threads.py -s -p no:randomly
```

Target: `2**18` random proteins of `256` aa (`2**26` residues, `random.Random(50)`), named by sorted random 16-byte hex
uids. The profile was built (`engine.build_from_sequence`) from the middle protein, which is the one hit. `T = incT = 25`
bits, `Z = Z_PROT`, `domZ = DOM_Z`. CPU is `time.process_time()` of the process (every thread); wall is
`time.perf_counter()`. The ratio is CPU over wall.

| Case | Threads | CPU s | Wall s | CPU / wall | Label |
|---|---:|---:|---:|---:|---|
| `pyhmmer.hmmsearch([hmm], block)`, one block in memory | 8 | 1.991 | 0.477 | 4.17 | *measured* |
| `engine.search` on `engine.load_target` (one block) | 8 | 1.695 | 0.434 | 3.91 | *measured* |
| Shards read alone (`fastz.blocks`, 5 shards of `2**24` text bytes, blocks of `2**22` residues) | 1 | 1.017 | 1.017 | 1.00 | *measured* |
| `engine.search` on `engine.stream_target` (same shards, 18 blocks) | 8 | 3.804 | 1.737 | 2.19 | *measured* |
| `engine.search` on `engine.stream_target` (same shards, 18 blocks) | 1 | 2.472 | 1.629 | 1.52 | *measured* |

A search from shards at 8 threads took as long as at 1 thread (1.737 s against 1.629 s). Its wall time follows the
shard reader (1.017 s at CPU/wall 1.00), not the search.

Diagnostic, same command with `-k diag` (*measured*, `wilkcomp02`, 2026-12-02): the same target in 10 shards of
`2**23` text bytes, each shard read whole by one thread of a `ThreadPoolExecutor`.

| Case | Threads | CPU s | Wall s | CPU / wall | Label |
|---|---:|---:|---:|---:|---|
| Parse (`fastz.blocks`: zstd plus Easel FASTA parse through `fastz._Stream`) | 1 | 1.534 | 1.533 | 1.00 | *measured* |
| Parse | 2 | 2.518 | 1.587 | 1.59 | *measured* |
| Parse | 4 | 8.821 | 3.990 | 2.21 | *measured* |
| Parse | 8 | 14.359 | 5.505 | 2.61 | *measured* |
| Decompress only (`pa.CompressedInputStream.read(1 MiB)`, 76,283,904 bytes) | 1 | 0.121 | 0.120 | 1.00 | *measured* |
| Decompress only | 8 | 0.148 | 0.029 | 5.09 | *measured* |

Decompression is cheap. Parsing through a Python stream gets slower with more threads: wall 1.53 s at 1 thread and
5.51 s at 8, which looks like contention on the GIL in the stream callbacks. So reading shards in a thread pool is not
a fix.

## 3. What follows

- The single-threaded reader caps one-model search throughput at about `6.6e7` residues per second on this host
  (*derived*: `2**26` residues / 1.017 s).
- In the TniQ example search of `r26.11.4`, 12,909 CPU-s over 7,891 s is 1.64 CPUs (*derived*, card W-50's audit
  numbers). That fits a run bound by its reader (about 1 CPU) plus short bursts of search. It fits; it is not proven
  on release data. Card `W-52` measures where a release-scale search spends its time before any change to the reader.
- Card W-50 keeps only the parallel per-file reads of `nbr.py`.
