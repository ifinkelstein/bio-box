# Card B-84: the CRISPR step's own process count, parallel feeding, and the step beside gene calling

Date: 2026-12-08, `wilkcomp02`, in the test image (`bio-box-test_faec1f4.sif`) through `scripts/pod_pytest.sh` only,
at `nice 19` in a 32 GB scope, with the pod shared (load average 28 to 32 before every run, *measured*, read by the
test with `os.getloadavg()`; two other cards' tests ran beside). Every number carries its label: *measured* (host,
date, command), *derived* (formula and inputs) or *estimate*. Nothing was built in a data root.

## 1. The fixture and the command

`tests/r2/test_b84_crispr_parallel.py::test_b84_measure_crispr_cores` (runs only when selected):

    sh scripts/pod_pytest.sh B-84 tests/r2/test_b84_crispr_parallel.py -k measure -s

It builds a MAG-like stage `M` (`mag_stage`, seed 84): pieces of the micro-S0 fixture's three genomes, lengths
log-normal (median 4 kb, 1 to 200 kb) with 3% random substitutions, a planted array (4 to 8 repeats) in every 50th
contig, every 97th contig circular; 121,283 contigs, 1,251 circular, 575 of them stored first by an earlier stage `E`
(DEC-26), one contig in two genomes (DEC-27) (*measured*, the test's first line; fixture build 251.8 s). `M`'s scan:
120,708 contigs, 796,050,118 bases, 16,665,080 wrap-flank bases (*measured*). Mean contig 6.6 kb, as `GRARE1`'s 7.0 kb
(*derived*: 796,050,118 / 120,708; `GRARE1` 11,582,612,217 / 1,659,970 from `2026-11-27_a29_r26_11_5_confs.md`). The
step's estimate for it is 3.283 CPU-min (*derived*: `stage.crispr_cpu_min(796,050,118, 16,665,080,
contigs=120,708)`).

Then `crispr.run(root, "M", cpus, seq_stages=["E"])` at the default `BATCH_BASES` (50 Mbp, so 17 MinCED batches
before the card) with `cpus` 1, 4 and 16, one after the other in the test process. Per run: wall time; CPU as
`getrusage` of the process and of its waited-for children (MinCED's JVMs and, after the card, the feeding workers and
theirs); cores = CPU / wall; the calling thread's CPU over the scan (`time.thread_time()` around `crispr._scan`) and,
of it, the time in `SeqStore.get` (a subclass timing each call). The three runs' published files were compared
(`same_bytes_as_cpus_1`).

## 2. Before the card (step 1)

Code of `plan/task-cards` at `5aa20d7` (the card's base). *Measured*, `wilkcomp02`, 2026-12-08, about 14:00 to 14:10 CST (565.8 s in all).

| `cpus` | Wall (s) | CPU-min | Cores | MinCED (children) CPU-min | Calling thread busy in the scan | of it in `SeqStore.get` | Batches | Bytes as `cpus` 1 |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 113.29 | 3.472 | 1.84 | 1.897 | 90.84 s of 110.42 s (82.3%) | 74.64 s | 17 | yes |
| 4 | 93.10 | 3.232 | 2.08 | 1.796 | 82.81 s of 90.92 s (91.1%) | 68.15 s | 17 | yes |
| 16 | 103.95 | 3.406 | 1.97 | 1.887 | 87.94 s of 101.98 s (86.2%) | 72.29 s | 17 | yes |

**The feeding thread is the limit.** Four or sixteen MinCED processes did not run faster than one: the wall time
stayed at 93 to 113 s and the cores at about 2, while the one calling thread was busy 82% to 91% of the scan (the
rest it waited for a MinCED slot or the GIL). Most of its time is `SeqStore.get`: 68 to 75 s for 120,708 contigs,
0.56 to 0.62 ms per contig (*derived*), as card B-66 measured (0.563 ms/contig on `G1`): each short contig decompresses
about one 64 kB BGZF block of a shard sorted by digest, read in contig_uid order. The GFF parsing of the MinCED worker
threads holds the same GIL. One MinCED process alone (`cpus` 1) already keeps pace with the feeder: its JVMs used
1.90 CPU-min in a 110 s scan, about one core (*derived*). So the cores used are about one feeding thread plus what
MinCED gets from it, whatever `cpus` is; on `GRARE1` the step ran at about 1.3 cores (the card's *measured* figure,
OCI, `r26.12.1` wave), where the feeder's share is larger still (7.0 kb contigs: per-contig cost against MinCED's per
base). The fix (workers that each read their own sequences) is inside the card's Files (`crispr._Scan`, `_scan`).

## 3. After the card (step 3)

Code of `task/B-84` (feeding workers, `crispr._Feeders`). The same command, the same fixture rebuilt (seed 84, the
same counts), *measured*, `wilkcomp02`, 2026-12-08, about 14:18 to 14:26 CST (470.9 s in all), load average 22 to 27:

| `cpus` | Wall (s) | CPU-min | Cores | Feeding workers | Calling thread busy in the scan | Batches | Bytes as `cpus` 1 |
|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 170.65 | 3.289 | 1.16 | 1 | 0.72 s of 168.07 s | 17 | yes |
| 4 | 52.81 | 3.622 | 4.11 | 4 | 0.67 s of 51.03 s | 20 | yes |
| 16 | 16.75 | 4.220 | 15.12 | 16 | 0.70 s of 14.69 s | 32 | yes |

A repeat (a throwaway test of the same fixture builder, not committed, run with `pod_pytest.sh B-84 ... -k attrib -s`;
*measured*, `wilkcomp02`, 2026-12-08, about 14:28 to 14:37 CST (531.0 s in all), load average 21 to 30), in the order run: `cpus` 16:
17.45 s, 4.264 CPU-min; 1: 164.30 s, 3.260; 16: 17.10 s, 4.243; 4: 55.51 s, 3.651; 16: 22.06 s, 4.373. The same
test measured one feeding worker's start (`python -c` importing `biobox.l1.crispr`, 16 starts) at 1.996 CPU-s each
and one JVM start (`java ... -jar minced.jar --version`, 4 starts) at 0.163 CPU-s each.

**Wall time and cores.** The calling thread now only streams contig ids and appends the workers' rows (under 1 s);
the cores used follow `cpus` (4.1 at 4, 15.1 at 16). Against the code before the card, at the wave's `cpus` 4 the step
took 93.10 s and now 52.81 s (1.8 times faster); at 16 processes 103.95 s against 16.75 s (6.2 times faster, *derived*).
One worker alone is slower than before (170.65 s against 113.29 s), since a worker reads and runs MinCED in turn, where
before the reading thread and one MinCED process overlapped; a profile that sets `crispr_cpus` sets it above 1.

**CPU-min (step 5): over 20% at 16 processes on this fixture.** Against the step's estimate (3.283 CPU-min, which the
code before the card met within 6%: 3.232 to 3.472) the new code costs 3.260 to 3.289 at `cpus` 1 (0.99 to 1.00 of
it), 3.622 to 3.651 at 4 (1.10 to 1.11) and 4.220 to 4.373 at 16 (**1.29 to 1.33**; *derived*). Against the code before
the card at the same `cpus`: +12% at 4 (3.622 against 3.232) and +24% at 16 (4.220 against 3.406); against the wave's
setting before (`cpus` 4, 3.232) the new step at 16 costs +31% (*derived*). Where it goes, at 16 against 1 (+0.93 to
+1.11 CPU-min, *derived* from the runs above):

- fixed per worker: 15 more worker starts at 1.996 CPU-s and 15 more JVM starts (32 batches against 17) at 0.163
  CPU-s, 0.54 CPU-min (*derived*: (15 x 1.996 + 15 x 0.163) / 60). It does not grow with the stage: 0.58 CPU-min at
  16 workers on any stage (*derived*: (16 x 1.996 + 16 x 0.163) / 60), 1.3% of `GRARE1`'s 45.585.
- the rest, 0.39 to 0.57 CPU-min (12% to 18% of the `cpus` 1 run, *derived*), grows with the processes running at once
  (7% at 4, *derived* the same way: 3.622 - 3.289 - 3 x 2.159 / 60 = 0.225, 6.8%); read as contention on a shared,
  loaded host (SMT siblings, memory bandwidth and caches under 16 more busy processes beside a load average of 22 to
  30, at `nice 19`) and *not measured apart* here: each worker reads the same blocks and index row groups the one
  reading thread read, and nothing else in the work changed.

On a stage of `GRARE1`'s size the fixed part is small, so the step there would cost about 1.13 to 1.19 times its
estimate at 16 processes if the rest holds as a share (*estimate*: 1 + 0.013 + 0.12 to 0.18), inside DEC-64's 1.20, but
that is a projection from a loaded shared host to a dedicated one running gene calling on the other 56 threads beside
it, where contention may be larger or smaller. The card says to keep `crispr_cpu_min` unless CPU-min changes by more
than 20%, and to stop and report if it does: **on the fixture it does (+24% to +33% at 16), so the card stops here for
the orchestrating session and the PI** (AGENTS §9). `crispr_cpu_min` and its rates are unchanged. Ways forward, for
them: (a) keep `crispr_cpus: 16` and the estimate, and let the wave's run records measure it on `oci_bm_opt3` (a judged
step over 1.20 is recorded, over 1.50 stops, DEC-64); (b) a lower `crispr_cpus` (at 4 the fixture costs +10% to +11% of
the estimate at 4.1 cores, 1.8 times faster); (c) a term per worker in `crispr_cpu_min` (0.58 CPU-min at 16, the fixed
part) and a refit of the rest on OCI records, in a card of its own.


## 4. The step beside gene calling (step 4)

The default CRISPR step beside gene calling, on the C-04 fixture (lambda and M. genitalium, stage `S0`, release
`rS0.c08`, `--crispr`, `--threads 4`; the test profile, day cap 4), in `tests/r2/test_b84_crispr_parallel.py`:

- the same build by a profile without `crispr_cpus` (every step in its slot) and by one with `crispr_cpus: 2`: gene
  calling and the CRISPR step ran at once (their run-step calls overlap; the CRISPR runner is held until gene calling
  has started, so a sequential build cannot pass), the CRISPR step with 2 threads and `--cpus 2`, gene calling with 2
  threads and `--workers 2`, every other step with 4, `igr` after both; every published file (ledgers and
  `l0_manifest` among them) byte-identical to the sequential build's, and its manifest but for the root;
- the build run as its own process (`build_stage` with the production runners: gene calling under `run-step` in the
  build's process, the CRISPR step as its own `bio-box run-step` process), each JVM start slowed by 3 s, killed with
  SIGKILL (its process group and every process naming the test's directory) once both steps' scratch directories
  existed and neither had a run record; the next call published every file byte-identical to the sequential build's.

Both pass on the pod (5 passed with the other three tests of the file, *measured*, `wilkcomp02`, 2026-12-08). Against
the code before the card with only the profile field added, both fail: the first at `assert cr[0] < gc[1] and gc[0] <
cr[1]` (the CRISPR step began after gene calling had ended), the second with `genecall and crispr-... never ran at
once` after the build ended (exit 0). No published byte changed by overlapping, so nothing stopped there.

Gene calling's batches (card B-48), when a stage needs them, are launched against the allowance less the CRISPR step's
threads while it runs (`build_stage.allow`); this path has no fixture test of its own here (the C-04 fixture calls in
one process).


## 5. `crispr_cpus` for `oci_bm_opt3`

`profiles/oci_bm_opt3.yaml` sets `crispr_cpus: 16` (row in `oracle-compute.md` §4.3):

- 16 is the largest count measured here and the cores followed it (15.1, *measured* above); the card held timing runs
  to 16 MinCED processes on the shared pod.
- It is about the CRISPR share of the two steps that now run together: `GRARE1`'s CRISPR estimate 45.585 CPU-min and
  gene calling's estimate 188.562 (as card B-83 quotes it from the OCI driver), so 16% of 72 threads is 14
  (*derived*: 45.585 / (45.585 + 188.562) x 72 = 14.0); 16 leaves gene calling 56 threads, more than it used on OCI
  (about 3.2 cores, card B-83).
- At 16 the step's wall time is a few minutes for `GRARE1` (*estimate*: 45.585 x 1.3 / 15 = 4.0 min, at the fixture's
  CPU and cores), well inside gene calling's 44 min there (card B-83, *measured* OCI), so it is hidden beside it.
- Memory: 16 JVMs at the fixed 512 MiB heap and 16 feeding workers, under 16 GiB (*estimate*: 16 x (0.5 + 0.3) GiB)
  of the profile's 460G.

Both CRISPR steps take it (`stage.crispr_cpus` serves both); the filtered near-Cas step keeps its place after the Pfam
scan and is not run beside anything. A profile without the field (`wilkcomp02.yaml`, the tests' profiles) builds as
before the card: `--scan-cpus` processes, every step in its slot (tested).


## 6. The projected saving per wave (`r26.12.1`, 24 stages, `oci_bm_opt3`)

The default CRISPR estimate of each of the 24 stages (*derived*: `stage.crispr_cpu_min(new bases, 0,
contigs=new contigs)`, new bases and contigs from `2026-11-27_a29_r26_11_5_confs.md` §3 for the 22 stages there;
`RMD1` 38.302 Gbp new (its conf) and 4,666,353 contigs (4,850,322 records less the 46,396 + 49,388 + 64,697 + 23,488
held, its conf); `GBRMGD` 10.238 Gbp and 467,187 contigs (its conf and `2026-11-27_coral_inputs.md`); wrap-flank bases
left out, so the virus stages are a little under): `GRARE1` 45.585 (equal to the OCI driver's estimate, the card's
figure), `GRARE2` 39.175, `GRARE3` 39.663, `LR2` 63.775, `SAG1` 15.712, `NX1` 12.779, `GV1` 5.713, `EGV1` 0.170,
`ECE2` 0.057, `MIR1` 2.614, `SAG2` 27.636, `DPN1` 6.146, `SYM2` 3.111, `LRP1` 1.330, `MIR2` 1.789, `MV2` 11.334,
`MVEUKV` 4.056, `KAVHIFI` 17.463, `INPH2604` 0.090, `GWV1` 12.764, `SAG3` 6.324, `WET1` 49.925, `RMD1` 146.196,
`GBRMGD` 32.577: **546.0 CPU-min in all** (*derived*).

- Before the card, in its slot at `--scan-cpus 4`: 1.3 cores on `GRARE1` (the card's *measured* OCI figure), 2.08 on the
  fixture (*measured* above). The wave's CRISPR steps then hold the stage chain for 262 to 420 min (4.4 to 7.0 h;
  *derived*: 546.0 / 2.08 and 546.0 / 1.3).
- After, with `crispr_cpus: 16` beside gene calling: about 15 cores and 1.29 to 1.33 times the CPU (the fixture,
  above), 47 min of CRISPR wall time over the wave (*derived*: 546.0 x 1.31 / 15.1), each stage's inside its gene
  calling's wall time while gene calling takes longer (as on `GRARE1`, above), so none of it on the chain.
- **Saving per wave: 262 to 420 min (4.4 to 7.0 h) of the stage chain** when every stage's CRISPR step is hidden beside
  its gene calling; at least 215 to 373 min (3.6 to 6.2 h) from the parallel feeding alone, were none hidden
  (*derived*: the before figures less 47 min). The near-Cas steps of the 9 annotated stages are faster too and are not
  counted. The CPU cost: 1.29 to 1.33 times 546 CPU-min on the fixture's ratio, 158 to 180 CPU-min more per wave
  (*estimate*; 0.13 to 0.18 times, 71 to 98 CPU-min, if the fixed per-worker part is all that holds at full size).

