# Job lists for `fetch_to_tower.sh` (card R-12)

Each `.tsv` here is a job list in the five-column form of
[`../fetch_to_tower.sh`](../fetch_to_tower.sh): `<name> <file> <url> <md5 or -> <licence>`, tab-separated. They
replace the held batches 6 and 6b on `tower`, whose runners were ended at 08:09 CST on 2026-11-26 before they had fetched
anything, and hold the two rescues of batches 3 and 4. What was kept, what was left out and why, and the `--check` result
of every list are in
[`planning/measurements/2026-11-26_tower_job_lists.md`](../../../planning/measurements/2026-11-26_tower_job_lists.md).

The lists were built from read-only copies of `tower`'s lists and manifests. Nothing was fetched to build them.
**Live execution update (`2026-11-29`):** Lists `01`..`17`, `20`, `21`, and **all five `DEC-88` Stream-2 lists `23`..`27` (`41,134` of `41,134` files, `333.55 GB` *derived*, `fail=0`, *measured*, `tower`, `2026-11-29T03:46:31Z`)** have completed `100%` on `tower`; list `18` landed `EUK_Y1000` while `DSV70_mag.tar.gz` (`FAIL_GZIP` on EBI BioStudies `S-BSST2227`, card `R-24`) was replaced by list `24`; list `19` landed `689/690` files with `SMAGs_contigs_individual.fna.tar.gz` queued in `after_chain_retry20.sh` behind list `22`; and list `22` (`EEMC1`, `75,085` CNGB FTP files) is actively streaming (`--jobs 4 --pause 0`, `> 53,500 / 75,085` files landed as of `2026-11-29 15:57 CST`, *measured*).

## Order and state

The prefix is the run order: first the release (`DEC-79` and `DEC-85` put `RMD1` in `r26.12.1` and `O4` in `r26.12.2`; `DEC-95` shifts post-`r26.11.4` release names to `r26.12.1` and `r26.12.2`, while the historical `.tsv` filenames below are preserved on disk), then the smallest list first. Bytes are the
provider's where its record gives them. For NCBI assemblies only bases are known: the manifests give `base_count`, and
gzip bytes are the worker's estimate. Efetch files land uncompressed.

Labels for the table: jobs are *measured*, counted in each list on 2026-11-26..27. Bytes are *derived*, summed from the
provider records the workers saved (`batch6_probe.json`, `batch3_resolved.json`) or `SOURCE_URLS.tsv`. Bases are *derived*, summed from the
manifests' `base_count` or the worker's `total_bp`. The 4.44 GB is an *estimate*, from the batch-4 worker's statement.

| List | Source batch | Jobs | Size | State (`tower`, `2026-11-29`) |
|---|---|---|---|---|
| `01_r26.11.6_b6b_efetch_O4_WEIRD_MT.tsv` | 6b, chunk manifest | 42 | 13,370,311 bases | **done** (`42/42`, staged in `O4`, card `C-86`) |
| `02_r26.11.6_batch6_rmd1.tsv` | 6, `RMD1` tables | 14 | 15,133,291 bytes | **done** (`14/14`, staged in `RMD1`, card `C-83`) |
| `03_r26.11.6_b6b_efetch_O4_CRYP.tsv` | 6b, chunk manifest | 8 | 15,273,263 bases | **done** (`8/8`, staged in `O4`, card `C-86`) |
| `04_r26.11.6_b6b_efetch_O4_PROT_MT.tsv` | 6b, chunk manifest | 42 | 90,476,697 bases | **done** (`42/42`, staged in `O4`, card `C-86`) |
| `05_r26.11.6_b6b_efetch_O4_PROT_PT.tsv` | 6b, chunk manifest | 22 | 306,525,925 bases | **done** (`22/22`, staged in `O4`, card `C-86`) |
| `06_later_b6b_ncbi_TICK_RNA.tsv` | 6b, NCBI manifest | 68 | 460,261 bases | **done** (`68/68`, held for `C-50`) |
| `07_later_b6b_ncbi_AZOAMIC_SYM.tsv` | 6b, NCBI manifest | 3 | 1,011,055 bases | **done** (`3/3`, staging in `C-91`) |
| `08_later_b6b_ncbi_BORG_ONT.tsv` | 6b, NCBI manifest | 1 | 2,426,186 bases | **done** (`1/1`, staged in `PROMGE1`, card `C-89`) |
| `09_later_b6b_ncbi_PICJI_SAT.tsv` | 6b, NCBI manifest | 6 | 29,450,714 bases | **done** (`6/6`, staged in `PROMGE1`, card `C-89`) |
| `10_later_b6b_efetch_TICK_RNA_NUC.tsv` | 6b, chunk manifest | 20 | 11,605,883 bases | **done** (`20/20`, held for `C-50`) |
| `11_later_b6b_ncbi_CODE4_ACTINO1.tsv` | 6b, NCBI manifest | 35 | 44,091,220 bases | **done** (`35/35`, staged in `HROM1`, card `C-86`) |
| `12_later_batch6b_direct.tsv` | 6b, `_batch6b.tsv` (the ViroidDB retry) | 1 | 16,460,717 bytes | **done** (`1/1`, held for `C-50`) |
| `13_later_b6b_ncbi_AMD_CPRV1.tsv` | 6b, NCBI manifest | 1 | 292,431,986 bases | **done** (`1/1`, queued in `C-92`) |
| `14_later_b6b_ncbi_CAVE_AERO1.tsv` | 6b, NCBI manifest | 1,457 | 4,739,904,181 bases | **done** (`1,457/1,457`, queued in `C-92`) |
| `15_later_b6b_ncbi_TERMITE1.tsv` | 6b, NCBI manifests (2) | 2,312 | 4,758,152,229 bases | **done** (`2,312/2,312`, staging in `C-91`) |
| `16_later_b6b_ncbi_WWB_HIC.tsv` | 6b, NCBI manifests (2) | 552 | 10,007,995,396 bases | **done** (`552/552`, staged in `LR4WWC`, card `C-90`) |
| `17_later_b6b_ncbi_MARSUPIAL1.tsv` | 6b, NCBI manifest | 6,853 | 14,365,306,472 bases | **done** (`6,853/6,853`, staging in `C-91`) |
| `18_later_rescue.tsv` | 4 (`DSV70_mag.tar.gz`), 3 (`y1000p_genome_files.zip`) | 2 | 4,731,016,231 bytes + about 4.44 GB | **`EUK_Y1000` done** (`C-60`); `DSV70_mag.tar.gz` upstream corrupt (`R-24`), replaced by list `24` |
| `19_later_batch6.tsv` | 6, `_batch6.tsv` | 690 | 119,469,480,803 bytes | **`689/690` done**; `SMAGs` retry queued in `after_chain_retry20.sh` (`C-60`) |
| `20_later_licence_released.tsv` | 6 and 6b: the 25 jobs R-12 held on licence, released by DEC-80 (card R-14) | 25 | 34,603,814,116 bytes for 12 of 25 jobs; no record of size for 13 (about 23.0 GB by the workers' statements, *estimate*, for 7 of them) | **done** (`25/25`, incl. `RMD1` in `r26.12.1`; `redistributable: false`, `DEC-80 (3)`) |
| `21_later_batch7_GPB_PHAGE.tsv` | 7, `_batch7_cngb_urls.tsv`, `GPB_PHAGE` (CNGBdb CNP0004979), released by DEC-81 (5) (card R-15) | 104 | 6,518,982 bases in 102 assemblies; no byte size recorded | **done** (`104/104`, `ftp://`, `redistributable: false`) |
| `22_later_batch7_EEMC1.tsv` | 7, `_batch7_cngb_urls.tsv`, `EEMC1` (CNGBdb CNP0007106), released by DEC-81 (5) (card R-15) | 75,085 | 181,337,158,637 bases in 75,082 assemblies; no byte size recorded (about 52 GB by the batch-7 worker, *estimate*) | **running** (`--jobs 4 --pause 0` in `chain_r22.sh`, `~53,505 / 75,085` = `71.3%` at `15:57 CST`, *measured*) |
| `23_r26_11_6_asg1_fna.tsv` | card C-85 (DEC-88, card C-82), `ASG1` `00_ThisStudy.tsv` mapped to GenBank (`PRJNA1112871`, `PRJNA692327`, `PRJNA743900`) | 403 | 1,262,845,012 bases (*derived* from NCBI `assembly_summary.txt` `genome_size`); `403/404` (`99.75%`) study bins mapped | **done** (`403/403` = `376,522,191` B in `sources_incoming_s2/ASG1_FNA/`, `fail=0`, *measured*) |
| `24_r26_11_6_dsv70_prjna1244896.tsv` | card C-85 (DEC-88, card R-24), `DSV70` MAGs in GenBank `PRJNA1244896` (replaces corrupt EBI `DSV70_mag.tar.gz`) | 2,937 | 6,648,188,839 bases (*derived* from NCBI `assembly_summary.txt` `genome_size`; `552` archaea + `2,385` bacteria) | **done** (`2,937/2,937` = `1,966,027,238` B in `sources_incoming_s2/DSV70_NCBI/`, `fail=0`, *measured*) |
| `25_r26_11_6_mgnify_nonhuman_reps.tsv` | card C-85 (DEC-88, DEC-80 (5)), `MGNIFY2` 10 non-human catalogues filtered against GTDB R226/R232 + GlobDB r226/r232 | 22,858 | 57,485,187,511 bases (*derived* from `genomes-all_metadata.tsv` `Length`); EBI `.gff.gz` (`GFF3` + `##FASTA`) | **done** (`22,858/22,858` = `21,032,297,788` B in `sources_incoming_s2/MGNIFY_REPS/`, `fail=0`, *measured*) |
| `26_r26_11_6_globdb_r232.tsv` | card C-85 (DEC-88, DEC-79), `GlobDB r232` `globdb_r232_genome_fasta.tar.gz` (`346,233` reps incl. `46,920` new-resource non-GTDB species = `110,310,705,273` bases, *derived*) | 1 | 292,068,313,974 bytes (*measured*, `tower` HTTP `HEAD` `Content-Length`, 2026-11-27); provider MD5 verified | **done** (`1/1` = `292,068,313,974` B in `sources_incoming_s2/GLOBDB_R232/`, MD5 + `gzip -t` + sha256 `841469cc…` verified, *measured*) |
| `27_r26_11_6_gtdb_r232_delta.tsv` | card C-85 (DEC-88, DEC-79, DEC-85 (4)), `GTDB R232` priority new species reps (`9,448`: Archaea + Complete/Chromosome + isolates + SAGs) + post-R232 Complete/Chromosome `REFSEQ-NEW` delta (`5,487`) | 14,935 | 62,555,870,414 bases (*derived* from NCBI `assembly_summary.txt` `genome_size`: `36.18 Gbp` + `26.38 Gbp`) | **done** (`14,935/14,935` = `17,774,394,812` B in `sources_incoming_s2/GTDB_R232_DELTA/`, `fail=0`, *measured*) |

Lists 21 and 22 (card R-15) are batch 7, the two CNGBdb sets. `ftp.cngb.org` refuses https (port 443, measured
2026-11-26), so their URLs are `ftp://`, which `fetch_to_tower.sh` takes only where the `sources.yaml` form a URL matches
is itself `ftp://` (DEC-81 (5)); curl is then held to `ftp` (`--proto =ftp --proto-redir =ftp`). `GPB_PHAGE` (104
files) runs first. `EEMC1` is 75,085 files, one FTP transfer each: run it with `--pause 0` (the default pause of 1 s
alone would add about 21 h, *derived*: 75,085 s), and only after the lists of cards R-12 and R-14 (01 to 20) and list 21.
Its 74,999 bins land in 256 directories `batch7_cngb/EEMC1/assemblies/<2 hex>/`, as the batch-7 list laid them out, each
with its own `SHA256SUMS` and `SOURCE_URLS.tsv`. Its `--check` took 2.83 s on the laptop (*measured*) because the two
batch-7 entries stand first in `sources.yaml`; with them last it had not ended after 33 min.

The `EUK_Y1000` line of `18_later_rescue.tsv` must not run before card R-13 is merged. Until then the script removes a
file whose md5 matched when its archive test fails, and that is how batch 3 lost this file. Run the rescue list only after
the merge.

## Running

On `tower`, from a checkout of the tree that has these lists:

```
sh scripts/orchestrator/fetch_to_tower.sh --check --sources sources.yaml scripts/orchestrator/tower_jobs/<list>.tsv
sh scripts/orchestrator/fetch_to_tower.sh --sources sources.yaml scripts/orchestrator/tower_jobs/<list>.tsv
```

### Several connections (`--jobs N`, card R-22)

`--jobs N` (1 to 8, default 1) fetches N files of the lists at a time, each by its own worker process over its own
connection, inside the one run that holds the destination's lock. Use it for a list of many small files from one host,
where the time goes into opening a connection for each file rather than into moving bytes: `EEMC1` (list 22) landed 325
files in its first 124 minutes at one connection, about 23 s a file (*measured*, `tower`, 2026-11-27, card R-22's
"Why"). For a few large files it gains little. A provider's stated connection limit comes first: for CNGB and NCBI ftp
stay at 4 unless the provider says more. `--pause` is taken by each worker after each file it lands, so keep `--pause 0`
for list 22.

```
sh scripts/orchestrator/fetch_to_tower.sh --sources sources.yaml --pause 0 --jobs 4 scripts/orchestrator/tower_jobs/22_later_batch7_EEMC1.tsv
```

Every rule of one connection holds per file. The log keeps one whole line per file, in the order files end, not in list
order, and the run's last line counts `ok`, `skip` and `fail` over all workers. A `STOP` file ends each worker before its
next file. `TERM` or `INT` ends every worker and its transfer, removes their `.partial` files and releases the lock; a
rerun fetches what is missing. `--jobs` above 1 needs bash 4.3 or later and is refused on an older bash.

The lock (`.fetch_to_tower.lock`) names the run, its workers and each open transfer (`pid`, `workers`, `curl.<K>`), and
a new run refuses it while any of them lives. Pids can be reused, so after a run was killed with `SIGKILL` look for
leftover workers and `curl` processes (`ps`) before you clear a lock by hand. curl's own error messages (`-S`) go to
stderr outside the line lock: each is a whole line, but their order against the run's lines is not kept. A run killed
with `SIGKILL` also leaves its temporary directory (`fetch_to_tower.XXXXXX` under `$TMPDIR` or `/tmp`) behind.

A job already in its directory's `SHA256SUMS` is skipped. Two lists write into directories that already hold landed
files: `12_later_batch6b_direct.tsv` (`RNA_VIROID/`) and `18_later_rescue.tsv` (`DSV70/`, `EUK_Y1000/`). None of
their jobs has landed. The lock of `fetch_to_tower.sh` does not see the old `_fetch_batch2.sh` runs of batches 4 and 5.

### Gentle next-wave chain (`DEC-88 (1)`, card C-85)

Lists `23` to `27` (`41,134` jobs, *measured*, 2026-11-27; details in
[`planning/measurements/2026-11-27_c85_tower_fetch_queues.md`](../../../planning/measurements/2026-11-27_c85_tower_fetch_queues.md))
are run serially behind `after_chain_retry20.sh` via
[`../after_retry20_gentle_chain.sh`](../after_retry20_gentle_chain.sh) so `tower` stays responsive to other services:
every `fetch_to_tower.sh` call runs under `ionice -c 3` and `nice -n 19`, capped at `--jobs 2 --pause 1` for
multi-file lists (`23, 24, 25, 27`) and `--jobs 1 --pause 1` for `26_r26_11_6_globdb_r232.tsv`, checking `$DEST/STOP`
before each list.
