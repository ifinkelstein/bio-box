# SPIRE `SPX2+`: tranches 2 to 16 by habitat yield, a probe of samples without a size, job lists for `tower`

Card C-98 (DEC-106 (1), DEC-107), 2026-12-08. The selection ran on `wilkcomp02` in the test image
(`/stor/home/if2453/bio-box/images/bio-box-test_faec1f4.sif`), with the tree of branch `task/C-98` mirrored to
`/tmp/if2453/ci/C-98`, under a `systemd-run --user --scope` of 32 GB at `nice 19` and `ionice -c 3`, one process.
It read SPIRE's tables of card C-42 in `/tmp/if2453/s3/spire/tables/` (the study TSVs, `studies.html`, the API
sample pages and the genome table, as tranche 1 read them) and wrote only to `/tmp/if2453/c98/`. Nothing was fetched.
Script `scripts/orchestrator/c98_spire_tranches.py`; tests `tests/r1/test_c98_spire_tranches.py`. The outputs are
beside this note in [`2026-12-08_c98_spire_tranches/`](2026-12-08_c98_spire_tranches/).

Labels (AGENTS §6): *measured* (host, date and file or command named), *derived* (formula and inputs), *estimate*.

## 0. Summary

- **Remainder after `SPX1`** (*estimate*, `summary.json`): 89,584 samples with a published size, 22.528 Tbp
  assembled, **5,170.85 Gbp at 5 kb and more**, 362.2 M contigs at 5 kb and more, 6,976.6 GB to download. The card
  and `CATALOG_GOAL.md` had 3.76 Tbp (*derived*: 23.35 Tbp x the pilot's pooled 16.12%): the estimate is 1.375 times
  that. Reported before this run (first selection, pilot left out: 5,119.0 Gbp, 1.361 times); the PI accepted it
  (DEC-107 (1)). See §3.
- **15 tranches**, numbered 2 to 16, each at most 350 Gbp at 5 kb and more and 1 TB to download (*estimate*).
  **Tranches 2 to 5 are to be fetched** (aquatic, anthropogenic, terrestrial, and the 2,174 host-associated samples
  tranche 5 holds): 29,697 samples, 1,399.25 Gbp at 5 kb and more, 3,363.2 GB to download (*estimate*). Tranches 6 to
  16 (host-associated, and air at the end) are held until the yield of the first `SPX2` stages is measured.
- **The pilot's samples are back** (DEC-107 (2)): 903 of the 988 pilot samples not in `SPX1` are in tranches (649 in
  tranches 2 to 5), with their measured values; the other 85 have no published size.
- **Probe of samples without a published size** (DEC-107 (3)): 100 of 6,179 (unlabelled 44, host-associated 31,
  terrestrial 11, aquatic 7, anthropogenic 7). The pilot fetched 85 such samples and **75 of them had an assembly**
  (*measured*, §4).
- **Job lists** (§6): `28_spx2_probe_nosize.tsv` (100), `29_spx2_tranche_2.tsv` (5,235), `30_spx2_tranche_3.tsv`
  (8,469), `31_spx2_tranche_4.tsv` (9,528), `32_spx2_tranche_5.tsv` (6,465 jobs). `fetch_to_tower.sh --check --sources
  sources.yaml` on the five: exit 0, `check: 29797 URLs, all covered by sources.yaml; nothing fetched`, every URL
  matched to entry `spire_tranches_spx2` (*measured*, wilkcomp02, 2026-12-08). Not launched.
- **The host-associated estimate is not validated** (§3.2): check it on the first host-associated tranche before more
  are fetched (DEC-107 (5)).

## 1. The rule (the module's docstring; `summary.json` has it word for word)

1. Universe: the 96,067 SPIRE v1 study samples (`c42_select.merge_sample_tables`), as tranche 1.
2. Level-1 habitats by card C-42's measured novel NR50 clusters per Gbp
   (`2026-11-18_spire_pilot/novelty/novelty_by_habitat1.tsv`, *measured*, contigs of 1.5 kb and more), highest first:

   | Rank | Habitat | Novel NR50 per Gbp | Study samples | In tranches | No published size |
   |---:|---|---:|---:|---:|---:|
   | 1 | unlabelled | 493,912 | 3,846 | 0 | 3,846 |
   | 2 | aquatic | 465,323 | 11,141 | 10,866 | 113 |
   | 3 | anthropogenic | 425,040 | 9,662 | 9,555 | 107 |
   | 4 | terrestrial | 407,439 | 7,492 | 7,102 | 248 |
   | 5 | host-associated | 269,797 | 63,909 | 62,044 | 1,865 |
   | 6 | air | 90,814 | 17 | 17 | 0 |

   (*measured* counts, `summary.json`; `SPX1`'s 162 aquatic and 142 terrestrial samples are in neither column.)
3. Within a habitat, tranche 1's order (`c48e_select.tranche_order` on that habitat alone, seed 20261120): studies in
   turn within a level-2 stratum, strata interleaved by Webster's divisor method on sqrt(N_h). Webster's sequence
   restricted to some strata is the sequence of those strata alone (a merge of decreasing quotients), so aquatic and
   terrestrial keep tranche 1's joint order. Check (*measured*): order ranks 1 to 162 are exactly `SPX1`'s 162
   aquatic samples, so tranche 2 starts at rank 163; the test checks the restriction against tranche 1's function and
   every prefix of the other habitats against an independent sort of all Webster quotients.
4. Bases and contigs at 5 kb and more per sample (*estimate*): `c48e_select.estimate_5k` (ratio of sums over the 15
   pilot samples nearest in ln(N50), times the published size; a pilot sample keeps its measured values). Pools:
   aquatic and terrestrial together (452 pilot samples, tranche 1's pool), anthropogenic (199), host-associated (279),
   air (4).
5. Download bytes per sample (*estimate*): published size x 0.30968 bytes per assembled base (*derived*:
   75,267,693,104 bytes of `SPX1` on the wire / 243,047,507,220 bp assembled, both *measured*,
   `2026-11-20_spire_tranche_1.md`).
6. `SPX1`'s 304 samples are excluded (`--exclude`); the order is not recomputed. A tranche is the longest run of the
   order from where the previous ended within **350 Gbp at 5 kb and more** (*derived* cap of the card: about one
   release's lead) and **1 TB to download** (DEC-107 (4)). A sample over a cap alone is refused (none was).
7. The probe (§4).

The run was repeated into a second directory: `SHA256SUMS` was byte-identical (*measured*, `cmp`).

## 2. The tranches (`tranches.tsv`; *estimate* unless marked)

"Card rule" is the card's 2.1 GB per stored Gbp (*derived*: 75,267,693,104 B / 35.69 Gbp stored of `SPX1` = 2.109 GB
per Gbp) times the tranche's Gbp at 5 kb and more; "per sample" is §1 item 5.

| Tranche | Samples | Habitats (samples) | Strata | Studies | Pilot samples | Assembled Tbp | Gbp >= 5 kb | Download GB, per sample | Download GB, card rule | State |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | 5,235 | aquatic 5,235 | 10 | 118 | 149 | 2.416 | 349.90 | 748.2 | 737.9 | job list 29 |
| 3 | 8,469 | aquatic 5,631, anthropogenic 2,838 | 12 | 132 | 171 | 3.201 | 350.00 | 991.1 | 738.1 | job list 30 |
| 4 | 9,528 | anthropogenic 6,717, terrestrial 2,811 | 13 | 125 | 203 | 2.867 | 349.55 | 887.9 | 737.2 | job list 31 |
| 5 | 6,465 | terrestrial 4,291, host-associated 2,174 | 11 | 451 | 126 | 2.377 | 349.80 | 736.0 | 737.7 | job list 32 |
| 6 | 4,872 | host-associated | 2 | 394 | 31 | 1.369 | 349.95 | 423.8 | 738.0 | held |
| 7 | 5,333 | host-associated | 2 | 339 | 25 | 1.270 | 349.87 | 393.2 | 737.9 | held |
| 8 | 5,317 | host-associated | 1 | 264 | 23 | 0.998 | 349.98 | 309.0 | 738.1 | held |
| 9 | 5,372 | host-associated | 1 | 203 | 17 | 0.981 | 349.91 | 303.8 | 738.0 | held |
| 10 | 5,463 | host-associated | 1 | 154 | 26 | 0.989 | 349.90 | 306.4 | 737.9 | held |
| 11 | 5,481 | host-associated | 1 | 110 | 23 | 1.047 | 349.95 | 324.2 | 738.0 | held |
| 12 | 5,836 | host-associated | 1 | 81 | 20 | 1.132 | 349.92 | 350.6 | 738.0 | held |
| 13 | 6,020 | host-associated | 1 | 59 | 23 | 1.161 | 349.93 | 359.4 | 738.0 | held |
| 14 | 6,441 | host-associated | 1 | 33 | 24 | 1.099 | 349.83 | 340.4 | 737.8 | held |
| 15 | 6,854 | host-associated | 1 | 16 | 26 | 0.913 | 349.97 | 282.7 | 738.1 | held |
| 16 | 2,898 | host-associated 2,881, air 17 | 2 | 9 | 16 | 0.710 | 272.39 | 220.0 | 574.5 | held |
| **2 to 5** | **29,697** | | | | **649** | **10.861** | **1,399.25** | **3,363.2** | **2,950.9** | **fetch** |
| **All** | **89,584** | | | | **903** | **22.528** | **5,170.85** | **6,976.6** | **10,905.0** | |

The download cap decided where tranche 3 ends (991.1 GB; the next sample would have passed 1 TB); the 350 Gbp cap
decided the others. The two download rules agree within 2% for tranches 2 and 5; the per-sample rule gives 1.34 and
1.20 times the card's for tranches 3 and 4, and 0.38 to 0.57 times for the host-associated tranches 6 to 16, whose
assemblies hold more of their bases in long contigs (`2026-11-18_spire_pilot.md` §3.1: 27.35% at 5 kb and more
against 13.90% aquatic, *measured*). The per-sample rule follows each sample's own size and is the one the caps use.

**`tower`** (*measured*, `df -h /mnt/user`, 2026-12-08, the card): 15 TB free. Tranches 2 to 5 and the probe take
about 3.4 TB (*derived*), leaving about 11.6 TB, above the 5 TB floor at which the chain stops.

### 2.1 How the tranches moved when the pilot's samples came back (DEC-107 (2))

The first run of the day left the pilot's 1,000 samples out with `SPX1`'s (the card's step (1)); the second, above,
excludes `SPX1`'s 304 only. *Estimate*, both from `c98_spire_tranches.py run` on wilkcomp02:

| | Pilot left out | Pilot back in | Change |
|---|---:|---:|---:|
| Samples in tranches | 88,681 | 89,584 | +903 |
| Gbp at 5 kb and more | 5,119.01 | 5,170.85 | +51.84 (the pilot samples' measured 51.84 Gbp) |
| Download GB (per sample) | 6,876.6 | 6,976.6 | +100.0 |
| No published size | 6,094 | 6,179 | +85 (pilot samples) |
| Tranche 2 | 5,299 samples, ranks 163 to 5,614, 349.83 Gbp, 751.4 GB | 5,235, ranks 163 to 5,397, 349.90 Gbp, 748.2 GB | ends 217 ranks earlier |
| Tranche 3 | 8,678: aquatic 5,331, anthropogenic 3,347; 996.1 GB | 8,469: aquatic 5,631, anthropogenic 2,838; 991.1 GB | aquatic ends inside it either way |
| Tranche 4 | 9,102: anthropogenic 6,012, terrestrial 3,090 | 9,528: anthropogenic 6,717, terrestrial 2,811 | |
| Tranche 5 | 6,443: terrestrial 3,816, host-associated 2,627 | 6,465: terrestrial 4,291, host-associated 2,174 | 453 fewer host-associated |
| Tranche 16 | 2,080 samples, 220.21 Gbp | 2,898 samples, 272.39 Gbp | still 15 tranches |

The habitat boundaries move by a few hundred samples because each tranche keeps its 350 Gbp; no tranche was added.
The pilot's selection files are kept (`select/pilot_selection.tsv`); the 12 pilot samples in `SPX1` stay excluded.

## 3. Against the estimates of the card (AGENTS §6)

| Quantity | Card or plan | This run | Ratio | Label |
|---|---:|---:|---:|---|
| SPIRE left at 5 kb and more | 3.76 Tbp (all of SPIRE, *derived*) | 5.171 Tbp (after `SPX1`) | 1.375 | *estimate*; accepted by DEC-107 (1) |
| Download for all of `SPX2+` | 7.9 TB (*derived*, 3.76 x 2.1) | 6.98 TB per sample; 10.91 TB by the card's rule | 0.88; 1.38 | *estimate* |
| Aquatic and terrestrial left at 5 kb and more | 958.6 Gbp (tranche 1's remainder, *estimate*) | 958.60 Gbp (520.30 + 438.29) | 1.000 | *estimate*; the same estimator and pool, so they should agree. The first run, with the pilot's 447 aquatic and terrestrial samples outside `SPX1` left out, gave 932.0 Gbp |

### 3.1 Why the 3.76 Tbp was low

3.76 Tbp is 23.35 Tbp x 16.12%, the share at 5 kb and more of the pilot's bases taken together
(`2026-11-18_spire_pilot.md` §7.2). The pilot drew habitats in proportion to sqrt(N_h), so host-associated samples
are 62.6 of its 341.5 Gbp (18%, *measured*) but 12.37 of the 22.53 Tbp left after `SPX1` (55%, *measured*, published
sizes). Their share at 5 kb and more is 27.35% in the pilot and 31.9% here (*derived*: 3,943.9 / 12,369.8 Gbp),
against 11.5% for aquatic and 11.1% for terrestrial (*derived* from `summary.json`). The pooled share under-weights
the habitat with the most bases in long contigs.

### 3.2 The host-associated estimate is not validated (DEC-107 (5))

The nearest-N50 estimator was checked only on the pilot's 452 aquatic and terrestrial samples (tranche 1's
`estimate_validation.json`: 0.997 of the measured bases over all, 5th to 95th percentile 0.958 to 1.034 for 300
samples). For host-associated samples it learns from 279 pilot samples, 235 of them animal host, and it was not
checked. The first host-associated samples fetched are tranche 5's 2,174 (their estimates are the rows of
`tranche_5/selection.tsv` with `habitat` host-associated); their measured bases at 5 kb and more are to be compared
with the estimate before tranche 6 is fetched. A miss over 20% stops the chain (AGENTS §9).

## 4. Samples without a published size, and the probe (DEC-107 (3))

6,179 samples have no `assembly_bp` in SPIRE's API table (*measured*): unlabelled 3,846 (all of that habitat), host-
associated 1,865, terrestrial 248, aquatic 113, anthropogenic 107. They are in `no_assembly_size.tsv` and in no
tranche; no estimate of their bases is made until the probe lands.

**What the pilot measured of them** (*measured*: the pilot's `contigs/sample_contig_stats.tsv` joined to this run's
list, `summary.json` `pilot.no_size_pilot_measured_by_habitat`):

| Habitat | Pilot samples without a size | With an assembly | Assembled Gbp | Gbp at 5 kb and more |
|---|---:|---:|---:|---:|
| unlabelled | 59 | 56 | 2.864 | 0.844 |
| host-associated | 8 | 8 | 1.626 | 0.709 |
| terrestrial | 13 | 6 | 1.334 | 0.074 |
| anthropogenic | 3 | 3 | 0.653 | 0.072 |
| aquatic | 2 | 2 | 0.037 | 0.008 |
| **All** | **85** | **75** | **6.514** | **1.707** |

The pilot's 10 empty answers (HTTP 404) are all among these 85. Tranche 1's note (§2 item 1) says all seven aquatic or
terrestrial samples without a size the pilot requested answered 404; this run finds 15 such pilot samples, of which 7
were empty and 8 had an assembly. So a missing size does not mean a missing assembly.

**The probe** (`probe_nosize/selection.tsv`, seed 20261208): from the 6,094 samples without a size that are not
pilot samples (the pilot fetched those already), 100 samples. Habitats get their share by Webster's divisor method
on the square root of their available samples; within a habitat, level-2 strata are interleaved the same way and
studies taken in turn (`c48e_select.order_stratum`); the list runs in habitat yield order, unlabelled first.

| Habitat | Available | In the probe |
|---|---:|---:|
| unlabelled | 3,787 | 44 |
| host-associated | 1,857 | 31 |
| terrestrial | 235 | 11 |
| aquatic | 111 | 7 |
| anthropogenic | 104 | 7 |

Download size not estimated (no published size). At the pilot's measured mean for these samples (6.514 Gbp / 75,
*derived* 86.9 Mbp each) and §1 item 5's rate it would be about 2.7 GB (*estimate*).

## 5. Files (`2026-12-08_c98_spire_tranches/`, `SHA256SUMS`)

| File | sha256 |
|---|---|
| `tranche_2/selection.tsv` | `694c246bb192283b5ab44ccaf13294a7913a2be26a222531bc989227aff3ad8d` |
| `tranche_3/selection.tsv` | `1577cc1c95f2d940cd15161de5154f51489969da6a3c16bca8f2614aea1d87ab` |
| `tranche_4/selection.tsv` | `87ef6160142f067d900d4e51fc0c9d2013438040dcde94b81d982bcf12fad00f` |
| `tranche_5/selection.tsv` | `4442bef574b503b2075874577a086bd0767805a680fdcee8dc8c8527cc9779e6` |
| `probe_nosize/selection.tsv` | `169b62566c7f3b45edc1779e471d0652e06a52fbb44bd22e314a47cbf99faa82` |
| `tranche_6/` to `tranche_16/selection.tsv` (held) | in `SHA256SUMS` |
| `tranches.tsv` | `482fa10c56d30be40efefee9ab976101cd490bb5cb17da592b4db677c5656b07` |
| `no_assembly_size.tsv` | `fb84b0b5f24e352a8860ba6596d87b51af8b9976b50352e0e179ea34c7e1404c` |
| `summary.json` | `cd4d4131da90674272deb7f39886a06cdedf280b0760bbb5761e308172fb2756` |

A selection row carries the order rank, sample, study, habitats and their rank and yield, the stratum count and rank,
the published size and N50, the estimates at 5 kb and more and their source and pool, the download estimate, the
tranche and running sums. The directory is 18,131,330 bytes (*measured*, `du -sb`); held tranches are kept so that
their job lists can be written later without rerunning.

## 6. Job lists (`scripts/orchestrator/tower_jobs/`)

Written by `c98_spire_tranches.py jobs` on the pod in the image. Five fields per line (`fetch_to_tower.sh`): the
directory `SPIRE_SPX2/<tranche_k or probe_nosize>`, `<sample_id>.fa.gz`,
`https://spire.embl.de/download_assembly/<sample_id>` (no sample id needed quoting), `-` (no md5 published),
`CC BY-SA 4.0`. Three comment lines head each: what it is, how to run it, and the selection's sha256.

| List | Jobs | Lines | Run order |
|---|---:|---:|---|
| `28_spx2_probe_nosize.tsv` | 100 | 103 | first: small, and it informs the no-size estimate |
| `29_spx2_tranche_2.tsv` | 5,235 | 5,238 | then serially |
| `30_spx2_tranche_3.tsv` | 8,469 | 8,472 | |
| `31_spx2_tranche_4.tsv` | 9,528 | 9,531 | |
| `32_spx2_tranche_5.tsv` | 6,465 | 6,468 | |

To run on `tower` (card step (4); not done by this session): each list with `fetch_to_tower.sh --sources sources.yaml
--jobs 1 --pause 1` under `nice -n 19` and `ionice -c 3`, one list after another, stopping the chain if `tower` has
under 5 TB free. At `SPX1`'s 11.4 MB/s (*measured*, one connection) tranches 2 to 5 would take about 82 h of
transfer plus about 8.3 h of pauses (*derived*: 3,363.2 GB / 11.4 MB/s; 29,697 x 1 s).

`fetch_to_tower.sh --check --sources sources.yaml` over the five lists in one run (every line of every list is checked
before the total is printed): exit 0, `check: 29797 URLs, all covered by sources.yaml; nothing fetched`, 29,797 lines
`match spire_tranches_spx2 ...` (*measured*, wilkcomp02, 2026-12-08, in the test image). The entry stands before
`spire_pilot_assemblies`, which has the same URL form, so that the check names it.

## 7. Open points

1. The no-size samples: the probe's measured sizes decide how the other 6,079 are estimated (DEC-107 (3)).
2. The host-associated estimate: compare tranche 5's 2,174 host-associated samples with their estimate before
   tranche 6 (§3.2).
3. `tower_jobs/README.md` is not in the card's files and does not yet list lists 28 to 32.
