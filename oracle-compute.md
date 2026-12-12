# Oracle Cloud (`OCI`) Bare-Metal Burst Guide (`oracle-compute.md`)

End-to-end operational runbook and measured account record for bursting `bio-box` stage waves and rolling releases (`r26.12.1` and later) onto dedicated single-tenant Oracle Cloud Infrastructure (`OCI`) Bare Metal, staged directly from `tower` (`root@tower:/mnt/user/research-bulk/bio-box/`) at full CPU (`nice 0`, `72` threads) and I/O (`BIOBOX_IO_CLASS=best-effort`) priority.

*Number labeling convention (`AGENTS.md` §6): every number carries its provenance label — **measured** (host/API, date, command), **published** (Oracle Cloud list price / hardware spec), **derived** (formula and inputs), or **estimate**.*

---

## 1. Tenancy, Budget Guard, Pay-As-You-Go Upgrade & Dynamic Limit Unblock

### 1.1 Tenancy & Budget Guard (`2026-12-02`)

| Item | Value | Source |
|---|---|---|
| Tenancy name | `finkelsteinlab` | *measured*, OCI Console, `2026-12-02` |
| Tenancy / root compartment OCID | `ocid1.tenancy.oc1..aaaaaaaaxezdst3qhpmdpa3zrfx5qjfubit62iii5pwby736j75vmdgkmipa` | *measured*, OCI IAM API, `2026-12-02` |
| Home region | `us-ashburn-1` (`US East (Ashburn)`, ADs `AD-1`, `AD-2`, `AD-3`) | *measured*, OCI Console, `2026-12-02` |
| Initial promotional credit | `$300.00` USD (valid 30 days; preserved across PAYG conversion) | *published* / *measured*, OCI Billing, `2026-12-02` |
| Payment method | UT Austin ProCard (attached `2026-12-02`; note UT ProCard MCC cloud/software scrutiny effective Dec 2026 — retain itemized OCI invoices and terminate instances immediately after each burst) | *measured*, `2026-12-02` |
| Monthly budget guard | **`free-trial-guard`** (`$250.00`/month recurring on root compartment `finkelsteinlab`, OCID `ocid1.budget.oc1.iad.amaaaaaax6leg7yakmijyawaib2yihuj32g7n5xgkyxa2wq56heaxk6qig4a`) | *measured*, OCI Cost Management API, `2026-12-02` |
| Budget raised (`2026-12-08`, PI-approved) | `free-trial-guard` amount `$250` -> **`$500`**/month; the alert rules are percentages, so they now fire at `$400` and `$500` actual and `$500` forecast. Spend at the change: `$0.50` actual, `$2.17` forecast for December | *measured*, `oci budgets budget budget update` / `alert-rule list`, Cloud Shell, `2026-12-08` |
| Promotional credit (`2026-12-08`) | Subscription `100001000526357` (Universal Credits): total commitment `$300.00`, consumption `$0.50`, overage `$0.00`; renewal date `Dec 31, 2026` (the credit's end; the console shows no other expiry) | *measured*, OCI Billing > Subscriptions, `2026-12-08` |
| Active email alert rules (`ilya@finkelsteinlab.org`) | 1. **`80%` Actual Spend** (`$200.00`)<br>2. **`100%` Actual Spend** (`$250.00`)<br>3. **`100%` Forecasted Spend** (`$250.00`) | *measured*, OCI Budget Alert Rules, `2026-12-02` |

### 1.2 Pay-As-You-Go Conversion & New-Account `Dynamic` Throttle (`2026-12-02`)

1. **Free Trial (`Promo`) baseline limits (*measured*, `us-ashburn-1`, pre-upgrade `2026-12-02`):**
   - `standard-e5-core-count = 13` OCPUs, `standard-e5-memory-count = 208` GB, `total-storage-gb = 30,720` GB (`30 TB`)/AD, all `BM.*` shapes `0`, and `limitIncrease: false` (`"Your tenancy is not eligible to submit a limit request"`).
2. **Pay As You Go (`PAYG`) conversion (*measured*, `2026-12-02`):**
   - `GET /20230301/compartments/.../capabilities?accountInfoOnly=true` confirmed `promotionStatus: "converted_to_paid"`, `freeTierOnly: false`, `accountStatus: "active"`, `limitsProvisioned: true`, `limitIncrease: true`, and `total-storage-gb = 61,440` GB (`60 TB`)/AD.
3. **Post-conversion `Dynamic` limit anti-abuse hold & Service Limit Increase ticket:**
   - Immediately after same-day Free-Trial-to-PAYG conversion, OCI sets `optimized3-core-count` and `standard-e6-core-count` to **`Service Limit: Dynamic`** in the UI (raw API caps `46` OCPUs / `1,666` GB for `Optimized3` and `83` OCPUs / `1,250` GB for `Standard.E6`, *measured* `2026-12-02`).
   - Calling `POST /20160918/instances` for `BM.Optimized3.36` in `AD-1`, `AD-2`, and `AD-3` returned HTTP `400` `LimitExceeded` (`opc-request-id: csid26b7e67343f8a02acf458e47827a/861a9341f769417b958034973504c191/415F67704C0EE7FFA0787AC98D19CA0F`, *measured* `2026-12-02`):
     > `"Your resource creation has been temporarily reduced. To unblock resource creation, please file a service limit increase request so that our support team can assist with restoring your resource creation capability."`
   - **Submitted Service Limit Increase Request (`2026-12-02 20:57:23 CST` / `2026-12-03 02:57:23 UTC`):**
     - **Request Name:** `Unblock BM.Optimized3.36 Compute Creation - UT Austin Genomics`
     - **Request OCID:** `ocid1.limitsincreaserequest.oc1.iad.amaaaaaax6leg7ya7dseqig5glm2yxv2wc2q4sbtpmq6dy74olfx74lxrdnq`
     - **Requested Items (`Compute`, `us-ashburn-1`):** `optimized3-core-count = 72` and `optimized3-memory-count = 1024` in both `AOAR:US-ASHBURN-AD-1` and `AOAR:US-ASHBURN-AD-2`.
     - **Status Check URL:** `https://cloud.oracle.com/support/limit-increases/ocid1.limitsincreaserequest.oc1.iad.amaaaaaax6leg7ya7dseqig5glm2yxv2wc2q4sbtpmq6dy74olfx74lxrdnq?region=us-ashburn-1`
     - **Oracle replies:** boilerplate "being reviewed" acknowledgements on `2026-12-03 08:47 UTC` and `2026-12-04 08:06 UTC`; status still `In Progress` (*measured*, OCI console, `2026-12-04`).
     - **Customer comment added `2026-12-04 17:36:43 UTC` (PI-approved text):** narrows the ask to one instance (`optimized3-core-count = 36`, `optimized3-memory-count = 512` in either `AD-1` or `AD-2`); purpose stated as university research computing on public data sets; a pilot of about a week, with a later scale-up filed as a new request; SSH only, no public services, no mining, terminate when done; pilot spend under `$1,000` (*estimate*, PI). Note the pilot ceiling exceeds the `$250` `free-trial-guard` budget of §1.1, which must be raised before the burst.
   - **Second request via the Limit Request Form (`2026-12-04`, PI-approved):** name `BM.Optimized3.36 pilot - UT Austin Finkelstein Lab`, OCID `ocid1.limitsincreaserequest.oc1.iad.amaaaaaax6leg7yayxsw633sre455sqzskfc5nl3jbngvlnq4ihv75rmh7gq`, items `optimized3-core-count = 36` and `optimized3-memory-count = 512` in `AOAR:US-ASHBURN-AD-1`, status `IN_PROGRESS`. Justification (the form caps it at 500 characters) carries the same content as the comment above plus the lab website, the PI's email and Google Scholar link. The API echoed `currentValue: 46` for the core limit with `isDynamic: true` and `isEligibleForLimitIncrease: false` (*measured*): the numeric cap already exceeds one instance, so the block is the dynamic anti-abuse hold, which only Oracle can lift.
   - **VM fallback probe (`2026-12-04 17:53 UTC`, PI-approved):** `oci compute instance launch` from Cloud Shell for `VM.Standard.E6.Flex` (`64` OCPU / `512 GB`, `AD-1`, `Canonical-Ubuntu-24.04-2026.11.05-0`, `biobox-vcn` public subnet) returned HTTP `400` `LimitExceeded` with the same "resource creation has been temporarily reduced" message (`opc-request-id: 73C7C7BFE3B44062A56CA1677830D0C5/B42B84C878B63D342CFE126B49414453/DCD4080197218BDA9CD5AC522CD38BC2`, *measured*). The hold covers the E6 VM fallback too; nothing was created.
   - **Small VM probe (`2026-12-04 ~18:00 UTC`, PI-approved):** `VM.Standard.E6.Flex` at `2` OCPU / `16 GB` in `AD-1` launched (*measured*). The first attempt (`biobox-e6-probe2`) terminated itself because the CLI query picked the VCN's private subnet (`Public IP addresses are prohibited in this subnet`); use the public subnet `ocid1.subnet.oc1.iad.aaaaaaaaphdeoeoxwuh54duo6hn7rga6tfb6bbtkl2546ac3gc5h7jlq2heq`. The second (`biobox-e6-probe3`, `ocid1.instance.oc1.iad.anuwcljrx6leg7ycrbsw2c77mjtwsii3p2mir2bwgppxaeicvjd64m2uxxyq`, public IP `150.136.209.178`) reached `RUNNING`, and SSH as `ubuntu` from the PI laptop worked: `4` vCPUs, `15 GB`, `x86_64`, Ubuntu `24.04.5` (*measured*). So the hold caps instance size, not creation; the largest size allowed is not yet known. Cost while running: `~$0.09/h` (*derived*: `2 x $0.030 + 16 x $0.002`).
   - **Second request not approved (`2026-12-04 21:05:45 UTC`, *measured*, OCI console):** status `Not approved`. Oracle's comment: they cannot raise Dynamic limits "at this time as a new pay-as-you-go customer"; Oracle provides a certain amount of resources during the first `90` days of an account, after which more may be requested; to raise limits sooner, contact an Oracle Sales representative (`https://www.oracle.com/corporate/contact/global.html#americas`). Ninety days from the `2026-12-02` tenancy is about `2027-03-02` (*derived*), after the `$300` credit expires (`~2027-01-01`, §1.1). The first request (`...4lxrdnq`) was still `In Progress` at the same check.
   - **Probe instances cleaned up (`2026-12-04 ~23:20 UTC`):** `biobox-e6-probe3` shut down from inside, then terminated from Cloud Shell with `--preserve-boot-volume false`; `biobox-e6-probe2` and `biobox-e6-probe3` and both boot volumes list as `TERMINATED` (*measured*). No compute is left in the tenancy; `biobox-vcn` and the budget remain (no charge idle).
   - **Hold lifted (`2026-12-08`).** Oracle's comment on the first request (`...4lxrdnq`, `06:38:54 UTC`): they "increased the dynamic limits" and ask us to confirm before closing the ticket; status still `In Progress` (*measured*, OCI console). The console still labels the Optimized3 limits `Dynamic`; `oci limits resource-availability get` in `AOAR:US-ASHBURN-AD-1` gives (*measured*, Cloud Shell, `2026-12-08`): `optimized3-core-count` `138` available (`0` used), `optimized3-memory-count` `5,000` GB, `standard-e6-core-count` `250`, `standard-e6-memory-count` `3,750` GB, `standard-e5-core-count` `250`, `standard3-core-count` `187`, `dense-io-e5-core-count` `0`.
   - **`BM.Optimized3.36` probe (`2026-12-08`, PI-approved):** `oci compute instance launch` in `AD-1`, image `Canonical-Ubuntu-24.04-2026.11.05-0`, public subnet, no public IP, name `biobox-bm-opt3-probe` (`ocid1.instance.oc1.iad.anuwcljrx6leg7ycqnaebivj74aowrf2hpkoiwhy2vg46qaneswlcgtuzija`). Accepted `15:04:30 UTC`, `RUNNING` by `15:12:49 UTC` (provisioning `<= ~8 min`), terminated with `--preserve-boot-volume false` at `15:13`, `TERMINATED` by `15:15` (*measured*). No running instances after. Cost `~$0.40` (*derived*: `~9 min x $2.712/h`). The block of §1.2 is gone and `AD-1` had host capacity. Reply posted on `...4lxrdnq` (PI-approved text, `15:23:58 UTC`): "Confirmed, thank you. Please close the ticket."
   - **`r26.12.1` instance launched (`2026-12-08`, PI: "use both as a copy source to prestage r26.12.1 now"):** `biobox-bm-opt3-r26-12-1`, `ocid1.instance.oc1.iad.anuwcljrx6leg7ycd2secja43mtwke7tbnk34xutonytklkrgtnarhdkriyq`, `AD-1`, public IP `150.136.44.182`, both §3.2 keys. Launched `15:37:58 UTC`, `RUNNING` `15:41:41`, SSH up `~15:43` (*measured*). Host: `72` CPUs, `503 GiB`, local NVMe `nvme0n1` `SAMSUNG MZWLR3T8HBLS-00AU3` (`3.5 TiB` XFS, bound onto `/tmp`), Ubuntu `24.04.5`, Apptainer `1.6.0` (*measured*). §4.2 bootstrap done (first `apt` attempt hit the boot-time unattended-upgrades lock; rerun clean). Tree: `git archive` of `plan/task-cards` `0ea1a8d` in `/tmp/if2453/tree` (`TREE_COMMIT`). Runtime image sha256 `d67300aa…` matches (*measured*). **Billing runs from `15:37 UTC` at `$2.712/h` until Terminate (§7).**
   - **Prestage copies (`2026-12-08`, started `~15:45 UTC`), two sources at once:** (1) **pod** `/stor/work/Wilke/if2453/all-the-data/root_backups/` (every stage tar plus `root_rM2_20261114/`, `root_added_2026111{5,6}/`, `~446 GB` *derived* from `ls`) -> `/tmp/if2453/stage_tars/`, one `rsync` in `systemd-run --user --scope --unit=oci-prestage-r26121 -p MemoryMax=8G nice -n 19 ionice -c 3`, authenticated by the PI laptop's forwarded agent (the PI declined a new pod key; the laptop stays on until it ends); (2) **`tower`** `/root/tower_to_oci_r26121.sh` (detached `setsid nohup`, log `/root/tower_to_oci_r26121.log`): runtime, `added_lgrt1.tar`, `added_lpl1.tar`, `SHA256SUMS`, and the `24` input sets of §5.2 with the restaged paths. One stream each ran pod `52` MB/s and `tower` `15` MB/s; so more streams were added: a second pod stream (`oci-prestage-r26121-b`: `added_r26_11_4.tar` and `root_rM2_20261114/`) and two more on `tower` (`_rev.log`: `GBRMGD..MVEUKV` in reverse; `_mid.log`: `LR2`/`NX1`/`GV1` restaged, `SYM2`, `LRP1`, `MIR2`, `MV2`), for pod `104` and `tower` `68` MB/s together (*measured*, `du -sb` over 30 s, `15:50 UTC`). The limit is per stream (one TCP/SSH stream), not `tower`'s uplink. A later `rsync` over a file another stream already wrote skips it. The `tower` input streams all ended `DONE` by `16:18 UTC` with no failure; inputs total `62 GB` on the instance (*measured*; card A-29 Part 2 gave `~61.2 GB`). At `16:24 UTC` (PI: "do it anyway") three `tower` streams (`/root/tower_tars_assist.sh`, logs `/root/tower_tars_assist_t{1,2,3}.log`) took the root tars the pod streams reach last, in reverse order (`v3`, `v2`, `v1`, `pl1`, `h1`; `spx1`, `sym1`, `sat1`; `rM2` `l3`, `l2`): all streams together `188` MB/s into `stage_tars` (*measured*, `16:25 UTC`).
   - **Pod paths the scripts still need (found `2026-12-08`):** `stage_driver.sh:105` sets `PFAMDIR=/stor/scratch/Wilke/if2453/all-the-data/l0/refdb/pfam/38.2` unconditionally (the `PFAMDIR` exported in §5.3 and §6 reaches only `release_train.sh`), and `release_train.sh:54` defaults `TESTIMAGE` to `/stor/home/if2453/bio-box/images/bio-box-test_faec1f4.sif`, which `tower` does not hold. Host workaround, no code change: both copied from the pod to the same paths on the instance (`/stor` on the boot disk), sha256 `70263973…` (test image) and `2d82087b…` (`Pfam-A.hmm.gz`, equal to `tower`'s), plus `Pfam-A.seed.gz` (*measured*). A code fix (honour `PFAMDIR` in `stage_driver.sh`) needs its own card.
   - **Root restore script:** `/tmp/if2453/c46/oci_restore.sh` (sha256 of all `33` tars against `SHA256SUMS`, no file path in two tars, then `tar -xf` in build order into `/tmp/if2453/oci_root`), to run detached once the copies end. The restored root holds `r26.11.3` and `r26.11.4` live and `rM.1`'s files, which the pod has retired or removed (2026-12-05); that is more than the pod holds, not less.
   - **`r26.12.2` inputs prestaged from `tower` (PI, `2026-12-08 16:31 UTC`):** the `23` input sets of §8.2 step 3 (the `19` staged templates and `EXT2A`, `EXT2B`, `EXT2C`, `PHG2`) sit flat on `tower` under `sources/<STAGE>/`, each with the files its template's `SUM=` lines name plus `7`–`15` staging records (`SHA256SUMS`, `records.tsv`, `left_out.tsv`, `r232_status.tsv`, …; `271` in all), `~232 GB` in all (*measured*, `du`). **Copied and checked (`2026-12-08`):** the three streams ran `16:51–17:57 UTC`, all `DONE`, no failed set; on the instance all `83` `SUM=` files of the `23` templates match (`83` OK, `0` not OK, no stage without a template), `237,472,091,408` B in the `23` directories (*measured*, unit `oci-r26122-inputs-check`, log `/tmp/if2453/c46/r26122_inputs_check.log`). Three detached streams (`/root/tower_to_oci_r26122.sh`, logs `/root/tower_to_oci_r26122_s{1,2,3}.log`) wait for the `r26.12.1` tar-assist streams to end, then copy each set to `/tmp/if2453/s2/inputs/<STAGE>/` with the receiving `rsync` at `nice 19` and idle I/O. The templates are not promoted (that needs a card after `r26.12.1`: ownership and `EXPECT` lines against its root); the sums are checked against the templates' `SUM=` lines on the instance. This does not decide `r26.12.2`: §8.3's gates still do.
   - **Headless build (PI, `2026-12-08 ~16:35 UTC`: "make the r26.12.1 build completely autonomous with my laptop closed"; taken as the PI's go for the wave and the train of `r26.12.1`, not of `r26.12.2`).** (1) On the instance, unit `oci-r26121-pipeline` runs `/tmp/if2453/c46/oci_r26121_pipeline.sh` (log and step markers in `/tmp/if2453/c46/pipeline/`): wait for all `33` tars (none temporary, no `rsync` writing), `oci_restore.sh`, `bio-box releases` on the restored root, the `S0` gate (GRARE1's `rehearse/DONE`), `release_train.sh rehearse` in its own unit (`oci-r26121-train-rh`, as `DEC-82 (4)` asked before `r26.11.4`) while the wave runs, the `24`-stage wave (`stage_wave.sh "$P/wave.log" GRARE1 … GBRMGD`), `release_train.sh run --release r26.12.1` once the train rehearsal passed, `added_r26_12_1.tar` from the train's `root_added.tsv` (as `stage_driver.sh` backup does), then the sha256 of every tar written and `RELAY_READY`. Any failure writes `FAILED` and stops: no retry, no guard stop lifted (`DEC-64`, `DEC-82 (7)`). (2) On `tower`, `/root/tower_relay_r26121.sh` (log `/root/tower_relay_r26121.log`, detached) reads the pipeline's state every 10 min; at `RELAY_READY` it pulls each listed tar into `root_backups/` with `--ignore-existing`, checks its sha256 on `tower`, appends verified lines to `root_backups/SHA256SUMS.r26_12_1` (the main `SHA256SUMS` is left for the closeout), pulls the train's and pipeline's records into `oci_runs/`, and writes `RELAYED` on the instance. (3) Not automatic: terminating the instance (no OCI credentials on the instance or `tower`), the announcement, the worked-example records in the repository, and `r26.12.2`.
   - **Retire step added (PI, `2026-12-08 ~16:47 UTC`: "yes do").** The tars predate the pod's retirements, so the restore brings all `10` earlier releases back live with no `archived/` record, and every stage's `after` (and any unshared `before`) would verify all ten in full (*estimate*: `5`–`10` h over `24` stages, from `r26.11.3` alone adding `8.33` min per verify on the pod, A-30 note). The pipeline now runs `bio-box release retire --keep-latest 0` after the restore for each release, with the tars the pod's own `archived/release=<R>.json` names: `rN.1a`, `rN.1b`, `rN.1`, `rN.2`, `rN.3`, `rM.2` from `root_rM2_20261114/{l1_and_records,l2,l3}.tar`; `r26.11.1`–`r26.11.4` from `added_r26_11_<n>.tar`; each `--tar` local under `/tmp/if2453/stage_tars/`, each `--copy` `tower`'s, sha256 from `SHA256SUMS`. That matches the pod (all ten archived) and removes `~224 GB` (*derived* from the pod records' `removed_files`). OCI's records name OCI's local tar paths, not `/stor/work`. Clustering reuse (B-49) needs identical proteins, so `r26.12.1` loses nothing by `r26.11.4` being archived.
   - **Copies ended `16:55 UTC`; restore started `16:55:57`.** The pod's second stream exited 0 (`~16:49`). At `16:54` the pod's first stream was writing `added_r26_11_4.tar` again although the second had finished it (same size `104,552,407,040` B and mtime on both hosts, *measured*). Probable cause, not verified: `rsync`'s generator had queued the file while it was still missing. Its receiver (PIDs `4002`, `4003`) was killed with `SIGKILL`, which cannot rename its temporary file over the good one as `--partial` does on a normal interrupt; the temporary file was removed and the good copy's size and mtime were unchanged (*measured*). All `33` tars present; the restore's sha256 check covers every one.
   - **Restore, doctor and retire (`2026-12-08`, *measured*).** sha256 of all `33` tars OK in `101 s` (8 at once), `7,917` member lines with no file path in two tars, unpack `16:57:39–17:02:59` (`oci_root` `423G`). `releases.txt`: all `10` releases with manifests, `r26.11.4` latest (`6,719,966` genomes, `14,472,187` contigs, `245,081,508` proteins), plus `rM.1` without a manifest. Retire `17:03:06–17:30:50`, `70–260 s` per release: `314` files, `224,374,545,971` B removed (`r26.11.4` `108` files `104,549,597,932` B, `r26.11.3` `49` files `43,742,386,269` B; a few hundred KB below the pod's records for the same releases, `104,549,904,227` and `43,742,656,775` B, not yet explained). `/tmp` `894G` used, `2.7T` free after. During retire the host was near idle: load `~4` on `72` threads, one `python` at `~70%` of a core hashing tars at `~690 MB/s` read, NVMe `~50%` busy. Wave and train rehearsal launched `17:30:50 UTC`.
   - **Utilization log for optimizing OCI (PI, `2026-12-08`: "log everything with this release on OCI so that eventually we can optimize compute on this resource and ... accelerate releases on oci").** Unit `oci-r26121-metrics` (from `18:3x UTC`, `nice 10`, host `python3`, script `/tmp/if2453/c46/oci_metrics.py`) writes every `30 s` to `pipeline/metrics/samples.jsonl`: CPU split, CPUs more than half busy, load, memory, NVMe MB/s and busy share, network MB/s, `/tmp` use, each active unit's cgroup CPU time and memory peak, the wave's stage and the driver's live steps; every `5` min the top processes (`procs.jsonl`); every `10` min the stages' small records (driver logs, estimates, run records; no `tmp/`, no `rh/`, nothing `> 64 MB`) to `pipeline/stage_records/`. `tower`'s relay copies `pipeline/` into `oci_runs/pipeline_r26_12_1/`; the minutes after the relay are pulled by hand before Terminate. The release note will carry a per-stage and per-step table of wall time, CPU-min, threads used versus `72`, peak RSS, scratch and disk, and the idle share, as the basis of an acceleration card. First finding (*measured*, `GRARE1`): `stage ingest` runs one process (`ingest_in_batches: false`, estimate `50.0` CPU-min for `11.37 Gbp`) while `71` threads idle; with stages built one after another that is about `11 h` single-threaded over the wave (*derived*: `~4.4` CPU-min/Gbp x `151 Gbp`) and about `50 h` for `r26.12.2` (*derived*, `683 Gbp`).
   - **Per-stage overhead (*measured*, `driver.log`, `2026-12-08`).** `GRARE1` (`17:30:50–19:54:46`, `2 h 24 min`): estimate `2.0` min, before `11.9` min (full: first of the wave), run `115.9` min (steps: ingest `37.7` min / `39.8` CPU-min, genecall `48.5` / `154.7`, CRISPR `11.0` / `29.2`, IGR `0.5`, tapes `0.9`, the `12`-min hold included), after `12.9` min (snapshot `3.7`, `bio-box releases` over the `10` retired releases `9.2`: "always verifies every release in full", `stage_driver.sh:76`), check and backup `1.2` min. `GRARE2`: estimate `1.8` min, rehearse `25.1` min in full ("not shared: no full rehearsal of wave ... by another stage": `GRARE1`'s rehearsal was the `S0` gate, made before the wave), before `3.9` min (taken from `GRARE1`'s after), run from `20:25:33`. So each stage pays about `15–17` min of checks, plus `~25` min for the first stage of each conf kind (depth, gene-call mode, CRISPR, libraries). Candidates for a small card: skip the full verify of retired releases in `after`; rehearse each conf kind once before the wave.
   - **Tree swapped mid-wave (PI, `2026-12-08`: "Yes, go ahead with this recommendation").** `GRARE1..3` were built on `0ea1a8d`. Unit `oci-r26121-stop-after-grare3` wrote `oci_root/STOP` at `23:48:45 UTC`, one second after `GRARE3`'s `backup/DONE`; `LR2` had begun (estimate done `23:53:51`, rehearse saw `STOP`: "nothing started"); the wave exited `3`, the pipeline wrote `FAILED` (`23:53:51`) and the after-wave rehearsal unit exited. Actions on `ci/oci-swap-b83-b84` at `f2ba9e1` (`plan/task-cards` with `main` after PR #8, A-35 and A-35b, and B-83 and B-84 merged locally) passed (`7c7228b` also passed). Then: `tree` -> `tree_0ea1a8d`, `tree_f2ba9e1` -> `tree` (`TREE_COMMIT` checked), `STOP` and `FAILED` moved aside to `pipeline/{STOP,FAILED}.swap-20261209T0025Z` (the `FAILED` move by the PI, the auto-mode classifier having refused it to the session), the after-wave rehearsal unit restarted (`train_rh3_r26_12_1`), and the pipeline relaunched at `00:36:06 UTC` with `/tmp/if2453/c46/oci_r26121_pipeline_resume.sh` (the original, its wave call `stage_wave.sh --resume-at LR2 --from-mode estimate` over the `21` stages left; `STAGES` kept whole for `relay_ready`). New wave `w9c3874d6b0a62858`; `LR2` rehearses and verifies in full once on the new code (*estimate* `~40` min), later stages share. Idle `23:54–00:36` (`~$1.90`, *derived*). The release's stages come from two trees; B-83 and B-84 publish the same bytes as before on every route (their tests).
   - **`LR2` on the new tree, then a stop at `SAG1` (`2026-12-09`, *measured*).** `LR2` (`21.1 Gbp`, `44,064` genomes) run mode `01:18:33–03:15:02 UTC`: ingest `74.3` CPU-min on one core (`~72` min, one object), gene calling `976` CPU-min in `8` batches of `~121` CPU-min on `4` threads each, `~33` min wall and `~30` cores (B-83; estimate `1,829`), CRISPR `36.3` CPU-min in `6.7` min on `4` processes beside it (B-84). The wave then stopped at `SAG1` (`03:28:28`, `FAILED`: "the inputs in /tmp/if2453/s2/inputs/SAG1 differ from the conf's sums"): the prestage of `2026-12-08` copied `SAG1`'s restaged directory with its promoted files in `stage_inputs_full/` and an earlier `r232` variant at the top level. A read-only check of all `20` remaining stages' `SUM=` files found only `SAG1` affected. At the PI's word ("y"): the top-level variant moved to `SAG1/unused_r232_variant/`, the promoted `genomes.json`, `objects.json`, `sag1_gorg.fna.gz` copied to the top level (`sha256sum -c` of the conf's `SUM=` lines: all `OK`), `FAILED` moved to `FAILED.sag1-inputs-20261209T0335Z`, the after-wave rehearsal unit restarted, the pipeline relaunched at `03:31:45 UTC` resuming at `SAG1` (new wave `wf1b5b9604102c045`, so `SAG1` rehearses and verifies in full once more). The `tower` relay now pulls each stage's tar as it is written (`/root/tower_relay_r26121_v2.sh`, `--bwlimit 12000`, from `03:27 UTC`).
   - **Train rehearsal cannot run beside the wave (found `2026-12-08`).** The pipeline's step 5 launched `release_train.sh rehearse` (unit `oci-r26121-train-rh`) with the wave; at `17:56 UTC` its inner `release_train run` refused: `release_train: FAILED: active build unit(s): grare1-1.service` (`release_train.sh:905`, card A-12's host-wide lock). The overlap also held `GRARE1.inputs` `12` min (`17:45:51–17:58`: "needs 72 threads, but run-step allows 71"). The pipeline would have written `FAILED` at step 7 after the wave. Fix (PI: "do recommended fix", `~18:27 UTC`): unit `oci-r26121-train-rh` now runs `/tmp/if2453/c46/oci_r26121_train_rh_after_wave.sh`, which waits for `wave.DONE` (exits if `FAILED` appears), rehearses in `/tmp/if2453/c46/train_rh2_r26_12_1`, and writes `train_rh.DONE` only on exit 0; step 7 waits on the active unit (up to `8` h). Adds `~30–60` min after the wave (*estimate*; the pod's rehearsal took `55` min). A pipeline for `r26.12.2` must run the rehearsal before the wave or after it, never beside it.
   - **§6's wave command is wrong; the pipeline uses the script's real interface.** `stage_wave.sh` takes `[--resume-at STAGE --from-mode MODE] LOG STAGE...` (RUNBOOK "A wave of stages"); it has no `--plan`, and the log path is its first argument. §6 steps 1 and 2 as written would be refused (exit 2).
   - **GRARE1 needs GART2's markers.** `stage_driver.sh:732` refuses `run` unless `$STAGES_HOME/<after>/backup/DONE` exists for each `AFTER=` stage; GRARE1 comes after `GART2`, built on the pod. `/tmp/if2453/stages/gart2/` (6.9 MB, without `tmp/`) copied from the pod (*measured*, 2026-12-08).
   - **`S0` passed:** GRARE1's rehearsal ran `16:12`–`16:37 UTC` (25 min, against `31`–`38` min on the pod, *measured*): every mode of the fixture's stage passed and "the relaunch published nothing and left the scratch root unchanged".
   - **`S0` rehearsal launched during the copies** (`16:12 UTC`): unit `oci-grare1-rehearse` (§5.3 step 3, `RH_T=8 RH_Q=16`), log `/tmp/if2453/c46/grare1_rehearse.log`; it builds in its own scratch root under `/tmp/if2453/stages/grare1/`.
   - **32 OCPU / 512 GB probe (`2026-12-04 ~18:10 UTC`):** rejected with a different `LimitExceeded`: `"You have reached your daily resource creation limit."` (*measured*). The account also caps instance creations per day; the size question stays open until the count resets.
   - **Software check on `biobox-e6-probe3` (`2026-12-04`):** Apptainer `1.6.0` from `ppa:apptainer/ppa` (§4.2 step 4). `bio-box_faec1f4.sif` (`sha256 d67300aa…`) and `bio-box-test_faec1f4.sif` (`sha256 70263973…`) copied from the pod, digests identical. The runtime image reports Python `3.14.10`, MMseqs2 `18.8cc5c`, HMMER `3.4`, Prodigal `2.6.3`, samtools `1.25`. Full suite on `plan/task-cards` at `5ac3946`, one process in the test image (`MemoryMax=12G`, no `ionice`): `4 failed, 5377 passed, 37 skipped, 14 warnings in 6216.45s (1:43:36)` (*measured*). The four failures are host facts, not wrong outputs: `test_a37_live_pod_pytest_container_inherits_idle_ioprio` expects the pod's `ionice -c 3` wrapper, which this run did not use; `test_b78b_syn100_..._parts_match_their_estimates[1,3,8]` fail only their CPU-minute band, measured `~3.5x` below the wilkcomp02-calibrated estimate (e.g. `cluster.finish.nr90` `0.02245` vs `0.07796` CPU-min). Read: per CPU-minute this host is several times faster than wilkcomp02 on these steps, so step estimates calibrated on the pod run high on OCI (the `DEC-64` guard stops only on overruns), and two-sided estimate bands in tests need a host factor before the suite is green on OCI.

---

## 2. Shape Selection, Quotas & Pricing (`us-ashburn-1`, `2026-12-02`)

We selected **`BM.Optimized3.36`** as the dedicated single-tenant bare-metal workhorse for `r26.12.1`: reasonable hourly rate (`$2.712/hr` flat including `3.84 TB` local PCIe NVMe), `72` dedicated `3.6 GHz` Xeon threads, `512 GB` RAM, `100 Gbps` networking, and **`10 TB/month` free outbound egress** (*published*).

| OCI Shape (`us-ashburn-1`) | Hardware (CPU / Threads / RAM / Local NVMe) | Hourly Rate (*published*) | 24/7 Monthly Estimator (*derived* / *measured*) | Measured Post-PAYG Quota (`AD-1`, `2026-12-02`) | Verdict for `r26.12.1` (`24` stages + `438.24 Gbp` release) |
|---|---|---|---|---|---|
| **`BM.Optimized3.36`** (**Selected**) | Bare metal, dual Xeon 8354H @ `3.6 GHz`, **`36` OCPU / `72` threads**, **`512 GB` RAM**, **`3.84 TB` local NVMe**, `100 Gbps` NIC | **`$2.712/hr`** (`$0.07533/OCPU-hr` $\times 36$, local NVMe included; boot vol `$0.0027/hr` = `$2.00/mo`) | **`$2,019.73/mo`** (`$2,017.73` shape + `$2.00` boot over `744 h`, *measured* OCI UI) | `Dynamic` (`46` OCPU / `1,666 GB` raw API; limit ticket submitted) | **Selected:** **`~$49–$60` total** (*derived*: `18–22 h` $\times$ `$2.715/hr`), 100% covered by `$300` Free Trial credit |
| `VM.Standard.E6.Flex` (`64 OCPU / 512 GB` + `4 TB` Block) | VM, EPYC Turin, `64` OCPU / `128` vCPU, `512 GB` RAM + `4 TB` Block Vol | `$2.944/hr` compute (`$0.030/OCPU-hr` + `$0.002/GB-hr`) + `$0.24–$0.68/hr` block = **`$3.18–$3.62/hr`** (*derived*) | `~$2,366–$2,693/mo` | `Dynamic` (`83` OCPU / `1,250 GB` raw API; `61,440 GB` block) | Clean VM fallback if physical `Optimized3` hosts are out of capacity; network-attached block I/O is slower than local PCIe NVMe |
| `BM.Standard3.64` | Bare metal, Xeon Ice Lake, `64` OCPU / `128` threads, `1,024 GB` RAM (block storage only) | `$2.560/hr` compute + `$0.24/hr` 4 TB block = `$2.80/hr` (*published* / *derived*) | `~$2,083/mo` | `62` OCPUs (`< 64` required, *measured*) | Blocked without `standard3-core-count >= 64` limit increase + lacks local NVMe |
| `BM.Standard.E3.128` / `BM.Standard.E4.128` | Bare metal, EPYC Rome/Milan, `128` OCPU / `256` threads, `2,048 GB` RAM (block storage only) | `$6.272/hr` compute (`$0.030/OCPU-hr` + `$0.0012/GB-hr` *published*) | `~$4,666/mo` | `100` (`E3`) / `0` (`E4`) OCPUs (`< 128`, *measured*) | Needs limit increase + lacks local NVMe |
| `BM.DenseIO.E6.Ax.192` | Bare metal, EPYC Turin, `192` OCPU / `384` threads, `2,304 GB` RAM, `81.6 TB` local NVMe | **`$34.502/hr`** (*derived* from `$0.0108/OCPU-hr` + `$0.009/GB-hr` + `$0.1433/NVMe-TB-hr` *published*) | `~$25,670/mo` (*derived*; **Note:** OCI Console UI cost widget erroneously displayed `$0` compute / `$2.00/mo` on `2026-12-02`!) | `576` OCPUs / `6,912 GB` (*measured*) | **Rejected:** `12.7x` more expensive per hour than `BM.Optimized3.36` (`~$345` for 10 h vs `~$54` for 20 h) |

> [!CAUTION]
> **Mandatory Termination Rule for Local-NVMe Bare Metal (`BM.Optimized3.36`, `BM.DenseIO.*`):**
> On OCI, **Stopping** an instance that has local NVMe SSDs keeps the physical host reserved and **continues billing `$2.712/hr` (`$65.09/day`) 24/7** (*published*, OCI Compute Billing). Always **Terminate** (destroy) the instance — and delete its `46.6 GB` boot volume — immediately after syncing stage/release backups back to `tower`.

---

## 3. Pre-Provisioned VCN & Dual SSH Keys (`us-ashburn-1` & `tower`)

### 3.1 Networking (`biobox-vcn`, Ready in `us-ashburn-1`)

Created via OCI VCN Wizard on `2026-12-02`:
- **VCN Name / CIDR:** `biobox-vcn` (`10.0.0.0/16`, DNS `bioboxvcn.oraclevcn.com`)
- **VCN OCID:** `ocid1.vcn.oc1.iad.amaaaaaax6leg7yam6mczrstcpxr3hfxdfhytbtxsonjwjynpchatgrysntq`
- **Public Subnet:** `public subnet-biobox-vcn` (`10.0.0.0/24`, regional across `AD-1..AD-3`, `Internet gateway-biobox-vcn` attached, TCP port `22` ingress open)

### 3.2 Dual SSH Public Keys (Authorized on `ubuntu@<OCI_IP>`)

1. **PI Laptop (`ifinkelstein`, `/Users/ilya/.ssh/id_ed25519.pub`):**
   ```text
   ssh-ed25519 AAAAC3NzaC1lZDI1NTE5AAAAICmgWVhcWU4v9InlJZvke+rVhyGxbAWnaohuhcwDLXoG ifinkelstein
   ```
2. **Unraid `tower` Direct Transfer Key (`tower-oci`, `root@tower:/root/.ssh/id_ed25519_oci.pub`):**
   ```text
   ssh-ed25519 AAAAC3NzaC1lZDI1NTE5AAAAIESDvmPzOE34vrVP8Fvk0cAAt8S6KIKZcFC7OWQrLvYz tower-oci
   ```

### 3.3 Instance Launch Specification (Once Limit Ticket `...4lxrdnq` Approves)

In `https://cloud.oracle.com/compute/instances/create?region=us-ashburn-1`:
- **Name:** `biobox-bm-opt3-r26-12-1`
- **Compartment:** `finkelsteinlab (root)`
- **Placement:** `AD-1` (fallback `AD-2` if physical host capacity is full in `AD-1`), `On-demand`
- **Image:** `Canonical Ubuntu 24.04` (`x86_64`)
- **Shape:** `BM.Optimized3.36` (`36` OCPUs / `72` threads, `512 GB` RAM, `3.84 TB` local NVMe, `100 Gbps` NIC, SMT `Enabled`)
- **Networking:** `biobox-vcn` $\to$ `public subnet-biobox-vcn`, **`Automatically assign public IPv4 address: Enabled`**
- **SSH keys:** Paste both `ifinkelstein` and `tower-oci` Ed25519 public keys above
- **Storage:** Default `46.6 GB` boot volume (all compute data and scratch go on the `3.84 TB` local PCIe NVMe)

---

## 4. Bare-Metal Host Bootstrap & `profiles/oci_bm_opt3.yaml`

### 4.1 Why `/oci/tmp` Is Bind-Mounted onto `/tmp` (`STAGE_ROOT=/tmp/if2453/oci_root`)

1. Every promoted `stages/<STAGE>.conf` hardcodes `INPUTS=/tmp/if2453/s2/inputs/<STAGE>`, and `scripts/stress/build_stage_pod/stage_driver.sh`, `scripts/stress/build_stage_pod/release_train.sh`, and `scripts/pod_pytest.sh` pass `--bind /tmp/if2453` to `singularity exec` while checking `df -B1G --output=avail /tmp`.
2. Bind-mounting `/oci/tmp` (on the `3.84 TB` XFS local NVMe) onto `/tmp` exposes **`~3,570 GiB` free on `/tmp`** and places inputs, data root, packs, work directories, repo checkout, and backups inside `/tmp/if2453/` with **zero edits to any `stages/*.conf` or `objects.json`**.
3. Setting **`STAGE_ROOT=/tmp/if2453/oci_root`** (distinct from `/tmp/if2453/r10/root`) sets `DATAROOT=0` in `stage_driver.sh`, unlocking `PROFILE=/tmp/if2453/tree/profiles/oci_bm_opt3.yaml` and `SCRATCH_MAX_GB=1500`.

### 4.2 Host Bootstrap Commands (Run Once on `ubuntu@<OCI_IP>`)

```bash
# 1. Identify the unmounted 3.84 TB local PCIe NVMe block device (e.g. /dev/nvme0n1; NEVER touch the 46.6 GB boot disk!)
lsblk -o NAME,SIZE,TYPE,FSTYPE,MOUNTPOINT,MODEL

# 2. Format the 3.84 TB local NVMe with XFS and mount at /oci, then bind-mount /oci/tmp onto /tmp
sudo mkfs.xfs -f -L biobox_nvme /dev/nvme0n1
sudo mkdir -p /oci
sudo mount -o noatime,nodiratime /dev/nvme0n1 /oci
sudo chown ubuntu:ubuntu /oci
mkdir -p /oci/tmp
chmod 1777 /oci/tmp
sudo mount --bind /oci/tmp /tmp

# 3. Create the /tmp/if2453 directory tree (100% backed by the 3.84 TB local NVMe)
mkdir -p /tmp/if2453/oci_root
mkdir -p /tmp/if2453/bio-box/packs
mkdir -p /tmp/if2453/s2/inputs
mkdir -p /tmp/if2453/stages
mkdir -p /tmp/if2453/c46
mkdir -p /tmp/if2453/root_backups
mkdir -p /tmp/if2453/root_backups_small
mkdir -p /tmp/if2453/bulk
mkdir -p /tmp/if2453/runtime/images
mkdir -p /tmp/if2453/runtime/pfam_38_2
mkdir -p /tmp/if2453/tree

# 4. Install Apptainer (with `singularity` CLI symlink), zstd, pigz, rsync, jq, pv, and enable systemd user linger
sudo apt-get update
sudo apt-get install -y software-properties-common rsync zstd pigz pv jq python3 util-linux time
sudo add-apt-repository -y ppa:apptainer/ppa
sudo apt-get update
sudo apt-get install -y apptainer
singularity --version
sudo loginctl enable-linger ubuntu
```

### 4.3 Dedicated Host Profile (`profiles/oci_bm_opt3.yaml`)

Every key of [`profiles/oci_bm_opt3.yaml`](profiles/oci_bm_opt3.yaml) (`biobox.profile.Profile`):

| Profile Key | Value | Basis & Provenance (`AGENTS.md` §6) |
|---|---|---|
| `max_threads_day` | `72` | `BM.Optimized3.36` `36` physical cores / `72` SMT threads (*published*, OCI Compute Shapes) |
| `max_threads_night` | `72` | Dedicated single-tenant machine: full `72` threads 24/7 (*published*) |
| `mem_scope` | `460G` | `512 GB` RAM (*published*) less `52 GB` (`~10%`, *derived*) headroom for kernel + XFS cache |
| `tmp` | `/tmp/if2453/bio-box` | NVMe scratch & host search pack directory `/tmp/if2453/bio-box/packs` (`W-22`) |
| `durable` | `/tmp/if2453/root_backups` | Local NVMe staging directory for `added_<stage>.tar` (`>= 64 MiB`) before relay to `tower` |
| `cold_stages` | `None` | Optional pod `/stor/work` cold-stage tiering directory (`DEC-98 (2)`, card `A-35`); unset (`None`) on OCI where `3.84 TB` local NVMe holds all stages hot |
| `bulk` | `/tmp/if2453/bulk` | Bulk results flush directory (`W-33`) |
| `nice_monolithic` | `0` | Normal scheduler priority `0` on single-tenant bare metal (`A-28` §6) |
| `nice_fanout` | `0` | Normal scheduler priority `0` across fan-out shards (`A-28` §6) |
| `day_start_hour` | `8` | Required `Profile` field (`C-01`); `threads_at()` returns `72` in both windows |
| `day_end_hour` | `20` | Required `Profile` field (`C-01`); `threads_at()` returns `72` in both windows |
| `cpu_min_per_process` | `300` | Per-process shard ceiling (`AGENTS.md` §7.2) |
| `cluster_cpu_min_max` | `30000` | Single-process MMseqs2 prefilter ceiling (*estimate*, `1.5x` `wilkcomp02`'s `20000` for `500M+` proteins, `DEC-29`) |
| `cluster_serial_threads` | `36` | Threads of a clustering step that runs alone in clustering in parts (a call run whole or its join, a `DEC-29` one-process call, a `.cut`, a level's finish, the final `cluster`), at most the allowance, never below `--threads`; parts keep `--scan-cpus` (`B-91`, PI `2026-12-10`). `36`: the physical cores (*published*); above them two threads share a core and a step's CPU-minutes would rise (*estimate*) against estimates fitted at `16–32` threads (`DEC-64` stops above `1.50`); `kmermatcher` held at `32` (`KMERMATCHER_THREAD_KNEE`). Unset on `wilkcomp02`. `planning/measurements/2026-12-10_b91_cluster_threads.md` |
| `cluster_finish_concurrent` | `true` | The NR90 and NR50 finishes run at the same time, each level's steps in their order, their threads together within the allowance (`B-96`, `DEC-117`); files and records are those of the sequential order (tested). Saves about `2.3–2.8 h` of wall per release at `r26.11.4`'s finishes (*derived*); scratch peak `1.18–1.19x` the sequential order's on the `syn100` store (*measured*). Unset on `wilkcomp02` (DEC-77 (4)'s order, for its scratch cap). `planning/measurements/2026-12-11_b96_finish_concurrent.md` |
| `ingest_batch_above_cpu_min` | `10` | Ingest runs as `B-30`'s batch processes above `10` CPU-min estimated in one process, pass-1 shards cut to about one per thread (`B-82`; *derived*: below it a stage holds about two batches of `2^30` bases and the batched path's serial part, plan + merge `60 s` and one batch `5.2` CPU-min mean, *measured* on `SPX1`, is most of its wall; `planning/measurements/2026-12-08_b82_split_objects.md`) |
| `small_file_floor_bytes` | `67108864` | `64 MiB` `LY-04` small-file floor (kept identical to `wilkcomp02` so `stage_check` / `tar` rules match) |
| `require_mem_cap` | `true` | Enforces `MemoryMax=460G` systemd cgroup scope via `scripts/pod_run.sh` (`C-07`) |
| `crispr_cpus` | `4` | MinCED processes (and feeding workers) of the CRISPR steps; the default CRISPR step runs beside gene calling, which keeps the other `68` threads (`B-84`). `4` (PI, `2026-12-08`): `4.1` cores and `1.10–1.11x` the CRISPR estimate on an `0.8 Gbp` MAG-like fixture, against `15.1` cores and `1.29–1.33x` at `16` (*measured*, `wilkcomp02`; DEC-64 records above `1.20`); at about `4` cores `GRARE1`'s CRISPR (`29.2` CPU-min on OCI) takes `~7` min, inside gene calling's projected `7–10` min after `B-83` (*derived*). `planning/measurements/2026-12-08_b84_crispr_parallel.md` |
| `backfill_slice` | `biobox_backfill.slice` | The idle-capacity backfill's systemd slice under the account's user manager (`B-86a`, `DEC-109 (4)`, `planning/design/B-86_idle_backfill.md` §2.3): `run-step` leaves the account's processes in exactly `/user.slice/user-<uid>.slice/user@<uid>.service/biobox_backfill.slice/<unit>/...` out of what it subtracts from the cap and reports them (`backfill ... CPUs (not counted, slice ...)`); every other process of the account still counts. No dash in the name: systemd nests a dashed slice inside its prefix's slice. Unset on `wilkcomp02` (`DEC-109 (5)`) |
| `backfill_mem_max` | `32G` | The backfill slice's `MemoryMax` (`B-86b` sets it; *estimate*, design §2.1: `18` Pfam shards of `4` threads at up to `1.09 GiB` each, *measured* on `wilkcomp02`, need about `20 GiB`, *derived*; `460G` build scope + `32G` leaves about `11 GiB` of `503 GiB`, *derived*) |
| `backfill_root` | `/tmp/if2453/bio-box/backfill/root` | Where backfill scans publish, beside the data root, never in it (design §3.2, `B-86c`); the design's default `<tmp>/backfill/root`, set explicitly |

In addition, exporting **`BIOBOX_IO_CLASS=best-effort`** switches `scripts/pod_run.sh`, `scripts/stress/build_stage_pod/stage_driver.sh`, `scripts/stress/build_stage_pod/release_train.sh`, and `examples/_shared/launch.sh` from shared-pod `IOSchedulingClass=idle` / `ionice -c 3` (`A-37` default) to **`IOSchedulingClass=best-effort` + `ionice -c 2 -n 0`** (highest normal best-effort disk dispatch priority).

### 4.4 A Block Volume for `r26.12.3`'s Temporary Files and Tars (card C-106, DEC-122)

**Status `2026-12-12`:** proposed. The PI creates and attaches it; nothing is created yet. It bills from its creation until it is **terminated**, also with the instance gone: create it when `r26.12.3`'s inputs are about to be staged.

**What moves to it.** `TRAIN_TMP` (the train's scratch, its pack build, the saturation's files) and `TAR_DIR` (the stage tars and the release tar), both settings of `scripts/oci/r26122_pipeline.sh`; unset, everything stays on `/tmp`. The data root, the stages' own work directories, the inputs and the published packs (`/tmp/if2453/bio-box/packs`) stay on the NVMe. The disk gate then sums each filesystem apart: `/tmp` against `GATE_DISK_MAX_TB` (`3.0`), the volume against `GATE_VOL_MAX_FRAC` (`0.85`) of its size.

**Size: `4096` GB** (the console's GB are `2^30` B: `4.398` TB; limit at `0.85` `3.738` TB, *derived*). `r26.12.3` is `495.172` Gbp new (*derived*: the `33` stages' `788.611` less `r26.12.2`'s `293.439`; `ARC2`'s `36.677` is in it, and not in card C-106's "about `459`") on `731.677`, so `1,226.849` Gbp in all. Every row scales `r26.12.1`'s *measured* records (`GATES.json`, the instance, 2026-12-12: stage tars `113.704` GB for `151.205` Gbp new, release tar `153.190` GB and scratch peak `558.02` GB for `438.238` Gbp), as the gate does:

| Filesystem | Term | TB (*derived*) | In the gate |
|---|---|---:|---|
| Volume | stage tars, `0.752` GB per new Gbp | `0.372` | yes |
| Volume | release tar, `0.350` GB per Gbp | `0.429` | yes |
| Volume | train scratch peak, `1.273` GB per Gbp | `1.562` | yes |
| Volume | **the gate's sum** | **`2.363`** (needs `2.780` TB of volume at `0.85`) | yes |
| Volume | pack build peak, after the scratch is cleared (in its place, not added to it) | `2.12–2.62` | **no** |
| Volume | **tars + pack build peak** | **`2.92–3.42`** (needs up to `4.02` TB at `0.85`) | no |
| NVMe | used at the gate (below) | `2.358` | yes |
| NVMe | root additions (copies of the two tars) | `0.801` | yes |
| NVMe | less what retiring `r26.12.2` frees (about its release tar) | `-0.256` | yes |
| NVMe | **the gate's sum** | **`2.904`** of `3.0` | yes |
| NVMe | the new pack, copied to `bio-box/packs` (`0.872` GB per Gbp) | `1.070` | **no** |

- **Used at the gate** (*derived*; `r26.12.3`'s root starts from `r26.12.2`'s). From the instance at 15:00–16:00 UTC, 2026-12-12 (`df`, `du`, *measured*): root `0.496` TB, less `0.153` that retiring `r26.12.1` frees, plus `r26.12.2`'s additions `0.476`, so `0.819`; packs `0.382` (`r26.12.1`, *measured*) and `0.638` (`r26.12.2`, at `0.872` GB per Gbp); `added_r26_12_2.tar` `0.256`, which stays until its retire; the `22` stages' inputs `0.182` (*measured*: `0.300` for `33` stages less `0.118` for `11`); everything else `0.081`. It assumes that `r26.12.1`'s tar and `r26.12.2`'s stage tars and inputs are freed first, after `tower`'s checks, as DEC-122 (2) did.
- **The gate has no term for the pack.** `r26.12.1`'s pack build raised `/tmp` from `1.132` to `2.067` TB (*measured*, `metrics/samples.jsonl`, 19:22–22:24 UTC, 2026-12-11; stages were being staged beside it, DEC-120). Removing its work directory at the end took back about `0.374` and the pack is `0.382`, so the build's peak was between `0.756` and `0.935` TB (*derived*), about twice the pack and above the scratch peak.
- **The new pack does not fit on the NVMe beside the two older ones**: `2.904 + 1.070 = 3.974` TB of `3.839` (*derived*). Before `r26.12.3`'s train, `r26.12.1`'s pack must leave the NVMe and `r26.12.2`'s release tar (after its retire) and the built stages' inputs be freed: `3.154` TB (*derived*). Which packs stay is the PI's decision (DEC-122 (2) keeps `r26.12.1`'s).

**Performance: Balanced (`10` VPU per GB).** `r26.12.1`'s build read and wrote the NVMe at over `480` MB/s in `40` of `3,646` samples of `30 s`, its pack build in `81` of `363` (mean about `350` MB/s; *measured*, the same file, reads plus writes, whatever the process). `480` MB/s is a Balanced volume's ceiling (*published*, from memory, not fetched: the PI reads it in the console). So the train's scratch is hardly held back and the pack build is at its peaks. The level can be raised on the live volume if a step waits on it.

**Price.** `$0.24/h` for `4` TB Balanced (*published*, `planning/design/A-28_bare_metal_compute.md` §2): **about `$175` a month** (*derived*, `x 730 h`), and about `$50` for `r26.12.3`'s `~210 h` (*derived* from the `33`-stage `GATES.json`: wave `90.8 h` less the `11` stages' `33.9`, train `150.5`, rehearsals `3.1`). Formula: GB x (storage price + VPU per GB x VPU price) per month. **The PI confirms both unit prices in the console's cost estimate before creating it**: `$0.0255` per GB-month and `$0.0017` per VPU per GB-month are an *estimate* (from memory; Oracle's price list is not a URL AGENTS §8 lets an agent fetch), and give `$174` at `10` VPU and `$244` at `20`.

**The PI's steps.**

1. Console, **Storage > Block Volumes > Create Block Volume**: name `biobox-r26-12-3-vol`, compartment `finkelsteinlab (root)`, availability domain **`AD-1`** (the instance's; a volume cannot be attached from another), size **Custom `4096` GB**, performance **Balanced (`10` VPU)**, no backup policy, no replication. Read the cost estimate.
2. Console, **Compute > Instances > `biobox-bm-opt3-r26-12-1` > Attached block volumes > Attach**: that volume, attachment type **iSCSI** (a bare-metal shape has no paravirtualized attachment: *published*, from memory; take what the console offers), access **Read/write**. Then **iSCSI commands and information** on the attachment shows the three `iscsiadm` lines with its IQN and address.
3. On the instance, before the `iscsiadm` lines, list the disks; run the three lines; list them again. Exactly one disk is new, of `4398046511104` B. `sda` is the boot disk and `nvme0n1` holds the root: neither is ever `DEV`.

```bash
lsblk -b -o NAME,SIZE,TYPE,FSTYPE,MOUNTPOINT,MODEL
# paste the console's three `sudo iscsiadm ...` lines here, then:
lsblk -b -o NAME,SIZE,TYPE,FSTYPE,MOUNTPOINT,MODEL
ls -l /dev/disk/by-path/
```

4. Confirm that it is empty. `DEV` is the new disk's `by-path` name (`ip-...-iscsi-...-lun-N`), which does not change over reboots. `lsblk` must show one line of `4398046511104` B with no `FSTYPE` and no `MOUNTPOINT`, and `wipefs -n` (it only reads) and `blkid -p` must print nothing. **If any of them shows something, stop: it is not the new volume, or it holds data.**

```bash
DEV=/dev/disk/by-path/<the new iSCSI name>
lsblk -b -o NAME,SIZE,FSTYPE,MOUNTPOINT "$DEV"
sudo wipefs -n "$DEV"
sudo blkid -p "$DEV"
```

5. Make the filesystem, **without `-f`**: `mkfs.xfs` then refuses a disk that holds one. Mount it by UUID, with `_netdev` (Oracle's own note in the instance's `/etc/fstab`) and `nofail`, at `/oci_vol`, and bind it into `/tmp/if2453`, which every unit binds. (`/etc/fstab` cannot name `/tmp/if2453/vol` itself: `/tmp` is bound by hand, §4.2.)

```bash
sudo mkfs.xfs -L biobox_vol "$DEV"
sudo mkdir /oci_vol
echo "UUID=$(sudo blkid -s UUID -o value "$DEV") /oci_vol xfs noatime,_netdev,nofail 0 0" | sudo tee -a /etc/fstab
sudo findmnt --verify
sudo systemctl daemon-reload
sudo mount /oci_vol
sudo mkdir /oci_vol/if2453
sudo chown ubuntu:ubuntu /oci_vol/if2453
sudo mkdir /tmp/if2453/vol
sudo mount --bind /oci_vol/if2453 /tmp/if2453/vol
mkdir /tmp/if2453/vol/root_backups
```

6. Check it, on the host and in the image (the same size in both):

```bash
df -B1 /tmp /tmp/if2453/vol
singularity exec --bind /tmp/if2453 /tmp/if2453/runtime/images/bio-box_faec1f4.sif df -B1 /tmp/if2453/vol
```

`/tmp/if2453/vol` itself stays `root`'s, so with the volume not mounted nothing can be written there, and the chain and the train refuse to start (`TAR_DIR` or the directory of `TRAIN_TMP` is missing). After a reboot, and after §4.2's mounts by hand, `sudo mount --bind /oci_vol/if2453 /tmp/if2453/vol` again.

**The chain's settings** (at launch, in the chain's script for `r26.12.3`): `-E TAR_DIR=/tmp/if2453/vol/root_backups -E TRAIN_TMP=/tmp/if2453/vol/train_r26_12_3`. The train's rehearsal uses `<TRAIN_TMP>_rh`. `added_r26_12_2.tar` stays where `r26.12.2` wrote it; the retire reads its path from the relay list.

**When `r26.12.3` is relayed** (`RELAYED`, every tar in `tower`'s verified sums): unmount, take the `/oci_vol` line out of `/etc/fstab`, run the console's `iscsiadm` disconnect lines, detach the volume, then **terminate** it in the console. Terminating the instance does not terminate it.

```bash
sudo umount /tmp/if2453/vol
sudo umount /oci_vol
```

---

## 5. Staging From `tower` & Mandatory Cross-Host `S0` Gate

### 5.1 What Was Pre-Staged on `tower` (`2026-12-02`)

Verified on `root@tower:/mnt/user/research-bulk/bio-box/` (`*measured*`, `2026-12-02`):
1. **Pinned Runtime Container & Pfam 38.2 (`runtime/`):**
   - `runtime/images/bio-box_faec1f4.sif`: `821,764,096` B (`sha256: d67300aa1321b571fa8da79e74dfccdd87a8dca2e56518f324902efa6b9f098a`)
   - `runtime/pfam_38_2/Pfam-A.hmm.gz`: `418,160,514` B (`sha256: 2d82087b6c5c60d762cc767f98e8260b273134c215ab7efccf7440614a4e5dab`)
2. **All `32` Built Stages Through `r26.11.4` (`root_backups/`):**
   - `root_rM2_20261114/{l0seq,l1_and_records,l2,l3}.tar`, `root_added_20261115/added_h1_crispr_labels.tar`, `root_added_20261116/added_pl1.tar`, `added_{r26_11_1,c5,v1,r26_11_2,g1,spx1,r26_11_3}.tar`, all `19` `r26.11.4` stage tars `added_{v2,pl2,pl3,cg1,mge1,sat1,ece1,o1,o2,lpl1,sym1,lrv1,lgrt1,mge2,mv1,v3,lr1,gart1,gart2}.tar` (`245 GB`), plus `added_r26_11_4.tar` relayed at `r26.11.4` closeout.
3. **All `24` `r26.12.1` Input Cohorts (`sources/`):**
   - `GRARE1`, `GRARE2`, `GRARE3`, `LR2`, `SAG1`, `NX1`, `GV1`, `EGV1`, `ECE2`, `MIR1`, `SAG2`, `DPN1`, `SYM2`, `LRP1`, `MIR2`, `MV2`, `MVEUKV`, `KAVHIFI`, `INPH2604`, `GWV1`, `SAG3`, `WET1`, `RMD1`, `GBRMGD`.
   - **Restaged Subdirectory Map (MUST copy the restaged files matching `stages/<STAGE>.conf` `SUM=` lines, never stale top-level drafts):**
     - `LR2` $\to$ `sources/LR2/r19_restage/`
     - `NX1` $\to$ `sources/NX1/r20_restage/`
     - `GV1` $\to$ `sources/GV1/r23_restage/`
     - `ECE2` $\to$ `sources/ECE2/c70_rev2/objects.json` + `sources/ECE2/{genomes.json,ece2_inocles.fna,ece2_tycheposons.fna}`
     - `DPN1` $\to$ `sources/DPN1/{dpn1_dpann_genomes_rev2.fna.gz,dpn1_dpann_mges.fna,genomes.json,objects.json}`

### 5.2 Sync Runtime, Tree, `r26.11.4` Root & `r26.12.1` Inputs (`tower` $\to$ `OCI`)

Run from `root@tower` using `/root/.ssh/id_ed25519_oci`:

```bash
export OCI_HOST=ubuntu@203.0.113.10
export SSH_OCI="ssh -i /root/.ssh/id_ed25519_oci -o BatchMode=yes"
export SRC_BASE=/mnt/user/research-bulk/bio-box

# 1. Sync pinned runtime image + Pfam 38.2 (1.24 GB)
rsync -avP -e "$SSH_OCI" "$SRC_BASE/runtime/" "$OCI_HOST:/tmp/if2453/runtime/"

# 2. Sync root_backups tars and unpack in exact chronological order into /tmp/if2453/oci_root
rsync -avP -e "$SSH_OCI" "$SRC_BASE/root_backups/" "$OCI_HOST:/tmp/if2453/stage_tars/"

# 3. Sync standard r26.12.1 stage input directories
for S in GRARE1 GRARE2 GRARE3 SAG1 EGV1 MIR1 SAG2 SYM2 LRP1 MIR2 MV2 MVEUKV KAVHIFI INPH2604 GWV1 SAG3 WET1 RMD1 GBRMGD; do
  rsync -avP -e "$SSH_OCI" "$SRC_BASE/sources/$S/" "$OCI_HOST:/tmp/if2453/s2/inputs/$S/"
done

# 4. Sync the five restaged r26.12.1 cohorts from their exact promoted subdirectories
rsync -avP -e "$SSH_OCI" "$SRC_BASE/sources/LR2/r19_restage/" "$OCI_HOST:/tmp/if2453/s2/inputs/LR2/"
rsync -avP -e "$SSH_OCI" "$SRC_BASE/sources/NX1/r20_restage/" "$OCI_HOST:/tmp/if2453/s2/inputs/NX1/"
rsync -avP -e "$SSH_OCI" "$SRC_BASE/sources/GV1/r23_restage/" "$OCI_HOST:/tmp/if2453/s2/inputs/GV1/"
rsync -avP -e "$SSH_OCI" \
  "$SRC_BASE/sources/ECE2/genomes.json" \
  "$SRC_BASE/sources/ECE2/ece2_inocles.fna" \
  "$SRC_BASE/sources/ECE2/ece2_tycheposons.fna" \
  "$SRC_BASE/sources/ECE2/c70_rev2/objects.json" \
  "$OCI_HOST:/tmp/if2453/s2/inputs/ECE2/"
rsync -avP -e "$SSH_OCI" \
  "$SRC_BASE/sources/DPN1/genomes.json" \
  "$SRC_BASE/sources/DPN1/objects.json" \
  "$SRC_BASE/sources/DPN1/dpn1_dpann_mges.fna" \
  "$SRC_BASE/sources/DPN1/dpn1_dpann_genomes_rev2.fna.gz" \
  "$OCI_HOST:/tmp/if2453/s2/inputs/DPN1/"
```

### 5.3 Verify Runtime Digest, Host Doctor, Cross-Host `S0` Byte Identity & Reconstructed Root on OCI

On `ubuntu@<OCI_IP>` after unpacking the chronological stage/release tars into `/tmp/if2453/oci_root` and syncing the `main` repo checkout into `/tmp/if2453/tree`:

```bash
export TREE=/tmp/if2453/tree
export PROFILE=/tmp/if2453/tree/profiles/oci_bm_opt3.yaml
export IMAGE=/tmp/if2453/runtime/images/bio-box_faec1f4.sif
export DIGEST=sha256:d67300aa1321b571fa8da79e74dfccdd87a8dca2e56518f324902efa6b9f098a
export ROOT=/tmp/if2453/oci_root
export BIOBOX_IO_CLASS=best-effort

# 1. Host & cgroup v2 doctor check inside pod_run.sh
bash scripts/pod_run.sh --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" \
  --bind /tmp/if2453 --env "PYTHONPATH=$TREE/src" \
  oci-doctor release verify --root "$ROOT" --release r26.11.4

# 2. Verify all published releases in /tmp/if2453/oci_root (r26.11.4 manifest hash d695ce471029dbfb6a95c96694914aba)
bash scripts/pod_run.sh --profile "$PROFILE" --image "$IMAGE" --digest "$DIGEST" \
  --bind /tmp/if2453 --env "PYTHONPATH=$TREE/src" \
  oci-releases releases --root "$ROOT" --profile "$PROFILE"

# 3. Mandatory first-use cross-host byte-identity gate (AGENTS.md §4.3, A-28 §6):
#    rehearse GRARE1's 2-contig synthetic fixture inside bio-box_faec1f4.sif before touching ROOT
STAGE_ROOT="$ROOT" STAGES_HOME=/tmp/if2453/stages TREE="$TREE" PROFILE="$PROFILE" \
  IMAGE="$IMAGE" DIGEST="$DIGEST" PFAMDIR=/tmp/if2453/runtime/pfam_38_2 \
  BACKUP_DIR=/tmp/if2453/root_backups SMALL_BACKUP_DIR=/tmp/if2453/root_backups_small \
  T=72 CPUS=4 SCAN_JOBS=18 RH_T=8 RH_Q=16 MEM=460G \
  bash scripts/stress/build_stage_pod/stage_driver.sh GRARE1 rehearse
```

---

## 6. Running `r26.12.1` at Maximum Dedicated CPU & I/O Resources

Scope: `r26.12.1` runs at its planned size (`24` stages, `438.238 Gbp`) as the OCI shakedown; nothing is added to it. The larger `r26.12.2` follows on the same instance only if the gates of §8 pass.

Once `oci-doctor` (`r26.11.4` `manifest hash d695ce471029dbfb6a95c96694914aba`), `GRARE1 rehearse`, and `stage_est.py conf` checksum checks pass for all `24` stages, launch the detached `24`-stage wave (`GRARE1..GBRMGD`) and `r26.12.1` release train at **`72` threads, `nice 0`, `BIOBOX_IO_CLASS=best-effort`, `CAP=72`**. The release train takes its thread and job counts and its scratch guard from `profiles/oci_bm_opt3.yaml` and free space (card `A-42`, `DEC-103`), so none is set below: `T = CPUS = 18` per cluster part, parts at once from the allowance (`4 x 18 = 72`, *derived*), unit quota `Q = 72`, pack jobs and example threads `72`, and `SCRATCH_MAX_GB` = free `/tmp` plus scratch present less `TMP_MIN_GB`:

```bash
export TREE=/tmp/if2453/tree
export PROFILE=/tmp/if2453/tree/profiles/oci_bm_opt3.yaml
export IMAGE=/tmp/if2453/runtime/images/bio-box_faec1f4.sif
export DIGEST=sha256:d67300aa1321b571fa8da79e74dfccdd87a8dca2e56518f324902efa6b9f098a
export ROOT=/tmp/if2453/oci_root

# 1. Dry-run the 24-stage wave plan before launching
STAGE_ROOT="$ROOT" STAGES_HOME=/tmp/if2453/stages TREE="$TREE" PROFILE="$PROFILE" \
  IMAGE="$IMAGE" DIGEST="$DIGEST" PFAMDIR=/tmp/if2453/runtime/pfam_38_2 \
  BACKUP_DIR=/tmp/if2453/root_backups SMALL_BACKUP_DIR=/tmp/if2453/root_backups_small \
  T=72 CPUS=4 SCAN_JOBS=18 Q=72 MEM=460G SCRATCH_MAX_GB=1500 \
  bash scripts/stress/build_stage_pod/stage_wave.sh --plan \
  GRARE1 GRARE2 GRARE3 LR2 SAG1 NX1 GV1 EGV1 ECE2 MIR1 SAG2 DPN1 \
  SYM2 LRP1 MIR2 MV2 MVEUKV KAVHIFI INPH2604 GWV1 SAG3 WET1 RMD1 GBRMGD

# 2. Launch detached 24-stage wave (Linger=yes keeps systemd --user alive if SSH disconnects)
systemd-run --user --unit=oci-wave-r26-12-1 --collect \
  -p StandardOutput=append:/tmp/if2453/c46/wave_r26_12_1.log \
  -p StandardError=append:/tmp/if2453/c46/wave_r26_12_1.log \
  -E BIOBOX_IO_CLASS=best-effort \
  -E STAGE_ROOT=/tmp/if2453/oci_root \
  -E STAGES_HOME=/tmp/if2453/stages \
  -E TREE=/tmp/if2453/tree \
  -E PROFILE=/tmp/if2453/tree/profiles/oci_bm_opt3.yaml \
  -E IMAGE=/tmp/if2453/runtime/images/bio-box_faec1f4.sif \
  -E DIGEST=sha256:d67300aa1321b571fa8da79e74dfccdd87a8dca2e56518f324902efa6b9f098a \
  -E PFAMDIR=/tmp/if2453/runtime/pfam_38_2 \
  -E BACKUP_DIR=/tmp/if2453/root_backups \
  -E SMALL_BACKUP_DIR=/tmp/if2453/root_backups_small \
  -E T=72 -E CPUS=4 -E SCAN_JOBS=18 -E Q=72 -E MEM=460G -E SCRATCH_MAX_GB=1500 \
  bash /tmp/if2453/tree/scripts/stress/build_stage_pod/stage_wave.sh \
  GRARE1 GRARE2 GRARE3 LR2 SAG1 NX1 GV1 EGV1 ECE2 MIR1 SAG2 DPN1 \
  SYM2 LRP1 MIR2 MV2 MVEUKV KAVHIFI INPH2604 GWV1 SAG3 WET1 RMD1 GBRMGD

# 3. Cut release r26.12.1 (56 stages, 438.238 Gbp) + pack build (48 parts) + worked examples (threads from the profile)
systemd-run --user --unit=oci-train-r26-12-1 --collect \
  -p StandardOutput=append:/tmp/if2453/c46/train_r26_12_1_launch.log \
  -p StandardError=append:/tmp/if2453/c46/train_r26_12_1_launch.log \
  -E BIOBOX_IO_CLASS=best-effort \
  -E CAP=72 \
  -E TREE=/tmp/if2453/tree \
  -E REAL_ROOT=/tmp/if2453/oci_root \
  -E IMAGE=/tmp/if2453/runtime/images/bio-box_faec1f4.sif \
  -E DIGEST=sha256:d67300aa1321b571fa8da79e74dfccdd87a8dca2e56518f324902efa6b9f098a \
  -E PFAMDIR=/tmp/if2453/runtime/pfam_38_2 \
  -E BACKUP_DIR=/tmp/if2453/root_backups \
  -E MEM=460G \
  -E PACK_PARTS=48 -E PACK_MEM=256G \
  -E EX_MEM=128G \
  -E SAT_MEM=128G \
  -E START_MIN_GB=250 -E TMP_MIN_GB=100 \
  bash /tmp/if2453/tree/scripts/stress/build_stage_pod/release_train.sh run \
  --root /tmp/if2453/oci_root \
  --work /tmp/if2453/c46/train_r26_12_1 \
  --profile /tmp/if2453/tree/profiles/oci_bm_opt3.yaml \
  --release r26.12.1
```

---

## 7. Relay Outputs to `tower` & Terminate Instance (`$0/hr` Idle)

Steps 1 to 3 run after every release cut on OCI. Step 4 (Terminate) runs after `r26.12.1` unless the §8 go decision for `r26.12.2` on the same instance has been made; it always runs after the last release of the burst.

1. **Create `added_r26_12_1.tar` from `/tmp/if2453/c46/train_r26_12_1/root_added.tsv` on OCI** and verify `sha256sum` across all `24` new stage backup tars (`/tmp/if2453/root_backups/added_*.tar` and `/tmp/if2453/root_backups_small/added_*.tar`) plus `added_r26_12_1.tar`.
2. **Pull backups, worked-example TSVs, and `saturation.json` directly onto `tower`** (`10 TB/month` free OCI outbound egress):
   ```bash
   export OCI_HOST=ubuntu@203.0.113.10
   export SSH_OCI="ssh -i /root/.ssh/id_ed25519_oci -o BatchMode=yes"
   export DST_BASE=/mnt/user/research-bulk/bio-box

   rsync -avP --ignore-existing -e "$SSH_OCI" "$OCI_HOST:/tmp/if2453/root_backups/" "$DST_BASE/root_backups/"
   rsync -avP --ignore-existing -e "$SSH_OCI" "$OCI_HOST:/tmp/if2453/root_backups_small/" "$DST_BASE/root_backups_small/"
   rsync -avP -e "$SSH_OCI" "$OCI_HOST:/tmp/if2453/c46/train_r26_12_1/" "$DST_BASE/oci_runs/train_r26_12_1/"
   ```
3. **Verify `sha256sum` of every pulled `.tar` on `tower`** against `/tmp/if2453/stages/*/backup.tsv` and `added_r26_12_1.tar.sha256` **before** touching the OCI instance.
4. **Terminate (NOT Stop!) the OCI Bare-Metal Instance:**
   - In `https://cloud.oracle.com/compute/instances?region=us-ashburn-1`, select `biobox-bm-opt3-r26-12-1` $\to$ **Actions** $\to$ **Terminate**, check **`Permanently delete the attached boot volume`**, and confirm state reaches **`Terminated`** (`$0.00/hr` ongoing cost; `biobox-vcn` and its gateways carry `$0.00` charge when idle).

---

## 8. Release Scope Plan: `r26.12.1` Shakedown, Then `r26.12.2` at Scale (PI, `2026-12-02 22:26 CST`)

Decision: do not enlarge `r26.12.1`. Run it as planned to prove the host and measure it, then cut one large `r26.12.2` on the same instance if the gates below pass.

### 8.1 Why Not One Large Release Now

A single release of every staged stage (`75` stages, `1,006.58 Gbp` *derived*, `STATUS.md` A1; `1,121.28 Gbp` *derived* with `C-92`'s `114.696 Gbp`) is affordable but not yet safe:

| Item | Value | Label |
|---|---|---|
| `r26.11.4` release train build | `25,419.69` CPU-min (`424` CPU-h) | *measured*, `wilkcomp02`, `driver.log` rates at end of `c46-train-rel-4`, `2026-12-01` |
| `r26.11.4` pack build, killed attempt `c46-train-pack-4` | `448,291` CPU-s (`124.5` CPU-h) before SIGTERM | *measured*, `wilkcomp02`, `c46-train-pack-4.log`, `2026-12-02` |
| CPU for a `~1 Tbp` release | `2,500–3,500` CPU-h | *estimate* (`r26.11.4` build + pack scaled by `~3.5x` new sequence, plus superlinear clustering) |
| Wall time and cost on `BM.Optimized3.36` | `40–60 h`, `$110–$165` | *derived* (`2,500–3,500` CPU-h / `72` threads at `~85%` use; `x $2.712/h`) |
| `cluster.finish.nr90` / `cluster.finish.nr50` at `245,081,508` proteins | `232.80` / `211.45` CPU-min, single process | *measured*, `wilkcomp02`, `r26.11.4`, `STATUS.md` A0 |
| Same steps at `~850M` proteins (`~1 Tbp`) | `> 800` CPU-min each | *estimate* (linear-or-worse scaling from `245M`) |
| `nr50` prefilter peak RSS at `245M` proteins | `153.69 GB` | *measured*, `wilkcomp02`, `driver.log` (`cluster.nr50.11.prefilter`), `2026-12-01` |
| Cluster scratch peak at `245M` proteins | `391.65 GB` | *measured*, `wilkcomp02`, `r26.11.4.cluster`, `STATUS.md` A0 |
| Host RAM / local NVMe | `512 GB` / `3.84 TB` | *published*, §2 |

1. **A known guard stop.** At `~1 Tbp` the two `cluster.finish` steps exceed the profile's `cpu_min_per_process = 300` and leave `71` of `72` threads idle while they run. The `_prepare_level` split card (`STATUS.md` A2) must land first.
2. **Unmeasured memory and disk at scale.** Root (`~1 TB` *estimate*) plus cluster scratch (`~0.9 TB` *estimate*) plus inputs may fit `3.84 TB` and the prefilter may fit `460G`, but neither is measured; running out `40 h` in wastes the credit.
3. **A new host.** Nothing has run on Ubuntu `24.04` with Apptainer on OCI and the cross-host `S0` byte-identity gate (§5.3) has not been passed. An estimate miss above `1.50x` stops the build until the PI's explicit word (`DEC-64`, `DEC-82 (7)`), and a bare-metal box with local NVMe bills `$65.09/day` (*derived*, `24 x $2.712`) even when stopped.
4. **A coarser saturation curve.** Jumping from `287.03` to `~1,006` Gbp leaves one wide gap in the per-release plots (`DEC-100`).

### 8.2 Sequence

1. **`r26.12.1` as planned** (`24` stages, `438.238 Gbp`, `~18–22 h`, `~$49–$60`, *derived* §2). Record per-step CPU, wall time, peak RSS and scratch on this host; these decide whether `512 GB` and `3.84 TB` hold for `~1.1 Tbp`.
2. **In parallel, on the laptop:** land the `_prepare_level` split card and recalibrate `stage_est` from the `r26.12.1` OCI rates.
3. **`r26.12.2` as one large release on the same instance:** all `19` staged templates (`O4..SYMPLNT1B`, `568.342 Gbp`) plus `EXT2A`, `EXT2B`, `EXT2C`, `PHG2` (`114.696 Gbp`) once `C-92`'s stage is promoted, taking the release from `438.238` to `~1,121.28 Gbp` (*derived*). Keep the instance running between the two releases instead of terminating and re-copying `~400 GB`; run the PI search on `r26.12.1` on OCI or after its tars reach `tower`, so the instance does not sit idle.
3a. **Wave settings for `r26.12.2` (PI, `2026-12-09`: "ok put cpu 8 into next one").** `CPUS=8` and `SCAN_JOBS=8` in the wave's environment (in place of `r26.12.1`'s `CPUS=4`, `SCAN_JOBS=18`; `SCAN_JOBS` was `9` until card B-88, `2026-12-09`: B-88 cuts a stage's gene-call plan into `SCAN_JOBS` batches, and beside the CRISPR step's `4` threads (B-84) gene calling has `68`, so `8` batches of `8` run at once and a ninth would wait for a second round; the orchestrating session's change, the PI's word covers `CPUS=8`). Why: gene calling in batches (`stage.genecall_steps`) runs each batch with `--workers` = the stage's `--scan-cpus` (`CPUS`), up to `--scan-jobs` batches at once; on `LR2` the plan made `8` batches of about `121` CPU-min, each on `4` threads, so at most `32` of `72` cores (`976` CPU-min in `~33` min, *measured*, OCI, `2026-12-09`); at `8` threads a batch, `8` batches fill `64`. Domain-scan shards take the same `CPUS` (`8 x 8 = 64` with `SCAN_JOBS=8`; only `O4` is annotated in `r26.12.2`); `crispr_cpus` (profile, `4`) is unchanged. Inputs split by B-82 (Part 2) and `ingest_batch_above_cpu_min` (profile) make ingest parallel too.
4. **Before launching `r26.12.2`:** raise `free-trial-guard` above `$250` (that release alone may cost `~$150` *estimate*) and confirm the remaining promotional credit and its expiry (`$300`, `30` days from `2026-12-02` per §1.1, so `~2027-01-01` *derived*).

### 8.3 Go / No-Go Gates for `r26.12.2` on OCI

Go only if all hold at `r26.12.1` `DONE`:
- `r26.12.1` passed `S0`, every worked-example invariant, and `train_check`, with no guard stop.
- The `_prepare_level` split card is merged and in the tree on the instance.
- Measured `r26.12.1` peaks, scaled to `~1.1 Tbp`, fit the host: `nr50` prefilter `<= ~250 GB` at `r26.12.1` scale, and projected root + scratch + inputs `<= ~3.0 TB` (leaving `~0.8 TB` headroom on `3.84 TB`).
- Enough credit or budget remains for `~$150` (*estimate*) plus a `30%` margin.

If the prefilter or scratch scales badly, split `r26.12.2` into two releases of `~340 Gbp` each (*derived*, `682.04 / 2`) instead of one. If any other gate fails, relay `r26.12.1` (§7 steps 1–3) and Terminate the instance (§7 step 4).

### 8.4 The Chain: `r26.12.2` Started by `r26.12.1`'s `RELAYED`, Gates Checked by Script (card A-44)

Why (PI, `2026-12-09`: "1, 4, 5, then 2"): between `r26.12.1`'s steps the instance billed `$2.712/h` while people decided (the tree swap alone idled `42` min), the train rehearsal ran beside the wave and was refused, `SAG1`'s inputs were found wrong only when the wave reached it, and the relay pulled every tar in one stream after the build. The scripts are now in the repository: `scripts/oci/r26122_pipeline.sh` (the chain, one `systemd --user` unit on the instance), `scripts/oci/tower_relay.sh` (on `tower`) and `scripts/oci/oci_metrics.py` (started by the chain); `scripts/oci/README.md` gives every step, the launch lines and the dry run.

1. **Wait.** The chain may start at any time; it waits for `r26.12.1`'s `RELAY_READY` (card A-44d; `RELAYED` and `tower`'s sums are waited for after the train rehearsal, item 4), then copies `/tmp/if2453/tree` into its own directory (`/tmp/if2453/c46/pipeline_r26_12_2/tree`): the tree for `r26.12.2` (B-82 Part 2's sidecar of split-set sums, B-85) must be in `/tmp/if2453/tree` by then. In that copy each template's `SUM=` lines are replaced by its split set's, read by stage from `planning/measurements/2026-12-08_b82_split_sums.tsv` (the repository's templates keep the unsplit lines); each split set must sit at its template's `INPUTS` path (`/tmp/if2453/s2/inputs/<STAGE>/`, where its `objects.json` names the parts), copied there from `tower:sources/<STAGE>.split/`.
2. **Gates** (§8.3, as card A-44 proposes them; thresholds are variables at the top of the script and **not yet approved by the PI**: the chain does not start without `GATES_APPROVED`): `r26.12.1`'s train `DONE`; `train_check` all pass; both worked examples present with `0 FAIL` and `0 missing`; no guard stop in the `24` stages' or the train's `driver.log`; every tar of `r26.12.1`'s `relay.sha256` in `tower`'s `SHA256SUMS.r26_12_1`; the `nr50` prefilter's peak RSS (`r26.12.1`'s run records) x (`438.238 + 683.038`) / `438.238` Gbp `<= 430 GB` (*derived* scale `2.559`; proteins taken as proportional to bases); the projected total use of `/tmp` (used now + the root's additions + their stage tars + the release tar + the train's scratch peak x `2.559` + the split inputs not yet on `/tmp`) `<= 3.0 TB` (card A-44b), and with `TAR_DIR` or `TRAIN_TMP` on a block volume the same terms by filesystem, each against its own limit (§4.4, card C-106); (hours per new Gbp of the stages `r26.12.1` built after the tree swap x `683.038` + train hours x `2.559` + one rehearsal and one full before per conf kind) x `$2.712` x `1.3` within the spend cap, which is `GATE_SPEND_MAX_USD` if given and otherwise the credit left (`$299.50` less the instance's cost since `2026-12-08T15:37:58Z`, DEC-111; card A-44b); every `SUM=` file of the `23` templates at its `INPUTS` path. All into `GATES.json`; one failed gate writes `FAILED`. Since card A-44d the `tower` gate is checked later, at step `wait_relayed` (item 4), and recorded in the same file.
3. **Promote** the `23` templates against `r26.12.1`'s root with card A-29's ownership and promote (`a29_r26_11_5_chain.py`: every stage of `r26.12.1`'s manifest an owner, the inputs read at their `INPUTS` paths, so no `/stor` path is needed); any problem, any `EXPECT` discrepancy, or measured new bases more than `20%` from the `683.038 Gbp` the gates projected from writes `FAILED`. The confs and a note with the ownership table go into the chain's tree copy and `promoted/`, to be committed afterwards.
4. **Inputs, then rehearsals, before the wave:** every promoted conf's `SUM=` files read at `INPUTS` (a failure names the stage); `release_train.sh rehearse` alone on the host; then (card A-44d) step `wait_relayed`: `r26.12.1`'s `RELAYED` and `tower`'s verified sums of `r26.12.1` on the instance (`tower_relay.sh attest`, run on `tower` after that relay ends), then the `tower_verified` gate into `GATES.json` (a failure writes `FAILED`), then the optional retire of `r26.12.1`; then `stage_wave.sh --rehearse-kinds` rehearses each conf kind before the first stage is built (without B-85 in the tree the chain stops).
5. **Wave and train** as for `r26.12.1` (§6), with `CPUS=8 SCAN_JOBS=8` (§8.2 3a); then `added_r26_12_2.tar`, every tar's sha256, `RELAY_READY`.
6. **Relay:** `tower_relay.sh watch` pulls each stage's tar as the wave writes it at `--bwlimit 12000` (about `0.4` CPU on the instance at `15 MB/s`, *measured* `2026-12-08`; `run-step` rounds our processes to whole CPUs, so under `0.5` the build loses no thread), the rest with `3` streams at `RELAY_READY`, then the records, then `tower`'s sums and `RELAYED` on the instance. Terminate stays a person's step (§7 step 4).

Stops as for `r26.12.1`: `FAILED` (never moved or lifted by a script; a person reads it, moves it aside and relaunches), `oci_root/STOP` (a clean stop, `STOPPED`, no `FAILED`). The disk gate counts the stage tars in `root_backups/` and the restore's `stage_tars/` (`~446 GB`, in `/tmp`'s use now) since card A-44b.

Before launch (card A-44c, 2026-12-09):

1. **Cost by stage.** `r26.12.1`'s `20` post-swap stages cost `0.5–1.3 h` each whatever their size (`INPH2604`, `36 MB`: `0.66 h`; `DPN1`: `0.49 h`; `RMD1`, `13.2 GB`: about `3 h`; *measured*, the instance, 2026-12-09), so A-44b's hours per new Gbp (`~0.195 h/Gbp`) x `683` Gbp gave about `147 h` and `$519` with the margin (*derived*) against about `$180` of credit left (*derived*): the gate would have failed at `RELAYED` on a rate that is mostly per-stage overhead. The gate now fits `wall_h = a + b x new Gbp` by least squares per conf kind (`stage_driver.sh`'s `kind=` facts, read from each stage's conf in the tree), a kind with fewer than `3` stages or a fit with `a < 0` or `b < 0` taking the fit over all post-swap stages, and sums `a + b x new Gbp` over the `23` chain stages (each one's new Gbp: the ownership step's when it has run, else its share of `683.038` Gbp by its template's `SUM=` bytes, *derived*). With no usable fit the per-Gbp projection stands. A stage resumed after a `STOPPED` line is timed from the wave's restart line. No speed-up of `r26.12.2`'s settings is credited. `GATES.json` records each fit, its residuals and each chain stage's term.
2. **Disk.** The sum already counts `r26.12.2`'s own release tar (`release_tar`: `r26.12.1`'s release tar x the total ratio, one copy beside the root's additions; card A-44b's code); A-44c found the term there and did not add a second one.
3. **Retire, optional.** `RETIRE_PREV=1` (default `0`; the PI's choice, DEC-98 (1)) adds a step `retire` (since card A-44d after `train_rh` and `wait_relayed`, before the wave): `bio-box release retire --keep-latest 0` of `r26.12.1` in the image, as the `r26.12.1` pipeline retired `r26.11.4` (§1.2: local `--tar`, `tower`'s `--copy`, sha256 as `tower` verified it, no `--profile`), only when the `tower_verified` gate passed; output in `$P/retire.log`; a non-zero exit or no `archived/release=r26.12.1.json` after writes `FAILED`. Without it `r26.12.1` stays live, every stage's `after` verifies it in full and its release files stay on `/tmp`.
4. **Launch** with `TREE_SRC=/tmp/if2453/tree_r26122` (and the script from that tree): the `r26.12.1` pipeline still runs from `/tmp/if2453/tree`. Lines in `scripts/oci/README.md`. Not covered by the gates, for the PI: DEC-108 moves new scans to Pfam `39.0` from `r26.12.2`, while the `r26.12.2` templates and `stage_driver.sh` know only `pfam 38.2`.

Start at `RELAY_READY` (card A-44d, 2026-12-10): only the `tower_verified` gate and the retire of `r26.12.1` need its relay finished; the tree copy, split sums, metrics, the other gates, ownership, promotion, the inputs check and the train rehearsal need only its `RELAY_READY` (its train and release tar done). So the order is: `wait` (`RELAY_READY`), `tree`, `split_sums`, `metrics`, `gates` (all but `tower_verified`), `ownership`, `promote`, `inputs`, `train_rh`, `wait_relayed` (`RELAYED`, `tower`'s sums, `tower_verified`), `retire`, `wave`, `train`, `release_tar`, `relay_ready`; that much of the chain runs beside the relay of `r26.12.1`'s release tar (about `1–2 h`, *estimate*). A chain relaunched with a `wait.DONE` of the earlier rule runs `wait_relayed` too. Launch it before `r26.12.1`'s `RELAY_READY`; stop a waiting chain's unit before its script file is replaced (bash reads a script as it runs).

### 8.5 The Pfam `39.0` Backfill on Idle Cores (card B-86f; DEC-109, DEC-120)

Why: the wave leaves most of the host idle (`r26.12.1`: mean busy `4.3%`, *measured*, `samples.jsonl`), and DEC-109 (2) rescans every annotated stage with Pfam `39.0` so that `r26.12.3` is all-`39.0`. `scripts/oci/backfill_run.sh` starts that scan beside the build, into the backfill root (`/tmp/if2453/bio-box/backfill/root`, the profile's `backfill_root`), where no release sees it until a train admits it (B-86d). `r26.12.2` stays on `38.2` (DEC-119 (6)): its train's admission holds `39.0` while any annotated stage of its plan lacks a complete `39.0` scan (DEC-109 (3)).

1. **Two units.** The controller (`src/biobox/backfill_gate.py control`, B-86b and B-86g; the host's `python3 -I`, since it calls `systemctl --user`) in unit `biobox-bf-control` outside the slice: it sets `biobox_backfill.slice` to `CPUWeight=idle`, `MemoryMax=32G` (the profile's `backfill_mem_max`, *estimate*), gives it whole idle cores as `CPUQuota`, and freezes it when a wide step starts, during `mmseqs prefilter`/`linclust`, or when memory runs short. The driver (`bio-box backfill run`, B-86c) in the image, in unit `biobox-bf-1` of the slice, starts only once the controller's unit is active; `run-step` leaves the slice out of the build's count (B-86a), so no build step holds for it.
2. **Refusals** (nothing is started): `oci_root/STOP` or the backfill root's `STOP`; `oci-r26121-pipeline` or any `c46-train-*` unit active (`r26.12.1`'s train tree counts the slice, DEC-120 (1); `r26.12.2`'s train shares the prefix); any unit not named `biobox-bf-*` in the slice (the DEC-120 staging units run there, and the controller would cap, throttle and freeze them too: start the backfill after them, and no staging unit in the slice while it runs); the HMM file not `refdb.yaml`'s `pfam 39.0` entry (`658389433` bytes, sha256 `277356d1ceeba7ed3fc554bfe0ad58fdd87e52c26c1cf490cc90610dbc098f0e`, `53275` models) or not readable as the driver reads it; the driver already running.
3. **Order:** the driver's own queue (DEC-109 (2), design §4.2): the stages annotated with `38.2` first, smallest estimate first, then the `called` stages. `--rate-factor 1.574` (`stage.SCAN_RATE_FACTOR`, *measured*, R-28) is passed explicitly until R-30 makes it the default.
4. **Before Terminate** (design §5): `backfill_run.sh stop` writes the backfill root's `STOP` and waits for both units to end (running shards finish; the controller exits once the slice is empty); then the backfill root, `rate.jsonl` and the logs go to `tower` as one tar with its sha256 (`scripts/oci/README.md`, "The backfill"). Remove the `STOP` by hand before the next start.

```bash
# On the instance, as the account, from a tree holding B-86b..g and R-29 (its own copy; the chain's trees are untouched)
bash /tmp/if2453/tree_backfill/scripts/oci/backfill_run.sh check
bash /tmp/if2453/tree_backfill/scripts/oci/backfill_run.sh start
bash /tmp/if2453/tree_backfill/scripts/oci/backfill_run.sh status
# Before Terminate
bash /tmp/if2453/tree_backfill/scripts/oci/backfill_run.sh stop
```

The launcher calls `systemctl` only to read (`is-active`, `list-units`) and starts only `biobox-bf-control` and `biobox-bf-1`; it never stops, freezes or changes the chain's (`oci-r26122-*`), `r26.12.1`'s (`oci-r26121-*`), the trains' (`c46-*`) or the stages' units. Logs in `/tmp/if2453/bio-box/backfill/logs/`. The gate's OCI acceptance (B-86b: a judged build step within `5%` beside a saturating backfill) is measured separately.
---

## 9. Tests on the Instance (`pod_pytest.sh --host oci`, card C-102, DEC-114)

Why: a whole suite takes `1.5–3 h` on the pod (*measured*, 2026-12-09, DEC-114) and should take `10–20` min on the instance's `72` threads (*estimate*, DEC-114), and a run started through a foreground `ssh` dies when the laptop sleeps (twice on 2026-12-09). The rule (DEC-114, AGENTS §5.5): while the instance is up, tests may run there, detached, in the profile's `backfill_slice` (`biobox_backfill.slice`, which `run-step` leaves out of its count, card B-86a), only when no build unit is active or the build is in a one-thread step; a build always has the cores; the pod stays the default host and the instance is never kept up for tests alone.

How it runs (`scripts/pod_pytest.sh` header, `scripts/oci/oci_pytest_guard.sh` header):

1. **Launch** from the laptop: `OCI_HOST=ubuntu@<OCI_IP> sh scripts/pod_pytest.sh <ID> --host oci [--shards N] [pytest args]` mirrors the tree to `/tmp/if2453/ci/<ID>` on the instance (`OCI_HOST` is never written into the repository), then runs `oci_pytest_guard.sh launch` there and returns at once with the unit names. Without test paths the test files are dealt round-robin over `N` shards (default the instance's threads over `2`, at most `32`: `32` on `BM.Optimized3.36`, *derived*); with test paths, one shard.
2. **Units:** the shards run at once in one unit, `biobox-pytest-<ID>`, a `systemd-run --user --collect` service in `biobox_backfill.slice` with `CPUWeight=idle`, `OOMScoreAdjust=1000`, `IOSchedulingClass=idle`, `MemorySwapMax=0` and `MemoryMax` = the profile's `backfill_mem_max` (`32G`, `BIOBOX_OCI_MEM` overrides it), so all shards together stay within `32G` and the build scope's `460G` + `32G` fit the host (profile, §4.3). The slice itself is left as it is: since DEC-120 other work shares it (on 2026-12-11 `c100-screen` and `c94-stage-b`, `64G` caps each, `33.6 GB` in use, *measured*, the instance, `systemctl --user show`), and the first version's `set-property MemoryMax=32G CPUWeight=idle` on the slice would have capped and slowed them too. Each shard runs `pytest -q` in the test image under `ionice -c 3 nice -n 19` with `OMP_NUM_THREADS=2`, output in `/tmp/if2453/ci-tmp/<ID>-<k>/out.log`, exit status in `.../rc`, base temp `.../bt`.
3. **Never beside a wide build step:** the launcher refuses (exit `3`, one line naming the unit, step and threads) while a build unit runs a step of more than one thread. Build units are the names `stage_driver.sh` and `release_train.sh` start (their lock lists, `<stage>-<n>` and `<stage>-rh-<n>` of every conf and template; `c46-*` holds the train's `rel`, `pack`, `admit` and worked-example units) and the instance's release pipelines and chains (`oci-*-pipeline`, `oci-*-chain`, `oci-*-train*`: their own steps, such as the chain's ownership readers, run in the unit or in a scope it starts). A step's threads are `BIOBOX_THREADS` in a process's environment (which `run-step` gives every step), or the largest `--threads`, `--cpus`, `--cpu`, `--workers` or `--jobs` in the argv of a process in the unit's tree, except `build-stage`'s own (its `--threads` is the allowance its steps share, each stating its own). The second rule was added on 2026-12-11 after the guard, checked against the instance, took `r26.12.1`'s worked examples (`search hmm --threads 35`, no `run-step`, no `BIOBOX_THREADS`) for "no live step"; the chain's unit was not a build unit then either. A watcher unit, `biobox-pytest-<ID>-guard`, polls every `5` s while shards run: it freezes them (`systemctl --user freeze`) when a wide step starts, or when systemd gives no answer, and thaws them when the step ends; every change is a line in `/tmp/if2453/ci-tmp/<ID>.guard.log`. A frozen test keeps its memory and its work, but its clock runs on, so a test with a timeout may fail after a long freeze.
4. **Results:** `sh scripts/pod_pytest.sh --host oci --wait <ID>` polls every `30` s (at most `4` h; it runs the guard's poll too) and prints every shard's summary line when all ended (exit `0`, or `1` if one failed); `--status <ID>` prints them now (exit `75` while one runs). A laptop that sleeps loses nothing: `--wait` again.
5. **The image:** `/tmp/if2453/runtime/images/bio-box-test_faec1f4.sif` (`BIOBOX_OCI_IMAGE`), the pod's default test image (card C-32), sha256 `70263973ed38dd782bc2d4e59dd3bc934f8f2769facd3c20c361b694cfc2ddf4` (*measured*, wilkcomp02, `sha256sum`, 2026-11-13; `tests/r0/test_runbook.py`); the launcher refuses (exit `4`) unless the file on the instance has that sha256 (`BIOBOX_OCI_IMAGE_SHA256` for another image). How it reached the instance (card C-102, 2026-12-11 22:41–22:42 UTC): from the pod's `/stor/home/if2453/bio-box/images/bio-box-test_faec1f4.sif` (`888,758,272` B, sha256 `70263973ed38dd782bc2d4e59dd3bc934f8f2769facd3c20c361b694cfc2ddf4`, *measured*, wilkcomp02, `sha256sum`, 2026-12-11) through the laptop, one `rsync -a --partial` each way, to `/tmp/if2453/runtime/images/bio-box-test_faec1f4.sif` on the NVMe (`888,758,272` B, sha256 `70263973ed38dd782bc2d4e59dd3bc934f8f2769facd3c20c361b694cfc2ddf4`, *measured*, the instance, `sha256sum`, 2026-12-11); its line was appended to `/tmp/if2453/runtime/images/SHA256SUMS` beside the build image's, and `sha256sum -c` passes for both. (The boot disk's copy of §1.2 is still at `/stor/home/if2453/bio-box/images/` on the instance and was left as it is.)

**Running a suite** (the card's acceptance run, and any worker's or integration branch's): the whole suite while no build runs on the instance, or while the build is in one-thread steps (the guard decides only between steps of a build that is running; it does not ask whether one is about to start). From the laptop, in the branch's worktree:

```bash
export OCI_HOST=ubuntu@<OCI_IP>
ssh "$OCI_HOST" sh /tmp/if2453/ci/C-102/scripts/oci/oci_pytest_guard.sh check
env BIOBOX_TREE=/tmp/biobox-wt/C-102 sh scripts/pod_pytest.sh C-102 --host oci
sh scripts/pod_pytest.sh --host oci --wait C-102
ssh "$OCI_HOST" stat -c '%y %n' /tmp/if2453/ci-tmp/C-102.units /tmp/if2453/ci-tmp/C-102-0/rc /tmp/if2453/ci-tmp/C-102-31/rc
```

(The `check` line works once a first launch has mirrored the tree; before that, the launch runs the same check.) Record every shard's summary line and the wall time (*measured*: from the units file, written just before the unit starts, to the last `rc`; `ls -l --time-style=full-iso /tmp/if2453/ci-tmp/C-102-*/rc` gives every end), compared with the pod's `1.5–3 h`. Expected from §1.2's single-process run on this image (`4 failed, 5377 passed`, `1:43:36`): `test_b78b_syn100_..._parts_match_their_estimates[1,3,8]` fail their CPU-minute band on this host's faster cores (host facts, not wrong outputs); `test_a37_live_pod_pytest_container_inherits_idle_ioprio` should now pass (the shards run under `ionice -c 3`). With `32` shards in `32G` the shards average `1 GiB` each (*derived*); if the unit's cap kills a shard's pytest (exit `137` in its `rc`, or an out-of-memory line in `journalctl --user -u biobox-pytest-C-102`), run again with fewer shards (`--shards 16`), or with `BIOBOX_OCI_MEM=64G` only when no build will run during the suite. Afterwards remove `/tmp/if2453/ci/C-102` and `/tmp/if2453/ci-tmp/C-102*` on the instance.
