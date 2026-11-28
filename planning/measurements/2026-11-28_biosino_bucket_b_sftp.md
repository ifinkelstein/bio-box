# Biosino `NODE` Bucket B (`> 200 MiB` SFTP-Only Public Catalogs) — Deferred Grab Dossier (`C-93`, `DEC-93`)

Recorded `2026-11-28` (`17:30 CST`) at the PI's instruction: *"grab dryad and biosino and jgi new finds gently. and rmake a card/memory about biosino bucket b. i will grab it later"* (`DEC-93`).

## 1. Why Bucket B Requires SFTP

Biosino `NODE`'s web/REST HTTPS download endpoint (`POST https://www.biosino.org/node/api/download/node/data/public/{datNo}`) enforces a hard **`200 MiB` (`209,715,200` B)** file-size ceiling (*measured*, `2026-11-28`, `HttpDownloadDialog-e10f18bf.js` & live probe on `OED01327656`). All `<= 200 MiB` public files (`289` initial files + `369` bonus files in `biosino_node_bonus_http_r26_12`) stream over HTTPS, whereas `Public` files `> 200 MiB` are served exclusively via **Biosino `NODE` SFTP** (`sftp://fms.biosino.org:44398`, `SftpDownloadDialog-648e31b4.js`).

## 2. Exact Bucket B Inventory (`11` Public Files Across `10` Catalogs = `20,187,827,836` B / `20.19 GB`)

All byte counts and MD5 checksums below are *measured* from the Biosino `NODE` JSON API (`getPublicDataList` / `getDataList`) on `2026-11-28`; the total (`20,187,827,836` B = `20.188 GB`) is *derived* by summing the `11` file sizes.

| Subdir | Parent ID | `datNo` | Filename | Exact Bytes (*measured*) | Provider MD5 (*measured*) | SFTP Path on `fms.biosino.org:44398` | Biological Content |
|---|---|---|---|---:|---|---|---|
| `CPR1_PBGD` | `OEZ00021651` | `OED01327656` | `PBGD.tar.gz` | `5,561,765,896` | `e6ee4216038ec76215e27c5d56b1615d` | `/Public/byAnalysis/OEZ00/OEZ0002/OEZ000216/OEZ00021651/PBGD.tar.gz` | Global *Patescibacteria* (CPR) Genome Dataset (`24,523` genomes, `13,242` HQ *published*; companion to landed `PPGD.tar.gz`) |
| `VENT_PROK_MAGS` | `OEZ00021644` | `OED01357886` | `VentProkGenome.tar.gz` | `4,026,980,856` | `7a0c21c887448f01eaf535af6de3be0b` | `/Public/byAnalysis/OEZ00/OEZ0002/OEZ000216/OEZ00021644/VentProkGenome.tar.gz` | Global hydrothermal-vent prokaryotic MAG catalog (`2026-08-11`) |
| `VENT_VIR_VOTUS` | `OEZ00021625` | `OED01357885` | `VentVirGenome.tar.gz` | `899,429,756` | `6c32ed720642c6f34f48c9660f7278a7` | `/Public/byAnalysis/OEZ00/OEZ0002/OEZ000216/OEZ00021625/VentVirGenome.tar.gz` | Global hydrothermal-vent viral genome catalog (`2026-08-11`) |
| `OVPIN_OCEAN_VIR` | `OEZ00023141` | `OED01391023` | `combined_OVPIN_viral_contigs_20260828_gscore0.95.fna.gz` | `372,945,370` | `683ff46d568a7680682aea60b460ce7d` | `/Public/byAnalysis/OEZ00/OEZ0002/OEZ000231/OEZ00023141/combined_OVPIN_viral_contigs_20260828_gscore0.95.fna.gz` | Global Ocean Viral–Prokaryote Infection Network (`gscore >= 0.95` viral contigs, `2026-11-12`) |
| `TBPGD_TRANSPOSABLE_PHAGES` | `OEP00003495` | `OED00803654` | `TBPGD.fna` | `660,323,121` | *(verify via NODE SFTP dialog or `SHA256SUMS` at pull)* | *(project SFTP path under `/Public/byProject/OEP00/OEP0000/OEP000034/OEP00003495/` — confirm exact subpath in NODE SFTP dialog for `OED00803654`)* | **Transposable Phages Database** (Mu-like / transposable *Caudoviricetes* genomes) |
| `AMD_VIROME` | `OEZ00008166` | `OED00652594` | `vOTU_5000bp.fna.gz` | `412,582,108` | `e72e3fe957a49acac83ecd89cf1d028a` | `/Public/byAnalysis/OEZ00/OEZ0000/OEZ000081/OEZ00008166/vOTU_5000bp.fna.gz` | Acid mine drainage extremophile DNA virome (`>= 5,000 bp` vOTUs) |
| `THREE_ESTUARIES_MAGS` | `OEZ00021752` | `OED01148792` | `all_MAGs.fa` | `4,259,894,651` | `09246abc5d8e6c9f8e2323b59a360f6b` | `/Public/byAnalysis/OEZ00/OEZ0002/OEZ000217/OEZ00021752/all_MAGs.fa` | Three Estuaries prokaryotic MAG compendium (`2025-12-08`) |
| `PRE_PEARL_ESTUARY_VIR` | `OEZ00007907` | `OED00628430` | `PRE_viral_contigs_95-80.fna` | `650,531,160` | `0b9588e168098f14976b7aaa8516fc50` | `/Public/byAnalysis/OEZ00/OEZ0000/OEZ000079/OEZ00007907/PRE_viral_contigs_95-80.fna` | Pearl River Estuary `95% ANI / 80% AF` dereplicated vOTU populations |
| `PRE_PEARL_ESTUARY_VIR` | `OEZ00007907` | `OED00628492` | `PRE_viral_contigs.fasta` | `1,033,465,001` | `1ca3633f339ca297b57ff8ec416c347a` | `/Public/byAnalysis/OEZ00/OEZ0000/OEZ000079/OEZ00007907/PRE_viral_contigs.fasta` | Pearl River Estuary full unclustered viral contigs (optional if `95-80` reps suffice) |
| `GGV_GUT_VOTUS` | `OEZ00009593` | `OED00768801` | `GGV_vOTUs_10840.fna` | `242,024,369` | `3fd32497cadb8104297980b6e7106b56` | `/Public/byAnalysis/OEZ00/OEZ0000/OEZ000095/OEZ00009593/GGV_vOTUs_10840.fna` | `10,840` gut viral vOTUs |
| `VIBRIO_DE_NOVO_DB` | `OEZ00021878` | `OED01313255` | `De_novo_Vibrio_assemblies.tar.gz` | `2,067,885,548` | *(verify via NODE SFTP dialog or `tar -tzf` + `SHA256SUMS` at pull)* | `/Public/byAnalysis/OEZ00/OEZ0002/OEZ000218/OEZ00021878/De_novo_Vibrio_assemblies.tar.gz` | *Vibrio* host genome database (`2026-03-19`, companion to `OEZ00021877` `PirAB+_Vibrio_phage.fna.gz`) |

*(Optional large unbinned contig set left out of Bucket B unless wanted later: `OEZ00008947` / `OED00703901` `TG2G` `Non_redundant_contig.fasta`, `46,171,375,510` B = `46.17 GB` *measured*.)*

## 3. Embargoed / Application-Gated Biosino Items (Bucket C — Track for Later)

1. **`MEER-VD` Mariana Hadal Trench Viral Catalog (`OEP00004578`, `OED00850222` / `OED00850223`):** `DOSVG_vOTU_contigs_sequence.fna.gz` (`3,037,238,685` B = `3.04 GB` *measured*) — currently `security=Restricted` on NODE with `publicDate: 2027-11-13` (*measured* API metadata, `2026-11-28`). Check again after embargo release or request access on NODE.
2. **`MEER` Mariana Hadal Trench `7,564` Prokaryotic SRGs (`LMSG_G000037053.1..LMSG_G000044616.1` on `eLMSG`):** requires email application per `https://www.biosino.org/mash/meer/home` (`OEP00004067` on NODE holds only `67.92 TB` of raw `.fq.gz` reads).

## 4. How to Grab Bucket B Later (5-Minute Recipe)

1. Log into `https://www.biosino.org/node`, open any Bucket B analysis (e.g. `https://www.biosino.org/node/analysis/detail/OEZ00021651`), click **Download -> SFTP Download**, and copy the temporary NODE SFTP username/password shown in the SFTP dialog (or use the NODE Filezilla/SFTP client credentials).
2. Store credentials privately in `chmod 600 /root/.biosino_sftp` on `tower` (never in git or command lines), and pull gently (`1` stream, `ionice -c 3 nice -n 19`) into:
   - `tower:/mnt/user/research-bulk/bio-box/sources_incoming/BIOSINO_BUCKET_B/<SUBDIR>/`
3. Verify exact byte counts, provider MD5 digests from §2, and `gzip -t` / `tar -tzf` / FASTA `>` headers, write `SOURCE_URLS.tsv` + `SHA256SUMS`, stamp `biosino_node_bucket_b_sftp` in `sources.yaml` via `r26_sync_sources_ledger.py`, and execute card **`C-93`** to relay and stage.
