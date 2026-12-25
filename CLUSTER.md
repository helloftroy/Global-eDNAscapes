# Running the coverage project on the morrill cluster (HPC2, Mississippi State)

Moved here from `biogoship_granite_kegg/CLUSTER.md` on 2026-12-17 (user request: a separate repo for the coverage /
Global eDNAscapes work). The general cluster notes below are copied from that file; the job table keeps only the
coverage-project rows (X8, X10-X15, X17), with their original numbers.

## How the two repos fit together on the cluster

- Clone this repo next to the Bio-GO-SHIP tree, once:
  `cd /scratch/morrill/users/hmp278 && git clone https://github.com/helloftroy/Global-eDNAscapes`
- **Submit every job in this repo's `cluster/` from this repo's root**:
  `cd /scratch/morrill/users/hmp278/Global-eDNAscapes && git pull && sbatch --account=191001-364393 ... cluster/<job>.sbatch`.
  The job's `.out` / `.err` land in this repo's `logs/`.
- Data, conda environments, run lists and other logs stay in `/scratch/morrill/users/hmp278/biogoship_granite_kegg`
  (`BGS_REPO`). `cluster/env.sh` here sources that tree's `cluster/env.sh` (same Python environment, same `cd`), so
  `data/...` and `logs/...` paths in the jobs and in the commands below still mean the Bio-GO-SHIP tree. Example:
  `--list` writes `logs/singlem_runs_<stamp>.tsv` into the Bio-GO-SHIP tree, and `RUNLIST=logs/...` is read from there.
- Jobs that are not in this repo's `cluster/` (external_tiles, external_embed, map_reads, count_reads and other
  shared Bio-GO-SHIP jobs) are still submitted from `biogoship_granite_kegg`, as before. That repo must be pulled too
  when a row says so.
- Python scripts in this repo read data from `BGS_REPO` (default: `../biogoship_granite_kegg` next to this repo)
  and import the shared model code (`main_model.py` and others) from it; this repo's own modules come first
  (`scripts/_code_first.py`).

## Access

- Host `orion-login.hpc.msstate.edu` (SSH alias `hpc2`), user `hmp278`.
- Login is password plus Duo; there is no key-based or non-interactive path. **An
  agent cannot log in.** The working loop is: the agent writes and pushes code, the
  owner pulls on the cluster, submits jobs, and pastes job logs back.
- SLURM allocation: `191001-364393`. Pass it on the command line
  (`sbatch --account=191001-364393 ...`); it is not written into `#SBATCH` headers.
- Repo on the cluster: `/scratch/morrill/users/hmp278/biogoship_granite_kegg`.
  There is no sync with the local copy: `git pull` there after every push.

## Rules that have bitten before

- **`$HOME` is at quota. Nothing may be written there.** Everything goes under
  `/scratch/morrill/users/hmp278/`: data, model weights, Python environments,
  caches, temporary files. A write of even a few kilobytes to `$HOME` fails with
  `[Errno 122] Disk quota exceeded`. `cluster/env.sh` redirects `XDG_CACHE_HOME`,
  `MPLCONFIGDIR`, `HF_HOME`, `PIP_CACHE_DIR`, `CONDA_PKGS_DIRS` and `TMPDIR` to
  scratch, and sets `PYTHONNOUSERSITE=1`.
- **Do not create environments with `conda create`.** Even with `-p` pointing at
  scratch and the package cache on scratch, conda writes its own bookkeeping
  under `$HOME` (`~/.conda/environments.txt`, among others) and dies on the
  quota; this is what failed on 2026-10-13. Build environments as plain virtual
  environments instead: `<python on scratch> -m venv /scratch/.../conda_envs/<name>`
  followed by `pip install` with `PIP_CACHE_DIR` and `TMPDIR` on scratch.
  Activating an *existing* conda environment is fine.
- **Always `cd` into the repo before `sbatch`.** SLURM runs a spooled copy of the
  script, so `$0` does not point at the repo; the jobs use `$SLURM_SUBMIT_DIR`.
- **`conda` is not on `PATH`.** To use a conda environment, jobs source
  `/scratch/morrill/users/hmp278/miniforge3/etc/profile.d/conda.sh` and activate
  it by full path, then check that `sys.prefix` matches. Never activate by name:
  same-named environments exist under `$HOME`.
- **Every job requests `--time=48:00:00`.** There is no penalty, and it avoids jobs
  being killed during slow downloads.
- **Only the `service` partition has internet.** GPU and CPU nodes do not, so
  anything that downloads (data, pip packages, model weights) must run there first.
- Check free space before big downloads: `df -h /scratch/morrill/users/hmp278/`.

## Partitions

| Partition | Internet | Use |
|---|---|---|
| `service` | yes | downloads, environment setup, light processing (lands on a data-transfer node) |
| `gpu-a100` | no | GPU jobs (`--gres=gpu:1`) |
| `morrill` | no | CPU-only work |

Confirm with `sinfo` if a submission is rejected.

## Environments

| Environment | Path | Used by |
|---|---|---|
| `faire-agent` (pre-existing, shared) | `/scratch/morrill/users/hmp278/conda_envs/faire-agent` | product download and tiling (needs only numpy, h5py) |
| `biogoship` (this project) | `/scratch/morrill/users/hmp278/conda_envs/biogoship` | back-tracking (OceanParcels, Copernicus Marine toolbox) and Granite embeddings (torch, TerraTorch) |

`biogoship` is a plain virtual environment (pip, not conda), built by
`cluster/setup_env.sbatch` on top of the Python 3.11 in `faire-agent`;
`cluster/cache_granite.sbatch` adds TerraTorch to it. `cluster/env.sh` activates
either kind: a directory with `pyvenv.cfg` is sourced as a virtual environment,
anything else goes through `conda activate`. Any job can be pointed at another environment with
`--export=ALL,BGS_CONDA_ENV=/full/path`.

Version constraint to keep: OceanParcels 3 requires zarr 2, and xarray from 2026
onward only works with zarr 3. Unpinned, pip installs both and the Copernicus
Marine download fails with `open_group() got an unexpected keyword argument
'zarr_format'`. `cluster/env_packages.txt` therefore holds `xarray<2026` and
`zarr<3`. Re-running `setup_env.sbatch` applies changes to that file.

## Credentials

`cdse_credentials.sh` in the repo root (gitignored, `chmod 600`), copied from
`cdse_credentials.sh.example`. It holds two logins: Copernicus Data Space
(Sentinel-3) and Copernicus Marine (currents).

## Jobs, in order (coverage project)

| # | Job | Partition | What it does | Status |
|---|---|---|---|---|
| X8 | `external_tiles.sbatch` then `external_embed.sbatch`, both with `SETS=ocean_reference` | service, then gpu-a100 | ocean-wide reference draw of Granite tiles (R106, next-paper sampling design): 6,000 random ocean points weighted by area (500 anchors at random days 2016-06 to 2025-06, each with 11 more points within 400 km on the same day so they share scenes), sites from `scripts/build_ocean_reference.py` (committed: `data/external/ocean_reference/`). **Changed 2026-12-02: no SLSTR download, all-OSTIA SST** (SLSTR is slow and often missing; Granite without a temperature channel gives badly shifted embeddings, so SST must be filled, not dropped). Order: git pull; `scancel` the running tiles job (cut tiles are kept; the job resumes); `sbatch --account=191001-364393 --export=ALL,SETS=ocean_reference,MAX_DAYS=0.5,NO_SST=1,OSTIA_ONLY=1 cluster/external_tiles.sbatch` (the log's first line should say `SLSTR download: --no-sst; fill: --ostia-only --overwrite`; the fill step should print `No tile has paired SLSTR SST: offset -0.142 K` or, for tiles cut before the switch, still give every tile offset kind `default`) (about 1,500 OLCI scenes plus their SLSTR orbits; roughly 0.5-1 TB fetched, deleted after cutting; resumable, resubmit if it hits 48 h); after a few hours check `tail logs/bgs_ext_tiles_<jobid>.out` and the scene count in `data/external/ocean_reference/manifests/products.csv`; then `sbatch --account=191001-364393 --export=ALL,SETS=ocean_reference cluster/external_embed.sbatch`. Paste back / scp: `data/external/ocean_reference/manifests/{site_tile_status.csv, products.csv, biogoship_tile_manifest_sst_l4.csv}`, `data/external/ocean_reference/embeddings_sst_l4/` (bundle zip + tile_raw_features.csv), `data/external/ocean_reference/sst_l4_log.csv` | done 2026-12-03 (all-OSTIA tiles; embed job 92762, 2,044 tiles, 1,810 best clear); copied back as `x8_ocean_reference.tar` and unpacked; results R111 |
| X10 | `cluster/seasonal_tiles.sbatch` then `external_embed.sbatch` with `SETS=seasonal_reference` | service, then gpu-a100 | seasonal, cloud-free reference draw for the coverage project (replaces X8's one random day per anchor; COVERAGE_PROJECT.md). Points (in git, `scripts/build_seasonal_reference.py`): 400 coastal anchors 5-100 km offshore (Natural Earth 10 m) + 250 of the X8 open-ocean anchors, 12 points each, 7,800 points. Per anchor and season (DJF/MAM/JJA/SON, any year 2019-2024): the clearest overpass by the catalogue's EFR brightCover, retried on the next-clearest (>= 10 days apart) until >= 6 of 12 points are clear, at most 3 tries. All-OSTIA SST, no SLSTR. Order: git pull; `sbatch --account=191001-364393 cluster/seasonal_tiles.sbatch` (step 1, catalogue ranking, ~2-3 h; round 1 ~3,400 scenes ≈ 31 h at X8's 33 s/scene, so expect one resubmit; each round prints the state per stratum; resumable, resubmit if it hits 48 h); when it ends with `Job finished`, `sbatch --account=191001-364393 --export=ALL,SETS=seasonal_reference cluster/external_embed.sbatch`. Paste back: the `===== final state` table from the .out; tar of `data/external/seasonal_reference/{manifests/*.csv, tile_log.csv, sst_l4_log.csv, embeddings_sst_l4/}` | rounds 2-3 done and embedded 2026-12-07 (R117): 23,931 of 31,200 point-seasons clear. SST bug: 2,883 retry tiles embedded without SST (stale OSTIA cache, fixed in fill_sst_l4.py). Next: git pull; `jid=$(sbatch --parsable --account=191001-364393 cluster/seasonal_sst_refill.sbatch)`; `sbatch --account=191001-364393 --dependency=afterok:${jid} --export=ALL,SETS=seasonal_reference cluster/external_embed.sbatch`. Paste back: tail of the refill .out; bring back embeddings_sst_l4/, manifests/*.csv, tile_log.csv, sst_l4_log.csv, product_log.csv. 2026-12-07 (R118): files returned were still the broken ones (embeddings byte-identical, same 5,652 tiles without OSTIA): check that the refill ran (`sacct`, its .out). Refill + embed back later 2026-12-07 (R120): 25,214 of 25,229 tiles with SST; X10 complete |
| X11 | `setup_singlem_env.sbatch`, `download_reads.sbatch` (`SETS=biogoship_public`), `singlem_profile.sbatch` | service, service, morrill | profiler test for adding samples (R119): SingleM (GTDB) on raw reads; first the 16 R92 libraries (pilot, `biogoship_check`), then the 935 public Bio-GO-SHIP KO-target libraries (1.60 TB; `scripts/build_bgs_public_set.py`, committed list `data/external/biogoship_public/`). Order: git pull; (a) `sbatch --account=191001-364393 cluster/setup_singlem_env.sbatch`; at the same time (b) `sbatch --account=191001-364393 --export=ALL,SETS=biogoship_public,PARALLEL=4 cluster/download_reads.sbatch` (check space first: `df -h .`; `du -sh data/external/*/reads/fastq`); (c) after (a): `SETS=biogoship_check bash cluster/singlem_profile.sbatch --list`, then `sbatch --account=191001-364393 --array=0-15 --export=ALL,RUNLIST=logs/singlem_runs_<stamp>.tsv,TASKS=16 cluster/singlem_profile.sbatch` (if the check reads are gone: download them first with `SETS=biogoship_check`); (d) while (b) runs: `SETS=biogoship_public bash cluster/singlem_profile.sbatch --list`, `sbatch --account=191001-364393 --array=0-39 --export=ALL,RUNLIST=...,TASKS=40,DELETE_FASTQ=1 cluster/singlem_profile.sbatch`; repeat list + submit until `--status` shows all 935 profiled. Paste back: tail of (a) (singlem version, metapackage name); the pilot .out lines (seconds per run); `tar cf singlem_biogoship_check.tar data/external/biogoship_check/singlem` and later `singlem_biogoship_public.tar` | (a) done 2026-12-07 (job 94518): singlem 0.21.4, metapackage S6.5.0.GTDB_r232.metapackage_20260319 (9.7 GB); scratch 283 T free. (b) job 94526: ENA https refused / reset (curl 7, 56); resubmitted with `PROTO=ftp,PARALLEL=2`, running. (c) pilot done (job 94564; ~190 s per Gbp at 16 threads). (d) first public batch submitted on 10 ready runs (list 20261207_185805); re-list as downloads finish |
| X12 | `download_reads.sbatch` + `singlem_profile.sbatch` on `tara_pacific,emo_bon,jgi_flinkstrom`, `faire_metagenomes`, `biogoship_16s` | service / morrill | next steps after X11 (R122): SingleM on the three external sets, then the first new metagenome set (7 FAIRe studies, 332 runs, 230 site-days; 0.65 TB at 20 M pairs), and the download of Bio-GO-SHIP's 16S amplicons (465 runs, 2.4 GB; 443 with a public metagenome) for the harmonization test. Order: git pull; (a) `SETS=tara_pacific,emo_bon,jgi_flinkstrom bash cluster/singlem_profile.sbatch --list`: if runs are `ready`, submit `sbatch --account=191001-364393 --array=0-19 --export=ALL,RUNLIST=logs/singlem_runs_<stamp>.tsv,TASKS=20 cluster/singlem_profile.sbatch` (no DELETE_FASTQ: keep these reads); if `waiting`, first `sbatch --account=191001-364393 --export=ALL,SETS=tara_pacific,emo_bon,jgi_flinkstrom,PROTO=ftp,PARALLEL=2,SUBSAMPLE_PAIRS=20000000 cluster/download_reads.sbatch`; (b) after the biogoship_public download ends: `sbatch --account=191001-364393 --export=ALL,SETS=faire_metagenomes,PROTO=ftp,PARALLEL=2,SUBSAMPLE_PAIRS=20000000 cluster/download_reads.sbatch`, then list + profile as X11 (d) with `SETS=faire_metagenomes`, without DELETE_FASTQ (0.65 TB; keep until the R119 test passes). Update 2026-12-09: fine to start now, alongside the X15 re-download, rather than after biogoship_public; (c) any time: `sbatch --account=191001-364393 --export=ALL,SETS=biogoship_16s,PROTO=ftp,PARALLEL=2 cluster/download_reads.sbatch` (amplicon processing job to come). Paste back: `--list` / `--status` lines; tars of `data/external/<set>/singlem` | written 2026-12-07 |
| X13 | `amplicon_16s.sbatch` (MODE=setup, then run) on `biogoship_16s`; `scripts/singlem_check.py` | service / morrill | R123: 16S amplicons -> ASVs -> GTDB genera for the harmonization test, and a health + agreement check of the SingleM profiles done so far. Order: git pull; (a) `SETS=biogoship_public,tara_pacific,emo_bon,jgi_flinkstrom bash cluster/singlem_profile.sbatch --check` on the login node (minutes), paste back the summaries; (b) `sbatch --account=191001-364393 --partition=service --export=ALL,MODE=setup cluster/amplicon_16s.sbatch` (env + GTDB SSU + SILVA, internet); (c) after it: `sbatch --account=191001-364393 --export=ALL,SET=biogoship_16s cluster/amplicon_16s.sbatch`; (d) recommended: further biogoship_public profiling submissions without DELETE_FASTQ until the R119 test passes. Paste back: the setup .out (GTDB SSU source), the run .out (primer table, ASVs, summary); tar `data/external/biogoship_16s/amplicon` and `data/external/biogoship_public/singlem`. Check run 1 back (R123): external sets agree with KO genera (Spearman 0.83-0.85); failures to diagnose: rerun `--check` (now prints each failure's error line), then re-list and resubmit the failed runs (their reads are still on disk). Check run 2 (R123): all 25 external failures are `diamond blastx` errors (cause now printed by `--check`); biogoship_public runs.csv fixed (24 C13.5 v2 libraries had the v1 run): after the current download ends, rerun `sbatch --account=191001-364393 --export=ALL,SETS=biogoship_public,PROTO=ftp,PARALLEL=2 cluster/download_reads.sbatch` to fetch the 24 v2 runs (38.6 GB) | written 2026-12-08 |
| X14 | `diamond_debug.sbatch` | morrill | R125: SingleM's diamond prefilter fails (exit 1) on 25 external runs, also after a retry with 96 G (job 96474; e.g. emo_bon ERR14888978 on the _2 file); SingleM keeps no stderr. This reruns the exact diamond command on one failing file with its stderr kept and checks the file (gzip, read lengths, characters, seq/qual lengths). `sbatch --account=191001-364393 --export=ALL,SET=emo_bon,RUN=ERR14888978 cluster/diamond_debug.sbatch`. Paste back the .out. **Done (job 96519): the read file is malformed FASTQ (subsample bug), see X15** | written 2026-12-09 |
| X15 | `validate_fastq.sbatch`, then `download_reads.sbatch` and `singlem_profile.sbatch` | morrill / service / morrill | R125: the 25 SingleM failures are malformed subsampled FASTQ files (the KO pipeline read only their clean start). git pull; (a) `sbatch --account=191001-364393 --export=ALL,SETS=tara_pacific,emo_bon,jgi_flinkstrom,faire_metagenomes,FIX=1 cluster/validate_fastq.sbatch` (expect 25 malformed in the first three sets; faire_metagenomes if already downloaded); (b) after it: `sbatch --account=191001-364393 --export=ALL,SETS=tara_pacific,emo_bon,jgi_flinkstrom,PROTO=ftp,PARALLEL=2,SUBSAMPLE_PAIRS=20000000 cluster/download_reads.sbatch` (and faire_metagenomes if any were set aside); (c) `SETS=tara_pacific,emo_bon,jgi_flinkstrom bash cluster/singlem_profile.sbatch --list`, submit as before; (d) `--check`. Paste back: the validation summary, the --check summary | written 2026-12-09 |
| X17 | `setup_kraken2.sbatch`, `download_reads.sbatch` (`SETS=biogoship_public`, 5 M pairs), `kraken2_profile.sbatch` | service / service / morrill (whole big-memory nodes) | R130: Kraken2 + Bracken pilot (GTDB r226 prebuilt index, 644 GB in RAM) after SingleM failed the R119 bar (R127, R128). git pull; (a) `sbatch --account=191001-364393 cluster/setup_kraken2.sbatch` (conda env; 501 GB download, resumable: re-submit the same command if it stops at 48 h; unpack, MD5 check; prints node memory per partition); at the same time (b) the reads of all five sets again (R133; SingleM's DELETE_FASTQ=1 removed them), first 20 M pairs per run: check first with `SUBSAMPLE_PAIRS=20000000 bash cluster/download_reads.sbatch --status` (per set: runs on disk / partial / missing, GB, free space), then `sbatch --account=191001-364393 --export=ALL,PROTO=ftp,SUBSAMPLE_PAIRS=20000000 cluster/download_reads.sbatch` (defaults now: all five sets, SKIP_PROFILED=0; resumable, re-submit at 48 h; `SETS=biogoship_public` first if you want the pilot set sooner); faster: one job per set side by side, `for s in biogoship_public tara_pacific emo_bon jgi_flinkstrom faire_metagenomes; do sbatch --account=191001-364393 --export=ALL,SETS=$s,PROTO=ftp,PARALLEL=2,SUBSAMPLE_PAIRS=20000000 cluster/download_reads.sbatch; done` (failure lists are per job now; cancel a running all-sets job first, never two jobs on one set; if ENA answers 403 in the .err, drop to PARALLEL=1); (c) once (a) prints `Job finished` and reads are in: `SETS=biogoship_public bash cluster/kraken2_profile.sbatch --list`, then `sbatch --account=191001-364393 --array=0-3 --export=ALL,RUNLIST=logs/kraken2_runs_<stamp>.tsv,TASKS=4 cluster/kraken2_profile.sbatch` (each task takes a whole node and needs MemTotal > ~680 GB; if the partition's nodes are smaller, the job stops with a message; paste the sinfo lines from (a)); re-list as the download goes on. Do not delete these reads. Paste back: the `--status` table, the sinfo and MD5 lines of (a), one kraken2 task .out head (memory, cache time, first runs), `--status`; tar `data/external/biogoship_public/kraken2` | written 2026-12-17; download changed to all sets at 20 M (R133) |
| X18 | `download_reads.sbatch` on `paired_16s`, `paired_18s`, `paired_metagenomes` | service | R136: amplicon runs (16S, 18S) that share a site-day with a metagenome, by primer set, plus those metagenomes (lists in this repo's `external_lists/`, copied into the data tree by `cluster/env.sh` at job start). git pull; amplicons in full (small: 28.7 GB and 13.8 GB): `sbatch --account=191001-364393 --export=ALL,SETS=paired_16s,PROTO=ftp,PARALLEL=2 cluster/download_reads.sbatch` and the same with `SETS=paired_18s`; metagenomes at 20 M pairs (~714 GB; 1.49 TB in full): `sbatch --account=191001-364393 --export=ALL,SETS=paired_metagenomes,PROTO=ftp,PARALLEL=2,SUBSAMPLE_PAIRS=20000000 cluster/download_reads.sbatch`. These can run beside the X17 jobs (one job per set). Status: `SETS=paired_16s,paired_18s,paired_metagenomes bash cluster/download_reads.sbatch --status`. Do not delete these reads. Final gate when all download jobs are done (X17 and X18): `sbatch --account=191001-364393 --export=ALL,SETS=biogoship_public,tara_pacific,emo_bon,jgi_flinkstrom,faire_metagenomes,paired_16s,paired_18s,paired_metagenomes,ALL=1,FIX=1 cluster/validate_fastq.sbatch` (re-reads every file: catches any file marked done by the pre-R125 line-count check; FIX=1 sets bad files aside as `.bad` and drops their `.ok`, so rerunning the same download command refetches only those). Then rerun each download command once more to retry the files in `logs/download_reads_failed_<job>.txt`. Paste back: the `--status` table and the validation summary | written 2026-12-17 |
| X19 | `download_reads.sbatch` with `CHAIN` (self-queuing), all sets | service | R138: unattended weekend downloads. Each job queues its successor (afterany on itself) while files are missing, up to CHAIN more jobs, then submits `validate_fastq.sbatch` (FIX=1) for its set. Run from the Global-eDNAscapes root, NOT biogoship_granite_kegg (that tree has the old script: no `--status`, no chaining; running it with bash starts a download on the login node). git pull; stop running download jobs first (they resume; only files in progress restart): `scancel -n bgs_download_reads`. Then: `for s in paired_16s paired_18s; do sbatch --account=191001-364393 --export=ALL,SETS=$s,PROTO=ftp,PARALLEL=3,CHAIN=4 cluster/download_reads.sbatch; done`; `for s in paired_metagenomes tara_pacific biogoship_public emo_bon jgi_flinkstrom faire_metagenomes; do sbatch --account=191001-364393 --export=ALL,SETS=$s,PROTO=ftp,PARALLEL=2,SUBSAMPLE_PAIRS=20000000,CHAIN=5 cluster/download_reads.sbatch; done`; new unpaired amplicon sets (R138; lists pushed after submission, so the jobs pull and re-check every 3 h until they appear): `for s in amplicon_16s_v4v5 amplicon_18s_v9 amplicon_16s_v4; do sbatch --account=191001-364393 --export=ALL,SETS=$s,PROTO=ftp,PARALLEL=3,CHAIN=8,GIT_PULL=1 cluster/download_reads.sbatch; done`. Watch: `squeue -u $USER`; `grep -h Chain logs/bgs_download_reads_*.out`. Status (from this repo root): `SETS=paired_16s,paired_18s,amplicon_16s_v4v5,amplicon_18s_v9,amplicon_16s_v4 bash cluster/download_reads.sbatch --status` and `SUBSAMPLE_PAIRS=20000000 SETS=paired_metagenomes,tara_pacific,biogoship_public,emo_bon,jgi_flinkstrom,faire_metagenomes bash cluster/download_reads.sbatch --status`. Kraken2 (X17 c) can start on biogoship_public reads already on disk. Do not delete these reads. Paste back: both `--status` tables, the `Chain:` lines, the validation summaries | written 2026-12-18 |
| X20 | `amplicon_16s.sbatch` MODE=setup (adds PR2), then MARKER=18S on `paired_18s`, `amplicon_18s_v9`; 16S on `paired_16s` | service / morrill | R139: the 18S (eukaryote) route, and per-run primer detection for sets that mix studies. git pull; (a) `sbatch --account=191001-364393 --partition=service --export=ALL,MODE=setup cluster/amplicon_16s.sbatch` (skips GTDB / SILVA already there; fetches PR2's latest SSU UTAX file and converts it; the .out shows the PR2 URL and two converted headers); (b) after it: `sbatch --account=191001-364393 --export=ALL,SET=paired_18s,MARKER=18S cluster/amplicon_16s.sbatch`, `sbatch --account=191001-364393 --export=ALL,SET=amplicon_18s_v9,MARKER=18S cluster/amplicon_16s.sbatch`, `sbatch --account=191001-364393 --export=ALL,SET=paired_16s cluster/amplicon_16s.sbatch` (add `--partition=service` while the morrill nodes are down, if service allows CPU jobs). Outputs: data/external/<set>/amplicon_18s/ (18S) and amplicon/ (16S): primers.tsv (pair per run), genus_shares.csv.gz, read_steps.tsv, summary.txt. Paste back: the setup .out tail, each job's primer table and summary (`sed -n '/primer pairs per run/,$p' logs/bgs_16s_<id>.out`). Bring back: `tar cf amplicon_X20.tar data/external/{paired_18s,amplicon_18s_v9}/amplicon_18s data/external/paired_16s/amplicon` | written 2026-12-25 |

## Checking a run

```bash
squeue -u $USER                                   # is it running
tail -n 30 logs/bgs_tiles_<jobid>.out             # progress and the final summary
tail -n 30 logs/bgs_tiles_<jobid>.err             # errors
python scripts/download_products.py --dry-run     # how many archives are on disk (no login needed)
```

When reporting back, paste the tail of both `.out` and `.err`. The summaries at
the end of the tile and manifest steps are the results that go into
[METHODS_RESULTS.md](METHODS_RESULTS.md).

To bring result tables back to the local copy, commit the small CSVs from the
cluster (`git add data/manifests && git commit && git push`) or copy them with
`scp`. Tiles, products, currents and embeddings are gitignored and stay on scratch.

## Lessons from this project

- A log file that is appended to across code versions must tolerate its own
  history. `data/tile_log.csv` gained columns twice; rows appended under an older
  header were misread. It is now read by field count and rewritten in the current
  layout automatically (`biogoship/tables.py`), with the original kept once as
  `tile_log.before_layout_update.csv`.
  The same bug came back in the hurdle fit (R65, job `bgs_hurdle`): rows of
  `fit_shard<i>.csv.partial` had 13 / 16 / 17 / 20 fields depending on which
  model blocks ran, so the final read-back failed after all fitting was done.
  Rule: any per-row append writes a fixed column list, every time.
- Hurdle array (`cluster/hurdle_fit.sbatch`, submitted 2026-11-24 with the old
  code): shards are expected to end FAILED with a pandas `ParserError` on the
  last line. The results are complete in the `.partial` files; copy
  `data/results/hurdle/fit_shard*.csv.partial` back and run
  `scripts/hurdle_kos.py --parts summary figure`, which reads them.
- Hurdle rerun with read-pair depth (R70/R71; `cluster/hurdle_read_pairs.sbatch`, 24 shards, both
  `hurdle_kos.py` and `hurdle_base.py` fits per shard). Inputs: `scp` `data/results/hurdle_rp_inputs.tar.gz` from
  the Mac to the repo on scratch and untar it in the repo root; delete the old `fit_shard*` / `base_shard*` files
  first (they used KO-read depth). Copy back `data/results/hurdle/fit_shard*.csv*` and `base_shard*.csv*`.
- Combination search (R73; `cluster/combo_search.sbatch`, target and shard count as arguments): `scp`
  `data/results/combo/inputs.npz` into `data/results/combo/` on scratch; C as `--array=0-63 ... C 64`, KOs as
  `--array=0-31 ... ko 32`. Copy back `data/results/combo/*_shard*.npz`.
- A job that skips work because "the file exists" must check the file is still
  what is needed. The currents files were kept from a run with a shorter time
  span; `download_currents.py` now checks coverage.

## Not yet verified on this cluster

- Authenticated Sentinel-3 download: verified (job 1 completed).
- Verified since: environment creation (venv), the Copernicus Marine download,
  OceanParcels on real currents, and reading real Sentinel-3 archives in the
  tile step.
- Still only tested offline or carried over from the Florida project: loading
  Granite through TerraTorch in this environment, and the wider scene search
  along tracks at full scale.

