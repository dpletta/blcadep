# Running Stage B on UMich Great Lakes (`pixi` + Slurm)

This directory runs the 26-cell $\times$ 100-replicate Stage B simulation grid (`2,600` datasets $\times$ `3` methods = `7,800` model fits) as a **260-task Slurm job array** (10 replicates per 1-CPU task, `--array=1-260%100`).

## 1. Sync to Great Lakes

Clone or `rsync` the repository onto Great Lakes (e.g., `/scratch/<account>_root/<account>/$USER/blcadep` or your home/turbo directory):

```sh
git clone <YOUR_REPO_URL> blcadep
cd blcadep
```

## 2. Bootstrap the Locked `pixi` Environment (Login Node)

Install `pixi` once if not already present, then run the setup script on the login node:

```sh
curl -fsSL https://pixi.sh/install.sh | sh   # if pixi is not yet installed
bash tools/slurm/setup-greatlakes.sh
```

This runs `pixi install --locked` (using `pixi.lock` for `linux-64`), installs `blcadep` into `.pixi/`, creates `logs/`, and generates `tools/simulations/results/stage-b-grid.rds` (`260` tasks).

## 3. Submit the Slurm Job Array

Replace `<YOUR_UMICH_ACCOUNT>` with your Great Lakes Slurm account (check with `sacctmgr show assoc user=$USER format=Account%20`):

```sh
sbatch --account=<YOUR_UMICH_ACCOUNT> tools/slurm/stage-b-array.sbatch
```

Each task uses `pixi run --frozen` with 1 CPU, 2 GB RAM, a 3-hour wall time, and single-threaded BLAS (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`) so 100 concurrent tasks run cleanly without lock contention. On Great Lakes (Xeon Gold 6140) a fit runs about 2.6x slower than on an Apple Silicon laptop: in the 2026-12-04 run, 10-replicate tasks took 13-50 minutes (mean 25; about 108 core-hours for all 260) and used at most 416 MB, so the 3-hour limit leaves ample headroom. Great Lakes bills for time used, not time requested.

## 4. Monitor Progress

```sh
squeue -u $USER
ls tools/simulations/results/stage-b-array/ | wc -l   # target: 260
sacct -j <JOBID> --format=JobID,State,ExitCode,MaxRSS,Elapsed
```

## 5. Collect Results and Update the Validation Report

Once all 260 tasks finish:

```sh
pixi run --frozen collect-slurm
```

This validates all 260 task outputs (printing an exact `--array=...` resubmit command if any failed), builds `tools/simulations/results/stage-b-full-reps.csv` and `tools/simulations/results/stage-b-full-summary.csv`, records `stage-b-sessionInfo.txt`, and rebuilds `docs/validation-results.md` if Stages A, C, and D CSVs are present. Copy `stage-b-full-summary.csv` (and `stage-b-full-reps.csv` if desired) back to your local repo and run `Rscript --vanilla tools/simulations/build-report.R`.
