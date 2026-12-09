# Running Stage B & Stage C on UMich Great Lakes (`pixi` + Slurm)

This directory runs:

- **Stage B** (`26` cells $\times$ `100` replicates $\times$ `3` methods = `7,800` fits) as a **260-task Slurm job array** (10 replicates per 1-CPU task, `--array=1-260%100`).
- **Stage C** (`20` cells $\times$ `50` replicates = `1,000` fits) as a **100-task Slurm job array** (10 replicates per 1-CPU task, `--array=1-100%100`).

## 1. Sync to Great Lakes

Clone or `rsync` the repository onto Great Lakes (e.g., `/scratch/<account>_root/<account>/$USER/blcadep` or your home/turbo directory):

```sh
git clone <YOUR_REPO_URL> blcadep
cd blcadep
```

## 2. Bootstrap the Locked `pixi` Environment (Login Node)

Install `pixi` once if not already present, then run the setup script on the login node (pass `--clean` when rerunning after a sampler change so prior `.rds` task checkpoints are removed):

```sh
curl -fsSL https://pixi.sh/install.sh | sh   # if pixi is not yet installed
bash tools/slurm/setup-greatlakes.sh --clean
```

This runs `pixi install --locked` (using `pixi.lock` for `linux-64`), installs `blcadep` into `.pixi/`, verifies `draw_threshold()`, creates `logs/`, and generates `tools/simulations/results/stage-b-grid.rds` (`260` tasks) and `tools/simulations/results/stage-c-grid.rds` (`100` tasks).

## 3. Submit the Slurm Job Arrays

Replace `<YOUR_UMICH_ACCOUNT>` with your Great Lakes Slurm account (check with `sacctmgr show assoc user=$USER format=Account%20`):

```sh
sbatch --account=<YOUR_UMICH_ACCOUNT> tools/slurm/stage-b-array.sbatch
sbatch --account=<YOUR_UMICH_ACCOUNT> tools/slurm/stage-c-array.sbatch
```

Each task uses `pixi run --frozen` with 1 CPU, 2 GB RAM, and single-threaded BLAS (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`) so 100 concurrent tasks run cleanly without lock contention. Stage B requests 3 hours per task (in the 2026-12-04 run, 10-replicate tasks took 13-50 minutes, mean 25, max 416 MB RSS); Stage C requests 2 hours per task. Great Lakes bills for time used, not time requested.

## 4. Monitor Progress

```sh
squeue -u $USER
ls tools/simulations/results/stage-b-array/ | wc -l   # target: 260
ls tools/simulations/results/stage-c-array/ | wc -l   # target: 100
sacct -j <JOBID> --format=JobID,State,ExitCode,MaxRSS,Elapsed
```

## 5. Collect Results and Update the Validation Report

Once all tasks finish:

```sh
pixi run --frozen collect-slurm-c
pixi run --frozen collect-slurm
```

These validate all 100 Stage C and 260 Stage B task outputs (printing an exact `--array=...` resubmit command if any failed), build `stage-c-{reps,summary}.csv` and `stage-b-full-{reps,summary}.csv`, record `stage-{b,c}-sessionInfo.txt`, and rebuild `docs/validation-results.md` if Stages A and D CSVs are present. Copy the CSVs back to your local repo and run `Rscript --vanilla tools/simulations/build-report.R`.
