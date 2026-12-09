#!/bin/bash
# Submit from the repository root with your U-M Great Lakes Slurm account:
#   sbatch --account=<YOUR_UMICH_ACCOUNT> tools/slurm/stage-c-array.sbatch
#SBATCH --job-name=blcadep-stage-c
#SBATCH --partition=standard
#SBATCH --array=1-100%100
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%A_%a.out

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

pixi run --frozen Rscript --vanilla tools/slurm/run-stage-c-task.R
