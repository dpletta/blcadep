#!/bin/bash
# Submit from the repository root with your U-M Great Lakes Slurm account. The array range
# and STAGE_E_MODE come from the command line that make-stage-e-grid.R prints, e.g.:
#   sbatch --account=<YOUR_UMICH_ACCOUNT> --array=1-21%100 \
#     --export=ALL,STAGE_E_MODE=pilot tools/slurm/stage-e-array.sbatch
# --time and --mem cover the largest cells (n = 5000; p = 40) with margin; the pilot run
# measures both before the full run (sacct --format=JobID,Elapsed,MaxRSS).
#SBATCH --job-name=blcadep-stage-e
#SBATCH --partition=standard
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%A_%a.out

set -euo pipefail

if [ -z "${STAGE_E_MODE:-}" ]; then
  echo "STAGE_E_MODE is not set; pass --export=ALL,STAGE_E_MODE=<pilot|full>." >&2
  exit 1
fi

export PATH="$HOME/.pixi/bin:$PATH"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

pixi run --frozen Rscript --vanilla tools/slurm/run-stage-e-task.R
