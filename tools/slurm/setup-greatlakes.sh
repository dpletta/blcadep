#!/bin/bash
set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"

CLEAN=0
for arg in "$@"; do
  case "$arg" in
    --clean)
      CLEAN=1
      ;;
    *)
      echo "Unknown argument: $arg" >&2
      echo "Usage: bash tools/slurm/setup-greatlakes.sh [--clean]" >&2
      exit 1
      ;;
  esac
done

if ! command -v pixi >/dev/null 2>&1; then
  echo "pixi not found on PATH. Install it on Great Lakes login node with:"
  echo "  curl -fsSL https://pixi.sh/install.sh | sh"
  exit 1
fi

mkdir -p logs tools/simulations/results/stage-b-array tools/simulations/results/stage-c-array

if [ "$CLEAN" -eq 1 ]; then
  echo "Cleaning existing Stage B and Stage C array checkpoints and CSVs..."
  rm -f tools/simulations/results/stage-b-array/*.rds \
        tools/simulations/results/stage-c-array/*.rds \
        tools/simulations/results/stage-b-full-*.csv \
        tools/simulations/results/stage-c-reps.csv \
        tools/simulations/results/stage-c-summary.csv
fi

echo "Installing locked pixi environment (linux-64)..."
pixi install --locked

echo "Installing blcadep into pixi environment..."
pixi run --frozen R CMD INSTALL .

echo "Generating 260-task Stage B grid..."
pixi run --frozen Rscript --vanilla tools/slurm/make-stage-b-grid.R

echo "Generating 100-task Stage C grid..."
pixi run --frozen Rscript --vanilla tools/slurm/make-stage-c-grid.R

echo "Smoke-testing package load and collapsed cutpoint sampler..."
pixi run --frozen Rscript -e "library(blcadep); stopifnot(exists('draw_threshold', envir = asNamespace('blcadep'))); cat('blcadep ready on', R.version.string, '\n')"

echo ""
echo "Setup complete. Submit the Slurm job arrays from the repository root with:"
echo "  sbatch --account=<YOUR_UMICH_ACCOUNT> tools/slurm/stage-b-array.sbatch"
echo "  sbatch --account=<YOUR_UMICH_ACCOUNT> tools/slurm/stage-c-array.sbatch"
