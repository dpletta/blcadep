#!/bin/bash
set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"

if ! command -v pixi >/dev/null 2>&1; then
  echo "pixi not found on PATH. Install it on Great Lakes login node with:"
  echo "  curl -fsSL https://pixi.sh/install.sh | sh"
  exit 1
fi

mkdir -p logs tools/simulations/results/stage-b-array

echo "Installing locked pixi environment (linux-64)..."
pixi install --locked

echo "Installing blcadep into pixi environment..."
pixi run --frozen R CMD INSTALL .

echo "Generating 260-task Stage B grid..."
pixi run --frozen Rscript --vanilla tools/slurm/make-stage-b-grid.R

echo "Smoke-testing package load..."
pixi run --frozen Rscript -e "library(blcadep); cat('blcadep ready on', R.version.string, '\n')"

echo ""
echo "Setup complete. Submit the Slurm job array from the repository root with:"
echo "  sbatch --account=<YOUR_UMICH_ACCOUNT> tools/slurm/stage-b-array.sbatch"
