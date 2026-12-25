#!/bin/bash
# Calibrate the energy weights of one gdock 3 binary. For one step only, call
# benchmark/calibrate.py <subcommand>.
#SBATCH --job-name=gdock-cal
#SBATCH --cpus-per-task=96
#SBATCH --partition=long

set -euo pipefail

ROOT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}"
BENCHMARK_DIR="${ROOT_DIR}/benchmark"

# The calibration writes one set of weights, so it runs on one binary. The
# benchmark, which compares versions, loops over all of them.
export GDOCK_VERSION="${GDOCK_VERSION:-v3.0.0-rc.2}"

cd "$BENCHMARK_DIR"

./benchmark.py build

echo "===== Calibrating gdock ${GDOCK_VERSION} ====="
./calibrate.py all
echo "===== Done: weights written to results/${GDOCK_VERSION}/optimized_weights.json ====="
