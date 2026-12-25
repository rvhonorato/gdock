#!/bin/bash
#SBATCH --job-name=gdock-cal
#SBATCH --cpus-per-task=96
#SBATCH --partition=long

set -euo pipefail

ROOT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}"
BINARY_DIR="${ROOT_DIR}/benchmark/binary"
CALIBRATION_DIR="${ROOT_DIR}/calibration"

# Calibration produces a single optimized weight set, so it runs against ONE
# binary (unlike the benchmark, which loops over all versions).
export GDOCK_VERSION="v2.3.0-rc.1"

if [[ ! -x "${BINARY_DIR}/gdock-${GDOCK_VERSION}" ]]; then
  echo "ERROR: binary not found or not executable: ${BINARY_DIR}/gdock-${GDOCK_VERSION}"
  exit 1
fi

cd "$CALIBRATION_DIR"

echo "===== Calibrating gdock ${GDOCK_VERSION} ====="
echo

echo "--- Step 0: Download dataset ---"
./00_download_dataset.sh
echo

echo "--- Step 1: Prepare dataset ---"
./01_prepare_dataset.sh
echo

echo "--- Step 2: Extract raw energies ---"
./02_extract_raw_energies.sh
echo

echo "--- Step 3: Grid search ---"
/programs/x86_64-linux/system/sbgrid_bin/Rscript 03_grid_search.R
echo

echo
echo "===== Done: optimized weights written to results/optimized_weights.json ====="
