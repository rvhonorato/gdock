#!/bin/bash
#SBATCH --job-name=gdock-bm
#SBATCH --cpus-per-task=96
#SBATCH --partition=long

set -euo pipefail

ROOT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}"
BINARY_DIR="${BENCHMARK_DIR}/binary"
BENCHMARK_DIR="${ROOT_DIR}/benchmark"

echo "===== Step 0: Build one binary for each tag ====="
"${BENCHMARK_DIR}/build_binaries.sh"
echo

cd "$BENCHMARK_DIR"

echo "===== Step 1: Download and prepare BM5.5 ====="
python3 00_download_bm5.py
echo

for binary in "${BINARY_DIR}"/gdock-*; do
  [[ -x "$binary" ]] || continue
  export GDOCK_VERSION
  GDOCK_VERSION="$(basename "$binary" | sed 's/^gdock-//')"

  echo "===== Running benchmark for gdock ${GDOCK_VERSION} ====="

  echo "--- Step 2: Generate restraints ---"
  python3 01_generate_restraints.py
  echo

  echo "--- Step 3: Run the docking ---"
  python3 02_run_benchmark.py "${SLURM_CPUS_PER_TASK:-}"
  echo
  if command -v Rscript &>/dev/null; then
    Rscript 03_extract_results.R
    Rscript 04_plot_results.R
  else
    echo "WARNING: Rscript not found on PATH, skipping result extraction and plotting"
  fi

  echo "===== Done: results written to results/${GDOCK_VERSION}/ ====="
  echo
done
