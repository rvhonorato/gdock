#!/bin/bash
#SBATCH --job-name=gdock-bm
#SBATCH --cpus-per-task=96
#SBATCH --partition=long

set -euo pipefail

ROOT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}"
BENCHMARK_DIR="${ROOT_DIR}/benchmark"
BINARY_DIR="${BENCHMARK_DIR}/binary"

echo "===== Step 0: Build one binary for each tag ====="
"${BENCHMARK_DIR}/build_binaries.sh"
echo

cd "$BENCHMARK_DIR"

echo "===== Step 00: Download and prepare BM5.5 ====="
python3 00_download_bm5.py
echo

# gdock 3 only: the input is mmCIF, which gdock 2 cannot read.
for binary in "${BINARY_DIR}"/gdock-v3*; do
  [[ -x "$binary" ]] || continue
  export GDOCK_VERSION="${binary##*/gdock-}"

  echo "===== Running benchmark for gdock ${GDOCK_VERSION} ====="

  # Every gdock 3 binary writes the same restraints, so this step does work
  # for the first binary only.
  echo "--- Step 01: Generate the restraints ---"
  python3 01_generate_restraints.py
  echo

  echo "--- Step 02: Run the docking ---"
  python3 02_run_benchmark.py
  echo

  echo "--- Step 03: Collect the metrics ---"
  python3 03_extract_results.py
  echo

  echo "--- Step 04: Write the report ---"
  python3 04_report_results.py
  echo

  echo "===== Done: results written to results/${GDOCK_VERSION}/ ====="
  echo
done

echo "===== Step 05: Compare the versions ====="
python3 05_compare_versions.py
