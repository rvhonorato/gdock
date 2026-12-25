#!/bin/bash
# Run the whole benchmark on every gdock 3 binary. For one step only, call
# benchmark/benchmark.py <subcommand>.
#SBATCH --job-name=gdock-bm
#SBATCH --cpus-per-task=96
#SBATCH --partition=long

set -euo pipefail

ROOT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}"
BENCHMARK_DIR="${ROOT_DIR}/benchmark"
BINARY_DIR="${BENCHMARK_DIR}/binary"

cd "$BENCHMARK_DIR"

./benchmark.py build

# gdock 3 only: the input is mmCIF, which gdock 2 cannot read.
for binary in "${BINARY_DIR}"/gdock-v3*; do
  [[ -x "$binary" ]] || continue
  export GDOCK_VERSION="${binary##*/gdock-}"

  echo "===== Running the benchmark of gdock ${GDOCK_VERSION} ====="
  # The prepare and restraints steps do the work for the first binary only:
  # every gdock 3 binary reads the same input and writes the same restraints.
  ./benchmark.py all
  echo "===== Done: results written to results/${GDOCK_VERSION}/ ====="
  echo
done

./benchmark.py compare
