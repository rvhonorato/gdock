#!/bin/bash
# Generate interface restraints for all complexes
#
# Each gdock version takes its own input: gdock 2 reads PDB and names a residue
# by its number alone (39:47), gdock 3 reads mmCIF and names it by chain and
# number (A.39:B.47). The script reads what the binary accepts from its own
# help text, so a new version needs no change here.
#
# Usage: ./01_generate_restraints.sh [cutoff]

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
DATA_DIR="data"
CUTOFF="${1:-5.0}" # Default 5.0A, can be overridden via argument

if [[ -z "${GDOCK_VERSION:-}" ]]; then
  echo "ERROR: GDOCK_VERSION is not set. Run: export GDOCK_VERSION=v3.0.0-rc.2"
  exit 1
fi
GDOCK="${SCRIPT_DIR}/binary/gdock-${GDOCK_VERSION}"
if [[ ! -x "$GDOCK" ]]; then
  echo "ERROR: Binary not found or not executable: $GDOCK"
  exit 1
fi

# What this binary accepts
help_text="$("$GDOCK" restraints --help 2>&1)"

if grep -q "mmCIF" <<<"$help_text"; then
  input_format="cif"
else
  input_format="pdb"
fi

# 'many': FILE:A,B  'one': FILE:A, so a multi-chain partner has no input form
# and the case is skipped.  'none': gdock 2, which reads the whole file.
if grep -q "FILE\[:CHAINS\]" <<<"$help_text"; then
  chain_form="many"
elif grep -q "FILE\[:CHAIN\]" <<<"$help_text"; then
  chain_form="one"
else
  chain_form="none"
fi

# 'unambig' keeps one partner for each anchor residue, which is the calibrated
# setting of the benchmark. Older versions have the cross-product only.
mode_args=()
if grep -q -- "--mode" <<<"$help_text"; then
  mode_args=(--mode unambig)
fi

echo "Generating restraints with gdock ${GDOCK_VERSION}, cutoff=${CUTOFF}A"
echo "Input: ${input_format}, chains: ${chain_form}, mode: ${mode_args[*]:-default}"
echo ""

for complex_dir in "$DATA_DIR"/*/; do
  pdb_id=$(basename "$complex_dir")
  output_dir="$complex_dir/$GDOCK_VERSION"
  output="$output_dir/restraints.txt"

  if [[ -f "$output" ]]; then
    echo "  $pdb_id: already done, skipping"
    continue
  fi

  receptor="$complex_dir/receptor.$input_format"
  ligand="$complex_dir/ligand.$input_format"
  if [[ ! -f "$receptor" || ! -f "$ligand" ]]; then
    echo "  $pdb_id: SKIPPED (missing files)"
    continue
  fi

  # The chains of the case, as step 00 wrote them
  receptor_chains=""
  ligand_chains=""
  if [[ "$chain_form" != "none" && -f "$complex_dir/chains.txt" ]]; then
    { read -r receptor_chains; read -r ligand_chains; } <"$complex_dir/chains.txt"
  fi

  case "$chain_form" in
  many)
    receptor="$receptor:$receptor_chains"
    ligand="$ligand:$ligand_chains"
    ;;
  one)
    if [[ "$receptor_chains" == *,* || "$ligand_chains" == *,* ]]; then
      echo "  $pdb_id: SKIPPED (this version takes one chain for each partner)"
      continue
    fi
    receptor="$receptor:$receptor_chains"
    ligand="$ligand:$ligand_chains"
    ;;
  esac

  mkdir -p "$output_dir"
  if ! restraints=$("$GDOCK" restraints \
    --receptor "$receptor" \
    --ligand "$ligand" \
    --cutoff "$CUTOFF" \
    "${mode_args[@]}" 2>&1); then
    echo "  $pdb_id: FAILED ($restraints)"
    continue
  fi
  echo "$restraints" >"$output"
  n_pairs=$(echo "$restraints" | tr ',' '\n' | wc -l)
  echo "  $pdb_id: $n_pairs pairs"
done

echo ""
echo "Done! Restraints saved to {complex}/$GDOCK_VERSION/restraints.txt"
