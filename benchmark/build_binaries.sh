#!/bin/bash
# Build one gdock binary for each version tag, for the benchmark and the
# calibration. The binaries go to benchmark/binary/gdock-<tag>, where the
# scripts of benchmark/ and calibration/ look for them.
#
# Each tag is built from a copy of its tree in a temporary directory, so the
# working tree and the index of the repository are never touched. The copy must
# lie outside the repository, because the workspace of the root Cargo.toml would
# otherwise capture the older single-crate tags. The copies share one build
# directory, so the dependencies are compiled once.
#
# The benchmark runs gdock 3 only, so the default list holds the v3 tags. Name
# other tags on the command line if you need them.
#
# Usage:
#   ./build_binaries.sh                 # every v3* tag
#   ./build_binaries.sh v3.0.0-rc.1     # only these tags

set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
OUT="$ROOT/binary"
LOG_DIR="$OUT/.logs"
TARGET_DIR="$OUT/.target"
SRC_DIR="$(mktemp -d)"
trap 'rm -rf "$SRC_DIR"' EXIT

tags=("$@")
if [[ ${#tags[@]} -eq 0 ]]; then
  mapfile -t tags < <(git -C "$ROOT" tag --list 'v3*' --sort=v:refname)
fi

if [[ ${#tags[@]} -eq 0 ]]; then
  echo "ERROR: no v3* tag found"
  exit 1
fi

mkdir -p "$OUT" "$LOG_DIR"

built=0
skipped=0
failed=()

for tag in "${tags[@]}"; do
  binary="$OUT/gdock-$tag"

  if [[ -x "$binary" ]]; then
    echo "  $tag: already built, skipping"
    ((++skipped))
    continue
  fi

  if ! git -C "$ROOT" rev-parse -q --verify "refs/tags/$tag^{commit}" >/dev/null; then
    echo "  $tag: ERROR, no such tag"
    failed+=("$tag")
    continue
  fi

  # A tag of gdock 1 has no Cargo.toml: it was a Python program.
  if ! git -C "$ROOT" cat-file -e "$tag:Cargo.toml" 2>/dev/null; then
    echo "  $tag: no Cargo.toml, skipping"
    ((++skipped))
    continue
  fi

  echo -n "  $tag: building ... "
  tree="$SRC_DIR/$tag"
  rm -rf "$tree"
  mkdir -p "$tree"
  git -C "$ROOT" archive --format=tar "$tag" | tar -x -C "$tree"

  if CARGO_TARGET_DIR="$TARGET_DIR" cargo build --release --quiet \
    --manifest-path "$tree/Cargo.toml" 2>"$LOG_DIR/$tag.log"; then
    cp "$TARGET_DIR/release/gdock" "$binary"
    echo "$("$binary" --version)"
    ((++built))
    rm -rf "$tree" "$LOG_DIR/$tag.log"
  else
    echo "FAILED (see $LOG_DIR/$tag.log)"
    failed+=("$tag")
  fi
done

echo ""
echo "Done! built $built, skipped $skipped, in $OUT/"
if [[ ${#failed[@]} -gt 0 ]]; then
  echo "FAILED: ${#failed[@]} tags: ${failed[*]}"
  exit 1
fi
