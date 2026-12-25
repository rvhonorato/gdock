#!/usr/bin/env python3
"""Write the interface restraints of every benchmark case.

gdock 3 names a residue by chain and number (A.39:B.47). The mode is "unambig",
which keeps one partner for each anchor residue: the calibrated setting of the
benchmark. Every gdock 3 binary writes the same restraints, so the file holds
for all of them.

Usage: 01_generate_restraints.py
  GDOCK_VERSION names the binary in binary/.

The restraints go to data/<case>/restraints.txt. The script is safe to run
again: it skips a case that is finished.
"""

import subprocess

from common import Case, all_cases, find_binary, gdock_version, log, start_logging

# The contact distance of a restraint, in Angstrom
CUTOFF = "5.0"


def generate(binary: str, case: Case) -> str | None:
    """Write the restraints of one case. Give the error, or None if it worked."""
    receptor, ligand = case.partners()
    argv = [
        binary,
        "restraints",
        "--receptor",
        receptor,
        "--ligand",
        ligand,
        "--cutoff",
        CUTOFF,
        "--mode",
        "unambig",
    ]

    done = subprocess.run(argv, capture_output=True, text=True, check=False)
    if done.returncode != 0:
        return (done.stderr or done.stdout).strip()

    case.restraints.write_text(done.stdout.strip() + "\n")
    return None


def main() -> None:
    """Write the restraints of every case of the data directory."""
    start_logging()

    version = gdock_version()
    binary = str(find_binary(version))

    log.info("Generating restraints with gdock %s, cutoff=%sA\n", version, CUTOFF)

    for case in all_cases():
        if case.restraints.is_file():
            log.info("  %s: already done, skipping", case.name)
            continue
        if not case.is_ready():
            log.info("  %s: SKIPPED (missing files)", case.name)
            continue

        error = generate(binary, case)
        if error:
            log.error("  %s: FAILED (%s)", case.name, error)
            continue
        log.info("  %s: %d pairs", case.name, case.restraint_pairs)

    log.info("\nDone. Restraints saved to data/<case>/restraints.txt")


if __name__ == "__main__":
    main()
