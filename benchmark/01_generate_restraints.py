#!/usr/bin/env python3
"""Write the interface restraints of every benchmark case.

Each gdock version takes its own input: gdock 2 reads PDB and names a residue
by its number alone (39:47), gdock 3 reads mmCIF and names it by chain and
number (A.39:B.47). The script reads what the binary accepts from its own help
text, so a new version needs no change here.

Usage: 01_generate_restraints.py [cutoff]
  cutoff: contact distance in Angstrom (default 5.0). GDOCK_VERSION names the
          binary in binary/.

The restraints go to data/<case>/<version>/restraints.txt, one version at a
time. The script is safe to run again: it skips a case that is finished.
"""

import subprocess
import sys

from common import (
    Case,
    Gdock,
    all_cases,
    find_binary,
    gdock_version,
    log,
    start_logging,
)

DEFAULT_CUTOFF = "5.0"


def cutoff_from(argv: list[str]) -> str:
    """Read the contact cutoff from the command line, or take the default."""
    if argv and argv[0].strip():
        return argv[0]
    return DEFAULT_CUTOFF


def generate(gdock: Gdock, case: Case, cutoff: str) -> tuple[bool, str]:
    """Write the restraints of one case. Give the result and the output."""
    receptor, ligand = case.partners(gdock)
    argv = [
        str(gdock.path),
        "restraints",
        "--receptor",
        receptor,
        "--ligand",
        ligand,
        "--cutoff",
        cutoff,
    ]
    if gdock.has_mode:
        argv += ["--mode", "unambig"]

    done = subprocess.run(argv, capture_output=True, text=True, check=False)
    if done.returncode != 0:
        return False, (done.stderr or done.stdout).strip()

    restraints = done.stdout.strip()
    case.restraints.parent.mkdir(parents=True, exist_ok=True)
    case.restraints.write_text(restraints + "\n")
    return True, restraints


def main() -> None:
    """Write the restraints of every case of the data directory."""
    start_logging()

    version = gdock_version()
    gdock = Gdock(find_binary(version), "restraints")
    cutoff = cutoff_from(sys.argv[1:])

    log.info("Generating restraints with gdock %s, cutoff=%sA", version, cutoff)
    log.info(
        "Input: %s, chains: %s, mode: %s\n",
        gdock.input_format,
        gdock.chain_form,
        "unambig" if gdock.has_mode else "default",
    )

    for case in all_cases(version):
        if case.restraints.is_file():
            log.info("  %s: already done, skipping", case.name)
            continue
        if not case.has_partners(gdock):
            log.info("  %s: SKIPPED (missing files)", case.name)
            continue
        if gdock.takes_one_chain_only(case.receptor_chains, case.ligand_chains):
            log.info(
                "  %s: SKIPPED (this version takes one chain for each partner)",
                case.name,
            )
            continue

        ok, output = generate(gdock, case, cutoff)
        if not ok:
            log.error("  %s: FAILED (%s)", case.name, output)
            continue
        log.info("  %s: %d pairs", case.name, output.count(":"))

    log.info("\nDone. Restraints saved to data/<case>/%s/restraints.txt", version)


if __name__ == "__main__":
    main()
