#!/usr/bin/env python3
"""Run gdock on every benchmark case.

A docking is two steps, so each case runs twice: "gdock run" writes the run
file, and "gdock select" writes the models from it. The metrics stay in the
files, and step 03 reads them with DuckDB.

Usage: 02_run_benchmark.py [nproc]
  nproc: number of processors for each run (default: the CPUs of the machine
         less 2). GDOCK_VERSION names the binary in binary/.

The script is safe to run again: it skips a case that is finished.
"""

import os
import subprocess
import sys
import time
from pathlib import Path

from common import (
    Case,
    all_cases,
    compress,
    find_binary,
    gdock_version,
    log,
    start_logging,
)

TIMING_HEADER = "complex\ttime_s\trec_atoms\tlig_atoms\trestraints\tnproc"


def nproc_from(argv: list[str]) -> int:
    """Read the processor count from the command line, or take all but two."""
    if argv and argv[0].strip():
        return int(argv[0])
    return max(1, (os.cpu_count() or 3) - 2)


def is_done(output_dir: Path) -> bool:
    """Say if the case ran already: the run is the long part of the work."""
    return any(output_dir.glob("gdock_run_*.cif*"))


def compress_outputs(output_dir: Path) -> None:
    """Pack the models of one case. Viewers read the .gz form."""
    for path in output_dir.glob("models.cif"):
        compress(path)


def select_models(binary: str, output_dir: Path, log_file: Path) -> bool:
    """Write the models of one case from its run file."""
    run_files = sorted(output_dir.glob("gdock_run_*.cif*"))
    if not run_files:
        return False
    argv = [
        binary,
        "select",
        str(run_files[0]),
        "--output-dir",
        str(output_dir),
    ]
    with log_file.open("a") as out:
        return subprocess.run(argv, stdout=out, stderr=out, check=False).returncode == 0


def run_case(binary: str, case: Case, output_dir: Path, nproc: int) -> tuple[bool, int]:
    """Dock one case, then select its models. Give the result and the seconds."""
    receptor, ligand = case.partners()
    argv = [
        binary,
        "run",
        "--receptor",
        receptor,
        "--ligand",
        ligand,
        "--restraints",
        str(case.restraints),
        "--reference",
        case.reference(),
        "--output-dir",
        str(output_dir),
        "--nproc",
        str(nproc),
    ]

    output_dir.mkdir(parents=True, exist_ok=True)
    log_file = output_dir / f"{case.name}.log"
    start = time.monotonic()
    with log_file.open("w") as out:
        done = subprocess.run(argv, stdout=out, stderr=out, check=False)
    elapsed = round(time.monotonic() - start)

    if done.returncode != 0:
        return False, elapsed
    if not select_models(binary, output_dir, log_file):
        log.warning("  select failed, see %s", log_file)
    compress_outputs(output_dir)
    return True, elapsed


def main() -> None:
    """Run every case of the data directory with one gdock version."""
    start_logging()

    version = gdock_version()
    binary = str(find_binary(version))
    nproc = nproc_from(sys.argv[1:])

    results_dir = Path("results") / version
    results_dir.mkdir(parents=True, exist_ok=True)
    timing = results_dir / "timing.tsv"
    if not timing.is_file():
        timing.write_text(TIMING_HEADER + "\n")

    # The big cases take the longest, so start with them.
    cases = sorted(all_cases(version), key=Case.size, reverse=True)

    log.info("Running gdock %s on %d complexes (largest first)", version, len(cases))
    log.info("Using %d processors per run\n", nproc)

    for current, case in enumerate(cases, start=1):
        output_dir = results_dir / case.name
        head = f"[{current}/{len(cases)}] {case.name}:"

        if is_done(output_dir):
            log.info("%s already done, skipping", head)
            continue
        if not case.has_partners() or not case.restraints.is_file():
            log.info("%s SKIPPED (missing input files)", head)
            continue

        ok, elapsed = run_case(binary, case, output_dir, nproc)
        if not ok:
            log.error("%s FAILED  time=%ds (see %s)", head, elapsed, output_dir)
            continue

        log.info(
            "%s OK  time=%ds  (rec=%d lig=%d res=%d)",
            head,
            elapsed,
            case.atoms("receptor"),
            case.atoms("ligand"),
            case.restraint_pairs(),
        )
        with timing.open("a") as out:
            out.write(
                f"{case.name}\t{elapsed}\t{case.atoms('receptor')}"
                f"\t{case.atoms('ligand')}\t{case.restraint_pairs()}\t{nproc}\n"
            )

    log.info("\nResults saved to %s/", results_dir)


if __name__ == "__main__":
    main()
