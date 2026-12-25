#!/usr/bin/env python3
"""Run gdock on every benchmark case.

A docking is two steps, so each case runs twice: "gdock run" writes the run
file, and "gdock select" writes the models from it. The metrics stay in the
files, and step 03 reads them with DuckDB.

Usage: 02_run_benchmark.py
  GDOCK_VERSION names the binary in binary/. SLURM_CPUS_PER_TASK gives the
  processors of each run; without it, the CPUs of the machine less 2.

The script is safe to run again: it skips a case that is finished. If the run
file is there but the models are not, it only runs the select step again.
"""

import os
import subprocess
import time
from pathlib import Path

from common import (
    Case,
    all_cases,
    compress,
    find_binary,
    gdock_version,
    log,
    results_dir,
    start_logging,
)

TIMING_COLUMNS = ("complex", "time_s", "rec_atoms", "lig_atoms", "restraints", "nproc")


def nproc_of() -> int:
    """Give the processors of one run: the Slurm share, or all but two."""
    slurm = os.environ.get("SLURM_CPUS_PER_TASK", "").strip()
    if slurm:
        return int(slurm)
    return max(1, (os.cpu_count() or 3) - 2)


def run_file(output_dir: Path) -> Path | None:
    """Give the run file of one case, as the run step named it."""
    # gdock names the file by UTC time, so the last one is the newest attempt.
    run_files = sorted(output_dir.glob("gdock_run_*.cif*"))
    return run_files[-1] if run_files else None


def select(binary: str, output_dir: Path, log_file: Path) -> bool:
    """Write the models of one case from its run file, and pack them.

    Viewers read the .gz form, and step 03 reads models.cif.gz.
    """
    source = run_file(output_dir)
    if source is None:
        return False
    argv = [binary, "select", str(source), "--output-dir", str(output_dir)]
    with log_file.open("a") as out:
        done = subprocess.run(argv, stdout=out, stderr=out, check=False)
    if done.returncode != 0:
        return False

    models = output_dir / "models.cif"
    if not models.is_file():
        return False
    compress(models)
    return True


def log_file_of(output_dir: Path) -> Path:
    """Give the log file of one case: the run and the select both write it."""
    return output_dir / "gdock.log"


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
    log_file = log_file_of(output_dir)
    start = time.monotonic()
    with log_file.open("w") as out:
        done = subprocess.run(argv, stdout=out, stderr=out, check=False)
    elapsed = round(time.monotonic() - start)

    if done.returncode != 0:
        return False, elapsed
    if not select(binary, output_dir, log_file):
        log.warning("  select failed, see %s", log_file)
    return True, elapsed


def main() -> None:
    """Run every case of the data directory with one gdock version."""
    start_logging()

    version = gdock_version()
    binary = str(find_binary(version))
    nproc = nproc_of()

    directory = results_dir(version)
    directory.mkdir(parents=True, exist_ok=True)
    timing = directory / "timing.tsv"
    if not timing.is_file():
        timing.write_text("\t".join(TIMING_COLUMNS) + "\n")

    # The big cases take the longest, so start with them.
    cases = sorted(all_cases(), key=Case.size, reverse=True)

    log.info("Running gdock %s on %d complexes (largest first)", version, len(cases))
    log.info("Using %d processors per run\n", nproc)

    for current, case in enumerate(cases, start=1):
        output_dir = directory / case.name
        head = f"[{current}/{len(cases)}] {case.name}:"

        if (output_dir / "models.cif.gz").is_file():
            log.info("%s already done, skipping", head)
            continue
        if run_file(output_dir) is not None:
            # The run is the long part, so take the models from the run file
            # of the earlier attempt instead of docking again.
            log.info("%s run file found, selecting the models", head)
            if not select(binary, output_dir, log_file_of(output_dir)):
                log.error("%s select FAILED (see %s)", head, output_dir)
            continue
        if not case.is_ready() or not case.restraints.is_file():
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
            case.receptor_atoms,
            case.ligand_atoms,
            case.restraint_pairs,
        )
        row = {
            "complex": case.name,
            "time_s": elapsed,
            "rec_atoms": case.receptor_atoms,
            "lig_atoms": case.ligand_atoms,
            "restraints": case.restraint_pairs,
            "nproc": nproc,
        }
        with timing.open("a") as out:
            out.write("\t".join(str(row[name]) for name in TIMING_COLUMNS) + "\n")

    log.info("\nResults saved to %s/", directory)


if __name__ == "__main__":
    main()
