#!/usr/bin/env python3
"""Run gdock on every benchmark case.

Each gdock version takes its own input, so the script reads from the help text
of the binary what it accepts, as step 01 does:

  gdock 2: PDB files, and the run writes the decoys and metrics.tsv.
  gdock 3: mmCIF files with the chains of each partner, and the run writes only
           the run file. "gdock select" then writes the models from it, and the
           metrics stay in the run file for step 03.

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
    Gdock,
    all_cases,
    compress,
    find_binary,
    gdock_version,
    log,
    start_logging,
)

TIMING_HEADER = "complex\tdockq\ttime_s\trec_atoms\tlig_atoms\trestraints\tnproc"


def nproc_from(argv: list[str]) -> int:
    """Read the processor count from the command line, or take all but two."""
    if argv and argv[0].strip():
        return int(argv[0])
    return max(1, (os.cpu_count() or 3) - 2)


def is_done(output_dir: Path, gdock: Gdock) -> bool:
    """Say if the case ran already: gdock 2 writes metrics.tsv, gdock 3 a run file."""
    if gdock.has_select:
        return any(output_dir.glob("gdock_run_*.cif*"))
    return (output_dir / "metrics.tsv").is_file()


def compress_outputs(output_dir: Path) -> None:
    """Pack the structure files of one case. Viewers read the .gz form."""
    for path in list(output_dir.glob("*.pdb")) + list(output_dir.glob("models.cif")):
        compress(path)


def select_models(gdock: Gdock, output_dir: Path, log_file: Path) -> bool:
    """Write the models of a gdock 3 run from its run file."""
    run_files = sorted(output_dir.glob("gdock_run_*.cif*"))
    if not run_files:
        return False
    argv = [
        str(gdock.path),
        "select",
        str(run_files[0]),
        "--output-dir",
        str(output_dir),
    ]
    with log_file.open("a") as out:
        return subprocess.run(argv, stdout=out, stderr=out, check=False).returncode == 0


def dockq_of(output_dir: Path) -> str:
    """Read the DockQ of a gdock 2 run. gdock 3 keeps it in the run file."""
    metrics = output_dir / "metrics.tsv"
    if not metrics.is_file():
        return "NA"
    rows = metrics.read_text().splitlines()
    return rows[1].split("\t")[3] if len(rows) > 1 else "NA"


def run_case(
    gdock: Gdock, case: Case, output_dir: Path, nproc: int
) -> tuple[bool, int]:
    """Dock one case, then select its models. Give the result and the seconds."""
    receptor, ligand = case.partners(gdock)
    argv = [
        str(gdock.path),
        "run",
        "--receptor",
        receptor,
        "--ligand",
        ligand,
        "--restraints",
        str(case.restraints),
        "--reference",
        case.reference(gdock),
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
    if gdock.has_select and not select_models(gdock, output_dir, log_file):
        log.warning("  select failed, see %s", log_file)
    compress_outputs(output_dir)
    return True, elapsed


def main() -> None:
    """Run every case of the data directory with one gdock version."""
    start_logging()

    version = gdock_version()
    gdock = Gdock(find_binary(version), "run")
    nproc = nproc_from(sys.argv[1:])

    results_dir = Path("results") / version
    results_dir.mkdir(parents=True, exist_ok=True)
    timing = results_dir / "timing.tsv"
    if not timing.is_file():
        timing.write_text(TIMING_HEADER + "\n")

    # The big cases take the longest, so start with them.
    cases = sorted(all_cases(version), key=Case.size, reverse=True)

    log.info("Running gdock %s on %d complexes (largest first)", version, len(cases))
    log.info(
        "Input: %s, chains: %s, select step: %s",
        gdock.input_format,
        gdock.chain_form,
        "yes" if gdock.has_select else "no",
    )
    log.info("Using %d processors per run\n", nproc)

    for current, case in enumerate(cases, start=1):
        output_dir = results_dir / case.name
        head = f"[{current}/{len(cases)}] {case.name}:"

        if is_done(output_dir, gdock):
            log.info("%s already done, skipping", head)
            continue
        if not case.has_partners(gdock) or not case.restraints.is_file():
            log.info("%s SKIPPED (missing input files)", head)
            continue
        if gdock.takes_one_chain_only(case.receptor_chains, case.ligand_chains):
            log.info("%s SKIPPED (this version takes one chain for each partner)", head)
            continue

        ok, elapsed = run_case(gdock, case, output_dir, nproc)
        if not ok:
            log.error("%s FAILED  time=%ds (see %s)", head, elapsed, output_dir)
            continue

        dockq = dockq_of(output_dir)
        log.info(
            "%s %s  time=%ds  (rec=%d lig=%d res=%d)",
            head,
            "OK" if dockq == "NA" else f"DockQ={dockq}",
            elapsed,
            case.atoms("receptor"),
            case.atoms("ligand"),
            case.restraint_pairs(),
        )
        with timing.open("a") as out:
            out.write(
                f"{case.name}\t{dockq}\t{elapsed}\t{case.atoms('receptor')}"
                f"\t{case.atoms('ligand')}\t{case.restraint_pairs()}\t{nproc}\n"
            )

    log.info("\nResults saved to %s/", results_dir)


if __name__ == "__main__":
    main()
