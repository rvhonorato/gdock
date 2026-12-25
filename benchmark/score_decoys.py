#!/usr/bin/env python3
"""Score every decoy of every complex, with all the weights at 1.

The weights at 1 give the raw energy terms, which the grid step weighs again on its
own grid. The calibration passes no restraints, so the AIR term stays out of
the table.

Usage: GDOCK_VERSION=v3.0.0-rc.2 calibrate.py score

Writes results/<version>/raw_energies.tsv, one row per decoy. The script is
safe to run again: it keeps the rows of the complexes that are scored, and it
scores the rest.
"""

import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from common import (
    Complex,
    all_complexes,
    find_binary,
    gdock_version,
    log,
    nproc_of,
    read_csv,
    results_dir,
    start_logging,
)

COLUMNS = ("complex", "model", "score", "vdw", "elec", "desolv", "clash")

# All the weights at 1, so the printed terms are the raw energies.
WEIGHTS = (
    "--w_vdw", "1",
    "--w_elec", "1",
    "--w_desolv", "1",
    "--w_air", "1",
    "--w_clash", "1",
)  # fmt: skip


def score(binary: Path, complex_: Complex, decoy: Path) -> dict[str, str] | None:
    """Score one decoy. Give its row, or None if gdock failed."""
    receptor, ligand = complex_.partners(decoy)
    done = subprocess.run(
        [str(binary), "score", "--receptor", receptor, "--ligand", ligand, *WEIGHTS],
        capture_output=True,
        text=True,
        check=False,
    )
    if done.returncode != 0:
        log.error("  %s decoy %s: %s", complex_.name, decoy.stem, done.stderr.strip())
        return None

    # gdock score prints the header and then one row of values.
    lines = done.stdout.splitlines()
    terms = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
    row = {"complex": complex_.name, "model": decoy.stem.lstrip("0")}
    row.update({name: terms[name] for name in COLUMNS[2:]})
    return row


def score_complex(
    binary: Path, complex_: Complex, workers: int
) -> list[dict[str, str]]:
    """Score the whole ensemble of one complex, several decoys at a time."""
    with ThreadPoolExecutor(max_workers=workers) as pool:
        rows = pool.map(lambda decoy: score(binary, complex_, decoy), complex_.decoys())
    return [row for row in rows if row is not None]


def already_scored(table: Path) -> set[str]:
    """Give the complexes that the table holds already."""
    if not table.is_file():
        return set()
    return {row["complex"] for row in read_csv(table)}


def main() -> None:
    """Score every decoy of every complex into one table."""
    start_logging()
    version = gdock_version()
    binary = find_binary(version)
    workers = nproc_of()
    directory = results_dir(version)
    directory.mkdir(parents=True, exist_ok=True)
    table = directory / "raw_energies.tsv"

    done = already_scored(table)
    if not table.is_file():
        table.write_text("\t".join(COLUMNS) + "\n")
    complexes = all_complexes()
    log.info(
        "Scoring %d complexes with %s, %d decoys at a time",
        len(complexes),
        binary,
        workers,
    )

    failed = []
    for position, complex_ in enumerate(complexes, 1):
        head = f"[{position}/{len(complexes)}] {complex_.name}"
        if complex_.name in done:
            log.info("%s already scored, skipping", head)
            continue
        if not complex_.is_ready():
            log.info("%s SKIPPED (missing input files)", head)
            continue

        rows = score_complex(binary, complex_, workers)
        if len(rows) != len(complex_.decoys()):
            log.error(
                "%s FAILED (%d decoys of %d)", head, len(rows), len(complex_.decoys())
            )
            failed.append(complex_.name)
            continue
        with table.open("a") as out:
            for row in rows:
                out.write("\t".join(row[name] for name in COLUMNS) + "\n")
        log.info("%s OK (%d decoys)", head, len(rows))

    log.info("Done! Results: %s", table)
    if failed:
        log.error("FAILED: %d complexes: %s", len(failed), " ".join(failed))


if __name__ == "__main__":
    main()
