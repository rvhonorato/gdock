"""Parts that the benchmark steps share.

The benchmark runs gdock 3 only: mmCIF input, the chains of each partner in the
argument (receptor.cif:A,B), and restraints that name a residue by chain and
number (A.39:B.47).
"""

import csv
import gzip
import logging
import os
import shutil
import sys
from functools import cached_property
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
BINARY_DIR = SCRIPT_DIR / "binary"
DATA_DIR = Path("data")
RESULTS_DIR = Path("results")

# The CAPRI classes, with the lowest DockQ of each one. Every step takes the
# limits from here, so one edit changes the tables and the plots together.
CLASSES = (("acceptable", 0.23), ("medium", 0.49), ("high", 0.80))
LOWEST_CLASS = "incorrect"

log = logging.getLogger("benchmark")


def start_logging() -> None:
    """Write the messages of a step to the terminal, without decoration."""
    logging.basicConfig(level=logging.INFO, format="%(message)s")


def gdock_version() -> str:
    """Give the version that the environment names, or stop."""
    version = os.environ.get("GDOCK_VERSION", "")
    if not version:
        sys.exit(
            "ERROR: GDOCK_VERSION is not set. Run: export GDOCK_VERSION=v3.0.0-rc.2"
        )
    return version


def results_dir(version: str) -> Path:
    """Give the results directory of one version."""
    return RESULTS_DIR / version


def find_binary(version: str) -> Path:
    """Give the binary of one version, as build_binaries.sh wrote it."""
    binary = BINARY_DIR / f"gdock-{version}"
    if not os.access(binary, os.X_OK):
        sys.exit(f"ERROR: binary not found or not executable: {binary}")
    return binary


def count_atoms(path: Path) -> int:
    """Count the atom rows of one mmCIF file."""
    if not path.is_file():
        return 0
    return sum(1 for line in path.open() if line.startswith("ATOM"))


class Case:
    """One benchmark case: its input files, its chains and its restraints."""

    def __init__(self, directory: Path) -> None:
        """Read the chains that step 00 wrote for the case."""
        self.directory = directory
        self.name = directory.name
        self.receptor = directory / "receptor.cif"
        self.ligand = directory / "ligand.cif"
        self.restraints = directory / "restraints.txt"
        self.reference_file = directory / "reference.cif"
        self.chains_file = directory / "chains.txt"
        lines = (
            self.chains_file.read_text().splitlines()
            if self.chains_file.is_file()
            else []
        )
        self.receptor_chains = lines[0] if lines else ""
        self.ligand_chains = lines[1] if len(lines) > 1 else ""

    def write_chains(self, receptor_chains: str, ligand_chains: str) -> None:
        """Write chains.txt: the receptor on line 1, the ligand on line 2."""
        self.chains_file.write_text(f"{receptor_chains}\n{ligand_chains}\n")
        self.receptor_chains = receptor_chains
        self.ligand_chains = ligand_chains

    @cached_property
    def receptor_atoms(self) -> int:
        """Count the atoms of the receptor."""
        return count_atoms(self.receptor)

    @cached_property
    def ligand_atoms(self) -> int:
        """Count the atoms of the ligand."""
        return count_atoms(self.ligand)

    @cached_property
    def restraint_pairs(self) -> int:
        """Count the restraint pairs of the case."""
        if not self.restraints.is_file():
            return 0
        # gdock takes the pairs separated by a comma or by a new line.
        text = self.restraints.read_text().replace(",", " ")
        return len(text.split())

    def size(self) -> int:
        """Give a measure of the work of the case, to run the big ones first."""
        return self.receptor_atoms + self.ligand_atoms + self.restraint_pairs

    def partners(self) -> tuple[str, str]:
        """Give the receptor and ligand arguments, with the chains of each."""
        return (
            f"{self.receptor}:{self.receptor_chains}",
            f"{self.ligand}:{self.ligand_chains}",
        )

    def reference(self) -> str:
        """Give the reference argument: the file, then the chains of each partner."""
        return (
            f"{self.reference_file}"
            f":{self.receptor_chains}:{self.ligand_chains}"
        )

    def is_ready(self) -> bool:
        """Say if the input of the case is complete: every file and the chains.

        Step 00 writes all of it, and steps 01 and 02 read all of it. One
        answer here keeps the three steps of one mind about a bad case.
        """
        return (
            self.receptor.is_file()
            and self.ligand.is_file()
            and self.reference_file.is_file()
            and bool(self.receptor_chains)
            and bool(self.ligand_chains)
        )


def all_cases() -> list[Case]:
    """Give every case of the data directory, in the order of its name."""
    if not DATA_DIR.is_dir():
        sys.exit(f"ERROR: no {DATA_DIR}/ directory. Run 00_download_bm5.py first.")
    return [Case(d) for d in sorted(DATA_DIR.iterdir()) if d.is_dir()]


def read_csv(path: Path) -> list[dict[str, str]]:
    """Read one CSV or TSV file into a list of rows."""
    delimiter = "\t" if path.suffix == ".tsv" else ","
    with path.open() as rows:
        return list(csv.DictReader(rows, delimiter=delimiter))


def compress(path: Path) -> None:
    """Replace one file with its gzip copy, to keep the results small."""
    # Level 6 packs a models file in less than half the time of level 9, and
    # the file is under 2% bigger.
    with path.open("rb") as raw, gzip.open(f"{path}.gz", "wb", 6) as packed:
        shutil.copyfileobj(raw, packed)
    path.unlink()
