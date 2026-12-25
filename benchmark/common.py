"""Parts that the benchmark steps share.

The benchmark runs gdock 3 only: mmCIF input, the chains of each partner in the
argument (receptor.cif:A,B), and restraints that name a residue by chain and
number (A.39:B.47).
"""

import gzip
import logging
import os
import shutil
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
BINARY_DIR = SCRIPT_DIR / "binary"
DATA_DIR = Path("data")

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


def find_binary(version: str) -> Path:
    """Give the binary of one version, as build_binaries.sh wrote it."""
    binary = BINARY_DIR / f"gdock-{version}"
    if not os.access(binary, os.X_OK):
        sys.exit(f"ERROR: binary not found or not executable: {binary}")
    return binary


class Case:
    """One benchmark case: its input files, its chains and its restraints."""

    def __init__(self, directory: Path, version: str) -> None:
        """Read the chains that step 00 wrote for the case."""
        self.directory = directory
        self.name = directory.name
        self.receptor = directory / "receptor.cif"
        self.ligand = directory / "ligand.cif"
        self.restraints = directory / version / "restraints.txt"
        chains_file = directory / "chains.txt"
        lines = chains_file.read_text().splitlines() if chains_file.is_file() else []
        self.receptor_chains = lines[0] if lines else ""
        self.ligand_chains = lines[1] if len(lines) > 1 else ""

    def atoms(self, partner: str) -> int:
        """Count the atoms of one partner. The PDB copy is always there."""
        path = self.directory / f"{partner}.pdb"
        if not path.is_file():
            return 0
        return sum(1 for line in path.open() if line.startswith("ATOM"))

    def restraint_pairs(self) -> int:
        """Count the restraint pairs of the case."""
        if not self.restraints.is_file():
            return 0
        return self.restraints.read_text().count(":")

    def size(self) -> int:
        """Give a measure of the work of the case, to run the big ones first."""
        return self.atoms("receptor") + self.atoms("ligand") + self.restraint_pairs()

    def partners(self) -> tuple[str, str]:
        """Give the receptor and ligand arguments, with the chains of each."""
        return (
            f"{self.receptor}:{self.receptor_chains}",
            f"{self.ligand}:{self.ligand_chains}",
        )

    def reference(self) -> str:
        """Give the reference argument: the file, then the chains of each partner."""
        return (
            f"{self.directory / 'reference.cif'}"
            f":{self.receptor_chains}:{self.ligand_chains}"
        )

    def has_partners(self) -> bool:
        """Say if the two input files of the case are there."""
        return self.receptor.is_file() and self.ligand.is_file()


def all_cases(version: str) -> list[Case]:
    """Give every case of the data directory, in the order of its name."""
    if not DATA_DIR.is_dir():
        sys.exit(f"ERROR: no {DATA_DIR}/ directory. Run 00_download_bm5.py first.")
    return [Case(d, version) for d in sorted(DATA_DIR.iterdir()) if d.is_dir()]


def compress(path: Path) -> None:
    """Replace one file with its gzip copy, to keep the results small."""
    with path.open("rb") as raw, gzip.open(f"{path}.gz", "wb") as packed:
        shutil.copyfileobj(raw, packed)
    path.unlink()
