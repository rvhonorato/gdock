"""Parts that the benchmark steps share.

Each gdock version takes its own input, so a step reads from the help text of
the binary what it accepts. A new version then needs no change in the steps.
"""

import gzip
import logging
import os
import shutil
import subprocess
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


class Gdock:
    """One gdock binary, and the input forms that one of its commands takes."""

    def __init__(self, path: Path, command: str) -> None:
        """Read the help text of the binary to learn what the command takes."""
        self.path = path
        self.command = command
        main_help = self.help()
        command_help = self.help(command)

        # "many": FILE:A,B   "one": FILE:A, so a multi-chain partner has no
        # input form.   "none": gdock 2, which reads the whole file.
        if "FILE[:CHAINS]" in command_help:
            self.chain_form = "many"
        elif "FILE[:CHAIN]" in command_help:
            self.chain_form = "one"
        else:
            self.chain_form = "none"

        self.input_format = "pdb" if self.chain_form == "none" else "cif"

        # gdock 3 writes the run file only, and "select" writes the models.
        self.has_select = any(
            line.strip().startswith("select ") for line in main_help.splitlines()
        )

        # "unambig" keeps one partner for each anchor residue, which is the
        # calibrated setting of the benchmark. Older versions have the
        # cross-product only.
        self.has_mode = "--mode" in command_help

    def help(self, command: str | None = None) -> str:
        """Give the help text of the binary, or of one of its commands."""
        argv = [str(self.path)] + ([command] if command else []) + ["--help"]
        return subprocess.run(argv, capture_output=True, text=True, check=False).stdout

    def takes_one_chain_only(self, receptor_chains: str, ligand_chains: str) -> bool:
        """Say if a partner of this case has more chains than the version takes."""
        return self.chain_form == "one" and (
            "," in receptor_chains or "," in ligand_chains
        )


class Case:
    """One benchmark case: its input files, its chains and its restraints."""

    def __init__(self, directory: Path, version: str) -> None:
        """Read the chains that step 00 wrote for the case."""
        self.directory = directory
        self.name = directory.name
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

    def partners(self, gdock: Gdock) -> tuple[str, str]:
        """Give the receptor and ligand arguments for this version."""
        receptor = self.directory / f"receptor.{gdock.input_format}"
        ligand = self.directory / f"ligand.{gdock.input_format}"
        if gdock.chain_form == "none":
            return str(receptor), str(ligand)
        return (
            f"{receptor}:{self.receptor_chains}",
            f"{ligand}:{self.ligand_chains}",
        )

    def reference(self, gdock: Gdock) -> str:
        """Give the reference argument for this version.

        gdock 2 reads a reference PDB file of the two partners concatenated.
        gdock 3 reads the mmCIF file and the chains of each partner.
        """
        if gdock.input_format == "pdb":
            reference = self.directory / "reference.pdb"
            if not reference.is_file():
                with reference.open("wb") as out:
                    for name in ("receptor.pdb", "ligand.pdb"):
                        out.write((self.directory / name).read_bytes())
            return str(reference)
        reference = self.directory / "reference.cif"
        return f"{reference}:{self.receptor_chains}:{self.ligand_chains}"

    def has_partners(self, gdock: Gdock) -> bool:
        """Say if the two input files of the case are there."""
        return all(
            (self.directory / f"{partner}.{gdock.input_format}").is_file()
            for partner in ("receptor", "ligand")
        )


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
