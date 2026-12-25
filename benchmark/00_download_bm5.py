#!/usr/bin/env python3
"""Download Benchmark 5.5 and convert each case to mmCIF.

gdock reads mmCIF only, and Benchmark 5.5 is PDB. The conversion keeps the
chains, the residue numbers and the insertion codes of the entry: gdock names a
residue by chain and number, so a rewrite here would break the restraints.

Usage: 00_download_bm5.py

Writes data/<PDB_ID>/ with receptor.cif, ligand.cif, reference.cif (the two
partners in one file) and chains.txt (the receptor chains on line 1, the ligand
chains on line 2). The raw PDB files are copied next to them, because gdock 2
reads PDB only and the benchmark runs every version. The script is safe to run
again: it skips a case that is converted, and it keeps the archive.
"""

import logging
import re
import shutil
import sys
import tarfile
import urllib.request
from pathlib import Path

try:
    import gemmi
except ImportError:
    sys.exit("ERROR: the gemmi module is missing. Run: pip install gemmi")

URL = "https://zlab.wenglab.org/benchmark/benchmark5.5.tgz"
ARCHIVE = Path("benchmark5.5.tgz")
SOURCE_DIR = Path("benchmark5.5")
DATA_DIR = Path("data")
CASE_LIST = Path("complexes.txt")

ELEMENT = re.compile(r"^ *[A-Za-z]{1,2}$")
CHARGE = re.compile(r"^ *$|^[0-9][+-]$|^[+-][0-9]$")

OUTPUT_FILES = (
    "receptor.cif",
    "ligand.cif",
    "reference.cif",
    "receptor.pdb",
    "ligand.pdb",
    "chains.txt",
)

log = logging.getLogger("bm5")


def download() -> None:
    """Get the archive, unless it is here already."""
    if ARCHIVE.exists():
        log.info("%s already exists, skipping download", ARCHIVE)
        return
    log.info("Downloading %s ...", URL)
    urllib.request.urlretrieve(URL, ARCHIVE)  # noqa: S310
    log.info("Done: %.0f MB", ARCHIVE.stat().st_size / 1e6)


def extract() -> None:
    """Unpack the archive, unless it is unpacked already."""
    if SOURCE_DIR.is_dir():
        log.info("%s/ already exists, skipping extraction", SOURCE_DIR)
        return
    log.info("Extracting ...")
    with tarfile.open(ARCHIVE) as tar:
        tar.extractall(".", filter="data")


def clean(text: str) -> str:
    """Keep the ATOM lines, and drop a misused element or charge field.

    gdock reads the ATOM rows only, so a HETATM row here would add a chain that
    the docking never sees. 34 files of Benchmark 5.5 also write a segid and a
    second serial number in columns 73 to 80, so the element and the charge
    hold digits and gemmi refuses the file. Without those fields gemmi takes
    the element from the atom name, which is the PDB rule.
    """
    lines = []
    for line in text.splitlines():
        if not line.startswith("ATOM"):
            continue
        if len(line) > 76 and (
            not ELEMENT.match(line[76:78]) or not CHARGE.match(line[78:80])
        ):
            line = line[:72]
        lines.append(line)
    return "\n".join(lines) + "\n"


def is_done(out_dir: Path) -> bool:
    """Say if every file of one case is written already."""
    return all((out_dir / name).is_file() for name in OUTPUT_FILES)


def read(path: Path) -> gemmi.Structure:
    """Read one cleaned PDB file as a structure."""
    structure = gemmi.read_pdb_string(clean(path.read_text()))
    structure.setup_entities()
    return structure


def convert(receptor_pdb: Path, ligand_pdb: Path, out_dir: Path) -> tuple[str, str]:
    """Write the mmCIF files of one case, and give back its chains.

    Raises ValueError if one chain id names a chain of each partner, because
    the reference file holds the two partners together.
    """
    receptor = read(receptor_pdb)
    ligand = read(ligand_pdb)
    receptor_chains = [chain.name for chain in receptor[0]]
    ligand_chains = [chain.name for chain in ligand[0]]

    # No case of Benchmark 5.5 shares a chain id between the partners.
    shared = sorted(set(receptor_chains) & set(ligand_chains))
    if shared:
        raise ValueError(f"chain {','.join(shared)} is in both partners")

    out_dir.mkdir(parents=True, exist_ok=True)
    receptor.make_mmcif_document().write_file(str(out_dir / "receptor.cif"))
    ligand.make_mmcif_document().write_file(str(out_dir / "ligand.cif"))

    # The reference must hold the receptor atoms first and the ligand atoms
    # next, in input order: gdock pairs the atoms of a decoy and the reference
    # by their place in the list.
    reference = read(receptor_pdb)
    for chain in ligand[0]:
        reference[0].add_chain(chain)
    reference.setup_entities()
    reference.make_mmcif_document().write_file(str(out_dir / "reference.cif"))

    # gdock 2 reads PDB only, so the raw files stay for the older binaries.
    shutil.copyfile(receptor_pdb, out_dir / "receptor.pdb")
    shutil.copyfile(ligand_pdb, out_dir / "ligand.pdb")

    chains = (",".join(receptor_chains), ",".join(ligand_chains))
    (out_dir / "chains.txt").write_text(f"{chains[0]}\n{chains[1]}\n")
    return chains


def convert_all() -> list[str]:
    """Convert every case of the archive, and give back the failed ones."""
    log.info("Converting the bound structures to mmCIF ...")
    failed = []
    for receptor_pdb in sorted(SOURCE_DIR.glob("structures/*_r_b.pdb")):
        # The archive also holds the macOS resource files "._<name>.pdb".
        if receptor_pdb.name.startswith("._"):
            continue
        pdb_id = receptor_pdb.name.removesuffix("_r_b.pdb")
        ligand_pdb = receptor_pdb.with_name(f"{pdb_id}_l_b.pdb")
        out_dir = DATA_DIR / pdb_id

        if not ligand_pdb.is_file():
            log.warning("  %s: no ligand file", pdb_id)
            continue
        if is_done(out_dir):
            log.info("  %s: already converted, skipping", pdb_id)
            continue

        try:
            receptor_chains, ligand_chains = convert(receptor_pdb, ligand_pdb, out_dir)
        except Exception as error:  # noqa: BLE001
            log.error("  %s: FAILED, %s", pdb_id, error)
            failed.append(pdb_id)
            continue
        log.info("  %s: receptor %s  ligand %s", pdb_id, receptor_chains, ligand_chains)
    return failed


def write_case_list() -> list[str]:
    """Write the list of the converted cases, and give it back."""
    cases = sorted(d.name for d in DATA_DIR.iterdir() if is_done(d))
    CASE_LIST.write_text("\n".join(cases) + "\n")
    return cases


def main() -> None:
    """Download, unpack and convert, then write the list of the cases."""
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    download()
    extract()
    DATA_DIR.mkdir(exist_ok=True)
    failed = convert_all()
    cases = write_case_list()

    log.info("Done! %d complexes converted in %s/", len(cases), DATA_DIR)
    log.info("Complex list saved to %s", CASE_LIST)
    if failed:
        log.error("FAILED: %d cases: %s", len(failed), " ".join(failed))
        sys.exit(1)


if __name__ == "__main__":
    main()
