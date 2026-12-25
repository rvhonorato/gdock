#!/usr/bin/env python3
"""Download the dockground decoy set and convert each complex to mmCIF.

gdock reads mmCIF only, and the dockground set is PDB. The set holds, for each
complex, the bound receptor and an ensemble of 100 ligand decoys. Decoy 1 is
the near-native one, so the grid step looks for the weights that
rank it first.

Usage: calibrate.py prepare

Writes decoys/<complex>/ with receptor.cif, decoys/001.cif ... decoys/100.cif and
chains.txt (the receptor chains on line 1, the ligand chains on line 2). The
script is safe to run again: it skips a complex that is converted, and it keeps
the archive.
"""

import sys
import tarfile
import urllib.request
from pathlib import Path

from common import DECOY_DIR, Complex, log, start_logging

try:
    import gemmi
except ImportError:
    sys.exit("ERROR: the gemmi module is missing. Run: pip install gemmi")

URL = (
    "https://dockground.compbio.ku.edu/downloads/model/decoy/"
    "model-docking-decoy-set1-1.0.tgz"
)
ARCHIVE = DECOY_DIR / "model-docking-decoy-set1-1.0.tgz"
RAW_DIR = DECOY_DIR / "raw"

# The archives of the bound decoys. The set also holds decoys of a perturbed
# receptor (_1A to _6A), which the calibration does not use.
BOUND_SUFFIX = "_0A.tar.gz"


def download() -> None:
    """Get the archive, unless it is here already."""
    if ARCHIVE.exists():
        log.info("%s already exists, skipping download", ARCHIVE)
        return
    DECOY_DIR.mkdir(parents=True, exist_ok=True)
    log.info("Downloading %s ...", URL)
    urllib.request.urlretrieve(URL, ARCHIVE)  # noqa: S310
    log.info("Done: %.0f MB", ARCHIVE.stat().st_size / 1e6)


def extract() -> None:
    """Unpack the bound archives, unless they are unpacked already."""
    if RAW_DIR.is_dir():
        log.info("%s/ already exists, skipping extraction", RAW_DIR)
        return
    log.info("Extracting ...")
    with tarfile.open(ARCHIVE) as tar:
        members = [m for m in tar if m.name.endswith(BOUND_SUFFIX)]
        if not members:
            sys.exit(f"ERROR: no *{BOUND_SUFFIX} in {ARCHIVE}")
        tar.extractall(DECOY_DIR, members=members, filter="data")
        top = DECOY_DIR / members[0].name.split("/")[0]
    # The set names its top folder ModelModel. Call it raw, as the benchmark
    # does, so the other steps need not know the name of the set.
    top.rename(RAW_DIR)
    log.info("%d complexes in %s/", len(members), RAW_DIR)


def read_models(text: str) -> gemmi.Structure:
    """Read the models of one PDB file.

    gdock reads the ATOM rows only, and the dockground files hold no other
    coordinate row, so the SEQRES header is all that drops out here.

    The ensemble files number every MODEL record 1, which gemmi refuses, so
    the records are numbered again here.
    """
    kept = []
    models = 0
    for line in text.splitlines():
        if line.startswith("MODEL"):
            models += 1
            kept.append(f"MODEL     {models:>4}")
        elif line.startswith(("ATOM", "TER", "ENDMDL", "END")):
            kept.append(line)
    structure = gemmi.read_pdb_string("\n".join(kept) + "\n")
    structure.setup_entities()
    return structure


def write_cif(model: gemmi.Model, path: Path) -> None:
    """Write one model as its own mmCIF file."""
    single = gemmi.Structure()
    single.add_model(model)
    single.setup_entities()
    single.make_mmcif_document().write_file(str(path))


def convert(archive: Path, out_dir: Path) -> tuple[str, str, int]:
    """Write the mmCIF files of one complex. Give the chains and the decoys.

    Raises ValueError if the archive has no receptor or no decoy ensemble.
    """
    with tarfile.open(archive) as tar:
        names = [m.name for m in tar if m.name.endswith(".pdb")]
        poses = [name for name in names if name.endswith("_poses.pdb")]
        receptors = [name for name in names if name not in poses]
        if not poses or not receptors:
            raise ValueError("no receptor file or no decoy ensemble")
        receptor_text = tar.extractfile(receptors[0]).read().decode()
        poses_text = tar.extractfile(poses[0]).read().decode()

    receptor = read_models(receptor_text)
    decoys = read_models(poses_text)

    decoy_dir = out_dir / "decoys"
    decoy_dir.mkdir(parents=True, exist_ok=True)
    write_cif(receptor[0], out_dir / "receptor.cif")
    for number, model in enumerate(decoys, 1):
        write_cif(model, decoy_dir / f"{number:03d}.cif")

    chains = (
        ",".join(chain.name for chain in receptor[0]),
        ",".join(chain.name for chain in decoys[0]),
    )
    Complex(out_dir).write_chains(*chains)
    return (*chains, len(decoys))


def convert_all() -> tuple[int, list[str]]:
    """Convert every complex. Give the count and the failed ones."""
    log.info("Converting the decoys to mmCIF ...")
    failed = []
    converted = 0
    for archive in sorted(RAW_DIR.glob(f"*{BOUND_SUFFIX}")):
        name = archive.name.removesuffix(BOUND_SUFFIX)
        out_dir = DECOY_DIR / name

        if Complex(out_dir).is_ready():
            log.info("  %s: already converted, skipping", name)
            converted += 1
            continue

        try:
            receptor_chains, ligand_chains, decoys = convert(archive, out_dir)
        except Exception as error:  # noqa: BLE001
            log.error("  %s: FAILED, %s", name, error)
            failed.append(name)
            continue
        log.info(
            "  %s: receptor %s  ligand %s  decoys %d",
            name,
            receptor_chains,
            ligand_chains,
            decoys,
        )
        converted += 1
    return converted, failed


def main() -> None:
    """Download the decoy set, unpack it, and convert every complex to mmCIF."""
    start_logging()
    download()
    extract()
    converted, failed = convert_all()

    log.info("Done! %d complexes converted in %s/", converted, DECOY_DIR)
    if failed:
        # A bad archive comes from the decoy set, so we can do nothing about
        # it. Warn and go on, or one bad complex stops the full calibration.
        log.warning("SKIPPED: %d complexes: %s", len(failed), " ".join(failed))


if __name__ == "__main__":
    main()
