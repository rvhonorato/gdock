"""Type stubs for the gdock native extension."""

from typing import Optional, Union

def score(
    receptor_cif: str,
    ligand_cif: str,
    receptor_chains: Optional[list[str]] = None,
    ligand_chains: Optional[list[str]] = None,
    w_vdw: float = 1.0,
    w_desolv: float = 0.06,
) -> dict[str, float]:
    """Score a receptor-ligand complex.

    The inputs are mmCIF text. Give the chains if the text has more than one.

    Returns:
        dict with keys: vdw, desolv, total
    """

def run(
    receptor_cif: str,
    ligand_cif: str,
    receptor_chains: Optional[list[str]] = None,
    ligand_chains: Optional[list[str]] = None,
    restraints: Optional[Union[list[tuple[str, str]], str]] = None,
    max_generations: Optional[int] = None,
    population_size: Optional[int] = None,
    ncores: Optional[int] = None,
    seed: Optional[int] = None,
    w_vdw: float = 1.0,
    w_desolv: float = 0.06,
    w_air: float = 1.0,
) -> dict:
    """Run the genetic algorithm docking pipeline.

    This is the `gdock run` command. It writes the trace of the run and
    selects no model: pass `output` to `select` to pick the models.

    Args:
        receptor_cif: mmCIF text of the receptor
        ligand_cif: mmCIF text of the ligand
        receptor_chains: chains of the receptor, as a list; needed if the
                         text has more than one chain
        ligand_chains: chains of the ligand, as a list; needed if the text
                       has more than one chain
        restraints: A list of (receptor_residue, ligand_residue) pairs, each
                    residue as CHAIN.NUMBER, or the path of a HADDOCK AIR
                    .tbl file.
        max_generations: Maximum number of GA generations (default: 250)
        population_size: Number of individuals in the GA population (default: 150)
        ncores: Number of CPU threads (default: all available)
        seed: Random seed for reproducibility (default: 42)
        w_vdw, w_desolv, w_air: Weights of the energy terms
                  in the score. The defaults are the CLI defaults.

    Returns:
        dict with keys:
            - generationsRun: number of generations executed
            - convergedEarly: True if the GA stopped before max_generations
            - output: the run file text, as the CLI `run` writes it
    """

def select(
    run_cif: str,
    criterion: str = "rank",
    top: Optional[int] = None,
    ordered_by: str = "score",
    fcc_cutoff: Optional[float] = None,
    contact_distance: Optional[float] = None,
    min_cluster_size: Optional[int] = None,
    pool: Optional[int] = None,
    source: str = "run.cif",
) -> dict:
    """Pick the output models from the run file text that `run` returns.

    This is the `gdock select` command. A selection needs no new run: call it
    again with other criteria to get other models.

    Args:
        run_cif: the run file text, the `output` value of `run`
        criterion: "rank" for the best unique decoys by one term (default),
                   or "cluster" for the centre of each FCC cluster
        top: how many models to give (default: the value in the run file)
        ordered_by: the term that "rank" sorts by, lower is better; one of
                    score, vdw, desolv, air (default: score)
        fcc_cutoff: least fraction of common contacts of two cluster members
                    (default: the value in the run file)
        contact_distance: distance in Å that makes two residues a contact
                          (default: the value in the run file)
        min_cluster_size: least number of members of a cluster
                          (default: the value in the run file)
        pool: how many of the best unique decoys "cluster" clusters
              (default: the Hall of Fame size of the run)
        source: the name to record for the run file in `_ma_data`

    Returns:
        dict with keys:
            - models: the output decoys, best first
            - output: the `models.cif` text, as the CLI `select` writes it

        Each model has model (its model number in `output`), scoreRank,
        clusterRank and clusterSize (None with "rank"), generation and
        individual (its row in `_gdock_individual`), score, vdw, desolv, air,
        and cif (the mmCIF text of the receptor and the docked ligand).
    """

def generate_restraints(
    receptor_cif: str,
    ligand_cif: str,
    receptor_chains: Optional[list[str]] = None,
    ligand_chains: Optional[list[str]] = None,
    cutoff: float = 5.0,
    mode: str = "ambig",
) -> list[tuple[str, str]]:
    """Find restraint pairs from the interface of a complex.

    Each residue is CHAIN.NUMBER, so the result is valid input for `run`.

    `mode` is "ambig" (all interface residue pairs) or "unambig" (the closest
    ligand residue for each receptor residue).
    """

def tbl_to_pairs(
    tbl: str, receptor_chains: list[str], ligand_chains: list[str]
) -> list[tuple[str, str]]:
    """Parse the text of a HADDOCK AIR .tbl file into restraint pairs.

    The segid of a residue is its chain, so the two chain lists say which
    residue belongs to which partner.
    """

def contacts(
    receptor_cif: str,
    ligand_cif: str,
    receptor_chains: Optional[list[str]] = None,
    ligand_chains: Optional[list[str]] = None,
    cutoff: float = 5.0,
) -> list[str]:
    """Compute the sorted inter-chain contacts of a receptor-ligand complex."""

def cluster_contacts(
    contact_sets: list[list[str]],
    fcc_cutoff: float = 0.6,
    min_cluster_size: int = 4,
) -> list[dict]:
    """Cluster models by the fraction of common contacts (FCC).

    Returns:
        list of dicts with centerIdx, members, size; largest cluster first
    """
