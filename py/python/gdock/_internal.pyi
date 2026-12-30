"""Type stubs for the gdock native extension."""

from typing import Optional, Union

def score(
    receptor_cif: str,
    ligand_cif: str,
    receptor_chains: Optional[list[str]] = None,
    ligand_chains: Optional[list[str]] = None,
    w_vdw: float = 1.0,
    w_elec: float = 0.0,
    w_desolv: float = 0.025,
    w_clash: float = 0.107,
) -> dict[str, float]:
    """Score a receptor-ligand complex.

    The inputs are mmCIF text. Give the chains if the text has more than one.

    Returns:
        dict with keys: vdw, elec, desolv, clash, total
    """

def dock(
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
    w_elec: float = 0.0,
    w_desolv: float = 0.025,
    w_air: float = 1.0,
    w_clash: float = 0.107,
) -> dict:
    """Run the genetic algorithm docking pipeline.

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
        w_vdw, w_elec, w_desolv, w_air, w_clash: Weights of the energy terms
                  in the score. The defaults are the CLI defaults.

    Returns:
        dict with keys:
            - generationsRun: number of generations executed
            - convergedEarly: True if the GA stopped before max_generations
            - models: the output decoys (the cluster centres and the five
              best by score), best score first
            - output: the output.cif text, as the CLI `run` writes it

        Each model has model (its model number in `output`), scoreRank,
        clusterRank and clusterSize (None if it is not a cluster centre),
        generation and individual (its row in `_gdock_individual`), score,
        vdw, elec, desolv, air, clash, and cif (the mmCIF text of the
        receptor and the docked ligand).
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

    Each residue is CHAIN.NUMBER, so the result is valid input for `dock`.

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
