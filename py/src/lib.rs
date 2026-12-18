//! Python bindings for `gdock` - information-driven protein-protein docking.
//!
//! All the science is in `gdock::api`. This file only converts the types.

use std::collections::HashSet;

use gdock::api::{self, DockParams};
use gdock::clustering::{self, ClusteringConfig};
use gdock::constants::{self, EnergyWeights};
use gdock::input::Input;
use gdock::restraints::{find_ambiguous_pairs, find_unambiguous_pairs, parse_tbl};
use gdock::runner::Decoy;
use gdock::structure::{combine_molecules, Molecule};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;
use rayon::ThreadPoolBuilder;
use serde::Serialize;

/// Read one chain of mmCIF text. `label` names the input in the error.
fn read(cif: &str, chain: Option<&str>, label: &str) -> PyResult<Molecule> {
    api::read_molecule(cif, label, chain).map_err(PyValueError::new_err)
}

/// Convert a serializable value to a Python object through JSON.
fn to_py<T: Serialize>(py: Python<'_>, value: &T) -> PyResult<Py<PyAny>> {
    let json = serde_json::to_string(value)
        .map_err(|e| PyRuntimeError::new_err(format!("Failed to serialize result: {e}")))?;
    let loads = py.import("json")?.getattr("loads")?;
    Ok(loads.call1((json,))?.unbind())
}

/// Score a receptor-ligand complex using the gdock energy function.
///
/// Args:
///     receptor_cif: mmCIF text of the receptor
///     ligand_cif: mmCIF text of the ligand
///     receptor_chain: chain of the receptor; needed if the text has more than one chain
///     ligand_chain: chain of the ligand; needed if the text has more than one chain
///     w_vdw: Weight for van der Waals energy (default: 0.4)
///     w_elec: Weight for electrostatic energy (default: 0.05)
///     w_desolv: Weight for desolvation energy (default: 3.4)
///     w_clash: Weight for the clash count (default: 1.0)
///
/// Returns:
///     dict with keys: vdw, elec, desolv, clash, total
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (receptor_cif, ligand_cif, receptor_chain=None, ligand_chain=None, w_vdw=constants::DEFAULT_W_VDW, w_elec=constants::DEFAULT_W_ELEC, w_desolv=constants::DEFAULT_W_DESOLV, w_clash=constants::DEFAULT_W_CLASH))]
fn score(
    py: Python<'_>,
    receptor_cif: &str,
    ligand_cif: &str,
    receptor_chain: Option<&str>,
    ligand_chain: Option<&str>,
    w_vdw: f64,
    w_elec: f64,
    w_desolv: f64,
    w_clash: f64,
) -> PyResult<Py<PyDict>> {
    let receptor = read(receptor_cif, receptor_chain, "receptor")?;
    let ligand = read(ligand_cif, ligand_chain, "ligand")?;

    let weights = EnergyWeights::new(w_vdw, w_elec, w_desolv, constants::DEFAULT_W_AIR, w_clash);
    let s = api::score(&receptor, &ligand, &weights);

    let dict = PyDict::new(py);
    dict.set_item("vdw", s.vdw)?;
    dict.set_item("elec", s.elec)?;
    dict.set_item("desolv", s.desolv)?;
    dict.set_item("clash", s.clash)?;
    dict.set_item("total", s.total)?;
    Ok(dict.into())
}

/// One output decoy: model `model` in the `output` text.
#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct Model {
    model: usize,
    score_rank: usize,
    cluster_rank: Option<usize>,
    cluster_size: Option<usize>,
    generation: u64,
    individual: usize,
    score: f64,
    vdw: f64,
    elec: f64,
    desolv: f64,
    air: f64,
    clash: f64,
    cif: String,
}

impl Model {
    fn new(model: usize, decoy: &Decoy, receptor: &Molecule) -> Self {
        let e = &decoy.entry;
        Self {
            model,
            score_rank: decoy.score_rank,
            cluster_rank: decoy.cluster.map(|c| c.rank),
            cluster_size: decoy.cluster.map(|c| c.size),
            generation: e.generation,
            individual: e.individual,
            score: e.fitness,
            vdw: e.vdw,
            elec: e.elec,
            desolv: e.desolv,
            air: e.air,
            clash: e.clash,
            cif: combine_molecules(receptor, &decoy.ligand).to_cif_string(),
        }
    }
}

/// Result of [`dock`].
#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct DockResult {
    generations_run: u64,
    converged_early: bool,
    models: Vec<Model>,
    output: String,
}

/// Run the genetic algorithm docking pipeline.
///
/// Args:
///     receptor_cif: mmCIF text of the receptor
///     ligand_cif: mmCIF text of the ligand
///     receptor_chain: chain of the receptor; needed if the text has more than one chain
///     ligand_chain: chain of the ligand; needed if the text has more than one chain
///     restraints: List of (receptor_resseq, ligand_resseq) pairs, or the path
///                 of a HADDOCK AIR .tbl file
///     max_generations: Maximum number of GA generations (default: 250)
///     population_size: Number of individuals in the GA population (default: 150)
///     ncores: Number of CPU threads for parallel fitness evaluation (default: all available)
///     seed: Random seed for reproducibility (default: 42)
///     w_vdw: Weight for van der Waals energy (default: 0.4)
///     w_elec: Weight for electrostatic energy (default: 0.05)
///     w_desolv: Weight for desolvation energy (default: 3.4)
///     w_air: Weight for the restraint (AIR) energy (default: 1.0)
///     w_clash: Weight for the clash-count penalty (default: 1.0)
///
/// Returns:
///     dict with keys:
///         - generationsRun: number of generations executed
///         - convergedEarly: true if the GA stopped before max_generations
///         - models: the output decoys (the cluster centres and the five best
///           by score), best score first
///         - output: the `output.cif` text, as the CLI `run` writes it
///
///     Each model has model (its model number in `output`), scoreRank,
///     clusterRank and clusterSize (None if it is not a cluster centre),
///     generation and individual (its row in `_gdock_individual`), score,
///     vdw, elec, desolv, air, clash, and cif (the mmCIF text of the
///     receptor and the docked ligand).
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (receptor_cif, ligand_cif, receptor_chain=None, ligand_chain=None, restraints=None, max_generations=None, population_size=None, ncores=None, seed=None, w_vdw=constants::DEFAULT_W_VDW, w_elec=constants::DEFAULT_W_ELEC, w_desolv=constants::DEFAULT_W_DESOLV, w_air=constants::DEFAULT_W_AIR, w_clash=constants::DEFAULT_W_CLASH))]
fn dock(
    py: Python<'_>,
    receptor_cif: &str,
    ligand_cif: &str,
    receptor_chain: Option<&str>,
    ligand_chain: Option<&str>,
    restraints: Option<pyo3::Bound<'_, pyo3::PyAny>>,
    max_generations: Option<u64>,
    population_size: Option<u64>,
    ncores: Option<usize>,
    seed: Option<u64>,
    w_vdw: f64,
    w_elec: f64,
    w_desolv: f64,
    w_air: f64,
    w_clash: f64,
) -> PyResult<Py<PyDict>> {
    let receptor = read(receptor_cif, receptor_chain, "receptor")?;
    let ligand = read(ligand_cif, ligand_chain, "ligand")?;

    let pairs: Vec<(i32, i32)> = match restraints {
        None => vec![],
        Some(r) => {
            if let Ok(path) = r.extract::<String>() {
                let content = std::fs::read_to_string(&path).map_err(|e| {
                    PyValueError::new_err(format!("cannot read TBL file '{path}': {e}"))
                })?;
                parse_tbl(&content).map_err(PyValueError::new_err)?
            } else {
                r.extract::<Vec<(i32, i32)>>()?
            }
        }
    };

    let defaults = DockParams::default();
    let params = DockParams {
        max_generations: max_generations.unwrap_or(defaults.max_generations),
        population_size: population_size.unwrap_or(defaults.population_size),
        seed: seed.unwrap_or(defaults.seed),
        weights: EnergyWeights::new(w_vdw, w_elec, w_desolv, w_air, w_clash),
        ..defaults
    };

    // 0 tells rayon to use all available logical CPUs (its default behaviour).
    let pool = ThreadPoolBuilder::new()
        .num_threads(ncores.unwrap_or(0))
        .build()
        .map_err(|e| PyRuntimeError::new_err(format!("Failed to build thread pool: {e}")))?;

    let result = py.detach(|| {
        pool.install(|| {
            let run = api::dock(receptor, ligand, &pairs, &params);
            let decoys = run.decoys();
            // Python gives text, not files, so the inputs have generic names.
            let input = |name: &str, chain: Option<&str>| Input {
                path: name.to_string(),
                chain: chain.map(str::to_string),
            };
            let output = run.to_cif(
                input("receptor", receptor_chain),
                input("ligand", ligand_chain),
                None,
                &decoys,
            );
            DockResult {
                generations_run: run.generations_run,
                converged_early: run.converged_early,
                models: decoys
                    .iter()
                    .enumerate()
                    .map(|(i, d)| Model::new(i + 1, d, &run.receptor))
                    .collect(),
                output,
            }
        })
    });

    Ok(to_py(py, &result)?.extract(py)?)
}

/// Find restraint pairs from the interface of a complex.
///
/// Args:
///     receptor_cif: mmCIF text of the receptor, in the bound position
///     ligand_cif: mmCIF text of the ligand, in the bound position
///     receptor_chain: chain of the receptor; needed if the text has more than one chain
///     ligand_chain: chain of the ligand; needed if the text has more than one chain
///     cutoff: Heavy-atom distance cutoff in Å (default: 5.0)
///     mode: "ambig" pairs all interface residues of the two chains (default);
///           "unambig" gives the closest ligand residue for each receptor residue
///
/// Returns:
///     list of (receptor_resseq, ligand_resseq) pairs, valid input for `dock`
#[pyfunction]
#[pyo3(signature = (receptor_cif, ligand_cif, receptor_chain=None, ligand_chain=None, cutoff=5.0, mode="ambig"))]
fn generate_restraints(
    receptor_cif: &str,
    ligand_cif: &str,
    receptor_chain: Option<&str>,
    ligand_chain: Option<&str>,
    cutoff: f64,
    mode: &str,
) -> PyResult<Vec<(i32, i32)>> {
    let receptor = read(receptor_cif, receptor_chain, "receptor")?;
    let ligand = read(ligand_cif, ligand_chain, "ligand")?;
    let pairs = match mode {
        "ambig" => find_ambiguous_pairs(&receptor, &ligand, cutoff),
        "unambig" => find_unambiguous_pairs(&receptor, &ligand, cutoff),
        other => {
            return Err(PyValueError::new_err(format!(
                "mode must be 'ambig' or 'unambig', got '{other}'"
            )))
        }
    };
    Ok(pairs
        .into_iter()
        .map(|(r, l)| (r as i32, l as i32))
        .collect())
}

/// Parse the text of a HADDOCK AIR .tbl file into restraint pairs.
///
/// Returns:
///     list of (receptor_resseq, ligand_resseq) pairs
#[pyfunction]
fn tbl_to_pairs(tbl: &str) -> PyResult<Vec<(i32, i32)>> {
    parse_tbl(tbl).map_err(PyValueError::new_err)
}

/// Compute the inter-chain contacts of a receptor-ligand complex.
///
/// The chain arguments are as in `score`.
///
/// Returns:
///     sorted list of contact strings ("chainA resA chainB resB")
#[pyfunction]
#[pyo3(signature = (receptor_cif, ligand_cif, receptor_chain=None, ligand_chain=None, cutoff=5.0))]
fn contacts(
    receptor_cif: &str,
    ligand_cif: &str,
    receptor_chain: Option<&str>,
    ligand_chain: Option<&str>,
    cutoff: f64,
) -> PyResult<Vec<String>> {
    let receptor = read(receptor_cif, receptor_chain, "receptor")?;
    let ligand = read(ligand_cif, ligand_chain, "ligand")?;
    let complex = combine_molecules(&receptor, &ligand);
    let mut contacts: Vec<String> = clustering::calculate_contacts(&complex, cutoff)
        .into_iter()
        .collect();
    contacts.sort();
    Ok(contacts)
}

#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct Cluster {
    center_idx: usize,
    members: Vec<usize>,
    size: usize,
}

/// Cluster models by the fraction of common contacts (FCC).
///
/// Args:
///     contact_sets: one list of contact strings for each model, from `contacts`
///     fcc_cutoff: minimum FCC for two models to be neighbours (default: 0.6)
///     min_cluster_size: smallest cluster to return (default: 4)
///
/// Returns:
///     list of dicts with centerIdx, members, size; largest cluster first
#[pyfunction]
#[pyo3(signature = (contact_sets, fcc_cutoff=0.6, min_cluster_size=4))]
fn cluster_contacts(
    py: Python<'_>,
    contact_sets: Vec<Vec<String>>,
    fcc_cutoff: f64,
    min_cluster_size: usize,
) -> PyResult<Py<PyAny>> {
    let sets: Vec<HashSet<String>> = contact_sets
        .into_iter()
        .map(|v| v.into_iter().collect())
        .collect();
    let config = ClusteringConfig {
        fcc_cutoff,
        min_cluster_size,
        ..ClusteringConfig::default()
    };
    let clusters: Vec<Cluster> = clustering::cluster_contact_sets(&sets, &config)
        .into_iter()
        .map(|c| Cluster {
            center_idx: c.center_idx,
            members: c.members,
            size: c.size,
        })
        .collect();
    to_py(py, &clusters)
}

#[pymodule]
fn _internal(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(score, m)?)?;
    m.add_function(wrap_pyfunction!(dock, m)?)?;
    m.add_function(wrap_pyfunction!(generate_restraints, m)?)?;
    m.add_function(wrap_pyfunction!(tbl_to_pairs, m)?)?;
    m.add_function(wrap_pyfunction!(contacts, m)?)?;
    m.add_function(wrap_pyfunction!(cluster_contacts, m)?)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use pyo3::types::PyList;
    use pyo3::Python;

    /// Two CA atoms in chain A, two in chain B.
    const COMPLEX_CIF: &str = "data_test
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM 1 C CA ALA A 1 0.000 0.000 0.000
ATOM 2 C CA ALA A 2 3.800 0.000 0.000
ATOM 3 C CA ALA B 1 10.000 0.000 0.000
ATOM 4 C CA ALA B 2 13.800 0.000 0.000
";

    #[test]
    fn test_score() {
        Python::attach(|py| {
            let result = score(
                py,
                COMPLEX_CIF,
                COMPLEX_CIF,
                Some("A"),
                Some("B"),
                0.4,
                0.05,
                3.4,
                1.0,
            )
            .unwrap();
            let dict = result.bind(py);
            let vdw: f64 = dict.get_item("vdw").unwrap().unwrap().extract().unwrap();
            let total: f64 = dict.get_item("total").unwrap().unwrap().extract().unwrap();
            assert!(vdw.is_finite());
            assert!(total.is_finite());
        });
    }

    #[test]
    fn test_dock_runs_a_few_generations() {
        Python::attach(|py| {
            let result = dock(
                py,
                COMPLEX_CIF,
                COMPLEX_CIF,
                Some("A"),
                Some("B"),
                None,
                Some(2),
                None,
                None,
                Some(1),
                constants::DEFAULT_W_VDW,
                constants::DEFAULT_W_ELEC,
                constants::DEFAULT_W_DESOLV,
                constants::DEFAULT_W_AIR,
                constants::DEFAULT_W_CLASH,
            )
            .unwrap();
            let dict = result.bind(py);
            let generations_run: u64 = dict
                .get_item("generationsRun")
                .unwrap()
                .unwrap()
                .extract()
                .unwrap();
            assert!(generations_run >= 1);
            let models = dict.get_item("models").unwrap().unwrap();
            let models = models.cast::<PyList>().unwrap();
            assert!(models.len() > 0);
            let output: String = dict.get_item("output").unwrap().unwrap().extract().unwrap();
            assert!(output.starts_with("data_gdock"));
        });
    }
}
