//! Python bindings for `gdock` - information-driven protein-protein docking.
//!
//! All the science is in `gdock::api`. This file only converts the types.

use std::collections::HashSet;

use gdock::api::{self, DockParams};
use gdock::clustering::{self, ClusteringConfig};
use gdock::constants::{self, EnergyWeights};
use gdock::input::Input;
use gdock::output;
use gdock::record;
use gdock::restraints::{find_ambiguous_pairs, find_unambiguous_pairs, parse_tbl};
use gdock::runner::Decoy;
use gdock::select as selector;
use gdock::structure::{combine_molecules, Molecule};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;
use rayon::ThreadPoolBuilder;
use serde::Serialize;

/// The chains of a partner, in the form that the library takes. No chain
/// means the single chain of the text.
fn chain_refs(chains: &Option<Vec<String>>) -> Vec<&str> {
    chains.iter().flatten().map(String::as_str).collect()
}

/// Read the chains of a partner from mmCIF text. `label` names the input in
/// the error.
fn read(cif: &str, chains: &Option<Vec<String>>, label: &str) -> PyResult<Molecule> {
    api::read_molecule(cif, label, &chain_refs(chains)).map_err(PyValueError::new_err)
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
///     receptor_chains: chains of the receptor, as a list; needed if the text
///                      has more than one chain
///     ligand_chains: chains of the ligand, as a list; needed if the text has
///                    more than one chain
///     w_vdw: Weight for van der Waals energy (default: 0.4)
///     w_elec: Weight for electrostatic energy (default: 0.05)
///     w_desolv: Weight for desolvation energy (default: 3.4)
///     w_clash: Weight for the clash count (default: 1.0)
///
/// Returns:
///     dict with keys: vdw, elec, desolv, clash, total
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (receptor_cif, ligand_cif, receptor_chains=None, ligand_chains=None, w_vdw=constants::DEFAULT_W_VDW, w_elec=constants::DEFAULT_W_ELEC, w_desolv=constants::DEFAULT_W_DESOLV, w_clash=constants::DEFAULT_W_CLASH))]
fn score(
    py: Python<'_>,
    receptor_cif: &str,
    ligand_cif: &str,
    receptor_chains: Option<Vec<String>>,
    ligand_chains: Option<Vec<String>>,
    w_vdw: f64,
    w_elec: f64,
    w_desolv: f64,
    w_clash: f64,
) -> PyResult<Py<PyDict>> {
    let receptor = read(receptor_cif, &receptor_chains, "receptor")?;
    let ligand = read(ligand_cif, &ligand_chains, "ligand")?;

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

/// One output decoy of a selection: model `model` in its `models.cif`.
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

/// Result of [`run`].
#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct RunResult {
    generations_run: u64,
    converged_early: bool,
    output: String,
}

/// Run the genetic algorithm docking pipeline.
///
/// This is the `gdock run` command. It writes the trace of the run and
/// selects no model: pass `output` to [`select`] to pick the models.
///
/// Args:
///     receptor_cif: mmCIF text of the receptor
///     ligand_cif: mmCIF text of the ligand
///     receptor_chains: chains of the receptor, as a list; needed if the text
///                      has more than one chain
///     ligand_chains: chains of the ligand, as a list; needed if the text has
///                    more than one chain
///     restraints: List of (receptor_residue, ligand_residue) pairs, each
///                 residue as CHAIN.NUMBER, or the path of a HADDOCK AIR
///                 .tbl file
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
///         - output: the run file text, as the CLI `run` writes it
///
///     The run file holds every individual of every generation and the two
///     input models, so `select` rebuilds any decoy of the run from it, with
///     no new run and no input file.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (receptor_cif, ligand_cif, receptor_chains=None, ligand_chains=None, restraints=None, max_generations=None, population_size=None, ncores=None, seed=None, w_vdw=constants::DEFAULT_W_VDW, w_elec=constants::DEFAULT_W_ELEC, w_desolv=constants::DEFAULT_W_DESOLV, w_air=constants::DEFAULT_W_AIR, w_clash=constants::DEFAULT_W_CLASH))]
fn run(
    py: Python<'_>,
    receptor_cif: &str,
    ligand_cif: &str,
    receptor_chains: Option<Vec<String>>,
    ligand_chains: Option<Vec<String>>,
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
    let receptor = read(receptor_cif, &receptor_chains, "receptor")?;
    let ligand = read(ligand_cif, &ligand_chains, "ligand")?;

    let pairs: Vec<gdock::restraints::Pair> = match restraints {
        None => vec![],
        Some(r) => {
            if let Ok(path) = r.extract::<String>() {
                let content = std::fs::read_to_string(&path).map_err(|e| {
                    PyValueError::new_err(format!("cannot read TBL file '{path}': {e}"))
                })?;
                parse_tbl(
                    &content,
                    &chain_refs(&receptor_chains),
                    &chain_refs(&ligand_chains),
                )
                .map_err(PyValueError::new_err)?
                .pairs
            } else {
                gdock::restraints::pairs_from_names(r.extract()?).map_err(PyValueError::new_err)?
            }
        }
    };

    let defaults = DockParams::default();
    let params = DockParams {
        max_generations: max_generations.unwrap_or(defaults.max_generations),
        population_size: population_size.unwrap_or(defaults.population_size),
        seed: seed.unwrap_or(defaults.seed),
        weights: EnergyWeights::new(w_vdw, w_elec, w_desolv, w_air, w_clash),
    };

    // 0 tells rayon to use all available logical CPUs (its default behaviour).
    let pool = ThreadPoolBuilder::new()
        .num_threads(ncores.unwrap_or(0))
        .build()
        .map_err(|e| PyRuntimeError::new_err(format!("Failed to build thread pool: {e}")))?;

    let result = py.detach(|| {
        pool.install(|| {
            let run = api::dock(receptor, ligand, &pairs, &params);
            // Python gives text, not files, so the inputs have generic names.
            let input = |name: &str, chains: &Option<Vec<String>>| Input {
                path: name.to_string(),
                chains: chains.clone().unwrap_or_default(),
            };
            RunResult {
                generations_run: run.generations_run,
                converged_early: run.converged_early,
                output: run.to_cif(
                    input("receptor", &receptor_chains),
                    input("ligand", &ligand_chains),
                    None,
                ),
            }
        })
    });

    Ok(to_py(py, &result)?.extract(py)?)
}

/// Result of [`select`].
#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct SelectResult {
    models: Vec<Model>,
    output: String,
}

/// Pick the output models from the run file text that `dock` returns.
///
/// This is the `gdock select` command. The run file holds every individual
/// of every generation and the two input models, so a selection needs no
/// new run: call it again with other criteria to get other models.
///
/// Args:
///     run_cif: the run file text, the `output` value of `dock`
///     criterion: "rank" for the best unique decoys by one term (default),
///                or "cluster" for the centre of each FCC cluster
///     top: how many models to give (default: the value in the run file)
///     ordered_by: the term that "rank" sorts by, lower is better; one of
///                 score, vdw, elec, desolv, air, clash (default: score)
///     fcc_cutoff: least fraction of common contacts of two cluster members
///                 (default: the value in the run file)
///     contact_distance: distance in Å that makes two residues a contact
///                 (default: the value in the run file)
///     min_cluster_size: least number of members of a cluster
///                 (default: the value in the run file)
///     pool: how many of the best unique decoys "cluster" clusters
///                 (default: the Hall of Fame size of the run)
///     source: the name to record for the run file in `_ma_data`
///
/// Returns:
///     dict with keys:
///         - models: the output decoys, best first, as `dock` gives them
///         - output: the `models.cif` text, as the CLI `select` writes it
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (run_cif, criterion="rank", top=None, ordered_by="score", fcc_cutoff=None, contact_distance=None, min_cluster_size=None, pool=None, source="run.cif"))]
fn select(
    py: Python<'_>,
    run_cif: &str,
    criterion: &str,
    top: Option<usize>,
    ordered_by: &str,
    fcc_cutoff: Option<f64>,
    contact_distance: Option<f64>,
    min_cluster_size: Option<usize>,
    pool: Option<usize>,
    source: &str,
) -> PyResult<Py<PyDict>> {
    let criterion = selector::Criterion::from_name(criterion).ok_or_else(|| {
        PyValueError::new_err(format!(
            "criterion must be one of {:?}, got '{criterion}'",
            selector::Criterion::NAMES
        ))
    })?;
    let term = selector::Term::from_name(ordered_by).ok_or_else(|| {
        PyValueError::new_err(format!(
            "ordered_by must be one of {:?}, got '{ordered_by}'",
            selector::Term::NAMES
        ))
    })?;

    let result = py.detach(|| -> Result<SelectResult, String> {
        let record = record::read(run_cif, source)?;

        // The run file gives the defaults, so a selection with no argument
        // repeats what the run itself would do.
        let mut selection = selector::Selection::of(&record, criterion);
        selection.term = term;
        if let Some(top) = top {
            selection.top = top;
        }
        if let Some(cutoff) = fcc_cutoff {
            selection.clustering.fcc_cutoff = cutoff;
        }
        if let Some(distance) = contact_distance {
            selection.clustering.contact_distance = distance;
        }
        if let Some(size) = min_cluster_size {
            selection.clustering.min_cluster_size = size;
        }
        if let Some(pool) = pool {
            selection.pool = pool;
        }

        let decoys = selector::select(&record, &selection);
        if decoys.is_empty() {
            return Err("the selection gives no decoy".to_string());
        }
        let individuals = selector::individuals_of(&record, &decoys);
        Ok(SelectResult {
            models: decoys
                .iter()
                .enumerate()
                .map(|(i, d)| Model::new(i + 1, d, &record.receptor))
                .collect(),
            output: output::to_models_cif(&record, source, &selection, &decoys, &individuals),
        })
    });

    let result = result.map_err(PyValueError::new_err)?;
    Ok(to_py(py, &result)?.extract(py)?)
}

/// Find restraint pairs from the interface of a complex.
///
/// Args:
///     receptor_cif: mmCIF text of the receptor, in the bound position
///     ligand_cif: mmCIF text of the ligand, in the bound position
///     receptor_chains: chains of the receptor, as a list; needed if the text
///                      has more than one chain
///     ligand_chains: chains of the ligand, as a list; needed if the text has
///                    more than one chain
///     cutoff: Heavy-atom distance cutoff in Å (default: 5.0)
///     mode: "ambig" pairs all interface residues of the two chains (default);
///           "unambig" gives the closest ligand residue for each receptor residue
///
/// Returns:
///     list of (receptor_residue, ligand_residue) pairs, each residue in the
///     `A.3` form, valid input for `dock`
#[pyfunction]
#[pyo3(signature = (receptor_cif, ligand_cif, receptor_chains=None, ligand_chains=None, cutoff=5.0, mode="ambig"))]
fn generate_restraints(
    receptor_cif: &str,
    ligand_cif: &str,
    receptor_chains: Option<Vec<String>>,
    ligand_chains: Option<Vec<String>>,
    cutoff: f64,
    mode: &str,
) -> PyResult<Vec<(String, String)>> {
    let receptor = read(receptor_cif, &receptor_chains, "receptor")?;
    let ligand = read(ligand_cif, &ligand_chains, "ligand")?;
    let pairs = match mode {
        "ambig" => find_ambiguous_pairs(&receptor, &ligand, cutoff),
        "unambig" => find_unambiguous_pairs(&receptor, &ligand, cutoff),
        other => {
            return Err(PyValueError::new_err(format!(
                "mode must be 'ambig' or 'unambig', got '{other}'"
            )))
        }
    };
    Ok(gdock::restraints::pairs_to_names(&pairs))
}

/// Parse the text of a HADDOCK AIR .tbl file into restraint pairs.
///
/// The segid of each residue is its chain, so the caller gives the chains of
/// each partner.
///
/// Returns:
///     list of (receptor_residue, ligand_residue) pairs, each residue in the
///     `A.3` form
#[pyfunction]
fn tbl_to_pairs(
    tbl: &str,
    receptor_chains: Vec<String>,
    ligand_chains: Vec<String>,
) -> PyResult<Vec<(String, String)>> {
    let found = parse_tbl(tbl, &receptor_chains, &ligand_chains).map_err(PyValueError::new_err)?;
    Ok(gdock::restraints::pairs_to_names(&found.pairs))
}

/// Compute the inter-chain contacts of a receptor-ligand complex.
///
/// The chain arguments are as in `score`.
///
/// Returns:
///     sorted list of contact strings ("chainA resA chainB resB")
#[pyfunction]
#[pyo3(signature = (receptor_cif, ligand_cif, receptor_chains=None, ligand_chains=None, cutoff=5.0))]
fn contacts(
    receptor_cif: &str,
    ligand_cif: &str,
    receptor_chains: Option<Vec<String>>,
    ligand_chains: Option<Vec<String>>,
    cutoff: f64,
) -> PyResult<Vec<String>> {
    let receptor = read(receptor_cif, &receptor_chains, "receptor")?;
    let ligand = read(ligand_cif, &ligand_chains, "ligand")?;
    let mut contacts: Vec<String> = clustering::contacts_between(&receptor, &ligand, cutoff)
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
    m.add_function(wrap_pyfunction!(run, m)?)?;
    m.add_function(wrap_pyfunction!(select, m)?)?;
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

    /// One chain, in the form that every chain argument takes.
    fn chains(chain: &str) -> Option<Vec<String>> {
        Some(vec![chain.to_string()])
    }

    #[test]
    fn test_score() {
        Python::attach(|py| {
            let result = score(
                py,
                COMPLEX_CIF,
                COMPLEX_CIF,
                chains("A"),
                chains("B"),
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

    /// A short run of the toy complex.
    fn short_run(py: Python<'_>, generations: u64, population: u64) -> Py<PyDict> {
        run(
            py,
            COMPLEX_CIF,
            COMPLEX_CIF,
            chains("A"),
            chains("B"),
            None,
            Some(generations),
            Some(population),
            None,
            Some(1),
            constants::DEFAULT_W_VDW,
            constants::DEFAULT_W_ELEC,
            constants::DEFAULT_W_DESOLV,
            constants::DEFAULT_W_AIR,
            constants::DEFAULT_W_CLASH,
        )
        .unwrap()
    }

    /// The text of one item of a result dict.
    fn text_of(py: Python<'_>, result: &Py<PyDict>, key: &str) -> String {
        result
            .bind(py)
            .get_item(key)
            .unwrap()
            .unwrap()
            .extract()
            .unwrap()
    }

    #[test]
    fn test_run_gives_the_trace_and_selects_no_model() {
        Python::attach(|py| {
            let result = short_run(py, 2, 10);
            let dict = result.bind(py);
            let generations_run: u64 = dict
                .get_item("generationsRun")
                .unwrap()
                .unwrap()
                .extract()
                .unwrap();
            assert!(generations_run >= 1);
            assert!(text_of(py, &result, "output").starts_with("data_gdock"));
            // The run selects nothing, so the result has no model.
            assert!(dict.get_item("models").unwrap().is_none());
        });
    }

    /// The run file of a short run, as `run` gives it.
    fn run_file(py: Python<'_>) -> String {
        text_of(py, &short_run(py, 3, 20), "output")
    }

    #[test]
    fn test_select_picks_models_from_a_run_file() {
        Python::attach(|py| {
            let run_cif = run_file(py);
            let result = select(
                py,
                &run_cif,
                "rank",
                Some(2),
                "score",
                None,
                None,
                None,
                None,
                "run.cif",
            )
            .unwrap();
            let dict = result.bind(py);

            let models = dict.get_item("models").unwrap().unwrap();
            let models = models.cast::<PyList>().unwrap();
            assert_eq!(models.len(), 2);
            let output: String = dict.get_item("output").unwrap().unwrap().extract().unwrap();
            assert!(output.starts_with("data_gdock"));
            // A `models.cif` states the step that picked its decoys.
            assert!(output.contains("model selection"), "{output}");
        });
    }

    #[test]
    fn test_select_rejects_an_unknown_criterion() {
        Python::attach(|py| {
            let run_cif = run_file(py);
            let error = select(
                py, &run_cif, "nope", None, "score", None, None, None, None, "run.cif",
            )
            .unwrap_err();
            assert!(error.to_string().contains("criterion"), "{error}");

            let error = select(
                py, &run_cif, "rank", None, "nope", None, None, None, None, "run.cif",
            )
            .unwrap_err();
            assert!(error.to_string().contains("ordered_by"), "{error}");
        });
    }

    #[test]
    fn test_select_rejects_a_file_that_is_not_a_run_file() {
        Python::attach(|py| {
            let error = select(
                py,
                COMPLEX_CIF,
                "rank",
                None,
                "score",
                None,
                None,
                None,
                None,
                "plain.cif",
            )
            .unwrap_err();
            assert!(error.to_string().contains("plain.cif"), "{error}");
        });
    }
}
