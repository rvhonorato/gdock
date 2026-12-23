//! WebAssembly bindings for `gdock`.
//!
//! All the science is in `gdock::api`. This file only converts the types.

use gdock::api::{self, DockParams};
use gdock::constants::{self, EnergyWeights};
use gdock::input::Input;
use gdock::output;
use gdock::record;
use gdock::restraints::{find_ambiguous_pairs, find_unambiguous_pairs, parse_tbl};
use gdock::runner::Decoy;
use gdock::select as selector;
use gdock::structure::{combine_molecules, Molecule};
use serde::Serialize;
use wasm_bindgen::prelude::*;

/// Show Rust panics in the browser console, not as "unreachable".
#[cfg(feature = "console_error_panic_hook")]
#[wasm_bindgen(start)]
fn start() {
    console_error_panic_hook::set_once();
}

/// Read the chains of a partner from mmCIF text. `label` names the input in
/// the error. No chain means the single chain of the text.
fn read(cif: &str, chains: &Option<Vec<String>>, label: &str) -> Result<Molecule, JsValue> {
    let wanted: Vec<&str> = chains.iter().flatten().map(String::as_str).collect();
    api::read_molecule(cif, label, &wanted).map_err(|e| JsValue::from_str(&e))
}

fn to_js<T: Serialize>(value: &T) -> Result<JsValue, JsValue> {
    serde_wasm_bindgen::to_value(value).map_err(|e| JsValue::from_str(&e.to_string()))
}

/// The chains of mmCIF text that have ATOM records.
#[wasm_bindgen]
pub fn list_chains(cif: &str) -> Result<Vec<String>, JsValue> {
    api::list_chains(cif, "structure").map_err(|e| JsValue::from_str(&e))
}

/// The mmCIF text of the given chains. Give no chain if the text has one.
#[wasm_bindgen]
pub fn extract_chains(cif: &str, chains: Option<Vec<String>>) -> Result<String, JsValue> {
    Ok(read(cif, &chains, "structure")?.to_cif_string())
}

/// The residue numbers (`auth_seq_id`) of the given chains, sorted, each one
/// time.
#[wasm_bindgen]
pub fn list_residues(cif: &str, chains: Option<Vec<String>>) -> Result<Vec<i32>, JsValue> {
    let mut residues: Vec<i32> = read(cif, &chains, "structure")?
        .0
        .iter()
        .map(|a| i32::from(a.resseq))
        .collect();
    residues.sort_unstable();
    residues.dedup();
    Ok(residues)
}

#[wasm_bindgen]
pub struct ScoreResult {
    pub vdw: f64,
    pub elec: f64,
    pub desolv: f64,
    pub clash: f64,
    pub total: f64,
}

/// Score a receptor-ligand complex. Give the chains if the text has more
/// than one. `w_clash` defaults to the CLI default.
#[wasm_bindgen]
#[allow(clippy::too_many_arguments)]
pub fn score_structures(
    receptor_cif: &str,
    ligand_cif: &str,
    receptor_chains: Option<Vec<String>>,
    ligand_chains: Option<Vec<String>>,
    w_vdw: f64,
    w_elec: f64,
    w_desolv: f64,
    w_clash: Option<f64>,
) -> Result<ScoreResult, JsValue> {
    let receptor = read(receptor_cif, &receptor_chains, "receptor")?;
    let ligand = read(ligand_cif, &ligand_chains, "ligand")?;

    let weights = EnergyWeights::new(
        w_vdw,
        w_elec,
        w_desolv,
        constants::DEFAULT_W_AIR,
        w_clash.unwrap_or(constants::DEFAULT_W_CLASH),
    );
    let s = api::score(&receptor, &ligand, &weights);

    Ok(ScoreResult {
        vdw: s.vdw,
        elec: s.elec,
        desolv: s.desolv,
        clash: s.clash,
        total: s.total,
    })
}

/// One output decoy: model `model` in the `output` text. The fields are the
/// fields of the Python `select` models, plus `ligandCif` for the viewer.
#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct ModelResult {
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
    ligand_cif: String,
    cif: String,
}

impl ModelResult {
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
            ligand_cif: decoy.ligand.to_cif_string(),
            cif: combine_molecules(receptor, &decoy.ligand).to_cif_string(),
        }
    }
}

#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct DockingOutput {
    generations_run: u32,
    converged_early: bool,
    /// The run file text, as the CLI `run` writes it.
    output: String,
}

/// Run the genetic algorithm docking pipeline.
///
/// This is the `gdock run` command. It writes the trace of the run and
/// selects no model: pass `output` to [`select`] to pick the models.
///
/// Give the chains if the text has more than one. `restraint_pairs_json` is a
/// JSON array of `["A.3", "B.6"]` pairs. The `w_*` weights of the energy terms
/// default to the CLI defaults.
#[wasm_bindgen]
#[allow(clippy::too_many_arguments)]
pub fn run_docking(
    receptor_cif: &str,
    ligand_cif: &str,
    receptor_chains: Option<Vec<String>>,
    ligand_chains: Option<Vec<String>>,
    restraint_pairs_json: &str,
    max_generations: Option<u64>,
    seed: Option<u64>,
    population_size: Option<u32>,
    w_vdw: Option<f64>,
    w_elec: Option<f64>,
    w_desolv: Option<f64>,
    w_air: Option<f64>,
    w_clash: Option<f64>,
) -> Result<JsValue, JsValue> {
    let receptor = read(receptor_cif, &receptor_chains, "receptor")?;
    let ligand = read(ligand_cif, &ligand_chains, "ligand")?;

    let pairs = if restraint_pairs_json.trim().is_empty() {
        Vec::new()
    } else {
        let names: Vec<(String, String)> = serde_json::from_str(restraint_pairs_json)
            .map_err(|e| JsValue::from_str(&format!("Invalid restraints JSON: {}", e)))?;
        gdock::restraints::pairs_from_names(names).map_err(|e| JsValue::from_str(&e))?
    };

    let defaults = DockParams::default();
    let params = DockParams {
        max_generations: max_generations.unwrap_or(defaults.max_generations),
        population_size: population_size.map_or(defaults.population_size, u64::from),
        seed: seed.unwrap_or(defaults.seed),
        weights: EnergyWeights::new(
            w_vdw.unwrap_or(defaults.weights.vdw),
            w_elec.unwrap_or(defaults.weights.elec),
            w_desolv.unwrap_or(defaults.weights.desolv),
            w_air.unwrap_or(defaults.weights.air),
            w_clash.unwrap_or(defaults.weights.clash),
        ),
    };

    let run = api::dock(receptor, ligand, &pairs, &params);
    // The browser gives text, not files, so the inputs have generic names.
    let input = |name: &str, chains: &Option<Vec<String>>| Input {
        path: name.to_string(),
        chains: chains.clone().unwrap_or_default(),
    };

    to_js(&DockingOutput {
        generations_run: run.generations_run as u32,
        converged_early: run.converged_early,
        output: run.to_cif(
            input("receptor", &receptor_chains),
            input("ligand", &ligand_chains),
            None,
        ),
    })
}

/// Result of [`select`].
#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct SelectionOutput {
    /// The output decoys, best first.
    models: Vec<ModelResult>,
    /// The `models.cif` text, as the CLI `select` writes it.
    output: String,
}

/// Pick the output models from the run file text that [`run_docking`] gives.
///
/// This is the `gdock select` command. The run file holds every individual of
/// every generation, so a selection needs no new run: call it again with
/// other criteria to get other models.
///
/// `criterion` is "rank" (the best unique decoys by one term, the default) or
/// "cluster" (the centre of each FCC cluster). `ordered_by` is the term that
/// "rank" sorts by. Every other option defaults to the value that the run
/// file records, so a selection with no option repeats what the run would do.
/// `source` is the name to record for the run file, because the browser gives
/// text and has no file name to take.
#[wasm_bindgen]
#[allow(clippy::too_many_arguments)]
pub fn select(
    run_cif: &str,
    criterion: Option<String>,
    top: Option<usize>,
    ordered_by: Option<String>,
    fcc_cutoff: Option<f64>,
    contact_distance: Option<f64>,
    min_cluster_size: Option<usize>,
    pool: Option<usize>,
    source: Option<String>,
) -> Result<JsValue, JsValue> {
    let source = source.unwrap_or_else(|| "run.cif".to_string());
    let name = |value: &str, names: &[&str], argument: &str| {
        JsValue::from_str(&format!(
            "{argument} must be one of {names:?}, got '{value}'"
        ))
    };

    let criterion = criterion.unwrap_or_else(|| "rank".to_string());
    let criterion = selector::Criterion::from_name(&criterion)
        .ok_or_else(|| name(&criterion, &selector::Criterion::NAMES, "criterion"))?;
    let ordered_by = ordered_by.unwrap_or_else(|| "score".to_string());
    let term = selector::Term::from_name(&ordered_by)
        .ok_or_else(|| name(&ordered_by, &selector::Term::NAMES, "orderedBy"))?;

    let record = record::read(run_cif, &source).map_err(|e| JsValue::from_str(&e))?;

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
        return Err(JsValue::from_str("the selection gives no decoy"));
    }
    let individuals = selector::individuals_of(&record, &decoys);

    to_js(&SelectionOutput {
        models: decoys
            .iter()
            .enumerate()
            .map(|(i, d)| ModelResult::new(i + 1, d, &record.receptor))
            .collect(),
        output: output::to_models_cif(&record, &source, &selection, &decoys, &individuals),
    })
}

/// Find restraint pairs from the interface of a complex in the bound position.
///
/// Give the chains if the text has more than one. `mode` is "ambig" (all
/// interface residue pairs, the default) or "unambig" (the closest ligand
/// residue for each receptor residue). `cutoff` defaults to 5.0 Å. Returns an
/// array of `["A.3", "B.6"]` pairs.
#[wasm_bindgen]
pub fn generate_restraints(
    receptor_cif: &str,
    ligand_cif: &str,
    receptor_chains: Option<Vec<String>>,
    ligand_chains: Option<Vec<String>>,
    cutoff: Option<f64>,
    mode: Option<String>,
) -> Result<JsValue, JsValue> {
    let receptor = read(receptor_cif, &receptor_chains, "receptor")?;
    let ligand = read(ligand_cif, &ligand_chains, "ligand")?;
    let cutoff = cutoff.unwrap_or(5.0);

    let pairs = match mode.as_deref().unwrap_or("ambig") {
        "ambig" => find_ambiguous_pairs(&receptor, &ligand, cutoff),
        "unambig" => find_unambiguous_pairs(&receptor, &ligand, cutoff),
        other => {
            return Err(JsValue::from_str(&format!(
                "mode must be 'ambig' or 'unambig', got '{other}'"
            )))
        }
    };
    to_js(&gdock::restraints::pairs_to_names(&pairs))
}

/// Parse the text of a HADDOCK AIR `.tbl` file.
///
/// The segid of each residue is its chain, so the caller gives the chains of
/// each partner, separated by commas. Returns an array of `["A.3", "B.6"]`
/// pairs.
#[wasm_bindgen]
pub fn tbl_to_pairs(
    tbl: &str,
    receptor_chains: Vec<String>,
    ligand_chains: Vec<String>,
) -> Result<JsValue, JsValue> {
    let found =
        parse_tbl(tbl, &receptor_chains, &ligand_chains).map_err(|e| JsValue::from_str(&e))?;
    to_js(&gdock::restraints::pairs_to_names(&found.pairs))
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::Value;
    use wasm_bindgen::JsValue;
    use wasm_bindgen_test::*;

    /// The 2oob complex as mmCIF text. The fixture is gzipped, so git keeps
    /// it as a binary file and its lines never show in a diff.
    fn complex() -> &'static str {
        static TEXT: std::sync::OnceLock<String> = std::sync::OnceLock::new();
        TEXT.get_or_init(|| {
            use std::io::Read;
            let gz: &[u8] = include_bytes!("../../data/2oob.cif.gz");
            let mut text = String::new();
            flate2::read::GzDecoder::new(gz)
                .read_to_string(&mut text)
                .expect("the fixture is a gzip file");
            text
        })
    }

    /// One chain, in the form that every chain argument takes.
    fn chain(id: &str) -> Option<Vec<String>> {
        Some(vec![id.to_string()])
    }

    fn json(value: JsValue) -> Value {
        serde_wasm_bindgen::from_value(value).expect("value is not valid JSON data")
    }

    fn quick_dock(restraints: &str) -> Value {
        json(
            run_docking(
                complex(),
                complex(),
                chain("A"),
                chain("B"),
                restraints,
                Some(2),
                Some(1),
                Some(20),
                None,
                None,
                None,
                None,
                None,
            )
            .unwrap(),
        )
    }

    #[wasm_bindgen_test]
    fn chains_and_residues_of_a_complex() {
        assert_eq!(list_chains(complex()).unwrap(), ["A", "B"]);
        let residues = list_residues(complex(), chain("B")).unwrap();
        assert!(!residues.is_empty());
        assert!(residues.windows(2).all(|w| w[0] < w[1]));
        // Two chains: the chain is needed.
        assert!(list_residues(complex(), None).is_err());
    }

    #[wasm_bindgen_test]
    fn extract_chain_gives_one_chain() {
        let ligand = extract_chains(complex(), chain("B")).unwrap();
        assert_eq!(list_chains(&ligand).unwrap(), ["B"]);
        // One chain: no chain is needed.
        assert_eq!(
            list_residues(&ligand, None).unwrap(),
            list_residues(complex(), chain("B")).unwrap()
        );
    }

    #[wasm_bindgen_test]
    fn score_total_is_the_weighted_sum() {
        let s = score_structures(
            complex(),
            complex(),
            chain("A"),
            chain("B"),
            0.4,
            0.05,
            3.4,
            None,
        )
        .unwrap();
        let expected = 0.4 * s.vdw + 0.05 * s.elec + 3.4 * s.desolv + s.clash;
        assert!(s.total.is_finite());
        assert!((s.total - expected).abs() < 1e-9);
    }

    #[wasm_bindgen_test]
    fn score_rejects_text_without_atoms() {
        assert!(score_structures(
            "data_x\n",
            complex(),
            None,
            chain("B"),
            0.4,
            0.05,
            3.4,
            None
        )
        .is_err());
    }

    #[wasm_bindgen_test]
    fn dock_gives_the_trace_and_selects_no_model() {
        let out = quick_dock("[]");
        assert!(out["generationsRun"].as_u64().unwrap() >= 1);
        assert!(out["convergedEarly"].is_boolean());
        // The run selects nothing: `select` picks the models.
        assert!(out["models"].is_null());
        let output = out["output"].as_str().unwrap();
        assert!(output.starts_with("data_gdock"));
        assert!(output.contains("_gdock_individual."));
    }

    #[wasm_bindgen_test]
    fn dock_is_deterministic_for_a_seed() {
        assert_eq!(
            quick_dock(r#"[["A.1","B.2"]]"#)["output"],
            quick_dock(r#"[["A.1","B.2"]]"#)["output"]
        );
    }

    /// The models of a short run, by one criterion.
    fn quick_select(criterion: Option<&str>, top: Option<usize>) -> serde_json::Value {
        let run = quick_dock(r#"[["A.1","B.2"]]"#);
        json(
            select(
                run["output"].as_str().unwrap(),
                criterion.map(str::to_string),
                top,
                None,
                None,
                None,
                None,
                None,
                None,
            )
            .unwrap(),
        )
    }

    #[wasm_bindgen_test]
    fn select_gives_the_decoys_and_the_models_file() {
        let out = quick_select(None, Some(3));
        let models = out["models"].as_array().unwrap();
        assert_eq!(models.len(), 3);
        assert_eq!(models[0]["model"], 1);
        assert_eq!(models[0]["scoreRank"], 1);
        assert!(models[0]["clash"].is_number());
        // The rank criterion gives no cluster.
        assert!(models.iter().all(|m| m["clusterRank"].is_null()));
        // The viewer needs the ligand alone and the whole complex.
        let ligand = models[0]["ligandCif"].as_str().unwrap();
        assert_eq!(list_chains(ligand).unwrap(), ["B"]);
        let complex = models[0]["cif"].as_str().unwrap();
        assert_eq!(list_chains(complex).unwrap(), ["A", "B"]);
        let output = out["output"].as_str().unwrap();
        assert!(output.starts_with("data_gdock"));
        assert!(output.contains("model selection"));
    }

    #[wasm_bindgen_test]
    fn select_rejects_an_unknown_criterion_and_a_plain_file() {
        let run = quick_dock("[]");
        let text = run["output"].as_str().unwrap();
        let call = |criterion: Option<&str>, ordered_by: Option<&str>, cif: &str| {
            select(
                cif,
                criterion.map(str::to_string),
                None,
                ordered_by.map(str::to_string),
                None,
                None,
                None,
                None,
                None,
            )
        };
        assert!(call(Some("nope"), None, text).is_err());
        assert!(call(None, Some("nope"), text).is_err());
        assert!(call(None, None, complex()).is_err());
    }

    #[wasm_bindgen_test]
    fn dock_rejects_bad_restraints_json() {
        let err = run_docking(
            complex(),
            complex(),
            chain("A"),
            chain("B"),
            "not json",
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
        );
        assert!(err.is_err());
    }

    #[wasm_bindgen_test]
    fn dock_uses_the_energy_weights() {
        let run = json(
            run_docking(
                complex(),
                complex(),
                chain("A"),
                chain("B"),
                r#"[["A.1","B.2"],["A.2","B.1"]]"#,
                Some(2),
                Some(1),
                Some(20),
                Some(1.0),
                Some(0.5),
                Some(2.0),
                Some(0.1),
                Some(3.0),
            )
            .unwrap(),
        );
        let out = json(
            select(
                run["output"].as_str().unwrap(),
                None,
                Some(1),
                None,
                None,
                None,
                None,
                None,
                None,
            )
            .unwrap(),
        );
        let p = &out["models"][0];
        let term = |name: &str| p[name].as_f64().unwrap();
        let expected = term("vdw")
            + 0.5 * term("elec")
            + 2.0 * term("desolv")
            + 0.1 * term("air")
            + 3.0 * term("clash");
        // The run file writes each score with 4 decimals, and `select` reads
        // them back, so the sum of the rounded terms is not the rounded score.
        assert!((term("score") - expected).abs() < 1e-3);
    }

    #[wasm_bindgen_test]
    fn generate_restraints_finds_the_interface() {
        // The 2oob chains are in the bound position in this file.
        let restraints = |mode: Option<&str>| {
            generate_restraints(
                complex(),
                complex(),
                chain("A"),
                chain("B"),
                None,
                mode.map(str::to_string),
            )
        };
        let ambig = json(restraints(None).unwrap());
        let unambig = json(restraints(Some("unambig")).unwrap());
        let ambig = ambig.as_array().unwrap();
        let unambig = unambig.as_array().unwrap();
        assert!(!unambig.is_empty());
        assert!(ambig.len() >= unambig.len());
        assert!(restraints(Some("nope")).is_err());
    }

    #[wasm_bindgen_test]
    fn tbl_to_pairs_reads_active_pairs() {
        let tbl = "assign (resid 1 and segid A) (resid 2 and segid B) 2.0 2.0 0.0\n\
               assign (resid 2 and segid B) (resid 1 and segid A) 2.0 2.0 0.0\n";
        assert_eq!(
            json(tbl_to_pairs(tbl, vec!["A".to_string()], vec!["B".to_string()]).unwrap()),
            serde_json::json!([["A.1", "B.2"]])
        );
        assert!(tbl_to_pairs(
            "assign (resid 1 and segid A) 2.0 2.0 0.0",
            vec!["A".to_string()],
            vec!["B".to_string()]
        )
        .is_err());
    }
}
