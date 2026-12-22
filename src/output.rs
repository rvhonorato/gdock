//! The `output.cif` file: the result of one docking run in one mmCIF file.
//!
//! The file follows ModelCIF (`mmcif_ma.dic`), the PDBx extension for computed
//! models. It has these categories:
//!
//! - `_entry`, `_audit_conform`, `_software`: the header (`cif::write_header`).
//! - `_ma_software_group`, `_ma_software_parameter`, `_ma_data`,
//!   `_ma_protocol_step`: the software, its settings, the datasets and the
//!   steps of the run.
//! - `_gdock_run`: the result of the run that ModelCIF has no place for, in
//!   one row.
//! - `_ma_model_list`: one row for each model in `atom_site`.
//! - `_ma_model_group`, `_ma_model_group_link`, `_ma_model_representative`:
//!   one group for each cluster, with its centre as the representative.
//! - `atom_site`: the two input models, then one model for each output
//!   decoy. Model 1 is the receptor, model 2 is the ligand at its start
//!   position, and each decoy model is the receptor and the docked ligand.
//!   `pdbx_PDB_model_num` is the model number.
//! - `_atom_type`, `_chem_comp`, `_entity`, `_struct_asym`: the parents of
//!   the `atom_site` items, derived from the atoms (`cif::write_atoms`).
//! - `_ma_qa_metric`, `_ma_qa_metric_global`: the scores of each model.
//! - `_gdock_model`: one row for each model. `kind` tells an input from a
//!   decoy. For a decoy, `generation` and `individual` link it to its
//!   `_gdock_individual` row, which has the genes and the scores.
//! - `_gdock_individual`: each individual of each generation, with its genes
//!   and scores. It is the last category, because it is the largest.
//!
//! The genes rebuild a decoy from model 2: rotate it by `alpha`, `beta`,
//! `gamma` around its center, then move it by `x`, `y`, `z`. Model 2 is
//! already centered on the receptor (`utils::position_ligand`), so the file
//! needs no input file to rebuild any individual of the run.
//!
//! A query tool can then join the files of many runs.

use std::fmt::Write;

use crate::api::DockParams;
use crate::cif::{self, Value};
use crate::evaluator::Metrics;
use crate::hall_of_fame::HallOfFameEntry;
use crate::input::{Input, Reference};
use crate::population::Population;
use crate::record::{Record, Settings};
use crate::runner::Decoy;
use crate::select::Selection;
use crate::structure::Molecule;

/// The settings and the result of a run, for `_gdock_run`.
#[derive(Debug)]
pub struct RunInfo {
    pub receptor: Input,
    pub ligand: Input,
    pub reference: Option<Reference>,
    pub params: DockParams,
    pub restraint_pairs: usize,
    pub debug: bool,
    pub generations_run: u64,
    pub converged_early: bool,
}

/// One individual of one generation, for `_gdock_individual`.
#[derive(Debug)]
pub struct Individual {
    /// The genes and the scores. `generation` and `individual` give the row.
    pub entry: HallOfFameEntry,
    pub restraint_penalty: f64,
    /// The DockQ metrics, if the run has a reference.
    pub metrics: Option<Metrics>,
}

/// Give the individuals of one evaluated population. `metrics` has one item
/// for each chromosome, in the same sequence.
pub fn individuals(
    generation: u64,
    population: &Population,
    metrics: Option<Vec<Metrics>>,
) -> impl Iterator<Item = Individual> + '_ {
    let mut metrics = metrics.map(Vec::into_iter);
    population
        .chromosomes
        .iter()
        .enumerate()
        .map(move |(index, c)| Individual {
            entry: HallOfFameEntry::from_chromosome(c, generation, index),
            restraint_penalty: c.restraint_penalty,
            metrics: metrics.as_mut().and_then(Iterator::next),
        })
}

fn text(value: impl ToString) -> Value {
    Value::Text(value.to_string())
}

fn yes_no(value: bool) -> Value {
    text(if value { "yes" } else { "no" })
}

/// `.` means that the item does not apply, for example a chain when the
/// input has one chain only.
fn optional(value: Option<impl ToString>) -> Value {
    value.map_or(Value::NotApplicable, text)
}

/// The settings of a run, with their ModelCIF data type, for
/// `_ma_software_parameter`.
///
/// The command line sets the first eight. The rest are constants of the
/// build that ran. They are in the file because `select` reads the file
/// later, maybe with another version of gdock, and it must use the values
/// that the run used. A `models.cif` writes the values of its run file, so
/// it states the same settings as the run.
fn settings_parameters(s: &Settings) -> Vec<(&'static str, Value, &'static str)> {
    let p = &s.params;
    vec![
        ("seed", text(p.seed), "integer"),
        ("population_size", text(p.population_size), "integer"),
        ("max_generations", text(p.max_generations), "integer"),
        ("w_vdw", text(p.weights.vdw), "float"),
        ("w_elec", text(p.weights.elec), "float"),
        ("w_desolv", text(p.weights.desolv), "float"),
        ("w_air", text(p.weights.air), "float"),
        ("w_clash", text(p.weights.clash), "float"),
        ("convergence_window", text(s.convergence_window), "integer"),
        (
            "hall_of_fame_max_size",
            text(s.hall_of_fame_max_size),
            "integer",
        ),
        ("hall_of_fame_top_k", text(s.hall_of_fame_top_k), "integer"),
        ("uniqueness_rotation", text(s.niche.rotation), "float"),
        ("uniqueness_translation", text(s.niche.translation), "float"),
        ("fcc_cutoff", text(s.clustering.fcc_cutoff), "float"),
        ("fcc_strictness", text(s.clustering.strictness), "float"),
        (
            "contact_distance",
            text(s.clustering.contact_distance),
            "float",
        ),
        (
            "min_cluster_size",
            text(s.clustering.min_cluster_size),
            "integer",
        ),
        ("num_output_models", text(s.num_output_models), "integer"),
    ]
}

impl RunInfo {
    /// The inputs and the settings are in `_ma_data` and
    /// `_ma_software_parameter`. These items have no ModelCIF place.
    fn items(&self) -> [(&'static str, Value); 4] {
        [
            ("restraint_pairs", text(self.restraint_pairs)),
            ("generations_run", text(self.generations_run)),
            ("converged_early", yes_no(self.converged_early)),
            ("debug", yes_no(self.debug)),
        ]
    }
}

/// One of the two models that come before the decoys in `atom_site`: the
/// receptor, and the ligand at its start position. The genes of any
/// individual rebuild a decoy from them, so the file needs no input file to
/// do that.
pub struct InputModel {
    /// The `_gdock_model.kind` value.
    pub kind: &'static str,
    /// The `_ma_model_list.model_type_other_details` value.
    details: &'static str,
    /// The `_ma_data.id` of the dataset of this input.
    data_id: usize,
}

/// The input models, in their `atom_site` sequence. One list, because the
/// atoms, the `_ma_model_list` rows and the `_gdock_model` rows must agree.
pub const INPUTS: [InputModel; 2] = [
    InputModel {
        kind: "input receptor",
        details: "the receptor as it was read, which never moves",
        data_id: RECEPTOR_DATA,
    },
    InputModel {
        kind: "input ligand",
        details: "the ligand at its start position, which the genes move",
        data_id: LIGAND_DATA,
    },
];

/// How many models come before the decoys.
pub const INPUT_MODELS: usize = INPUTS.len();

/// The `atom_site` model number of the decoy at `index` of the decoy list of
/// a run file, where the input models come first. A `models.cif` holds no
/// input model, so its decoys start at 1.
pub fn decoy_model_num(index: usize) -> usize {
    index + FIRST_DECOY_OF_A_RUN
}

/// The model number of the first decoy of a run file.
const FIRST_DECOY_OF_A_RUN: usize = 1 + INPUT_MODELS;

/// The model number of the first decoy of a `models.cif`.
pub const FIRST_MODEL_OF_A_SELECTION: usize = 1;

/// The `_ma_data.id` of the datasets that a model points to. The row order
/// of `_ma_data` has no meaning, so these three come first and their ids are
/// fixed.
const DECOYS_DATA: usize = 1;
const RECEPTOR_DATA: usize = 2;
const LIGAND_DATA: usize = 3;

/// `score_rank` is the rank in the whole Hall of Fame, which the file does
/// not hold, so it cannot come from the scores of the models.
const MODEL_COLUMNS: [&str; 5] = [
    "model_num",
    "kind",
    "generation",
    "individual",
    "score_rank",
];

/// An input model has no individual and no rank, so those items do not apply.
fn input_row(model_num: usize, kind: &str) -> Vec<Value> {
    vec![
        text(model_num),
        kind.into(),
        Value::NotApplicable,
        Value::NotApplicable,
        Value::NotApplicable,
    ]
}

/// The other data of the model is in its `_gdock_individual` row.
fn model_row(model_num: usize, d: &Decoy) -> Vec<Value> {
    vec![
        text(model_num),
        "decoy".into(),
        text(d.entry.generation),
        text(d.entry.individual),
        text(d.score_rank),
    ]
}

const INDIVIDUAL_COLUMNS: [&str; 19] = [
    "generation",
    "individual",
    "alpha",
    "beta",
    "gamma",
    "x",
    "y",
    "z",
    "score",
    "vdw",
    "elec",
    "desolv",
    "air",
    "clash",
    "restraint_penalty",
    "dockq",
    "irmsd",
    "rmsd",
    "fnat",
];

/// Write the individuals. A run has tens of thousands of them, so each row
/// goes straight into `out`, with no `Value` for each field.
fn write_individuals(out: &mut String, individuals: &[Individual]) {
    cif::write_loop_header(out, "gdock_individual", &INDIVIDUAL_COLUMNS);
    for i in individuals {
        let e = &i.entry;
        let g = &e.genes;
        let _ = write!(
            out,
            "{} {} {:.8} {:.8} {:.8} {:.8} {:.8} {:.8} {:.4} {:.4} {:.4} {:.4} {:.4} {:.4} {:.4}",
            e.generation,
            e.individual,
            g[0],
            g[1],
            g[2],
            g[3],
            g[4],
            g[5],
            e.fitness,
            e.vdw,
            e.elec,
            e.desolv,
            e.air,
            e.clash,
            i.restraint_penalty,
        );
        let _ = match &i.metrics {
            Some(m) => writeln!(
                out,
                " {:.4} {:.4} {:.4} {:.4}",
                m.dockq, m.irmsd, m.rmsd, m.fnat
            ),
            // `?`: the run has no reference, so the metric is not known.
            None => writeln!(out, " ? ? ? ?"),
        };
    }
    out.push_str("#\n");
}

/// Give the `output.cif` text. Models 1 and 2 in `atom_site` are the receptor
/// and the start ligand. Model `n` after them is `decoys[n - 3]`.
///
/// `start_ligand` is the ligand with its centre on the centre of the
/// receptor, which is the molecule that the genes move.
pub fn to_cif(
    run: &RunInfo,
    receptor: &Molecule,
    start_ligand: &Molecule,
    decoys: &[Decoy],
    individuals: &[Individual],
) -> String {
    let settings = Settings::of_this_build(run.params.clone());
    let mut out = String::new();
    cif::write_header(&mut out, &modelcif::DICTIONARY);
    modelcif::write_protocol(
        &mut out,
        &settings,
        Some((&run.receptor, &run.ligand)),
        run.restraint_pairs,
        run.reference.as_ref(),
        None,
    );
    cif::write_items(&mut out, "gdock_run", &run.items());
    modelcif::write_models(&mut out, &INPUTS, decoys);
    modelcif::write_clusters(&mut out, FIRST_DECOY_OF_A_RUN, decoys);
    // Each model is two parts, so every model has the same type: the two
    // inputs are each one part and an empty part, and a decoy is the
    // receptor and its docked ligand.
    let nothing: &[crate::structure::Atom] = &[];
    let models = [(&receptor.0[..], nothing), (nothing, &start_ligand.0[..])]
        .into_iter()
        .chain(decoys.iter().map(|d| (&receptor.0[..], &d.ligand.0[..])))
        .map(|(first, second)| first.iter().chain(second));
    cif::write_atoms(&mut out, models);
    modelcif::write_scores(
        &mut out,
        FIRST_DECOY_OF_A_RUN,
        run.reference.is_some(),
        decoys,
    );
    let input_rows = INPUTS
        .iter()
        .enumerate()
        .map(|(i, input)| input_row(i + 1, input.kind));
    let rows: Vec<Vec<Value>> = input_rows
        .chain(
            decoys
                .iter()
                .enumerate()
                .map(|(i, d)| model_row(decoy_model_num(i), d)),
        )
        .collect();
    cif::write_loop(&mut out, "gdock_model", &MODEL_COLUMNS, &rows);
    // A loop with no rows is not valid CIF.
    if !individuals.is_empty() {
        write_individuals(&mut out, individuals);
    }
    out
}

/// Give the `models.cif` text of one selection: the decoys that it picked,
/// numbered from 1, with the criteria that picked them.
///
/// The file holds no input model. It names the run file in `_ma_data`, so a
/// reader goes back to the full trace of the run. `individuals` are the rows
/// of these decoys, so that the pointers of `_gdock_model` name rows that
/// the file holds.
pub fn to_models_cif(
    record: &Record,
    source: &str,
    selection: &Selection,
    decoys: &[Decoy],
    individuals: &[Individual],
) -> String {
    let step = modelcif::SelectionStep { source, selection };
    let with_metrics = decoys.iter().any(|d| d.metrics.is_some());
    let mut out = String::new();
    cif::write_header(&mut out, &modelcif::DICTIONARY);
    modelcif::write_protocol(
        &mut out,
        &record.settings,
        None,
        record.run.restraint_pairs,
        None,
        Some(&step),
    );
    cif::write_items(&mut out, "gdock_run", &record.run.items());
    modelcif::write_models(&mut out, &[], decoys);
    modelcif::write_clusters(&mut out, FIRST_MODEL_OF_A_SELECTION, decoys);
    cif::write_atoms(
        &mut out,
        decoys
            .iter()
            .map(|d| record.receptor.0.iter().chain(&d.ligand.0)),
    );
    modelcif::write_scores(&mut out, FIRST_MODEL_OF_A_SELECTION, with_metrics, decoys);
    let rows: Vec<Vec<Value>> = decoys
        .iter()
        .enumerate()
        .map(|(i, d)| model_row(FIRST_MODEL_OF_A_SELECTION + i, d))
        .collect();
    cif::write_loop(&mut out, "gdock_model", &MODEL_COLUMNS, &rows);
    if !individuals.is_empty() {
        write_individuals(&mut out, individuals);
    }
    out
}

/// The ModelCIF categories (`mmcif_ma.dic`). Three of them are mandatory in
/// a ModelCIF file: `_ma_data`, `_ma_protocol_step` and `_ma_model_list`.
/// The scores in `_ma_qa_metric_global` are copies of the `_gdock_individual`
/// values, so that a ModelCIF reader finds them in the standard place.
mod modelcif {
    use super::{optional, text, Decoy, InputModel, Value, DECOYS_DATA};
    use crate::cif::{self, Dictionary, GDOCK_SOFTWARE_ID};
    use crate::evaluator::Metrics;
    use crate::hall_of_fame::HallOfFameEntry;
    use crate::input::{Input, Reference};
    use crate::record::Settings;
    use crate::runner::Cluster;
    use crate::select::Selection;

    /// ModelCIF, the extension of PDBx for computed models. It also defines
    /// every PDBx item, so the file names only this dictionary.
    pub(super) const DICTIONARY: Dictionary = Dictionary {
        name: "mmcif_ma.dic",
        version: "1.4.9",
        location: "https://mmcif.wwpdb.org/dictionaries/ascii/mmcif_ma.dic",
    };

    const SOFTWARE_GROUP: usize = 1;
    const PARAMETER_GROUP: usize = 1;
    /// The software group and the parameter group of a selection.
    const SELECTION_GROUP: usize = 2;

    /// Give each row an ordinal from 1 in its first column.
    fn numbered(rows: impl IntoIterator<Item = Vec<Value>>) -> Vec<Vec<Value>> {
        rows.into_iter()
            .enumerate()
            .map(|(i, row)| std::iter::once(text(i + 1)).chain(row).collect())
            .collect()
    }

    /// The settings of a selection: its own software group, so that a reader
    /// tells the parameters of the run from the parameters of the selection.
    pub(super) struct SelectionStep<'a> {
        /// The run file that the decoys come from.
        pub source: &'a str,
        pub selection: &'a Selection,
    }

    /// The software, its settings, the datasets and the steps.
    ///
    /// `settings` are the settings of the run, which a `models.cif` takes
    /// from the run file, not from this build. With a `step`, the file is a
    /// selection: it names the run file as its dataset and adds the step
    /// that made it.
    pub(super) fn write_protocol(
        out: &mut String,
        settings: &Settings,
        inputs: Option<(&Input, &Input)>,
        restraint_pairs: usize,
        reference: Option<&Reference>,
        step: Option<&SelectionStep>,
    ) {
        let groups = [Some(SOFTWARE_GROUP), step.map(|_| SELECTION_GROUP)];
        let software = groups
            .into_iter()
            .flatten()
            .map(|group| vec![text(group), text(GDOCK_SOFTWARE_ID), text(group)]);
        cif::write_loop(
            out,
            "ma_software_group",
            &[
                "ordinal_id",
                "group_id",
                "software_id",
                "parameter_group_id",
            ],
            &numbered(software),
        );

        let run_parameters =
            super::settings_parameters(settings)
                .into_iter()
                .map(|(name, value, kind)| {
                    vec![text(PARAMETER_GROUP), name.into(), value, kind.into()]
                });
        let selection_parameters =
            step.into_iter()
                .flat_map(|s| s.selection.parameters())
                .map(|(name, value, kind)| {
                    vec![
                        text(SELECTION_GROUP),
                        name.into(),
                        value.into(),
                        kind.into(),
                    ]
                });
        cif::write_loop(
            out,
            "ma_software_parameter",
            &["parameter_id", "group_id", "name", "value", "data_type"],
            &numbered(run_parameters.chain(selection_parameters)),
        );

        let dataset = |name: String, kind: &str, other: Option<&str>| -> Vec<Value> {
            vec![name.into(), kind.into(), optional(other)]
        };
        // The first three rows get DECOYS_DATA, RECEPTOR_DATA and
        // LIGAND_DATA, in this order, because `numbered` counts from 1.
        let mut data = vec![dataset(
            "docked decoys".to_string(),
            "model coordinates",
            None,
        )];
        match inputs {
            Some((receptor, ligand)) => data.extend([
                dataset(receptor.to_string(), "input structure", None),
                dataset(ligand.to_string(), "input structure", None),
            ]),
            // A selection holds no input model, so it names the run file
            // that holds them instead.
            None => data.push(dataset(
                step.expect("a file without inputs is a selection")
                    .source
                    .to_string(),
                "other",
                Some("the gdock run file that these decoys come from"),
            )),
        }
        if restraint_pairs > 0 {
            data.push(dataset(
                "restraint pairs".to_string(),
                "spatial restraints",
                None,
            ));
        }
        if let Some(reference) = reference {
            data.push(dataset(
                reference.to_string(),
                "other",
                Some("reference complex for the DockQ metrics"),
            ));
        }
        cif::write_loop(
            out,
            "ma_data",
            &["id", "name", "content_type", "content_type_other_details"],
            &numbered(data),
        );

        let docking = (
            "modeling",
            "docking",
            "Genetic algorithm search of rigid-body ligand placements, \
             scored by the gdock energy function"
                .to_string(),
            SOFTWARE_GROUP,
        );
        let mut steps = vec![docking];
        if let Some(step) = step {
            steps.push((
                "model selection",
                "selection",
                step.selection.details(),
                SELECTION_GROUP,
            ));
        }
        let steps = steps
            .into_iter()
            .enumerate()
            .map(|(i, (method, name, details, group))| {
                vec![
                    text(1),
                    text(i + 1),
                    method.into(),
                    name.into(),
                    details.into(),
                    text(group),
                ]
            });
        cif::write_loop(
            out,
            "ma_protocol_step",
            &[
                "ordinal_id",
                "protocol_id",
                "step_id",
                "method_type",
                "step_name",
                "details",
                "software_group_id",
            ],
            &numbered(steps),
        );
    }

    /// One `_ma_model_list` row for each model. Its `ordinal_id` is the
    /// `pdbx_PDB_model_num` of the model in `atom_site`: the two inputs
    /// first, then the decoys.
    pub(super) fn write_models(out: &mut String, inputs: &[InputModel], decoys: &[Decoy]) {
        let rows = inputs
            .iter()
            .map(|input| {
                vec![
                    input.kind.into(),
                    "Other".into(),
                    input.details.into(),
                    text(input.data_id),
                ]
            })
            .chain((1..=decoys.len()).map(|n| {
                vec![
                    format!("decoy {n}").into(),
                    "Other".into(),
                    "docking decoy".into(),
                    text(DECOYS_DATA),
                ]
            }));
        cif::write_loop(
            out,
            "ma_model_list",
            &[
                "ordinal_id",
                "model_name",
                "model_type",
                "model_type_other_details",
                "data_id",
            ],
            &numbered(rows),
        );
    }

    /// One model group for each cluster. The file holds only the centre of
    /// each cluster, so the group has one member, and its details give the
    /// cluster size.
    pub(super) fn write_clusters(out: &mut String, first: usize, decoys: &[Decoy]) {
        let mut centres: Vec<(usize, Cluster)> = decoys
            .iter()
            .enumerate()
            .filter_map(|(i, d)| d.cluster.map(|c| (first + i, c)))
            .collect();
        centres.sort_by_key(|(_, c)| c.rank);
        // A loop with no rows is not valid CIF.
        if centres.is_empty() {
            return;
        }
        let groups: Vec<Vec<Value>> = centres
            .iter()
            .map(|(_, c)| {
                vec![
                    text(c.rank),
                    format!("cluster {}", c.rank).into(),
                    format!(
                        "FCC cluster of {} Hall of Fame decoys, rank {} by the \
                         score of its centre; the file holds the centre only",
                        c.size, c.rank
                    )
                    .into(),
                ]
            })
            .collect();
        cif::write_loop(out, "ma_model_group", &["id", "name", "details"], &groups);
        let links: Vec<Vec<Value>> = centres
            .iter()
            .map(|(model, c)| vec![text(model), text(c.rank)])
            .collect();
        cif::write_loop(
            out,
            "ma_model_group_link",
            &["model_id", "group_id"],
            &links,
        );
        let representatives = centres
            .iter()
            .map(|(model, c)| vec![text(c.rank), text(model), "other selection criteria".into()]);
        cif::write_loop(
            out,
            "ma_model_representative",
            &["id", "model_group_id", "model_id", "selection_criteria"],
            &numbered(representatives),
        );
    }

    /// One global score: its `_ma_qa_metric` row and how to read its value.
    struct Metric<T> {
        name: &'static str,
        description: &'static str,
        kind: &'static str,
        /// The `type_other_details`, when `kind` is `other`.
        other: Option<&'static str>,
        value: fn(&T) -> f64,
    }

    const fn metric<T>(
        name: &'static str,
        description: &'static str,
        kind: &'static str,
        value: fn(&T) -> f64,
    ) -> Metric<T> {
        Metric {
            name,
            description,
            kind,
            other: None,
            value,
        }
    }

    const SCORES: [Metric<HallOfFameEntry>; 6] = [
        metric(
            "score",
            "gdock score: the weighted sum of the energy terms; lower is better",
            "energy",
            |e| e.fitness,
        ),
        metric("vdw", "van der Waals energy", "energy", |e| e.vdw),
        metric("elec", "electrostatic energy", "energy", |e| e.elec),
        metric("desolv", "desolvation energy", "energy", |e| e.desolv),
        metric(
            "air",
            "ambiguous interaction restraint energy",
            "energy",
            |e| e.air,
        ),
        Metric {
            other: Some("count"),
            ..metric(
                "clash",
                "number of atom pairs closer than the sum of their van der Waals radii",
                "other",
                |e| e.clash,
            )
        },
    ];

    /// Only a run with a reference has these.
    const REFERENCE_SCORES: [Metric<Metrics>; 4] = [
        metric(
            "DockQ",
            "DockQ against the reference complex",
            "normalized score",
            |m| m.dockq,
        ),
        metric(
            "iRMSD",
            "interface RMSD against the reference complex",
            "distance",
            |m| m.irmsd,
        ),
        metric(
            "L-RMSD",
            "ligand RMSD against the reference complex",
            "distance",
            |m| m.rmsd,
        ),
        metric(
            "Fnat",
            "fraction of the native contacts against the reference complex",
            "normalized score",
            |m| m.fnat,
        ),
    ];

    fn metric_row<T>(m: &Metric<T>) -> Vec<Value> {
        vec![
            m.name.into(),
            m.description.into(),
            m.kind.into(),
            optional(m.other),
            "global".into(),
            text(SOFTWARE_GROUP),
        ]
    }

    /// The scores of each decoy: `_ma_qa_metric` and `_ma_qa_metric_global`.
    /// A metric value cannot be `?`, so a run without a reference has no
    /// DockQ rows at all.
    pub(super) fn write_scores(
        out: &mut String,
        first: usize,
        with_metrics: bool,
        decoys: &[Decoy],
    ) {
        let reference = if with_metrics {
            &REFERENCE_SCORES[..]
        } else {
            &[]
        };
        let definitions = SCORES
            .iter()
            .map(metric_row)
            .chain(reference.iter().map(metric_row));
        cif::write_loop(
            out,
            "ma_qa_metric",
            &[
                "id",
                "name",
                "description",
                "type",
                "type_other_details",
                "mode",
                "software_group_id",
            ],
            &numbered(definitions),
        );

        if decoys.is_empty() {
            return;
        }
        let values = decoys.iter().enumerate().flat_map(|(n, d)| {
            let scores = SCORES.iter().map(|m| (m.value)(&d.entry));
            let metrics = d.metrics.as_ref().filter(|_| !reference.is_empty());
            let reference_values = metrics
                .into_iter()
                .flat_map(|m| REFERENCE_SCORES.iter().map(move |r| (r.value)(m)));
            let model = first + n;
            scores
                .chain(reference_values)
                .enumerate()
                .map(move |(i, value)| vec![text(model), text(i + 1), format!("{value:.4}").into()])
        });
        cif::write_loop(
            out,
            "ma_qa_metric_global",
            &["ordinal_id", "model_id", "metric_id", "metric_value"],
            &numbered(values),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hall_of_fame::HallOfFame;
    use crate::runner::hof_decoys;
    use crate::select::Selection;
    use crate::structure::read_structure;
    use std::f64::consts::PI;

    fn hall_of_fame() -> HallOfFame {
        let mut hof = HallOfFame::new();
        // The worse decoy first, so that the order of the input is not the
        // order of the score.
        hof.try_add(
            &[PI, PI, PI, 10.0, 10.0, 10.0],
            -50.0,
            1.0,
            2.0,
            3.0,
            4.0,
            0.0,
        );
        hof.try_add(&[0.0; 6], -100.0, 1.0, 2.0, 3.0, 4.0, 0.0);
        hof
    }

    fn run_info() -> RunInfo {
        RunInfo {
            receptor: Input {
                path: "data/2oob.cif.gz".to_string(),
                chain: Some("A".to_string()),
            },
            ligand: Input {
                path: "data/2oob.cif.gz".to_string(),
                chain: Some("B".to_string()),
            },
            reference: None,
            params: DockParams::default(),
            restraint_pairs: 3,
            debug: false,
            generations_run: 42,
            converged_early: true,
        }
    }

    #[test]
    fn hof_decoys_give_each_decoy_one_time_in_the_sequence_of_the_score() {
        let receptor = read_structure("data/2oob.cif.gz", Some("A")).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", Some("B")).unwrap();
        let hof = hall_of_fame();

        // Each decoy is a cluster centre and also one of the best by score.
        let decoys = hof_decoys(hof.entries(), &receptor, &ligand, None);

        assert_eq!(decoys.len(), 2);
        assert_eq!(decoys[0].entry.fitness, -100.0);
        assert_eq!(decoys[0].score_rank, 1);
        assert_eq!(decoys[1].score_rank, 2);
        assert!(decoys.iter().all(|d| d.cluster.is_some()));
        assert!(decoys.iter().all(|d| d.metrics.is_none()));
    }

    /// The x coordinates of one model of `atom_site`, for one chain.
    fn model_x(block: &cif::Block, model_num: usize, chain_id: &str) -> Vec<f64> {
        let atoms = block.category("atom_site").unwrap();
        let model = atoms.column("pdbx_PDB_model_num").unwrap();
        let chain = atoms.column("auth_asym_id").unwrap();
        let x = atoms.column("Cartn_x").unwrap();
        let wanted = model_num.to_string();
        atoms
            .rows()
            .filter(|r| r[model] == Some(wanted.as_str()) && r[chain] == Some(chain_id))
            .map(|r| r[x].unwrap().parse().unwrap())
            .collect()
    }

    #[test]
    fn the_genes_and_the_input_models_in_the_file_rebuild_a_decoy() {
        let receptor = read_structure("data/2oob.cif.gz", Some("A")).unwrap();
        let input = read_structure("data/2oob.cif.gz", Some("B")).unwrap();
        let params = DockParams {
            max_generations: 3,
            population_size: 20,
            ..DockParams::default()
        };
        let run = crate::api::dock(receptor.clone(), input.clone(), &[], &params);
        let decoys = run.decoys();
        let text = run.to_cif(run_info().receptor, run_info().ligand, None, &decoys);
        let blocks = cif::parse(&text).unwrap();
        let block = &blocks[0];

        // The first decoy links to its individual, which has the genes.
        let models = block.category("gdock_model").unwrap();
        let model_row = models.rows().nth(INPUT_MODELS).unwrap();
        let link = |item: &str| model_row[models.column(item).unwrap()];
        assert_eq!(link("kind"), Some("decoy"));
        let individuals = block.category("gdock_individual").unwrap();
        let column = |item: &str| individuals.column(item).unwrap();
        let row = individuals
            .rows()
            .find(|r| {
                r[column("generation")] == link("generation")
                    && r[column("individual")] == link("individual")
            })
            .unwrap();
        let genes = ["alpha", "beta", "gamma", "x", "y", "z"]
            .map(|item| row[column(item)].unwrap().parse::<f64>().unwrap());

        // Model 2 is the start ligand, so the file alone rebuilds the decoy:
        // this test reads no input file after the run.
        let start = crate::utils::position_ligand(&receptor, input);
        let written_start = model_x(block, 2, "B");
        assert_eq!(written_start.len(), start.0.len());
        for (a, b) in written_start.iter().zip(&start.0) {
            assert!((a - b.x).abs() < 1e-3, "{a} != {}", b.x);
        }

        let rebuilt = start.docked(&genes);
        let written = model_x(block, decoy_model_num(0), "B");
        assert_eq!(written.len(), rebuilt.0.len());
        for (a, b) in written.iter().zip(&rebuilt.0) {
            assert!((a - b.x).abs() < 1e-3, "{a} != {}", b.x);
        }

        // Model 1 is the receptor, as it was read.
        let written_receptor = model_x(block, 1, "A");
        assert_eq!(written_receptor.len(), receptor.0.len());
        for (a, b) in written_receptor.iter().zip(&receptor.0) {
            assert!((a - b.x).abs() < 1e-3, "{a} != {}", b.x);
        }
    }

    #[test]
    fn to_cif_writes_the_run_the_models_and_their_rows() {
        let receptor = read_structure("data/2oob.cif.gz", Some("A")).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", Some("B")).unwrap();
        let decoys = hof_decoys(hall_of_fame().entries(), &receptor, &ligand, None);

        let individuals: Vec<Individual> = (0..3)
            .map(|index| Individual {
                entry: HallOfFameEntry {
                    generation: 7,
                    individual: index,
                    fitness: -1.0,
                    ..hall_of_fame().entries()[0].clone()
                },
                restraint_penalty: 0.0,
                metrics: None,
            })
            .collect();

        let start_ligand = crate::utils::position_ligand(&receptor, ligand.clone());
        let text = to_cif(&run_info(), &receptor, &start_ligand, &decoys, &individuals);
        let blocks = cif::parse(&text).unwrap();
        let block = &blocks[0];

        let rows = block.category("gdock_individual").unwrap();
        assert_eq!(rows.row_count(), 3);
        let last = rows.rows().last().unwrap();
        assert_eq!(last[rows.column("generation").unwrap()], Some("7"));
        assert_eq!(last[rows.column("individual").unwrap()], Some("2"));
        assert_eq!(last[rows.column("dockq").unwrap()], None);
        // The largest category comes last.
        assert!(text.find("_gdock_individual.").unwrap() > text.find("_gdock_model.").unwrap());

        let run = block.category("gdock_run").unwrap();
        let row = run.rows().next().unwrap();
        assert_eq!(row[run.column("generations_run").unwrap()], Some("42"));
        assert_eq!(row[run.column("converged_early").unwrap()], Some("yes"));
        // The inputs and the settings are in the ModelCIF categories.
        assert_eq!(run.column("reference"), None);
        assert_eq!(run.column("seed"), None);

        // The two input models, then one model for each decoy.
        let atoms = block.category("atom_site").unwrap();
        let complex = receptor.0.len() + ligand.0.len();
        assert_eq!(atoms.row_count(), complex + 2 * complex);

        let rows = block.category("gdock_model").unwrap();
        assert_eq!(rows.row_count(), INPUT_MODELS + 2);
        let column = |item: &str| rows.column(item).unwrap();
        let first = rows.rows().next().unwrap();
        assert_eq!(first[column("model_num")], Some("1"));
        assert_eq!(first[column("kind")], Some("input receptor"));
        // An input model has no rank.
        assert_eq!(first[column("score_rank")], None);
        let decoy = rows.rows().nth(INPUT_MODELS).unwrap();
        assert_eq!(decoy[column("model_num")], Some("3"));
        assert_eq!(decoy[column("score_rank")], Some("1"));
        // The scores are only in _gdock_individual.
        assert_eq!(rows.column("score"), None);

        // Model 1 is the receptor on its own, and model 3 is a complex.
        assert_eq!(model_x(block, 1, "A").len(), receptor.0.len());
        assert!(model_x(block, 1, "B").is_empty());
        assert_eq!(model_x(block, 2, "B").len(), ligand.0.len());
        assert_eq!(model_x(block, 3, "A").len(), receptor.0.len());
        assert_eq!(model_x(block, 3, "B").len(), ligand.0.len());
    }

    #[test]
    fn the_modelcif_pointers_name_rows_that_exist() {
        let receptor = read_structure("data/2oob.cif.gz", Some("A")).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", Some("B")).unwrap();
        let reference = crate::evaluator::Evaluator::new(receptor.clone(), ligand.clone());
        let decoys = hof_decoys(
            hall_of_fame().entries(),
            &receptor,
            &ligand,
            Some(&reference),
        );
        let run = RunInfo {
            reference: Some(Reference {
                path: "data/2oob.cif.gz".to_string(),
                receptor_chain: "A".to_string(),
                ligand_chain: "B".to_string(),
            }),
            ..run_info()
        };
        let start_ligand = crate::utils::position_ligand(&receptor, ligand.clone());
        let text = to_cif(&run, &receptor, &start_ligand, &decoys, &[]);
        let blocks = cif::parse(&text).unwrap();
        let block = &blocks[0];

        let column = |category: &str, item: &str| -> Vec<String> {
            let c = block.category(category).unwrap();
            let i = c.column(item).unwrap();
            c.rows().map(|r| r[i].unwrap().to_string()).collect()
        };
        let set = |values: Vec<String>| {
            values
                .into_iter()
                .collect::<std::collections::BTreeSet<_>>()
        };

        assert_eq!(column("audit_conform", "dict_name"), ["mmcif_ma.dic"]);
        assert_eq!(
            set(column("atom_site", "pdbx_PDB_model_num")),
            set(column("ma_model_list", "ordinal_id"))
        );
        assert_eq!(
            column("ma_software_group", "software_id"),
            column("software", "pdbx_ordinal")
        );
        assert!(set(column("ma_protocol_step", "software_group_id"))
            .is_subset(&set(column("ma_software_group", "group_id"))));

        // Each model points to its dataset: an input model to the input
        // structure it holds, a decoy to the decoys dataset.
        let data_ids = column("ma_data", "id");
        let kinds = column("ma_data", "content_type");
        let model_data: Vec<String> = column("ma_model_list", "data_id");
        let content_of = |id: &String| {
            let row = data_ids.iter().position(|d| d == id).unwrap();
            kinds[row].clone()
        };
        for id in &model_data[..INPUT_MODELS] {
            assert_eq!(content_of(id), "input structure");
        }
        for id in &model_data[INPUT_MODELS..] {
            assert_eq!(content_of(id), "model coordinates");
        }

        // With a reference: 6 scores and 4 DockQ metrics for each decoy.
        let metric_ids = set(column("ma_qa_metric", "id"));
        assert_eq!(metric_ids.len(), 10);
        let models = set(column("ma_model_list", "ordinal_id"));
        assert_eq!(
            column("ma_qa_metric_global", "metric_value").len(),
            decoys.len() * 10
        );
        assert!(set(column("ma_qa_metric_global", "metric_id")).is_subset(&metric_ids));
        assert!(set(column("ma_qa_metric_global", "model_id")).is_subset(&models));

        // One group for each cluster, with its centre as the representative.
        let clusters = decoys.iter().filter(|d| d.cluster.is_some()).count();
        assert!(clusters > 0);
        let groups = set(column("ma_model_group", "id"));
        assert_eq!(groups.len(), clusters);
        for (category, item) in [
            ("ma_model_group_link", "group_id"),
            ("ma_model_representative", "model_group_id"),
        ] {
            assert_eq!(set(column(category, item)), groups);
        }
        for (category, item) in [
            ("ma_model_group_link", "model_id"),
            ("ma_model_representative", "model_id"),
        ] {
            assert!(set(column(category, item)).is_subset(&models));
        }
    }

    #[test]
    fn a_run_without_a_reference_has_no_dockq_metrics() {
        let receptor = read_structure("data/2oob.cif.gz", Some("A")).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", Some("B")).unwrap();
        let decoys = hof_decoys(hall_of_fame().entries(), &receptor, &ligand, None);
        let start_ligand = crate::utils::position_ligand(&receptor, ligand.clone());
        let text = to_cif(&run_info(), &receptor, &start_ligand, &decoys, &[]);
        let blocks = cif::parse(&text).unwrap();

        let metrics = blocks[0].category("ma_qa_metric").unwrap();
        assert_eq!(metrics.row_count(), 6);
        assert!(!text.contains("DockQ"));
        // No reference dataset either.
        assert!(!text.contains("reference complex"));
    }

    /// A short run, read back as a record, and a selection of its decoys.
    fn selected() -> (crate::record::Record, Selection, Vec<Decoy>) {
        let receptor = read_structure("data/2oob.cif.gz", Some("A")).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", Some("B")).unwrap();
        let params = DockParams {
            max_generations: 3,
            population_size: 20,
            ..DockParams::default()
        };
        let run = crate::api::dock(receptor, ligand, &[(933, 6)], &params);
        let decoys = run.decoys();
        let text = run.to_cif(run_info().receptor, run_info().ligand, None, &decoys);
        let record = crate::record::read(&text, "run.cif").unwrap();
        let selection = Selection {
            top: 3,
            ..Selection::of(&record, crate::select::Criterion::Rank)
        };
        let decoys = crate::select::select(&record, &selection);
        (record, selection, decoys)
    }

    #[test]
    fn a_models_file_holds_the_decoys_and_the_criteria() {
        let (record, selection, decoys) = selected();
        let individuals = crate::select::individuals_of(&record, &decoys);
        let text = to_models_cif(&record, "run.cif", &selection, &decoys, &individuals);
        let blocks = cif::parse(&text).unwrap();
        let block = &blocks[0];

        // The decoys are the models, numbered from 1, with no input model.
        let models = block.category("ma_model_list").unwrap();
        assert_eq!(models.row_count(), decoys.len());
        let names: Vec<&str> = models
            .rows()
            .map(|r| r[models.column("model_name").unwrap()].unwrap())
            .collect();
        assert_eq!(names[0], "decoy 1");
        assert!(!text.contains("input receptor"));
        let rows = block.category("gdock_model").unwrap();
        let first = rows.rows().next().unwrap();
        assert_eq!(first[rows.column("model_num").unwrap()], Some("1"));
        assert_eq!(first[rows.column("kind").unwrap()], Some("decoy"));

        // Each model is a complex of both chains.
        for model in 1..=decoys.len() {
            assert_eq!(model_x(block, model, "A").len(), record.receptor.0.len());
            assert_eq!(
                model_x(block, model, "B").len(),
                record.start_ligand.0.len()
            );
        }

        // The run file is the dataset that the decoys come from.
        let data = block.category("ma_data").unwrap();
        let names: Vec<&str> = data
            .rows()
            .map(|r| r[data.column("name").unwrap()].unwrap())
            .collect();
        assert!(names.contains(&"run.cif"), "{names:?}");

        // The settings of the run, then the criteria of the selection.
        let parameters = block.category("ma_software_parameter").unwrap();
        let group = parameters.column("group_id").unwrap();
        let name = parameters.column("name").unwrap();
        let of_group = |wanted: &str| -> Vec<&str> {
            parameters
                .rows()
                .filter(|r| r[group] == Some(wanted))
                .map(|r| r[name].unwrap())
                .collect()
        };
        assert!(of_group("1").contains(&"seed"));
        assert_eq!(of_group("2")[0], "criterion");
        let steps = block.category("ma_protocol_step").unwrap();
        assert_eq!(steps.row_count(), 2);
        let selection_step = steps.rows().nth(1).unwrap();
        assert_eq!(
            selection_step[steps.column("method_type").unwrap()],
            Some("model selection")
        );
        assert_eq!(
            selection_step[steps.column("software_group_id").unwrap()],
            Some("2")
        );
        assert!(text.contains(&selection.details()));

        // Each model points to an individual row that the file holds.
        let individuals = block.category("gdock_individual").unwrap();
        assert_eq!(individuals.row_count(), decoys.len());
        let column = |item: &str| individuals.column(item).unwrap();
        for row in rows.rows() {
            let link = |item: &str| row[rows.column(item).unwrap()];
            assert!(individuals.rows().any(|i| {
                i[column("generation")] == link("generation")
                    && i[column("individual")] == link("individual")
            }));
        }
    }
}
