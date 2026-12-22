//! The two mmCIF files that gdock writes: the run file, and `models.cif`.
//!
//! `run` writes the run file: the trace of one docking run, with no decoy.
//! Each `select` reads it and writes a `models.cif`: the decoys of one
//! selection, with the criteria that chose them. Both follow ModelCIF
//! (`mmcif_ma.dic`), the PDBx extension for computed models.
//!
//! Categories of both files:
//!
//! - `_entry`, `_audit_conform`, `_software`: the header (`cif::write_header`).
//! - `_ma_software_group`, `_ma_software_parameter`, `_ma_data`,
//!   `_ma_protocol_step`: the software, its settings, the datasets and the
//!   steps. A `models.cif` has a second group and a second step, for the
//!   criteria of the selection.
//! - `_gdock_run`: the result of the run that ModelCIF has no place for, in
//!   one row.
//! - `_ma_model_list`: one row for each model in `atom_site`.
//! - `atom_site`: the models. `pdbx_PDB_model_num` is the model number.
//! - `_atom_type`, `_chem_comp`, `_entity`, `_struct_asym`: the parents of
//!   the `atom_site` items, derived from the atoms (`cif::write_atoms`).
//! - `_gdock_model`: one row for each model. `kind` tells an input from a
//!   decoy. For a decoy, `generation` and `individual` link it to its
//!   `_gdock_individual` row, which has the genes and the scores.
//! - `_gdock_individual`: the individuals. It is the last category, because
//!   it is the largest.
//!
//! The run file holds two models: model 1 is the receptor, and model 2 is the
//! ligand at its start position. It holds every individual of every
//! generation, and no score of a model, because it selects none.
//!
//! A `models.cif` holds one model for each decoy of the selection, each the
//! receptor and the docked ligand, and one `_gdock_individual` row for each.
//! It also has:
//!
//! - `_ma_model_group`, `_ma_model_group_link`, `_ma_model_representative`:
//!   one group for each cluster, with its centre as the representative.
//! - `_ma_qa_metric`, `_ma_qa_metric_global`: the scores of each model.
//!
//! The genes rebuild a decoy from model 2 of the run file: rotate it by
//! `alpha`, `beta`, `gamma` around its center, then move it by `x`, `y`, `z`.
//! Model 2 is already centered on the receptor (`utils::position_ligand`), so
//! the run file needs no input file to rebuild any individual of the run.
//!
//! A query tool can then join the files of many runs.

use std::fmt::Write;

use crate::api::DockParams;
use crate::cif::{self, Value};
use crate::evaluator::Metrics;
use crate::hall_of_fame::HallOfFameEntry;
use crate::input::{Input, Reference};
use crate::population::Population;
use crate::record::{Record, RunSummary, Settings};
use crate::runner::Decoy;
use crate::select::Selection;
use crate::structure::Molecule;

/// The inputs, the settings and the result of a run.
#[derive(Debug)]
pub struct RunInfo {
    pub receptor: Input,
    pub ligand: Input,
    pub reference: Option<Reference>,
    pub params: DockParams,
    /// The `_gdock_run` row. [`crate::record`] reads it back.
    pub run: RunSummary,
}

/// One individual of one generation, for `_gdock_individual`.
#[derive(Debug, Clone)]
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

pub(crate) fn text(value: impl ToString) -> Value {
    Value::Text(value.to_string())
}

pub(crate) fn yes_no(value: bool) -> Value {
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

/// One of the two models that come before the decoys in `atom_site`: the
/// receptor, and the ligand at its start position. The genes of any
/// individual rebuild a decoy from them, so the file needs no input file to
/// do that.
struct InputModel {
    /// The `_gdock_model.kind` value.
    kind: &'static str,
    /// The `_ma_model_list.model_type_other_details` value.
    details: &'static str,
    /// The `_ma_data.id` of the dataset of this input.
    data_id: usize,
}

/// The input models, in their `atom_site` sequence. One list, because the
/// atoms, the `_ma_model_list` rows and the `_gdock_model` rows must agree.
const INPUTS: [InputModel; 2] = [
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

/// How many models a run file holds.
pub const INPUT_MODELS: usize = INPUTS.len();

/// The `_ma_data.id` of the datasets that a model points to. The row order
/// of `_ma_data` has no meaning, so the rows that a model names come first.
/// A run file and a `models.cif` hold different datasets, so each of these
/// is for one of the two files only.
const RECEPTOR_DATA: usize = 1;
const LIGAND_DATA: usize = 2;
const DECOYS_DATA: usize = 1;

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

/// About how many bytes one `_gdock_individual` row takes, to size the
/// output buffer: 19 fields, most of them a signed number of 4 or 8 decimals.
const INDIVIDUAL_ROW_BYTES: usize = 176;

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

/// Give the run file text: the trace of the run, and the two models that
/// rebuild any decoy of it. Model 1 in `atom_site` is the receptor and model
/// 2 is the start ligand. `gdock select` reads this file and writes the
/// decoys.
///
/// `start_ligand` is the ligand with its centre on the centre of the
/// receptor, which is the molecule that the genes move.
pub fn to_cif(
    run: &RunInfo,
    receptor: &Molecule,
    start_ligand: &Molecule,
    individuals: &[Individual],
) -> String {
    let settings = Settings::of_this_build(run.params.clone());
    // A run holds tens of thousands of individuals, so the buffer starts
    // large enough to hold their rows without growing step by step.
    let mut out = String::with_capacity(individuals.len() * INDIVIDUAL_ROW_BYTES + 64 * 1024);
    cif::write_header(&mut out, &modelcif::DICTIONARY);
    modelcif::write_protocol(
        &mut out,
        &settings,
        run.run.restraint_pairs,
        &modelcif::Protocol::Run {
            receptor: &run.receptor,
            ligand: &run.ligand,
            reference: run.reference.as_ref(),
        },
    );
    cif::write_items(&mut out, "gdock_run", &run.run.items());
    modelcif::write_input_models(&mut out);
    // Each input is one molecule, so each is one model of `atom_site`.
    cif::write_atoms(&mut out, [&receptor.0, &start_ligand.0]);
    let rows: Vec<Vec<Value>> = INPUTS
        .iter()
        .enumerate()
        .map(|(i, input)| input_row(i + 1, input.kind))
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
    let protocol = modelcif::Protocol::Selection(modelcif::SelectionStep { source, selection });
    let mut out = String::new();
    cif::write_header(&mut out, &modelcif::DICTIONARY);
    modelcif::write_protocol(
        &mut out,
        &record.settings,
        record.run.restraint_pairs,
        &protocol,
    );
    cif::write_items(&mut out, "gdock_run", &record.run.items());
    modelcif::write_decoy_models(&mut out, decoys);
    modelcif::write_clusters(&mut out, decoys);
    cif::write_atoms(
        &mut out,
        decoys
            .iter()
            .map(|d| record.receptor.0.iter().chain(&d.ligand.0)),
    );
    modelcif::write_scores(&mut out, decoys);
    let rows: Vec<Vec<Value>> = decoys
        .iter()
        .enumerate()
        .map(|(i, d)| model_row(i + 1, d))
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
    use super::{optional, text, Decoy, Value, DECOYS_DATA};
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

    /// Which of the two files is being written. The two hold different
    /// datasets and a different number of steps, so the protocol states
    /// which one it is instead of leaving a reader to work it out.
    pub(super) enum Protocol<'a> {
        /// A run file: it holds the two inputs and no decoy.
        Run {
            receptor: &'a Input,
            ligand: &'a Input,
            /// The reference complex of the DockQ metrics, if the run has one.
            reference: Option<&'a Reference>,
        },
        /// A `models.cif`: it holds the decoys, and names the run file.
        Selection(SelectionStep<'a>),
    }

    /// The software, its settings, the datasets and the steps.
    ///
    /// `settings` are the settings of the run, which a `models.cif` takes
    /// from the run file, not from this build. A selection names the run
    /// file as its dataset and adds the step that made it.
    pub(super) fn write_protocol(
        out: &mut String,
        settings: &Settings,
        restraint_pairs: usize,
        protocol: &Protocol,
    ) {
        let step = match protocol {
            Protocol::Run { .. } => None,
            Protocol::Selection(step) => Some(step),
        };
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
        // The models of the file point at the first rows, so these come
        // first: `numbered` counts from 1.
        let mut data = Vec::new();
        let mut reference = None;
        match protocol {
            // A run file holds the two inputs and no decoy.
            Protocol::Run {
                receptor,
                ligand,
                reference: of_the_run,
            } => {
                reference = *of_the_run;
                data.extend([
                    dataset(receptor.to_string(), "input structure", None),
                    dataset(ligand.to_string(), "input structure", None),
                ]);
            }
            // A selection holds the decoys, and names the run file that it
            // read the inputs and the genes from.
            Protocol::Selection(step) => data.extend([
                dataset("docked decoys".to_string(), "model coordinates", None),
                dataset(
                    step.source.to_string(),
                    "other",
                    Some("the gdock run file that these decoys come from"),
                ),
            ]),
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

    const MODEL_LIST_COLUMNS: [&str; 5] = [
        "ordinal_id",
        "model_name",
        "model_type",
        "model_type_other_details",
        "data_id",
    ];

    /// The `_ma_model_list` rows of a run file: one for each input model. The
    /// `ordinal_id` is the `pdbx_PDB_model_num` of the model in `atom_site`.
    pub(super) fn write_input_models(out: &mut String) {
        let rows = super::INPUTS.iter().map(|input| {
            vec![
                input.kind.into(),
                "Other".into(),
                input.details.into(),
                text(input.data_id),
            ]
        });
        cif::write_loop(out, "ma_model_list", &MODEL_LIST_COLUMNS, &numbered(rows));
    }

    /// The `_ma_model_list` rows of a `models.cif`: one for each decoy.
    pub(super) fn write_decoy_models(out: &mut String, decoys: &[Decoy]) {
        let rows = (1..=decoys.len()).map(|n| {
            vec![
                format!("decoy {n}").into(),
                "Other".into(),
                "docking decoy".into(),
                text(DECOYS_DATA),
            ]
        });
        cif::write_loop(out, "ma_model_list", &MODEL_LIST_COLUMNS, &numbered(rows));
    }

    /// One model group for each cluster. The file holds only the centre of
    /// each cluster, so the group has one member, and its details give the
    /// cluster size.
    pub(super) fn write_clusters(out: &mut String, decoys: &[Decoy]) {
        let mut centres: Vec<(usize, Cluster)> = decoys
            .iter()
            .enumerate()
            .filter_map(|(i, d)| d.cluster.map(|c| (i + 1, c)))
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
    pub(super) fn write_scores(out: &mut String, decoys: &[Decoy]) {
        let reference = if decoys.iter().any(|d| d.metrics.is_some()) {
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
            let model = n + 1;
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
            run: RunSummary {
                restraint_pairs: 3,
                generations_run: 42,
                converged_early: true,
                debug: false,
            },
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
    fn the_input_models_of_the_file_are_the_inputs_of_the_run() {
        let receptor = read_structure("data/2oob.cif.gz", Some("A")).unwrap();
        let input = read_structure("data/2oob.cif.gz", Some("B")).unwrap();
        let params = DockParams {
            max_generations: 3,
            population_size: 20,
            ..DockParams::default()
        };
        let run = crate::api::dock(receptor.clone(), input.clone(), &[], &params);
        let text = run.to_cif(run_info().receptor, run_info().ligand, None);
        let blocks = cif::parse(&text).unwrap();
        let block = &blocks[0];

        // Model 1 is the receptor, as it was read.
        let written_receptor = model_x(block, 1, "A");
        assert_eq!(written_receptor.len(), receptor.0.len());
        for (a, b) in written_receptor.iter().zip(&receptor.0) {
            assert!((a - b.x).abs() < 1e-3, "{a} != {}", b.x);
        }

        // Model 2 is the ligand at its start position, which the genes move.
        let start = crate::utils::position_ligand(&receptor, input);
        let written_start = model_x(block, 2, "B");
        assert_eq!(written_start.len(), start.0.len());
        for (a, b) in written_start.iter().zip(&start.0) {
            assert!((a - b.x).abs() < 1e-3, "{a} != {}", b.x);
        }
    }

    #[test]
    fn to_cif_writes_the_run_the_inputs_and_their_rows() {
        let receptor = read_structure("data/2oob.cif.gz", Some("A")).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", Some("B")).unwrap();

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
        let text = to_cif(&run_info(), &receptor, &start_ligand, &individuals);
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

        // The two input models, and no decoy.
        let atoms = block.category("atom_site").unwrap();
        assert_eq!(atoms.row_count(), receptor.0.len() + ligand.0.len());
        let rows = block.category("gdock_model").unwrap();
        assert_eq!(rows.row_count(), INPUT_MODELS);
        let column = |item: &str| rows.column(item).unwrap();
        let first = rows.rows().next().unwrap();
        assert_eq!(first[column("model_num")], Some("1"));
        assert_eq!(first[column("kind")], Some("input receptor"));
        // An input model has no rank.
        assert_eq!(first[column("score_rank")], None);
        assert_eq!(
            rows.rows().nth(1).unwrap()[column("kind")],
            Some("input ligand")
        );
        // The scores are only in _gdock_individual.
        assert_eq!(rows.column("score"), None);

        // A run file scores no model, so it has no quality metric.
        assert!(block.category("ma_qa_metric").is_none());
        assert!(block.category("ma_model_group").is_none());

        // Each input model points at the dataset of its input file.
        let data = block.category("ma_data").unwrap();
        let ids: Vec<&str> = data
            .rows()
            .map(|r| r[data.column("id").unwrap()].unwrap())
            .collect();
        let models = block.category("ma_model_list").unwrap();
        for row in models.rows() {
            let id = row[models.column("data_id").unwrap()].unwrap();
            let at = ids.iter().position(|d| *d == id).unwrap();
            let kind = data.rows().nth(at).unwrap()[data.column("content_type").unwrap()];
            assert_eq!(kind, Some("input structure"));
        }

        // Each input model holds one molecule.
        assert_eq!(model_x(block, 1, "A").len(), receptor.0.len());
        assert!(model_x(block, 1, "B").is_empty());
        assert_eq!(model_x(block, 2, "B").len(), ligand.0.len());
        assert!(model_x(block, 2, "A").is_empty());
    }

    #[test]
    fn the_modelcif_pointers_name_rows_that_exist() {
        let (record, selection, decoys) = selected(crate::select::Criterion::Cluster, true);
        assert!(!decoys.is_empty(), "the pool gives no cluster");
        let individuals = crate::select::individuals_of(&record, &decoys);
        let text = to_models_cif(&record, "run.cif", &selection, &decoys, &individuals);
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
        assert!(set(column("ma_software_group", "software_id"))
            .is_subset(&set(column("software", "pdbx_ordinal"))));
        assert!(set(column("ma_protocol_step", "software_group_id"))
            .is_subset(&set(column("ma_software_group", "group_id"))));
        assert!(set(column("ma_software_parameter", "group_id"))
            .is_subset(&set(column("ma_software_group", "parameter_group_id"))));

        // Each model points to the decoys dataset.
        let data_ids = column("ma_data", "id");
        let kinds = column("ma_data", "content_type");
        for id in column("ma_model_list", "data_id") {
            let row = data_ids.iter().position(|d| *d == id).unwrap();
            assert_eq!(kinds[row], "model coordinates");
        }

        // With a reference: 6 scores and 4 DockQ metrics for each model.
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
        let groups = set(column("ma_model_group", "id"));
        assert_eq!(groups.len(), decoys.len());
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
    fn a_selection_without_a_reference_has_no_dockq_metrics() {
        let (record, selection, decoys) = selected(crate::select::Criterion::Rank, false);
        let individuals = crate::select::individuals_of(&record, &decoys);
        let text = to_models_cif(&record, "run.cif", &selection, &decoys, &individuals);
        let blocks = cif::parse(&text).unwrap();

        let metrics = blocks[0].category("ma_qa_metric").unwrap();
        assert_eq!(metrics.row_count(), 6);
        assert!(!text.contains("DockQ"));
    }

    /// A short run, read back as a record, and a selection of its decoys.
    /// With a reference, each individual carries its DockQ metrics.
    fn selected(
        criterion: crate::select::Criterion,
        with_reference: bool,
    ) -> (crate::record::Record, Selection, Vec<Decoy>) {
        let receptor = read_structure("data/2oob.cif.gz", Some("A")).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", Some("B")).unwrap();
        let reference = with_reference
            .then(|| crate::evaluator::Evaluator::new(receptor.clone(), ligand.clone()));
        let params = DockParams {
            max_generations: if criterion == crate::select::Criterion::Cluster {
                12
            } else {
                3
            },
            population_size: 30,
            ..DockParams::default()
        };
        let run = crate::api::dock_with(
            receptor,
            ligand,
            &[(933, 6)],
            &params,
            reference,
            false,
            |_, _, _| {},
        );
        let text = run.to_cif(run_info().receptor, run_info().ligand, None);
        let record = crate::record::read(&text, "run.cif").unwrap();
        let mut selection = Selection {
            top: 3,
            ..Selection::of(&record, criterion)
        };
        // A short run gives decoys that share few contacts.
        selection.pool = 60;
        selection.clustering.fcc_cutoff = 0.1;
        selection.clustering.min_cluster_size = 2;
        let decoys = crate::select::select(&record, &selection);
        (record, selection, decoys)
    }

    #[test]
    fn a_models_file_holds_the_decoys_and_the_criteria() {
        let (record, selection, decoys) = selected(crate::select::Criterion::Rank, false);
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
