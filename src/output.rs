//! The `output.cif` file: the result of one docking run in one mmCIF file.
//!
//! The file has these categories:
//!
//! - `_gdock_run`: the settings and the result of the run, in one row.
//! - `atom_site`: one model for each output decoy. Each model is the receptor
//!   and the docked ligand. `pdbx_PDB_model_num` is the model number.
//! - `_gdock_model`: one row for each model: the ranks and the cluster.
//!   `generation` and `individual` link it to its `_gdock_individual` row,
//!   which has the genes and the scores.
//! - `_gdock_individual`: each individual of each generation, with its genes
//!   and scores. It is the last category, because it is the largest.
//!
//! The genes rebuild a decoy from the inputs: center the ligand on the
//! receptor (`utils::position_ligand`), rotate it by `alpha`, `beta`,
//! `gamma` around its center, then move it by `x`, `y`, `z`.
//!
//! A query tool such as DuckDB can then join the files of many runs.

use std::fmt::Write;

use crate::api::DockParams;
use crate::cif::{self, Value};
use crate::evaluator::Metrics;
use crate::hall_of_fame::HallOfFameEntry;
use crate::input::{Input, Reference};
use crate::population::Population;
use crate::runner::Decoy;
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

impl RunInfo {
    fn items(&self) -> Vec<(&'static str, Value)> {
        let p = &self.params;
        let reference = self.reference.as_ref();
        vec![
            ("version", text(env!("CARGO_PKG_VERSION"))),
            ("receptor", text(&self.receptor.path)),
            ("receptor_chain", optional(self.receptor.chain.as_ref())),
            ("ligand", text(&self.ligand.path)),
            ("ligand_chain", optional(self.ligand.chain.as_ref())),
            ("reference", optional(reference.map(|r| &r.path))),
            (
                "reference_receptor_chain",
                optional(reference.map(|r| &r.receptor_chain)),
            ),
            (
                "reference_ligand_chain",
                optional(reference.map(|r| &r.ligand_chain)),
            ),
            ("restraint_pairs", text(self.restraint_pairs)),
            ("seed", text(p.seed)),
            ("population_size", text(p.population_size)),
            ("max_generations", text(p.max_generations)),
            ("generations_run", text(self.generations_run)),
            ("converged_early", yes_no(self.converged_early)),
            ("debug", yes_no(self.debug)),
            ("w_vdw", text(p.weights.vdw)),
            ("w_elec", text(p.weights.elec)),
            ("w_desolv", text(p.weights.desolv)),
            ("w_air", text(p.weights.air)),
            ("w_clash", text(p.weights.clash)),
        ]
    }
}

const MODEL_COLUMNS: [&str; 6] = [
    "model_num",
    "generation",
    "individual",
    "score_rank",
    "cluster_rank",
    "cluster_size",
];

/// The other data of the model is in its `_gdock_individual` row.
fn model_row(model_num: usize, d: &Decoy) -> Vec<Value> {
    vec![
        text(model_num),
        text(d.entry.generation),
        text(d.entry.individual),
        text(d.score_rank),
        optional(d.cluster.map(|c| c.rank)),
        optional(d.cluster.map(|c| c.size)),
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

/// Give the `output.cif` text. Model `n` in `atom_site` is `decoys[n - 1]`.
pub fn to_cif(
    run: &RunInfo,
    receptor: &Molecule,
    decoys: &[Decoy],
    individuals: &[Individual],
) -> String {
    let mut out = String::new();
    cif::data_block(&mut out, "gdock");
    cif::write_items(&mut out, "gdock_run", &run.items());
    cif::write_atom_site(
        &mut out,
        decoys.iter().map(|d| receptor.0.iter().chain(&d.ligand.0)),
    );
    let rows: Vec<Vec<Value>> = decoys
        .iter()
        .enumerate()
        .map(|(i, d)| model_row(i + 1, d))
        .collect();
    cif::write_loop(&mut out, "gdock_model", &MODEL_COLUMNS, &rows);
    // A loop with no rows is not valid CIF.
    if !individuals.is_empty() {
        write_individuals(&mut out, individuals);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hall_of_fame::HallOfFame;
    use crate::runner::hof_decoys;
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
                path: "data/2oob.cif".to_string(),
                chain: Some("A".to_string()),
            },
            ligand: Input {
                path: "data/2oob.cif".to_string(),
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
        let receptor = read_structure("data/2oob.cif", Some("A")).unwrap();
        let ligand = read_structure("data/2oob.cif", Some("B")).unwrap();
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

    #[test]
    fn the_genes_in_the_file_rebuild_the_model() {
        let receptor = read_structure("data/2oob.cif", Some("A")).unwrap();
        let input = read_structure("data/2oob.cif", Some("B")).unwrap();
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

        // Model 2 links to its individual, which has the genes.
        let models = block.category("gdock_model").unwrap();
        let model_row = models.rows().nth(1).unwrap();
        let link = |item: &str| model_row[models.column(item).unwrap()];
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
        let rebuilt = crate::utils::position_ligand(&receptor, input).docked(&genes);

        // The atoms of model 2 in atom_site, after the receptor atoms.
        let atoms = block.category("atom_site").unwrap();
        let model = atoms.column("pdbx_PDB_model_num").unwrap();
        let chain = atoms.column("auth_asym_id").unwrap();
        let x = atoms.column("Cartn_x").unwrap();
        let written: Vec<f64> = atoms
            .rows()
            .filter(|r| r[model] == Some("2") && r[chain] == Some("B"))
            .map(|r| r[x].unwrap().parse().unwrap())
            .collect();

        assert_eq!(written.len(), rebuilt.0.len());
        for (a, b) in written.iter().zip(&rebuilt.0) {
            assert!((a - b.x).abs() < 1e-3, "{a} != {}", b.x);
        }
    }

    #[test]
    fn to_cif_writes_the_run_the_models_and_their_rows() {
        let receptor = read_structure("data/2oob.cif", Some("A")).unwrap();
        let ligand = read_structure("data/2oob.cif", Some("B")).unwrap();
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

        let text = to_cif(&run_info(), &receptor, &decoys, &individuals);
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
        assert_eq!(row[run.column("reference").unwrap()], None);

        let atoms = block.category("atom_site").unwrap();
        assert_eq!(atoms.row_count(), 2 * (receptor.0.len() + ligand.0.len()));

        let rows = block.category("gdock_model").unwrap();
        assert_eq!(rows.row_count(), 2);
        let first = rows.rows().next().unwrap();
        assert_eq!(first[rows.column("model_num").unwrap()], Some("1"));
        assert_eq!(first[rows.column("score_rank").unwrap()], Some("1"));
        // The scores are only in _gdock_individual.
        assert_eq!(rows.column("score"), None);

        // Model 1 is the complex: both chains are in it.
        for chain in ["A", "B"] {
            cif::read_molecule(&text, "output.cif", Some(chain)).unwrap();
        }
    }
}
