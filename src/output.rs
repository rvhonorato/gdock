//! The `output.cif` file: the result of one docking run in one mmCIF file.
//!
//! The file has these categories:
//!
//! - `_gdock_run`: the settings and the result of the run, in one row.
//! - `atom_site`: one model for each output decoy. Each model is the receptor
//!   and the docked ligand. `pdbx_PDB_model_num` is the model number.
//! - `_gdock_model`: one row for each model, with the scores, the ranks and
//!   the genes. `generation` and `individual` link it to its
//!   `_gdock_individual` row.
//! - `_gdock_individual`: each individual of each generation, with its genes
//!   and scores. It is the last category, because it is the largest.
//!
//! The genes rebuild a decoy from the inputs: center the ligand on the
//! receptor (`utils::position_ligand`), rotate it by `alpha`, `beta`,
//! `gamma` around its center, then move it by `x`, `y`, `z`.
//!
//! A query tool such as DuckDB can then join the files of many runs.

use std::collections::HashMap;
use std::fmt::Write;

use crate::api::DockParams;
use crate::cif::{self, Value};
use crate::evaluator::{Evaluator, Metrics};
use crate::hall_of_fame::HallOfFameEntry;
use crate::input::{Input, Reference};
use crate::population::Population;
use crate::runner::select_models;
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

/// The cluster of a decoy that is a cluster centre.
#[derive(Debug, Clone, Copy)]
pub struct Cluster {
    /// From 1, best score first.
    pub rank: usize,
    pub size: usize,
}

/// One output decoy.
#[derive(Debug)]
pub struct Decoy {
    /// The genes, the score and the energy terms.
    pub entry: HallOfFameEntry,
    /// The ligand in its docked position.
    pub ligand: Molecule,
    /// The rank by score in the Hall of Fame, from 1.
    pub score_rank: usize,
    pub cluster: Option<Cluster>,
    /// The DockQ metrics, if the run has a reference.
    pub metrics: Option<Metrics>,
}

/// One individual of one generation, for `_gdock_individual`.
#[derive(Debug)]
pub struct Individual {
    pub generation: u64,
    /// The index in the population.
    pub index: usize,
    pub genes: [f64; 6],
    pub fitness: f64,
    pub vdw: f64,
    pub elec: f64,
    pub desolv: f64,
    pub air: f64,
    pub clash: f64,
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
            generation,
            index,
            genes: [
                c.genes[0], c.genes[1], c.genes[2], c.genes[3], c.genes[4], c.genes[5],
            ],
            fitness: c.fitness,
            vdw: c.vdw,
            elec: c.elec,
            desolv: c.desolv,
            air: c.air,
            clash: c.clash,
            restraint_penalty: c.restraint_penalty,
            metrics: metrics.as_mut().and_then(Iterator::next),
        })
}

/// Select the decoys from the Hall of Fame: the cluster centres and the best
/// decoys by score. The decoys are in the sequence of their score.
pub fn hof_decoys(
    entries: &[HallOfFameEntry],
    receptor: &Molecule,
    ligand: &Molecule,
    eval: Option<&Evaluator>,
) -> Vec<Decoy> {
    let selected = select_models(entries, receptor, ligand);
    let clusters: HashMap<usize, Cluster> = selected
        .clustered
        .iter()
        .enumerate()
        .map(|(i, &(idx, size))| (idx, Cluster { rank: i + 1, size }))
        .collect();

    // A cluster centre can be far down the score order, so rank all entries.
    let mut order: Vec<usize> = (0..entries.len()).collect();
    order.sort_by(|&a, &b| entries[a].fitness.total_cmp(&entries[b].fitness));

    order
        .into_iter()
        .enumerate()
        .filter(|(_, idx)| clusters.contains_key(idx) || selected.ranked.contains(idx))
        .map(|(rank, idx)| {
            let entry = entries[idx].clone();
            let ligand = ligand.docked(&entry.genes);
            Decoy {
                metrics: eval.map(|e| e.calc_metrics(&ligand)),
                ligand,
                score_rank: rank + 1,
                cluster: clusters.get(&idx).copied(),
                entry,
            }
        })
        .collect()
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

fn real(value: f64) -> Value {
    text(format!("{value:.4}"))
}

/// A gene needs more digits than a score: a small error in an angle moves
/// the atoms far from the axis.
fn gene(value: f64) -> Value {
    text(format!("{value:.8}"))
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

const MODEL_COLUMNS: [&str; 22] = [
    "model_num",
    "generation",
    "individual",
    "score_rank",
    "cluster_rank",
    "cluster_size",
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
    "dockq",
    "irmsd",
    "rmsd",
    "fnat",
];

fn model_row(model_num: usize, d: &Decoy) -> Vec<Value> {
    // `?`: the run has no reference, so the metric is not known.
    let metric = |f: fn(&Metrics) -> f64| d.metrics.as_ref().map_or(Value::Unknown, |x| real(f(x)));
    let e = &d.entry;
    vec![
        text(model_num),
        text(e.generation),
        text(e.individual),
        text(d.score_rank),
        optional(d.cluster.map(|c| c.rank)),
        optional(d.cluster.map(|c| c.size)),
        gene(e.genes[0]),
        gene(e.genes[1]),
        gene(e.genes[2]),
        gene(e.genes[3]),
        gene(e.genes[4]),
        gene(e.genes[5]),
        real(e.fitness),
        real(e.vdw),
        real(e.elec),
        real(e.desolv),
        real(e.air),
        real(e.clash),
        metric(|x| x.dockq),
        metric(|x| x.irmsd),
        metric(|x| x.rmsd),
        metric(|x| x.fnat),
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
        let g = &i.genes;
        let _ = write!(
            out,
            "{} {} {:.8} {:.8} {:.8} {:.8} {:.8} {:.8} {:.4} {:.4} {:.4} {:.4} {:.4} {:.4} {:.4}",
            i.generation,
            i.index,
            g[0],
            g[1],
            g[2],
            g[3],
            g[4],
            g[5],
            i.fitness,
            i.vdw,
            i.elec,
            i.desolv,
            i.air,
            i.clash,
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
    use crate::structure::{read_structure, read_structure_from_str};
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
        let start = crate::utils::position_ligand(&receptor, input.clone());
        let decoys = hof_decoys(hall_of_fame().entries(), &receptor, &start, None);
        let text = to_cif(&run_info(), &receptor, &decoys, &[]);

        // Rebuild model 2 from the input and the genes in the file.
        let blocks = cif::parse(&text).unwrap();
        let rows = blocks[0].category("gdock_model").unwrap();
        let row = rows.rows().nth(1).unwrap();
        let gene =
            |item: &str| -> f64 { row[rows.column(item).unwrap()].unwrap().parse().unwrap() };
        let rebuilt = crate::utils::position_ligand(&receptor, input)
            .rotate(gene("alpha"), gene("beta"), gene("gamma"))
            .displace(gene("x"), gene("y"), gene("z"));

        // The atoms of model 2 in atom_site, after the receptor atoms.
        let atoms = blocks[0].category("atom_site").unwrap();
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
                generation: 7,
                index,
                genes: [0.0; 6],
                fitness: -1.0,
                vdw: 0.0,
                elec: 0.0,
                desolv: 0.0,
                air: 0.0,
                clash: 0.0,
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
        let num = rows.column("model_num").unwrap();
        let dockq = rows.column("dockq").unwrap();
        let first = rows.rows().next().unwrap();
        assert_eq!(first[num], Some("1"));
        assert_eq!(first[rows.column("score").unwrap()], Some("-100.0000"));
        // No reference, so DockQ is `?`.
        assert_eq!(first[dockq], None);

        // Model 1 is the complex: both chains are in it.
        for chain in ["A", "B"] {
            read_structure_from_str(&text, "output.cif", Some(chain)).unwrap();
        }
    }
}
