//! Read a gdock run file back: the reverse of [`crate::output`].
//!
//! A run writes one mmCIF file with the two input models, the settings of
//! the run and every individual of every generation. This module turns that
//! file into a [`Record`], so that a selection command works from the file
//! alone, with no input file and no new run.
//!
//! The reader takes the values of the file, not the constants of this build:
//! an old file keeps its own niche and its own cutoffs.

use crate::api::DockParams;
use crate::cif::{self, Block, Category};
use crate::clustering::ClusteringConfig;
use crate::constants::EnergyWeights;
use crate::evaluator::Metrics;
use crate::hall_of_fame::HallOfFameEntry;
use crate::output::Individual;
use crate::similarity::Thresholds;
use crate::structure::Molecule;

/// The model numbers of the two input models in `atom_site`.
const RECEPTOR_MODEL: usize = 1;
const LIGAND_MODEL: usize = 2;

/// What one run wrote: its inputs, its settings and its individuals.
#[derive(Debug)]
pub struct Record {
    /// Model 1: the receptor, which never moves.
    pub receptor: Molecule,
    /// Model 2: the ligand at its start position, which the genes move.
    pub start_ligand: Molecule,
    pub settings: Settings,
    pub run: RunSummary,
    /// Every individual of every generation, in the sequence of the file.
    pub individuals: Vec<Individual>,
}

impl Record {
    /// The decoy of one individual: the ligand that its genes give.
    pub fn docked(&self, individual: &Individual) -> Molecule {
        self.start_ligand.docked(&individual.entry.genes)
    }
}

/// The settings of the run, from `_ma_software_parameter`.
#[derive(Debug, Clone)]
pub struct Settings {
    pub params: DockParams,
    pub convergence_window: u64,
    pub hall_of_fame_max_size: usize,
    pub hall_of_fame_top_k: usize,
    /// The niche of the Hall of Fame, which a selection uses as well.
    pub niche: Thresholds,
    pub clustering: ClusteringConfig,
    pub num_output_models: usize,
}

/// The result of the run, from `_gdock_run`.
#[derive(Debug, Clone)]
pub struct RunSummary {
    pub restraint_pairs: usize,
    pub generations_run: u64,
    pub converged_early: bool,
    pub debug: bool,
}

/// Read a run file. `source` names the file in the errors.
pub fn read(content: &str, source: &str) -> Result<Record, String> {
    let blocks = cif::parse(content).map_err(|e| format!("{source}: {e}"))?;
    let block = blocks
        .into_iter()
        .next()
        .expect("parse gives at least one block");

    let settings = read_settings(&block, source)?;
    let run = read_run(&block, source)?;
    let individuals = read_individuals(&block, source)?;
    let receptor = cif::read_model(&block, source, RECEPTOR_MODEL, None)?;
    let start_ligand = cif::read_model(&block, source, LIGAND_MODEL, None)?;
    if individuals.is_empty() {
        return Err(format!(
            "{source}: the file has no gdock_individual rows, so it has no decoy to select"
        ));
    }

    Ok(Record {
        receptor,
        start_ligand,
        settings,
        run,
        individuals,
    })
}

/// A category of the file, with the errors that name what is missing.
struct Table<'t, 'a> {
    name: &'static str,
    category: &'t Category<'a>,
    source: &'t str,
}

impl<'t, 'a> Table<'t, 'a> {
    fn find(block: &'t Block<'a>, name: &'static str, source: &'t str) -> Result<Self, String> {
        let category = block.category(name).ok_or_else(|| {
            format!("{source}: the file has no _{name} category. Is it a gdock run file?")
        })?;
        Ok(Self {
            name,
            category,
            source,
        })
    }

    fn column(&self, item: &str) -> Result<usize, String> {
        self.category.column(item).ok_or_else(|| {
            format!(
                "{}: the _{} category has no {item} item",
                self.source, self.name
            )
        })
    }

    /// Parse the value of one row, and name the row in the error. A `.` or a
    /// `?` value has nothing to parse, so it is an error here.
    fn value<T: std::str::FromStr>(
        &self,
        row: &[Option<&str>],
        column: usize,
        item: &str,
        number: usize,
    ) -> Result<T, String> {
        let text = row[column].ok_or_else(|| {
            format!(
                "{}: _{} row {number}: the {item} value is not known",
                self.source, self.name
            )
        })?;
        text.parse().map_err(|_| {
            format!(
                "{}: _{} row {number}: the {item} value '{text}' is not a number",
                self.source, self.name
            )
        })
    }
}

/// The parameters of `_ma_software_parameter`, by name.
fn read_settings(block: &Block, source: &str) -> Result<Settings, String> {
    let table = Table::find(block, "ma_software_parameter", source)?;
    let (name, value) = (table.column("name")?, table.column("value")?);
    let find = |wanted: &str| -> Result<&str, String> {
        table
            .category
            .rows()
            .find(|row| row[name] == Some(wanted))
            .and_then(|row| row[value])
            .ok_or_else(|| {
                format!("{source}: the file has no '{wanted}' row in _ma_software_parameter")
            })
    };
    let number = |wanted: &str| -> Result<f64, String> {
        let text = find(wanted)?;
        text.parse().map_err(|_| {
            format!("{source}: the '{wanted}' parameter value '{text}' is not a number")
        })
    };
    // A count is written as an integer, so it parses as one.
    let count = |wanted: &str| -> Result<u64, String> {
        let text = find(wanted)?;
        text.parse().map_err(|_| {
            format!("{source}: the '{wanted}' parameter value '{text}' is not a count")
        })
    };

    Ok(Settings {
        params: DockParams {
            max_generations: count("max_generations")?,
            population_size: count("population_size")?,
            seed: count("seed")?,
            weights: EnergyWeights {
                vdw: number("w_vdw")?,
                elec: number("w_elec")?,
                desolv: number("w_desolv")?,
                air: number("w_air")?,
                clash: number("w_clash")?,
            },
        },
        convergence_window: count("convergence_window")?,
        hall_of_fame_max_size: count("hall_of_fame_max_size")? as usize,
        hall_of_fame_top_k: count("hall_of_fame_top_k")? as usize,
        niche: Thresholds {
            rotation: number("uniqueness_rotation")?,
            translation: number("uniqueness_translation")?,
        },
        clustering: ClusteringConfig {
            contact_distance: number("contact_distance")?,
            fcc_cutoff: number("fcc_cutoff")?,
            strictness: number("fcc_strictness")?,
            min_cluster_size: count("min_cluster_size")? as usize,
        },
        num_output_models: count("num_output_models")? as usize,
    })
}

fn read_run(block: &Block, source: &str) -> Result<RunSummary, String> {
    let table = Table::find(block, "gdock_run", source)?;
    let row = table
        .category
        .rows()
        .next()
        .ok_or_else(|| format!("{source}: the _gdock_run category has no row"))?;
    let yes_no = |item: &str| -> Result<bool, String> {
        let column = table.column(item)?;
        match row[column] {
            Some("yes") => Ok(true),
            Some("no") => Ok(false),
            other => Err(format!(
                "{source}: the {item} value '{}' is not 'yes' or 'no'",
                other.unwrap_or("?")
            )),
        }
    };

    Ok(RunSummary {
        restraint_pairs: table.value(
            row,
            table.column("restraint_pairs")?,
            "restraint_pairs",
            1,
        )?,
        generations_run: table.value(
            row,
            table.column("generations_run")?,
            "generations_run",
            1,
        )?,
        converged_early: yes_no("converged_early")?,
        debug: yes_no("debug")?,
    })
}

/// Every `_gdock_individual` row. A run has tens of thousands of them, so
/// the columns are read one time, before the rows.
fn read_individuals(block: &Block, source: &str) -> Result<Vec<Individual>, String> {
    let table = Table::find(block, "gdock_individual", source)?;
    let generation = table.column("generation")?;
    let individual = table.column("individual")?;
    let genes = ["alpha", "beta", "gamma", "x", "y", "z"]
        .map(|item| table.column(item))
        .into_iter()
        .collect::<Result<Vec<_>, _>>()?;
    let score = table.column("score")?;
    let terms = ["vdw", "elec", "desolv", "air", "clash", "restraint_penalty"]
        .map(|item| table.column(item))
        .into_iter()
        .collect::<Result<Vec<_>, _>>()?;
    // A run without a reference writes `?` for each metric.
    let metrics = ["dockq", "irmsd", "rmsd", "fnat"]
        .map(|item| table.column(item))
        .into_iter()
        .collect::<Result<Vec<_>, _>>()?;

    let mut rows = Vec::with_capacity(table.category.row_count());
    for (index, row) in table.category.rows().enumerate() {
        let number = index + 1;
        let real = |column: usize, item: &str| table.value::<f64>(row, column, item, number);
        let mut all_genes = [0.0; 6];
        for (gene, column) in all_genes.iter_mut().zip(&genes) {
            *gene = real(*column, "gene")?;
        }
        let entry = HallOfFameEntry {
            genes: all_genes,
            fitness: real(score, "score")?,
            vdw: real(terms[0], "vdw")?,
            elec: real(terms[1], "elec")?,
            desolv: real(terms[2], "desolv")?,
            air: real(terms[3], "air")?,
            clash: real(terms[4], "clash")?,
            generation: table.value(row, generation, "generation", number)?,
            individual: table.value(row, individual, "individual", number)?,
        };
        // All four metrics are there, or none of them is.
        let read_metrics = row[metrics[0]].is_some();
        rows.push(Individual {
            entry,
            restraint_penalty: real(terms[5], "restraint_penalty")?,
            metrics: read_metrics
                .then(|| {
                    Ok::<Metrics, String>(Metrics {
                        dockq: real(metrics[0], "dockq")?,
                        irmsd: real(metrics[1], "irmsd")?,
                        rmsd: real(metrics[2], "rmsd")?,
                        fnat: real(metrics[3], "fnat")?,
                    })
                })
                .transpose()?,
        });
    }
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::api::dock;
    use crate::input::Input;
    use crate::output::INPUT_MODELS;
    use crate::structure::read_structure;

    fn input(chain: &str) -> Input {
        Input {
            path: "data/2oob.cif.gz".to_string(),
            chain: Some(chain.to_string()),
        }
    }

    /// A short run, and the file text that it writes.
    fn run_file() -> String {
        let receptor = read_structure("data/2oob.cif.gz", Some("A")).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", Some("B")).unwrap();
        let params = DockParams {
            max_generations: 2,
            population_size: 10,
            ..DockParams::default()
        };
        let run = dock(receptor, ligand, &[(933, 6)], &params);
        let decoys = run.decoys();
        run.to_cif(input("A"), input("B"), None, &decoys)
    }

    #[test]
    fn read_gives_back_what_the_run_wrote() {
        let receptor = read_structure("data/2oob.cif.gz", Some("A")).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", Some("B")).unwrap();
        let start = crate::utils::position_ligand(&receptor, ligand);
        let text = run_file();

        let record = read(&text, "run.cif").unwrap();

        assert_eq!(record.receptor.0.len(), receptor.0.len());
        assert_eq!(record.start_ligand.0.len(), start.0.len());
        for (read, written) in record.start_ligand.0.iter().zip(&start.0) {
            assert!((read.x - written.x).abs() < 1e-3);
            assert_eq!(read.resname, written.resname);
            assert_eq!(read.chainid, written.chainid);
        }
        // 2 generations plus the final evaluation, 10 individuals each.
        assert_eq!(record.individuals.len(), 30);
        assert_eq!(record.settings.params.population_size, 10);
        assert_eq!(record.settings.params.max_generations, 2);
        assert_eq!(record.settings.niche.rotation, 0.2);
        assert_eq!(record.settings.niche.translation, 2.0);
        assert_eq!(record.settings.clustering.fcc_cutoff, 0.6);
        assert_eq!(record.settings.clustering.min_cluster_size, 4);
        assert_eq!(record.settings.num_output_models, 5);
        assert_eq!(record.run.restraint_pairs, 1);
        assert_eq!(record.run.generations_run, 2);
        assert!(!record.run.debug);
        // No reference, so no metric is known.
        assert!(record.individuals.iter().all(|i| i.metrics.is_none()));
    }

    #[test]
    fn the_record_rebuilds_a_decoy_that_the_file_holds() {
        let text = run_file();
        let record = read(&text, "run.cif").unwrap();
        let blocks = cif::parse(&text).unwrap();
        let block = &blocks[0];

        // The first decoy model of the file, and its individual.
        let models = block.category("gdock_model").unwrap();
        let row = models.rows().nth(INPUT_MODELS).unwrap();
        let link = |item: &str| row[models.column(item).unwrap()].unwrap();
        let generation: u64 = link("generation").parse().unwrap();
        let individual: usize = link("individual").parse().unwrap();
        let found = record
            .individuals
            .iter()
            .find(|i| i.entry.generation == generation && i.entry.individual == individual)
            .unwrap();

        let rebuilt = record.docked(found);
        let written = cif::read_model(
            block,
            "run.cif",
            INPUT_MODELS + 1,
            Some(&record.start_ligand.0[0].chainid),
        )
        .unwrap();
        assert_eq!(rebuilt.0.len(), written.0.len());
        for (a, b) in rebuilt.0.iter().zip(&written.0) {
            assert!((a.x - b.x).abs() < 1e-3, "{} != {}", a.x, b.x);
            assert!((a.y - b.y).abs() < 1e-3);
            assert!((a.z - b.z).abs() < 1e-3);
        }
    }

    #[test]
    fn a_run_with_a_reference_gives_the_metrics_of_each_individual() {
        let receptor = read_structure("data/2oob.cif.gz", Some("A")).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", Some("B")).unwrap();
        let reference = crate::evaluator::Evaluator::new(receptor.clone(), ligand.clone());
        let params = DockParams {
            max_generations: 1,
            population_size: 6,
            ..DockParams::default()
        };
        let run = crate::api::dock_with(
            receptor,
            ligand,
            &[],
            &params,
            Some(reference),
            false,
            |_, _, _| {},
        );
        let decoys = run.decoys();
        let text = run.to_cif(input("A"), input("B"), None, &decoys);

        let record = read(&text, "run.cif").unwrap();
        assert!(record.individuals.iter().all(|i| i.metrics.is_some()));
        let dockq = record.individuals[0].metrics.as_ref().unwrap().dockq;
        assert!((0.0..=1.0).contains(&dockq), "{dockq}");
    }

    #[test]
    fn a_file_that_is_not_a_run_file_gives_a_clear_error() {
        let molecule = read_structure("data/2oob.cif.gz", Some("A")).unwrap();
        let error = read(&molecule.to_cif_string(), "plain.cif").unwrap_err();
        assert!(error.contains("_ma_software_parameter"), "{error}");
        assert!(error.contains("plain.cif"), "{error}");
    }

    #[test]
    fn a_missing_parameter_names_itself() {
        let text = run_file().replace("fcc_strictness", "fcc_looseness");
        let error = read(&text, "run.cif").unwrap_err();
        assert!(error.contains("fcc_strictness"), "{error}");
    }

    #[test]
    fn a_file_without_the_input_models_gives_a_clear_error() {
        // Cut the atoms of model 2 away: the receptor rows end with ' 1'.
        let text = run_file();
        let kept: String = text
            .lines()
            .filter(|line| !(line.starts_with("ATOM ") && line.ends_with(" 2")))
            .map(|line| format!("{line}\n"))
            .collect();
        let error = read(&kept, "run.cif").unwrap_err();
        assert!(error.contains("no model 2"), "{error}");
    }
}
