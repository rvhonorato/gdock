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
use crate::cif::{self, Block, Category, Value};
use crate::clustering::ClusteringConfig;
use crate::constants::EnergyWeights;
use crate::evaluator::Metrics;
use crate::hall_of_fame::HallOfFameEntry;
use crate::output::{self, Individual};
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

/// The settings of the run, from `_ma_software_parameter`. A run that is
/// about to be written gives [`Settings::of_this_build`].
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

impl Settings {
    /// The settings that a run of this build uses: the parameters of the
    /// command line, and the constants that no flag sets.
    pub fn of_this_build(params: DockParams) -> Self {
        Self {
            params,
            convergence_window: crate::constants::CONVERGENCE_WINDOW,
            hall_of_fame_max_size: crate::constants::HALL_OF_FAME_MAX_SIZE,
            hall_of_fame_top_k: crate::constants::HALL_OF_FAME_TOP_K,
            niche: Thresholds::default(),
            clustering: ClusteringConfig::default(),
            num_output_models: crate::constants::NUM_OUTPUT_MODELS,
        }
    }
}

/// The result of the run, from `_gdock_run`.
#[derive(Debug, Clone)]
pub struct RunSummary {
    pub restraint_pairs: usize,
    pub generations_run: u64,
    pub converged_early: bool,
    pub debug: bool,
}

impl RunSummary {
    /// The `_gdock_run` items. The run file and every `models.cif` of it
    /// state the run the same way, because both write this row.
    pub fn items(&self) -> [(&'static str, Value); 4] {
        [
            ("restraint_pairs", output::text(self.restraint_pairs)),
            ("generations_run", output::text(self.generations_run)),
            ("converged_early", output::yes_no(self.converged_early)),
            ("debug", output::yes_no(self.debug)),
        ]
    }
}

/// Read a run file. `source` names the file in the errors.
pub fn read(content: &str, source: &str) -> Result<Record, String> {
    let block = cif::first_block(content, source)?;

    // The individuals are tens of thousands of rows, so everything that can
    // reject the file is read before them.
    let settings = read_settings(&block, source)?;
    let run = read_run(&block, source)?;
    let receptor = cif::read_model(&block, source, RECEPTOR_MODEL, &[])?;
    let start_ligand = cif::read_model(&block, source, LIGAND_MODEL, &[])?;
    let individuals = read_individuals(&block, source)?;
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

    /// Parse one item of a category that has one row.
    fn item<T: std::str::FromStr>(&self, row: &[Option<&str>], item: &str) -> Result<T, String> {
        self.value(row, self.column(item)?, item, 1)
    }

    /// Parse the value of one row, and name the row in the error. A `.` or a
    /// `?` value has nothing to parse, so it is an error here. The caller
    /// gives the column, because a loop over many rows finds it one time.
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
        restraint_pairs: table.item(row, "restraint_pairs")?,
        generations_run: table.item(row, "generations_run")?,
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
    let vdw = table.column("vdw")?;
    let elec = table.column("elec")?;
    let desolv = table.column("desolv")?;
    let air = table.column("air")?;
    let clash = table.column("clash")?;
    let penalty = table.column("restraint_penalty")?;
    let dockq = table.column("dockq")?;
    let irmsd = table.column("irmsd")?;
    let rmsd = table.column("rmsd")?;
    let fnat = table.column("fnat")?;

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
            vdw: real(vdw, "vdw")?,
            elec: real(elec, "elec")?,
            desolv: real(desolv, "desolv")?,
            air: real(air, "air")?,
            clash: real(clash, "clash")?,
            generation: table.value(row, generation, "generation", number)?,
            individual: table.value(row, individual, "individual", number)?,
        };
        // A run without a reference writes `?` for each metric: all four
        // are there, or none of them is.
        let metrics = if row[dockq].is_some() {
            Some(Metrics {
                dockq: real(dockq, "dockq")?,
                irmsd: real(irmsd, "irmsd")?,
                rmsd: real(rmsd, "rmsd")?,
                fnat: real(fnat, "fnat")?,
            })
        } else {
            None
        };
        rows.push(Individual {
            entry,
            restraint_penalty: real(penalty, "restraint_penalty")?,
            metrics,
        });
    }
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::api::dock;
    use crate::input::Input;
    use crate::structure::read_structure;

    fn input(chain: &str) -> Input {
        Input {
            path: "data/2oob.cif.gz".to_string(),
            chains: vec![chain.to_string()],
        }
    }

    /// A short run, and the file text that it writes.
    fn run_file() -> String {
        let receptor = read_structure("data/2oob.cif.gz", &["A"]).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", &["B"]).unwrap();
        let params = DockParams {
            max_generations: 2,
            population_size: 10,
            ..DockParams::default()
        };
        let run = dock(
            receptor,
            ligand,
            &crate::restraints::parse_pairs("A.933:B.6").unwrap(),
            &params,
        );
        run.to_cif(input("A"), input("B"), None)
    }

    #[test]
    fn read_gives_back_what_the_run_wrote() {
        let receptor = read_structure("data/2oob.cif.gz", &["A"]).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", &["B"]).unwrap();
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
    fn the_record_rebuilds_the_decoys_of_the_run() {
        // The run file holds no decoy coordinates. This test rebuilds the
        // decoy of every Hall of Fame entry of a live run from the file, and
        // compares each one against the live run atom by atom.
        let receptor = read_structure("data/2oob.cif.gz", &["A"]).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", &["B"]).unwrap();
        let params = DockParams {
            max_generations: 2,
            population_size: 10,
            ..DockParams::default()
        };
        let run = dock(
            receptor,
            ligand,
            &crate::restraints::parse_pairs("A.933:B.6").unwrap(),
            &params,
        );
        let entries = run.entries().to_vec();
        let text = run.to_cif(input("A"), input("B"), None);
        let record = read(&text, "run.cif").unwrap();

        assert!(!entries.is_empty());
        for entry in &entries {
            let found = record
                .individuals
                .iter()
                .find(|i| {
                    i.entry.generation == entry.generation && i.entry.individual == entry.individual
                })
                .expect("each entry has its individual in the file");
            // The file writes the genes with 8 decimals.
            for (a, b) in found.entry.genes.iter().zip(&entry.genes) {
                assert!((a - b).abs() < 1e-8, "{a} != {b}");
            }
            let live = run.ligand().docked(&entry.genes);
            let rebuilt = record.docked(found);
            assert_eq!(rebuilt.0.len(), live.0.len());
            for (a, b) in rebuilt.0.iter().zip(&live.0) {
                assert!((a.x - b.x).abs() < 1e-3, "{} != {}", a.x, b.x);
                assert!((a.y - b.y).abs() < 1e-3);
                assert!((a.z - b.z).abs() < 1e-3);
            }
        }
    }

    #[test]
    fn a_run_with_a_reference_gives_the_metrics_of_each_individual() {
        let receptor = read_structure("data/2oob.cif.gz", &["A"]).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", &["B"]).unwrap();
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
        let text = run.to_cif(input("A"), input("B"), None);

        let record = read(&text, "run.cif").unwrap();
        assert!(record.individuals.iter().all(|i| i.metrics.is_some()));
        let dockq = record.individuals[0].metrics.as_ref().unwrap().dockq;
        assert!((0.0..=1.0).contains(&dockq), "{dockq}");
    }

    #[test]
    fn a_file_that_is_not_a_run_file_gives_a_clear_error() {
        let molecule = read_structure("data/2oob.cif.gz", &["A"]).unwrap();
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
        let mut kept = String::with_capacity(text.len());
        for line in text
            .lines()
            .filter(|line| !(line.starts_with("ATOM ") && line.ends_with(" 2")))
        {
            kept.push_str(line);
            kept.push('\n');
        }
        let error = read(&kept, "run.cif").unwrap_err();
        assert!(error.contains("no model 2"), "{error}");
    }
}
