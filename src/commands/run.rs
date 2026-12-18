use std::fs;
use std::path::PathBuf;

use super::read_or_exit;
use crate::api::{self, DockParams, DockRun};
use crate::constants::EnergyWeights;
use crate::evaluator::{self, Metrics};
use crate::input::{Input, Reference};
use crate::population;
use crate::reporting;
use crate::restraints;
use crate::structure::Molecule;

pub struct RunConfig {
    pub receptor: Input,
    pub ligand: Input,
    pub restraint_pairs: Vec<(i32, i32)>,
    pub reference: Option<Reference>,
    pub weights: EnergyWeights,
    pub debug_mode: bool,
    pub output_dir: Option<String>,
}

pub fn run(config: RunConfig) {
    let RunConfig {
        receptor: receptor_input,
        ligand: ligand_input,
        restraint_pairs,
        reference,
        weights,
        debug_mode,
        output_dir,
    } = config;
    const VERSION: &str = env!("CARGO_PKG_VERSION");

    let receptor = read_or_exit(&receptor_input);
    let ligand = read_or_exit(&ligand_input);

    // Only for the header. The API builds its own list for the run.
    let num_restraints =
        restraints::create_ambiguous_restraints_from_pairs(&receptor, &ligand, &restraint_pairs)
            .len()
            / 2;

    reporting::header(
        VERSION,
        debug_mode,
        &receptor_input.path,
        &ligand_input.path,
        reference.as_ref().map(|r| r.path.as_str()),
        restraint_pairs.len(),
        num_restraints,
        &weights,
    );

    let eval = reference.as_ref().map(|r| {
        let reference_ligand = read_or_exit(&r.ligand_input());
        evaluator::Evaluator::new(receptor.clone(), reference_ligand)
    });

    let out_dir = match &output_dir {
        Some(dir) => {
            let path = PathBuf::from(dir);
            fs::create_dir_all(&path).expect("Failed to create output directory");
            path
        }
        None => PathBuf::from("."),
    };

    let params = DockParams {
        weights,
        ..DockParams::default()
    };
    let dock_run = evolve(
        receptor,
        ligand,
        &restraint_pairs,
        &params,
        eval,
        debug_mode,
    );

    reporting::clustering(dock_run.entries().len());
    let decoys = dock_run.decoys();
    reporting::model_table(&decoys, !debug_mode);

    let path = out_dir.join("output.cif");
    fs::write(
        &path,
        dock_run.to_cif(receptor_input, ligand_input, reference, &decoys),
    )
    .expect("Failed to write output.cif");

    reporting::summary(decoys.len(), dock_run.individuals().len(), &path);
    reporting::done();
}

/// Run the docking with live progress.
fn evolve(
    receptor: Molecule,
    ligand: Molecule,
    pairs: &[(i32, i32)],
    params: &DockParams,
    eval: Option<evaluator::Evaluator>,
    debug_mode: bool,
) -> DockRun {
    let progress = reporting::new_progress_bar(params.max_generations);
    reporting::evolution_start(params.max_generations, params.population_size);

    let on_generation = |gen: u64, pop: &population::Population, metrics: Option<&[Metrics]>| {
        let best_idx = pop
            .chromosomes
            .iter()
            .enumerate()
            .min_by(|(_, a), (_, b)| a.fitness.partial_cmp(&b.fitness).unwrap())
            .map(|(idx, _)| idx)
            .unwrap();
        let best_fitness = pop.chromosomes[best_idx].fitness;

        progress.set_position(gen);
        progress.set_message(reporting::progress_message(
            debug_mode,
            best_fitness,
            metrics,
            best_idx,
            pop.get_mean_fitness(),
        ));
    };

    let dock_run = api::dock_with(
        receptor,
        ligand,
        pairs,
        params,
        eval,
        debug_mode,
        on_generation,
    );

    reporting::finish_progress(
        &progress,
        dock_run.generations_run,
        dock_run.converged_early,
    );

    dock_run
}
