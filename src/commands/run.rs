use std::fs;
use std::path::PathBuf;

use super::read_or_exit;
use crate::api::{self, DockParams, DockRun};
use crate::constants::EnergyWeights;
use crate::evaluator;
use crate::input::{Input, Reference};
use crate::output;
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
    let (dock_run, individuals) = evolve(
        receptor,
        ligand,
        &restraint_pairs,
        &params,
        eval.as_ref(),
        debug_mode,
    );

    reporting::clustering(dock_run.entries().len());
    let decoys = output::hof_decoys(
        dock_run.entries(),
        &dock_run.receptor,
        dock_run.ligand(),
        eval.as_ref(),
    );
    reporting::model_table(&decoys, !debug_mode);

    let run_info = output::RunInfo {
        receptor: receptor_input,
        ligand: ligand_input,
        reference,
        params,
        restraint_pairs: restraint_pairs.len(),
        debug: debug_mode,
        generations_run: dock_run.generations_run,
        converged_early: dock_run.converged_early,
    };
    let path = out_dir.join("output.cif");
    fs::write(
        &path,
        output::to_cif(&run_info, &dock_run.receptor, &decoys, &individuals),
    )
    .expect("Failed to write output.cif");

    reporting::summary(decoys.len(), individuals.len(), &path);
    reporting::done();
}

/// Run the docking with live progress. Also give each individual of each
/// generation, for `_gdock_individual`.
fn evolve(
    receptor: Molecule,
    ligand: Molecule,
    pairs: &[(i32, i32)],
    params: &DockParams,
    eval: Option<&evaluator::Evaluator>,
    debug_mode: bool,
) -> (DockRun, Vec<output::Individual>) {
    let progress = reporting::new_progress_bar(params.max_generations);
    reporting::evolution_start(params.max_generations, params.population_size);

    // debug mode fits against DockQ instead of the energy score
    let debug_evaluator = if debug_mode { eval.cloned() } else { None };

    let mut individuals =
        Vec::with_capacity(((params.max_generations + 1) * params.population_size) as usize);

    let on_generation = |gen: u64, pop: &population::Population| {
        let metric_vec = eval.map(|e| pop.eval_metrics(e));

        let best_idx = pop
            .chromosomes
            .iter()
            .enumerate()
            .min_by(|(_, a), (_, b)| a.fitness.partial_cmp(&b.fitness).unwrap())
            .map(|(idx, _)| idx)
            .unwrap();
        let best_fitness = pop.chromosomes[best_idx].fitness;

        progress.set_position(gen);

        let message = match metric_vec.as_ref() {
            Some(metrics) => {
                reporting::progress_message(debug_mode, best_fitness, Some(metrics), best_idx, 0.0)
            }
            None => reporting::progress_message(
                debug_mode,
                best_fitness,
                None,
                best_idx,
                pop.get_mean_fitness(),
            ),
        };
        progress.set_message(message);

        individuals.extend(output::individuals(gen, pop, metric_vec));
    };

    let dock_run = api::dock_with(
        receptor,
        ligand,
        pairs,
        params,
        debug_evaluator,
        on_generation,
    );

    reporting::finish_progress(
        &progress,
        dock_run.generations_run,
        dock_run.converged_early,
    );

    (dock_run, individuals)
}
