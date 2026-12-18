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
    pub epoch: bool,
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
        epoch,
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

    let epoch_writer = if epoch {
        Some(reporting::EpochWriter::create(&out_dir, eval.is_some()))
    } else {
        None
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
        eval.as_ref(),
        debug_mode,
        epoch_writer,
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
        output::to_cif(&run_info, &dock_run.receptor, &decoys),
    )
    .expect("Failed to write output.cif");

    let epoch_path = out_dir.join("epoch.tsv.gz");
    reporting::summary(decoys.len(), &path, epoch.then_some(epoch_path.as_path()));
    reporting::done();
}

/// Run the docking with live progress. With `epoch_writer`, also write the
/// trace of each generation.
fn evolve(
    receptor: Molecule,
    ligand: Molecule,
    pairs: &[(i32, i32)],
    params: &DockParams,
    eval: Option<&evaluator::Evaluator>,
    debug_mode: bool,
    mut epoch_writer: Option<reporting::EpochWriter>,
) -> DockRun {
    let progress = reporting::new_progress_bar(params.max_generations);
    reporting::evolution_start(params.max_generations, params.population_size);

    // debug mode fits against DockQ instead of the energy score
    let debug_evaluator = if debug_mode { eval.cloned() } else { None };

    let on_generation = |gen: u64, pop: &population::Population| {
        let metric_vec = eval.map(|e| pop.eval_metrics(e));

        if let Some(w) = epoch_writer.as_mut() {
            for (i, chr) in pop.chromosomes.iter().enumerate() {
                w.write_row(gen, i, chr, metric_vec.as_ref().map(|m| &m[i]));
            }
        }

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
    };

    let dock_run = api::dock_with(
        receptor,
        ligand,
        pairs,
        params,
        debug_evaluator,
        on_generation,
    );

    if let Some(w) = epoch_writer {
        w.finish();
    }

    reporting::finish_progress(
        &progress,
        dock_run.generations_run,
        dock_run.converged_early,
    );

    dock_run
}
