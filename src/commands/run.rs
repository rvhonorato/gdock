use std::fs;
use std::io::Write;
use std::path::Path;

use flate2::Compression;
use flate2::write::GzEncoder;

use super::{inputs_of, or_exit, read_evaluator, read_or_exit, warn_about_unused_chains};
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
    pub restraint_pairs: Vec<restraints::Pair>,
    pub reference: Option<Reference>,
    pub weights: EnergyWeights,
    pub debug_mode: bool,
    pub output_dir: Option<String>,
    /// Write the run file as plain text, not gzip.
    pub plain: bool,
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
        plain,
    } = config;
    const VERSION: &str = env!("CARGO_PKG_VERSION");

    let receptor = read_or_exit(&receptor_input);
    let ligand = read_or_exit(&ligand_input);
    warn_about_unused_chains(&inputs_of(
        &receptor_input,
        &ligand_input,
        reference.as_ref(),
    ));

    // Only for the header. The API builds its own list for the run.
    let num_restraints =
        restraints::create_ambiguous_restraints_from_pairs(&restraint_pairs).len() / 2;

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

    let eval = reference.as_ref().map(read_evaluator);

    let out_dir = super::out_dir(output_dir.as_deref());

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

    // The run writes the trace of the run, not the decoys: `gdock select`
    // picks the decoys from the file, with no new run.
    let text = dock_run.to_cif(receptor_input, ligand_input, reference);
    let path = out_dir.join(run_file_name(plain));
    or_exit(write_run_file(&path, &text, plain));

    reporting::summary(dock_run.individuals().len(), &path);
    reporting::done();
}

/// The name of the run file: the time in UTC, so a second run in the same
/// directory writes its own file and the names sort by time.
fn run_file_name(plain: bool) -> String {
    let stamp = jiff::Timestamp::now().strftime("%Y%m%dT%H%M%SZ");
    let suffix = if plain { "cif" } else { "cif.gz" };
    format!("gdock_run_{stamp}.{suffix}")
}

fn write_run_file(path: &Path, text: &str, plain: bool) -> Result<(), String> {
    let failed = |e: std::io::Error| format!("cannot write '{}': {e}", path.display());
    if plain {
        return fs::write(path, text).map_err(failed);
    }
    let file = fs::File::create(path).map_err(failed)?;
    let mut writer = GzEncoder::new(file, Compression::default());
    writer.write_all(text.as_bytes()).map_err(failed)?;
    writer.finish().map_err(failed)?;
    Ok(())
}

/// Run the docking with live progress.
fn evolve(
    receptor: Molecule,
    ligand: Molecule,
    pairs: &[restraints::Pair],
    params: &DockParams,
    eval: Option<evaluator::Evaluator>,
    debug_mode: bool,
) -> DockRun {
    let progress = reporting::new_progress_bar(params.max_generations);
    reporting::evolution_start(params.max_generations, params.population_size);

    let on_generation =
        |generation: u64, pop: &population::Population, metrics: Option<&[Metrics]>| {
            let best_idx = pop
                .chromosomes
                .iter()
                .enumerate()
                .min_by(|(_, a), (_, b)| a.fitness.partial_cmp(&b.fitness).unwrap())
                .map(|(idx, _)| idx)
                .unwrap();
            let best_fitness = pop.chromosomes[best_idx].fitness;

            progress.set_position(generation);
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
