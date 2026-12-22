//! Run-output formatting for the terminal.

use colored::*;
use indicatif::{ProgressBar, ProgressStyle};
use std::path::Path;

use crate::constants::{EnergyWeights, CONVERGENCE_THRESHOLD, CONVERGENCE_WINDOW};
use crate::evaluator::Metrics;
use crate::record::Record;
use crate::runner::Decoy;
use crate::select::Selection;

/// Truecolor keeps this a fixed crimson regardless of the terminal's ANSI theme.
pub(crate) fn brand(s: &str) -> ColoredString {
    s.truecolor(222, 45, 38).bold()
}

/// CAPRI quality bands: high ≥0.80, medium ≥0.49, acceptable ≥0.23, incorrect below.
pub(crate) fn colorize_dockq(dockq: f64) -> ColoredString {
    let s = format!("{:.3}", dockq);
    if dockq >= 0.80 {
        s.green()
    } else if dockq >= 0.49 {
        s.yellow()
    } else if dockq >= 0.23 {
        s.bright_yellow()
    } else {
        s.red()
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn header(
    version: &str,
    debug_mode: bool,
    receptor_file: &str,
    ligand_file: &str,
    reference_file: Option<&str>,
    n_pairs: usize,
    num_restraints: usize,
    weights: &EnergyWeights,
) {
    let rule = "━".repeat(80);
    println!("{}", rule.truecolor(160, 160, 160));
    println!("{}", rule.truecolor(160, 160, 160));
    println!(
        "\n{} {} {}",
        brand("🧬 gdock"),
        format!("v{version}").truecolor(160, 160, 160),
        "· information-driven protein-protein docking".truecolor(160, 160, 160)
    );
    if debug_mode {
        println!(
            "\n{}",
            "   ⚠️  DEBUG MODE: using DockQ as the fitness function\n"
                .yellow()
                .bold()
        );
    }
    println!(
        "  {}  {}",
        "Receptor  ".truecolor(160, 160, 160),
        receptor_file
    );
    println!(
        "  {}  {}",
        "Ligand    ".truecolor(160, 160, 160),
        ligand_file
    );
    match reference_file {
        Some(ref_file) => println!(
            "  {}  {} {}",
            "Reference ".truecolor(160, 160, 160),
            ref_file,
            "(DockQ mode)".truecolor(160, 160, 160)
        ),
        None => println!(
            "  {}  {}",
            "Reference ".truecolor(160, 160, 160),
            "none (score-only mode)".yellow()
        ),
    }
    println!(
        "  {}  {} pairs {} {} ambiguous restraints",
        "Restraints".truecolor(160, 160, 160),
        n_pairs.to_string().bold(),
        "→".truecolor(160, 160, 160),
        num_restraints.to_string().bold()
    );
    println!(
        "  {}  {} {:.2}   {} {:.2}   {} {:.2}   {} {:.2}   {} {:.2}",
        "Weights   ".truecolor(160, 160, 160),
        "vdw".truecolor(160, 160, 160),
        weights.vdw,
        "elec".truecolor(160, 160, 160),
        weights.elec,
        "desolv".truecolor(160, 160, 160),
        weights.desolv,
        "air".truecolor(160, 160, 160),
        weights.air,
        "clash".truecolor(160, 160, 160),
        weights.clash
    );
    println!("\n{}", rule.truecolor(160, 160, 160));
    println!("{}\n", rule.truecolor(160, 160, 160));
}

pub(crate) fn new_progress_bar(total: u64) -> ProgressBar {
    let progress = ProgressBar::new(total);
    progress.set_style(
        ProgressStyle::default_bar()
            .template("{spinner:.160} [{bar:40.160/244}] {pos}/{len} gens | {msg}")
            .unwrap()
            .progress_chars("█▓░"),
    );
    progress
}

pub(crate) fn evolution_start(max_generations: u64, population_size: u64) {
    println!(
        "{} Evolving {} generations {} {} individuals",
        brand("🧬"),
        max_generations.to_string().bold(),
        "·".truecolor(160, 160, 160),
        population_size.to_string().bold()
    );
}

/// `mean_fitness` is only used when `metrics` is `None` (no reference given).
pub(crate) fn progress_message(
    debug_mode: bool,
    best_fitness: f64,
    metrics: Option<&[Metrics]>,
    best_idx: usize,
    mean_fitness: f64,
) -> String {
    match metrics {
        Some(metrics) => {
            let best_dockq = metrics[best_idx].dockq;
            if debug_mode {
                let mean_dockq =
                    metrics.iter().map(|m| m.dockq).sum::<f64>() / metrics.len() as f64;
                format!(
                    "best DockQ {} · mean {:.3}",
                    colorize_dockq(best_dockq),
                    mean_dockq
                )
            } else {
                format!(
                    "best score {:.1} · DockQ {}",
                    best_fitness,
                    colorize_dockq(best_dockq)
                )
            }
        }
        None => format!("best score {:.1} · mean {:.1}", best_fitness, mean_fitness),
    }
}

pub(crate) fn finish_progress(bar: &ProgressBar, generations_run: u64, converged_early: bool) {
    if converged_early {
        // abandon_with_message doesn't snap position to len like finish_with_message does.
        bar.set_position(generations_run);
        bar.abandon_with_message(format!(
            "{} converged at gen {} — no improvement > {}% over {} gens",
            "✓".green(),
            generations_run,
            CONVERGENCE_THRESHOLD * 100.0,
            CONVERGENCE_WINDOW
        ));
    } else {
        bar.finish_with_message(format!(
            "{} completed {} generations",
            "✓".green(),
            generations_run
        ));
    }
    println!();
}

pub(crate) fn clustering(hof_len: usize) {
    println!(
        "\n{} Clustering {} Hall-of-Fame structures",
        brand("🔬"),
        hof_len.to_string().bold()
    );
}

/// Show the decoys as a table. `first` is the model number of the first
/// decoy in the output file, so a user finds the decoy in a viewer.
pub(crate) fn model_table(decoys: &[Decoy], has_score: bool, first: usize) {
    let has_dockq = decoys.iter().any(|d| d.metrics.is_some());
    println!("\n{}", brand("📊 Models"));

    let mut cols = vec![format!("{:>5}", "model")];
    if has_score {
        cols.push(format!("{:>8}", "score"));
    }
    cols.push(format!("{:>4}", "rank"));
    cols.push(format!("{:>12}", "cluster"));
    if has_dockq {
        cols.push("DockQ".to_string());
    }
    println!(
        "{}",
        format!("  {}", cols.join("  ")).truecolor(160, 160, 160)
    );

    for (index, decoy) in decoys.iter().enumerate() {
        let model = first + index;
        let mut parts = vec![format!("{model:>5}").bold().to_string()];
        if has_score {
            parts.push(format!("{:>8.1}", decoy.entry.fitness));
        }
        parts.push(format!("{:>4}", decoy.score_rank));
        let cluster = decoy
            .cluster
            .map_or("-".to_string(), |c| format!("#{} ({})", c.rank, c.size));
        parts.push(format!("{cluster:>12}"));
        if let Some(metrics) = &decoy.metrics {
            parts.push(colorize_dockq(metrics.dockq).to_string());
        }
        println!("  {}", parts.join("  "));
    }
}

/// Show where the output is.
pub(crate) fn summary(n_models: usize, n_individuals: usize, path: &Path) {
    println!(
        "\n{} {} models and {} individuals written to {}",
        brand("💾"),
        n_models.to_string().bold(),
        n_individuals.to_string().bold(),
        path.display().to_string().truecolor(160, 160, 160)
    );
}

pub(crate) fn done() {
    println!("\n{}", "✨ Done!".bold().green());
}

/// What the `select` command is about to do.
pub(crate) fn selection_header(source: &str, record: &Record, selection: &Selection) {
    let grey = |s: String| s.truecolor(160, 160, 160);
    println!(
        "\n{} {} {}",
        brand("🎯 gdock select"),
        grey(format!("· {}", selection.criterion.as_str())),
        grey(format!("· {source}"))
    );
    println!(
        "  {}  {} individuals of {} generations",
        grey("Run      ".to_string()),
        record.individuals.len().to_string().bold(),
        (record.run.generations_run + 1).to_string().bold()
    );
    println!(
        "  {}  {}",
        grey("Criteria ".to_string()),
        selection.details()
    );
}

pub(crate) fn selection_summary(n_models: usize, path: &Path) {
    println!(
        "\n{} {} models written to {}",
        brand("💾"),
        n_models.to_string().bold(),
        path.display().to_string().truecolor(160, 160, 160)
    );
}
