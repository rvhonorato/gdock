//! Run-output formatting: the terminal display and the epoch trace
//! (`epoch.tsv.gz`).

use colored::*;
use flate2::write::GzEncoder;
use flate2::Compression;
use indicatif::{ProgressBar, ProgressStyle};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use crate::chromosome::Chromosome;
use crate::constants::{EnergyWeights, CONVERGENCE_THRESHOLD, CONVERGENCE_WINDOW};
use crate::evaluator::Metrics;
use crate::output::Decoy;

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

pub(crate) fn saved_file(path: &Path) {
    println!("  {} {}", "✓".green(), path.display());
}

/// Show the decoys as a table. The model number is the position in `decoys`.
pub(crate) fn model_table(decoys: &[Decoy], has_score: bool) {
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
        let mut parts = vec![format!("{:>5}", index + 1).bold().to_string()];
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

/// Show where the output is. `epoch` is the path of the epoch trace, if the
/// run wrote one.
pub(crate) fn summary(n_models: usize, path: &Path, epoch: Option<&Path>) {
    println!(
        "\n{} {} models written to {}",
        brand("💾"),
        n_models.to_string().bold(),
        path.display().to_string().truecolor(160, 160, 160)
    );
    if let Some(epoch) = epoch {
        saved_file(epoch);
    }
}

pub(crate) fn done() {
    println!("\n{}", "✨ Done!".bold().green());
}

// The epoch trace (epoch.tsv.gz)

fn write_epoch_header<W: Write>(w: &mut W, has_eval: bool) {
    let cols = "generation\tindividual\talpha\tbeta\tgamma\tdx\tdy\tdz\tscore\tvdw\telec\tdesolv\tair\tclash\trestraint_penalty";
    if has_eval {
        writeln!(w, "{cols}\tdockq\tirmsd\trmsd\tfnat").unwrap();
    } else {
        writeln!(w, "{cols}").unwrap();
    }
}

fn write_epoch_row<W: Write>(
    w: &mut W,
    gen: u64,
    individual: usize,
    chr: &Chromosome,
    metrics: Option<&Metrics>,
) {
    write!(
        w,
        "{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}",
        gen,
        individual,
        chr.genes[0],
        chr.genes[1],
        chr.genes[2],
        chr.genes[3],
        chr.genes[4],
        chr.genes[5],
        chr.fitness,
        chr.vdw,
        chr.elec,
        chr.desolv,
        chr.air,
        chr.clash,
        chr.restraint_penalty
    )
    .unwrap();
    match metrics {
        Some(m) => writeln!(
            w,
            "\t{:.4}\t{:.4}\t{:.4}\t{:.4}",
            m.dockq, m.irmsd, m.rmsd, m.fnat
        )
        .unwrap(),
        None => writeln!(w).unwrap(),
    }
}

pub(crate) struct EpochWriter {
    writer: BufWriter<GzEncoder<File>>,
}

impl EpochWriter {
    pub(crate) fn create(out_dir: &Path, has_eval: bool) -> Self {
        let path = out_dir.join("epoch.tsv.gz");
        let file = File::create(&path).expect("Failed to create epoch.tsv.gz");
        let mut writer = BufWriter::new(GzEncoder::new(file, Compression::default()));
        write_epoch_header(&mut writer, has_eval);
        EpochWriter { writer }
    }

    pub(crate) fn write_row(
        &mut self,
        gen: u64,
        individual: usize,
        chr: &Chromosome,
        metrics: Option<&Metrics>,
    ) {
        write_epoch_row(&mut self.writer, gen, individual, chr, metrics);
    }

    /// Must be called to flush the buffer and write the gzip trailer.
    pub(crate) fn finish(self) {
        let encoder = self
            .writer
            .into_inner()
            .expect("Failed to flush epoch buffer");
        encoder.finish().expect("Failed to finish epoch.tsv.gz");
    }
}
