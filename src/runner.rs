//! Top-level GA runner — the single source of truth for the evolution loop.

use rand::rngs::StdRng;

use crate::constants::{CONVERGENCE_THRESHOLD, CONVERGENCE_WINDOW, ENABLE_EARLY_STOPPING};
use crate::evaluator::Metrics;
use crate::hall_of_fame::{HallOfFame, HallOfFameEntry};
use crate::population::Population;
use crate::structure::Molecule;

/// Result returned by [`run_ga`] after the evolution loop completes.
pub struct GaResult {
    pub hall_of_fame: HallOfFame,
    /// Number of the last generation that was evaluated (0-indexed).
    pub generations_run: u64,
    /// `true` if the loop terminated because of the early-stopping criterion.
    pub converged_early: bool,
}

/// Run the genetic algorithm evolution loop.
///
/// `on_generation` is called once per generation **after** fitness evaluation and
/// Hall-of-Fame update, but **before** the early-stopping check. It is also
/// called for the final population, so each Hall-of-Fame entry comes from a
/// population that the caller saw. This lets callers
/// (e.g. the CLI) display per-generation progress without duplicating the core loop
/// logic. Pass `|_, _| {}` when no reporting is needed.
pub fn run_ga<F>(
    mut pop: Population,
    rng: &mut StdRng,
    max_generations: u64,
    hof_capacity: usize,
    mut on_generation: F,
) -> GaResult
where
    F: FnMut(u64, &Population),
{
    let mut hall_of_fame = HallOfFame::with_capacity(hof_capacity);
    let mut generation_count = 0u64;
    let mut generations_without_improvement = 0u64;
    let mut last_best_score = f64::MAX;
    let mut converged_early = false;

    while generation_count < max_generations {
        pop.eval_fitness();
        hall_of_fame.add_from_population(&pop.chromosomes, generation_count);

        let best_fitness = pop.get_min_fittest().fitness;

        if generation_count > 0 {
            let improvement = if last_best_score.abs() < f64::EPSILON {
                0.0
            } else {
                (last_best_score - best_fitness) / last_best_score.abs()
            };
            if improvement < CONVERGENCE_THRESHOLD {
                generations_without_improvement += 1;
            } else {
                generations_without_improvement = 0;
            }
        }
        last_best_score = best_fitness;

        on_generation(generation_count, &pop);

        if ENABLE_EARLY_STOPPING && generations_without_improvement >= CONVERGENCE_WINDOW {
            converged_early = true;
            break;
        }

        generation_count += 1;
        pop = pop.evolve(rng);
    }

    // Final evaluation so callers always receive a fully-evaluated population.
    // Skipped on early-stop: the last loop iteration already evaluated and added to HoF.
    if !converged_early {
        pop.eval_fitness();
        hall_of_fame.add_from_population(&pop.chromosomes, generation_count);
        // The Hall of Fame can now hold decoys of this population, so the
        // caller must see it too.
        on_generation(generation_count, &pop);
    }

    GaResult {
        hall_of_fame,
        generations_run: generation_count,
        converged_early,
    }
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chromosome::Chromosome;
    use crate::constants::{EnergyWeights, HALL_OF_FAME_MAX_SIZE};
    use crate::population::Population;
    use crate::structure::Molecule;
    use rand::SeedableRng;

    fn minimal_population(n: usize) -> Population {
        let mut rng = rand::rngs::StdRng::seed_from_u64(42);
        let chromosomes: Vec<Chromosome> = (0..n).map(|_| Chromosome::new(&mut rng)).collect();
        let mut receptor = Molecule::new();
        receptor.0.push(crate::structure::Atom {
            serial: 1,
            name: "CA".to_string(),
            altloc: ' ',
            resname: "ALA".to_string(),
            chainid: "A".to_string(),
            resseq: 1,
            icode: ' ',
            x: 0.0,
            y: 0.0,
            z: 0.0,
            occupancy: 1.0,
            tempfactor: 0.0,
            element: "C".to_string(),
            charge: 0.0,
            vdw_radius: 1.7,
            epsilon: -0.1,
            rmin2: 2.0,
            eps_1_4: -0.1,
            rmin2_1_4: 1.9,
        });
        let mut ligand = Molecule::new();
        ligand.0.push(crate::structure::Atom {
            serial: 2,
            name: "CA".to_string(),
            altloc: ' ',
            resname: "ALA".to_string(),
            chainid: "B".to_string(),
            resseq: 1,
            icode: ' ',
            x: 5.0,
            y: 0.0,
            z: 0.0,
            occupancy: 1.0,
            tempfactor: 0.0,
            element: "C".to_string(),
            charge: 0.0,
            vdw_radius: 1.7,
            epsilon: -0.1,
            rmin2: 2.0,
            eps_1_4: -0.1,
            rmin2_1_4: 1.9,
        });
        let reference = ligand.clone();
        Population::new(
            chromosomes,
            receptor,
            ligand,
            reference,
            vec![],
            EnergyWeights::default(),
            None,
        )
    }

    #[test]
    fn test_run_ga_hof_capacity_respected() {
        let pop = minimal_population(10);
        let mut rng = rand::rngs::StdRng::seed_from_u64(42);
        let capacity = 2;
        let result = run_ga(pop, &mut rng, 5, capacity, |_, _| {});
        assert!(
            result.hall_of_fame.len() <= capacity,
            "HoF should not exceed hof_capacity"
        );
    }

    #[test]
    fn test_run_ga_hof_never_exceeds_capacity() {
        let mut rng = rand::rngs::StdRng::seed_from_u64(42);
        let result = run_ga(minimal_population(10), &mut rng, 10, 1, |_, _| {});
        assert!(
            result.hall_of_fame.len() <= 1,
            "HoF should not exceed capacity=1"
        );

        let mut rng = rand::rngs::StdRng::seed_from_u64(42);
        let result = run_ga(
            minimal_population(10),
            &mut rng,
            10,
            HALL_OF_FAME_MAX_SIZE,
            |_, _| {},
        );
        assert!(
            result.hall_of_fame.len() <= HALL_OF_FAME_MAX_SIZE,
            "HoF should not exceed HALL_OF_FAME_MAX_SIZE"
        );
    }

    #[test]
    fn each_hof_entry_comes_from_a_population_that_the_caller_saw() {
        let mut rng = rand::rngs::StdRng::seed_from_u64(42);
        let mut seen = std::collections::HashMap::new();
        let result = run_ga(
            minimal_population(10),
            &mut rng,
            5,
            HALL_OF_FAME_MAX_SIZE,
            |gen, pop| {
                for (i, c) in pop.chromosomes.iter().enumerate() {
                    seen.insert((gen, i), c.genes.clone());
                }
            },
        );

        // The run did not stop early, so it also evaluated a final population.
        assert!(!result.converged_early);
        assert!(seen.contains_key(&(result.generations_run, 0)));
        for entry in result.hall_of_fame.entries() {
            assert_eq!(seen[&(entry.generation, entry.individual)], entry.genes);
        }
    }
}
