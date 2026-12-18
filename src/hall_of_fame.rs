//! Tracks diverse high-quality solutions across evolution generations.
use std::f64::consts::PI;

use crate::chromosome::Chromosome;
use crate::constants::{
    HALL_OF_FAME_MAX_SIZE, HALL_OF_FAME_TOP_K, HOF_UNIQUENESS_ROTATION_THRESHOLD,
    HOF_UNIQUENESS_TRANSLATION_THRESHOLD,
};

#[derive(Debug, Clone)]
pub struct HallOfFameEntry {
    pub genes: [f64; 6],
    pub fitness: f64,
    pub vdw: f64,
    pub elec: f64,
    pub desolv: f64,
    pub air: f64,
    pub clash: f64,
    /// The generation and the index in the population where the GA found
    /// this decoy: its row in `_gdock_individual`.
    pub generation: u64,
    pub individual: usize,
}

#[derive(Debug)]
pub struct HallOfFame {
    entries: Vec<HallOfFameEntry>,
    max_size: usize,
}

impl HallOfFame {
    pub fn new() -> Self {
        Self {
            entries: Vec::new(),
            max_size: HALL_OF_FAME_MAX_SIZE,
        }
    }

    pub fn with_capacity(max_size: usize) -> Self {
        Self {
            entries: Vec::new(),
            max_size,
        }
    }

    /// Try to add an entry if it is unique enough. Returns `true` if added.
    #[allow(clippy::too_many_arguments)]
    pub fn try_add(
        &mut self,
        genes: &[f64],
        fitness: f64,
        vdw: f64,
        elec: f64,
        desolv: f64,
        air: f64,
        clash: f64,
    ) -> bool {
        if genes.len() != 6 {
            return false;
        }
        let new_genes: [f64; 6] = [genes[0], genes[1], genes[2], genes[3], genes[4], genes[5]];
        let entry = HallOfFameEntry {
            genes: new_genes,
            fitness,
            vdw,
            elec,
            desolv,
            air,
            clash,
            generation: 0,
            individual: 0,
        };
        self.insert(entry)
    }

    /// Add the entry if it is unique enough. Returns `true` if added.
    fn insert(&mut self, entry: HallOfFameEntry) -> bool {
        // If this decoy falls in an existing niche, keep only the better
        if let Some(idx) = self.find_similar(&entry.genes) {
            if entry.fitness < self.entries[idx].fitness {
                self.entries[idx] = entry;
                return true;
            }
            return false;
        }
        self.entries.push(entry);
        if self.entries.len() > self.max_size {
            self.prune();
        }
        true
    }

    fn find_similar(&self, new_genes: &[f64; 6]) -> Option<usize> {
        self.entries
            .iter()
            .position(|e| Self::genes_are_similar(new_genes, &e.genes))
    }

    fn genes_are_similar(a: &[f64; 6], b: &[f64; 6]) -> bool {
        for i in 0..3 {
            if Self::angular_difference(a[i], b[i]) > HOF_UNIQUENESS_ROTATION_THRESHOLD {
                return false;
            }
        }
        for i in 3..6 {
            if (a[i] - b[i]).abs() > HOF_UNIQUENESS_TRANSLATION_THRESHOLD {
                return false;
            }
        }
        true
    }

    fn angular_difference(a: f64, b: f64) -> f64 {
        let diff = (a - b).abs();
        if diff > PI {
            2.0 * PI - diff
        } else {
            diff
        }
    }

    fn prune(&mut self) {
        self.entries
            .sort_by(|a, b| a.fitness.partial_cmp(&b.fitness).unwrap());
        self.entries.truncate(self.max_size);
    }

    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    pub fn entries(&self) -> &[HallOfFameEntry] {
        &self.entries
    }

    /// Add the top-K unique chromosomes from a population snapshot.
    /// Add the best chromosomes of one generation.
    pub fn add_from_population(&mut self, chromosomes: &[Chromosome], generation: u64) {
        let mut indices: Vec<usize> = (0..chromosomes.len()).collect();
        indices.sort_by(|&a, &b| {
            chromosomes[a]
                .fitness
                .partial_cmp(&chromosomes[b].fitness)
                .unwrap()
        });
        let mut added = 0;
        for &idx in &indices {
            if added >= HALL_OF_FAME_TOP_K {
                break;
            }
            let chr = &chromosomes[idx];
            let entry = HallOfFameEntry {
                genes: [
                    chr.genes[0],
                    chr.genes[1],
                    chr.genes[2],
                    chr.genes[3],
                    chr.genes[4],
                    chr.genes[5],
                ],
                fitness: chr.fitness,
                vdw: chr.vdw,
                elec: chr.elec,
                desolv: chr.desolv,
                air: chr.air,
                clash: chr.clash,
                generation,
                individual: idx,
            };
            if self.insert(entry) {
                added += 1;
            }
        }
    }
}

impl Default for HallOfFame {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn test_hall_of_fame_new() {
        let hof = HallOfFame::new();
        assert!(hof.is_empty());
        assert_eq!(hof.len(), 0);
    }

    #[test]
    fn test_hall_of_fame_add_entry() {
        let mut hof = HallOfFame::new();
        let genes = [0.0_f64; 6];
        assert!(hof.try_add(&genes, -100.0, 0.0, 0.0, 0.0, 0.0, 0.0));
        assert_eq!(hof.len(), 1);
    }

    #[test]
    fn test_hall_of_fame_rejects_duplicates() {
        let mut hof = HallOfFame::new();
        let genes = [0.0_f64; 6];
        hof.try_add(&genes, -100.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        assert!(!hof.try_add(&genes, -100.0, 0.0, 0.0, 0.0, 0.0, 0.0));
        assert_eq!(hof.len(), 1);
    }

    #[test]
    fn test_hall_of_fame_accepts_different_genes() {
        let mut hof = HallOfFame::new();
        let genes1 = [0.0_f64; 6];
        let genes2 = [PI, PI, PI, 0.0, 0.0, 0.0];
        hof.try_add(&genes1, -100.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        assert!(hof.try_add(&genes2, -90.0, 0.0, 0.0, 0.0, 0.0, 0.0));
        assert_eq!(hof.len(), 2);
    }

    #[test]
    fn test_hall_of_fame_accepts_different_translations() {
        let mut hof = HallOfFame::new();
        let genes1 = [0.0_f64; 6];
        let genes2 = [0.0, 0.0, 0.0, 10.0, 10.0, 10.0];
        hof.try_add(&genes1, -100.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        assert!(hof.try_add(&genes2, -90.0, 0.0, 0.0, 0.0, 0.0, 0.0));
        assert_eq!(hof.len(), 2);
    }

    #[test]
    fn test_hall_of_fame_rejects_similar_genes() {
        let mut hof = HallOfFame::new();
        let genes1 = [0.0_f64; 6];
        let genes2 = [0.1, 0.1, 0.1, 0.5, 0.5, 0.5];
        hof.try_add(&genes1, -100.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        assert!(!hof.try_add(&genes2, -90.0, 0.0, 0.0, 0.0, 0.0, 0.0));
        assert_eq!(hof.len(), 1);
    }

    #[test]
    fn test_hall_of_fame_similar_better_replaces() {
        // A better pose landing in an existing niche should replace the worse
        // incumbent rather than being rejected (fitness = -dockq in debug mode).
        let mut hof = HallOfFame::new();
        let genes1 = [0.0_f64; 6];
        let genes2 = [0.1, 0.1, 0.1, 0.5, 0.5, 0.5];
        hof.try_add(&genes1, -0.858, 0.0, 0.0, 0.0, 0.0, 0.0);
        assert!(hof.try_add(&genes2, -0.990, 0.0, 0.0, 0.0, 0.0, 0.0));
        assert_eq!(hof.len(), 1, "niche should still hold a single entry");
        assert_eq!(
            hof.entries()[0].fitness,
            -0.990,
            "the better pose should have replaced the worse one"
        );
        assert_eq!(hof.entries()[0].genes, genes2);
    }

    #[test]
    fn test_hall_of_fame_prune_keeps_best() {
        let mut hof = HallOfFame::with_capacity(3);
        for i in 0..5 {
            let genes = [i as f64, 0.0, 0.0, (i as f64) * 10.0, 0.0, 0.0];
            hof.try_add(&genes, -(100.0 - i as f64 * 10.0), 0.0, 0.0, 0.0, 0.0, 0.0);
        }
        assert_eq!(hof.len(), 3);
        let entries = hof.entries();
        assert!(entries[0].fitness <= entries[1].fitness);
        assert!(entries[1].fitness <= entries[2].fitness);
    }

    #[test]
    fn test_angular_difference_same() {
        assert!((HallOfFame::angular_difference(0.0, 0.0) - 0.0).abs() < 0.001);
    }

    #[test]
    fn test_angular_difference_wrap_around() {
        let diff = HallOfFame::angular_difference(0.0, 2.0 * PI - 0.1);
        assert!(diff < 0.2, "Should handle wrap-around");
    }

    #[test]
    fn test_angular_difference_opposite() {
        let diff = HallOfFame::angular_difference(0.0, PI);
        assert!((diff - PI).abs() < 0.001);
    }
}
