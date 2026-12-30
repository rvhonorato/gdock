// GA Parameters
pub const POPULATION_SIZE: u64 = 150;
pub const MAX_GENERATIONS: u64 = 250;
pub const MUTATION_RATE: f64 = 0.1;
pub const CROSSOVER_RATE: f64 = 0.6;
pub const TOURNAMENT_SIZE: u64 = 3;
pub const ELITISM_COUNT: usize = 5; // Preserve top 5 individuals
pub const MAX_DISPLACEMENT: f64 = 50.0; // Do not go lower than this
pub const RANDOM_SEED: u64 = 42;

// Early stopping parameters
pub const ENABLE_EARLY_STOPPING: bool = true;
pub const CONVERGENCE_THRESHOLD: f64 = 0.001; // 0.1% improvement threshold
pub const CONVERGENCE_WINDOW: u64 = 50; // Stop if no improvement for this many generations

// Output
pub const NUM_OUTPUT_MODELS: usize = 5;

// Hall of Fame parameters
pub const HALL_OF_FAME_MAX_SIZE: usize = 500;
pub const HALL_OF_FAME_TOP_K: usize = 10;
pub const HOF_UNIQUENESS_ROTATION_THRESHOLD: f64 = 0.2; // ~11 degrees
pub const HOF_UNIQUENESS_TRANSLATION_THRESHOLD: f64 = 2.0; // 2 Å

// AIR restraint parameters
// Upper bound matches CNS/HADDOCK: d + du = 2.0 + 2.0 = 4.0 Å for TBL "2.0 2.0 0.0"
pub const AIR_UPPER_BOUND: f64 = 4.0;
// Soft-square potential parameters (matching HADDOCK CNS: rswitch=1.0, asymptote=2.0)
pub const AIR_RSWITCH: f64 = 1.0;
pub const AIR_ASYMPTOTE: f64 = 2.0;

// Default weights. Run `benchmark/calibrate.py` to fit them again.
// Electrostatics gets zero on purpose: on hydrogen-free input every residue
// reads net negative, so the term is a blanket repulsion. Give it a weight
// again after the charges are fixed.
pub const DEFAULT_W_VDW: f64 = 1.0;
pub const DEFAULT_W_ELEC: f64 = 0.0;
pub const DEFAULT_W_DESOLV: f64 = 0.025;
pub const DEFAULT_W_AIR: f64 = 1.0;
pub const DEFAULT_W_CLASH: f64 = 0.107;

/// Energy function weights for scoring
#[derive(Debug, Clone, Copy)]
pub struct EnergyWeights {
    pub vdw: f64,
    pub elec: f64,
    pub desolv: f64,
    pub air: f64,
    pub clash: f64,
}

impl Default for EnergyWeights {
    fn default() -> Self {
        Self {
            vdw: DEFAULT_W_VDW,
            elec: DEFAULT_W_ELEC,
            desolv: DEFAULT_W_DESOLV,
            air: DEFAULT_W_AIR,
            clash: DEFAULT_W_CLASH,
        }
    }
}

impl EnergyWeights {
    pub fn new(vdw: f64, elec: f64, desolv: f64, air: f64, clash: f64) -> Self {
        Self {
            vdw,
            elec,
            desolv,
            air,
            clash,
        }
    }
}

// Energy function cutoffs and parameters
pub const VDW_CUTOFF: f64 = 12.0; // Angstroms

// Softness of the soft-core LJ. Keep it between 0.2 and 0.5: the barrier at
// r = 0 is eps * (1/alpha^2 - 2/alpha), which is positive only below 0.5, and
// below 0.2 it swamps every other term.
pub const SOFTCORE_ALPHA: f64 = 0.25;
pub const DESOLV_CUTOFF: f64 = 8.0; // Angstroms
pub const ELEC_CUTOFF: f64 = 15.0; // Angstroms
pub const ELEC_MIN_DISTANCE: f64 = 1.0; // Angstroms - avoid singularities
pub const AIR_FORCE_CONSTANT: f64 = 10.0; // kcal/mol per Å²

// The contact radius of an atom is sigma/2, where the vdW potential crosses
// zero. The force field table holds Rmin/2, which is 2^(1/6) larger, so the
// factor below is 2^(-1/6) to the precision of an f64.
pub const VDW_RADIUS_FROM_RMIN2: f64 = 0.890_898_718_140_339_3;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_energy_weights_new() {
        let weights = EnergyWeights::new(1.0, 0.5, 0.1, 100.0, 2.0);
        assert_eq!(weights.vdw, 1.0);
        assert_eq!(weights.elec, 0.5);
        assert_eq!(weights.desolv, 0.1);
        assert_eq!(weights.air, 100.0);
        assert_eq!(weights.clash, 2.0);
    }

    #[test]
    fn test_energy_weights_default() {
        let weights = EnergyWeights::default();
        assert_eq!(weights.vdw, DEFAULT_W_VDW);
        assert_eq!(weights.elec, DEFAULT_W_ELEC);
        assert_eq!(weights.desolv, DEFAULT_W_DESOLV);
        assert_eq!(weights.air, DEFAULT_W_AIR);
        assert_eq!(weights.clash, DEFAULT_W_CLASH);
    }

    #[test]
    fn test_energy_weights_custom_values() {
        let weights = EnergyWeights::new(2.0, 1.0, 0.2, 50.0, 3.0);
        assert_eq!(weights.vdw, 2.0);
        assert_eq!(weights.elec, 1.0);
        assert_eq!(weights.desolv, 0.2);
        assert_eq!(weights.air, 50.0);
        assert_eq!(weights.clash, 3.0);
    }

    #[test]
    fn test_energy_weights_copy() {
        let weights1 = EnergyWeights::new(1.0, 0.5, 0.1, 100.0, 2.0);
        let weights2 = weights1; // Copy
        assert_eq!(weights2.vdw, 1.0);
        assert_eq!(weights2.elec, 0.5);
    }

    #[test]
    fn test_energy_weights_clone() {
        let weights1 = EnergyWeights::new(1.0, 0.5, 0.1, 100.0, 2.0);
        let weights2 = weights1; // EnergyWeights implements Copy
        assert_eq!(weights2.vdw, 1.0);
        assert_eq!(weights2.elec, 0.5);
    }
}
