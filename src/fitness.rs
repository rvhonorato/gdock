use crate::constants::{
    AIR_ASYMPTOTE, AIR_FORCE_CONSTANT, AIR_RSWITCH, AIR_UPPER_BOUND, DESOLV_CUTOFF, SOFTCORE_ALPHA,
    VDW_CUTOFF,
};
use crate::restraints;
use crate::structure;
use crate::structure::Atom;

/// Says if an atom has a van der Waals size.
///
/// A polar hydrogen of OPLS-UA has none, and neither has an atom that the force
/// field gives no type. Such an atom takes no part in a term that is about size:
/// it cannot clash, and it cannot bury a neighbour.
fn has_size(atom: &Atom) -> bool {
    atom.vdw_radius() > 0.0
}

/// The two terms that the score no longer holds, kept here as a note.
///
/// Measured on the dockground set (163 ensembles, 100 decoys each) on
/// 2026-12-30, after the move to OPLS-UA. Neither earns a weight, so both are
/// out of the score, out of the run file and out of the CLI. Put them back only
/// with a measurement that beats these numbers.
///
/// ELECTROSTATICS. Coulomb with a distance-dependent dielectric:
///
/// ```text
/// E = 332.0636 * q1 * q2 / r^2   for 1.0 A < r < 15.0 A
/// ```
///
/// A bare X-ray file holds no hydrogen, so the heavy atoms alone read net
/// negative, and arginine reads -1.65 instead of +1. The fix was a pass over
/// the molecule that gave the charge of each absent polar hydrogen to its
/// parent heavy atom (`Molecule::condense_missing_hydrogens`, with the 42
/// hydrogens in `toppar::polar_hydrogens`). Both went out with this term, so
/// putting the term back needs them back; see the history of this file.
/// With that condensation the term is physically sound: its mean goes from +1864 to -0.7, and 8099 of
/// 16300 decoy rows read attractive instead of none. Alone it ranks the
/// near-native decoy first for 3.1% of complexes, on 1% chance. Added to the
/// vdW and the desolvation it gains nothing, and the fitted weight is zero.
/// Building the polar hydrogens with pdb2pqr does not change that: 58 complexes
/// better, 71 worse, 34 unchanged. A constant in the dielectric cannot change
/// this, because a prefactor is absorbed by the weight; only another functional
/// form could.
///
/// CLASH COUNT. The pairs closer than the sum of their contact radii, where the
/// radius is `rmin2 * VDW_RADIUS_FROM_RMIN2`, with the sizeless atoms left out.
/// On dockground the near-native decoy sits below its own ensemble median for
/// 47 to 51% of complexes, which is chance, at every overlap tolerance from 0 to
/// 0.8 A. The soft-core vdW already holds a bounded repulsive wall at
/// `SOFTCORE_ALPHA` 0.25, so the steric penalty does not depend on this count.
/// `evaluator::calculate_clashes` still counts clashes for the metrics; that one
/// reports, it does not score.
const _TERMS_NO_LONGER_IN_THE_SCORE: () = ();

/// Soft-core Lennard-Jones potential for docking.
///
/// Uses a modified LJ potential that remains finite at r→0, allowing
/// gentle overlap without catastrophic energies. This enables the GA
/// to explore near-native conformations that may have minor clashes
/// before refinement.
///
/// The soft-core potential transitions smoothly:
/// - At large distances (r > rmin): standard LJ behavior
/// - At close distances (r < 0.8*rmin): soft repulsion with finite maximum
///
/// # Arguments
/// * `atom1`, `atom2` - The two atoms
/// * `distance` - Distance between atoms in Angstroms
/// * `alpha` - Softness parameter (default 0.5, higher = softer)
///
/// # Returns
/// Soft-core VDW energy in kcal/mol
fn softcore_lj_potential(atom1: &Atom, atom2: &Atom, distance: f64, alpha: f64) -> f64 {
    let epsilon_ij = (atom1.epsilon * atom2.epsilon).sqrt();
    let rmin_ij = atom1.rmin2 + atom2.rmin2;

    // Soft-core modification: r_eff^6 = r^6 + alpha*rmin^6
    // This prevents singularity at r→0
    let rmin6 = rmin_ij.powi(6);
    let r6 = distance.powi(6);
    let r_eff6 = r6 + alpha * rmin6;

    // Standard LJ form but with effective distance
    let ratio = rmin6 / r_eff6;
    epsilon_ij * (ratio.powi(2) - 2.0 * ratio)
}

/// Calculates the van der Waals energy between two molecules.
///
/// Uses soft-core VDW potential to prevent catastrophic energies from clashes
/// while still penalizing severe overlaps. This allows the GA to explore
/// near-native conformations that may have minor clashes.
///
/// # Arguments
///
/// * `receptor` - The receptor molecule.
/// * `ligand` - The ligand molecule.
///
/// # Returns
///
/// The van der Waals energy between the two molecules in kcal/mol.
pub fn vdw_energy(receptor: &structure::Molecule, ligand: &structure::Molecule) -> f64 {
    let mut energy = 0.0;

    for atom1 in &receptor.0 {
        for atom2 in &ligand.0 {
            let dist = structure::distance(atom1, atom2);
            if dist > 0.0 && dist < VDW_CUTOFF {
                // Use soft-core potential to prevent catastrophic energies
                let vdw = softcore_lj_potential(atom1, atom2, dist, SOFTCORE_ALPHA);
                // Still apply capping for extreme cases
                let capped_vdw = vdw.clamp(-50.0, 500.0);
                energy += capped_vdw;
            }
        }
    }
    energy
}

/// Calculates the desolvation energy between two molecules.
///
/// Uses empirical atomic solvation parameters (ASP) to estimate the
/// desolvation penalty when atoms become buried upon complex formation.
/// This is crucial for protein-protein docking as it compensates for
/// the loss of favorable water interactions.
///
/// # Arguments
///
/// * `receptor` - The receptor molecule.
/// * `ligand` - The ligand molecule.
///
/// # Returns
///
/// The desolvation energy in kcal/mol (positive = unfavorable).
pub fn desolv_energy(receptor: &structure::Molecule, ligand: &structure::Molecule) -> f64 {
    let mut energy = 0.0;

    // Empirical atomic solvation parameters (kcal/mol/Å²)
    // Based on OPLS/CHARMM atom types - simplified version
    // Positive values = hydrophobic (burial is favorable)
    // Negative values = hydrophilic (burial is unfavorable)
    let get_asp = |element: &str| -> f64 {
        match element.trim() {
            "C" => 0.012,  // Carbon: hydrophobic, burial favorable
            "N" => -0.160, // Nitrogen: polar, burial unfavorable
            "O" => -0.160, // Oxygen: polar, burial unfavorable
            "S" => 0.012,  // Sulfur: somewhat hydrophobic
            "H" => 0.0,    // Hydrogen: usually ignored
            _ => 0.0,
        }
    };

    // Calculate desolvation for receptor atoms buried by ligand
    for atom1 in &receptor.0 {
        let asp1 = get_asp(&atom1.element);
        if asp1.abs() < 0.001 {
            continue; // Skip atoms with no ASP
        }

        let mut burial_count = 0;
        for atom2 in ligand.0.iter().filter(|atom| has_size(atom)) {
            let dist = structure::distance(atom1, atom2);
            if dist < DESOLV_CUTOFF {
                burial_count += 1;
            }
        }

        // Burial factor: 0 = not buried, 1 = fully buried
        // Use sigmoid-like function for smooth burial
        let burial = (burial_count as f64 / 10.0).min(1.0);

        // Desolvation = ASP * burial * surface_area
        // Surface area of sphere = 4πr²
        let radius1 = atom1.vdw_radius();
        energy -= asp1 * burial * radius1 * radius1 * 4.0 * std::f64::consts::PI;
    }

    // Calculate desolvation for ligand atoms buried by receptor
    for atom2 in &ligand.0 {
        let asp2 = get_asp(&atom2.element);
        if asp2.abs() < 0.001 {
            continue;
        }

        let mut burial_count = 0;
        for atom1 in receptor.0.iter().filter(|atom| has_size(atom)) {
            let dist = structure::distance(atom1, atom2);
            if dist < DESOLV_CUTOFF {
                burial_count += 1;
            }
        }

        let burial = (burial_count as f64 / 10.0).min(1.0);
        let radius2 = atom2.vdw_radius();
        energy -= asp2 * burial * radius2 * radius2 * 4.0 * std::f64::consts::PI;
    }

    energy
}

/// Calculates AIR energy using HADDOCK-style 1/r^6 all-atom OR semantics.
///
/// For each `AmbiguousRestraint`, the effective distance is:
///   `deff = [Σ_j Σ_a Σ_b 1/r_ab^6]^(-1/6)`
/// where j runs over OR-group residues, a over heavy atoms of the anchor, and
/// b over heavy atoms of residue j.
///
/// Soft-square potential (matching CNS/HADDOCK `potential=soft`):
///   - `deff ≤ AIR_UPPER_BOUND`: zero penalty (flat zone)
///   - `violation ≤ AIR_RSWITCH`: quadratic `k * violation²`
///   - `violation > AIR_RSWITCH`: linear `k * (AIR_ASYMPTOTE * violation - AIR_RSWITCH²)`
pub fn air_energy_ambiguous(
    restraints: &[restraints::AmbiguousRestraint],
    receptor: &structure::Molecule,
    ligand: &structure::Molecule,
) -> f64 {
    restraints
        .iter()
        .filter_map(|r| r.compute_deff(receptor, ligand))
        .map(|deff| {
            let violation = (deff - AIR_UPPER_BOUND).max(0.0);
            if violation <= AIR_RSWITCH {
                AIR_FORCE_CONSTANT * violation * violation
            } else {
                AIR_FORCE_CONSTANT * (AIR_ASYMPTOTE * violation - AIR_RSWITCH * AIR_RSWITCH)
            }
        })
        .sum()
}

pub fn satisfaction_ratio_ambiguous(
    restraints: &[restraints::AmbiguousRestraint],
    receptor: &structure::Molecule,
    ligand: &structure::Molecule,
) -> f64 {
    if restraints.is_empty() {
        return 0.0;
    }
    let satisfied = restraints
        .iter()
        .filter(|r| r.is_satisfied(receptor, ligand))
        .count();
    satisfied as f64 / restraints.len() as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    fn create_test_atom(x: f64, y: f64, z: f64, element: &str, charge: f64) -> structure::Atom {
        structure::Atom {
            serial: 1,
            name: "CA".to_string(),
            altloc: ' ',
            resname: "ALA".to_string(),
            chainid: "A".to_string(),
            resseq: 1,
            icode: ' ',
            x,
            y,
            z,
            occupancy: 1.0,
            tempfactor: 0.0,
            element: element.to_string(),
            charge,
            epsilon: -0.1,
            rmin2: 2.0,
        }
    }

    #[test]
    fn a_pair_counts_whatever_its_serial_numbers_are() {
        // The two molecules are numbered from 1 each, so a receptor atom and a
        // ligand atom often share a serial number. They are still a pair.
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, "C", 0.0));
        let mut ligand = structure::Molecule::new();
        ligand.0.push(create_test_atom(4.0, 0.0, 0.0, "C", 0.0));

        assert_eq!(receptor.0[0].serial, ligand.0[0].serial);
        assert!(vdw_energy(&receptor, &ligand) != 0.0);
    }

    #[test]
    fn an_atom_without_a_size_buries_nothing() {
        // A polar hydrogen of OPLS-UA has no vdW, and neither has an atom that
        // the force field gives no type. Adding one must not move a term that
        // is about size.
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, "C", 0.0));
        let mut ligand = structure::Molecule::new();
        ligand.0.push(create_test_atom(3.0, 0.0, 0.0, "C", 0.0));

        let desolvation = desolv_energy(&receptor, &ligand);

        // The hydrogen sits inside the carbon of the receptor.
        let mut hydrogen = create_test_atom(1.0, 0.0, 0.0, "H", 0.4);
        hydrogen.epsilon = 0.0;
        hydrogen.rmin2 = 0.0;
        ligand.0.push(hydrogen);

        assert!((desolv_energy(&receptor, &ligand) - desolvation).abs() < 1e-12);
    }

    #[test]
    fn test_vdw_energy_far_atoms() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, "C", 0.0));

        let mut ligand = structure::Molecule::new();
        ligand.0.push(create_test_atom(20.0, 0.0, 0.0, "C", 0.0)); // Beyond cutoff (12Å)

        let energy = vdw_energy(&receptor, &ligand);
        assert_eq!(energy, 0.0, "Energy should be zero beyond cutoff");
    }

    #[test]
    fn test_vdw_energy_close_atoms() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, "C", 0.0));

        let mut ligand = structure::Molecule::new();
        ligand.0.push(create_test_atom(5.0, 0.0, 0.0, "C", 0.0)); // Within cutoff

        let energy = vdw_energy(&receptor, &ligand);
        assert!(energy.is_finite(), "Energy should be finite");
    }

    #[test]
    fn test_vdw_energy_very_close_atoms() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, "C", 0.0));

        let mut ligand = structure::Molecule::new();
        ligand.0.push(create_test_atom(1.0, 0.0, 0.0, "C", 0.0)); // Very close (clash)

        let energy = vdw_energy(&receptor, &ligand);
        // Soft-core potential should keep this finite
        assert!(energy.is_finite(), "Soft-core should prevent infinities");
        assert!(energy <= 500.0, "Energy should be capped at 500.0");
    }

    #[test]
    fn test_vdw_energy_has_a_repulsive_wall() {
        // SOFTCORE_ALPHA must stay below 0.5. At 0.5 and above the soft-core
        // potential is attractive at every distance, so two atoms on top of
        // each other score as well as two atoms far apart.
        let atom1 = create_test_atom(0.0, 0.0, 0.0, "C", 0.0);
        let atom2 = create_test_atom(0.0, 0.0, 0.0, "C", 0.0);
        let rmin = atom1.rmin2 + atom2.rmin2;

        let overlap = softcore_lj_potential(&atom1, &atom2, 0.0, SOFTCORE_ALPHA);
        let well = softcore_lj_potential(&atom1, &atom2, rmin, SOFTCORE_ALPHA);

        assert!(
            overlap > 0.0,
            "full overlap must cost energy, got {overlap}"
        );
        assert!(well < 0.0, "the well must stay favorable, got {well}");
    }

    #[test]
    fn test_desolv_energy_hydrophobic_burial() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, "C", 0.0)); // Hydrophobic carbon

        let mut ligand = structure::Molecule::new();
        // Add many atoms nearby to create burial
        for i in 0..15 {
            ligand.0.push(create_test_atom(
                3.0 * (i as f64).cos(),
                3.0 * (i as f64).sin(),
                0.0,
                "C",
                0.0,
            ));
        }

        let energy = desolv_energy(&receptor, &ligand);
        // Hydrophobic burial should be favorable (negative energy)
        assert!(
            energy < 0.0,
            "Burying hydrophobic carbon should be favorable"
        );
    }

    #[test]
    fn test_desolv_energy_hydrophilic_burial() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, "O", 0.0)); // Hydrophilic oxygen

        let mut ligand = structure::Molecule::new();
        // Add many atoms nearby to create burial
        for i in 0..15 {
            ligand.0.push(create_test_atom(
                3.0 * (i as f64).cos(),
                3.0 * (i as f64).sin(),
                0.0,
                "C",
                0.0,
            ));
        }

        let energy = desolv_energy(&receptor, &ligand);
        // Hydrophilic burial should be unfavorable (positive energy)
        assert!(
            energy > 0.0,
            "Burying hydrophilic oxygen should be unfavorable"
        );
    }

    /// Restraint pairs of chain A, the chain of `create_test_atom_resseq`.
    fn pairs(text: &str) -> Vec<restraints::Pair> {
        restraints::parse_pairs(text).unwrap()
    }

    fn create_test_atom_resseq(resseq: i16, x: f64, y: f64, z: f64) -> structure::Atom {
        structure::Atom {
            serial: 1,
            name: "CA".to_string(),
            altloc: ' ',
            resname: "ALA".to_string(),
            chainid: "A".to_string(),
            resseq,
            icode: ' ',
            x,
            y,
            z,
            occupancy: 1.0,
            tempfactor: 0.0,
            element: "C".to_string(),
            charge: 0.0,
            epsilon: -0.1,
            rmin2: 2.0,
        }
    }

    #[test]
    fn test_air_energy_ambiguous_empty() {
        let receptor = structure::Molecule::new();
        let ligand = structure::Molecule::new();
        let energy = air_energy_ambiguous(&[], &receptor, &ligand);
        assert_eq!(energy, 0.0);
    }

    #[test]
    fn test_air_energy_ambiguous_satisfied() {
        // Both directions close (1.5Å ≤ 4.0 AIR_UPPER_BOUND) → zero total penalty
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom_resseq(1, 0.0, 0.0, 0.0));
        let mut ligand = structure::Molecule::new();
        ligand.0.push(create_test_atom_resseq(10, 1.5, 0.0, 0.0));
        let restraints_list =
            restraints::create_ambiguous_restraints_from_pairs(&pairs("A.1:A.10"));
        let energy = air_energy_ambiguous(&restraints_list, &receptor, &ligand);
        assert_eq!(
            energy, 0.0,
            "Atoms within AIR_UPPER_BOUND should produce zero penalty"
        );
    }

    #[test]
    fn test_air_energy_ambiguous_violated() {
        // Both directions far (10.0Å > 4.0 AIR_UPPER_BOUND) → positive total penalty
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom_resseq(1, 0.0, 0.0, 0.0));
        let mut ligand = structure::Molecule::new();
        ligand.0.push(create_test_atom_resseq(10, 10.0, 0.0, 0.0));
        let restraints_list =
            restraints::create_ambiguous_restraints_from_pairs(&pairs("A.1:A.10"));
        let energy = air_energy_ambiguous(&restraints_list, &receptor, &ligand);
        assert!(
            energy > 0.0,
            "Atoms beyond AIR_UPPER_BOUND should produce positive penalty"
        );
    }

    #[test]
    fn test_air_energy_ambiguous_or_semantics() {
        // OR group [20, 21]: both close, so both directions satisfied → zero total penalty.
        // Verifies 1/r^6 sum correctly handles multiple OR-group members.
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom_resseq(10, 0.0, 0.0, 0.0));
        let mut ligand = structure::Molecule::new();
        ligand.0.push(create_test_atom_resseq(20, 1.5, 0.0, 0.0));
        ligand.0.push(create_test_atom_resseq(21, 1.8, 0.0, 0.0));
        let restraints_list =
            restraints::create_ambiguous_restraints_from_pairs(&pairs("A.10:A.20,A.10:A.21"));
        let energy = air_energy_ambiguous(&restraints_list, &receptor, &ligand);
        assert_eq!(
            energy, 0.0,
            "All OR-group members close → zero total penalty"
        );
    }

    #[test]
    fn test_satisfaction_ratio_ambiguous_empty() {
        let receptor = structure::Molecule::new();
        let ligand = structure::Molecule::new();
        let ratio = satisfaction_ratio_ambiguous(&[], &receptor, &ligand);
        assert_eq!(ratio, 0.0);
    }

    #[test]
    fn test_satisfaction_ratio_ambiguous_all_satisfied() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom_resseq(1, 0.0, 0.0, 0.0));
        let mut ligand = structure::Molecule::new();
        ligand.0.push(create_test_atom_resseq(10, 1.5, 0.0, 0.0));
        let restraints_list =
            restraints::create_ambiguous_restraints_from_pairs(&pairs("A.1:A.10"));
        let ratio = satisfaction_ratio_ambiguous(&restraints_list, &receptor, &ligand);
        assert_eq!(ratio, 1.0);
    }
}
