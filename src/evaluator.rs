//! Evaluator module for calculating docking quality metrics.
//!
//! Provides the `Evaluator` struct which computes DockQ, RMSD, iRMSD, and Fnat
//! metrics by comparing docked poses against a reference structure.

use crate::structure::{self, ResidueId};
use std::collections::HashSet;

#[derive(Debug, Clone)]
pub struct Evaluator {
    // receptor: structure::Molecule,
    reference: structure::Molecule,
    interface: (HashSet<ResidueId>, HashSet<ResidueId>),
    reference_interface: structure::Molecule,
    receptor_interface: structure::Molecule,
    native_contacts: HashSet<Contact>,
}

#[derive(PartialEq, Debug, Hash, Eq, Clone)]
struct Contact {
    res_i: ResidueId,
    atom_i: String,
    res_j: ResidueId,
    atom_j: String,
}

#[derive(Debug, Clone, Copy)]
pub struct Metrics {
    pub rmsd: f64,
    pub irmsd: f64,
    pub fnat: f64,
    pub dockq: f64,
}

impl Metrics {
    pub fn rank(&self) -> String {
        if self.dockq >= 0.8 {
            "High".to_string()
        } else if self.dockq >= 0.5 {
            "Medium".to_string()
        } else {
            "Low".to_string()
        }
    }
}

impl Evaluator {
    pub fn new(receptor: structure::Molecule, reference: structure::Molecule) -> Evaluator {
        let interface = calculate_interface(&receptor, &reference);

        let receptor_interface = structure::filter_by_residues(&receptor, &interface.0);
        let reference_interface = structure::filter_by_residues(&reference, &interface.1);

        let native_contacts = calculate_contacts(&receptor_interface, &reference_interface)
            .into_iter()
            .collect();

        Evaluator {
            // receptor,
            reference,
            interface,
            reference_interface,
            receptor_interface,
            native_contacts,
        }
    }

    pub fn calc_metrics(&self, model: &structure::Molecule) -> Metrics {
        // Fnat and iRMSD both read the interface of the model, so build it once.
        let model_interface = structure::filter_by_residues(model, &self.interface.1);
        let fnat = self.calc_fnat(&model_interface);
        let irmsd = self.calc_irmsd(&model_interface);
        let rmsd = self.calc_rmsd(model);

        // Calculate DockQ using the same values
        let fnat_score = fnat;
        let irmsd_score = 1.0 / (1.0 + (irmsd / 1.5).powi(2));
        let lrmsd_score = 1.0 / (1.0 + (rmsd / 8.5).powi(2));
        let dockq = (fnat_score + irmsd_score + lrmsd_score) / 3.0;

        Metrics {
            rmsd,
            irmsd,
            fnat,
            dockq,
        }
    }

    fn calc_rmsd(&self, ligand: &structure::Molecule) -> f64 {
        // The receptor does not move, so we don't need to calculate over it,
        // then the RMSD here is the L-RMSD

        // Calculate the sum of squared distances between corresponding atoms
        let n = self.reference.0.len();
        if n == 0 {
            return 0.0;
        }
        let sum_squared_distances = &ligand
            .0
            .iter()
            .zip(self.reference.0.iter())
            .map(|(atom1, atom2)| atom1.distance_to(atom2))
            .sum::<f64>();
        (sum_squared_distances / n as f64).sqrt()
    }

    /// `ligand_interface` holds only the interface atoms, as
    /// `calc_metrics` filters them.
    fn calc_irmsd(&self, ligand_interface: &structure::Molecule) -> f64 {
        // The receptor does not move, so we don't need to calculate over it,
        // here we only need to calculate the rmsd between the reference and the ligand,
        // but only for the atoms that are in the interface.

        // Calculate the sum of squared distances between corresponding atoms
        let n = self.reference_interface.0.len();
        if n == 0 {
            return 0.0;
        }
        let sum_squared_distances = &ligand_interface
            .0
            .iter()
            .zip(self.reference_interface.0.iter())
            .map(|(atom1, atom2)| atom1.distance_to(atom2))
            .sum::<f64>();
        (sum_squared_distances / n as f64).sqrt()
    }

    /// `ligand_interface` holds only the interface atoms, which is how
    /// `native_contacts` was built.
    fn calc_fnat(&self, ligand_interface: &structure::Molecule) -> f64 {
        // Get the contact between this ligand interface and the receptor interface
        let docked_contacts = calculate_contacts(&self.receptor_interface, ligand_interface);

        // Check how many of the docked contacts are in the native contacts, this will be the common contacts
        let common_contacts = docked_contacts
            .iter()
            .filter(|c| self.native_contacts.contains(c))
            .count();

        // Calculate the FNAT
        if self.native_contacts.is_empty() {
            return 0.0;
        }
        common_contacts as f64 / self.native_contacts.len() as f64
    }
}

fn calculate_contacts(
    receptor: &structure::Molecule,
    ligand: &structure::Molecule,
) -> Vec<Contact> {
    // The keys of the ligand atoms are read once per receptor atom, so build
    // them before the loops.
    let ligand_ids: Vec<ResidueId> = ligand.0.iter().map(|atom| atom.residue_id()).collect();
    let mut native_contacts: Vec<Contact> = Vec::new();
    for atom in &receptor.0 {
        let res_i = atom.residue_id();
        for (ref_atom, res_j) in ligand.0.iter().zip(ligand_ids.iter()) {
            let distance = atom.distance_to(ref_atom);
            if distance <= 5.0 {
                let c = Contact {
                    res_i: res_i.clone(),
                    atom_i: atom.name.to_string(),
                    res_j: res_j.clone(),
                    atom_j: ref_atom.name.to_string(),
                };
                native_contacts.push(c);
            }
        }
    }
    native_contacts
}
// Check which residues are in contact between the receptor and the reference
fn calculate_interface(
    receptor: &structure::Molecule,
    reference: &structure::Molecule,
) -> (HashSet<ResidueId>, HashSet<ResidueId>) {
    let mut receptor_interface: HashSet<ResidueId> = HashSet::new();
    let mut reference_interface: HashSet<ResidueId> = HashSet::new();
    let reference_ids: Vec<ResidueId> = reference.0.iter().map(|a| a.residue_id()).collect();
    for atom in &receptor.0 {
        let res_i = atom.residue_id();
        for (ref_atom, res_j) in reference.0.iter().zip(reference_ids.iter()) {
            let distance = atom.distance_to(ref_atom);
            if distance <= 5.0 {
                receptor_interface.insert(res_i.clone());
                reference_interface.insert(res_j.clone());
            }
        }
    }
    (receptor_interface, reference_interface)
}

/// Result of clash analysis
#[derive(Debug)]
pub struct ClashResult {
    /// Number of atom pairs within 2Å (clashes)
    pub clashes: usize,
    /// Number of atom pairs within 5Å (interface contacts)
    pub interface_contacts: usize,
    /// Percentage of interface contacts that are clashes
    pub clash_percentage: f64,
}

/// Calculate clashes between receptor and ligand
/// Interface: atom pairs within 5Å
/// Clash: atom pairs within 2Å
pub fn calculate_clashes(
    receptor: &structure::Molecule,
    ligand: &structure::Molecule,
) -> ClashResult {
    let mut clashes = 0;
    let mut interface_contacts = 0;

    for rec_atom in &receptor.0 {
        for lig_atom in &ligand.0 {
            let distance = rec_atom.distance_to(lig_atom);
            if distance <= 5.0 {
                interface_contacts += 1;
                if distance < 2.0 {
                    clashes += 1;
                }
            }
        }
    }

    let clash_percentage = if interface_contacts > 0 {
        (clashes as f64 / interface_contacts as f64) * 100.0
    } else {
        0.0
    };

    ClashResult {
        clashes,
        interface_contacts,
        clash_percentage,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn create_test_atom(x: f64, y: f64, z: f64, resseq: i16, chainid: &str) -> structure::Atom {
        structure::Atom {
            serial: 1,
            name: "CA".to_string(),
            altloc: ' ',
            resname: "ALA".to_string(),
            chainid: chainid.to_string(),
            resseq,
            icode: ' ',
            x,
            y,
            z,
            occupancy: 1.0,
            tempfactor: 0.0,
            element: "C".to_string(),
            charge: 0.0,
            vdw_radius: 1.7,
            epsilon: -0.1,
            rmin2: 2.0,
            eps_1_4: -0.1,
            rmin2_1_4: 1.9,
        }
    }

    fn contact(chain_i: &str, res_i: i16, chain_j: &str, res_j: i16) -> Contact {
        Contact {
            res_i: ResidueId::new(chain_i, res_i, ' '),
            atom_i: "CA".to_string(),
            res_j: ResidueId::new(chain_j, res_j, ' '),
            atom_j: "CA".to_string(),
        }
    }

    #[test]
    fn test_contact_equality() {
        assert_eq!(contact("A", 1, "B", 10), contact("A", 1, "B", 10));
    }

    #[test]
    fn a_contact_of_another_chain_is_another_contact() {
        assert_ne!(contact("A", 1, "B", 10), contact("C", 1, "B", 10));
    }

    #[test]
    fn test_metrics_rank_high() {
        let metrics = Metrics {
            rmsd: 1.0,
            irmsd: 0.5,
            fnat: 0.9,
            dockq: 0.85,
        };

        assert_eq!(metrics.rank(), "High");
    }

    #[test]
    fn test_metrics_rank_medium() {
        let metrics = Metrics {
            rmsd: 3.0,
            irmsd: 2.0,
            fnat: 0.6,
            dockq: 0.6,
        };

        assert_eq!(metrics.rank(), "Medium");
    }

    #[test]
    fn test_metrics_rank_low() {
        let metrics = Metrics {
            rmsd: 10.0,
            irmsd: 8.0,
            fnat: 0.2,
            dockq: 0.3,
        };

        assert_eq!(metrics.rank(), "Low");
    }

    #[test]
    fn test_calculate_contacts_within_distance() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, 1, "A"));

        let mut ligand = structure::Molecule::new();
        ligand.0.push(create_test_atom(3.0, 0.0, 0.0, 10, "B")); // Within 5.0Å

        let contacts = calculate_contacts(&receptor, &ligand);

        assert_eq!(contacts.len(), 1);
        assert_eq!(contacts[0].res_i, ResidueId::new("A", 1, ' '));
        assert_eq!(contacts[0].res_j, ResidueId::new("B", 10, ' '));
    }

    #[test]
    fn test_calculate_contacts_beyond_distance() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, 1, "A"));

        let mut ligand = structure::Molecule::new();
        ligand.0.push(create_test_atom(10.0, 0.0, 0.0, 10, "B")); // Beyond 5.0Å

        let contacts = calculate_contacts(&receptor, &ligand);

        assert_eq!(contacts.len(), 0);
    }

    #[test]
    fn test_calculate_interface() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, 1, "A"));
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, 2, "A"));
        receptor.0.push(create_test_atom(20.0, 0.0, 0.0, 3, "A")); // Far away

        let mut reference = structure::Molecule::new();
        reference.0.push(create_test_atom(3.0, 0.0, 0.0, 10, "B")); // Close to res 1 and 2

        let (receptor_interface, reference_interface) = calculate_interface(&receptor, &reference);

        assert_eq!(receptor_interface.len(), 2); // Res 1 and 2
        assert!(receptor_interface.contains(&ResidueId::new("A", 1, ' ')));
        assert!(receptor_interface.contains(&ResidueId::new("A", 2, ' ')));
        assert!(!receptor_interface.contains(&ResidueId::new("A", 3, ' ')));

        assert_eq!(reference_interface.len(), 1); // Res 10
        assert!(reference_interface.contains(&ResidueId::new("B", 10, ' ')));
    }

    #[test]
    fn the_interface_tells_two_chains_of_one_number_apart() {
        // Both chains of the receptor number from 1. Only the chain H residue
        // is at the interface, so the chain L residue of the same number must
        // stay out of the set.
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, 1, "H"));
        receptor.0.push(create_test_atom(20.0, 0.0, 0.0, 1, "L"));

        let mut reference = structure::Molecule::new();
        reference.0.push(create_test_atom(3.0, 0.0, 0.0, 10, "B"));

        let (receptor_interface, _) = calculate_interface(&receptor, &reference);

        assert_eq!(receptor_interface.len(), 1);
        assert!(receptor_interface.contains(&ResidueId::new("H", 1, ' ')));
    }

    #[test]
    fn test_evaluator_creation() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, 1, "A"));

        let mut reference = structure::Molecule::new();
        reference.0.push(create_test_atom(3.0, 0.0, 0.0, 10, "B"));

        let evaluator = Evaluator::new(receptor, reference);

        assert_eq!(evaluator.interface.0.len(), 1); // Receptor has 1 interface residue
        assert_eq!(evaluator.interface.1.len(), 1); // Reference has 1 interface residue
    }

    #[test]
    fn test_calc_rmsd_identical() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, 1, "A"));

        let mut reference = structure::Molecule::new();
        reference.0.push(create_test_atom(3.0, 0.0, 0.0, 10, "B"));

        let evaluator = Evaluator::new(receptor, reference.clone());

        // Same as reference
        let rmsd = evaluator.calc_rmsd(&reference);
        assert_eq!(rmsd, 0.0, "RMSD should be 0 for identical structures");
    }

    #[test]
    fn test_calc_rmsd_different() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, 1, "A"));

        let mut reference = structure::Molecule::new();
        reference.0.push(create_test_atom(3.0, 0.0, 0.0, 10, "B"));

        let evaluator = Evaluator::new(receptor, reference);

        let mut ligand = structure::Molecule::new();
        ligand.0.push(create_test_atom(6.0, 0.0, 0.0, 10, "B")); // 3Å away from reference

        let rmsd = evaluator.calc_rmsd(&ligand);
        // RMSD calculation: sqrt(sum_of_distances / n)
        // For single atom 3Å apart: sqrt(3.0 / 1) = sqrt(3.0) ≈ 1.732
        assert!(
            (rmsd - 3.0_f64.sqrt()).abs() < 1e-10,
            "RMSD should be sqrt(3.0)"
        );
    }

    #[test]
    fn test_calc_fnat_perfect() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, 1, "A"));

        let mut reference = structure::Molecule::new();
        reference.0.push(create_test_atom(3.0, 0.0, 0.0, 10, "B"));

        let evaluator = Evaluator::new(receptor, reference.clone());

        // Identical to reference - should have 100% native contacts
        let fnat = evaluator.calc_fnat(&reference);
        assert_eq!(fnat, 1.0, "FNAT should be 1.0 for identical structures");
    }

    #[test]
    fn test_calc_fnat_no_contacts() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, 1, "A"));

        let mut reference = structure::Molecule::new();
        reference.0.push(create_test_atom(3.0, 0.0, 0.0, 10, "B"));

        let evaluator = Evaluator::new(receptor, reference);

        let mut ligand = structure::Molecule::new();
        ligand.0.push(create_test_atom(20.0, 0.0, 0.0, 10, "B")); // Far away - no contacts

        let fnat = evaluator.calc_fnat(&ligand);
        assert_eq!(fnat, 0.0, "FNAT should be 0.0 for no contacts");
    }

    #[test]
    fn test_calc_metrics_complete() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, 1, "A"));

        let mut reference = structure::Molecule::new();
        reference.0.push(create_test_atom(3.0, 0.0, 0.0, 10, "B"));

        let evaluator = Evaluator::new(receptor, reference.clone());

        let metrics = evaluator.calc_metrics(&reference);

        assert_eq!(metrics.rmsd, 0.0);
        assert_eq!(metrics.irmsd, 0.0);
        assert_eq!(metrics.fnat, 1.0);
        assert!(
            metrics.dockq > 0.9,
            "DockQ should be high for native structure"
        );
    }

    #[test]
    fn test_dockq_calculation() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, 1, "A"));

        let mut reference = structure::Molecule::new();
        reference.0.push(create_test_atom(3.0, 0.0, 0.0, 10, "B"));

        let evaluator = Evaluator::new(receptor, reference.clone());

        let metrics = evaluator.calc_metrics(&reference);

        // DockQ = (fnat + 1/(1+(irmsd/1.5)^2) + 1/(1+(lrmsd/8.5)^2)) / 3
        // For perfect match: (1 + 1 + 1) / 3 = 1.0
        assert!(
            (metrics.dockq - 1.0).abs() < 1e-10,
            "DockQ should be 1.0 for perfect match"
        );
    }

    #[test]
    fn test_calculate_clashes_no_clash() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, 1, "A"));

        let mut ligand = structure::Molecule::new();
        ligand.0.push(create_test_atom(3.0, 0.0, 0.0, 10, "B")); // 3Å apart - in interface but no clash

        let result = calculate_clashes(&receptor, &ligand);

        assert_eq!(result.interface_contacts, 1);
        assert_eq!(result.clashes, 0);
        assert_eq!(result.clash_percentage, 0.0);
    }

    #[test]
    fn test_calculate_clashes_with_clash() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, 1, "A"));

        let mut ligand = structure::Molecule::new();
        ligand.0.push(create_test_atom(1.5, 0.0, 0.0, 10, "B")); // 1.5Å apart - clash!

        let result = calculate_clashes(&receptor, &ligand);

        assert_eq!(result.interface_contacts, 1);
        assert_eq!(result.clashes, 1);
        assert_eq!(result.clash_percentage, 100.0);
    }

    #[test]
    fn test_calculate_clashes_mixed() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, 1, "A"));
        receptor.0.push(create_test_atom(0.0, 4.0, 0.0, 2, "A"));

        let mut ligand = structure::Molecule::new();
        ligand.0.push(create_test_atom(1.0, 0.0, 0.0, 10, "B")); // 1Å from atom 1 (clash), ~4.1Å from atom 2 (interface)
        ligand.0.push(create_test_atom(0.0, 1.0, 0.0, 11, "B")); // 1Å from atom 1 (clash), 3Å from atom 2 (interface)

        let result = calculate_clashes(&receptor, &ligand);

        // Atom pairs within 5Å: (1,10), (1,11), (2,10), (2,11)
        assert_eq!(result.interface_contacts, 4);
        // Clashes (<2Å): (1,10) at 1Å, (1,11) at 1Å
        assert_eq!(result.clashes, 2);
        assert_eq!(result.clash_percentage, 50.0);
    }

    #[test]
    fn test_calculate_clashes_no_interface() {
        let mut receptor = structure::Molecule::new();
        receptor.0.push(create_test_atom(0.0, 0.0, 0.0, 1, "A"));

        let mut ligand = structure::Molecule::new();
        ligand.0.push(create_test_atom(10.0, 0.0, 0.0, 10, "B")); // 10Å apart - not in interface

        let result = calculate_clashes(&receptor, &ligand);

        assert_eq!(result.interface_contacts, 0);
        assert_eq!(result.clashes, 0);
        assert_eq!(result.clash_percentage, 0.0);
    }
}
