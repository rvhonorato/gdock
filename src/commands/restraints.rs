use super::{chains_of, or_exit, read_or_exit};
use crate::input::Input;

// These functions moved to `crate::restraints`, which also builds for wasm32.
use crate::restraints::{
    find_ambiguous_pairs, find_unambiguous_pairs, format_pairs, parse_tbl, Pair,
};

/// Generate restraints from interface contacts and print to stdout.
///
/// Uses HADDOCK-style cross-product: finds all receptor residues with any contact
/// to the ligand (active rec) and all ligand residues with any contact to the
/// receptor (active lig), then emits every active_rec × active_lig pair.
/// Each anchor gets the full active ligand set as its OR group, matching the
/// ambiguity semantics of HADDOCK AIR restraints.
pub fn generate_restraints(receptor_input: Input, ligand_input: Input, cutoff: f64) {
    let receptor = read_or_exit(&receptor_input);
    let ligand = read_or_exit(&ligand_input);

    println!(
        "{}",
        format_pairs(&find_ambiguous_pairs(&receptor, &ligand, cutoff))
    );
}

/// Generate unambiguous restraints: one closest-partner pair per receptor residue.
///
/// Unlike `generate_restraints` (which emits a cross-product of all active residues),
/// this selects only the single ligand residue that is closest (minimum heavy-atom
/// distance) to each receptor interface residue. The resulting pairs are tight
/// 1:1 restraints suitable for AmbiguousRestraint with a single-element OR group.
pub fn generate_restraints_unambig(receptor_input: Input, ligand_input: Input, cutoff: f64) {
    let receptor = read_or_exit(&receptor_input);
    let ligand = read_or_exit(&ligand_input);

    println!(
        "{}",
        format_pairs(&find_unambiguous_pairs(&receptor, &ligand, cutoff))
    );
}

/// Read a HADDOCK AIR `.tbl` file into restraint pairs. The two inputs give
/// the chains of each partner.
///
/// See [`parse_tbl`] for the rules. Exits the process on an error, and warns
/// about the pairs that the reader dropped.
pub fn tbl_to_pairs(tbl_file: &str, receptor: &Input, ligand: &Input) -> Vec<Pair> {
    let content = or_exit(
        std::fs::read_to_string(tbl_file)
            .map_err(|e| format!("cannot read TBL file '{tbl_file}': {e}")),
    );
    let receptor_chains = chains_of(receptor);
    let ligand_chains = chains_of(ligand);
    let found = or_exit(
        parse_tbl(&content, &receptor_chains, &ligand_chains)
            .map_err(|e| format!("{e} in '{tbl_file}'")),
    );

    let partners = format!(
        "the receptor ({}) and the ligand ({})",
        receptor_chains.join(", "),
        ligand_chains.join(", ")
    );
    if found.dropped > 0 {
        eprintln!(
            "Warning: {} restraints of '{tbl_file}' name a chain that is not of {partners}",
            found.dropped
        );
    }
    if found.pairs.is_empty() {
        eprintln!("Warning: '{tbl_file}' holds no restraint between {partners}");
    }
    found.pairs
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::restraints::find_interface_pairs;
    use crate::structure::read_structure;

    #[test]
    fn test_find_interface_pairs_with_test_data() {
        let receptor = read_structure("data/2oob.cif.gz", &["A"]).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", &["B"]).unwrap();

        let pairs = find_interface_pairs(&receptor, &ligand, 5.0);

        // Should find some interface pairs
        assert!(!pairs.is_empty(), "Should find interface pairs");

        // All pairs should be sorted
        let mut sorted = pairs.clone();
        sorted.sort();
        assert_eq!(pairs, sorted, "Pairs should be sorted");
    }

    #[test]
    fn test_find_interface_pairs_cutoff_effect() {
        let receptor = read_structure("data/2oob.cif.gz", &["A"]).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", &["B"]).unwrap();

        let pairs_5a = find_interface_pairs(&receptor, &ligand, 5.0);
        let pairs_10a = find_interface_pairs(&receptor, &ligand, 10.0);

        // Larger cutoff should find more or equal pairs
        assert!(
            pairs_10a.len() >= pairs_5a.len(),
            "10Å cutoff should find >= pairs than 5Å"
        );
    }

    #[test]
    fn test_find_unambiguous_pairs_one_per_receptor_residue() {
        let receptor = read_structure("data/2oob.cif.gz", &["A"]).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", &["B"]).unwrap();

        let unambig = find_unambiguous_pairs(&receptor, &ligand, 5.0);

        // Each receptor residue must appear exactly once
        let mut rec_residues: Vec<String> = unambig.iter().map(|(r, _)| r.to_string()).collect();
        let original_len = rec_residues.len();
        rec_residues.dedup();
        assert_eq!(
            rec_residues.len(),
            original_len,
            "Each receptor residue should appear at most once"
        );

        // Result must be a subset of find_interface_pairs (every pair must be a valid contact)
        let all_pairs = find_interface_pairs(&receptor, &ligand, 5.0);
        for pair in &unambig {
            assert!(
                all_pairs.contains(pair),
                "the pair {}:{} must be an interface contact",
                pair.0,
                pair.1
            );
        }
    }

    #[test]
    fn test_find_unambiguous_pairs_fewer_than_ambig() {
        let receptor = read_structure("data/2oob.cif.gz", &["A"]).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", &["B"]).unwrap();

        let ambig = find_interface_pairs(&receptor, &ligand, 5.0);
        let unambig = find_unambiguous_pairs(&receptor, &ligand, 5.0);

        // Unambig yields at most one pair per receptor residue, so never more than ambig
        assert!(
            unambig.len() <= ambig.len(),
            "Unambig pairs ({}) should be <= interface pairs ({})",
            unambig.len(),
            ambig.len()
        );
        assert!(!unambig.is_empty(), "Should find at least one unambig pair");
    }
}
