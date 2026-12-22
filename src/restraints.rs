use std::collections::{BTreeMap, BTreeSet, HashSet};

use crate::structure::{self, Atom, Molecule, ResidueId};

/// One restraint pair: a receptor residue and a ligand residue.
pub type Pair = (ResidueId, ResidueId);

/// A HADDOCK-style ambiguous restraint: one anchor residue against an OR group.
///
/// The restraint is satisfied when the effective distance `deff` (1/r^6 sum over
/// all heavy-atom pairs) falls below `AIR_UPPER_BOUND`. Restraints are always
/// created in pairs (receptor-anchored + ligand-anchored) by
/// `create_ambiguous_restraints_from_pairs` to replicate HADDOCK's bidirectional scoring.
#[derive(Debug, Clone)]
pub struct AmbiguousRestraint {
    pub anchor: ResidueId,
    pub or_group: Vec<ResidueId>,
    anchor_on_receptor: bool,
}

/// Tell if an atom belongs to a residue, without building a key for it.
///
/// This runs for every atom of a partner, for every restraint, for every
/// decoy, so it tests the number first: that rejects almost every atom before
/// the chain is compared.
fn atom_of_residue(atom: &Atom, residue: &ResidueId) -> bool {
    atom.resseq == residue.resseq && atom.icode == residue.icode && atom.chainid == residue.chain
}

impl AmbiguousRestraint {
    /// Compute deff = [Σ_j Σ_a Σ_b 1/r_ab^6]^(-1/6) over all heavy-atom pairs
    /// between the anchor residue and every OR-group residue.
    /// Returns `None` when no heavy atoms are found (anchor or OR group missing).
    pub fn compute_deff(
        &self,
        receptor: &structure::Molecule,
        ligand: &structure::Molecule,
    ) -> Option<f64> {
        let (anchor_mol, or_mol) = if self.anchor_on_receptor {
            (receptor, ligand)
        } else {
            (ligand, receptor)
        };
        let anchor_atoms: Vec<&structure::Atom> = anchor_mol
            .0
            .iter()
            .filter(|a| atom_of_residue(a, &self.anchor) && a.element.trim() != "H")
            .collect();
        if anchor_atoms.is_empty() {
            return None;
        }
        let mut sum = 0.0_f64;
        for or_residue in &self.or_group {
            for b in or_mol
                .0
                .iter()
                .filter(|b| atom_of_residue(b, or_residue) && b.element.trim() != "H")
            {
                for a in &anchor_atoms {
                    let d = structure::distance(a, b).max(0.1);
                    sum += 1.0 / d.powi(6);
                }
            }
        }
        if sum <= 0.0 {
            return None;
        }
        Some(sum.powf(-1.0 / 6.0))
    }

    pub fn is_satisfied(
        &self,
        receptor: &structure::Molecule,
        ligand: &structure::Molecule,
    ) -> bool {
        self.compute_deff(receptor, ligand)
            .map(|deff| deff <= crate::constants::AIR_UPPER_BOUND)
            .unwrap_or(false)
    }
}

/// Create ambiguous restraints from restraint pairs.
///
/// Produces bidirectional restraints (HADDOCK-style): one receptor-anchored restraint
/// per unique receptor residue and one ligand-anchored restraint per unique ligand
/// residue. Both directions are scored independently, matching HADDOCK's behaviour
/// where active residues on both chains incur a penalty if not at the interface.
pub fn create_ambiguous_restraints_from_pairs(pairs: &[Pair]) -> Vec<AmbiguousRestraint> {
    let mut result = group_into_restraints(pairs.iter().map(|(r, l)| (r, l)), true);
    result.extend(group_into_restraints(
        pairs.iter().map(|(r, l)| (l, r)),
        false,
    ));
    result
}

/// Group the partners of each anchor into one restraint. The maps sort the
/// anchors and their OR groups, so the result does not depend on the input
/// order.
fn group_into_restraints<'a>(
    pairs: impl Iterator<Item = (&'a ResidueId, &'a ResidueId)>,
    anchor_on_receptor: bool,
) -> Vec<AmbiguousRestraint> {
    let mut groups: BTreeMap<&ResidueId, BTreeSet<&ResidueId>> = BTreeMap::new();
    for (anchor, partner) in pairs {
        groups.entry(anchor).or_default().insert(partner);
    }
    groups
        .into_iter()
        .map(|(anchor, or_group)| AmbiguousRestraint {
            anchor: anchor.clone(),
            or_group: or_group.into_iter().cloned().collect(),
            anchor_on_receptor,
        })
        .collect()
}

/// Group the heavy atoms of a molecule by residue. The map sorts the
/// residues, so every finder gives its pairs in one order.
///
/// "Heavy" is every atom whose name does not start with H, which is the rule
/// the restraint finders have always used.
fn heavy_atoms_by_residue(molecule: &Molecule) -> BTreeMap<ResidueId, Vec<&Atom>> {
    let mut residues: BTreeMap<ResidueId, Vec<&Atom>> = BTreeMap::new();
    for atom in &molecule.0 {
        if !atom.name.starts_with('H') {
            residues.entry(atom.residue_id()).or_default().push(atom);
        }
    }
    residues
}

/// Tell if two atom groups hold a pair of atoms within the cutoff. It stops at
/// the first such pair, and it compares squared distances, so it takes no
/// square root.
fn any_within(a: &[&Atom], b: &[&Atom], cutoff: f64) -> bool {
    let limit = cutoff * cutoff;
    a.iter().any(|atom_a| {
        b.iter().any(|atom_b| {
            let dx = atom_a.x - atom_b.x;
            let dy = atom_a.y - atom_b.y;
            let dz = atom_a.z - atom_b.z;
            dx * dx + dy * dy + dz * dz <= limit
        })
    })
}

/// The shortest distance between two atom groups.
fn min_distance(a: &[&Atom], b: &[&Atom]) -> f64 {
    a.iter()
        .flat_map(|atom_a| {
            b.iter()
                .map(move |atom_b| structure::distance(atom_a, atom_b))
        })
        .fold(f64::INFINITY, f64::min)
}

/// Find interface residue pairs between receptor and ligand within a distance
/// cutoff. Each pair is a receptor residue and a ligand residue in contact.
pub fn find_interface_pairs(receptor: &Molecule, ligand: &Molecule, cutoff: f64) -> Vec<Pair> {
    let rec_residues = heavy_atoms_by_residue(receptor);
    let lig_residues = heavy_atoms_by_residue(ligand);

    let mut pairs: Vec<Pair> = Vec::new();
    for (rec_id, rec_atoms) in &rec_residues {
        for (lig_id, lig_atoms) in &lig_residues {
            if any_within(rec_atoms, lig_atoms, cutoff) {
                pairs.push((rec_id.clone(), lig_id.clone()));
            }
        }
    }

    pairs
}

/// Find HADDOCK-style ambiguous pairs: the cross-product of the interface residues.
///
/// Every receptor residue in contact with the ligand is paired with every
/// ligand residue in contact with the receptor.
pub fn find_ambiguous_pairs(receptor: &Molecule, ligand: &Molecule, cutoff: f64) -> Vec<Pair> {
    let interface_pairs = find_interface_pairs(receptor, ligand, cutoff);

    let active_rec: BTreeSet<&ResidueId> = interface_pairs.iter().map(|(r, _)| r).collect();
    let active_lig: BTreeSet<&ResidueId> = interface_pairs.iter().map(|(_, l)| l).collect();

    let mut pairs = Vec::with_capacity(active_rec.len() * active_lig.len());
    for r in &active_rec {
        for l in &active_lig {
            pairs.push(((*r).clone(), (*l).clone()));
        }
    }
    pairs
}

/// Like `find_interface_pairs` but returns only the single closest ligand partner
/// per receptor residue (minimum heavy-atom distance).
///
/// Use this to generate unambiguous 1:1 restraints where the GA must bring a
/// specific receptor residue close to a specific ligand residue, rather than
/// satisfying any member of a large OR group.
pub fn find_unambiguous_pairs(receptor: &Molecule, ligand: &Molecule, cutoff: f64) -> Vec<Pair> {
    let rec_residues = heavy_atoms_by_residue(receptor);
    let lig_residues = heavy_atoms_by_residue(ligand);

    let mut pairs: Vec<Pair> = Vec::new();
    for (rec_id, rec_atoms) in &rec_residues {
        let closest = lig_residues
            .iter()
            .map(|(lig_id, lig_atoms)| (lig_id, min_distance(rec_atoms, lig_atoms)))
            .filter(|(_, distance)| *distance <= cutoff)
            .min_by(|(_, a), (_, b)| a.total_cmp(b));
        if let Some((lig_id, _)) = closest {
            pairs.push((rec_id.clone(), lig_id.clone()));
        }
    }

    pairs
}

/// Write each pair as two residue names, each in the `A.3` form. The bindings
/// move a pair this way.
pub fn pairs_to_names(pairs: &[Pair]) -> Vec<(String, String)> {
    pairs
        .iter()
        .map(|(rec, lig)| (rec.to_string(), lig.to_string()))
        .collect()
}

/// Read pairs from two residue names each, as [`pairs_to_names`] writes them.
pub fn pairs_from_names(names: Vec<(String, String)>) -> Result<Vec<Pair>, String> {
    names
        .into_iter()
        .map(|(rec, lig)| Ok((rec.parse()?, lig.parse()?)))
        .collect()
}

/// Write pairs in the `A.3:B.6,A.4:B.7` form that [`parse_pairs`] reads.
pub fn format_pairs(pairs: &[Pair]) -> String {
    pairs
        .iter()
        .map(|(rec, lig)| format!("{rec}:{lig}"))
        .collect::<Vec<String>>()
        .join(",")
}

/// Read pairs from the `A.3:B.6,A.4:B.7` form. A newline separates pairs the
/// same way as a comma, so a file of one pair to a line reads too.
///
/// The chain is always needed: a bare `3:6` is an error. Two gdock versions
/// would otherwise write the same text with two meanings.
pub fn parse_pairs(text: &str) -> Result<Vec<Pair>, String> {
    text.split([',', '\n'])
        .map(str::trim)
        .filter(|pair| !pair.is_empty())
        .map(|pair| {
            let (rec, lig) = pair.split_once(':').ok_or_else(|| {
                format!("bad restraint pair '{pair}', expected a form like A.3:B.6")
            })?;
            Ok((rec.parse()?, lig.parse()?))
        })
        .collect()
}

fn is_word_char(c: char) -> bool {
    c.is_alphanumeric() || c == '_'
}

/// Split the text on the word `assign` (any case) and drop the part before the first one.
///
/// This is a hand-written parser: the `regex` crate adds about 1 MB to the wasm build.
fn split_assign_blocks(text: &str) -> Vec<&str> {
    const WORD: &str = "assign";
    let lower = text.to_ascii_lowercase();
    let mut blocks = Vec::new();
    let mut block_start: Option<usize> = None;
    let mut from = 0;
    while let Some(found) = lower[from..].find(WORD) {
        let at = from + found;
        let end = at + WORD.len();
        let before_ok = !lower[..at].chars().next_back().is_some_and(is_word_char);
        let after_ok = !lower[end..].chars().next().is_some_and(is_word_char);
        if before_ok && after_ok {
            if let Some(start) = block_start {
                blocks.push(&text[start..at]);
            }
            block_start = Some(end);
        }
        from = end;
    }
    if let Some(start) = block_start {
        blocks.push(&text[start..]);
    }
    blocks
}

/// Read one selection group: `resid N and segid X` or `segid X and resid N`.
///
/// The segid is the chain of the residue. A selection with no segid gives
/// `None`: the chain is never guessed.
fn parse_selection(group: &str) -> Option<ResidueId> {
    let words: Vec<&str> = group.split_whitespace().collect();
    let is_resid = |w: &str| w.eq_ignore_ascii_case("resid") || w.eq_ignore_ascii_case("resi");
    let is_word = |w: &str| !w.is_empty() && w.chars().all(is_word_char);
    let [a, b, and, c, d] = words[..] else {
        return None;
    };
    if !and.eq_ignore_ascii_case("and") {
        return None;
    }
    let (resi, segid) = if is_resid(a) && c.eq_ignore_ascii_case("segid") {
        (b, d)
    } else if a.eq_ignore_ascii_case("segid") && is_resid(c) {
        (d, b)
    } else {
        return None;
    };
    if !is_word(segid) || resi.is_empty() || !resi.chars().all(|c| c.is_ascii_digit()) {
        return None;
    }
    Some(ResidueId::new(
        &segid.to_uppercase(),
        resi.parse().ok()?,
        ' ',
    ))
}

/// Extract the residues of one assign block's text.
///
/// Handles both `(resid N and segid X)` and `(segid X and resid N)` forms,
/// and accepts the `resi` abbreviation used by some HADDOCK versions.
/// Only the innermost parentheses are read.
fn parse_selections(block: &str) -> Vec<ResidueId> {
    let mut found = Vec::new();
    let mut open: Option<usize> = None;
    for (i, c) in block.char_indices() {
        match c {
            '(' => open = Some(i + 1),
            ')' => {
                if let Some(start) = open.take() {
                    found.extend(parse_selection(&block[start..i]));
                }
            }
            _ => {}
        }
    }
    found
}

/// Tell if the chain of a residue belongs to a partner. The comparison ignores
/// case, because a `.tbl` writes the segid as it likes, and it gives back the
/// chain as the caller spells it: that spelling is the one the atoms have.
fn in_partner<'a>(residue: &ResidueId, chains: &'a [impl AsRef<str>]) -> Option<&'a str> {
    chains
        .iter()
        .map(AsRef::as_ref)
        .find(|chain| chain.eq_ignore_ascii_case(&residue.chain))
}

/// The same residue, with the chain as the partner spells it.
fn with_chain(residue: &ResidueId, chain: &str) -> ResidueId {
    ResidueId::new(chain, residue.resseq, residue.icode)
}

/// What a `.tbl` file gives: the pairs, and how many the reader dropped.
#[derive(Debug, Clone)]
pub struct TblPairs {
    pub pairs: Vec<Pair>,
    /// Pairs whose two chains are not one of each partner. The caller reports
    /// them: a library function has no terminal to write to, and wasm has no
    /// stderr at all.
    pub dropped: usize,
}

/// Parse the text of a HADDOCK AIR `.tbl` file into restraint pairs.
///
/// The caller gives the chains of each partner, because the file alone cannot
/// say which segid belongs to which partner: a receptor of two chains writes
/// three segids. The segid of each selection is the chain of its residue.
///
/// Only residues that appear as anchors are active; passive OR-group members
/// (never anchors) are dropped. A pair whose two chains are not one of each
/// partner is dropped too. The result holds the count of those, so the caller
/// can report it: a wrong chain list must not look like an empty interface.
pub fn parse_tbl(
    content: &str,
    receptor_chains: &[impl AsRef<str>],
    ligand_chains: &[impl AsRef<str>],
) -> Result<TblPairs, String> {
    let stripped: String = content
        .lines()
        .map(|line| {
            if let Some(pos) = line.find('!') {
                &line[..pos]
            } else {
                line
            }
        })
        .collect::<Vec<_>>()
        .join("\n");

    let blocks = split_assign_blocks(&stripped);
    let parsed: Vec<Vec<ResidueId>> = blocks.iter().map(|b| parse_selections(b)).collect();

    if parsed.iter().all(|sels| sels.len() < 2) {
        return Err("the file holds no restraint with two residues".to_string());
    }

    // First pass: every anchor is active.
    let active: HashSet<&ResidueId> = parsed.iter().filter_map(|sels| sels.first()).collect();

    // Second pass: keep a pair when both residues are active, and when one
    // residue is of each partner.
    let mut pairs: Vec<Pair> = Vec::new();
    let mut dropped = 0;
    for sels in &parsed {
        let Some(anchor) = sels.first() else {
            continue;
        };
        for partner in &sels[1..] {
            if !active.contains(partner) {
                continue;
            }
            let as_written = (
                in_partner(anchor, receptor_chains),
                in_partner(partner, ligand_chains),
            );
            let turned_around = (
                in_partner(partner, receptor_chains),
                in_partner(anchor, ligand_chains),
            );
            match (as_written, turned_around) {
                ((Some(rec), Some(lig)), _) => {
                    pairs.push((with_chain(anchor, rec), with_chain(partner, lig)))
                }
                (_, (Some(rec), Some(lig))) => {
                    pairs.push((with_chain(partner, rec), with_chain(anchor, lig)))
                }
                _ => dropped += 1,
            }
        }
    }

    pairs.sort();
    pairs.dedup();

    Ok(TblPairs { pairs, dropped })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn residue(text: &str) -> ResidueId {
        text.parse().unwrap()
    }

    fn pairs(list: &[&str]) -> Vec<Pair> {
        parse_pairs(&list.join(",")).unwrap()
    }

    /// A heavy atom of chain `chain`, residue `resseq`.
    fn atom(chain: &str, resseq: i16, x: f64, y: f64, z: f64) -> Atom {
        Atom {
            name: "CA".to_string(),
            resname: "ALA".to_string(),
            chainid: chain.to_string(),
            resseq,
            element: "C".to_string(),
            x,
            y,
            z,
            ..Atom::new()
        }
    }

    #[test]
    fn create_ambiguous_makes_one_restraint_for_each_side() {
        // One pair gives a receptor-anchored and a ligand-anchored restraint.
        let restraints = create_ambiguous_restraints_from_pairs(&pairs(&["A.1:B.10"]));

        assert_eq!(restraints.len(), 2);
        assert_eq!(restraints[0].anchor, residue("A.1"));
        assert_eq!(restraints[0].or_group, vec![residue("B.10")]);
        assert!(restraints[0].anchor_on_receptor);
        assert_eq!(restraints[1].anchor, residue("B.10"));
        assert_eq!(restraints[1].or_group, vec![residue("A.1")]);
        assert!(!restraints[1].anchor_on_receptor);
    }

    #[test]
    fn create_ambiguous_groups_the_partners_of_one_anchor() {
        let restraints =
            create_ambiguous_restraints_from_pairs(&pairs(&["A.10:B.20", "A.10:B.21"]));

        assert_eq!(restraints.len(), 3);
        assert_eq!(restraints[0].anchor, residue("A.10"));
        assert_eq!(
            restraints[0].or_group,
            vec![residue("B.20"), residue("B.21")]
        );
    }

    #[test]
    fn create_ambiguous_keeps_the_chains_apart() {
        // Residue 10 of chain H and residue 10 of chain L are two anchors.
        let restraints =
            create_ambiguous_restraints_from_pairs(&pairs(&["H.10:A.20", "L.10:A.20"]));

        let anchors: Vec<String> = restraints.iter().map(|r| r.anchor.to_string()).collect();
        assert_eq!(anchors, ["H.10", "L.10", "A.20"]);
        assert_eq!(
            restraints[2].or_group,
            vec![residue("H.10"), residue("L.10")]
        );
    }

    #[test]
    fn ambiguous_is_satisfied_when_the_residues_are_close() {
        // Anchor at the origin, OR-group residue at 1.5 A: deff 1.5 <= 4.0.
        let receptor = Molecule(vec![atom("A", 1, 0.0, 0.0, 0.0)]);
        let ligand = Molecule(vec![atom("B", 10, 1.5, 0.0, 0.0)]);
        let restraints = create_ambiguous_restraints_from_pairs(&pairs(&["A.1:B.10"]));

        assert!(restraints[0].is_satisfied(&receptor, &ligand));
    }

    #[test]
    fn ambiguous_is_not_satisfied_when_the_residues_are_far() {
        let receptor = Molecule(vec![atom("A", 1, 0.0, 0.0, 0.0)]);
        let ligand = Molecule(vec![atom("B", 10, 50.0, 0.0, 0.0)]);
        let restraints = create_ambiguous_restraints_from_pairs(&pairs(&["A.1:B.10"]));

        assert!(!restraints[0].is_satisfied(&receptor, &ligand));
    }

    #[test]
    fn ambiguous_does_not_take_a_residue_of_another_chain() {
        // The restraint names L.10, so the close atom of H.10 must not count.
        let receptor = Molecule(vec![
            atom("H", 10, 0.0, 0.0, 0.0),
            atom("L", 10, 50.0, 0.0, 0.0),
        ]);
        let ligand = Molecule(vec![atom("A", 20, 1.5, 0.0, 0.0)]);
        let restraints = create_ambiguous_restraints_from_pairs(&pairs(&["L.10:A.20"]));

        assert!(!restraints[0].is_satisfied(&receptor, &ligand));
    }

    #[test]
    fn find_interface_pairs_tells_two_chains_of_one_partner_apart() {
        // Both receptor chains number from 10. Only chain H is at the interface.
        let receptor = Molecule(vec![
            atom("H", 10, 0.0, 0.0, 0.0),
            atom("L", 10, 40.0, 0.0, 0.0),
        ]);
        let ligand = Molecule(vec![atom("A", 20, 3.0, 0.0, 0.0)]);

        let found = find_interface_pairs(&receptor, &ligand, 5.0);

        assert_eq!(format_pairs(&found), "H.10:A.20");
    }

    #[test]
    fn find_unambiguous_pairs_takes_the_closest_partner() {
        let receptor = Molecule(vec![atom("A", 1, 0.0, 0.0, 0.0)]);
        let ligand = Molecule(vec![
            atom("B", 10, 4.0, 0.0, 0.0),
            atom("B", 11, 2.0, 0.0, 0.0),
        ]);

        let found = find_unambiguous_pairs(&receptor, &ligand, 5.0);

        assert_eq!(format_pairs(&found), "A.1:B.11");
    }

    #[test]
    fn find_ambiguous_pairs_gives_the_cross_product_of_the_interface() {
        let receptor = Molecule(vec![
            atom("A", 1, 0.0, 0.0, 0.0),
            atom("A", 2, 1.0, 0.0, 0.0),
        ]);
        let ligand = Molecule(vec![
            atom("B", 10, 3.0, 0.0, 0.0),
            atom("B", 11, 4.0, 0.0, 0.0),
        ]);

        let found = find_ambiguous_pairs(&receptor, &ligand, 5.0);

        assert_eq!(format_pairs(&found), "A.1:B.10,A.1:B.11,A.2:B.10,A.2:B.11");
    }

    #[test]
    fn format_and_parse_pairs_round_trip() {
        let text = "A.10:B.45,A.100A:B.46";
        assert_eq!(format_pairs(&parse_pairs(text).unwrap()), text);
    }

    #[test]
    fn parse_pairs_reads_one_pair_to_a_line_and_trims_spaces() {
        let found = parse_pairs(" A.10:B.45 \n A.15:B.50 \n").unwrap();

        assert_eq!(format_pairs(&found), "A.10:B.45,A.15:B.50");
    }

    #[test]
    fn parse_pairs_refuses_a_pair_without_a_chain() {
        let error = parse_pairs("933:6").unwrap_err();

        assert!(error.contains("A.3"), "{error}");
    }

    #[test]
    fn parse_pairs_refuses_a_pair_without_a_colon() {
        let error = parse_pairs("A.10-B.45").unwrap_err();

        assert!(error.contains("bad restraint pair"), "{error}");
    }

    #[test]
    fn parse_tbl_takes_the_segid_as_the_chain() {
        // A receptor of two chains: the segid says which chain each residue is.
        let tbl = "\
! comment line
assign (resid 10 and segid H) (resid 20 and segid A) 2.0 2.0 0.0
assign (resid 20 and segid A) (resid 10 and segid H) 2.0 2.0 0.0
assign (resid 11 and segid L) (resid 20 and segid A) or (resid 99 and segid A) 2.0 2.0 0.0
";
        // 99 is never an anchor, so it is passive and dropped.
        let found = parse_tbl(tbl, &["H", "L"], &["A"]).unwrap().pairs;

        assert_eq!(format_pairs(&found), "H.10:A.20,L.11:A.20");
    }

    #[test]
    fn parse_tbl_drops_a_pair_of_a_chain_that_is_in_neither_partner() {
        let tbl = "\
assign (resid 10 and segid A) (resid 20 and segid B) 2.0 2.0 0.0
assign (resid 20 and segid B) (resid 10 and segid A) 2.0 2.0 0.0
assign (resid 30 and segid Z) (resid 20 and segid B) 2.0 2.0 0.0
assign (resid 20 and segid B) (resid 30 and segid Z) 2.0 2.0 0.0
";
        let found = parse_tbl(tbl, &["A"], &["B"]).unwrap().pairs;

        assert_eq!(format_pairs(&found), "A.10:B.20");
    }

    #[test]
    fn parse_tbl_ignores_the_case_of_the_segid() {
        let tbl = "\
assign (resid 10 and segid a) (resid 20 and segid b) 2.0 2.0 0.0
assign (resid 20 and segid b) (resid 10 and segid a) 2.0 2.0 0.0
";
        let found = parse_tbl(tbl, &["A"], &["B"]).unwrap().pairs;

        assert_eq!(format_pairs(&found), "A.10:B.20");
    }

    #[test]
    fn parse_tbl_needs_a_restraint_of_two_residues() {
        let error =
            parse_tbl("assign (resid 1 and segid A) 2.0 2.0 0.0", &["A"], &["B"]).unwrap_err();

        assert!(error.contains("two residues"), "{error}");
    }

    #[test]
    fn parse_tbl_accepts_the_haddock_forms() {
        // Upper case keywords, `resi`, swapped order, nested parentheses and a
        // trailing comment.
        let tbl = "\
ASSIGN ((segid A and RESI 5)) ((SEGID B AND resid 7)
   or (resid 8 and segid B)) 2.0 2.0 0.0 ! comment (resid 99 and segid A)
Assign ((resid 7 and segid B)) ((segid A and resid 5)) 2.0 2.0 0.0
assign ((resid 8 and segid B)) ((resid 5 and segid A)) 2.0 2.0 0.0
";
        let found = parse_tbl(tbl, &["A"], &["B"]).unwrap().pairs;

        assert_eq!(format_pairs(&found), "A.5:B.7,A.5:B.8");
    }

    #[test]
    fn parse_tbl_ignores_words_that_only_contain_assign() {
        // "reassign" and "assigned" are not the keyword, so there is no block.
        let tbl = "reassign (resid 1 and segid A) assigned (resid 1 and segid B)";

        assert!(parse_tbl(tbl, &["A"], &["B"]).is_err());
    }
}
