use crate::constants;
use crate::toppar;

#[cfg(not(target_arch = "wasm32"))]
use crate::cif;
use std::collections::{BTreeMap, HashSet};
#[cfg(not(target_arch = "wasm32"))]
use std::io::Read;

#[cfg(not(target_arch = "wasm32"))]
use std::fs::File;

#[derive(Debug, Clone)]
pub struct Molecule(pub Vec<Atom>);

#[derive(Debug, Clone)]
pub struct Atom {
    pub serial: i32,
    pub name: String,
    pub altloc: char,
    pub resname: String,
    pub chainid: String,
    pub resseq: i16,
    pub icode: char,
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub occupancy: f32,
    pub tempfactor: f32,
    pub element: String,
    pub charge: f64,
    pub epsilon: f64,
    pub rmin2: f64,
}

impl Default for Molecule {
    fn default() -> Self {
        Self::new()
    }
}

impl Molecule {
    pub fn new() -> Molecule {
        Molecule(Vec::new())
    }

    /// Give a copy moved by the genes: rotate by `genes[0..3]` around the
    /// center, then move by `genes[3..6]`. The README documents this order,
    /// and `select` rebuilds the decoys of a run file with it, so a change
    /// here changes how an old run file reads.
    pub fn docked(&self, genes: &[f64]) -> Molecule {
        self.clone()
            .rotate(genes[0], genes[1], genes[2])
            .displace(genes[3], genes[4], genes[5])
    }

    /// The chains that the molecule holds, in atom order, each one time.
    pub fn chain_ids(&self) -> Vec<String> {
        let mut chains: Vec<String> = Vec::new();
        for atom in &self.0 {
            if !chains.iter().any(|c| c == &atom.chainid) {
                chains.push(atom.chainid.clone());
            }
        }
        chains
    }

    // Function to compute the center of mass of the molecule
    /// The atoms with no force field type, as (residue name, atom name, how
    /// many), sorted by name. Such an atom keeps zero charge and zero vdW, so
    /// the caller must say so. The CLI prints a warning.
    pub fn untyped_atoms(&self) -> Vec<(String, String, usize)> {
        let mut counts: BTreeMap<(&str, &str), usize> = BTreeMap::new();
        for atom in &self.0 {
            if toppar::get_atom(&atom.resname, &atom.name).is_none() {
                *counts
                    .entry((atom.resname.as_str(), atom.name.as_str()))
                    .or_insert(0) += 1;
            }
        }
        counts
            .into_iter()
            .map(|((resname, name), count)| (resname.to_string(), name.to_string(), count))
            .collect()
    }

    pub fn center_of_mass(&self) -> (f64, f64, f64) {
        let num_atoms = self.0.len() as f64;
        let sum_x = self.0.iter().map(|atom| atom.x).sum::<f64>();
        let sum_y = self.0.iter().map(|atom| atom.y).sum::<f64>();
        let sum_z = self.0.iter().map(|atom| atom.z).sum::<f64>();
        (sum_x / num_atoms, sum_y / num_atoms, sum_z / num_atoms)
    }

    pub fn translate(&mut self, dx: f64, dy: f64, dz: f64) {
        for atom in &mut self.0 {
            atom.x += dx;
            atom.y += dy;
            atom.z += dz;
        }
    }

    // Function to rotate the molecule around its own center using Euler angles
    pub fn rotate(mut self, alpha: f64, beta: f64, gamma: f64) -> Self {
        // Translate the molecule to the center of mass
        let (center_x, center_y, center_z) = self.center_of_mass();
        for atom in &mut self.0 {
            atom.x -= center_x;
            atom.y -= center_y;
            atom.z -= center_z;
        }

        // Apply rotation using Euler angles
        for atom in &mut self.0 {
            let x = atom.x;
            let y = atom.y;
            let z = atom.z;

            // Apply rotation transformation
            let new_x = x * alpha.cos() * beta.cos()
                + y * (-alpha.sin() * gamma.cos() + alpha.cos() * beta.sin() * gamma.sin())
                + z * (alpha.sin() * gamma.sin() + alpha.cos() * beta.sin() * gamma.cos());
            let new_y = x * alpha.sin() * beta.cos()
                + y * (alpha.cos() * gamma.cos() + alpha.sin() * beta.sin() * gamma.sin())
                + z * (-alpha.cos() * gamma.sin() + alpha.sin() * beta.sin() * gamma.cos());
            let new_z =
                -x * beta.sin() + y * beta.cos() * gamma.sin() + z * beta.cos() * gamma.cos();

            atom.x = new_x;
            atom.y = new_y;
            atom.z = new_z;
        }

        // Move the molecule back to its original position
        for atom in &mut self.0 {
            atom.x += center_x;
            atom.y += center_y;
            atom.z += center_z;
        }
        self
    }

    pub fn displace(
        mut self,
        displacement_x: f64,
        displacement_y: f64,
        displacement_z: f64,
    ) -> Self {
        for atom in &mut self.0 {
            atom.x += displacement_x;
            atom.y += displacement_y;
            atom.z += displacement_z;
        }
        self
    }
}

impl Atom {
    pub(crate) fn new() -> Atom {
        Atom {
            serial: 0,
            name: String::new(),
            altloc: ' ',
            resname: String::new(),
            chainid: String::new(),
            resseq: 0,
            icode: ' ',
            x: 0.0,
            y: 0.0,
            z: 0.0,
            occupancy: 0.0,
            tempfactor: 0.0,
            element: String::new(),
            charge: 0.0,
            epsilon: 0.0,
            rmin2: 0.0,
        }
    }
    /// The contact radius, in Angstrom. The clash count and the desolvation
    /// area use it. An atom with no force field type has no size.
    pub fn vdw_radius(&self) -> f64 {
        self.rmin2 * constants::VDW_RADIUS_FROM_RMIN2
    }

    pub fn distance_to(&self, other: &Atom) -> f64 {
        let dx = self.x - other.x;
        let dy = self.y - other.y;
        let dz = self.z - other.z;
        (dx * dx + dy * dy + dz * dz).sqrt()
    }

    /// The residue this atom belongs to.
    pub fn residue_id(&self) -> ResidueId {
        ResidueId::new(&self.chainid, self.resseq, self.icode)
    }
}

/// The full identity of a residue: the chain, the number and the insertion code.
///
/// The number alone is not an identity. Two chains of one partner can both
/// number from 1, and one chain can hold 60B, 60C and 60D, which differ only in
/// the insertion code.
///
/// The text form is `A.3`, or `A.100A` when there is an insertion code. An
/// absent insertion code is a space: `cif.rs` already maps the mmCIF "no value"
/// tokens `.` and `?` to one.
///
/// The order is by chain, then number, then insertion code.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct ResidueId {
    pub chain: String,
    pub resseq: i16,
    pub icode: char,
}

impl ResidueId {
    pub fn new(chain: &str, resseq: i16, icode: char) -> ResidueId {
        ResidueId {
            chain: chain.to_string(),
            resseq,
            icode,
        }
    }
}

impl std::fmt::Display for ResidueId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}.{}", self.chain, self.resseq)?;
        if self.icode != ' ' {
            write!(f, "{}", self.icode)?;
        }
        Ok(())
    }
}

impl std::str::FromStr for ResidueId {
    type Err = String;

    /// Read `A.3` or `A.100A`. Everything else is an error.
    fn from_str(text: &str) -> Result<ResidueId, String> {
        let bad = || format!("bad residue '{text}', expected a form like A.3 or A.100A");
        let (chain, rest) = text.split_once('.').ok_or_else(bad)?;
        if chain.is_empty() {
            return Err(bad());
        }
        // At most one letter at the end is the insertion code. `i16::from_str`
        // refuses what is left over, so an empty or a wrong number is an error.
        let (digits, icode) = match rest.strip_suffix(|c: char| c.is_ascii_alphabetic()) {
            Some(digits) => (digits, rest.chars().next_back().unwrap()),
            None => (rest, ' '),
        };
        let resseq: i16 = digits.parse().map_err(|_| bad())?;
        Ok(ResidueId::new(chain, resseq, icode))
    }
}

/// Get the element from the atom name. Use the first character of the name.
pub(crate) fn element_from_name(name: &str) -> String {
    name.chars().next().unwrap_or(' ').to_string()
}

/// Set the force field parameters of an atom. The caller must fill `resname`
/// and `name` first.
pub(crate) fn assign_parameters(atom: &mut Atom) {
    let atom_type = toppar::get_atom(atom.resname.as_str(), atom.name.as_str());

    if let Some(v) = atom_type {
        atom.epsilon = toppar::get_epsilon(v).unwrap_or(0.0);
        atom.rmin2 = toppar::get_rmin2(v).unwrap_or(0.0);
        atom.charge = toppar::get_charge(v).unwrap_or(0.0);
    }
}

/// Read an mmCIF file into the memory. The reader decompresses a `.gz` file.
/// This function is not available on wasm32.
#[cfg(not(target_arch = "wasm32"))]
pub fn read_mmcif(path: &str) -> Result<String, String> {
    let file = File::open(path).map_err(|e| format!("{path}: cannot open the file: {e}"))?;
    let mut reader: Box<dyn Read> = if path.ends_with(".gz") {
        Box::new(flate2::read::GzDecoder::new(file))
    } else {
        Box::new(file)
    };

    let mut content = String::new();
    reader
        .read_to_string(&mut content)
        .map_err(|e| format!("{path}: cannot read the file: {e}"))?;
    Ok(content)
}

/// Read chains from an mmCIF file (`.cif` or `.cif.gz`). An empty `chains`
/// reads the single chain of the file. This function is not available on
/// wasm32.
#[cfg(not(target_arch = "wasm32"))]
pub fn read_structure(path: &str, chains: &[impl AsRef<str>]) -> Result<Molecule, String> {
    cif::read_molecule(&read_mmcif(path)?, path, chains)
}

/// Combine receptor and ligand atoms into a single Molecule.
pub fn combine_molecules(receptor: &Molecule, ligand: &Molecule) -> Molecule {
    let mut combined = Molecule(Vec::with_capacity(receptor.0.len() + ligand.0.len()));
    combined.0.extend(receptor.0.iter().cloned());
    combined.0.extend(ligand.0.iter().cloned());
    combined
}

pub fn distance(atom1: &Atom, atom2: &Atom) -> f64 {
    let dx = atom1.x - atom2.x;
    let dy = atom1.y - atom2.y;
    let dz = atom1.z - atom2.z;
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// Keep the atoms of the named residues, in file order.
///
/// The atoms of a residue follow each other, so the result of the lookup holds
/// until the residue changes. This runs for each individual of each
/// generation, and a key needs a new String, so one key per residue is much
/// cheaper than one key per atom.
pub fn filter_by_residues(molecule: &Molecule, residues: &HashSet<ResidueId>) -> Molecule {
    let mut current: Option<(&str, i16, char)> = None;
    let mut keep = false;
    Molecule(
        molecule
            .0
            .iter()
            .filter(|atom| {
                let key = (atom.chainid.as_str(), atom.resseq, atom.icode);
                if current != Some(key) {
                    current = Some(key);
                    keep = residues.contains(&atom.residue_id());
                }
                keep
            })
            .cloned()
            .collect(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    /// No chain, with a type: the reader takes any text type.
    const NO_CHAINS: &[&str] = &[];

    #[test]
    fn test_combine_molecules_atom_count() {
        let mol = Molecule(vec![
            create_test_atom(1.0, 2.0, 3.0),
            create_test_atom(4.0, 5.0, 6.0),
        ]);
        let combined = combine_molecules(&mol, &mol);
        assert_eq!(combined.0.len(), mol.0.len() * 2);
    }

    fn create_test_atom(x: f64, y: f64, z: f64) -> Atom {
        Atom {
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
            element: "C".to_string(),
            charge: 0.0,
            epsilon: 0.0,
            rmin2: 0.0,
        }
    }

    #[test]
    fn test_molecule_new() {
        let mol = Molecule::new();
        assert_eq!(mol.0.len(), 0);
    }

    #[test]
    fn test_molecule_default() {
        let mol = Molecule::default();
        assert_eq!(mol.0.len(), 0);
    }

    #[test]
    fn test_center_of_mass_single_atom() {
        let mut mol = Molecule::new();
        mol.0.push(create_test_atom(1.0, 2.0, 3.0));

        let (cx, cy, cz) = mol.center_of_mass();
        assert_eq!(cx, 1.0);
        assert_eq!(cy, 2.0);
        assert_eq!(cz, 3.0);
    }

    #[test]
    fn test_center_of_mass_multiple_atoms() {
        let mut mol = Molecule::new();
        mol.0.push(create_test_atom(0.0, 0.0, 0.0));
        mol.0.push(create_test_atom(2.0, 0.0, 0.0));
        mol.0.push(create_test_atom(0.0, 2.0, 0.0));
        mol.0.push(create_test_atom(0.0, 0.0, 2.0));

        let (cx, cy, cz) = mol.center_of_mass();
        assert!((cx - 0.5).abs() < 1e-10);
        assert!((cy - 0.5).abs() < 1e-10);
        assert!((cz - 0.5).abs() < 1e-10);
    }

    #[test]
    fn test_translate() {
        let mut mol = Molecule::new();
        mol.0.push(create_test_atom(1.0, 2.0, 3.0));
        mol.0.push(create_test_atom(4.0, 5.0, 6.0));

        mol.translate(1.0, -1.0, 2.0);

        assert_eq!(mol.0[0].x, 2.0);
        assert_eq!(mol.0[0].y, 1.0);
        assert_eq!(mol.0[0].z, 5.0);
        assert_eq!(mol.0[1].x, 5.0);
        assert_eq!(mol.0[1].y, 4.0);
        assert_eq!(mol.0[1].z, 8.0);
    }

    #[test]
    fn test_displace() {
        let mut mol = Molecule::new();
        mol.0.push(create_test_atom(1.0, 2.0, 3.0));
        mol.0.push(create_test_atom(4.0, 5.0, 6.0));

        let mol = mol.displace(1.0, -1.0, 2.0);

        assert_eq!(mol.0[0].x, 2.0);
        assert_eq!(mol.0[0].y, 1.0);
        assert_eq!(mol.0[0].z, 5.0);
        assert_eq!(mol.0[1].x, 5.0);
        assert_eq!(mol.0[1].y, 4.0);
        assert_eq!(mol.0[1].z, 8.0);
    }

    #[test]
    fn test_rotate_zero_angles() {
        let mut mol = Molecule::new();
        mol.0.push(create_test_atom(1.0, 0.0, 0.0));

        let rotated = mol.rotate(0.0, 0.0, 0.0);

        // With zero rotation, position should be unchanged
        assert!((rotated.0[0].x - 1.0).abs() < 1e-10);
        assert!((rotated.0[0].y - 0.0).abs() < 1e-10);
        assert!((rotated.0[0].z - 0.0).abs() < 1e-10);
    }

    #[test]
    fn test_rotate_around_center() {
        let mut mol = Molecule::new();
        // Create a molecule with center at origin
        mol.0.push(create_test_atom(1.0, 0.0, 0.0));
        mol.0.push(create_test_atom(-1.0, 0.0, 0.0));

        // Rotate 90 degrees around z-axis
        let rotated = mol.rotate(0.0, 0.0, PI / 2.0);

        // After rotation, the center should still be at origin
        let (cx, cy, cz) = rotated.center_of_mass();
        assert!(cx.abs() < 1e-10);
        assert!(cy.abs() < 1e-10);
        assert!(cz.abs() < 1e-10);
    }

    #[test]
    fn test_atom_distance_to() {
        let atom1 = create_test_atom(0.0, 0.0, 0.0);
        let atom2 = create_test_atom(3.0, 4.0, 0.0);

        let dist = atom1.distance_to(&atom2);
        assert!((dist - 5.0).abs() < 1e-10);
    }

    #[test]
    fn test_distance_function() {
        let atom1 = create_test_atom(0.0, 0.0, 0.0);
        let atom2 = create_test_atom(1.0, 1.0, 1.0);

        let dist = distance(&atom1, &atom2);
        assert!((dist - 3.0_f64.sqrt()).abs() < 1e-10);
    }

    /// An atom of a named residue. Only the chain, the number and the position
    /// matter to the residue tests.
    fn create_residue_atom(chain: &str, resseq: i16, x: f64) -> Atom {
        let mut atom = create_test_atom(x, 0.0, 0.0);
        atom.chainid = chain.to_string();
        atom.resseq = resseq;
        atom
    }

    #[test]
    fn filter_by_residues_keeps_the_named_residues() {
        let mol = Molecule(
            (1..=4)
                .map(|n| create_residue_atom("A", n, n as f64))
                .collect(),
        );

        let filter_set = HashSet::from([ResidueId::new("A", 2, ' '), ResidueId::new("A", 4, ' ')]);

        let filtered = filter_by_residues(&mol, &filter_set);

        assert_eq!(filtered.0.len(), 2);
        assert_eq!(filtered.0[0].resseq, 2);
        assert_eq!(filtered.0[1].resseq, 4);
    }

    #[test]
    fn filter_by_residues_tells_two_chains_of_one_number_apart() {
        let mol = Molecule(vec![
            create_residue_atom("A", 1, 0.0),
            create_residue_atom("B", 1, 1.0),
        ]);

        let filter_set = HashSet::from([ResidueId::new("B", 1, ' ')]);
        let filtered = filter_by_residues(&mol, &filter_set);

        assert_eq!(filtered.0.len(), 1);
        assert_eq!(filtered.0[0].chainid, "B");
    }

    /// The filter remembers the last residue, so test a file that puts the
    /// atoms of one residue in two places.
    #[test]
    fn filter_by_residues_reads_atoms_of_one_residue_out_of_order() {
        let mol = Molecule(vec![
            create_residue_atom("A", 1, 0.0),
            create_residue_atom("A", 2, 1.0),
            create_residue_atom("A", 1, 2.0),
        ]);

        let filter_set = HashSet::from([ResidueId::new("A", 1, ' ')]);
        let filtered = filter_by_residues(&mol, &filter_set);

        assert_eq!(filtered.0.len(), 2);
        assert_eq!(filtered.0[1].x, 2.0);
    }

    #[test]
    fn filter_by_residues_with_an_empty_set_keeps_nothing() {
        let mol = Molecule(vec![create_residue_atom("A", 1, 0.0)]);

        let filtered = filter_by_residues(&mol, &HashSet::new());

        assert_eq!(filtered.0.len(), 0);
    }

    #[test]
    fn residue_id_of_an_atom_holds_the_chain_and_the_insertion_code() {
        let mut atom = create_residue_atom("H", 60, 0.0);
        atom.icode = 'B';

        assert_eq!(atom.residue_id().to_string(), "H.60B");
    }

    #[test]
    fn residue_id_reads_back_what_it_writes() {
        for text in ["A.3", "A.100A", "B.-5", "HHHH.12"] {
            let id: ResidueId = text.parse().unwrap();
            assert_eq!(id.to_string(), text);
        }
    }

    #[test]
    fn residue_id_refuses_malformed_text() {
        for text in ["3", "A.", ".3", "A.x", "A.99999", "A.3AB", ""] {
            assert!(text.parse::<ResidueId>().is_err(), "{text} should fail");
        }
    }

    #[test]
    fn read_structure_selects_one_chain() {
        // 2oob.cif also has 134 HETATM records in the chains A and B. The
        // reader removes them and keeps the 924 ATOM records of the partners.
        let receptor = read_structure("data/2oob.cif.gz", &["A"]).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", &["B"]).unwrap();

        assert_eq!(receptor.0.len(), 350);
        assert_eq!(ligand.0.len(), 574);
    }

    #[test]
    fn read_structure_selects_several_chains() {
        // One partner of two chains: the atoms of both, in file order.
        let partner = read_structure("data/2oob.cif.gz", &["A", "B"]).unwrap();

        assert_eq!(partner.0.len(), 350 + 574);
        assert_eq!(partner.0[0].chainid, "A");
        assert_eq!(partner.0[350].chainid, "B");
    }

    #[test]
    fn read_structure_names_every_chain_that_the_file_does_not_have() {
        let error = read_structure("data/2oob.cif.gz", &["A", "Y", "Z"]).unwrap_err();

        assert!(error.contains("'Y', 'Z'"), "{error}");
        assert!(error.contains("A, B"), "{error}");
    }

    #[test]
    fn read_structure_keeps_atom_fields() {
        let molecule = read_structure("data/2oob.cif.gz", &["A"]).unwrap();
        let atom = &molecule.0[0];

        assert_eq!(atom.name, "N");
        assert_eq!(atom.resname, "LEU");
        assert_eq!(atom.chainid, "A");
        assert_eq!(atom.resseq, 929);
        assert_eq!(atom.element, "N");
        assert!((atom.x - 26.117).abs() < 1e-6);
        assert!((atom.y - (-5.693)).abs() < 1e-6);
        assert!((atom.z - 15.769).abs() < 1e-6);
        assert!((atom.occupancy - 1.0).abs() < 1e-6);
        assert!((atom.tempfactor - 29.81).abs() < 1e-4);

        // The force field parameters come from the topology, not the file.
        assert!(atom.epsilon != 0.0, "epsilon should be set from toppar");
        assert!(
            (atom.vdw_radius() - atom.rmin2 * constants::VDW_RADIUS_FROM_RMIN2).abs() < 1e-9,
            "the radius comes from the force field type"
        );
    }

    #[test]
    fn an_atom_with_no_type_has_no_size() {
        // It also has no charge and no well depth, and read_or_exit warns.
        let mut atom = Atom::new();
        atom.resname = "HOH".to_string();
        atom.name = "O".to_string();

        assign_parameters(&mut atom);

        assert_eq!(atom.vdw_radius(), 0.0);
    }

    #[test]
    fn a_united_carbon_is_larger_than_a_bare_one() {
        // This is the point of a united-atom set: a CH3 holds three hydrogens,
        // so it takes more room than the carbon of the peptide bond.
        let radius = |resname: &str, name: &str| {
            let mut atom = Atom::new();
            atom.resname = resname.to_string();
            atom.name = name.to_string();
            assign_parameters(&mut atom);
            assert!(atom.epsilon != 0.0, "{resname}:{name} should get a type");
            atom.vdw_radius()
        };

        assert!(radius("ALA", "CB") > radius("ALA", "C"));
        // Sulfur has its own size, and no element table gives it.
        assert!((radius("CYS", "SG") - 1.7745).abs() < 1e-3);
    }

    #[test]
    fn every_atom_of_a_heavy_atom_file_gets_a_type() {
        // 1h59_A has the two atom names that the table used to miss:
        // ILE:CD1 and the C-terminal OXT.
        let molecule = read_structure("data/1h59_A.cif.gz", NO_CHAINS).unwrap();

        assert_eq!(molecule.untyped_atoms(), Vec::new());
    }

    #[test]
    fn untyped_atoms_reports_unknown_hydrogen_names() {
        // 1l2y is an NMR file, with PDB hydrogen names that the table
        // does not use. The CLI warns about them.
        let molecule = read_structure("data/1l2y.cif.gz", NO_CHAINS).unwrap();

        let untyped = molecule.untyped_atoms();

        assert!(!untyped.is_empty());
        assert!(
            untyped
                .iter()
                .any(|(resname, name, _)| resname == "PRO" && name == "HB3"),
            "{untyped:?}"
        );
    }

    #[test]
    fn read_structure_takes_only_the_first_model() {
        // 1l2y is an NMR file with 38 models. Each model has 304 atoms.
        let molecule = read_structure("data/1l2y.cif.gz", NO_CHAINS).unwrap();

        assert_eq!(molecule.0.len(), 304);
    }

    #[test]
    fn read_structure_takes_the_only_chain_without_a_name() {
        let molecule = read_structure("data/1h59_A.cif.gz", NO_CHAINS).unwrap();

        assert_eq!(molecule.0.len(), 424);
    }

    #[test]
    fn read_structure_rejects_an_unknown_chain() {
        let error = read_structure("data/2oob.cif.gz", &["Z"]).unwrap_err();

        assert!(error.contains("no chain 'Z'"), "{error}");
        assert!(error.contains("A, B"), "{error}");
    }

    #[test]
    fn read_structure_needs_a_chain_when_the_file_has_several() {
        let error = read_structure("data/2oob.cif.gz", NO_CHAINS).unwrap_err();

        assert!(error.contains("more than one chain"), "{error}");
        assert!(error.contains("data/2oob.cif.gz:A"), "{error}");
    }

    #[test]
    fn read_structure_rejects_text_that_is_not_mmcif() {
        let pdb =
            "ATOM      1  N   LEU A 929      26.117  -5.693  15.769  1.00 29.81           N\n";
        let error = cif::read_molecule(pdb, "receptor.pdb", NO_CHAINS).unwrap_err();

        assert!(error.contains("mmCIF only"), "{error}");
        assert!(error.contains("gemmi convert"), "{error}");
    }

    #[test]
    fn list_chains_reports_the_atom_chains() {
        let chains = |path: &str| cif::list_chains(&read_mmcif(path).unwrap(), path).unwrap();
        assert_eq!(chains("data/2oob.cif.gz"), vec!["A", "B"]);
        assert_eq!(chains("data/1l2y.cif.gz"), vec!["A"]);
    }

    /// The fixtures are gzipped, so the other tests cover the `.gz` path.
    /// This one covers a plain file.
    #[test]
    fn read_structure_reads_a_plain_file() {
        let dir = crate::utils::get_unique_tempdir();
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("2oob.cif");
        let text = read_mmcif("data/2oob.cif.gz").unwrap();
        std::fs::write(&path, text).unwrap();

        let molecule = read_structure(path.to_str().unwrap(), &["B"]);
        std::fs::remove_dir_all(&dir).ok();
        assert_eq!(molecule.unwrap().0.len(), 574);
    }

    #[test]
    fn read_structure_reports_a_missing_item() {
        let text = "data_x\nloop_\n_atom_site.id\n_atom_site.Cartn_x\n1 1.0\n";
        let error = cif::read_molecule(text, "x.cif", NO_CHAINS).unwrap_err();

        assert!(error.contains("no label_atom_id item"), "{error}");
    }

    #[test]
    fn read_structure_reports_a_value_that_is_not_a_number() {
        let text = "data_x\nloop_\n_atom_site.group_PDB\n_atom_site.label_atom_id\n\
                    _atom_site.label_comp_id\n_atom_site.auth_asym_id\n_atom_site.auth_seq_id\n\
                    _atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n\
                    ATOM CA ALA A 1 1.0 abc 3.0\n";
        let error = cif::read_molecule(text, "x.cif", NO_CHAINS).unwrap_err();

        assert!(error.contains("row 1"), "{error}");
        assert!(error.contains("Cartn_y value 'abc'"), "{error}");
    }

    #[test]
    fn read_structure_reports_a_cif_syntax_error() {
        let error = cif::read_molecule("data_x\n_t.a 'open\n", "x.cif", NO_CHAINS).unwrap_err();

        assert!(
            error.contains("x.cif: cannot read the mmCIF file: line 2"),
            "{error}"
        );
    }

    #[test]
    fn read_structure_reports_a_missing_file() {
        let error = read_structure("data/does_not_exist.cif", NO_CHAINS).unwrap_err();

        assert!(error.contains("cannot open the file"), "{error}");
    }
}
