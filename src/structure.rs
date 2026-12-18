use crate::constants;
use crate::toppar;

use pdbtbx::{ContainsAtomConformer, ContainsAtomConformerResidue};
use std::collections::HashSet;
use std::io::{BufReader, Read};

#[cfg(not(target_arch = "wasm32"))]
use std::fs;
#[cfg(not(target_arch = "wasm32"))]
use std::fs::File;
#[cfg(not(target_arch = "wasm32"))]
use std::io::BufRead;

#[derive(Debug, Clone)]
pub struct Model(pub Vec<Molecule>);

impl Default for Model {
    fn default() -> Self {
        Self::new()
    }
}

impl Model {
    pub fn new() -> Model {
        Model(Vec::new())
    }
}

#[derive(Debug, Clone)]
pub struct Molecule(pub Vec<Atom>);

#[derive(Debug, Clone)]
pub struct Atom {
    pub serial: i32,
    pub name: String,
    pub altloc: char,
    pub resname: String,
    pub chainid: char,
    pub resseq: i16,
    pub icode: char,
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub occupancy: f32,
    pub tempfactor: f32,
    pub element: String,
    pub charge: f64,
    pub vdw_radius: f64,
    // pub sigma: f64,
    pub epsilon: f64,
    pub rmin2: f64,
    pub eps_1_4: f64,
    pub rmin2_1_4: f64,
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

    // Function to compute the center of mass of the molecule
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

    /// Render all atoms as a PDB-format string (for wasm output).
    pub fn to_pdb_string(&self) -> String {
        let mut s = String::new();
        for atom in &self.0 {
            s.push_str(&atom.to_pdb_string());
        }
        s.push_str("END\n");
        s
    }
}

impl Atom {
    fn new() -> Atom {
        Atom {
            serial: 0,
            name: String::new(),
            altloc: ' ',
            resname: String::new(),
            chainid: ' ',
            resseq: 0,
            icode: ' ',
            x: 0.0,
            y: 0.0,
            z: 0.0,
            occupancy: 0.0,
            tempfactor: 0.0,
            element: String::new(),
            charge: 0.0,
            vdw_radius: 0.0,
            epsilon: 0.0,
            rmin2: 0.0,
            eps_1_4: 0.0,
            rmin2_1_4: 0.0,
        }
    }
    // Function to convert Atom to PDB string format
    fn to_pdb_string(&self) -> String {
        format!(
            "ATOM  {:>5} {:^4}{:>1}{:3} {:>1}{:>4}{:>1}   {:>8.3}{:>8.3}{:>8.3}{:>6.2}{:>6.2}          {:>2}\n",
            self.serial,
            self.name,
            self.altloc,
            self.resname,
            self.chainid,
            self.resseq,
            self.icode,
            self.x,
            self.y,
            self.z,
            self.occupancy,
            self.tempfactor,
            self.element
        )
    }

    pub fn distance_to(&self, other: &Atom) -> f64 {
        let dx = self.x - other.x;
        let dy = self.y - other.y;
        let dz = self.z - other.z;
        (dx * dx + dy * dy + dz * dz).sqrt()
    }
}

/// Parse an ATOM line from a PDB file using fixed-column format
fn process_atom_line(line: &str) -> Option<Atom> {
    // ATOM lines must be at least 54 characters (up to Z coordinate)
    if !line.starts_with("ATOM") || line.len() < 54 {
        return None;
    }

    // Helper to safely extract and parse a substring
    let get_str = |start: usize, end: usize| -> &str {
        if line.len() >= end {
            &line[start..end]
        } else {
            ""
        }
    };

    // Parse using PDB fixed-column positions (1-indexed in spec, 0-indexed in code)
    let mut atom = Atom::new();

    // Columns 7-11: Atom serial number
    atom.serial = get_str(6, 11).trim().parse().ok()?;

    // Columns 13-16: Atom name
    atom.name = get_str(12, 16).trim().to_string();

    // Column 17: Alternate location indicator
    atom.altloc = get_str(16, 17).chars().next().unwrap_or(' ');

    // Columns 18-20: Residue name
    atom.resname = get_str(17, 20).trim().to_string();

    // Column 22: Chain identifier
    atom.chainid = get_str(21, 22).chars().next().unwrap_or(' ');

    // Columns 23-26: Residue sequence number
    atom.resseq = get_str(22, 26).trim().parse().ok()?;

    // Column 27: Code for insertions
    atom.icode = get_str(26, 27).chars().next().unwrap_or(' ');

    // Columns 31-38: X coordinate
    atom.x = get_str(30, 38).trim().parse().ok()?;

    // Columns 39-46: Y coordinate
    atom.y = get_str(38, 46).trim().parse().ok()?;

    // Columns 47-54: Z coordinate
    atom.z = get_str(46, 54).trim().parse().ok()?;

    // Columns 55-60: Occupancy (optional)
    atom.occupancy = get_str(54, 60).trim().parse().unwrap_or(1.0);

    // Columns 61-66: Temperature factor (optional)
    atom.tempfactor = get_str(60, 66).trim().parse().unwrap_or(0.0);

    // Columns 77-78: Element symbol (optional)
    atom.element = get_str(76, 78).trim().to_string();

    // If element is not specified, infer from atom name
    if atom.element.is_empty() {
        atom.element = element_from_name(&atom.name);
    }

    assign_parameters(&mut atom);

    Some(atom)
}

/// Get the element from the atom name. Use the first character of the name.
fn element_from_name(name: &str) -> String {
    name.chars().next().unwrap_or(' ').to_string()
}

/// Set the VDW radius and the force field parameters of an atom. The caller
/// must fill `element`, `resname` and `name` first.
fn assign_parameters(atom: &mut Atom) {
    atom.vdw_radius = match atom.element.trim() {
        "H" => constants::HYDROGEN_RADIUS,
        "C" => constants::CARBON_RADIUS,
        "N" => constants::NITROGEN_RADIUS,
        "O" => constants::OXYGEN_RADIUS,
        _ => 1.0,
    };

    let atom_type = toppar::get_atom(atom.resname.as_str(), atom.name.as_str());

    if let Some(v) = atom_type {
        atom.epsilon = toppar::get_epsilon(v).unwrap_or(0.0);
        atom.rmin2 = toppar::get_rmin2(v).unwrap_or(0.0);
        atom.eps_1_4 = toppar::get_eps_1_4(v).unwrap_or(0.0);
        atom.rmin2_1_4 = toppar::get_rmin2_1_4(v).unwrap_or(0.0);
        atom.charge = toppar::get_charge(v).unwrap_or(0.0);
    }
}

/// Parse PDB lines from any iterator whose items can be viewed as `&str`.
/// Accepts both owned `String` (from `BufRead::lines`) and borrowed `&str`
/// (from `str::lines`), avoiding a per-line allocation in the in-memory path.
fn parse_lines<S: AsRef<str>, I: Iterator<Item = S>>(lines: I) -> Model {
    let mut model = Model::new();
    let mut molecule = Molecule::new();
    let mut has_model_records = false;

    for line in lines {
        let line = line.as_ref();
        if line.starts_with("MODEL") {
            has_model_records = true;
            molecule = Molecule::new();
        } else if line.starts_with("ENDMDL") {
            model.0.push(molecule.clone());
            molecule = Molecule::new();
        } else if let Some(atom) = process_atom_line(line) {
            molecule.0.push(atom);
        }
    }

    if !has_model_records {
        model.0.push(molecule);
    }

    model
}

/// Read a PDB from an in-memory string. Works on all targets including wasm32.
pub fn read_pdb_from_str(content: &str) -> Model {
    parse_lines(content.lines())
}

/// Read a PDB file from disk. Not available on wasm32.
#[cfg(not(target_arch = "wasm32"))]
pub fn read_pdb(pdb_file: &str) -> Model {
    let file = File::open(pdb_file).expect("Cannot open file");
    parse_lines(BufReader::new(file).lines().map_while(Result::ok))
}

/// Set how gdock reads mmCIF. gdock reads the first model only, because it
/// docks one pose at a time. pdbtbx also refuses a file with more than one
/// model. Read the note about pdbtbx in Cargo.toml.
fn mmcif_options() -> pdbtbx::ReadOptions {
    let mut options = pdbtbx::ReadOptions::default();
    options
        .set_format(pdbtbx::Format::Mmcif)
        .set_level(pdbtbx::StrictnessLevel::Loose)
        .set_only_first_model(true);
    options
}

/// Make one message from the pdbtbx errors. pdbtbx gives the error
/// "Data Block not opened" for input that is not CIF. For the user, this
/// error means a wrong file format.
fn read_error(source: &str, errors: &[pdbtbx::PDBError]) -> String {
    match errors.first().map(pdbtbx::PDBError::short_description) {
        Some("Data Block not opened") => format!(
            "{source}: gdock reads mmCIF only. Convert the file first, \
             for example: gemmi convert {source} structure.cif"
        ),
        Some(reason) => format!("{source}: cannot read the mmCIF file: {reason}"),
        None => format!("{source}: cannot read the mmCIF file"),
    }
}

/// Parse mmCIF and remove each HETATM record (water, ligands). The other code
/// then reads the docking partners only. The `source` argument gives the name
/// of the input in the error messages.
fn parse_mmcif<R: Read>(input: R, source: &str) -> Result<pdbtbx::PDB, String> {
    let (mut structure, _warnings) = mmcif_options()
        .read_raw(BufReader::new(input))
        .map_err(|errors| read_error(source, &errors))?;

    structure.remove_atoms_by(pdbtbx::Atom::hetero);
    structure.remove_empty();

    Ok(structure)
}

/// Give the chains that have atoms, in the sequence of the file.
/// `mmcif_options` keeps the first model only. These chains are therefore the
/// chains of the first model.
fn atom_chains(structure: &pdbtbx::PDB) -> Vec<String> {
    structure
        .chains()
        .map(|chain| chain.id().to_string())
        .collect()
}

/// Select the chain to read. If the caller gives no chain, and the file has
/// one chain, use that chain. In each other condition, give an error. The
/// error shows the chains of the file.
fn resolve_chain<'a>(
    chains: &'a [String],
    chain: Option<&'a str>,
    source: &str,
) -> Result<&'a str, String> {
    match chain {
        _ if chains.is_empty() => Err(format!("{source}: the file has no ATOM records")),
        Some(wanted) if chains.iter().any(|c| c == wanted) => Ok(wanted),
        Some(wanted) => Err(format!(
            "{source}: the file has no chain '{wanted}'. It has these chains: {}",
            chains.join(", ")
        )),
        None if chains.len() == 1 => Ok(&chains[0]),
        None => Err(format!(
            "{source}: the file has more than one chain ({}). Give one chain, \
             for example {source}:{}",
            chains.join(", "),
            chains[0]
        )),
    }
}

/// Copy the atoms of one pdbtbx chain into a Molecule.
fn append_chain_atoms(chain: &pdbtbx::Chain, molecule: &mut Molecule) {
    let chainid = chain.id().chars().next().unwrap_or(' ');
    molecule.0.reserve(chain.atom_count());

    for hierarchy in chain.atoms_with_hierarchy() {
        let (atom, conformer, residue) =
            (hierarchy.atom(), hierarchy.conformer(), hierarchy.residue());

        let mut new_atom = Atom::new();
        new_atom.serial = atom.serial_number() as i32;
        new_atom.name = atom.name().to_string();
        new_atom.altloc = first_char(conformer.alternative_location());
        new_atom.resname = conformer.name().to_string();
        new_atom.chainid = chainid;
        new_atom.resseq = residue.serial_number() as i16;
        new_atom.icode = first_char(residue.insertion_code());
        (new_atom.x, new_atom.y, new_atom.z) = atom.pos();
        new_atom.occupancy = atom.occupancy() as f32;
        new_atom.tempfactor = atom.b_factor() as f32;
        new_atom.element = atom.element().map_or_else(
            || element_from_name(&new_atom.name),
            |e| e.symbol().to_string(),
        );

        assign_parameters(&mut new_atom);
        molecule.0.push(new_atom);
    }
}

fn first_char(value: Option<&str>) -> char {
    value.and_then(|s| s.chars().next()).unwrap_or(' ')
}

/// Read one chain of the first model into a Molecule.
fn read_molecule<R: Read>(input: R, source: &str, chain: Option<&str>) -> Result<Molecule, String> {
    let structure = parse_mmcif(input, source)?;
    let chains = atom_chains(&structure);
    let wanted = resolve_chain(&chains, chain, source)?;

    let mut molecule = Molecule::new();
    if let Some(chain) = structure.chains().find(|c| c.id() == wanted) {
        append_chain_atoms(chain, &mut molecule);
    }

    Ok(molecule)
}

/// Read one chain of the first model from mmCIF text. The `chain` argument is
/// an `auth_asym_id` value. Give `None` if the file has one chain.
pub fn read_structure_from_str(
    content: &str,
    source: &str,
    chain: Option<&str>,
) -> Result<Molecule, String> {
    read_molecule(content.as_bytes(), source, chain)
}

/// Give the chains of the mmCIF text that have ATOM records.
pub fn list_chains_from_str(content: &str, source: &str) -> Result<Vec<String>, String> {
    Ok(atom_chains(&parse_mmcif(content.as_bytes(), source)?))
}

/// Open an mmCIF file. The reader decompresses a `.gz` file during the read.
/// The full file is then not in the memory two times. This function is not
/// available on wasm32.
#[cfg(not(target_arch = "wasm32"))]
fn open_mmcif(path: &str) -> Result<Box<dyn Read>, String> {
    let file = File::open(path).map_err(|e| format!("{path}: cannot open the file: {e}"))?;

    if path.ends_with(".gz") {
        Ok(Box::new(flate2::read::GzDecoder::new(file)))
    } else {
        Ok(Box::new(file))
    }
}

/// Read one chain from an mmCIF file (`.cif` or `.cif.gz`). This function is
/// not available on wasm32.
#[cfg(not(target_arch = "wasm32"))]
pub fn read_structure(path: &str, chain: Option<&str>) -> Result<Molecule, String> {
    read_molecule(open_mmcif(path)?, path, chain)
}

/// Give the chains of an mmCIF file that have ATOM records. This function is
/// not available on wasm32.
#[cfg(not(target_arch = "wasm32"))]
pub fn list_chains(path: &str) -> Result<Vec<String>, String> {
    Ok(atom_chains(&parse_mmcif(open_mmcif(path)?, path)?))
}

/// Combine receptor and ligand atoms into a single Molecule.
pub fn combine_molecules(receptor: &Molecule, ligand: &Molecule) -> Molecule {
    let mut combined = Molecule(Vec::with_capacity(receptor.0.len() + ligand.0.len()));
    combined.0.extend(receptor.0.iter().cloned());
    combined.0.extend(ligand.0.iter().cloned());
    combined
}

/// Output a Molecule in PDB format to a file. Not available on wasm32.
#[cfg(not(target_arch = "wasm32"))]
pub fn write_pdb(molecule: &Molecule, output_file: &str) {
    fs::write(output_file, molecule.to_pdb_string()).expect("Unable to write file");
}

pub fn distance(atom1: &Atom, atom2: &Atom) -> f64 {
    let dx = atom1.x - atom2.x;
    let dy = atom1.y - atom2.y;
    let dz = atom1.z - atom2.z;
    (dx * dx + dy * dy + dz * dz).sqrt()
}

pub fn filter_by_resseq_vec(molecule: &Molecule, resseq_vec: &HashSet<i16>) -> Molecule {
    let mut filtered_molecule = Molecule::new();
    for atom in &molecule.0 {
        if resseq_vec.contains(&atom.resseq) {
            filtered_molecule.0.push(atom.clone());
        }
    }
    filtered_molecule
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    /// Minimal two-atom PDB string for round-trip tests.
    fn sample_pdb() -> &'static str {
        "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C\n\
         ATOM      2  CA  ALA A   2       4.000   5.000   6.000  1.00  0.00           C\n"
    }

    #[test]
    fn test_read_pdb_from_str_atom_count() {
        let model = read_pdb_from_str(sample_pdb());
        assert_eq!(model.0.len(), 1);
        assert_eq!(model.0[0].0.len(), 2);
    }

    #[test]
    fn test_to_pdb_string_round_trip() {
        let model = read_pdb_from_str(sample_pdb());
        let mol = &model.0[0];
        let rendered = mol.to_pdb_string();

        let model2 = read_pdb_from_str(&rendered);
        assert_eq!(
            model2.0[0].0.len(),
            mol.0.len(),
            "atom count preserved across round-trip"
        );
    }

    #[test]
    fn test_combine_molecules_atom_count() {
        let model = read_pdb_from_str(sample_pdb());
        let mol = model.0[0].clone();
        let combined = combine_molecules(&mol, &mol);
        assert_eq!(combined.0.len(), mol.0.len() * 2);
    }

    fn create_test_atom(x: f64, y: f64, z: f64) -> Atom {
        Atom {
            serial: 1,
            name: "CA".to_string(),
            altloc: ' ',
            resname: "ALA".to_string(),
            chainid: 'A',
            resseq: 1,
            icode: ' ',
            x,
            y,
            z,
            occupancy: 1.0,
            tempfactor: 0.0,
            element: "C".to_string(),
            charge: 0.0,
            vdw_radius: 1.7,
            epsilon: 0.0,
            rmin2: 0.0,
            eps_1_4: 0.0,
            rmin2_1_4: 0.0,
        }
    }

    #[test]
    fn test_read_pdb() {
        let molecule = read_pdb("data/2oob.pdb");
        assert!(!molecule.0.is_empty())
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

    #[test]
    fn test_filter_by_resseq_vec() {
        let mut mol = Molecule::new();

        let mut atom1 = create_test_atom(0.0, 0.0, 0.0);
        atom1.resseq = 1;
        let mut atom2 = create_test_atom(1.0, 0.0, 0.0);
        atom2.resseq = 2;
        let mut atom3 = create_test_atom(2.0, 0.0, 0.0);
        atom3.resseq = 3;
        let mut atom4 = create_test_atom(3.0, 0.0, 0.0);
        atom4.resseq = 4;

        mol.0.push(atom1);
        mol.0.push(atom2);
        mol.0.push(atom3);
        mol.0.push(atom4);

        let mut filter_set = HashSet::new();
        filter_set.insert(2);
        filter_set.insert(4);

        let filtered = filter_by_resseq_vec(&mol, &filter_set);

        assert_eq!(filtered.0.len(), 2);
        assert_eq!(filtered.0[0].resseq, 2);
        assert_eq!(filtered.0[1].resseq, 4);
    }

    #[test]
    fn test_filter_by_resseq_vec_empty() {
        let mut mol = Molecule::new();
        mol.0.push(create_test_atom(0.0, 0.0, 0.0));

        let filter_set = HashSet::new();
        let filtered = filter_by_resseq_vec(&mol, &filter_set);

        assert_eq!(filtered.0.len(), 0);
    }

    #[test]
    fn test_read_pdb_single_model_no_model_record() {
        // Test with the actual single-model file in the data directory
        let pdb_path = "data/1h590A_0A.pdb".to_string();

        if !std::path::Path::new(&pdb_path).exists() {
            println!("Skipping test: {} not found", pdb_path);
            return;
        }

        let model = read_pdb(&pdb_path);

        // Should have exactly 1 molecule (no MODEL records)
        assert_eq!(model.0.len(), 1, "Single-model PDB should have 1 molecule");

        // The molecule should have many atoms
        assert!(
            !model.0[0].0.is_empty(),
            "Single molecule should have atoms"
        );

        println!("Single-model file has {} atoms", model.0[0].0.len());
    }

    #[test]
    fn test_read_pdb_multi_model_with_model_records() {
        // Test with the actual multi-model file in the data directory
        let pdb_path = "data/1h590B_0A_poses.pdb".to_string();

        if !std::path::Path::new(&pdb_path).exists() {
            println!("Skipping test: {} not found", pdb_path);
            return;
        }

        let model = read_pdb(&pdb_path);

        // Should have multiple molecules (has MODEL records)
        assert!(
            model.0.len() > 1,
            "Multi-model PDB should have more than 1 molecule, found {}",
            model.0.len()
        );

        // Each model should have atoms
        for (i, molecule) in model.0.iter().enumerate() {
            println!("Model {} has {} atoms", i + 1, molecule.0.len());
            assert!(
                !molecule.0.is_empty(),
                "Model {} should have atoms (total models: {})",
                i + 1,
                model.0.len()
            );
        }

        // All models should have the same number of atoms (same protein, different poses)
        let first_model_atoms = model.0[0].0.len();
        for (i, molecule) in model.0.iter().enumerate() {
            assert_eq!(
                molecule.0.len(),
                first_model_atoms,
                "Model {} has {} atoms, expected {}",
                i + 1,
                molecule.0.len(),
                first_model_atoms
            );
        }

        println!(
            "Multi-model file has {} models with {} atoms each",
            model.0.len(),
            first_model_atoms
        );
    }

    #[test]
    fn test_read_pdb_backward_compatibility() {
        // Verify that the test file used in other tests (data/2oob.pdb) works correctly
        let pdb_path = "data/2oob.pdb".to_string();

        if !std::path::Path::new(&pdb_path).exists() {
            println!("Skipping test: {} not found", pdb_path);
            return;
        }

        let model = read_pdb(&pdb_path);

        // This is a reference complex file - should be single model
        assert_eq!(model.0.len(), 1, "Reference complex should be single model");

        // Should have atoms
        assert!(
            !model.0[0].0.is_empty(),
            "Reference complex should have atoms"
        );

        println!("Reference complex file has {} atoms", model.0[0].0.len());
    }

    #[test]
    fn read_structure_selects_one_chain() {
        // 2oob.cif also has 134 HETATM records in the chains A and B. The
        // reader removes them and keeps the 924 ATOM records of the partners.
        let receptor = read_structure("data/2oob.cif", Some("A")).unwrap();
        let ligand = read_structure("data/2oob.cif", Some("B")).unwrap();

        assert_eq!(receptor.0.len(), 350);
        assert_eq!(ligand.0.len(), 574);
    }

    #[test]
    fn read_structure_keeps_atom_fields() {
        let molecule = read_structure("data/2oob.cif", Some("A")).unwrap();
        let atom = &molecule.0[0];

        assert_eq!(atom.name, "N");
        assert_eq!(atom.resname, "LEU");
        assert_eq!(atom.chainid, 'A');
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
            (atom.vdw_radius - constants::NITROGEN_RADIUS).abs() < 1e-6,
            "nitrogen should get the nitrogen radius"
        );
    }

    #[test]
    fn read_structure_takes_only_the_first_model() {
        // 1l2y is an NMR file with 38 models. Each model has 304 atoms.
        let molecule = read_structure("data/1l2y.cif", None).unwrap();

        assert_eq!(molecule.0.len(), 304);
    }

    #[test]
    fn read_structure_takes_the_only_chain_without_a_name() {
        let molecule = read_structure("data/1h59_A.cif", None).unwrap();

        assert_eq!(molecule.0.len(), 424);
    }

    #[test]
    fn read_structure_rejects_an_unknown_chain() {
        let error = read_structure("data/2oob.cif", Some("Z")).unwrap_err();

        assert!(error.contains("no chain 'Z'"), "{error}");
        assert!(error.contains("A, B"), "{error}");
    }

    #[test]
    fn read_structure_needs_a_chain_when_the_file_has_several() {
        let error = read_structure("data/2oob.cif", None).unwrap_err();

        assert!(error.contains("more than one chain"), "{error}");
        assert!(error.contains("data/2oob.cif:A"), "{error}");
    }

    #[test]
    fn read_structure_rejects_a_pdb_file_name() {
        let error = read_structure("data/2oob_A.pdb", None).unwrap_err();

        assert!(error.contains("mmCIF only"), "{error}");
        assert!(error.contains("gemmi convert"), "{error}");
    }

    #[test]
    fn read_structure_rejects_text_that_is_not_mmcif() {
        let pdb =
            "ATOM      1  N   LEU A 929      26.117  -5.693  15.769  1.00 29.81           N\n";
        let error = read_structure_from_str(pdb, "receptor.pdb", None).unwrap_err();

        assert!(error.contains("mmCIF only"), "{error}");
    }

    #[test]
    fn list_chains_reports_the_atom_chains() {
        assert_eq!(list_chains("data/2oob.cif").unwrap(), vec!["A", "B"]);
        assert_eq!(list_chains("data/1l2y.cif").unwrap(), vec!["A"]);
    }

    #[test]
    fn read_structure_reports_a_missing_file() {
        let error = read_structure("data/does_not_exist.cif", None).unwrap_err();

        assert!(error.contains("cannot open the file"), "{error}");
    }
}
