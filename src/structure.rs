use crate::constants;
use crate::toppar;

use crate::cif;
use std::collections::HashSet;
#[cfg(not(target_arch = "wasm32"))]
use std::io::Read;

#[cfg(not(target_arch = "wasm32"))]
use std::fs;
#[cfg(not(target_arch = "wasm32"))]
use std::fs::File;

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
            self.chainid.chars().next().unwrap_or(' '),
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
    atom.chainid = get_str(21, 22).trim().to_string();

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

/// Make the message for a CIF parse error. Text without a `data_` block is
/// usually a PDB file, so the message tells the user how to convert it.
fn read_error(source: &str, error: cif::ParseError) -> String {
    match error {
        cif::ParseError::NoDataBlock => format!(
            "{source}: gdock reads mmCIF only. Convert the file first, \
             for example: gemmi convert {source} structure.cif"
        ),
        error => format!("{source}: cannot read the mmCIF file: {error}"),
    }
}

/// The `atom_site` columns that gdock reads.
struct AtomSiteColumns {
    group: Option<usize>,
    id: Option<usize>,
    element: Option<usize>,
    name: usize,
    altloc: Option<usize>,
    resname: usize,
    chain: usize,
    resseq: usize,
    icode: Option<usize>,
    x: usize,
    y: usize,
    z: usize,
    occupancy: Option<usize>,
    tempfactor: Option<usize>,
    model: Option<usize>,
}

impl AtomSiteColumns {
    /// Find the columns. The chain and the residue number come from the
    /// `auth_*` items, so they agree with the numbers in the restraints.
    fn find(atoms: &cif::Category, source: &str) -> Result<Self, String> {
        let required = |items: &[&str]| {
            items
                .iter()
                .find_map(|item| atoms.column(item))
                .ok_or_else(|| format!("{source}: the atom_site category has no {} item", items[0]))
        };
        Ok(AtomSiteColumns {
            group: atoms.column("group_PDB"),
            id: atoms.column("id"),
            element: atoms.column("type_symbol"),
            name: required(&["label_atom_id", "auth_atom_id"])?,
            altloc: atoms.column("label_alt_id"),
            resname: required(&["label_comp_id", "auth_comp_id"])?,
            chain: required(&["auth_asym_id", "label_asym_id"])?,
            resseq: required(&["auth_seq_id", "label_seq_id"])?,
            icode: atoms.column("pdbx_PDB_ins_code"),
            x: required(&["Cartn_x"])?,
            y: required(&["Cartn_y"])?,
            z: required(&["Cartn_z"])?,
            occupancy: atoms.column("occupancy"),
            tempfactor: atoms.column("B_iso_or_equiv"),
            model: atoms.column("pdbx_PDB_model_num"),
        })
    }
}

/// The ATOM rows of the first model. gdock docks one pose at a time, so it
/// reads the first model only. HETATM rows (water, ligands) are not read.
struct AtomRows<'t, 'a> {
    columns: AtomSiteColumns,
    rows: Vec<&'t [Option<&'a str>]>,
}

impl<'a> AtomRows<'_, 'a> {
    fn chain(&self, row: &[Option<&'a str>]) -> &'a str {
        row[self.columns.chain].unwrap_or("")
    }

    /// Give the chains, in the sequence of the file.
    fn chains(&self) -> Vec<String> {
        let mut chains: Vec<String> = Vec::new();
        for row in &self.rows {
            let chain = self.chain(row);
            // The rows of one chain are usually together, so test the last
            // chain first.
            if chains.last().is_some_and(|c| c == chain) {
                continue;
            }
            if !chains.iter().any(|c| c == chain) {
                chains.push(chain.to_string());
            }
        }
        chains
    }
}

/// Give `None` if the block has no `atom_site` category.
fn atom_rows<'t, 'a>(
    block: &'t cif::Block<'a>,
    source: &str,
) -> Result<Option<AtomRows<'t, 'a>>, String> {
    let Some(atoms) = block.category("atom_site") else {
        return Ok(None);
    };
    let columns = AtomSiteColumns::find(atoms, source)?;
    let model = |row: &[Option<&'a str>]| columns.model.and_then(|m| row[m]);
    let first_model = atoms.rows().next().and_then(model);

    let rows = atoms
        .rows()
        .filter(|row| model(row) == first_model)
        .filter(|row| columns.group.is_none_or(|g| row[g] == Some("ATOM")))
        .collect();

    Ok(Some(AtomRows { columns, rows }))
}

/// Read a number. `what` and `row` name the value in the error.
fn number<T: std::str::FromStr>(
    value: Option<&str>,
    what: &str,
    row: usize,
    source: &str,
) -> Result<T, String> {
    value.and_then(|v| v.parse().ok()).ok_or_else(|| {
        format!(
            "{source}: atom_site row {row}: the {what} value '{}' is not a number",
            value.unwrap_or("?")
        )
    })
}

fn first_char(value: Option<&str>) -> char {
    value.and_then(|s| s.chars().next()).unwrap_or(' ')
}

/// Make an Atom from one `atom_site` row.
fn atom_from_row(
    columns: &AtomSiteColumns,
    row: &[Option<&str>],
    index: usize,
    source: &str,
) -> Result<Atom, String> {
    let optional = |column: Option<usize>| column.and_then(|c| row[c]);
    let real = |column: Option<usize>, what: &str| -> Result<f32, String> {
        match optional(column) {
            None => Ok(1.0),
            value => number(value, what, index + 1, source),
        }
    };

    let mut atom = Atom::new();
    atom.serial = optional(columns.id)
        .and_then(|id| id.parse().ok())
        .unwrap_or(index as i32 + 1);
    atom.name = row[columns.name].unwrap_or("").to_string();
    atom.altloc = first_char(optional(columns.altloc));
    atom.resname = row[columns.resname].unwrap_or("").to_string();
    atom.chainid = row[columns.chain].unwrap_or("").to_string();
    atom.resseq = number(row[columns.resseq], "residue number", index + 1, source)?;
    atom.icode = first_char(optional(columns.icode));
    atom.x = number(row[columns.x], "Cartn_x", index + 1, source)?;
    atom.y = number(row[columns.y], "Cartn_y", index + 1, source)?;
    atom.z = number(row[columns.z], "Cartn_z", index + 1, source)?;
    atom.occupancy = real(columns.occupancy, "occupancy")?;
    atom.tempfactor = real(columns.tempfactor, "B_iso_or_equiv")?;
    atom.element = match optional(columns.element) {
        Some(element) => element.to_string(),
        None => element_from_name(&atom.name),
    };

    assign_parameters(&mut atom);
    Ok(atom)
}

/// Parse the text and give its first data block.
fn first_block<'a>(content: &'a str, source: &str) -> Result<cif::Block<'a>, String> {
    let blocks = cif::parse(content).map_err(|e| read_error(source, e))?;
    Ok(blocks
        .into_iter()
        .next()
        .expect("parse gives at least one block"))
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

/// Read one chain of the first model from mmCIF text. The `chain` argument is
/// an `auth_asym_id` value. Give `None` if the file has one chain.
pub fn read_structure_from_str(
    content: &str,
    source: &str,
    chain: Option<&str>,
) -> Result<Molecule, String> {
    let block = first_block(content, source)?;
    let Some(atoms) = atom_rows(&block, source)? else {
        return Err(format!("{source}: the file has no ATOM records"));
    };
    let chains = atoms.chains();
    let wanted = resolve_chain(&chains, chain, source)?;

    let mut molecule = Molecule::new();
    for (index, row) in atoms.rows.iter().enumerate() {
        if atoms.chain(row) == wanted {
            molecule
                .0
                .push(atom_from_row(&atoms.columns, row, index, source)?);
        }
    }
    Ok(molecule)
}

/// Give the chains of the mmCIF text that have ATOM records.
pub fn list_chains_from_str(content: &str, source: &str) -> Result<Vec<String>, String> {
    let block = first_block(content, source)?;
    Ok(atom_rows(&block, source)?.map_or_else(Vec::new, |atoms| atoms.chains()))
}

/// Read an mmCIF file into the memory. The reader decompresses a `.gz` file.
/// This function is not available on wasm32.
#[cfg(not(target_arch = "wasm32"))]
fn read_mmcif(path: &str) -> Result<String, String> {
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

/// Read one chain from an mmCIF file (`.cif` or `.cif.gz`). This function is
/// not available on wasm32.
#[cfg(not(target_arch = "wasm32"))]
pub fn read_structure(path: &str, chain: Option<&str>) -> Result<Molecule, String> {
    read_structure_from_str(&read_mmcif(path)?, path, chain)
}

/// Give the chains of an mmCIF file that have ATOM records. This function is
/// not available on wasm32.
#[cfg(not(target_arch = "wasm32"))]
pub fn list_chains(path: &str) -> Result<Vec<String>, String> {
    list_chains_from_str(&read_mmcif(path)?, path)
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
            vdw_radius: 1.7,
            epsilon: 0.0,
            rmin2: 0.0,
            eps_1_4: 0.0,
            rmin2_1_4: 0.0,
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
    fn the_reader_sees_each_model_of_an_ensemble() {
        // pdbtbx 0.12 refused this file, because the atom ids continue across
        // the models. read_structure still reads the first model only.
        let text = std::fs::read_to_string("data/1l2y.cif").unwrap();
        let blocks = cif::parse(&text).unwrap();
        let atoms = blocks[0].category("atom_site").unwrap();
        let model = atoms.column("pdbx_PDB_model_num").unwrap();

        let models: HashSet<_> = atoms.rows().map(|row| row[model]).collect();
        assert_eq!(models.len(), 38);
        assert_eq!(atoms.row_count(), 38 * 304);
    }

    #[test]
    fn read_structure_reads_a_gzip_file() {
        use std::io::Write;

        let dir = crate::utils::get_unique_tempdir();
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("2oob.cif.gz");
        let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        encoder
            .write_all(&std::fs::read("data/2oob.cif").unwrap())
            .unwrap();
        std::fs::write(&path, encoder.finish().unwrap()).unwrap();

        let molecule = read_structure(path.to_str().unwrap(), Some("B"));
        std::fs::remove_dir_all(&dir).ok();
        assert_eq!(molecule.unwrap().0.len(), 574);
    }

    #[test]
    fn read_structure_reports_a_missing_item() {
        let text = "data_x\nloop_\n_atom_site.id\n_atom_site.Cartn_x\n1 1.0\n";
        let error = read_structure_from_str(text, "x.cif", None).unwrap_err();

        assert!(error.contains("no label_atom_id item"), "{error}");
    }

    #[test]
    fn read_structure_reports_a_value_that_is_not_a_number() {
        let text = "data_x\nloop_\n_atom_site.group_PDB\n_atom_site.label_atom_id\n\
                    _atom_site.label_comp_id\n_atom_site.auth_asym_id\n_atom_site.auth_seq_id\n\
                    _atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n\
                    ATOM CA ALA A 1 1.0 abc 3.0\n";
        let error = read_structure_from_str(text, "x.cif", None).unwrap_err();

        assert!(error.contains("row 1"), "{error}");
        assert!(error.contains("Cartn_y value 'abc'"), "{error}");
    }

    #[test]
    fn read_structure_reports_a_cif_syntax_error() {
        let error = read_structure_from_str("data_x\n_t.a 'open\n", "x.cif", None).unwrap_err();

        assert!(
            error.contains("x.cif: cannot read the mmCIF file: line 2"),
            "{error}"
        );
    }

    #[test]
    fn read_structure_reports_a_missing_file() {
        let error = read_structure("data/does_not_exist.cif", None).unwrap_err();

        assert!(error.contains("cannot open the file"), "{error}");
    }
}
