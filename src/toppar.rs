// Values taken from the OPLS united-atom force field (OPLS-UA) for proteins.
// Jorgensen, W.L. and Tirado-Rives, J., J. Am. Chem. Soc. 110:1657-1666 (1988)
// doi:10.1021/ja00214a001
// Each value was read against the united-atom types opls_001 to opls_057 of
// https://gitlab.com/gromacs/gromacs/-/blob/main/share/top/oplsaa.ff/ffnonbonded.itp
//
// A united atom holds its nonpolar hydrogens, the aromatic ones included, so
// only a hydrogen on N, O or S stays. A type name that ends in U is the
// united form. HIS is the ND1 tautomer, CYS is the free thiol, and a
// terminus has no charge of its own.

/// One row for each type of the force field. The well depth is negative,
/// which the soft-core vdW term expects.
const PARAMS: &[(&str, f64, f64, f64)] = &[
    // type epsilon  Rmin/2  charge
    //     (kcal/mol)    (A)     (e)
    ("UA1", -0.1050, 2.1046, 0.5000),   // C Peptide Amide
    ("UA2", -0.2100, 1.6612, -0.5000),  // O Peptide Amide
    ("UA3", -0.1700, 1.8240, -0.5700),  // NH Peptide Amide
    ("UA4", 0.0000, 0.0000, 0.3700),    // H(N) Peptide Amide
    ("UA5", -0.1180, 2.1327, 0.2000),   // CH2 (alpha) Gly
    ("UA6", -0.0800, 2.1327, 0.2000),   // CH (alpha) Ala
    ("UA7", -0.1600, 2.1944, 0.0000),   // CH3 (beta) Ala
    ("UA8", -0.0800, 2.1607, 0.0000),   // CH (beta) V/L/I
    ("UA9", -0.1180, 2.1916, 0.0000),   // CH2 (generic)
    ("UA10", -0.1750, 2.1916, 0.0000),  // CH3 (delta) Ile
    ("UA11", -0.1100, 2.1046, -0.1150), // CH Phe/Tyr/Trp
    ("UA11U", -0.1100, 2.1046, 0.0000), // CH Phe/Tyr/Trp (H united)
    ("UA12", -0.1700, 1.8240, -0.8500), // NH2 Primary Amide
    ("UA13", 0.0000, 0.0000, 0.4250),   // H2N Primary Amide
    ("UA14", -0.0800, 2.1327, 0.2850),  // CH (alpha) Pro
    ("UA15", -0.1180, 2.1327, 0.2850),  // CH2 (delta) Pro
    ("UA16", -0.1180, 2.1916, -0.1000), // CH2COO- Asp/Glu
    ("UA17", -0.1050, 2.1046, 0.7000),  // COO- Carboxylate
    ("UA18", -0.2100, 1.6612, -0.8000), // O- Carboxylate
    ("UA19", -0.1180, 2.1916, 0.3100),  // CH2 (epsilon) Lys
    ("UA20", -0.1700, 1.8240, -0.3000), // NH3+ Ammonium
    ("UA21", 0.0000, 0.0000, 0.3300),   // H(N) Ammonium
    ("UA22", -0.1180, 2.1916, 0.2650),  // CH2 (beta) Ser
    ("UA23", -0.1700, 1.7230, -0.7000), // OH Ser/Thr
    ("UA24", 0.0000, 0.0000, 0.4350),   // H(O) Ser/Thr/Tyr
    ("UA25", -0.0800, 2.1607, 0.2650),  // CHOH (beta) Thr
    ("UA26", -0.1100, 2.1046, 0.1500),  // COH (zeta) Tyr
    ("UA31", -0.1180, 2.1916, 0.1800),  // CH2 (beta) Cys
    ("UA32", -0.2500, 1.9924, -0.4500), // SH Cysteine
    ("UA33", 0.0000, 0.0000, 0.2700),   // H(S) Cysteine
    ("UA34", -0.1180, 2.1327, 0.2350),  // CH2 (gamma) Met
    ("UA35", -0.2500, 1.9924, -0.4700), // -S- Met
    ("UA36", -0.1700, 2.1327, 0.2350),  // CH3 (epsilon) Met
    ("UA40", -0.1700, 1.8240, -0.5700), // NH HisD/HisE/Trp
    ("UA41", 0.0000, 0.0000, 0.4200),   // H(N) HisD/HisE/Trp
    ("UA42", -0.1700, 1.8240, -0.4900), // C=N-C HisD/E
    ("UA43U", -0.1450, 2.1046, 0.4100), // CH (epsilon) HisD/E (H united)
    ("UA44", -0.1450, 2.1046, -0.0150), // C (gamma) HisE
    ("UA45U", -0.1450, 2.1046, 0.1300), // CH (delta) HisE/Trp (H united)
    ("UA46", -0.1700, 1.8240, -0.5400), // NH HisP
    ("UA47", 0.0000, 0.0000, 0.4600),   // H(N) HisP
    ("UA48U", -0.1450, 2.1046, 0.5000), // CH (epsilon) HisP (H united)
    ("UA49U", -0.1450, 2.1046, 0.3300), // CH (delta) HisP (H united)
    ("UA50", -0.1450, 2.1046, -0.1700), // C (gamma) Trp
    ("UA51", -0.1700, 1.8240, -0.8000), // N (eta) Arg
    ("UA52", 0.0000, 0.0000, 0.4600),   // H(N) Arg
    ("UA53", -0.0500, 1.2628, 0.6400),  // C (zeta) Arg
    ("UA54", -0.1700, 1.8240, -0.7000), // N (epsilon) Arg
    ("UA55", 0.0000, 0.0000, 0.4400),   // H(N) Arg
    ("UA56", -0.1180, 2.1916, 0.3100),  // CH2 (delta) Arg
    ("UA57", -0.1180, 2.1916, 0.0700),  // CH2 (gamma) Arg
    ("UA66", -0.1180, 2.1916, 0.1150),  // CH2 (beta) F/Y/W/H
    ("UA67", -0.1450, 2.1046, 0.1300),  // C (epsilon) Trp
    ("UA68", -0.1450, 2.1046, -0.0550), // C (delta) Trp
    ("UA69", -0.1450, 2.1046, 0.2150),  // C (gamma) HisP
    ("UA73", -0.1450, 2.1046, 0.0150),  // C (gamma) HisD
    ("UA74U", -0.1450, 2.1046, 0.1000), // CH (delta) HisD (H united)
    ("UA76", -0.1700, 1.7230, -0.5850), // OH Tyr
];

fn params(atom_type: &str) -> Option<(f64, f64, f64)> {
    PARAMS
        .iter()
        .find(|(name, ..)| *name == atom_type)
        .map(|&(_, epsilon, rmin2, charge)| (epsilon, rmin2, charge))
}

/// The well depth of a type, in kcal/mol. The value is negative.
pub fn get_epsilon(atom: &str) -> Option<f64> {
    params(atom).map(|(epsilon, _, _)| epsilon)
}

/// Half of the distance of the energy minimum, in Angstrom.
pub fn get_rmin2(atom: &str) -> Option<f64> {
    params(atom).map(|(_, rmin2, _)| rmin2)
}

/// The partial charge of a type, in units of the elementary charge.
pub fn get_charge(atom: &str) -> Option<f64> {
    params(atom).map(|(_, _, charge)| charge)
}

/// Every atom of a residue, backbone first. The backbone types repeat from
/// one residue to the next, and they stay here, so each row shows a whole
/// residue. PRO has no amide hydrogen, because its nitrogen is in a ring.
fn residue_atoms(residue_name: &str) -> Option<&'static [(&'static str, &'static str)]> {
    match residue_name {
        "GLY" => Some(&[
            ("N", "UA3"),
            ("CA", "UA5"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
        ]),
        "ALA" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA7"),
        ]),
        "VAL" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA8"),
            ("CG1", "UA7"),
            ("CG2", "UA7"),
        ]),
        "LEU" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA9"),
            ("CG", "UA8"),
            ("CD1", "UA7"),
            ("CD2", "UA7"),
        ]),
        "ILE" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA8"),
            ("CG1", "UA9"),
            ("CG2", "UA7"),
            ("CD1", "UA10"),
            ("CD", "UA10"),
        ]),
        "SER" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA22"),
            ("OG", "UA23"),
            ("HG", "UA24"),
        ]),
        "THR" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA25"),
            ("OG1", "UA23"),
            ("HG1", "UA24"),
            ("CG2", "UA7"),
        ]),
        "CYS" | "CYX" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA31"),
            ("SG", "UA32"),
            ("HG", "UA33"),
        ]),
        "PRO" => Some(&[
            ("N", "UA3"),
            ("CA", "UA14"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("CB", "UA9"),
            ("CG", "UA9"),
            ("CD", "UA15"),
        ]),
        "PHE" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA66"),
            ("CG", "UA11"),
            ("CD1", "UA11U"),
            ("CD2", "UA11U"),
            ("CE1", "UA11U"),
            ("CE2", "UA11U"),
            ("CZ", "UA11U"),
        ]),
        "TYR" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA66"),
            ("CG", "UA11"),
            ("CD1", "UA11U"),
            ("CD2", "UA11U"),
            ("CE1", "UA11U"),
            ("CE2", "UA11U"),
            ("CZ", "UA26"),
            ("OH", "UA76"),
            ("HH", "UA24"),
        ]),
        "TRP" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA66"),
            ("CG", "UA50"),
            ("CD1", "UA45U"),
            ("CD2", "UA68"),
            ("NE1", "UA40"),
            ("HE1", "UA41"),
            ("CE2", "UA67"),
            ("CE3", "UA11U"),
            ("CZ2", "UA11U"),
            ("CZ3", "UA11U"),
            ("CH2", "UA11U"),
        ]),
        "HIS" | "HSD" | "HID" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA66"),
            ("CG", "UA73"),
            ("ND1", "UA40"),
            ("HD1", "UA41"),
            ("CD2", "UA74U"),
            ("CE1", "UA43U"),
            ("NE2", "UA42"),
        ]),
        "HSE" | "HIE" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA66"),
            ("CG", "UA44"),
            ("ND1", "UA42"),
            ("CD2", "UA45U"),
            ("CE1", "UA43U"),
            ("NE2", "UA40"),
            ("HE2", "UA41"),
        ]),
        "HSP" | "HIP" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA66"),
            ("CG", "UA69"),
            ("ND1", "UA46"),
            ("HD1", "UA47"),
            ("CD2", "UA49U"),
            ("CE1", "UA48U"),
            ("NE2", "UA46"),
            ("HE2", "UA47"),
        ]),
        "ASP" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA16"),
            ("CG", "UA17"),
            ("OD1", "UA18"),
            ("OD2", "UA18"),
        ]),
        "ASN" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA9"),
            ("CG", "UA1"),
            ("OD1", "UA2"),
            ("ND2", "UA12"),
            ("HD21", "UA13"),
            ("HD22", "UA13"),
        ]),
        "GLU" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA9"),
            ("CG", "UA16"),
            ("CD", "UA17"),
            ("OE1", "UA18"),
            ("OE2", "UA18"),
        ]),
        "GLN" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA9"),
            ("CG", "UA9"),
            ("CD", "UA1"),
            ("OE1", "UA2"),
            ("NE2", "UA12"),
            ("HE21", "UA13"),
            ("HE22", "UA13"),
        ]),
        "MET" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA9"),
            ("CG", "UA34"),
            ("SD", "UA35"),
            ("CE", "UA36"),
        ]),
        "LYS" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA9"),
            ("CG", "UA9"),
            ("CD", "UA9"),
            ("CE", "UA19"),
            ("NZ", "UA20"),
            ("HZ1", "UA21"),
            ("HZ2", "UA21"),
            ("HZ3", "UA21"),
        ]),
        "ARG" => Some(&[
            ("N", "UA3"),
            ("CA", "UA6"),
            ("C", "UA1"),
            ("O", "UA2"),
            ("HN", "UA4"),
            ("CB", "UA9"),
            ("CG", "UA57"),
            ("CD", "UA56"),
            ("NE", "UA54"),
            ("HE", "UA55"),
            ("CZ", "UA53"),
            ("NH1", "UA51"),
            ("NH2", "UA51"),
            ("HH11", "UA52"),
            ("HH12", "UA52"),
            ("HH21", "UA52"),
            ("HH22", "UA52"),
        ]),
        _ => None,
    }
}

/// The type of an atom, from the name of its residue and its own name. The
/// names are the mmCIF ones (auth_atom_id), as the PDB writes them. A HIS
/// tautomer can also take the name that CHARMM or AMBER gives it: HSD or
/// HID, HSE or HIE, HSP or HIP. CYX reads as a cysteine.
pub fn get_atom(residue_name: &str, atom_name: &str) -> Option<&'static str> {
    let atoms = residue_atoms(residue_name)?;
    // OXT is the second oxygen of the C-terminal carboxyl. No row holds it,
    // because only a terminus has one. It takes the carboxylate type that
    // ASP and GLU use.
    if atom_name == "OXT" {
        return Some("UA18");
    }
    // H is the mmCIF name of the amide hydrogen, HN the name of the paper.
    let atom_name = if atom_name == "H" { "HN" } else { atom_name };
    atoms
        .iter()
        .find(|(name, _)| *name == atom_name)
        .map(|&(_, atom_type)| atom_type)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every particle of each residue, and the formal charge of the residue.
    /// A name that two entries share, such as ILE:CD, is not in this list.
    const RESIDUES: &[(&str, &str, f64)] = &[
        ("GLY", "N CA C O HN", 0.0),
        ("ALA", "N CA C O HN CB", 0.0),
        ("VAL", "N CA C O HN CB CG1 CG2", 0.0),
        ("LEU", "N CA C O HN CB CG CD1 CD2", 0.0),
        ("ILE", "N CA C O HN CB CG1 CG2 CD1", 0.0),
        ("SER", "N CA C O HN CB OG HG", 0.0),
        ("THR", "N CA C O HN CB OG1 HG1 CG2", 0.0),
        ("CYS", "N CA C O HN CB SG HG", 0.0),
        ("PRO", "N CA C O CB CG CD", 0.0),
        ("PHE", "N CA C O HN CB CG CD1 CD2 CE1 CE2 CZ", 0.0),
        ("TYR", "N CA C O HN CB CG CD1 CD2 CE1 CE2 CZ OH HH", 0.0),
        (
            "TRP",
            "N CA C O HN CB CG CD1 CD2 NE1 HE1 CE2 CE3 CZ2 CZ3 CH2",
            0.0,
        ),
        ("HIS", "N CA C O HN CB CG ND1 HD1 CD2 CE1 NE2", 0.0),
        ("HSE", "N CA C O HN CB CG ND1 CD2 CE1 NE2 HE2", 0.0),
        ("HSP", "N CA C O HN CB CG ND1 HD1 CD2 CE1 NE2 HE2", 1.0),
        ("ASP", "N CA C O HN CB CG OD1 OD2", -1.0),
        ("ASN", "N CA C O HN CB CG OD1 ND2 HD21 HD22", 0.0),
        ("GLU", "N CA C O HN CB CG CD OE1 OE2", -1.0),
        ("GLN", "N CA C O HN CB CG CD OE1 NE2 HE21 HE22", 0.0),
        ("MET", "N CA C O HN CB CG SD CE", 0.0),
        ("LYS", "N CA C O HN CB CG CD CE NZ HZ1 HZ2 HZ3", 1.0),
        (
            "ARG",
            "N CA C O HN CB CG CD NE HE CZ NH1 NH2 HH11 HH12 HH21 HH22",
            1.0,
        ),
    ];

    #[test]
    fn each_residue_sums_to_its_formal_charge() {
        for (resname, atoms, formal) in RESIDUES {
            let mut total = 0.0;
            for name in atoms.split_whitespace() {
                let atom_type = get_atom(resname, name)
                    .unwrap_or_else(|| panic!("{resname}:{name} has no type"));
                total +=
                    get_charge(atom_type).unwrap_or_else(|| panic!("{atom_type} has no charge"));
            }
            assert!(
                (total - formal).abs() < 1e-9,
                "{resname} sums to {total}, not {formal}"
            );
        }
    }

    #[test]
    fn the_table_holds_no_nonpolar_hydrogen() {
        // A united atom holds them, so the table must not name them.
        for (resname, name) in [
            ("ALA", "HA"),
            ("ALA", "HB1"),
            ("ILE", "HG12"),
            ("PHE", "HD1"),
            ("PRO", "HD2"),
            ("TRP", "HZ2"),
        ] {
            assert_eq!(get_atom(resname, name), None, "{resname}:{name}");
        }
    }

    #[test]
    fn a_hydrogen_of_the_table_has_no_vdw() {
        // Only N, O and S keep a hydrogen, and OPLS gives it no vdW.
        for (resname, atoms, _) in RESIDUES {
            for name in atoms.split_whitespace().filter(|n| n.starts_with('H')) {
                let epsilon = get_epsilon(get_atom(resname, name).unwrap()).unwrap();
                assert!(epsilon.abs() < 1e-9, "{resname}:{name} has a vdW well");
            }
        }
    }

    #[test]
    fn proline_has_no_amide_hydrogen() {
        assert_eq!(get_atom("ALA", "H"), Some("UA4"));
        assert_eq!(get_atom("ALA", "HN"), Some("UA4"));
        assert_eq!(get_atom("PRO", "H"), None);
        assert_eq!(get_atom("PRO", "HN"), None);
    }

    #[test]
    fn isoleucine_takes_both_names_of_its_delta_carbon() {
        // The PDB names this atom CD1. CD is the name of the 1988 set.
        assert_eq!(get_atom("ILE", "CD1"), get_atom("ILE", "CD"));
    }

    #[test]
    fn the_terminal_oxygen_is_a_carboxylate() {
        assert_eq!(get_atom("ALA", "OXT"), get_atom("ASP", "OD1"));
        // Only a residue of the table gets one.
        assert_eq!(get_atom("HOH", "OXT"), None);
    }

    #[test]
    fn a_residue_takes_the_other_names_of_its_form() {
        for (ours, theirs) in [
            ("HSD", "HID"),
            ("HSE", "HIE"),
            ("HSP", "HIP"),
            ("CYS", "CYX"),
        ] {
            assert_eq!(get_atom(ours, "CB"), get_atom(theirs, "CB"), "{theirs}");
        }
        // HIS alone is the ND1 tautomer, and HSE is the other one.
        assert_eq!(get_atom("HIS", "ND1"), get_atom("HSD", "ND1"));
        assert_ne!(get_atom("HIS", "ND1"), get_atom("HSE", "ND1"));
    }

    #[test]
    fn an_unknown_name_has_no_type() {
        assert_eq!(get_atom("ALA", "CG"), None);
        assert_eq!(get_atom("XYZ", "CA"), None);
        assert_eq!(get_atom("XYZ", "N"), None);
        assert_eq!(get_charge("UA999"), None);
        assert_eq!(get_epsilon("UA999"), None);
        assert_eq!(get_rmin2("UA999"), None);
    }
}
