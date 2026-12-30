use std::collections::{BTreeMap, HashSet};
use std::fs;
use std::path::PathBuf;

use crate::cif;
use crate::evaluator::Evaluator;
use crate::input::{Input, Reference};
use crate::structure::{read_mmcif, read_structure, Molecule};

pub mod restraints;
pub mod run;
pub mod score;
pub mod select;

/// Stop the program on an error, and show the reason to the user.
pub fn or_exit<T>(result: Result<T, String>) -> T {
    result.unwrap_or_else(|e| {
        eprintln!("Error: {e}");
        std::process::exit(1);
    })
}

/// The directory to write to, made if it is not there. With no directory
/// the command writes to the current one.
pub(crate) fn out_dir(output_dir: Option<&str>) -> PathBuf {
    let Some(dir) = output_dir else {
        return PathBuf::from(".");
    };
    let path = PathBuf::from(dir);
    or_exit(
        fs::create_dir_all(&path).map_err(|e| format!("cannot make the directory '{dir}': {e}")),
    );
    path
}

/// Read the chains of a structure file. Stop the program on an error.
pub(crate) fn read_or_exit(input: &Input) -> Molecule {
    let molecule = or_exit(read_structure(&input.path, &input.chains));
    warn_untyped(&input.path, &molecule);
    molecule
}

/// Tell the user which atoms the force field does not cover. They keep zero
/// charge and zero vdW, so their energy is wrong. A warning is enough: an
/// unknown atom is usually a hydrogen with a name the table does not use.
fn warn_untyped(path: &str, molecule: &Molecule) {
    let untyped = molecule.untyped_atoms();
    if untyped.is_empty() {
        return;
    }
    let total: usize = untyped.iter().map(|(_, _, count)| count).sum();
    let shown: Vec<String> = untyped
        .iter()
        .take(5)
        .map(|(resname, name, count)| format!("{resname}:{name} x{count}"))
        .collect();
    let more = if untyped.len() > 5 { ", ..." } else { "" };
    eprintln!(
        "Warning: {path}: {total} atoms have no force field type, and keep \
         zero charge and zero vdW: {}{more}",
        shown.join(", ")
    );
}

/// Every input of a command, the two partners of the reference included.
pub(crate) fn inputs_of<'a>(
    receptor: &'a Input,
    ligand: &'a Input,
    reference: Option<&'a Reference>,
) -> Vec<Input> {
    let mut inputs = vec![receptor.clone(), ligand.clone()];
    if let Some(reference) = reference {
        inputs.push(reference.receptor_input());
        inputs.push(reference.ligand_input());
    }
    inputs
}

/// The chains that an input reads. An input that names no chain reads the
/// single chain of its file, so the file says which one that is.
pub(crate) fn chains_of(input: &Input) -> Vec<String> {
    if !input.chains.is_empty() {
        return input.chains.clone();
    }
    file_chains(&input.path).unwrap_or_default()
}

/// The chains that a file holds.
fn file_chains(path: &str) -> Result<Vec<String>, String> {
    cif::list_chains(&read_mmcif(path)?, path)
}

/// The chains of a file that no partner reads.
fn unused_chains(in_file: &[String], taken: &[&str]) -> Vec<String> {
    in_file
        .iter()
        .filter(|chain| !taken.contains(&chain.as_str()))
        .cloned()
        .collect()
}

/// Warn about each chain that a file holds and no partner reads. The reader
/// drops such a chain without a word, so a forgotten chain would otherwise
/// look like a file with fewer atoms.
///
/// An input that names no chain is left out: its file has one chain, which
/// the input reads.
pub(crate) fn warn_about_unused_chains(inputs: &[Input]) {
    let mut taken: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
    let mut whole_file: HashSet<&str> = HashSet::new();
    for input in inputs {
        match input.chains.is_empty() {
            true => {
                whole_file.insert(&input.path);
            }
            false => {
                let taken = taken.entry(&input.path).or_default();
                for chain in input.chains.iter().map(String::as_str) {
                    if !taken.contains(&chain) {
                        taken.push(chain);
                    }
                }
            }
        }
    }

    for (path, taken) in taken {
        if whole_file.contains(path) {
            continue;
        }
        // The file was read before this, so an error here is not new. Stay
        // quiet about it: the reader already reported it.
        let Ok(in_file) = file_chains(path) else {
            continue;
        };
        let unused = unused_chains(&in_file, &taken);
        if !unused.is_empty() {
            eprintln!(
                "Warning: {path} holds the chains {}. The partners read {}, so {} takes no \
                 part in the docking",
                in_file.join(", "),
                taken.join(", "),
                unused.join(", ")
            );
        }
    }
}

/// The DockQ evaluator of the reference complex.
pub(crate) fn read_evaluator(reference: &Reference) -> Evaluator {
    Evaluator::new(
        read_or_exit(&reference.receptor_input()),
        read_or_exit(&reference.ligand_input()),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn input(path: &str, chains: &[&str]) -> Input {
        Input {
            path: path.to_string(),
            chains: chains.iter().map(|c| c.to_string()).collect(),
        }
    }

    #[test]
    fn unused_chains_names_what_no_partner_reads() {
        let in_file = vec!["A".to_string(), "B".to_string(), "C".to_string()];

        assert_eq!(unused_chains(&in_file, &["A", "B"]), vec!["C".to_string()]);
        assert!(unused_chains(&in_file, &["A", "B", "C"]).is_empty());
    }

    #[test]
    fn inputs_of_holds_both_partners_of_the_reference() {
        let reference = Reference {
            path: "ref.cif".to_string(),
            receptor_chains: vec!["A".to_string()],
            ligand_chains: vec!["B".to_string()],
        };
        let inputs = inputs_of(
            &input("r.cif", &["A"]),
            &input("l.cif", &["B"]),
            Some(&reference),
        );

        let names: Vec<String> = inputs.iter().map(|i| i.to_string()).collect();
        assert_eq!(names, ["r.cif:A", "l.cif:B", "ref.cif:A", "ref.cif:B"]);
    }
}
