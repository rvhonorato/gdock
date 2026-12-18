use crate::input::Input;
use crate::structure::{read_structure, Molecule};

pub mod restraints;
pub mod run;
pub mod score;

/// Read one chain of a structure file. Stop the program on an error, and show
/// the reason to the user.
pub(crate) fn read_or_exit(input: &Input) -> Molecule {
    read_structure(&input.path, input.chain.as_deref()).unwrap_or_else(|e| {
        eprintln!("Error: {e}");
        std::process::exit(1);
    })
}
