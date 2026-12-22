use crate::evaluator::Evaluator;
use crate::input::{Input, Reference};
use crate::structure::{read_structure, Molecule};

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

/// Read one chain of a structure file. Stop the program on an error.
pub(crate) fn read_or_exit(input: &Input) -> Molecule {
    or_exit(read_structure(&input.path, input.chain.as_deref()))
}

/// The DockQ evaluator of the reference complex.
pub(crate) fn read_evaluator(reference: &Reference) -> Evaluator {
    Evaluator::new(
        read_or_exit(&reference.receptor_input()),
        read_or_exit(&reference.ligand_input()),
    )
}
