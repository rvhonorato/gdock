//! Parse the structure arguments of the command line.
//!
//! The receptor and the ligand use the form `FILE[:CHAIN]`. The two partners
//! can come from one mmCIF entry or from two entries:
//!
//! ```text
//! --receptor 2oob.cif:A --ligand 2oob.cif:B
//! --receptor 1abc.cif:A --ligand 2xyz.cif:H
//! ```
//!
//! The reference uses the form `FILE:RECEPTOR_CHAIN:LIGAND_CHAIN`. The
//! metrics compare both partners of the reference against the decoy, so the
//! reader needs both chains.

/// One structure input: a file and the chain to read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Input {
    pub path: String,
    /// The chain to read. `None` works when the file has one chain.
    pub chain: Option<String>,
}

/// A reference complex: a file and the chain of each partner.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Reference {
    pub path: String,
    pub receptor_chain: String,
    pub ligand_chain: String,
}

impl Reference {
    /// The receptor of the reference complex, as a structure input.
    pub fn receptor_input(&self) -> Input {
        Input {
            path: self.path.clone(),
            chain: Some(self.receptor_chain.clone()),
        }
    }

    /// The ligand of the reference complex, as a structure input.
    pub fn ligand_input(&self) -> Input {
        Input {
            path: self.path.clone(),
            chain: Some(self.ligand_chain.clone()),
        }
    }
}

/// The `FILE[:CHAIN]` form that [`parse_input`] reads.
impl std::fmt::Display for Input {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match &self.chain {
            Some(chain) => write!(f, "{}:{chain}", self.path),
            None => f.write_str(&self.path),
        }
    }
}

/// The `FILE:RECEPTOR_CHAIN:LIGAND_CHAIN` form that [`parse_reference`] reads.
impl std::fmt::Display for Reference {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{}:{}:{}",
            self.path, self.receptor_chain, self.ligand_chain
        )
    }
}

/// Tell if the text can be a chain id. An `auth_asym_id` value is short, and
/// it holds letters and digits only. A longer part is a piece of the path.
fn is_chain(text: &str) -> bool {
    !text.is_empty() && text.len() <= 4 && text.chars().all(|c| c.is_ascii_alphanumeric())
}

/// Cut one chain from the end of the value. Give `None` if the value has no
/// chain.
fn split_chain(value: &str) -> Option<(&str, &str)> {
    let (path, chain) = value.rsplit_once(':')?;
    if path.is_empty() || !is_chain(chain) {
        return None;
    }
    Some((path, chain))
}

/// Parse `FILE[:CHAIN]`. Clap gives the argument and the value in the error.
pub fn parse_input(value: &str) -> Result<Input, String> {
    if value.is_empty() {
        return Err("give a file".to_string());
    }

    if value.ends_with(':') {
        return Err(format!(
            "the value ends with a colon. Give the chain after the colon, for \
             example {value}A"
        ));
    }

    match split_chain(value) {
        Some((path, chain)) => Ok(Input {
            path: path.to_string(),
            chain: Some(chain.to_string()),
        }),
        None => Ok(Input {
            path: value.to_string(),
            chain: None,
        }),
    }
}

/// Parse `FILE:RECEPTOR_CHAIN:LIGAND_CHAIN`.
pub fn parse_reference(value: &str) -> Result<Reference, String> {
    let error = || {
        "give the chain of each partner: the receptor chain and then the \
         ligand chain, for example reference.cif:A:B"
            .to_string()
    };

    let (rest, ligand_chain) = split_chain(value).ok_or_else(error)?;
    let (path, receptor_chain) = split_chain(rest).ok_or_else(error)?;

    if receptor_chain == ligand_chain {
        return Err(format!(
            "the chain '{receptor_chain}' occurs two times. The two partners \
             need different chains"
        ));
    }

    Ok(Reference {
        path: path.to_string(),
        receptor_chain: receptor_chain.to_string(),
        ligand_chain: ligand_chain.to_string(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_input_reads_a_file_and_a_chain() {
        assert_eq!(
            parse_input("2oob.cif:A").unwrap(),
            Input {
                path: "2oob.cif".to_string(),
                chain: Some("A".to_string()),
            }
        );
    }

    #[test]
    fn parse_input_accepts_a_file_without_a_chain() {
        assert_eq!(
            parse_input("2oob.cif").unwrap(),
            Input {
                path: "2oob.cif".to_string(),
                chain: None,
            }
        );
    }

    #[test]
    fn parse_input_keeps_a_colon_that_is_part_of_the_path() {
        // A long part after the colon is not a chain id.
        let input = parse_input("/data/run:2026/2oob.cif").unwrap();

        assert_eq!(input.path, "/data/run:2026/2oob.cif");
        assert_eq!(input.chain, None);
    }

    #[test]
    fn parse_input_rejects_an_empty_chain() {
        let error = parse_input("2oob.cif:").unwrap_err();

        assert!(error.contains("ends with a colon"), "{error}");
    }

    #[test]
    fn parse_reference_reads_both_chains() {
        assert_eq!(
            parse_reference("2oob.cif:A:B").unwrap(),
            Reference {
                path: "2oob.cif".to_string(),
                receptor_chain: "A".to_string(),
                ligand_chain: "B".to_string(),
            }
        );
    }

    #[test]
    fn parse_reference_needs_two_chains() {
        let error = parse_reference("2oob.cif:A").unwrap_err();

        assert!(error.contains("the chain of each partner"), "{error}");
    }

    #[test]
    fn parse_reference_rejects_one_chain_two_times() {
        let error = parse_reference("2oob.cif:A:A").unwrap_err();

        assert!(error.contains("two times"), "{error}");
    }

    #[test]
    fn display_gives_the_form_that_the_parsers_read() {
        for value in ["2oob.cif:A", "2oob.cif", "/data/run:2026/2oob.cif:AA"] {
            assert_eq!(parse_input(value).unwrap().to_string(), value);
        }
        let value = "ref.cif:A:B";
        assert_eq!(parse_reference(value).unwrap().to_string(), value);
    }
}
