//! Parse the structure arguments of the command line.
//!
//! The receptor and the ligand use the form `FILE[:CHAINS]`, where `CHAINS`
//! is one chain or several separated by commas. A partner of several chains
//! moves as one rigid body. The two partners can come from one mmCIF entry or
//! from two entries:
//!
//! ```text
//! --receptor 2oob.cif:A --ligand 2oob.cif:B
//! --receptor 1a2k.cif:A,B --ligand 1a2k.cif:C
//! --receptor 1abc.cif:A --ligand 2xyz.cif:H
//! ```
//!
//! The two partners may use the same chain id when they come from two files.
//! gdock keeps the ids of the input, so the decoy holds the chains that the
//! two inputs name: give the ids that the result needs.
//!
//! The reference uses the form `FILE:RECEPTOR_CHAINS:LIGAND_CHAINS`. The
//! metrics compare both partners of the reference against the decoy, so the
//! reader needs the chains of both.

/// One structure input: a file and the chains to read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Input {
    pub path: String,
    /// The chains to read. An empty list works when the file has one chain.
    pub chains: Vec<String>,
}

impl Input {
    /// The chains in the form that the reader takes.
    pub fn chain_refs(&self) -> Vec<&str> {
        self.chains.iter().map(String::as_str).collect()
    }
}

/// A reference complex: a file and the chains of each partner.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Reference {
    pub path: String,
    pub receptor_chains: Vec<String>,
    pub ligand_chains: Vec<String>,
}

impl Reference {
    /// The receptor of the reference complex, as a structure input.
    pub fn receptor_input(&self) -> Input {
        Input {
            path: self.path.clone(),
            chains: self.receptor_chains.clone(),
        }
    }

    /// The ligand of the reference complex, as a structure input.
    pub fn ligand_input(&self) -> Input {
        Input {
            path: self.path.clone(),
            chains: self.ligand_chains.clone(),
        }
    }
}

/// The `FILE[:CHAINS]` form that [`parse_input`] reads.
impl std::fmt::Display for Input {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self.chains.is_empty() {
            true => f.write_str(&self.path),
            false => write!(f, "{}:{}", self.path, self.chains.join(",")),
        }
    }
}

/// The `FILE:RECEPTOR_CHAINS:LIGAND_CHAINS` form that [`parse_reference`] reads.
impl std::fmt::Display for Reference {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{}:{}:{}",
            self.path,
            self.receptor_chains.join(","),
            self.ligand_chains.join(",")
        )
    }
}

/// Tell if the text can be a chain id. An `auth_asym_id` value is short, and
/// it holds letters and digits only. A longer part is a piece of the path.
fn is_chain(text: &str) -> bool {
    !text.is_empty() && text.len() <= 4 && text.chars().all(|c| c.is_ascii_alphanumeric())
}

/// Read a comma-separated chain list. Give `None` if any piece is not a chain
/// id, or if a chain occurs two times.
fn chain_group(text: &str) -> Option<Vec<&str>> {
    let chains: Vec<&str> = text.split(',').collect();
    if !chains.iter().all(|c| is_chain(c)) {
        return None;
    }
    for (index, chain) in chains.iter().enumerate() {
        if chains[index + 1..].contains(chain) {
            return None;
        }
    }
    Some(chains)
}

/// Cut the chain list from the end of the value. Give `None` if the value has
/// no chains, which makes the whole value a path. A path that holds a colon,
/// as in `/data/run:2026/2oob.cif`, reads that way.
fn split_chains(value: &str) -> Option<(&str, Vec<&str>)> {
    let (path, chains) = value.rsplit_once(':')?;
    if path.is_empty() {
        return None;
    }
    Some((path, chain_group(chains)?))
}

fn owned(chains: Vec<&str>) -> Vec<String> {
    chains.into_iter().map(str::to_string).collect()
}

/// Parse `FILE[:CHAINS]`. Clap gives the argument and the value in the error.
pub fn parse_input(value: &str) -> Result<Input, String> {
    if value.is_empty() {
        return Err("give a file".to_string());
    }

    if value.ends_with(':') {
        return Err(format!(
            "the value ends with a colon. Give the chains after the colon, for \
             example {value}A"
        ));
    }

    match split_chains(value) {
        Some((path, chains)) => Ok(Input {
            path: path.to_string(),
            chains: owned(chains),
        }),
        None => Ok(Input {
            path: value.to_string(),
            chains: Vec::new(),
        }),
    }
}

/// Parse `FILE:RECEPTOR_CHAINS:LIGAND_CHAINS`.
pub fn parse_reference(value: &str) -> Result<Reference, String> {
    let error = || {
        "give the chains of each partner: the receptor chains and then the \
         ligand chains, for example reference.cif:A:B or reference.cif:A,B:C"
            .to_string()
    };

    let (rest, ligand_chains) = split_chains(value).ok_or_else(error)?;
    let (path, receptor_chains) = split_chains(rest).ok_or_else(error)?;

    // The reference holds both partners in one file, so one chain cannot be
    // in both.
    if let Some(chain) = receptor_chains.iter().find(|c| ligand_chains.contains(c)) {
        return Err(format!(
            "the chain '{chain}' occurs two times. The two partners \
             need different chains"
        ));
    }

    Ok(Reference {
        path: path.to_string(),
        receptor_chains: owned(receptor_chains),
        ligand_chains: owned(ligand_chains),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn chains(list: &[&str]) -> Vec<String> {
        list.iter().map(|c| c.to_string()).collect()
    }

    #[test]
    fn parse_input_reads_a_file_and_a_chain() {
        assert_eq!(
            parse_input("2oob.cif:A").unwrap(),
            Input {
                path: "2oob.cif".to_string(),
                chains: chains(&["A"]),
            }
        );
    }

    #[test]
    fn parse_input_reads_several_chains() {
        assert_eq!(
            parse_input("1a2k.cif:A,B").unwrap(),
            Input {
                path: "1a2k.cif".to_string(),
                chains: chains(&["A", "B"]),
            }
        );
    }

    #[test]
    fn parse_input_accepts_a_file_without_a_chain() {
        assert_eq!(
            parse_input("2oob.cif").unwrap(),
            Input {
                path: "2oob.cif".to_string(),
                chains: Vec::new(),
            }
        );
    }

    #[test]
    fn parse_input_keeps_a_colon_that_is_part_of_the_path() {
        // A long part after the colon is not a chain id.
        let input = parse_input("/data/run:2026/2oob.cif").unwrap();

        assert_eq!(input.path, "/data/run:2026/2oob.cif");
        assert!(input.chains.is_empty());
    }

    #[test]
    fn parse_input_keeps_a_windows_path() {
        // The drive letter is a chain id, but the rest is not a chain list.
        let input = parse_input("C:\\data\\2oob.cif").unwrap();

        assert_eq!(input.path, "C:\\data\\2oob.cif");
        assert!(input.chains.is_empty());
    }

    #[test]
    fn parse_input_takes_one_chain_two_times_as_a_path() {
        // 'A,A' is not a chain list, so the whole value is a path.
        let input = parse_input("2oob.cif:A,A").unwrap();

        assert_eq!(input.path, "2oob.cif:A,A");
        assert!(input.chains.is_empty());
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
                receptor_chains: chains(&["A"]),
                ligand_chains: chains(&["B"]),
            }
        );
    }

    #[test]
    fn parse_reference_reads_a_partner_of_several_chains() {
        assert_eq!(
            parse_reference("9qfw.cif:H,L:A,B").unwrap(),
            Reference {
                path: "9qfw.cif".to_string(),
                receptor_chains: chains(&["H", "L"]),
                ligand_chains: chains(&["A", "B"]),
            }
        );
    }

    #[test]
    fn parse_reference_needs_two_chains() {
        let error = parse_reference("2oob.cif:A").unwrap_err();

        assert!(error.contains("the chains of each partner"), "{error}");
    }

    #[test]
    fn parse_reference_rejects_one_chain_two_times() {
        let error = parse_reference("2oob.cif:A:A").unwrap_err();

        assert!(error.contains("two times"), "{error}");
    }

    #[test]
    fn parse_reference_rejects_a_chain_that_is_in_both_partners() {
        let error = parse_reference("9qfw.cif:H,L:A,L").unwrap_err();

        assert!(error.contains("'L' occurs two times"), "{error}");
    }

    #[test]
    fn display_gives_the_form_that_the_parsers_read() {
        for value in [
            "2oob.cif:A",
            "2oob.cif",
            "1a2k.cif:A,B",
            "/data/run:2026/2oob.cif:AA",
        ] {
            assert_eq!(parse_input(value).unwrap().to_string(), value);
        }
        for value in ["ref.cif:A:B", "ref.cif:A,B:C"] {
            assert_eq!(parse_reference(value).unwrap().to_string(), value);
        }
    }
}
