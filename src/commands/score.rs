use super::{inputs_of, read_evaluator, read_or_exit, warn_about_unused_chains};
use crate::api;
use crate::constants::EnergyWeights;
use crate::fitness;
use crate::input::{Input, Reference};
use crate::restraints;

/// Score one complex and print the result to stdout, in TSV format.
pub fn score(
    receptor_input: Input,
    ligand_input: Input,
    restraint_pairs: Option<Vec<(i32, i32)>>,
    reference: Option<Reference>,
    weights: EnergyWeights,
) {
    let receptor = read_or_exit(&receptor_input);
    let ligand = read_or_exit(&ligand_input);
    warn_about_unused_chains(&inputs_of(
        &receptor_input,
        &ligand_input,
        reference.as_ref(),
    ));

    let mut columns = vec!["score", "vdw", "elec", "desolv", "clash"];
    if restraint_pairs.is_some() {
        columns.push("air");
    }
    columns.extend(["w_vdw", "w_elec", "w_desolv", "w_air", "w_clash"]);
    if reference.is_some() {
        columns.extend(["dockq", "lrmsd", "irmsd", "fnat"]);
    }
    println!("{}", columns.join("\t"));

    let terms = api::score(&receptor, &ligand, &weights);

    // The AIR energy needs restraints, so api::score leaves it out.
    let air = match &restraint_pairs {
        Some(pairs) => {
            // The same restraints and the same term as the GA, so a score agrees with a run.
            let restraints =
                restraints::create_ambiguous_restraints_from_pairs(&receptor, &ligand, pairs);
            fitness::air_energy_ambiguous(&restraints, &receptor, &ligand)
        }
        None => 0.0,
    };

    let mut values = vec![
        format!("{:.3}", terms.total + weights.air * air),
        format!("{:.3}", terms.vdw),
        format!("{:.3}", terms.elec),
        format!("{:.3}", terms.desolv),
        terms.clash.to_string(),
    ];
    if restraint_pairs.is_some() {
        values.push(format!("{air:.3}"));
    }
    values.extend([
        weights.vdw.to_string(),
        weights.elec.to_string(),
        weights.desolv.to_string(),
        weights.air.to_string(),
        weights.clash.to_string(),
    ]);

    // The DockQ metrics need a reference complex.
    if let Some(reference) = &reference {
        let evaluator = read_evaluator(reference);
        let metrics = evaluator.calc_metrics(&ligand);

        values.extend([
            format!("{:.3}", metrics.dockq),
            format!("{:.2}", metrics.rmsd),
            format!("{:.2}", metrics.irmsd),
            format!("{:.3}", metrics.fnat),
        ]);
    }

    println!("{}", values.join("\t"));
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::constants;

    fn input(chain: &str) -> Input {
        Input {
            path: "data/2oob.cif.gz".to_string(),
            chains: vec![chain.to_string()],
        }
    }

    #[test]
    fn test_score_basic() {
        // The output goes to stdout, so this test only shows that the function
        // runs without a panic.
        score(
            input("A"),
            input("B"),
            None,
            None,
            constants::EnergyWeights::default(),
        );
    }
}
