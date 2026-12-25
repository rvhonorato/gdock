use gdock::commands::{self, or_exit};
use gdock::constants;
use gdock::constants::{
    DEFAULT_W_AIR, DEFAULT_W_CLASH, DEFAULT_W_DESOLV, DEFAULT_W_ELEC, DEFAULT_W_VDW,
};
use gdock::input;
use gdock::restraints;
use gdock::select;

use clap::Command;

/// Read restraint pairs from a file of `A.3:B.6` pairs, one to a line or
/// separated by commas.
fn parse_restraints_file(restraints_file_path: &str) -> Result<Vec<restraints::Pair>, String> {
    let contents = std::fs::read_to_string(restraints_file_path)
        .map_err(|e| format!("Cannot open restraints file '{restraints_file_path}': {e}"))?;
    restraints::parse_pairs(&contents)
}

/// Read the `--restraints` value: a HADDOCK `.tbl` file, a file of pairs, or
/// the pairs themselves. The two inputs give the chains of each partner, which
/// a `.tbl` needs.
fn read_restraints(
    value: &str,
    receptor: &input::Input,
    ligand: &input::Input,
) -> Vec<restraints::Pair> {
    if value.ends_with(".tbl") {
        return commands::restraints::tbl_to_pairs(value, receptor, ligand);
    }
    if std::path::Path::new(value).is_file() {
        return or_exit(parse_restraints_file(value));
    }
    or_exit(restraints::parse_pairs(value))
}

fn required_input(matches: &clap::ArgMatches, name: &str) -> input::Input {
    matches
        .get_one::<input::Input>(name)
        .expect("clap requires this argument")
        .clone()
}

fn main() {
    const VERSION: &str = env!("CARGO_PKG_VERSION");

    // Common arguments for receptor and ligand
    let receptor_arg = clap::Arg::new("receptor")
        .long("receptor")
        .short('r')
        .value_name("FILE[:CHAINS]")
        .help(
            "Receptor mmCIF file, and the chains to read \
             (for example 2oob.cif:A or 1a2k.cif:A,B)",
        )
        .value_parser(input::parse_input)
        .required(true);

    let ligand_arg = clap::Arg::new("ligand")
        .long("ligand")
        .short('l')
        .value_name("FILE[:CHAINS]")
        .help(
            "Ligand mmCIF file, and the chains to read \
             (for example 2oob.cif:B or 1a2k.cif:C,D)",
        )
        .value_parser(input::parse_input)
        .required(true);

    let reference_arg = clap::Arg::new("reference")
        .long("reference")
        .value_name("FILE:REC_CHAINS:LIG_CHAINS")
        .value_parser(input::parse_reference)
        .help(
            "Reference mmCIF complex for the DockQ metrics, with the chains of \
             each partner (for example 2oob.cif:A:B or 9qfw.cif:H,L:A,B)",
        );

    // Weight arguments (shared by run and score)
    let weight_args = [
        clap::Arg::new("w_vdw")
            .long("w_vdw")
            .value_name("WEIGHT")
            .help("Weight for VDW energy term")
            .value_parser(clap::value_parser!(f64)),
        clap::Arg::new("w_elec")
            .long("w_elec")
            .value_name("WEIGHT")
            .help("Weight for electrostatic energy term")
            .value_parser(clap::value_parser!(f64)),
        clap::Arg::new("w_desolv")
            .long("w_desolv")
            .value_name("WEIGHT")
            .help("Weight for desolvation energy term")
            .value_parser(clap::value_parser!(f64)),
        clap::Arg::new("w_air")
            .long("w_air")
            .value_name("WEIGHT")
            .help("Weight for AIR restraint energy term")
            .value_parser(clap::value_parser!(f64)),
        clap::Arg::new("w_clash")
            .long("w_clash")
            .value_name("WEIGHT")
            .help("Weight for the clash-count penalty term (0 to disable)")
            .value_parser(clap::value_parser!(f64)),
    ];

    let matches = Command::new("gdock")
        .version(VERSION)
        .author("Rodrigo V. Honorato")
        .about("Fast information-driven protein-protein docking using genetic algorithms")
        .subcommand_required(true)
        .subcommand(
            Command::new("run")
                .about("Run the genetic algorithm docking")
                .arg(receptor_arg.clone())
                .arg(ligand_arg.clone())
                .arg(
                    clap::Arg::new("restraints")
                        .long("restraints")
                        .value_name("PAIRS")
                        .help(
                            "Restraint pairs receptor:ligand, separated by commas, each \
                             residue as CHAIN.NUMBER (for example A.10:B.45,A.15:B.50). \
                             Also a file of such pairs, or a HADDOCK .tbl file",
                        )
                        .required(true),
                )
                .arg(reference_arg.clone())
                .arg(
                    clap::Arg::new("debug")
                        .long("debug")
                        .help("Debug mode: use DockQ as fitness (requires --reference)")
                        .action(clap::ArgAction::SetTrue),
                )
                .arg(
                    clap::Arg::new("output-dir")
                        .long("output-dir")
                        .short('o')
                        .value_name("DIR")
                        .help("Directory for the run file (default: current directory)"),
                )
                .arg(
                    clap::Arg::new("plain")
                        .long("plain")
                        .help("Write the run file as plain text, not gzip")
                        .action(clap::ArgAction::SetTrue),
                )
                .arg(
                    clap::Arg::new("nproc")
                        .long("nproc")
                        .short('n')
                        .value_name("NUM")
                        .help("Number of processors to use (default: total - 2)")
                        .value_parser(clap::value_parser!(usize)),
                )
                .args(weight_args.clone()),
        )
        .subcommand(
            Command::new("select")
                .about("Select the output models from a run file")
                .arg(
                    clap::Arg::new("input")
                        .value_name("RUN_FILE")
                        .help("The output of a run, .cif or .cif.gz")
                        .required(true),
                )
                .arg(
                    clap::Arg::new("criterion")
                        .long("criterion")
                        .value_name("CRITERION")
                        .help(
                            "'rank': the best unique decoys by one term (default); \
                             'cluster': the centre of each FCC cluster",
                        )
                        .value_parser(select::Criterion::NAMES)
                        .default_value("rank"),
                )
                .arg(
                    clap::Arg::new("top")
                        .long("top")
                        .value_name("N")
                        .help("How many models to write (default: the value in the run file)")
                        .value_parser(clap::value_parser!(usize)),
                )
                .arg(
                    clap::Arg::new("ordered-by")
                        .long("ordered-by")
                        .value_name("TERM")
                        .help("The term that 'rank' sorts by; lower is better")
                        .value_parser(select::Term::NAMES)
                        .default_value("score"),
                )
                .arg(
                    clap::Arg::new("fcc-cutoff")
                        .long("fcc-cutoff")
                        .value_name("FRACTION")
                        .help("Least fraction of common contacts of two cluster members")
                        .value_parser(clap::value_parser!(f64)),
                )
                .arg(
                    clap::Arg::new("contact-distance")
                        .long("contact-distance")
                        .value_name("ANGSTROMS")
                        .help("Distance that makes two residues a contact")
                        .value_parser(clap::value_parser!(f64)),
                )
                .arg(
                    clap::Arg::new("min-cluster-size")
                        .long("min-cluster-size")
                        .value_name("N")
                        .help("Least number of members of a cluster")
                        .value_parser(clap::value_parser!(usize)),
                )
                .arg(
                    clap::Arg::new("pool")
                        .long("pool")
                        .value_name("N")
                        .help("How many of the best unique decoys 'cluster' clusters")
                        .value_parser(clap::value_parser!(usize)),
                )
                .arg(
                    clap::Arg::new("output-dir")
                        .long("output-dir")
                        .short('o')
                        .value_name("DIR")
                        .help("Directory for models.cif (default: current directory)"),
                ),
        )
        .subcommand(
            Command::new("score")
                .about("Score structures without running the GA")
                .arg(receptor_arg.clone())
                .arg(ligand_arg.clone())
                .arg(
                    clap::Arg::new("restraints")
                        .long("restraints")
                        .value_name("PAIRS")
                        .help(
                            "Restraint pairs receptor:ligand, as in the run command \
                             (for example A.10:B.45). Also a file of such pairs, \
                             or a HADDOCK .tbl file. Optional",
                        ),
                )
                .arg(reference_arg.clone())
                .args(weight_args),
        )
        .subcommand(
            Command::new("restraints")
                .about("Generate restraints from interface contacts in a reference complex")
                .arg(receptor_arg)
                .arg(ligand_arg)
                .arg(
                    clap::Arg::new("cutoff")
                        .long("cutoff")
                        .value_name("ANGSTROMS")
                        .help("Distance cutoff for interface detection (default: 5.0)")
                        .value_parser(clap::value_parser!(f64)),
                )
                .arg(
                    clap::Arg::new("mode")
                        .long("mode")
                        .value_name("MODE")
                        .help("'ambig': cross-product OR-group per anchor (default); 'unambig': single closest partner per anchor")
                        .value_parser(["ambig", "unambig"])
                        .default_value("ambig"),
                ),
        )
        .get_matches();

    match matches.subcommand() {
        Some(("run", sub_m)) => {
            // Configure thread pool based on --nproc
            #[cfg(feature = "parallel")]
            {
                let total_cpus = std::thread::available_parallelism()
                    .map(|n| n.get())
                    .unwrap_or(1);
                let default_threads = if total_cpus > 2 { total_cpus - 2 } else { 1 };
                let requested_threads = sub_m.get_one::<usize>("nproc").copied();
                let num_threads = match requested_threads {
                    Some(n) if n > total_cpus => {
                        eprintln!(
                            "Warning: requested {} threads but only {} available, using {}",
                            n, total_cpus, default_threads
                        );
                        default_threads
                    }
                    Some(0) => {
                        eprintln!(
                            "Warning: --nproc must be at least 1, using {}",
                            default_threads
                        );
                        default_threads
                    }
                    Some(n) => n,
                    None => default_threads,
                };
                rayon::ThreadPoolBuilder::new()
                    .num_threads(num_threads)
                    .build_global()
                    .unwrap_or_else(|e| eprintln!("Warning: could not set thread pool: {}", e));
            }

            let receptor = required_input(sub_m, "receptor");
            let ligand = required_input(sub_m, "ligand");
            let reference = sub_m.get_one::<input::Reference>("reference").cloned();
            let debug_mode = sub_m.get_flag("debug");

            // Validate debug mode
            if debug_mode && reference.is_none() {
                eprintln!("Error: --debug requires --reference to be specified");
                std::process::exit(1);
            }

            let restraints_arg = sub_m.get_one::<String>("restraints").unwrap();
            let restraint_pairs = read_restraints(restraints_arg, &receptor, &ligand);

            let weights = constants::EnergyWeights::new(
                sub_m
                    .get_one::<f64>("w_vdw")
                    .copied()
                    .unwrap_or(DEFAULT_W_VDW),
                sub_m
                    .get_one::<f64>("w_elec")
                    .copied()
                    .unwrap_or(DEFAULT_W_ELEC),
                sub_m
                    .get_one::<f64>("w_desolv")
                    .copied()
                    .unwrap_or(DEFAULT_W_DESOLV),
                sub_m
                    .get_one::<f64>("w_air")
                    .copied()
                    .unwrap_or(DEFAULT_W_AIR),
                sub_m
                    .get_one::<f64>("w_clash")
                    .copied()
                    .unwrap_or(DEFAULT_W_CLASH),
            );

            let output_dir = sub_m.get_one::<String>("output-dir").cloned();

            commands::run::run(commands::run::RunConfig {
                receptor,
                ligand,
                restraint_pairs,
                reference,
                weights,
                debug_mode,
                output_dir,
                plain: sub_m.get_flag("plain"),
            });
        }
        Some(("select", sub_m)) => {
            let input = sub_m
                .get_one::<String>("input")
                .expect("clap requires this argument")
                .clone();
            let content = or_exit(gdock::structure::read_mmcif(&input));
            let record = or_exit(gdock::record::read(&content, &input));

            let name = |arg: &str| {
                sub_m
                    .get_one::<String>(arg)
                    .expect("clap gives this argument a default")
            };
            let criterion = select::Criterion::from_name(name("criterion"))
                .expect("clap allows only a known criterion");
            // The run file gives the defaults, so a selection with no option
            // repeats what the run itself would do.
            let mut selection = select::Selection::of(&record, criterion);
            if let Some(top) = sub_m.get_one::<usize>("top") {
                selection.top = *top;
            }
            selection.term =
                select::Term::from_name(name("ordered-by")).expect("clap allows only a known term");
            if let Some(cutoff) = sub_m.get_one::<f64>("fcc-cutoff") {
                selection.clustering.fcc_cutoff = *cutoff;
            }
            if let Some(distance) = sub_m.get_one::<f64>("contact-distance") {
                selection.clustering.contact_distance = *distance;
            }
            if let Some(size) = sub_m.get_one::<usize>("min-cluster-size") {
                selection.clustering.min_cluster_size = *size;
            }
            if let Some(pool) = sub_m.get_one::<usize>("pool") {
                selection.pool = *pool;
            }

            commands::select::run(commands::select::SelectConfig {
                input,
                record,
                selection,
                output_dir: sub_m.get_one::<String>("output-dir").cloned(),
            });
        }
        Some(("score", sub_m)) => {
            let receptor = required_input(sub_m, "receptor");
            let ligand = required_input(sub_m, "ligand");
            let reference = sub_m.get_one::<input::Reference>("reference").cloned();

            let restraint_pairs = sub_m
                .get_one::<String>("restraints")
                .map(|value| read_restraints(value, &receptor, &ligand));

            let weights = constants::EnergyWeights::new(
                sub_m
                    .get_one::<f64>("w_vdw")
                    .copied()
                    .unwrap_or(DEFAULT_W_VDW),
                sub_m
                    .get_one::<f64>("w_elec")
                    .copied()
                    .unwrap_or(DEFAULT_W_ELEC),
                sub_m
                    .get_one::<f64>("w_desolv")
                    .copied()
                    .unwrap_or(DEFAULT_W_DESOLV),
                sub_m
                    .get_one::<f64>("w_air")
                    .copied()
                    .unwrap_or(DEFAULT_W_AIR),
                sub_m
                    .get_one::<f64>("w_clash")
                    .copied()
                    .unwrap_or(DEFAULT_W_CLASH),
            );

            commands::score::score(receptor, ligand, restraint_pairs, reference, weights);
        }
        Some(("restraints", sub_m)) => {
            let receptor = required_input(sub_m, "receptor");
            let ligand = required_input(sub_m, "ligand");
            let cutoff = sub_m.get_one::<f64>("cutoff").copied().unwrap_or(5.0);
            let mode = sub_m.get_one::<String>("mode").unwrap().as_str();
            if mode == "unambig" {
                commands::restraints::generate_restraints_unambig(receptor, ligand, cutoff);
            } else {
                commands::restraints::generate_restraints(receptor, ligand, cutoff);
            }
        }
        _ => unreachable!("subcommand_required prevents this"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_restraints_file_reads_the_pairs_of_a_file() {
        let dir = gdock::utils::get_unique_tempdir();
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("restraints.txt");
        std::fs::write(&path, "A.10:B.45\nA.15:B.50\n").unwrap();

        let pairs = parse_restraints_file(path.to_str().unwrap()).unwrap();

        assert_eq!(restraints::format_pairs(&pairs), "A.10:B.45,A.15:B.50");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn parse_restraints_file_reports_a_missing_file() {
        let error = parse_restraints_file("does_not_exist.txt").unwrap_err();

        assert!(error.contains("Cannot open restraints file"), "{error}");
    }
}
