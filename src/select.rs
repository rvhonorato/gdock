//! Select the output decoys from a run file.
//!
//! A run writes every individual of every generation. This module picks the
//! decoys to write out, by one of two criteria:
//!
//! - `Rank`: the best decoys by the score or by one energy term.
//! - `Cluster`: the centres of the FCC clusters of the candidate pool.
//!
//! Both drop the near duplicates with the niche of the run
//! ([`crate::similarity`]), so a selection never gives two decoys that the
//! run would call the same.

use std::collections::HashSet;

use crate::clustering::{self, ClusteringConfig};
use crate::hall_of_fame::HallOfFameEntry;
use crate::output::Individual;
use crate::record::Record;
use crate::runner::{Cluster, Decoy};
use crate::similarity::{self, Thresholds};

/// How to pick the decoys.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Criterion {
    /// The best decoys by one term.
    Rank,
    /// The centre of each FCC cluster, best cluster first.
    Cluster,
}

impl Criterion {
    /// Every name, for the CLI to accept.
    pub const NAMES: [&'static str; 2] = ["rank", "cluster"];

    pub fn as_str(self) -> &'static str {
        match self {
            Criterion::Rank => "rank",
            Criterion::Cluster => "cluster",
        }
    }

    /// The criterion of a name of [`Criterion::NAMES`].
    pub fn from_name(name: &str) -> Option<Self> {
        [Criterion::Rank, Criterion::Cluster]
            .into_iter()
            .find(|c| c.as_str() == name)
    }
}

/// The value that `Rank` sorts by. Lower is better for each of them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Term {
    Score,
    Vdw,
    Elec,
    Desolv,
    Air,
    Clash,
}

impl Term {
    /// Every term, in the sequence of [`Term::NAMES`].
    pub const ALL: [Term; 6] = [
        Term::Score,
        Term::Vdw,
        Term::Elec,
        Term::Desolv,
        Term::Air,
        Term::Clash,
    ];

    /// Every name, for the CLI to accept.
    pub const NAMES: [&'static str; 6] = ["score", "vdw", "elec", "desolv", "air", "clash"];

    pub fn as_str(self) -> &'static str {
        match self {
            Term::Score => "score",
            Term::Vdw => "vdw",
            Term::Elec => "elec",
            Term::Desolv => "desolv",
            Term::Air => "air",
            Term::Clash => "clash",
        }
    }

    /// The term of a name of [`Term::NAMES`].
    pub fn from_name(name: &str) -> Option<Self> {
        Term::ALL.into_iter().find(|t| t.as_str() == name)
    }

    fn of(self, entry: &HallOfFameEntry) -> f64 {
        match self {
            Term::Score => entry.fitness,
            Term::Vdw => entry.vdw,
            Term::Elec => entry.elec,
            Term::Desolv => entry.desolv,
            Term::Air => entry.air,
            Term::Clash => entry.clash,
        }
    }
}

/// What a selection does. [`Selection::of`] takes the defaults of the run
/// from the file, so a selection with no option repeats what the run did.
#[derive(Debug, Clone)]
pub struct Selection {
    pub criterion: Criterion,
    /// How many decoys to write.
    pub top: usize,
    /// The term that `Rank` sorts by. `Cluster` sorts its centres by score.
    pub term: Term,
    pub clustering: ClusteringConfig,
    /// Two decoys closer than this are the same decoy.
    pub niche: Thresholds,
    /// How many candidates `Cluster` clusters.
    pub pool: usize,
}

impl Selection {
    /// The selection that the run itself would do, from the settings of the
    /// file. The CLI then overrides what the user gave.
    pub fn of(record: &Record, criterion: Criterion) -> Self {
        let settings = &record.settings;
        Self {
            criterion,
            top: settings.num_output_models,
            term: Term::Score,
            clustering: settings.clustering.clone(),
            niche: settings.niche,
            pool: settings.hall_of_fame_max_size,
        }
    }

    /// The parameters of this selection, for `_ma_software_parameter`.
    pub fn parameters(&self) -> Vec<(&'static str, String, &'static str)> {
        let mut parameters = vec![
            ("criterion", self.criterion.as_str().to_string(), "string"),
            ("top", self.top.to_string(), "integer"),
            (
                "uniqueness_rotation",
                self.niche.rotation.to_string(),
                "float",
            ),
            (
                "uniqueness_translation",
                self.niche.translation.to_string(),
                "float",
            ),
        ];
        match self.criterion {
            Criterion::Rank => {
                parameters.insert(1, ("ordered_by", self.term.as_str().to_string(), "string"));
            }
            Criterion::Cluster => parameters.extend([
                (
                    "fcc_cutoff",
                    self.clustering.fcc_cutoff.to_string(),
                    "float",
                ),
                (
                    "fcc_strictness",
                    self.clustering.strictness.to_string(),
                    "float",
                ),
                (
                    "contact_distance",
                    self.clustering.contact_distance.to_string(),
                    "float",
                ),
                (
                    "min_cluster_size",
                    self.clustering.min_cluster_size.to_string(),
                    "integer",
                ),
                ("pool", self.pool.to_string(), "integer"),
            ]),
        }
        parameters
    }

    /// One sentence for `_ma_protocol_step.details`.
    pub fn details(&self) -> String {
        match self.criterion {
            Criterion::Rank => format!(
                "the {} unique individuals with the lowest {}",
                self.top,
                self.term.as_str()
            ),
            Criterion::Cluster => format!(
                "FCC clustering of the {} best unique individuals at a cutoff \
                 of {}; the centre of each of the {} best clusters",
                self.pool, self.clustering.fcc_cutoff, self.top
            ),
        }
    }
}

/// The decoys that `selection` picks from `record`, best first.
pub fn select(record: &Record, selection: &Selection) -> Vec<Decoy> {
    match selection.criterion {
        Criterion::Rank => by_rank(record, selection),
        Criterion::Cluster => by_cluster(record, selection),
    }
}

/// One individual that a selection kept, before it becomes a decoy.
struct Candidate {
    /// Its place in `record.individuals`.
    index: usize,
    /// Its place in the order of the term, from 1.
    score_rank: usize,
}

/// The individuals in the sequence of one term, best first.
fn ordered(individuals: &[Individual], term: Term) -> Vec<usize> {
    let mut order: Vec<usize> = (0..individuals.len()).collect();
    order.sort_by(|&a, &b| {
        term.of(&individuals[a].entry)
            .total_cmp(&term.of(&individuals[b].entry))
    });
    order
}

/// The unique individuals of an ordered list, at most `limit` of them. The
/// genes go in as an iterator, because [`similarity::unique_indices`] stops
/// at `limit` and a run holds tens of thousands of individuals.
fn candidates(
    individuals: &[Individual],
    order: &[usize],
    limit: usize,
    t: &Thresholds,
) -> Vec<Candidate> {
    similarity::unique_indices(order.iter().map(|&i| &individuals[i].entry.genes), limit, t)
        .into_iter()
        .map(|rank| Candidate {
            index: order[rank],
            score_rank: rank + 1,
        })
        .collect()
}

/// The decoy of one candidate, with the coordinates that its genes give.
fn decoy_of(record: &Record, candidate: &Candidate, cluster: Option<Cluster>) -> Decoy {
    let individual = &record.individuals[candidate.index];
    Decoy {
        entry: individual.entry.clone(),
        ligand: record.docked(individual),
        score_rank: candidate.score_rank,
        cluster,
        metrics: individual.metrics,
    }
}

fn by_rank(record: &Record, selection: &Selection) -> Vec<Decoy> {
    let order = ordered(&record.individuals, selection.term);
    candidates(&record.individuals, &order, selection.top, &selection.niche)
        .iter()
        .map(|candidate| decoy_of(record, candidate, None))
        .collect()
}

/// Cluster the best unique candidates, then give the centre of each of the
/// best clusters. The pool is the same size as the Hall of Fame of the run,
/// so the clustering sees the same breadth of decoys that the run saw.
fn by_cluster(record: &Record, selection: &Selection) -> Vec<Decoy> {
    let order = ordered(&record.individuals, Term::Score);
    let pool = candidates(
        &record.individuals,
        &order,
        selection.pool,
        &selection.niche,
    );

    // Keep the contacts of each candidate, not its atoms: a pool holds
    // hundreds of candidates, and each decoy is a molecule of its own. The
    // receptor is the same for all of them, so its residues are grouped one
    // time.
    let receptor = clustering::Receptor::of(&record.receptor);
    let contacts: Vec<_> = pool
        .iter()
        .map(|candidate| {
            let ligand = record.docked(&record.individuals[candidate.index]);
            receptor.contacts_with(&ligand, selection.clustering.contact_distance)
        })
        .collect();
    let clusters = clustering::cluster_contact_sets(&contacts, &selection.clustering);

    // The centre of each cluster, the best score first. That is already the
    // output order, so each centre becomes its decoy in one pass.
    let fitness = |member: usize| record.individuals[pool[member].index].entry.fitness;
    let mut centres: Vec<(usize, usize)> =
        clusters.iter().map(|c| (c.center_idx, c.size)).collect();
    centres.sort_by(|a, b| fitness(a.0).total_cmp(&fitness(b.0)));

    centres
        .into_iter()
        .take(selection.top)
        .enumerate()
        .map(|(rank, (member, size))| {
            let cluster = Cluster {
                rank: rank + 1,
                size,
            };
            decoy_of(record, &pool[member], Some(cluster))
        })
        .collect()
}

/// The `_gdock_individual` row of each decoy, so that the pointers of
/// `_gdock_model` name rows that the file holds.
pub fn individuals_of(record: &Record, decoys: &[Decoy]) -> Vec<Individual> {
    let wanted: HashSet<(u64, usize)> = decoys
        .iter()
        .map(|d| (d.entry.generation, d.entry.individual))
        .collect();
    record
        .individuals
        .iter()
        .filter(|i| wanted.contains(&(i.entry.generation, i.entry.individual)))
        .cloned()
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::api::{dock, DockParams};
    use crate::input::Input;
    use crate::record;
    use crate::structure::read_structure;

    /// A short run, read back as a record.
    fn record() -> Record {
        record_of(3, 20)
    }

    fn record_of(max_generations: u64, population_size: u64) -> Record {
        let receptor = read_structure("data/2oob.cif.gz", &["A"]).unwrap();
        let ligand = read_structure("data/2oob.cif.gz", &["B"]).unwrap();
        let params = DockParams {
            max_generations,
            population_size,
            ..DockParams::default()
        };
        let run = dock(
            receptor,
            ligand,
            &crate::restraints::parse_pairs("A.933:B.6").unwrap(),
            &params,
        );
        let input = |chain: &str| Input {
            path: "data/2oob.cif.gz".to_string(),
            chains: vec![chain.to_string()],
        };
        let text = run.to_cif(input("A"), input("B"), None);
        record::read(&text, "run.cif").unwrap()
    }

    #[test]
    fn rank_gives_the_best_unique_decoys_by_the_term() {
        let record = record();
        let selection = Selection {
            top: 3,
            ..Selection::of(&record, Criterion::Rank)
        };
        let decoys = select(&record, &selection);

        assert_eq!(decoys.len(), 3);
        // Best first, and the best individual of the run is the best decoy.
        let best = record
            .individuals
            .iter()
            .map(|i| i.entry.fitness)
            .fold(f64::INFINITY, f64::min);
        assert_eq!(decoys[0].entry.fitness, best);
        assert!(decoys[0].entry.fitness <= decoys[1].entry.fitness);
        assert!(decoys[1].entry.fitness <= decoys[2].entry.fitness);
        assert_eq!(decoys[0].score_rank, 1);
        // Each decoy has its coordinates, and no two are the same decoy.
        assert!(decoys.iter().all(|d| !d.ligand.0.is_empty()));
        for (i, a) in decoys.iter().enumerate() {
            for b in &decoys[i + 1..] {
                assert!(
                    crate::similarity::find_similar(
                        &a.entry.genes,
                        [&b.entry.genes],
                        &selection.niche
                    )
                    .is_none(),
                    "two decoys of one niche"
                );
            }
        }
    }

    #[test]
    fn rank_takes_the_term_that_the_caller_gives() {
        let record = record();
        let selection = Selection {
            top: 2,
            term: Term::Vdw,
            ..Selection::of(&record, Criterion::Rank)
        };
        let decoys = select(&record, &selection);

        let best_vdw = record
            .individuals
            .iter()
            .map(|i| i.entry.vdw)
            .fold(f64::INFINITY, f64::min);
        assert_eq!(decoys[0].entry.vdw, best_vdw);
        assert!(decoys[0].entry.vdw <= decoys[1].entry.vdw);
    }

    #[test]
    fn top_limits_the_decoys() {
        let record = record();
        for top in [1, 2, 5] {
            let selection = Selection {
                top,
                ..Selection::of(&record, Criterion::Rank)
            };
            assert_eq!(select(&record, &selection).len(), top);
        }
    }

    #[test]
    fn cluster_gives_the_centre_of_each_cluster() {
        // The decoys of a short run share few contacts, so this test runs
        // longer and clusters at a lower bar than a real run.
        let record = record_of(12, 30);
        let selection = Selection {
            pool: 60,
            clustering: ClusteringConfig {
                min_cluster_size: 2,
                fcc_cutoff: 0.1,
                ..record.settings.clustering.clone()
            },
            ..Selection::of(&record, Criterion::Cluster)
        };
        let decoys = select(&record, &selection);

        assert!(!decoys.is_empty(), "the pool gives no cluster");
        for (i, decoy) in decoys.iter().enumerate() {
            let cluster = decoy.cluster.expect("each decoy is a cluster centre");
            assert_eq!(cluster.rank, i + 1);
            assert!(cluster.size >= 2);
        }
        // The clusters come in the sequence of the score of their centre.
        for pair in decoys.windows(2) {
            assert!(pair[0].entry.fitness <= pair[1].entry.fitness);
        }
    }

    #[test]
    fn every_name_is_the_name_of_a_criterion_or_a_term() {
        // The CLI takes these lists, so a name that no enum reads would let
        // the command line accept a value that the selection cannot use.
        for name in Criterion::NAMES {
            assert_eq!(Criterion::from_name(name).unwrap().as_str(), name);
        }
        for name in Term::NAMES {
            assert_eq!(Term::from_name(name).unwrap().as_str(), name);
        }
        assert_eq!(Term::ALL.len(), Term::NAMES.len());
        assert!(Term::from_name("rmsd").is_none());
    }

    #[test]
    fn a_selection_with_no_option_repeats_the_run() {
        let record = record();
        let selection = Selection::of(&record, Criterion::Rank);
        assert_eq!(selection.top, record.settings.num_output_models);
        assert_eq!(selection.niche.rotation, record.settings.niche.rotation);
        assert_eq!(selection.pool, record.settings.hall_of_fame_max_size);
        assert_eq!(
            selection.clustering.fcc_cutoff,
            record.settings.clustering.fcc_cutoff
        );
    }

    #[test]
    fn the_parameters_name_the_criterion_and_its_values() {
        let record = record();
        let rank = Selection {
            top: 7,
            term: Term::Air,
            ..Selection::of(&record, Criterion::Rank)
        };
        let names: Vec<&str> = rank.parameters().iter().map(|(n, _, _)| *n).collect();
        assert_eq!(
            names,
            [
                "criterion",
                "ordered_by",
                "top",
                "uniqueness_rotation",
                "uniqueness_translation"
            ]
        );
        let values: Vec<String> = rank
            .parameters()
            .iter()
            .map(|(_, v, _)| v.clone())
            .collect();
        assert_eq!(values[0], "rank");
        assert_eq!(values[1], "air");
        assert_eq!(values[2], "7");

        let cluster = Selection::of(&record, Criterion::Cluster);
        let names: Vec<&str> = cluster.parameters().iter().map(|(n, _, _)| *n).collect();
        assert!(names.contains(&"fcc_cutoff"), "{names:?}");
        assert!(names.contains(&"pool"), "{names:?}");
        assert!(!names.contains(&"ordered_by"), "{names:?}");
    }

    #[test]
    fn individuals_of_gives_the_row_of_each_decoy() {
        let record = record();
        let selection = Selection {
            top: 3,
            ..Selection::of(&record, Criterion::Rank)
        };
        let decoys = select(&record, &selection);
        let individuals = individuals_of(&record, &decoys);

        assert_eq!(individuals.len(), decoys.len());
        for decoy in &decoys {
            assert!(individuals
                .iter()
                .any(|i| i.entry.generation == decoy.entry.generation
                    && i.entry.individual == decoy.entry.individual));
        }
    }
}
