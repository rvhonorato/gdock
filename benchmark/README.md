# Benchmark and calibration

Two evaluation pipelines for gdock, in one folder:

- **benchmark**: dock the 271 cases of [Protein-Protein Docking Benchmark
  5.5](https://zlab.umassmed.edu/benchmark/), then report the success rates.
  It answers "how good is this version?".
- **calibration**: score the decoy ensembles of the
  [dockground](https://dockground.compbio.ku.edu) set, then search the energy
  weights that rank the near-native decoy first. It answers "which weights
  should `constants.rs` hold?".

Both build the binaries, prepare mmCIF input, call gdock many times, and read
the numbers back. They share `common.py` (the cases, the complexes, the binary
lookup, the logging) and `cli.py` (the subcommands).

## Requirements

| Need | For |
|------|-----|
| `cargo` | `build`, which compiles the binaries |
| [`gemmi`](https://pypi.org/project/gemmi/) | the PDB to mmCIF conversion of both prepare steps |
| [`duckdb`](https://duckdb.org) (the CLI) | the benchmark extract step, with the `mmcif` community extension |
| [`numpy`](https://pypi.org/project/numpy/) | the grid search and the clash analysis |

A step imports its module only when it runs, so a missing package stops that
step alone.

## The binaries and the version

The binary of each version is `binary/gdock-<version>`, and `GDOCK_VERSION`
names the one to use. `./benchmark.py build` compiles one binary for each `v3*`
tag of the repository. Every step writes to `results/<version>/`, thus the
results of two versions never mix.

```bash
export GDOCK_VERSION=v3.0.0-rc.2
```

## benchmark.py

```bash
./benchmark.py <subcommand>
```

| Subcommand | What it does | Output |
|------------|--------------|--------|
| `build` | compile a binary for each `v3*` tag | `binary/gdock-<version>` |
| `prepare` | download Benchmark 5.5 and convert it to mmCIF | `data/<case>/` |
| `restraints` | write the interface restraints of each case | `data/<case>/restraints.txt` |
| `run` | `gdock run` and `gdock select` on every case | `results/<version>/<case>/` |
| `extract` | read the metrics out of the mmCIF files | `results.csv`, `summary.csv` |
| `report` | the numbers and the plots of one version | `benchmark.json`, `plot_*.svg` |
| `compare` | one row for each version that has a report | `results/comparison.csv` |
| `archive` | compress the run files of one version | `results/<version>/*.tar.xz` |
| `restore` | undo `archive` | the run files |
| `all` | `prepare`, `restraints`, `run`, `extract`, `report` | all of the above |

`prepare`, `restraints` and `compare` need no `GDOCK_VERSION`.

## calibrate.py

```bash
./calibrate.py <subcommand>
```

| Subcommand | What it does | Output |
|------------|--------------|--------|
| `prepare` | download the dockground set and convert it to mmCIF | `decoys/<complex>/` |
| `score` | `gdock score` on every decoy, all the weights at 1 | `raw_energies.tsv` |
| `grid` | search the weights that rank the near-native decoy first | `grid_search_results.tsv`, `optimized_weights.json` |
| `clash` | show what the weights do to the clashes of the best decoy | the terminal |
| `all` | `prepare`, `score`, `grid`, `clash` | all of the above |

Only `prepare` needs no `GDOCK_VERSION`. The calibration uses one binary,
because it writes one set of weights.

## How to run

On a Slurm cluster, with the two driver scripts of the repository root:

```bash
sbatch run-benchmark.sh       # every gdock 3 binary, then the comparison
sbatch run-calibration.sh     # one binary, the three calibration steps
```

Locally, one step at a time:

```bash
cd benchmark
./benchmark.py build
export GDOCK_VERSION=v3.0.0-rc.2
./benchmark.py all
./calibrate.py all
```

Every step is safe to run again. Each one skips the cases or the complexes that
are finished, so a run that stops can go on from where it was. `SLURM_CPUS_PER_TASK`
gives the processors of one docking; without it, a step takes the CPUs of the
machine less two.

## What the grid search does

`score` writes the four terms (`vdw`, `elec`, `desolv`, `clash`) of every decoy
with all the weights at 1. `grid` then weighs those terms again on its own grid
of weight sets, as one matrix product for each complex, and counts how often
the near-native decoy comes in the top 1, 5, 10, 20 and 50. The order of the
results copies the old R script: the mean rank first, then the top rates.

`clash` reads that table and shows the trade that the rates hide. A weight set
can rank the near-native decoy well and still put a decoy full of clashes at
the top of the list.

## The data

Git ignores every folder here: `binary/`, `data/`, `decoys/` and `results/`.
They hold local data only: the downloads, the run files and the results of each version.
The results of gdock 2 stay in the old
[`gdock-benchmark`](https://codeberg.org/rvhonorato/gdock-benchmark) repository.
