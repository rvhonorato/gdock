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
| [`duckdb`](https://duckdb.org) (the CLI) | the benchmark extract step; it installs the `mmcif` community extension itself on the first run, which needs the network once |
| [`numpy`](https://pypi.org/project/numpy/) | the grid search |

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
| `all` | `prepare`, `score`, `grid` | all of the above |

Only `prepare` needs no `GDOCK_VERSION`. The calibration uses one binary,
because it writes one set of weights.

## How to run

```bash
./benchmark.py build
export GDOCK_VERSION=v3.0.0-rc.2
./benchmark.py all
./calibrate.py all
```

Every step is safe to run again. Each one skips the cases or the complexes that
are finished, so a run that stops can go on from where it was. A step takes the
CPUs of the machine less two, or the value of `SLURM_CPUS_PER_TASK` if it is set.

## What the grid search does

`score` writes the two terms (`vdw`, `desolv`) of every decoy with both weights
at 1. `grid` then weighs them again on its own grid of weight sets, as one
matrix product for each complex, and counts
how often the near-native decoy comes in the top 1, 5, 10, 20 and 50. The table
is sorted by the top 1, because that is the cut that carries the information:
on 100 decoys chance gives a top 1 of 1% and a top 50 of 50%. The wider cuts
break a tie, and the mean rank is the last one.

The grid holds `w_vdw` at 1, because only the ratios of the weights change a
ranking, so the search has one free value: `w_desolv`, from -0.5 to 0.5. The
range covers both signs on purpose, so the table shows the rate falling on each
side of the peak, and the sign of the term comes from the data. The score holds no
electrostatic term and no clash count, so neither is calibrated; `src/fitness.rs`
holds the note that says why.

## The data

Git ignores every folder here: `binary/`, `data/`, `decoys/` and `results/`.
They hold local data only: the downloads, the run files and the results of each version.
The results of gdock 2 stay in the old
[`gdock-benchmark`](https://codeberg.org/rvhonorato/gdock-benchmark) repository.
