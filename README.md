# gdock

**Information-driven protein-protein docking using a genetic algorithm**

[![License](https://img.shields.io/badge/license-0BSD-blue)](https://codeberg.org/rvhonorato/gdock/src/branch/main/LICENSE)
[![DOI](https://zenodo.org/badge/264535556.svg)](https://doi.org/10.5281/zenodo.18863556)

[![ci](https://codeberg.org/rvhonorato/gdock/badges/workflows/ci.yml/badge.svg)](https://codeberg.org/rvhonorato/gdock/actions?workflow=ci.yml)
[![py](https://codeberg.org/rvhonorato/gdock/badges/workflows/py.yml/badge.svg)](https://codeberg.org/rvhonorato/gdock/actions?workflow=py.yml)
[![Crates.io Version](https://img.shields.io/crates/v/gdock)](https://crates.io/crates/gdock)
[![PyPI Python Version](https://img.shields.io/pypi/pyversions/gdock)](https://pypi.org/project/gdock/)


<img src="https://codeberg.org/rvhonorato/gdock/raw/branch/main/imgs/gdock_logo.png" alt="gdock_logo" width="350">

> **The main source repository has moved to
> [Codeberg](https://codeberg.org/rvhonorato/gdock).** GitHub remains available
> as a mirror; please open issues and pull requests on Codeberg.

gdock is a fast protein-protein docking tool written in Rust that uses
restraints and energy components to guide the docking process. It combines a
genetic algorithm with physics-based scoring to find optimal protein-protein
complexes.

A web interface is available at [gdock.org](https://gdock.org) for running
docking jobs without installing anything locally.

## Contents

- [Features](#features)
- [Installation](#installation)
- [Quick Start](#quick-start)
- [Usage](#usage)
- [Command reference](#command-reference)
- [Input Format](#input-format)
- [Output](#output)
- [Algorithm](#algorithm)
- [Python](#python)
- [WebAssembly](#webassembly)
- [Website](#website)
- [Repository layout](#repository-layout)
- [Benchmark](#benchmark)
- [Contributing](#contributing)
- [Citation](#citation)
- [License](#license)

## Features

- **Fast**: Genetic algorithm with early stopping and elitism
- **Information-driven**: Uses residue restraints to guide docking
- **Flexible scoring**: Configurable energy weights (VDW, electrostatics,
  desolvation, restraints, clashes)
- **Clash penalty**: Decoys with overlapping atoms get a worse score
- **Quality metrics**: Optional DockQ calculation when reference structure is
  provided
- **Clustering**: FCC-based clustering to group similar solutions
- **Select after the run**: A run writes [one file](#output) with the full
  trace. `gdock select` writes the models from it, by rank or by cluster, as
  often as you want and with no new run
- **Bindings**: Use gdock from [Python](#python) (`pip install gdock`) or in the browser
  ([WebAssembly](#webassembly))

## Installation

```bash
cargo install gdock
```

Or build from source:

```bash
git clone https://codeberg.org/rvhonorato/gdock
cd gdock
cargo build --release
```

Requires [Rust](https://www.rust-lang.org/tools/install) 1.85 or later.

## Quick Start

```bash
# Get some input data
curl -sL https://files.rcsb.org/download/2OOB.cif -o 2oob.cif

# Run docking: chain A is the receptor, chain B is the ligand
gdock run \
  --receptor 2oob.cif:A \
  --ligand 2oob.cif:B \
  --restraints A.933:B.6,A.936:B.8,A.940:B.42,A.941:B.44,A.946:B.45,A.950:B.46
```

The run writes one file, `gdock_run_<timestamp>.cif.gz`. It holds the trace
of the run, not the models. Write the models from it:

```bash
gdock select gdock_run_20261222T134334Z.cif.gz
```

Most docking runs complete in ~15 seconds on standard hardware. A selection
takes under a second, so you can try other criteria on the same run.

## Usage

`gdock` has four subcommands: `run`, `select`, `score`, and `restraints`.
A docking is two steps: `run` searches, and `select` writes the models.

### Docking (`run`)

Run the full genetic algorithm docking:

```bash
gdock run \
  --receptor receptor.cif:A \
  --ligand ligand.cif:B \
  --restraints A.933:B.6,A.936:B.8,A.940:B.42
```

With a reference complex for the DockQ metrics. The reference needs the chains
of each partner, the receptor chains first:

```bash
gdock run \
  --receptor receptor.cif:A \
  --ligand ligand.cif:B \
  --restraints A.933:B.6,A.936:B.8,A.940:B.42 \
  --reference native.cif:A:B
```

See the [Command reference](#command-reference) for all options.

### Select the models (`select`)

A run writes its trace, not its models. `select` reads a run file and writes
`models.cif`:

```bash
gdock select gdock_run_20261222T134334Z.cif.gz
```

The run file holds every individual of every generation, so a selection
needs no new run, and no input file. There are two criteria:

- `--criterion rank` (default): the best unique decoys by one term.
  `--ordered-by` picks the term: `score` (default), `vdw`, `elec`, `desolv`,
  `air` or `clash`. Lower is better.
- `--criterion cluster`: FCC clustering, and the centre of each cluster.
  `--pool` sets how many of the best unique decoys to cluster.

`--top N` sets how many models to write. Each criterion starts from the
settings that the run file records, so a selection with no option uses the
settings of the run that made the file. Each option overrides one value:

```bash
# The 20 best decoys by score
gdock select run.cif.gz --top 20

# The 20 best by van der Waals energy
gdock select run.cif.gz --top 20 --ordered-by vdw

# The centre of each cluster, with a looser cutoff
gdock select run.cif.gz --criterion cluster --fcc-cutoff 0.4

# Every unique decoy of the run, best first
gdock select run.cif.gz --top 100000
```

Both criteria drop a decoy that is almost the same as one already selected.
The rule is the one that the run uses inside its Hall of Fame: two decoys are
the same if their rotations are within 0.2 radian and their translations
within 2 Angstrom. So a selection never gives two decoys that the run itself
would call one.

`models.cif` records the criteria of the selection, and names the run file
that it came from. See [Output](#output).

### Scoring (`score`)

Calculate energy components without running the GA:

```bash
gdock score \
  --receptor receptor.cif:A \
  --ligand ligand.cif:B \
  --restraints A.933:B.6,A.936:B.8,A.940:B.42
```

### Generate restraints (`restraints`)

Generate restraints from interface contacts in a native structure:

```bash
gdock restraints \
  --receptor native.cif:A \
  --ligand native.cif:B \
  --cutoff 5.0
```

The command prints the pairs to the standard output, in the format that
`--restraints` accepts. There are two modes:

- `--mode ambig` (default): each interface residue of the receptor is paired
  with each interface residue of the ligand.
- `--mode unambig`: each interface residue of the receptor is paired with its
  closest ligand residue only.

## Command reference

```
$ gdock -h
Fast information-driven protein-protein docking using genetic algorithms

Usage: gdock <COMMAND>

Commands:
  run         Run the genetic algorithm docking
  select      Select the output models from a run file
  score       Score structures without running the GA
  restraints  Generate restraints from interface contacts in a reference complex
  help        Print this message or the help of the given subcommand(s)

Options:
  -h, --help     Print help
  -V, --version  Print version
```

```
$ gdock run -h
Run the genetic algorithm docking

Usage: gdock run [OPTIONS] --receptor <FILE[:CHAINS]> --ligand <FILE[:CHAINS]> --restraints <PAIRS>

Options:
  -r, --receptor <FILE[:CHAINS]>
          Receptor mmCIF file, and the chains to read (for example 2oob.cif:A or 1a2k.cif:A,B)
  -l, --ligand <FILE[:CHAINS]>
          Ligand mmCIF file, and the chains to read (for example 2oob.cif:B or 1a2k.cif:C,D)
      --restraints <PAIRS>
          Restraint pairs receptor:ligand, separated by commas, each residue as CHAIN.NUMBER (for example A.10:B.45,A.15:B.50). Also a file of such pairs, or a HADDOCK .tbl file
      --reference <FILE:REC_CHAINS:LIG_CHAINS>
          Reference mmCIF complex for the DockQ metrics, with the chains of each partner (for example 2oob.cif:A:B or 9qfw.cif:H,L:A,B)
      --debug
          Debug mode: use DockQ as fitness (requires --reference)
  -o, --output-dir <DIR>
          Directory for the run file (default: current directory)
      --plain
          Write the run file as plain text, not gzip
  -n, --nproc <NUM>
          Number of processors to use (default: total - 2)
      --w_vdw <WEIGHT>
          Weight for VDW energy term
      --w_elec <WEIGHT>
          Weight for electrostatic energy term
      --w_desolv <WEIGHT>
          Weight for desolvation energy term
      --w_air <WEIGHT>
          Weight for AIR restraint energy term
      --w_clash <WEIGHT>
          Weight for the clash-count penalty term (0 to disable)
  -h, --help
          Print help
```

```
$ gdock select -h
Select the output models from a run file

Usage: gdock select [OPTIONS] <RUN_FILE>

Arguments:
  <RUN_FILE>  The output of a run, .cif or .cif.gz

Options:
      --criterion <CRITERION>         'rank': the best unique decoys by one term (default); 'cluster': the centre of each FCC cluster [default: rank] [possible values: rank, cluster]
      --top <N>                       How many models to write (default: the value in the run file)
      --ordered-by <TERM>             The term that 'rank' sorts by; lower is better [default: score] [possible values: score, vdw, elec, desolv, air, clash]
      --fcc-cutoff <FRACTION>         Least fraction of common contacts of two cluster members
      --contact-distance <ANGSTROMS>  Distance that makes two residues a contact
      --min-cluster-size <N>          Least number of members of a cluster
      --pool <N>                      How many of the best unique decoys 'cluster' clusters
  -o, --output-dir <DIR>              Directory for models.cif (default: current directory)
  -h, --help                          Print help
```

```
$ gdock score -h
Score structures without running the GA

Usage: gdock score [OPTIONS] --receptor <FILE[:CHAINS]> --ligand <FILE[:CHAINS]>

Options:
  -r, --receptor <FILE[:CHAINS]>
          Receptor mmCIF file, and the chains to read (for example 2oob.cif:A or 1a2k.cif:A,B)
  -l, --ligand <FILE[:CHAINS]>
          Ligand mmCIF file, and the chains to read (for example 2oob.cif:B or 1a2k.cif:C,D)
      --restraints <PAIRS>
          Restraint pairs receptor:ligand, as in the run command (for example A.10:B.45). Also a file of such pairs, or a HADDOCK .tbl file. Optional
      --reference <FILE:REC_CHAINS:LIG_CHAINS>
          Reference mmCIF complex for the DockQ metrics, with the chains of each partner (for example 2oob.cif:A:B or 9qfw.cif:H,L:A,B)
      --w_vdw <WEIGHT>
          Weight for VDW energy term
      --w_elec <WEIGHT>
          Weight for electrostatic energy term
      --w_desolv <WEIGHT>
          Weight for desolvation energy term
      --w_air <WEIGHT>
          Weight for AIR restraint energy term
      --w_clash <WEIGHT>
          Weight for the clash-count penalty term (0 to disable)
  -h, --help
          Print help
```

```
$ gdock restraints -h
Generate restraints from interface contacts in a reference complex

Usage: gdock restraints [OPTIONS] --receptor <FILE[:CHAINS]> --ligand <FILE[:CHAINS]>

Options:
  -r, --receptor <FILE[:CHAINS]>  Receptor mmCIF file, and the chains to read (for example 2oob.cif:A or 1a2k.cif:A,B)
  -l, --ligand <FILE[:CHAINS]>    Ligand mmCIF file, and the chains to read (for example 2oob.cif:B or 1a2k.cif:C,D)
      --cutoff <ANGSTROMS>        Distance cutoff for interface detection (default: 5.0)
      --mode <MODE>               'ambig': cross-product OR-group per anchor (default); 'unambig': single closest partner per anchor [default: ambig] [possible values: ambig, unambig]
  -h, --help                      Print help
```

## Input Format

### Structure files

gdock reads mmCIF files (`.cif`), and gzip-compressed mmCIF files
(`.cif.gz`). It reads the `atom_site` category, and uses the `auth_asym_id`
and `auth_seq_id` values for the chain and the residue number. Only the first
model of a file is read.

Each structure argument has the form `FILE[:CHAINS]`, where `CHAINS` is one
chain or several separated by commas:

- **Receptor**: `--receptor 2oob.cif:A`, or `--receptor 1a2k.cif:A,B`
- **Ligand**: `--ligand 2oob.cif:B`
- **Reference** (optional): `--reference native.cif:A:B`, or
  `--reference 9qfw.cif:H,L:A,B`. Give the chains of each partner, the
  receptor chains first.

A chain is an `auth_asym_id` value. Leave the chains out if the file has one
chain. A partner of several chains moves as one rigid body. Its chains keep
their arrangement.

Two partners that come from two files may use the same chain id. The models
then hold two chains with that id, because gdock keeps the ids of the input.

The two partners can come from one entry or from two entries:

```bash
gdock run --receptor 2oob.cif:A --ligand 2oob.cif:B --restraints A.933:B.6
gdock run --receptor 1abc.cif:A --ligand 2xyz.cif:H --restraints A.933:H.6
```

gdock stops with an error, and prints the chains of the file, if a named chain
is not in it. It also warns about each chain that no partner reads. That chain
takes no part in the docking.

### Restraints

Comma-separated list of residue pairs in `receptor:ligand` format. Write each
residue as `CHAIN.NUMBER`:

```text
A.933:B.6,A.936:B.8,A.940:B.42
```

Write the insertion code after the residue number, as in `A.100A`.

These indicate which residues should be in contact, based on experimental data
or other information sources.

`--restraints` accepts one of these:

- The list of pairs.
- The path of a text file that contains the pairs, one to a line or separated
  by commas.
- The path of a HADDOCK AIR file. The file name must end in `.tbl`.

gdock reads the `.tbl` file as follows. The segid of a selection is the chain
of its residue. gdock compares the segid and the chain id without case. A
residue is active if it is the first selection of an `assign` statement. gdock
keeps a pair if both of its residues are active. It also keeps a pair only if
one residue is of the receptor and the other is of the ligand, as `--receptor`
and `--ligand` name their chains. gdock reports how many pairs it dropped.

## Output

A docking writes two files. `run` writes the run file, and each `select`
writes a `models.cif`:

| File | Written by | Holds |
|---|---|---|
| `gdock_run_<timestamp>.cif.gz` | `run` | The trace of the run: the settings, every individual of every generation, and the two input models |
| `models.cif` | `select` | The models of one selection, and the criteria that chose them |

Both are mmCIF files. Molecular viewers such as [PyMOL](https://pymol.org/)
or [ChimeraX](https://www.cgl.ucsf.edu/chimerax/) read the structures of
either. The timestamp of the run file is the UTC time of the run, in ISO 8601
basic format, so two runs in one directory do not overwrite each other, and
the names sort by time. `--plain` writes `.cif` in place of `.cif.gz`.

### The run file

The run file has no decoy. It has the two models that rebuild one: the
receptor, and the ligand at its start position. With the six genes of an
individual, those two models give the coordinates of any decoy of the run.
See [Rebuild any decoy](#rebuild-any-decoy).

| Category | Rows | Contents |
|---|---|---|
| `_entry` | 1 | The name of the data block |
| `_audit_conform` | 1 | The dictionary that the file follows: ModelCIF (`mmcif_ma.dic`) v1.4.9 |
| `_software` | 1 | The name and the version of gdock |
| `_ma_software_group`, `_ma_software_parameter` | 1, 18 | The settings of the run |
| `_ma_data` | one per dataset | The receptor, the ligand, the restraints and the reference |
| `_ma_protocol_step` | 1 | The docking step |
| `_gdock_run` | 1 | `restraint_pairs`, `generations_run`, `converged_early` and `debug` |
| `_ma_model_list`, `_gdock_model` | 2 | The two input models |
| `atom_site` | 2 | Model 1 is the receptor, model 2 is the ligand at its start position |
| `_atom_type`, `_chem_comp`, `_entity`, `_struct_asym` | one per element, residue name, chain | The categories that `atom_site` points to |
| `_gdock_individual` | every individual of every generation | `generation`, `individual`, the six genes, the score, the energy terms, and the DockQ metrics |

`_ma_software_parameter` holds all 18 settings of the run, not only the ones
that a flag sets: the seed, the population size, the generations, the five
weights, the convergence window, the two Hall of Fame sizes, the two
uniqueness thresholds, the four clustering values, and the number of output
models. `select` reads them from the file, not from its own build, so a
selection uses the settings of the run that made the file even when another
version of gdock makes the selection.

### `models.cif`

Each `select` writes one `models.cif`. Its models are the decoys of the
selection, numbered from 1, and each is a complex of the receptor and the
docked ligand. It has the categories of the run file, with these differences:

| Category | Rows | Contents |
|---|---|---|
| `_ma_software_group`, `_ma_software_parameter` | 2, 18 and one per criterion value | Group 1 is the settings of the run, and group 2 is the criteria of the selection |
| `_ma_protocol_step` | 2 | The docking step, and the selection step. The `details` of step 2 state the criteria in words |
| `_ma_data` | one per dataset | The decoys, and the run file that they come from |
| `_ma_model_group`, `_ma_model_group_link`, `_ma_model_representative` | one per cluster | With `--criterion cluster`: the clusters, with their rank and size, and the model that is the cluster centre |
| `_ma_qa_metric`, `_ma_qa_metric_global` | one per metric, one per model and metric | The score, the energy terms and, if the run had a `--reference`, DockQ, iRMSD, L-RMSD and Fnat of each model |
| `_gdock_model` | one per model | `model_num`, `score_rank` (the place of the decoy among all individuals of the run), and the link to `_gdock_individual` |
| `_gdock_individual` | one per model | The row of the individual of each model, copied from the run file |

Model `n` in `atom_site` is row `n` of `_gdock_model` and of
`_ma_model_list`. Each `_gdock_model` row links to its individual with
`generation` and `individual`. The scores and the genes are only in
`_gdock_individual`, so you read a model's score from the individual that has
the same `generation` and `individual`.

### Notes on the format

Both files follow
[ModelCIF](https://mmcif.wwpdb.org/dictionaries/mmcif_ma.dic/), the
PDBx/mmCIF extension for computed models. The `_gdock_*` categories are
gdock's own. No mmCIF dictionary defines them, so a validator reports their
tags as unknown. The scores in `_ma_qa_metric_global` are copies of the values
in `_gdock_individual`, so that ModelCIF readers find them. In `atom_site`,
`label_asym_id` is the author chain, each chain is its own entity, and
`label_seq_id` is `.`.

A `.` value means that the item does not apply. A `?` value means that the value is not
known, for example DockQ in a run without `--reference`.

### Rebuild any decoy

The six genes of a `_gdock_individual` row rebuild its decoy from the two
input models of the run file. The steps, in this order:

1. Put the centre of the ligand on the centre of the receptor. Model 2 of the
   run file is the result of this step.
2. Rotate the ligand by `alpha`, `beta` and `gamma` around its centre.
3. Move the ligand by `x`, `y` and `z`.

The receptor does not move: model 1 is the receptor of each decoy. So the run
file alone rebuilds every individual of the run, with no input file. This is
what `select` does.

## Algorithm

gdock uses:

- **Genetic Algorithm**: Population of 150, elitism (top 5), tournament
  selection
- **Energy Function**: VDW + Electrostatics + Desolvation + AIR restraints +
  Clashes
- **Restraints**: HADDOCK-style ambiguous interaction restraints (AIR). The
  effective distance of a restraint is calculated from all heavy-atom pairs.
  There is no penalty up to 4 Angstrom. Above that, a soft-square potential
  applies: quadratic for the first Angstrom, then linear.
- **Clashes**: Number of atom pairs that are closer than the sum of their van
  der Waals radii
- **Early Stopping**: Converges when no improvement for 50 generations
- **Hall of Fame**: Keeps the unique decoys of all generations. If two decoys
  are almost the same, it keeps the better one.
- **Clustering**: FCC-based clustering, in `select`, of the best unique
  decoys of the run
- **Output**: `run` writes the trace of every individual of every generation.
  `select` reads it and writes the models, by rank or by cluster

## Python

The Python package has the same engine as the command-line tool. It needs
Python 3.11 or later.

```bash
pip install gdock
```

The functions take the contents of mmCIF files as strings, not file paths.
If a text has more than one chain, give the chains with `receptor_chains` or
`ligand_chains`. Each takes a list, because a partner may hold several
chains.

```python
import gdock

complex_cif = open("2oob.cif").read()
chains = {"receptor_chains": ["A"], "ligand_chains": ["B"]}

# Score a receptor-ligand complex
scores = gdock.score(complex_cif, complex_cif, **chains)
print(scores)  # {"vdw": ..., "elec": ..., "desolv": ..., "clash": ..., "total": ...}

# Step 1: run the docking. This writes the trace, and selects no model.
result = gdock.run(
    complex_cif,
    complex_cif,
    **chains,
    restraints=[("A.933", "B.6"), ("A.936", "B.8")],  # (receptor, ligand) residues
)
print(f"Generations run: {result['generationsRun']}")
print(f"Converged early: {result['convergedEarly']}")
open("run.cif", "w").write(result["output"])  # the same file as the CLI

# Step 2: pick the models. One run, as many selections as you want.
best = gdock.select(result["output"])
print(f"Best score: {best['models'][0]['score']}")
open("best.cif", "w").write(best["models"][0]["cif"])  # receptor + docked ligand
open("models.cif", "w").write(best["output"])  # the same file as the CLI

clusters = gdock.select(result["output"], criterion="cluster")
by_vdw = gdock.select(result["output"], top=20, ordered_by="vdw")

# Use a HADDOCK AIR file for the restraints
result = gdock.run(complex_cif, complex_cif, **chains, restraints="ambig.tbl")
```

### `score`

```python
score(receptor_cif, ligand_cif, receptor_chains=None, ligand_chains=None,
      w_vdw=1.0, w_elec=0.0, w_desolv=0.025, w_clash=0.107) -> dict
```

Calculates the energy terms of a complex, without restraints. The result has
the keys `vdw`, `elec`, `desolv`, `clash` and `total`.

### `run`

```python
run(
    receptor_cif,
    ligand_cif,
    receptor_chains=None,
    ligand_chains=None,
    restraints=None,
    max_generations=None,  # default: 250
    population_size=None,  # default: 150
    ncores=None,           # default: all available
    seed=None,             # default: 42
    w_vdw=1.0,
    w_elec=0.0,
    w_desolv=0.025,
    w_air=1.0,
    w_clash=0.107,
) -> dict
```

Runs the genetic algorithm. This is the [`run`](#docking-run) subcommand.
`restraints` is a list of `(receptor_residue, ligand_residue)` pairs, each
residue as `CHAIN.NUMBER`, or the path of a HADDOCK AIR `.tbl` file. The
result is:

```text
{
  "generationsRun": int,    # generations that the GA did
  "convergedEarly": bool,   # True if the GA stopped before max_generations
  "output": str             # the run file text, as the CLI `run` writes it
}
```

`run` selects no model, as the subcommand does not. The run file holds every
individual of every generation and the two input models, so `select` rebuilds
any decoy of the run from it. Pass `output` to `select` to get the models.

In `output`, the inputs have the names `receptor` and `ligand`, because the
functions get text, not files.

### `select`

```python
select(
    run_cif,
    criterion="rank",        # or "cluster"
    top=None,                # default: the value in the run file
    ordered_by="score",      # score, vdw, elec, desolv, air or clash
    fcc_cutoff=None,         # default: the value in the run file
    contact_distance=None,   # default: the value in the run file
    min_cluster_size=None,   # default: the value in the run file
    pool=None,               # default: the Hall of Fame size of the run
    source="run.cif",        # the name to record for the run file
) -> dict
```

Picks the output models from the run file text that `run` returns. This is
the [`select`](#select-the-models-select) subcommand, with the same two
criteria and the same defaults: the run file records the settings of its run,
so a selection with no argument repeats what the run itself would do. The
result is:

```text
{
  "models": [...],   # the output decoys, best first
  "output": str      # the `models.cif` text, as the CLI `select` writes it
}
```

Each model has these keys:

- `model`: its model number in `output`
- `scoreRank`: its rank by the term that `ordered_by` names
- `clusterRank`, `clusterSize`: its cluster, or `None` with `criterion="rank"`
- `generation`, `individual`: its row in `_gdock_individual`
- `score`, `vdw`, `elec`, `desolv`, `air`, `clash`: the score and the energy
  terms, as the run file holds them, with 4 decimals
- `cif`: the mmCIF text of the full complex (receptor and docked ligand)

A run holds every individual of every generation, so a second selection needs
no new run:

```python
result = gdock.run(complex_cif, complex_cif, **chains, restraints=[("A.933", "B.6")])
best = gdock.select(result["output"], top=20)
centres = gdock.select(result["output"], criterion="cluster", fcc_cutoff=0.4)
```

`source` names the run file in `_ma_data`, so a `models.cif` points back to
the file that its decoys come from. The functions get text, not files, so
there is no name to take from the input.

The genes in the run file have 8 decimals, so a rebuilt decoy matches the
decoy of the run atom for atom. The scores have 4 decimals, so a weighted sum
of the energy terms of a model is only that close to its `score`.

### Other functions

- `generate_restraints(receptor_cif, ligand_cif, receptor_chains=None, ligand_chains=None, cutoff=5.0, mode="ambig")`:
  Finds restraint pairs from the interface of a complex in the bound position.
  `mode` is `"ambig"` or `"unambig"`, as in the `restraints` subcommand. The
  result is valid input for `run`.
- `tbl_to_pairs(tbl, receptor_chains, ligand_chains)`: Converts the text of a
  HADDOCK AIR `.tbl` file into restraint pairs. The segid of a residue is its
  chain, so the two chain lists say which residue belongs to which partner.
- `contacts(receptor_cif, ligand_cif, receptor_chains=None, ligand_chains=None, cutoff=5.0)`: Returns the sorted list of
  the inter-chain contacts of a complex.
- `cluster_contacts(contact_sets, fcc_cutoff=0.6, min_cluster_size=4)`:
  Clusters models by their fraction of common contacts (FCC). `contact_sets`
  has one result of `contacts` for each model. Each cluster has the keys
  `centerIdx`, `members` and `size`. The largest cluster is first.

### Changes in version 3.0.0

- All functions take mmCIF text, not PDB text. The arguments are now
  `receptor_cif` and `ligand_cif`, with the new `receptor_chains` and
  `ligand_chains`. Each takes a list of chains.
- A restraint pair is two residue names, each as `CHAIN.NUMBER`. Replace
  `[(933, 6)]` with `[("A.933", "B.6")]`.
- `tbl_to_pairs` takes the chains of each partner, because the segid of a
  residue says which partner it belongs to.
- `dock` is removed. The docking is now two steps, as it is on the command
  line: `run` does the genetic algorithm, and `select` picks the models from
  the run file that it writes. Replace `gdock.dock(...)["models"]` with:

  ```python
  result = gdock.run(...)                       # the same arguments as dock
  models = gdock.select(result["output"])["models"]
  ```

- `run`: the result has `generationsRun`, `convergedEarly` and the new
  `output`, the run file text. It has no `models`: `select` gives those.
- `select`: `clusteredModels` is removed. `criterion="cluster"` gives the
  cluster centres, and each has `clusterRank` and `clusterSize`.
- `select`: each model has `cif` in place of `pdb`, `score` in place of
  `fitness`, `scoreRank` in place of `rank`, and the new keys `model`,
  `clusterRank`, `generation` and `individual`.
- `sampling` is removed. The run file has every individual of every
  generation, so a large `top` in `select` does what `sampling` did.

### Changes from version 0.5.0

The Python package now has the same version number as the core crate. Thus,
the version after 0.5.0 is 2.3.0.

- `dock`: `models` now has the models ranked by fitness. The cluster centres,
  which were in `models`, are now in `clusteredModels`.
- `dock`: each model has the new keys `clash` and `clusterSize`.
- `dock`: the weights of the energy terms are new parameters.
- `score`: the result has the new key `clash`, and `total` includes the clash
  term.
- `generate_restraints`, `tbl_to_pairs`, `contacts` and `cluster_contacts` are
  new.

## WebAssembly

The `wasm/` directory has the WebAssembly bindings (`gdock-wasm`). They run
the docking in the browser, without a server. [gdock.org](https://gdock.org)
uses them.

The package is not released on npm or crates.io. Build it from this
repository.

### Build

```bash
# Install wasm-pack and the wasm target, if necessary
cargo install wasm-pack
rustup target add wasm32-unknown-unknown

cd wasm
wasm-pack build --target web
```

The package is written to `wasm/pkg/`.

### JavaScript usage

```ts
import init, { list_chains, run_docking, score_structures, select } from "./pkg/gdock_wasm.js";

await init();

// The functions take mmCIF text. Give the chains if a text has more than one.
console.log(list_chains(complexCif)); // ["A", "B"]

const scores = score_structures(complexCif, complexCif, ["A"], ["B"], 1.0, 0.0, 0.025);
console.log(scores.total);

const pairs = JSON.stringify([["A.933", "B.6"], ["A.936", "B.8"]]);

// Step 1: run. This gives the trace of the run and no model.
const run = run_docking(complexCif, complexCif, ["A"], ["B"], pairs);
console.log(run.output); // the run file text

// Step 2: select. The run file holds every individual, so a new criterion
// needs no new run.
const best = select(run.output, "rank", 5);
console.log(best.models[0].score);
const centres = select(run.output, "cluster");
console.log(centres.output); // the models.cif text
```

`run_docking` blocks until the docking is complete. Call it from a Web Worker
to keep the page responsive. `select` is fast, because it does no docking.

### Functions

The functions do the same work as the [Python](#python) functions. A
parameter with `?` is optional. Give `undefined` for a chain if the text has
one chain.

| Function | Python function |
|---|---|
| `score_structures(receptor_cif, ligand_cif, receptor_chains?, ligand_chains?, w_vdw, w_elec, w_desolv, w_clash?)` | `score` |
| `run_docking(receptor_cif, ligand_cif, receptor_chains?, ligand_chains?, restraint_pairs_json, max_generations?, seed?, population_size?, w_vdw?, w_elec?, w_desolv?, w_air?, w_clash?)` | `run` |
| `select(run_cif, criterion?, top?, ordered_by?, fcc_cutoff?, contact_distance?, min_cluster_size?, pool?, source?)` | `select` |
| `generate_restraints(receptor_cif, ligand_cif, receptor_chains?, ligand_chains?, cutoff?, mode?)` | `generate_restraints` |
| `tbl_to_pairs(tbl, receptor_chains, ligand_chains)` | `tbl_to_pairs` |
| `list_chains(cif)` | none |
| `extract_chains(cif, chains?)` | none |
| `list_residues(cif, chains?)` | none |

`list_chains` gives the chains that have ATOM records. `extract_chains` gives
the mmCIF text of the given chains, for example for a viewer. `list_residues`
gives the sorted residue numbers (`auth_seq_id`) of those chains.

The differences from the Python functions are:

- `restraint_pairs_json` is a JSON string, for example
  `'[["A.10","B.5"],["A.22","B.8"]]'`.
- `max_generations` and `seed` are `BigInt` values, for example `250n`.
- Each model also has `ligandCif`, the docked ligand without the receptor.
- There are no `contacts` and `cluster_contacts` functions.
- `select` has no file to read, so it takes the run file text. `source` is the
  name to record for that text, and defaults to `run.cif`.

The result of `run_docking` has `generationsRun`, `convergedEarly` and
`output`, the run file text. The result of `select` has `models` and `output`,
the `models.cif` text. The models have the keys that the Python `select`
gives, plus `ligandCif`.

## Website

The `website/` directory has the source of [gdock.org](https://gdock.org). It
is a React + Vite + Tailwind page with an in-browser docking engine, the
[WebAssembly](#webassembly) bindings.

The Dock tab runs and selects in two steps, like the command line. After a
run, the criterion, the term and the number of models stay editable: a change
picks the models again from the run file in the page, with no new docking.

### Development

You need Node.js and the tools of the WebAssembly [Build](#build). Do the
setup in `website/`:

```bash
npm run wasm                     # build gdock-wasm from wasm/
npm ci                           # install the dependencies
npx playwright install chromium  # browser for the tests, one time only
```

`gdock-wasm` comes from the `wasm/` directory of this repository, not from
npm. Run `npm run wasm` again after a change in `src/` or `wasm/`.

Then use these commands:

```bash
npm run dev          # start dev server (http://localhost:5173)
npm run lint         # eslint
npm test             # vitest: unit tests and browser tests
npm run build        # tsc + vite build, the result is in dist/
npm run preview      # serve dist/ locally to check prod build
```

### Key files

| Path | What it does |
|---|---|
| `website/src/components/sections/Gdock.tsx` | Tabs of the in-browser tool |
| `website/src/components/sections/gdock/ScoreJob.tsx` | Score tab |
| `website/src/components/sections/gdock/DockJob.tsx` | Dock tab, selection controls, `.gdock` save/restore |
| `website/src/components/sections/gdock/StructureUpload.tsx` | mmCIF upload card (`.cif` or `.cif.gz`) with the chain picker |
| `website/src/hooks/useGdockWasm.ts` | Typed wrappers of the WASM functions; `runDocking()` and `selectModels()` start the worker |
| `website/src/docking.worker.ts` | Web Worker for the `dock` and `select` jobs |
| `website/src/components/MolstarViewer.tsx` | Mol* v5 viewer (all panels hidden) |
| `website/src/components/DockResultCard.tsx` | Per-decoy card with 3D viewer |

### `.gdock` file format

The Dock tab saves a job as gzip-compressed JSON (`fflate.gzipSync`):

```text
{
  "version": 4,
  "receptor": { "name": "2oob.cif", "text": "...", "chains": ["A", "B"], "chain": "A" },
  "ligand": { "name": "2oob.cif", "text": "...", "chains": ["A", "B"], "chain": "B" },
  "restraintPairs": [["A.933", "B.6"], ["A.936", "B.8"]],
  "selection": { "criterion": "rank", "orderedBy": "score", "top": 5 },
  "result": {
    "generationsRun": 66,
    "convergedEarly": true,
    "executionTimeMs": 14300,
    "models": [...],
    "output": "data_gdock ...",
    "modelsCif": "data_gdock ..."
  }
}
```

The filename is `gdock_<8hexchars>.gdock`. The hex characters are a djb2 hash
of receptor + ligand + restraint pairs. Version 1 files had PDB input, version
2 files had the decoys in `output`, and version 3 files wrote a restraint pair
as two residue numbers. The Dock tab does not load them.

### Deployment

The site is static. There is no server-side component. On each push to
`main`, the `website` workflow (`.forgejo/workflows/website.yml`) builds the
site and uploads `dist/` to Codeberg Pages.

Vite bundles the workers and the WASM file. The site does not use
`SharedArrayBuffer`, thus it needs no COOP/COEP headers.

## Repository layout

This repository contains the core crate, its bindings and the website. They
share one version number.

| Directory | Contents |
|-----------|----------|
| `src/` | Core library and command-line tool ([crates.io](https://crates.io/crates/gdock)) |
| `py/` | Python bindings ([PyPI](https://pypi.org/project/gdock/)), see [Python](#python) |
| `wasm/` | WebAssembly bindings, see [WebAssembly](#webassembly) |
| `website/` | Source of [gdock.org](https://gdock.org), see [Website](#website) |
| `benchmark/` | Benchmark and calibration pipelines, see [Benchmark](#benchmark) |

## Benchmark

`benchmark/` holds the two pipelines that measure gdock and tune its scoring
function. Both build one binary for each version tag, prepare mmCIF input, call
gdock many times, and collect the numbers.

```bash
cd benchmark
./benchmark.py all      # dock Benchmark 5.5, then write the report
./calibrate.py all      # score the dockground decoys, then search the weights
```

The benchmark gives the success rates of the
[Performance section](https://gdock.org/#performance) of the website. The
calibration gives the energy weights of `src/constants.rs`. See
[`benchmark/README.md`](benchmark/README.md) for the subcommands, the
requirements and the output files.

The results of gdock 2 stay in the older
[`gdock-benchmark`](https://codeberg.org/rvhonorato/gdock-benchmark) repository.

## Contributing

Contributions are welcome! Please feel free to submit issues and pull requests
on [Codeberg](https://codeberg.org/rvhonorato/gdock).

Read [CONTRIBUTING.md](https://codeberg.org/rvhonorato/gdock/src/branch/main/CONTRIBUTING.md) and the [AI Policy](https://codeberg.org/rvhonorato/gdock/src/branch/main/AI_POLICY.md)
first. `CONTRIBUTING.md` has the tests and the checks that a pull request must
pass.

## Citation

If you use gdock in your research, please cite:

- Vargas Honorato, R. gdock: Information-Driven Protein-Protein Docking Using a Genetic Algorithm. (Zenodo, 2026). doi:[10.5281/zenodo.18863557](https://doi.org/10.5281/zenodo.18863557). 

## License

BSD Zero Clause License. See [LICENSE](https://codeberg.org/rvhonorato/gdock/src/branch/main/LICENSE) file.
