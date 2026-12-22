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
- **One output file**: Every run writes a single [`output.cif`](#output). It
  has the full trace of the run, and enough data to rebuild any decoy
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
  --restraints 933:6,936:8,940:42,941:44,946:45,950:46
```

The run writes one file, `output.cif`. Most docking runs complete in ~15
seconds on standard hardware.

## Usage

`gdock` has three subcommands: `run`, `score`, and `restraints`.

### Docking (`run`)

Run the full genetic algorithm docking:

```bash
gdock run \
  --receptor receptor.cif:A \
  --ligand ligand.cif:B \
  --restraints 933:6,936:8,940:42
```

With a reference complex for the DockQ metrics. The reference needs the chain
of each partner, the receptor chain first:

```bash
gdock run \
  --receptor receptor.cif:A \
  --ligand ligand.cif:B \
  --restraints 933:6,936:8,940:42 \
  --reference native.cif:A:B
```

See the [Command reference](#command-reference) for all options.

### Scoring (`score`)

Calculate energy components without running the GA:

```bash
gdock score \
  --receptor receptor.cif:A \
  --ligand ligand.cif:B \
  --restraints 933:6,936:8,940:42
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

Usage: gdock run [OPTIONS] --receptor <FILE[:CHAIN]> --ligand <FILE[:CHAIN]> --restraints <PAIRS>

Options:
  -r, --receptor <FILE[:CHAIN]>
          Receptor mmCIF file, and the chain to read (for example 2oob.cif:A)
  -l, --ligand <FILE[:CHAIN]>
          Ligand mmCIF file, and the chain to read (for example 2oob.cif:B)
      --restraints <PAIRS>
          Comma-separated restraint pairs receptor:ligand (e.g., 10:45,15:50)
      --reference <FILE:REC_CHAIN:LIG_CHAIN>
          Reference mmCIF complex for the DockQ metrics, with the chain of each partner (for example 2oob.cif:A:B)
      --debug
          Debug mode: use DockQ as fitness (requires --reference)
  -o, --output-dir <DIR>
          Directory for output.cif (default: current directory)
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
$ gdock score -h
Score structures without running the GA

Usage: gdock score [OPTIONS] --receptor <FILE[:CHAIN]> --ligand <FILE[:CHAIN]>

Options:
  -r, --receptor <FILE[:CHAIN]>
          Receptor mmCIF file, and the chain to read (for example 2oob.cif:A)
  -l, --ligand <FILE[:CHAIN]>
          Ligand mmCIF file, and the chain to read (for example 2oob.cif:B)
      --restraints <PAIRS>
          Comma-separated restraint pairs receptor:ligand (optional)
      --reference <FILE:REC_CHAIN:LIG_CHAIN>
          Reference mmCIF complex for the DockQ metrics, with the chain of each partner (for example 2oob.cif:A:B)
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

Usage: gdock restraints [OPTIONS] --receptor <FILE[:CHAIN]> --ligand <FILE[:CHAIN]>

Options:
  -r, --receptor <FILE[:CHAIN]>  Receptor mmCIF file, and the chain to read (for example 2oob.cif:A)
  -l, --ligand <FILE[:CHAIN]>    Ligand mmCIF file, and the chain to read (for example 2oob.cif:B)
      --cutoff <ANGSTROMS>       Distance cutoff for interface detection (default: 5.0)
      --mode <MODE>              'ambig': cross-product OR-group per anchor (default); 'unambig': single closest partner per anchor [default: ambig] [possible values: ambig, unambig]
  -h, --help                     Print help
```

## Input Format

### Structure files

gdock reads mmCIF files (`.cif`), and gzip-compressed mmCIF files
(`.cif.gz`). It reads the `atom_site` category, and uses the `auth_asym_id`
and `auth_seq_id` values for the chain and the residue number. Only the first
model of a file is read.

Each structure argument has the form `FILE[:CHAIN]`:

- **Receptor**: `--receptor 2oob.cif:A`
- **Ligand**: `--ligand 2oob.cif:B`
- **Reference** (optional): `--reference native.cif:A:B`. Give the chain of
  each partner, the receptor chain first.

The chain is the `auth_asym_id` value. Leave it out if the file has one chain.
The two partners can come from one entry or from two entries:

```bash
gdock run --receptor 2oob.cif:A --ligand 2oob.cif:B --restraints 933:6
gdock run --receptor 1abc.cif:A --ligand 2xyz.cif:H --restraints 933:6
```

gdock stops with an error, and prints the chains of the file, if the chain is
not in it.

### Restraints

Comma-separated list of residue pairs in `receptor:ligand` format:

```text
933:6,936:8,940:42
```

These indicate which residues should be in contact, based on experimental data
or other information sources.

`--restraints` accepts one of these:

- The list of pairs.
- The path of a text file that contains the list of pairs.
- The path of a HADDOCK AIR file. The file name must end in `.tbl`. Only the
  `run` subcommand accepts this format.

gdock reads the `.tbl` file as follows. The segid of the first `assign` statement is the
receptor. A residue is active if it is the first selection of an `assign`
statement. gdock keeps only the pairs in which the two residues are active.

## Output

A run writes one file, `output.cif`. It is an mmCIF file with the structures
of the output decoys and with the full trace of the run. Molecular viewers
such as [PyMOL](https://pymol.org/) or
[ChimeraX](https://www.cgl.ucsf.edu/chimerax/) read the structures.

The file has these categories:

| Category | Rows | Contents |
|---|---|---|
| `_entry` | 1 | The name of the data block |
| `_audit_conform` | 1 | The dictionary that the file follows: ModelCIF (`mmcif_ma.dic`) v1.4.9 |
| `_software` | 1 | The name and the version of gdock |
| `_ma_software_group`, `_ma_software_parameter` | 1, 8 | The settings of the run: seed, population size, generations and weights |
| `_ma_data` | one per dataset | The receptor, the ligand, the restraints, the reference and the decoys |
| `_ma_protocol_step` | 2 | The docking step and the selection step |
| `_gdock_run` | 1 | `restraint_pairs`, `generations_run`, `converged_early` and `debug` |
| `_ma_model_list` | one per decoy | The models in `atom_site` |
| `_ma_model_group`, `_ma_model_group_link`, `_ma_model_representative` | one per cluster | The clusters: rank, size, and the model that is the cluster centre |
| `atom_site` | one model per decoy | The receptor and the docked ligand of each output decoy |
| `_atom_type`, `_chem_comp`, `_entity`, `_struct_asym` | one per element, residue name, chain | The categories that `atom_site` points to |
| `_ma_qa_metric`, `_ma_qa_metric_global` | one per metric, one per decoy and metric | The score, the energy terms and, with `--reference`, DockQ, iRMSD, L-RMSD and Fnat of each decoy |
| `_gdock_model` | one per decoy | `model_num`, `score_rank` (in the whole Hall of Fame), and the link to `_gdock_individual` |
| `_gdock_individual` | every individual of every generation | `generation`, `individual`, the six genes, the score, the energy terms, and the DockQ metrics |

The output decoys are the cluster centres plus the five best decoys by score.
Cluster `n` is `_ma_model_group` row `n`. Its `details` give its size, and
`_ma_model_representative` names its centre. Model `n` in `atom_site` is row
`n` of `_gdock_model`. Each model row links to
its individual with `generation` and `individual`. The scores and the genes
are only in `_gdock_individual`, so you read a model's score from the
individual that has the same `generation` and `individual`.

The file follows [ModelCIF](https://mmcif.wwpdb.org/dictionaries/mmcif_ma.dic/),
the PDBx/mmCIF extension for computed models. The `_gdock_*` categories are
gdock's own. No mmCIF dictionary defines them, so a validator reports their
tags as unknown. The scores in `_ma_qa_metric_global` are copies of the values
in `_gdock_individual`, so that ModelCIF readers find them. In `atom_site`,
`label_asym_id` is the author chain, each chain is its own entity, and
`label_seq_id` is `.`.

A `.` value means that the item does not apply. A `?` value means that the value is not
known, for example DockQ in a run without `--reference`.

### Rebuild any decoy

The six genes of a row rebuild its decoy from the input files. The steps, in
this order:

1. Put the centre of the ligand on the centre of the receptor.
2. Rotate the ligand by `alpha`, `beta` and `gamma` around its centre.
3. Move the ligand by `x`, `y` and `z`.

The receptor does not move. So `output.cif` holds enough data to rebuild every
individual of the run, not only the decoys that have coordinates in it.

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
- **Clustering**: FCC-based clustering of the Hall of Fame
- **Output**: The cluster centres and the five best decoys by score go into
  `output.cif`, with the trace of every individual of every generation

## Python

The Python package has the same engine as the command-line tool. It needs
Python 3.11 or later.

```bash
pip install gdock
```

The functions take the contents of mmCIF files as strings, not file paths.
If a text has more than one chain, give the chain with `receptor_chain` or
`ligand_chain`.

```python
import gdock

complex_cif = open("2oob.cif").read()
chains = {"receptor_chain": "A", "ligand_chain": "B"}

# Score a receptor-ligand complex
scores = gdock.score(complex_cif, complex_cif, **chains)
print(scores)  # {"vdw": ..., "elec": ..., "desolv": ..., "clash": ..., "total": ...}

# Run the docking
result = gdock.dock(
    complex_cif,
    complex_cif,
    **chains,
    restraints=[(933, 6), (936, 8)],  # (receptor_resseq, ligand_resseq) pairs
)
print(f"Generations run: {result['generationsRun']}")
print(f"Converged early: {result['convergedEarly']}")

best = result["models"][0]
print(f"Best score: {best['score']}")
open("best.cif", "w").write(best["cif"])  # receptor + docked ligand
open("output.cif", "w").write(result["output"])  # the same file as the CLI

# Use a HADDOCK AIR file for the restraints
result = gdock.dock(complex_cif, complex_cif, **chains, restraints="ambig.tbl")
```

### `score`

```python
score(receptor_cif, ligand_cif, receptor_chain=None, ligand_chain=None,
      w_vdw=0.4, w_elec=0.05, w_desolv=3.4, w_clash=1.0) -> dict
```

Calculates the energy terms of a complex, without restraints. The result has
the keys `vdw`, `elec`, `desolv`, `clash` and `total`.

### `dock`

```python
dock(
    receptor_cif,
    ligand_cif,
    receptor_chain=None,
    ligand_chain=None,
    restraints=None,
    max_generations=None,  # default: 250
    population_size=None,  # default: 150
    ncores=None,           # default: all available
    seed=None,             # default: 42
    w_vdw=0.4,
    w_elec=0.05,
    w_desolv=3.4,
    w_air=1.0,
    w_clash=1.0,
) -> dict
```

Runs the genetic algorithm. `restraints` is a list of
`(receptor_resseq, ligand_resseq)` pairs, or the path of a HADDOCK AIR `.tbl`
file. The result is:

```text
{
  "generationsRun": int,    # generations that the GA did
  "convergedEarly": bool,   # True if the GA stopped before max_generations
  "models": [...],          # the output decoys, best score first
  "output": str             # the output.cif text, as the CLI writes it
}
```

The models are the cluster centres and the five best decoys by score. Each
model has these keys:

- `model`: its model number in `output`
- `scoreRank`: its rank by score in the Hall of Fame
- `clusterRank`, `clusterSize`: its cluster, or `None` if it is not a cluster
  centre
- `generation`, `individual`: its row in `_gdock_individual`
- `score`, `vdw`, `elec`, `desolv`, `air`, `clash`: the score and the energy
  terms
- `cif`: the mmCIF text of the full complex (receptor and docked ligand)

In `output`, the inputs have the names `receptor` and `ligand`, because the
functions get text, not files.

### Other functions

- `generate_restraints(receptor_cif, ligand_cif, receptor_chain=None, ligand_chain=None, cutoff=5.0, mode="ambig")`:
  Finds restraint pairs from the interface of a complex in the bound position.
  `mode` is `"ambig"` or `"unambig"`, as in the `restraints` subcommand. The
  result is valid input for `dock`.
- `tbl_to_pairs(tbl)`: Converts the text of a HADDOCK AIR `.tbl` file into
  restraint pairs.
- `contacts(receptor_cif, ligand_cif, receptor_chain=None, ligand_chain=None, cutoff=5.0)`: Returns the sorted list of
  the inter-chain contacts of a complex.
- `cluster_contacts(contact_sets, fcc_cutoff=0.6, min_cluster_size=4)`:
  Clusters models by their fraction of common contacts (FCC). `contact_sets`
  has one result of `contacts` for each model. Each cluster has the keys
  `centerIdx`, `members` and `size`. The largest cluster is first.

### Changes in version 3.0.0

- All functions take mmCIF text, not PDB text. The arguments are now
  `receptor_cif` and `ligand_cif`, with the new `receptor_chain` and
  `ligand_chain`.
- `dock`: `models` has the cluster centres and the five best decoys, in one
  list. `clusteredModels` is removed: a cluster centre has `clusterRank` and
  `clusterSize`.
- `dock`: each model has `cif` in place of `pdb`, `score` in place of
  `fitness`, `scoreRank` in place of `rank`, and the new keys `model`,
  `clusterRank`, `generation` and `individual`.
- `dock`: the result has the new key `output`, with the `output.cif` text.
- `dock`: `sampling` is removed. `output` has every individual of every
  generation.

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
import init, { list_chains, run_docking, score_structures } from "./pkg/gdock_wasm.js";

await init();

// The functions take mmCIF text. Give the chain if a text has more than one.
console.log(list_chains(complexCif)); // ["A", "B"]

const scores = score_structures(complexCif, complexCif, "A", "B", 0.4, 0.05, 3.4);
console.log(scores.total);

const pairs = JSON.stringify([[933, 6], [936, 8]]);
const result = run_docking(complexCif, complexCif, "A", "B", pairs);
console.log(result.models[0].score);
console.log(result.output); // the output.cif text
```

`run_docking` blocks until the docking is complete. Call it from a Web Worker
to keep the page responsive.

### Functions

The functions do the same work as the [Python](#python) functions. A
parameter with `?` is optional. Give `undefined` for a chain if the text has
one chain.

| Function | Python function |
|---|---|
| `score_structures(receptor_cif, ligand_cif, receptor_chain?, ligand_chain?, w_vdw, w_elec, w_desolv, w_clash?)` | `score` |
| `run_docking(receptor_cif, ligand_cif, receptor_chain?, ligand_chain?, restraint_pairs_json, max_generations?, seed?, population_size?, w_vdw?, w_elec?, w_desolv?, w_air?, w_clash?)` | `dock` |
| `generate_restraints(receptor_cif, ligand_cif, receptor_chain?, ligand_chain?, cutoff?, mode?)` | `generate_restraints` |
| `tbl_to_pairs(tbl)` | `tbl_to_pairs` |
| `list_chains(cif)` | none |
| `extract_chain(cif, chain?)` | none |
| `list_residues(cif, chain?)` | none |

`list_chains` gives the chains that have ATOM records. `extract_chain` gives
the mmCIF text of one chain, for example for a viewer. `list_residues` gives
the sorted residue numbers (`auth_seq_id`) of one chain.

The differences from the Python functions are:

- `restraint_pairs_json` is a JSON string, for example `"[[10,5],[22,8]]"`.
  Use `"[]"` for a docking without restraints.
- `max_generations` and `seed` are `BigInt` values, for example `250n`.
- Each model also has `ligandCif`, the docked ligand without the receptor.
- There are no `contacts` and `cluster_contacts` functions.

The result of `run_docking` has the same keys as the result of the Python
`dock`: `generationsRun`, `convergedEarly`, `models` and `output`.

## Website

The `website/` directory has the source of [gdock.org](https://gdock.org). It
is a React + Vite + Tailwind page with an in-browser docking engine, the
[WebAssembly](#webassembly) bindings.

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
| `website/src/components/sections/gdock/DockJob.tsx` | Dock tab, `.gdock` save/restore |
| `website/src/components/sections/gdock/StructureUpload.tsx` | mmCIF upload card with the chain picker |
| `website/src/hooks/useGdockWasm.ts` | Typed wrappers of the WASM functions; `runDocking()` starts the worker |
| `website/src/docking.worker.ts` | Web Worker that calls WASM `run_docking` |
| `website/src/components/MolstarViewer.tsx` | Mol* v5 viewer (all panels hidden) |
| `website/src/components/DockResultCard.tsx` | Per-decoy card with 3D viewer |

### `.gdock` file format

The Dock tab saves a job as gzip-compressed JSON (`fflate.gzipSync`):

```text
{
  "version": 2,
  "receptor": { "name": "2oob.cif", "text": "...", "chains": ["A", "B"], "chain": "A" },
  "ligand": { "name": "2oob.cif", "text": "...", "chains": ["A", "B"], "chain": "B" },
  "restraintPairs": [[933, 6], [936, 8]],
  "result": {
    "generationsRun": 66,
    "convergedEarly": true,
    "executionTimeMs": 14300,
    "models": [...],
    "output": "data_gdock ..."
  }
}
```

The filename is `gdock_<8hexchars>.gdock`. The hex characters are a djb2 hash
of receptor + ligand + restraint pairs. Version 1 files had PDB input. The
Dock tab does not load them.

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

The scripts and the raw data of the benchmark are in a different repository,
[`gdock-benchmark`](https://codeberg.org/rvhonorato/gdock-benchmark).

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
