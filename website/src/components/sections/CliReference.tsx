import { Tabs } from '../ui/Tabs'
import { CodeBlock } from '../ui/CodeBlock'

function RunCommand() {
  return (
    <div className="space-y-6">
      <p className="text-slate-600 dark:text-slate-400">
        Run the full genetic algorithm docking between a receptor and ligand.
      </p>
      <CodeBlock
        code={`gdock run [OPTIONS] --receptor <FILE[:CHAINS]> --ligand <FILE[:CHAINS]> --restraints <PAIRS>

Required:
  -r, --receptor <FILE[:CHAINS]>  Receptor mmCIF file and chains, e.g. 2oob.cif:A or 1a2k.cif:A,B
  -l, --ligand <FILE[:CHAINS]>    Ligand mmCIF file and chains, e.g. 2oob.cif:B or 1a2k.cif:C,D
      --restraints <PAIRS>        Residue pairs as CHAIN.NUMBER, e.g. A.933:B.6,A.936:B.8
                              Also a file of such pairs, or a HADDOCK .tbl file

Options:
  -o, --output-dir <DIR>      Directory for the run file (default: current)
  -n, --nproc <NUM>           Number of processors (default: total - 2)
      --plain                 Write the run file as plain text, not gzip
  --reference <FILE:REC_CHAINS:LIG_CHAINS>
                              Reference mmCIF complex for the DockQ metrics
  --debug                     Use DockQ as fitness (requires --reference)
  --w_vdw <WEIGHT>            VDW energy weight
  --w_desolv <WEIGHT>         Desolvation weight
  --w_air <WEIGHT>            Restraints weight
  -h, --help                  Print help`}
        language="bash"
      />
      <div className="bg-slate-50 dark:bg-slate-800 rounded-lg p-4">
        <h3 className="font-medium text-slate-900 dark:text-slate-100 mb-2">Example</h3>
        <CodeBlock
          code={`gdock run \\
  --receptor 2oob.cif:A \\
  --ligand 2oob.cif:B \\
  --restraints A.933:B.6,A.936:B.8,A.940:B.42,A.941:B.44,A.946:B.45,A.950:B.46 \\
  --reference 2oob.cif:A:B \\
  --output-dir results/`}
          language="bash"
        />
      </div>
    </div>
  )
}

function SelectCommand() {
  return (
    <div className="space-y-6">
      <p className="text-slate-600 dark:text-slate-400">
        Write the models from a finished run. It reads the run file only, so another
        selection needs no new docking.
      </p>
      <CodeBlock
        code={`gdock select [OPTIONS] <RUN_FILE>

Arguments:
  <RUN_FILE>                  The run file, .cif or .cif.gz

Options:
      --criterion <CRITERION> rank (default): the best unique decoys by one term
                              cluster: the centre of each FCC cluster
      --top <N>               How many models to write (default: from the run file)
      --ordered-by <TERM>     What rank sorts by: score (default), vdw, desolv, air
      --pool <N>              How many of the best decoys cluster works on
      --fcc-cutoff <FRACTION> Least fraction of common contacts of two members
      --contact-distance <ANGSTROMS>
                              Distance that makes two residues a contact
      --min-cluster-size <N>  Least number of members of a cluster
  -o, --output-dir <DIR>      Directory for models.cif (default: current)
  -h, --help                  Print help`}
        language="bash"
      />
      <div className="bg-slate-50 dark:bg-slate-800 rounded-lg p-4">
        <h3 className="font-medium text-slate-900 dark:text-slate-100 mb-2">Example</h3>
        <CodeBlock
          code={`# The five best models by score
gdock select gdock_run_20261231T134334Z.cif.gz

# The 20 best by the van der Waals term
gdock select gdock_run_20261231T134334Z.cif.gz --top 20 --ordered-by vdw

# One model per cluster
gdock select gdock_run_20261231T134334Z.cif.gz --criterion cluster`}
          language="bash"
        />
      </div>
      <div className="bg-slate-50 dark:bg-slate-800 border border-slate-200 dark:border-slate-700 rounded-lg p-4">
        <h3 className="font-medium text-slate-900 dark:text-slate-100 mb-2">Output</h3>
        <p className="text-sm text-slate-600 dark:text-slate-400">
          Writes <code className="bg-slate-100 dark:bg-slate-600 px-1 rounded">models.cif</code>,
          which holds the models, their scores and the criteria of the selection. Options
          you leave out take the value that the run recorded.
        </p>
      </div>
    </div>
  )
}

function ScoreCommand() {
  return (
    <div className="space-y-6">
      <p className="text-slate-600 dark:text-slate-400">
        Score one receptor and ligand as they stand, with no search.
      </p>
      <CodeBlock
        code={`gdock score [OPTIONS] --receptor <FILE[:CHAINS]> --ligand <FILE[:CHAINS]>

Required:
  -r, --receptor <FILE[:CHAINS]>  Receptor mmCIF file and chains
  -l, --ligand <FILE[:CHAINS]>    Ligand mmCIF file and chains

Options:
      --restraints <PAIRS>        Residue pairs, as in run
  --reference <FILE:REC_CHAINS:LIG_CHAINS>
                              Reference mmCIF complex for the DockQ metrics
  --w_vdw, --w_desolv, --w_air <WEIGHT>
                              Energy weights, as in run
  -h, --help                  Print help`}
        language="bash"
      />
      <div className="bg-slate-50 dark:bg-slate-800 rounded-lg p-4">
        <h3 className="font-medium text-slate-900 dark:text-slate-100 mb-2">Example</h3>
        <CodeBlock
          code={`gdock score \\
  --receptor receptor.cif:A \\
  --ligand ligand.cif:B \\
  --restraints A.933:B.6,A.936:B.8,A.940:B.42`}
          language="bash"
        />
      </div>
      <div className="bg-slate-50 dark:bg-slate-800 border border-slate-200 dark:border-slate-700 rounded-lg p-4">
        <h3 className="font-medium text-slate-900 dark:text-slate-100 mb-2">Output</h3>
        <p className="text-sm text-slate-600 dark:text-slate-400">
          Prints one row: the total score, then vdw, desolv and, with restraints, air.
          It also counts the clashes and the contacts, which carry no weight in the score.
        </p>
      </div>
    </div>
  )
}

function RestraintsCommand() {
  return (
    <div className="space-y-6">
      <p className="text-slate-600 dark:text-slate-400">
        Read the contacts of a solved complex and write them as restraint pairs. This is how the benchmark makes its input.
      </p>
      <CodeBlock
        code={`gdock restraints [OPTIONS] --receptor <FILE[:CHAINS]> --ligand <FILE[:CHAINS]>

Required:
  -r, --receptor <FILE[:CHAINS]>  Receptor mmCIF file and chains (native complex)
  -l, --ligand <FILE[:CHAINS]>    Ligand mmCIF file and chains (native complex)

Options:
      --cutoff <ANGSTROMS>        Distance cutoff (default: 5.0)
      --mode <MODE>               ambig (default) or unambig
  -h, --help                      Print help`}
        language="bash"
      />
      <div className="bg-slate-50 dark:bg-slate-800 rounded-lg p-4">
        <h3 className="font-medium text-slate-900 dark:text-slate-100 mb-2">Example</h3>
        <CodeBlock
          code={`gdock restraints \\
  --receptor native.cif:A \\
  --ligand native.cif:B \\
  --cutoff 5.0`}
          language="bash"
        />
      </div>
      <div className="bg-slate-50 dark:bg-slate-800 border border-slate-200 dark:border-slate-700 rounded-lg p-4">
        <h3 className="font-medium text-slate-900 dark:text-slate-100 mb-2">Restraint Format</h3>
        <p className="text-sm text-slate-600 dark:text-slate-400 mb-3">
          Output is a comma-separated list of residue pairs in <code className="bg-slate-100 dark:bg-slate-600 px-1 rounded">receptor:ligand</code> format:
        </p>
        <CodeBlock
          code={`A.933:B.6,A.936:B.8,A.940:B.42,A.941:B.44,A.946:B.45,A.950:B.46`}
          language="text"
        />
      </div>
    </div>
  )
}

const tabs = [
  { id: 'run', label: 'run', content: <RunCommand /> },
  { id: 'select', label: 'select', content: <SelectCommand /> },
  { id: 'score', label: 'score', content: <ScoreCommand /> },
  { id: 'restraints', label: 'restraints', content: <RestraintsCommand /> },
]

export function CliReference() {
  return (
    <section id="cli" className="py-20 bg-slate-50 dark:bg-slate-800/50">
      <div className="max-w-4xl mx-auto px-4 sm:px-6">
        <h2 className="text-2xl font-heading font-semibold text-slate-900 dark:text-slate-100 text-center mb-4">
          CLI Reference
        </h2>
        <p className="text-slate-600 dark:text-slate-400 text-center mb-12 max-w-2xl mx-auto">
          gdock has four subcommands. A docking is two steps: <code className="text-sm bg-white dark:bg-slate-700 px-1.5 py-0.5 rounded border border-slate-200 dark:border-slate-600">run</code> searches, then <code className="text-sm bg-white dark:bg-slate-700 px-1.5 py-0.5 rounded border border-slate-200 dark:border-slate-600">select</code> writes the models from the run file. <code className="text-sm bg-white dark:bg-slate-700 px-1.5 py-0.5 rounded border border-slate-200 dark:border-slate-600">score</code> and <code className="text-sm bg-white dark:bg-slate-700 px-1.5 py-0.5 rounded border border-slate-200 dark:border-slate-600">restraints</code> work on a complex you already have.
        </p>

        <div className="bg-white dark:bg-slate-800 border border-slate-200 dark:border-slate-700 rounded-lg p-6">
          <Tabs tabs={tabs} defaultTab="run" />
        </div>
      </div>
    </section>
  )
}
