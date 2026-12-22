import { Tabs } from '../ui/Tabs'
import { CodeBlock } from '../ui/CodeBlock'

function RunCommand() {
  return (
    <div className="space-y-6">
      <p className="text-slate-600 dark:text-slate-400">
        Run the full genetic algorithm docking between a receptor and ligand.
      </p>
      <CodeBlock
        code={`gdock run [OPTIONS] --receptor <FILE[:CHAIN]> --ligand <FILE[:CHAIN]> --restraints <PAIRS>

Required:
  -r, --receptor <FILE[:CHAIN]>  Receptor mmCIF file and chain, e.g. 2oob.cif:A
  -l, --ligand <FILE[:CHAIN]>    Ligand mmCIF file and chain, e.g. 2oob.cif:B
  --restraints <PAIRS>           Residue pairs, e.g. 933:6,936:8,940:42

Options:
  -o, --output-dir <DIR>      Directory for output.cif (default: current)
  -n, --nproc <NUM>           Number of processors (default: total - 2)
  --reference <FILE:REC_CHAIN:LIG_CHAIN>
                              Reference mmCIF complex for the DockQ metrics
  --debug                     Use DockQ as fitness (requires --reference)
  --w_vdw <WEIGHT>            VDW energy weight
  --w_elec <WEIGHT>           Electrostatics weight
  --w_desolv <WEIGHT>         Desolvation weight
  --w_air <WEIGHT>            Restraints weight
  --w_clash <WEIGHT>          Clash penalty weight (0 to disable)
  -h, --help                  Print help`}
        language="bash"
      />
      <div className="bg-slate-50 dark:bg-slate-800 rounded-lg p-4">
        <h3 className="font-medium text-slate-900 dark:text-slate-100 mb-2">Example</h3>
        <CodeBlock
          code={`gdock run \\
  --receptor 2oob.cif:A \\
  --ligand 2oob.cif:B \\
  --restraints 933:6,936:8,940:42,941:44,946:45,950:46 \\
  --reference 2oob.cif:A:B \\
  --output-dir results/`}
          language="bash"
        />
      </div>
    </div>
  )
}

function ScoreCommand() {
  return (
    <div className="space-y-6">
      <p className="text-slate-600 dark:text-slate-400">
        Calculate energy components for a given receptor-ligand configuration without running the genetic algorithm.
      </p>
      <CodeBlock
        code={`gdock score [OPTIONS] --receptor <FILE[:CHAIN]> --ligand <FILE[:CHAIN]>

Required:
  -r, --receptor <FILE[:CHAIN]>  Receptor mmCIF file and chain
  -l, --ligand <FILE[:CHAIN]>    Ligand mmCIF file and chain

Options:
  --restraints <PAIRS>        Residue pairs
  --reference <FILE:REC_CHAIN:LIG_CHAIN>
                              Reference mmCIF complex for the DockQ metrics
  --w_vdw, --w_elec, --w_desolv, --w_air, --w_clash <WEIGHT>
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
  --restraints 933:6,936:8,940:42`}
          language="bash"
        />
      </div>
      <div className="bg-slate-50 dark:bg-slate-800 border border-slate-200 dark:border-slate-700 rounded-lg p-4">
        <h3 className="font-medium text-slate-900 dark:text-slate-100 mb-2">Output</h3>
        <p className="text-sm text-slate-600 dark:text-slate-400">
          Returns the total energy score and individual contributions: VDW, electrostatics, desolvation, clashes and, with restraints, AIR.
        </p>
      </div>
    </div>
  )
}

function RestraintsCommand() {
  return (
    <div className="space-y-6">
      <p className="text-slate-600 dark:text-slate-400">
        Generate restraints from interface contacts in a native complex structure. Useful for benchmarking or when interface residues are known experimentally.
      </p>
      <CodeBlock
        code={`gdock restraints [OPTIONS] --receptor <FILE[:CHAIN]> --ligand <FILE[:CHAIN]>

Required:
  -r, --receptor <FILE[:CHAIN]>  Receptor mmCIF file and chain (native complex)
  -l, --ligand <FILE[:CHAIN]>    Ligand mmCIF file and chain (native complex)

Options:
  --cutoff <ANGSTROMS>        Distance cutoff (default: 5.0)
  --mode <MODE>               ambig (default) or unambig
  -h, --help                  Print help`}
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
          code={`933:6,936:8,940:42,941:44,946:45,950:46`}
          language="text"
        />
      </div>
    </div>
  )
}

const tabs = [
  { id: 'run', label: 'run', content: <RunCommand /> },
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
          gdock provides three subcommands: <code className="text-sm bg-white dark:bg-slate-700 px-1.5 py-0.5 rounded border border-slate-200 dark:border-slate-600">run</code> for docking, <code className="text-sm bg-white dark:bg-slate-700 px-1.5 py-0.5 rounded border border-slate-200 dark:border-slate-600">score</code> for energy calculation, and <code className="text-sm bg-white dark:bg-slate-700 px-1.5 py-0.5 rounded border border-slate-200 dark:border-slate-600">restraints</code> for generating restraints from a reference structure.
        </p>

        <div className="bg-white dark:bg-slate-800 border border-slate-200 dark:border-slate-700 rounded-lg p-6">
          <Tabs tabs={tabs} defaultTab="run" />
        </div>
      </div>
    </section>
  )
}
