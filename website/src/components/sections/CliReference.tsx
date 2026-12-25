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

Options:
  -o, --output-dir <DIR>      Directory for the run file (default: current)
  -n, --nproc <NUM>           Number of processors (default: total - 2)
      --plain                 Write the run file as plain text, not gzip
  --reference <FILE:REC_CHAINS:LIG_CHAINS>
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
  --restraints A.933:B.6,A.936:B.8,A.940:B.42,A.941:B.44,A.946:B.45,A.950:B.46 \\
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
        code={`gdock score [OPTIONS] --receptor <FILE[:CHAINS]> --ligand <FILE[:CHAINS]>

Required:
  -r, --receptor <FILE[:CHAINS]>  Receptor mmCIF file and chains
  -l, --ligand <FILE[:CHAINS]>    Ligand mmCIF file and chains

Options:
      --restraints <PAIRS>        Residue pairs, as in run
  --reference <FILE:REC_CHAINS:LIG_CHAINS>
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
  --restraints A.933:B.6,A.936:B.8,A.940:B.42`}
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
