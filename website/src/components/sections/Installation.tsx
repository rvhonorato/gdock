import { CodeBlock } from '../ui/CodeBlock'
import { withCode } from '../ui/CodeText'

const steps = [
  {
    number: 1,
    title: 'Install via Cargo',
    description: 'Install directly from crates.io. Requires Rust 1.85 or later.',
    code: `cargo install gdock`,
    note: (
      <p className="mt-3 text-xs text-slate-500 dark:text-slate-400">
        Don't have Rust?{' '}
        <a
          href="https://www.rust-lang.org/tools/install"
          target="_blank"
          rel="noopener noreferrer"
          className="text-accent-500 hover:underline"
        >
          Install it here
        </a>{' '}
        (about a minute).
      </p>
    ),
  },
  {
    number: 2,
    title: 'Prepare your input',
    description: 'You need the receptor and the ligand in mmCIF format, from one file or two, and the residue pairs that should touch. If you have a solved complex of the two, `gdock restraints` reads the pairs from it.',
    code: `# Download a complex from the PDB: chain A is the receptor, chain B is the ligand
curl -sL https://files.rcsb.org/download/2OOB.cif -o 2oob.cif`,
    note: null,
  },
  {
    number: 3,
    title: 'Run the docking',
    description: 'Run gdock on your two structures and the restraints. It writes one run file in the current directory, `gdock_run_<timestamp>.cif.gz` with the time in UTC, which holds the settings, both inputs and every individual of every generation. This example takes seconds; a large complex takes minutes. Use `-o` to write somewhere else.',
    code: `gdock run \\
  --receptor 2oob.cif:A \\
  --ligand 2oob.cif:B \\
  --restraints A.933:B.6,A.936:B.8,A.940:B.42,A.941:B.44,A.946:B.45,A.950:B.46`,
    note: null,
  },
  {
    number: 4,
    title: 'Write the models',
    description: 'The run holds no model. `gdock select` writes them from the run file in under a second. Run it again on the same file with other criteria: each run overwrites `models.cif`.',
    code: `# Use the file name that the run printed
gdock select gdock_run_<timestamp>.cif.gz
# -> models.cif, the five best models by score

# Or one model per cluster
gdock select gdock_run_<timestamp>.cif.gz --criterion cluster

# View them
pymol models.cif`,
    note: null,
  },
]

export function Installation() {
  return (
    <section id="installation" className="py-20">
      <div className="max-w-4xl mx-auto px-4 sm:px-6">
        <h2 className="text-2xl font-heading font-semibold text-slate-900 dark:text-slate-100 text-center mb-4">
          Installation
        </h2>
        <p className="text-slate-600 dark:text-slate-400 text-center mb-12 max-w-2xl mx-auto">
          From nothing to five docked models, in four steps.
        </p>

        <div className="space-y-0">
          {steps.map((step, index) => (
            <div key={step.number} className="relative flex gap-4">
              {/* Connector line + number */}
              <div className="flex flex-col items-center">
                <div className="flex-shrink-0 w-8 h-8 rounded-full bg-accent-500 text-white flex items-center justify-center text-sm font-medium z-10">
                  {step.number}
                </div>
                {index < steps.length - 1 && (
                  <div className="w-px flex-1 bg-slate-200 dark:bg-slate-700 my-1" />
                )}
              </div>

              {/* Content */}
              <div className="flex-1 min-w-0 pb-10">
                <h3 className="text-lg font-semibold text-slate-900 dark:text-slate-100 mb-1 mt-1">
                  {step.title}
                </h3>
                <p className="text-slate-600 dark:text-slate-400 text-sm mb-4">
                  {withCode(step.description)}
                </p>
                <CodeBlock code={step.code} language="bash" />
                {step.note}
              </div>
            </div>
          ))}
        </div>
      </div>
    </section>
  )
}
