import { CodeBlock } from '../ui/CodeBlock'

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
        — takes about a minute.
      </p>
    ),
  },
  {
    number: 2,
    title: 'Prepare your input',
    description: 'You need the receptor and the ligand in mmCIF format, from one file or two, and residue restraints indicating which residues should be in contact.',
    code: `# Download a complex from the PDB: chain A is the receptor, chain B is the ligand
curl -sL https://files.rcsb.org/download/2OOB.cif -o 2oob.cif

# Restraints format: receptor:ligand pairs, each residue as CHAIN.NUMBER
# Example: A.933:B.6,A.936:B.8,A.940:B.42,A.941:B.44,A.946:B.45,A.950:B.46`,
    note: null,
  },
  {
    number: 3,
    title: 'Run docking',
    description: 'Execute gdock with your structures and restraints. Most runs take a few minutes on a laptop.',
    code: `gdock run \\
  --receptor 2oob.cif:A \\
  --ligand 2oob.cif:B \\
  --restraints A.933:B.6,A.936:B.8,A.940:B.42,A.941:B.44,A.946:B.45,A.950:B.46`,
    note: null,
  },
  {
    number: 4,
    title: 'Analyze results',
    description: 'gdock writes one mmCIF file with the cluster centres, the five best models by score, and the full trace of the run.',
    code: `# Models, scores and every individual of the run
output.cif

# View the models
pymol output.cif`,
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
          Install gdock via <code className="text-sm bg-slate-100 dark:bg-slate-800 px-1.5 py-0.5 rounded">cargo install</code> or build from source. Requires Rust 1.85 or later.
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
                  {step.description}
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
