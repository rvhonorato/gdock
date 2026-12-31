import { withCode } from '../ui/CodeText'

type Release = {
  version: string
  date: string
  changes: string[]
  breaking?: string[]
}

// Keep the newest first. Add a release here when a v* tag goes out.
const releases: Release[] = [
  {
    version: '3.0.0',
    date: '31 December 2026',
    changes: [
      'A run writes one file: the settings, both inputs, and every individual of every generation.',
      '`gdock select` writes the models from that file, by rank or by cluster. No new run.',
      'A partner can hold several chains: `receptor.cif:H,L`.',
      'The score is vdw, desolv and air. Electrostatics and the clash count are out: on the benchmark they earned no weight.',
      'The force field is OPLS-UA, in place of OPLS-AA: the all-atom charges need the polar hydrogens that a PDB entry does not hold, so the electrostatics rested on a guess.',
      'Benchmark 5.5, 271 cases: 99.3% acceptable, 80.4% medium, 35.1% high.',
    ],
    breaking: [
      'Input is now mmCIF. PDB is no longer accepted.',
      'Restraints now need the chain identifier: `A.933:B.6`, not `933:6`.',
      'Model selection now needs another step. See the CLI reference for `gdock select`.',
    ],
  },
  {
    version: '2.3.0',
    date: '14 November 2026',
    changes: [
      'The core, both bindings and this website are in one repository, on one version.',
      'The repository is on Codeberg. GitHub mirrors it.',
    ],
  },
  {
    version: '2.2.0',
    date: '26 June 2026',
    changes: [
      'Ambiguous restraints: one anchor residue against a group, scored on the effective distance over their heavy atoms.',
      '`gdock restraints --mode ambig|unambig` writes either form from a reference complex.',
    ],
  },
  {
    version: '2.1.0',
    date: '16 June 2026',
    changes: ['`--sampling N` keeps N unique conformations of the search, best first.'],
  },
  {
    version: '2.0.0',
    date: '4 March 2026',
    changes: [
      'gdock is Rust: a command line program and a library, with Python and WebAssembly bindings.',
      'gdock 1.x was Python. It ended at 1.2.3, in September 2022.',
    ],
  },
]

export function Changelog() {
  return (
    <section id="changelog" className="py-20">
      <div className="max-w-4xl mx-auto px-4 sm:px-6">
        <h2 className="text-2xl font-heading font-semibold text-slate-900 dark:text-slate-100 text-center mb-4">
          Changelog
        </h2>
        <p className="text-slate-600 dark:text-slate-400 text-center mb-12 max-w-2xl mx-auto">
          What each release changed, newest first.
        </p>

        <ol className="space-y-0">
          {releases.map((release, index) => (
            <li key={release.version} className="relative flex gap-4">
              {/* Connector line + dot */}
              <div className="flex flex-col items-center">
                <div
                  className={`flex-shrink-0 w-3 h-3 mt-2 rounded-full z-10 ${
                    index === 0 ? 'bg-accent-500' : 'bg-slate-300 dark:bg-slate-600'
                  }`}
                />
                {index < releases.length - 1 && (
                  <div className="w-px flex-1 bg-slate-200 dark:bg-slate-700 my-1" />
                )}
              </div>

              <div className="flex-1 min-w-0 pb-10">
                <div className="flex flex-wrap items-baseline gap-x-3 gap-y-1">
                  <h3 className="text-lg font-semibold text-slate-900 dark:text-slate-100 font-mono">
                    {release.version}
                  </h3>
                  <span className="text-xs text-slate-500 dark:text-slate-400">{release.date}</span>
                  {index === 0 && (
                    <span className="text-xs px-2 py-0.5 rounded-full bg-accent-500/10 text-accent-600 dark:text-accent-400">
                      current
                    </span>
                  )}
                </div>
                {release.breaking && (
                  <div className="mt-3 rounded-lg border border-slate-200 dark:border-slate-700 bg-slate-50 dark:bg-slate-800/50 p-4">
                    <h4 className="text-xs font-medium uppercase tracking-wide text-slate-500 dark:text-slate-400 mb-2">
                      Breaking
                    </h4>
                    <ul className="space-y-1.5 text-sm text-slate-600 dark:text-slate-400">
                      {release.breaking.map(item => (
                        <li key={item} className="flex gap-2">
                          <span className="text-slate-400 dark:text-slate-500 select-none">·</span>
                          <span>{withCode(item)}</span>
                        </li>
                      ))}
                    </ul>
                  </div>
                )}

                <ul className="mt-3 space-y-1.5 text-sm text-slate-600 dark:text-slate-400">
                  {release.changes.map(change => (
                    <li key={change} className="flex gap-2">
                      <span className="text-slate-400 dark:text-slate-500 select-none">·</span>
                      <span>{withCode(change)}</span>
                    </li>
                  ))}
                </ul>
              </div>
            </li>
          ))}
        </ol>

        <p className="text-sm text-slate-500 dark:text-slate-400 text-center">
          Every tag, with its commits, is on{' '}
          <a
            href="https://codeberg.org/rvhonorato/gdock/releases"
            target="_blank"
            rel="noopener noreferrer"
            className="text-accent-500 hover:underline"
          >
            Codeberg
          </a>
          .
        </p>
      </div>
    </section>
  )
}
