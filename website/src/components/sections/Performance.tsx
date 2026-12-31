// gdock 3.0.0 on Benchmark 5.5, 271 cases, restraints from the bound reference.
// These are the rates of the best-scoring model, the one a single prediction
// gives. See benchmark/results/v3.0.0/benchmark.json.
const benchmarkStats = [
  { value: '99.3%', label: 'Success rate', description: 'DockQ ≥ 0.23 (acceptable quality)' },
  { value: '80.4%', label: 'Medium quality', description: 'DockQ ≥ 0.49' },
  { value: '35.1%', label: 'High quality', description: 'DockQ ≥ 0.80' },
]

// A docking is parallel, so the same work takes less time on more cores. The
// median run is 1170 seconds of CPU time, which is what these divide.
const timingStats = [
  { value: '2.4 min', label: 'Median, 8 cores' },
  { value: '39 s', label: 'Median, 30 cores' },
  { value: '3.2 min', label: '95th percentile, 30 cores' },
]

const dockqLegend = [
  { label: 'Incorrect (< 0.23)', light: '#cccccc', dark: '#6b7280' },
  { label: 'Acceptable (0.23 – 0.49)', light: '#c7e9c0', dark: '#4ade80' },
  { label: 'Medium (0.49 – 0.80)', light: '#74c476', dark: '#22c55e' },
  { label: 'High (≥ 0.80)', light: '#238b45', dark: '#16a34a' },
]

export function Performance() {
  return (
    <section id="performance" className="py-20 bg-slate-50 dark:bg-slate-800/50">
      <div className="max-w-6xl mx-auto px-4 sm:px-6">
        <h2 className="text-2xl font-heading font-semibold text-slate-900 dark:text-slate-100 text-center mb-4">
          Benchmark
        </h2>
        <p className="text-slate-600 dark:text-slate-400 text-center mb-12 max-w-2xl mx-auto">
          Benchmarked on the Protein-Protein Docking Benchmark 5.5, all 271 complexes,
          with restraints taken from the interface of the reference complex.
        </p>

        {/* Stats */}
        <div className="grid grid-cols-1 sm:grid-cols-3 gap-4 sm:gap-6 mb-12 max-w-2xl mx-auto">
          {benchmarkStats.map(stat => (
            <div
              key={stat.label}
              className="bg-white dark:bg-slate-800 border border-slate-200 dark:border-slate-700 rounded-lg p-6 text-center"
            >
              <div className="text-3xl font-bold text-slate-900 dark:text-slate-100 mb-1">
                {stat.value}
              </div>
              <div className="text-sm font-medium text-slate-700 dark:text-slate-300 mb-1">
                {stat.label}
              </div>
              <div className="text-xs text-slate-500 dark:text-slate-400">
                {stat.description}
              </div>
            </div>
          ))}
        </div>

        {/* Plots */}
        <div className="space-y-8 max-w-2xl mx-auto mb-12">
          <div className="bg-white border border-slate-200 dark:border-slate-700 rounded-lg p-4">
            <img
              src="/images/plot_dockq.svg"
              alt="Share of the cases that reach each DockQ, for the best-scoring model and for the best of the five"
              width={640}
              height={400}
              loading="lazy"
              className="w-full h-auto"
            />
            <p className="text-xs text-slate-400 dark:text-slate-500 mt-2 text-center">
              The classes hold one another: every high model is also medium and
              acceptable. The lower line is the model you read first, the upper one the
              best of the five that <code>select</code> writes.
            </p>
          </div>
          <div className="bg-white border border-slate-200 dark:border-slate-700 rounded-lg p-4">
            <img
              src="/images/plot_cpu_time.svg"
              alt="Curve of the CPU time of each docking across the benchmark"
              width={640}
              height={400}
              loading="lazy"
              className="w-full h-auto"
            />
            <p className="text-xs text-slate-400 dark:text-slate-500 mt-2 text-center">
              CPU time is the wall-clock time multiplied by the number of cores, so it is
              the same on any machine. Divide it by your cores to get the wait: 20 CPU
              minutes is 2.5 minutes on 8 cores.
            </p>
          </div>
        </div>

        {/* Timing + DockQ side by side */}
        <div className="grid md:grid-cols-2 gap-6">
          {/* Timing */}
          <div className="bg-white dark:bg-slate-800 border border-slate-200 dark:border-slate-700 rounded-lg p-8">
            <h3 className="text-base font-heading font-semibold text-slate-900 dark:text-slate-100 mb-6 text-center">
              Runtime Performance
            </h3>
            <div className="grid grid-cols-3 gap-4">
              {timingStats.map(stat => (
                <div key={stat.label} className="text-center">
                  <div className="text-2xl font-bold text-slate-900 dark:text-slate-100 mb-1">
                    {stat.value}
                  </div>
                  <div className="text-xs text-slate-500 dark:text-slate-400">
                    {stat.label}
                  </div>
                </div>
              ))}
            </div>
            <p className="text-center text-xs text-slate-400 dark:text-slate-500 mt-6">
              A docking runs in parallel, so it finishes faster on more cores: the median
              is 4.9 minutes on 4 cores, 2.4 on 8, and 39 seconds on 30. Larger complexes
              take longer.
            </p>
          </div>

          {/* DockQ explanation */}
          <div className="bg-white dark:bg-slate-800 border border-slate-200 dark:border-slate-700 rounded-lg p-8">
            <h3 className="text-base font-heading font-semibold text-slate-900 dark:text-slate-100 mb-3">
              About DockQ
            </h3>
            <p className="text-sm text-slate-600 dark:text-slate-400 mb-4">
              DockQ is a continuous quality measure for protein docking models, combining interface RMSD,
              ligand RMSD, and fraction of native contacts into a single score between 0 and 1.
            </p>
            <div className="flex flex-col gap-2 text-sm">
              {dockqLegend.map(item => (
                <div key={item.label} className="flex items-center gap-2">
                  <span
                    className="w-3 h-3 rounded-full shrink-0 dark:hidden"
                    style={{ backgroundColor: item.light }}
                  />
                  <span
                    className="w-3 h-3 rounded-full shrink-0 hidden dark:block"
                    style={{ backgroundColor: item.dark }}
                  />
                  <span className="text-slate-600 dark:text-slate-400">{item.label}</span>
                </div>
              ))}
            </div>
          </div>
        </div>
      </div>
    </section>
  )
}
