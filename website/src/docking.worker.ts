import init, { run_docking, select } from 'gdock-wasm'

let initialized = false

self.onmessage = async (e: MessageEvent) => {
  const {
    receptorCif, ligandCif, receptorChain, ligandChain,
    restraintPairs, maxGenerations, seed, populationSize,
    criterion, top, orderedBy,
  } = e.data
  try {
    if (!initialized) {
      await init()
      initialized = true
    }
    const t0 = performance.now()
    // Two steps, as on the command line: the run writes the trace, and the
    // selection picks the models from it.
    const run = run_docking(
      receptorCif,
      ligandCif,
      receptorChain,
      ligandChain,
      JSON.stringify(restraintPairs ?? []),
      maxGenerations != null ? BigInt(maxGenerations) : undefined,
      seed != null ? BigInt(seed) : undefined,
      populationSize ?? undefined,
    ) as { output: string }
    const selection = select(run.output, criterion, top, orderedBy) as {
      models: unknown[]
      output: string
    }
    const executionTimeMs = Math.round(performance.now() - t0)
    self.postMessage({
      ok: true,
      result: {
        ...run,
        models: selection.models,
        modelsCif: selection.output,
        executionTimeMs,
      },
    })
  } catch (err) {
    self.postMessage({ ok: false, error: String(err) })
  }
}
