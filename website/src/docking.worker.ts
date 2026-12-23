import init, { run_docking, select } from 'gdock-wasm'

let initialized = false

interface Selection {
  criterion?: string
  top?: number
  orderedBy?: string
}

/** The models of a run file, by one criterion. */
function pick(runCif: string, s: Selection) {
  const out = select(runCif, s.criterion, s.top, s.orderedBy) as {
    models: unknown[]
    output: string
  }
  return { models: out.models, modelsCif: out.output }
}

self.onmessage = async (e: MessageEvent) => {
  const job = e.data
  try {
    if (!initialized) {
      await init()
      initialized = true
    }

    // A new selection needs no new run: the run file holds every individual.
    if (job.kind === 'select') {
      self.postMessage({ ok: true, result: pick(job.runCif, job) })
      return
    }

    const {
      receptorCif, ligandCif, receptorChains, ligandChains,
      restraintPairs, maxGenerations, seed, populationSize,
    } = job
    const t0 = performance.now()
    // Two steps, as on the command line: the run writes the trace, and the
    // selection picks the models from it.
    const run = run_docking(
      receptorCif,
      ligandCif,
      receptorChains,
      ligandChains,
      JSON.stringify(restraintPairs ?? []),
      maxGenerations != null ? BigInt(maxGenerations) : undefined,
      seed != null ? BigInt(seed) : undefined,
      populationSize ?? undefined,
    ) as { output: string }
    const executionTimeMs = Math.round(performance.now() - t0)
    self.postMessage({
      ok: true,
      result: { ...run, ...pick(run.output, job), executionTimeMs },
    })
  } catch (err) {
    self.postMessage({ ok: false, error: String(err) })
  }
}
