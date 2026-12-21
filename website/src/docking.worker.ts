import init, { run_docking } from 'gdock-wasm'

let initialized = false

self.onmessage = async (e: MessageEvent) => {
  const {
    receptorCif, ligandCif, receptorChain, ligandChain,
    restraintPairs, maxGenerations, seed, populationSize,
  } = e.data
  try {
    if (!initialized) {
      await init()
      initialized = true
    }
    const t0 = performance.now()
    const result = run_docking(
      receptorCif,
      ligandCif,
      receptorChain,
      ligandChain,
      JSON.stringify(restraintPairs ?? []),
      maxGenerations != null ? BigInt(maxGenerations) : undefined,
      seed != null ? BigInt(seed) : undefined,
      populationSize ?? undefined,
    )
    const executionTimeMs = Math.round(performance.now() - t0)
    self.postMessage({ ok: true, result: { ...result, executionTimeMs } })
  } catch (err) {
    self.postMessage({ ok: false, error: String(err) })
  }
}
