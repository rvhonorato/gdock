import { useEffect, useState } from "react";
import {
  SCORE_WEIGHTS,
  scoreStructures,
  useChainCif,
  type ScoreOutput,
  type Structure,
} from "../../../hooks/useGdockWasm";
import { MolstarViewer } from "../../LazyMolstarViewer";
import { StructureUpload } from "./StructureUpload";

export function ScoreJob() {
  const [receptor, setReceptor] = useState<Structure | null>(null);
  const [ligand, setLigand] = useState<Structure | null>(null);
  const receptorCif = useChainCif(receptor);
  const ligandCif = useChainCif(ligand);

  const [result, setResult] = useState<ScoreOutput | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [loading, setLoading] = useState(false);

  useEffect(() => {
    if (!receptor?.chain || !ligand?.chain) return;
    let cancelled = false;

    async function run() {
      setError(null);
      setResult(null);
      setLoading(true);
      try {
        const scores = await scoreStructures(receptor!, ligand!);
        if (!cancelled) setResult(scores);
      } catch (e) {
        if (!cancelled) setError(String(e));
      } finally {
        if (!cancelled) setLoading(false);
      }
    }

    run();
    return () => { cancelled = true; };
  }, [receptor, ligand]);

  const hasAnyStructure = !!(receptorCif || ligandCif);

  return (
    <div>
      <p className="text-slate-600 dark:text-slate-400 mb-6">
        Upload a receptor and ligand mmCIF file to visualise the complex and
        compute VDW, electrostatic and desolvation energies instantly. If a
        file has more than one chain, choose the chain.
      </p>

      <div className="grid sm:grid-cols-2 gap-4 mb-6">
        <StructureUpload label="Receptor" structure={receptor} onChange={setReceptor} onError={setError} />
        <StructureUpload label="Ligand" structure={ligand} onChange={setLigand} onError={setError} />
      </div>

      {hasAnyStructure && (
        <div className="mb-6">
          <MolstarViewer receptorCif={receptorCif} ligandCif={ligandCif} />
        </div>
      )}

      {loading && <p className="text-sm text-slate-500 dark:text-slate-400">Scoring…</p>}
      {error && <p className="text-sm text-red-600 dark:text-red-400">{error}</p>}

      {result && (
        <div className="overflow-x-auto">
          <table className="w-full text-sm border-collapse">
            <thead>
              <tr className="border-b border-slate-200 dark:border-slate-700">
                <th className="text-left py-2 pr-6 font-medium text-slate-500 dark:text-slate-400">Term</th>
                <th className="text-right py-2 font-medium text-slate-500 dark:text-slate-400">Energy (kcal/mol)</th>
              </tr>
            </thead>
            <tbody className="divide-y divide-slate-100 dark:divide-slate-800">
              <tr>
                <td className="py-2 pr-6 text-slate-700 dark:text-slate-300">VDW</td>
                <td className="py-2 text-right font-mono text-slate-900 dark:text-white">{result.vdw.toFixed(4)}</td>
              </tr>
              <tr>
                <td className="py-2 pr-6 text-slate-700 dark:text-slate-300">Electrostatic</td>
                <td className="py-2 text-right font-mono text-slate-900 dark:text-white">{result.elec.toFixed(4)}</td>
              </tr>
              <tr>
                <td className="py-2 pr-6 text-slate-700 dark:text-slate-300">Desolvation</td>
                <td className="py-2 text-right font-mono text-slate-900 dark:text-white">{result.desolv.toFixed(4)}</td>
              </tr>
              <tr>
                <td className="py-2 pr-6 text-slate-700 dark:text-slate-300">Clashes</td>
                <td className="py-2 text-right font-mono text-slate-900 dark:text-white">{result.clash.toFixed(4)}</td>
              </tr>
              <tr className="border-t-2 border-slate-300 dark:border-slate-600 font-semibold">
                <td className="py-2 pr-6 text-slate-900 dark:text-white">Total (weighted)</td>
                <td className="py-2 text-right font-mono text-slate-900 dark:text-white">{result.total.toFixed(4)}</td>
              </tr>
            </tbody>
          </table>
          <p className="mt-2 text-xs text-slate-400 dark:text-slate-500">
            {`Weights: VDW×${SCORE_WEIGHTS.vdw} · Elec×${SCORE_WEIGHTS.elec}`
              + ` · Desolv×${SCORE_WEIGHTS.desolv} · Clash×${SCORE_WEIGHTS.clash}`}
          </p>
        </div>
      )}
    </div>
  );
}
