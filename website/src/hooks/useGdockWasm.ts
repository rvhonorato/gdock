import { useEffect, useState } from "react";
import init, {
  score_structures,
  ScoreResult,
  extract_chain,
  generate_restraints,
  list_chains,
  list_residues,
  tbl_to_pairs,
} from "gdock-wasm";

let initialized = false;

async function ensureInit() {
  if (!initialized) {
    await init();
    initialized = true;
  }
}

/** An uploaded mmCIF file and the chain to use from it. */
export interface Structure {
  name: string;
  text: string;
  /** The chains of the file that have ATOM records. */
  chains: string[];
  /** The chosen chain. `null` until the user picks one from several. */
  chain: string | null;
}

/** Read the chains of an mmCIF file. A file with one chain has it chosen. */
export async function loadStructure(name: string, text: string): Promise<Structure> {
  await ensureInit();
  const chains = list_chains(text);
  if (chains.length === 0) throw new Error(`${name}: the file has no ATOM records`);
  return { name, text, chains, chain: chains.length === 1 ? chains[0] : null };
}

/** The mmCIF text of the chosen chain only, for the viewer. */
export async function extractChain(s: Structure): Promise<string> {
  await ensureInit();
  return extract_chain(s.text, s.chain);
}

/** The residue numbers of the chosen chain, sorted. */
export async function listResidues(s: Structure): Promise<number[]> {
  await ensureInit();
  return Array.from(list_residues(s.text, s.chain));
}

/** Run a wasm call again when the structure or its chain changes. */
function useStructureValue<T>(s: Structure | null, read: (s: Structure) => Promise<T>): T | null {
  const [value, setValue] = useState<{ key: Structure; value: T } | null>(null);
  useEffect(() => {
    if (!s?.chain) return;
    let cancelled = false;
    read(s).then((v) => { if (!cancelled) setValue({ key: s, value: v }); });
    return () => { cancelled = true; };
  }, [s, read]);
  // A value of an older structure is not valid for this one.
  return s?.chain && value?.key === s ? value.value : null;
}

export function useChainCif(s: Structure | null): string | null {
  return useStructureValue(s, extractChain);
}

export function useResidues(s: Structure | null): number[] {
  return useStructureValue(s, listResidues) ?? [];
}

export interface ScoreOutput {
  vdw: number;
  elec: number;
  desolv: number;
  clash: number;
  total: number;
}

export async function scoreStructures(
  receptor: Structure,
  ligand: Structure,
  wVdw = 0.4,
  wElec = 0.05,
  wDesolv = 3.4,
): Promise<ScoreOutput> {
  await ensureInit();
  const result: ScoreResult = score_structures(
    receptor.text, ligand.text, receptor.chain, ligand.chain, wVdw, wElec, wDesolv,
  );
  return {
    vdw: result.vdw,
    elec: result.elec,
    desolv: result.desolv,
    clash: result.clash,
    total: result.total,
  };
}

/** One output decoy: model `model` in `output`. */
export interface ModelOutput {
  model: number;
  /** Rank by score in the Hall of Fame, from 1. */
  scoreRank: number;
  /** `null` if the decoy is not a cluster centre. */
  clusterRank: number | null;
  clusterSize: number | null;
  /** The row of the decoy in `_gdock_individual`. */
  generation: number;
  individual: number;
  score: number;
  vdw: number;
  elec: number;
  desolv: number;
  air: number;
  clash: number;
  /** The docked ligand only, for the viewer. */
  ligandCif: string;
  /** The receptor and the docked ligand. */
  cif: string;
}

export interface DockingOutput {
  generationsRun: number;
  /** True if the GA stopped before the maximum number of generations */
  convergedEarly: boolean;
  /** Wall-clock time for the run and the selection, in milliseconds */
  executionTimeMs: number;
  /** The decoys of the selection, best first. */
  models: ModelOutput[];
  /** The run file text, as the CLI `run` writes it. */
  output: string;
  /** The models.cif text of the selection, as the CLI `select` writes it. */
  modelsCif: string;
}

/** Restraint pairs from the interface of a complex in the bound position. */
export async function generateRestraints(
  receptor: Structure,
  ligand: Structure,
  cutoff?: number,
  mode?: 'ambig' | 'unambig',
): Promise<[number, number][]> {
  await ensureInit();
  return generate_restraints(
    receptor.text, ligand.text, receptor.chain, ligand.chain, cutoff, mode,
  ) as [number, number][];
}

/** Restraint pairs from the text of a HADDOCK AIR .tbl file. */
export async function tblToPairs(tbl: string): Promise<[number, number][]> {
  await ensureInit();
  return tbl_to_pairs(tbl) as [number, number][];
}

/** How the models are picked from a run. */
export type Criterion = 'rank' | 'cluster';

/** An energy term that a selection can sort by. */
export type Term = 'score' | 'vdw' | 'elec' | 'desolv' | 'air' | 'clash';

export const CRITERIA: Criterion[] = ['rank', 'cluster'];
export const TERMS: Term[] = ['score', 'vdw', 'elec', 'desolv', 'air', 'clash'];

export interface SelectionOptions {
  /** Default: 'rank'. */
  criterion?: Criterion;
  /** How many models to give. Default: the value in the run file. */
  top?: number;
  /** The term that 'rank' sorts by. Default: 'score'. */
  orderedBy?: Term;
}

export interface DockingOptions extends SelectionOptions {
  maxGenerations?: number;
  seed?: number;
  populationSize?: number;
}

/** The models of a selection, with no run attached. */
export interface SelectionOutput {
  models: ModelOutput[];
  /** The models.cif text, as the CLI `select` writes it. */
  modelsCif: string;
}

/** Run one job in its own worker, so the page stays responsive. */
function inWorker<T>(job: Record<string, unknown>): Promise<T> {
  return new Promise((resolve, reject) => {
    const worker = new Worker(
      new URL('../docking.worker.ts', import.meta.url),
      { type: 'module' },
    )
    worker.onmessage = (e) => {
      worker.terminate()
      if (e.data.ok) resolve(e.data.result as T)
      else reject(new Error(e.data.error))
    }
    worker.onerror = (e) => {
      worker.terminate()
      reject(e)
    }
    worker.postMessage(job)
  })
}

export function runDocking(
  receptor: Structure,
  ligand: Structure,
  restraintPairs?: [number, number][],
  options: DockingOptions = {},
): Promise<DockingOutput> {
  return inWorker<DockingOutput>({
    kind: 'dock',
    receptorCif: receptor.text,
    ligandCif: ligand.text,
    receptorChain: receptor.chain,
    ligandChain: ligand.chain,
    restraintPairs,
    ...options,
  })
}

/**
 * Pick the models again from a run file.
 *
 * The run file holds every individual of every generation, so this needs no
 * new docking and takes well under a second.
 */
export function selectModels(
  runCif: string,
  options: SelectionOptions = {},
): Promise<SelectionOutput> {
  return inWorker<SelectionOutput>({ kind: 'select', runCif, ...options })
}
