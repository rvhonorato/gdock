import { useRef, useState } from "react";
import { gzipSync, gunzipSync } from "fflate";
import {
  runDocking,
  residueName,
  selectModels,
  useChainCif,
  useResidues,
  CRITERIA,
  TERMS,
  type Criterion,
  type Pair,
  type DockingOutput,
  type SelectionOptions,
  type Structure,
  type Term,
} from "../../../hooks/useGdockWasm";
import { DockResultCard } from "../../DockResultCard";
import { StructureUpload } from "./StructureUpload";
import { Th } from "./Th";
import { downloadText, readFileAsArrayBufferChunked } from "./utils";

type DockState = 'idle' | 'running' | 'done' | 'error';

/**
 * The version of the saved .gdock files. Version 1 had PDB input. Version 4
 * writes a restraint pair as two residue names, such as ["A.933", "B.6"].
 */
const JOB_VERSION = 4;

/** The same default as `gdock select --top`. */
const DEFAULT_TOP = 5;

/** How many models a user can ask for. */
const TOP_CHOICES = [1, 3, 5, 10, 20, 50];

const selectClass = `rounded-lg border border-slate-300 dark:border-slate-600
  bg-white dark:bg-slate-900/40 px-2 py-1 text-xs
  text-slate-800 dark:text-slate-200
  focus:outline-none focus:ring-2 focus:ring-accent-400
  disabled:opacity-50 disabled:cursor-not-allowed`;

export function DockJob() {
  const [receptor, setReceptor] = useState<Structure | null>(null);
  const [ligand, setLigand] = useState<Structure | null>(null);
  const [pairs, setPairs] = useState<Pair[]>([]);
  const [selectedRec, setSelectedRec] = useState<number | ''>('');
  const [selectedLig, setSelectedLig] = useState<number | ''>('');

  const recResidueList = useResidues(receptor);
  const ligResidueList = useResidues(ligand);
  const receptorCif = useChainCif(receptor);

  const [state, setState] = useState<DockState>('idle');
  const [result, setResult] = useState<DockingOutput | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [elapsed, setElapsed] = useState(0);
  const [expandedRows, setExpandedRows] = useState<Set<number>>(new Set([1]));

  // The selection. A change to one of these picks the models again from the
  // run file, with no new docking.
  const [criterion, setCriterion] = useState<Criterion>('rank');
  const [orderedBy, setOrderedBy] = useState<Term>('score');
  const [top, setTop] = useState(DEFAULT_TOP);
  const [selecting, setSelecting] = useState(false);
  const [selectError, setSelectError] = useState<string | null>(null);

  const abortRef = useRef(false);
  const intervalRef = useRef<ReturnType<typeof setInterval> | null>(null);
  const startTimeRef = useRef(0);

  function showError(message: string) {
    setError(message);
    setState('error');
  }

  /** Put the selection controls back, to the saved values or to the defaults. */
  function resetSelection(saved?: SelectionOptions) {
    setCriterion(saved?.criterion ?? 'rank');
    setOrderedBy(saved?.orderedBy ?? 'score');
    setTop(saved?.top ?? DEFAULT_TOP);
    setSelectError(null);
  }

  function handleReset() {
    setReceptor(null);
    setLigand(null);
    setPairs([]);
    setSelectedRec('');
    setSelectedLig('');
    setResult(null);
    setError(null);
    setState('idle');
    setExpandedRows(new Set([1]));
    resetSelection();
    document.getElementById('gdock')?.scrollIntoView({ behavior: 'smooth', block: 'start' });
  }

  function handleSaveJob() {
    if (!result || !receptor || !ligand) return;
    const selection = { criterion, orderedBy, top };
    const payload = JSON.stringify({ version: JOB_VERSION, receptor, ligand, restraintPairs: pairs, selection, result });
    const compressed = gzipSync(new TextEncoder().encode(payload));
    const blob = new Blob([compressed.buffer as ArrayBuffer], { type: 'application/octet-stream' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    const seed = receptor.text + ligand.text + JSON.stringify(pairs);
    let h = 5381;
    for (let i = 0; i < seed.length; i++) h = (((h << 5) + h) ^ seed.charCodeAt(i)) >>> 0;
    const hash = h.toString(16).padStart(8, '0');
    a.download = `gdock_${hash}.gdock`;
    a.click();
    URL.revokeObjectURL(url);
  }

  async function handleImportGdock(file: File) {
    try {
      const buffer = await readFileAsArrayBufferChunked(file);
      const decompressed = gunzipSync(new Uint8Array(buffer));
      const json = JSON.parse(new TextDecoder().decode(decompressed));
      if (json.version > 0 && json.version < JOB_VERSION) {
        showError('This .gdock file is from an older gdock version. Run the job again.');
        return;
      }
      if (json.version !== JOB_VERSION) {
        showError('Unsupported .gdock version.');
        return;
      }
      setReceptor(json.receptor ?? null);
      setLigand(json.ligand ?? null);
      setPairs(json.restraintPairs ?? []);
      setResult(json.result ?? null);
      setExpandedRows(new Set([1]));
      resetSelection(json.selection);
      setState('done');
    } catch (e) {
      showError('Failed to load .gdock file: ' + String(e));
    }
  }

  async function handleDock() {
    if (!receptor || !ligand) return;
    abortRef.current = false;
    setElapsed(0);
    setExpandedRows(new Set([1]));
    startTimeRef.current = Date.now();
    intervalRef.current = setInterval(() => {
      setElapsed(Date.now() - startTimeRef.current);
    }, 100);
    setState('running');
    setError(null);
    setResult(null);
    try {
      // The run selects with the controls as they stand, so the table and
      // the controls agree.
      const output = await runDocking(receptor, ligand, pairs, { criterion, orderedBy, top });
      if (!abortRef.current) {
        setResult(output);
        setState('done');
      }
    } catch (e) {
      if (!abortRef.current) showError(String(e));
    } finally {
      if (intervalRef.current) clearInterval(intervalRef.current);
    }
  }

  /**
   * Pick the models again from the run file of the current result.
   *
   * `next` carries the control that changed, because its state is not set yet
   * when the handler runs.
   */
  async function reselect(next: SelectionOptions) {
    if (!result) return;
    setSelecting(true);
    setSelectError(null);
    try {
      const picked = await selectModels(result.output, {
        criterion, orderedBy, top, ...next,
      });
      setResult({ ...result, ...picked });
      setExpandedRows(new Set([1]));
    } catch (e) {
      // The run itself is still good, so keep the results on the page.
      setSelectError(String(e));
    } finally {
      setSelecting(false);
    }
  }

  function toggleRow(key: number) {
    setExpandedRows(prev => {
      const next = new Set(prev);
      if (next.has(key)) next.delete(key);
      else next.add(key);
      return next;
    });
  }

  const canDock = !!(receptor?.chain && ligand?.chain && pairs.length > 0) && state !== 'running';

  return (
    <div>
      <p className="text-slate-600 dark:text-slate-400 mb-6">
        Upload a receptor and ligand mmCIF file, specify residue restraints,
        then run the genetic algorithm docking engine directly in your
        browser. If a file has more than one chain, choose the chain.
      </p>

      {/* File inputs */}
      <div className="grid sm:grid-cols-2 gap-4 mb-4">
        <StructureUpload label="Receptor" structure={receptor} onChange={setReceptor} onError={showError} />
        <StructureUpload label="Ligand" structure={ligand} onChange={setLigand} onError={showError} />
      </div>

      {/* Restraints */}
      <div className="mb-4">
        <div className="flex items-center justify-between mb-1.5">
          <label className="text-sm font-medium text-slate-600 dark:text-slate-400">
            Restraints
          </label>
          {pairs.length > 0 && (
            <button
              onClick={() => setPairs([])}
              className="text-xs text-slate-400 hover:text-red-500 dark:hover:text-red-400 transition-colors"
            >
              Clear all
            </button>
          )}
        </div>

        {/* Selector row */}
        <div className="flex gap-2 mb-2">
          <select
            aria-label="Receptor residue"
            value={selectedRec}
            onChange={(e) => setSelectedRec(e.target.value ? Number(e.target.value) : '')}
            disabled={recResidueList.length === 0}
            className="flex-1 rounded-lg border border-slate-300 dark:border-slate-600 bg-white dark:bg-slate-900/40 px-3 py-2 text-sm text-slate-800 dark:text-slate-200 focus:outline-none focus:ring-2 focus:ring-accent-400 disabled:opacity-40"
          >
            <option value="">Receptor residue</option>
            {recResidueList.map((r) => <option key={r} value={r}>{r}</option>)}
          </select>
          <select
            aria-label="Ligand residue"
            value={selectedLig}
            onChange={(e) => setSelectedLig(e.target.value ? Number(e.target.value) : '')}
            disabled={ligResidueList.length === 0}
            className="flex-1 rounded-lg border border-slate-300 dark:border-slate-600 bg-white dark:bg-slate-900/40 px-3 py-2 text-sm text-slate-800 dark:text-slate-200 focus:outline-none focus:ring-2 focus:ring-accent-400 disabled:opacity-40"
          >
            <option value="">Ligand residue</option>
            {ligResidueList.map((r) => <option key={r} value={r}>{r}</option>)}
          </select>
          <button
            onClick={() => {
              if (selectedRec === '' || selectedLig === '') return;
              if (!receptor?.chain || !ligand?.chain) return;
              const pair: Pair = [
                residueName(receptor.chain, selectedRec as number),
                residueName(ligand.chain, selectedLig as number),
              ];
              if (pairs.some(([r, l]) => r === pair[0] && l === pair[1])) return;
              setPairs((prev) => [...prev, pair]);
              setSelectedRec('');
              setSelectedLig('');
            }}
            disabled={selectedRec === '' || selectedLig === ''}
            className="px-3 py-2 rounded-lg text-sm font-medium bg-emerald-600 hover:bg-emerald-700 text-white disabled:bg-slate-200 dark:disabled:bg-slate-700 disabled:text-slate-400 dark:disabled:text-slate-500 transition-colors"
          >
            Add
          </button>
        </div>

        {/* Pair list */}
        {pairs.length > 0 ? (
          <div className="rounded-lg border border-slate-200 dark:border-slate-700 overflow-hidden">
            {pairs.map(([rec, lig], i) => (
              <div
                key={`${rec}-${lig}-${i}`}
                className={`flex items-center justify-center px-3 py-1.5 ${i % 2 === 0
                  ? 'bg-slate-50 dark:bg-slate-800/60'
                  : 'bg-white dark:bg-slate-900/40'
                  }`}
              >
                <span className="grid grid-cols-3 items-center text-sm font-mono w-32">
                  <span className="text-right text-orange-500">{rec}</span>
                  <span className="text-center text-slate-400 dark:text-slate-500">↔</span>
                  <span className="text-left text-cyan-500">{lig}</span>
                </span>
                <button
                  onClick={() => setPairs((prev) => prev.filter((_, j) => j !== i))}
                  className="text-slate-400 hover:text-red-500 dark:hover:text-red-400 transition-colors text-base leading-none ml-2"
                  aria-label="Remove pair"
                >
                  ×
                </button>
              </div>
            ))}
          </div>
        ) : (
          <p className="text-xs text-slate-400 dark:text-slate-500">
            No restraints — select a receptor and ligand residue above to add a pair.
          </p>
        )}
      </div>

      {/* Submit */}
      <button
        onClick={handleDock}
        disabled={!canDock}
        className={`
          w-full py-2.5 rounded-xl text-sm font-semibold transition-colors mb-6
          ${canDock
            ? "bg-emerald-600 hover:bg-emerald-700 text-white cursor-pointer"
            : "bg-slate-200 dark:bg-slate-700 text-slate-400 dark:text-slate-500 cursor-not-allowed"
          }
        `}
      >
        {state === 'running' ? 'Running…' : (
          <span className="flex items-center justify-center gap-2">
            <svg className="w-4 h-4" fill="none" stroke="currentColor" viewBox="0 0 24 24">
              <circle cx="12" cy="5" r="2" strokeWidth={1.5} />
              <path strokeLinecap="round" strokeLinejoin="round" strokeWidth={1.5} d="M12 7v13" />
              <path strokeLinecap="round" strokeLinejoin="round" strokeWidth={1.5} d="M6 10h12" />
              <path strokeLinecap="round" strokeLinejoin="round" strokeWidth={1.5} d="M12 20C9 20 6 18 6 15M12 20c3 0 6-2 6-5" />
              <circle cx="6" cy="10" r="1" fill="currentColor" strokeWidth={0} />
              <circle cx="18" cy="10" r="1" fill="currentColor" strokeWidth={0} />
            </svg>
            Dock
          </span>
        )}
      </button>

      {/* Restore a previous job */}
      {state === 'idle' && (
        <div className="flex items-center justify-center gap-1.5 mt-2 mb-4 text-xs text-slate-400 dark:text-slate-500">
          <span>or restore a previous job</span>
          <label className="cursor-pointer flex items-center gap-1 text-accent-500 hover:text-accent-600 dark:text-accent-400 dark:hover:text-accent-300 transition-colors">
            <input
              type="file"
              accept=".gdock"
              className="sr-only"
              onChange={(e) => {
                const file = e.target.files?.[0];
                if (file) handleImportGdock(file);
                e.target.value = '';
              }}
            />
            <svg className="w-3.5 h-3.5" fill="none" stroke="currentColor" viewBox="0 0 24 24">
              <path strokeLinecap="round" strokeLinejoin="round" strokeWidth={1.5} d="M3 16.5v2.25A2.25 2.25 0 005.25 21h13.5A2.25 2.25 0 0021 18.75V16.5M16.5 12L12 16.5m0 0L7.5 12m4.5 4.5V3" />
            </svg>
            load .gdock file
          </label>
        </div>
      )}

      {/* Running state */}
      {state === 'running' && (
        <div className="flex items-center justify-center gap-3 text-sm text-slate-500 dark:text-slate-400 mb-4">
          <svg className="w-4 h-4 animate-spin text-emerald-600 shrink-0" fill="none" viewBox="0 0 24 24">
            <circle className="opacity-25" cx="12" cy="12" r="10" stroke="currentColor" strokeWidth="4" />
            <path className="opacity-75" fill="currentColor" d="M4 12a8 8 0 018-8v8H4z" />
          </svg>
          <span>Running gdock</span>
          <span className="font-mono text-emerald-600 dark:text-emerald-400">
            {(elapsed / 1000).toFixed(1)} s
          </span>
        </div>
      )}

      {/* Error */}
      {state === 'error' && error && (
        <div className="flex items-center justify-between mb-4">
          <p className="text-sm text-red-600 dark:text-red-400">{error}</p>
          <button
            onClick={handleReset}
            className="flex items-center gap-1.5 px-3 py-1.5 rounded-lg text-sm font-medium text-slate-600 dark:text-slate-300 hover:bg-slate-100 dark:hover:bg-slate-700 transition-colors shrink-0 ml-4"
          >
            <svg className="w-4 h-4" fill="none" stroke="currentColor" viewBox="0 0 24 24">
              <path strokeLinecap="round" strokeLinejoin="round" strokeWidth={1.5}
                d="M16.023 9.348h4.992v-.001M2.985 19.644v-4.992m0 0h4.992m-4.993 0 3.181 3.183a8.25 8.25 0 0 0 13.803-3.7M4.031 9.865a8.25 8.25 0 0 1 13.803-3.7l3.181 3.182m0-4.991v4.99" />
            </svg>
            New job
          </button>
        </div>
      )}

      {/* Results */}
      {state === 'done' && result && (
        <>
          <div className="flex items-center gap-3 mb-6">
            <div className="flex-1 h-px bg-slate-200 dark:bg-slate-700" />
            <span className="text-xs font-medium text-slate-400 dark:text-slate-500 uppercase tracking-widest">Results</span>
            <div className="flex-1 h-px bg-slate-200 dark:bg-slate-700" />
          </div>

          {/* Header */}
          <div className="mb-4 flex justify-center gap-4">
            <div className="flex flex-col items-center px-4 py-2 rounded-lg bg-slate-50 dark:bg-slate-800/60 border border-slate-200 dark:border-slate-700">
              <span className="text-lg font-bold text-emerald-600 dark:text-emerald-400">{result.generationsRun}</span>
              <span className="text-xs text-slate-500 dark:text-slate-400">generations</span>
            </div>
            <div className="flex flex-col items-center px-4 py-2 rounded-lg bg-slate-50 dark:bg-slate-800/60 border border-slate-200 dark:border-slate-700">
              <span className="text-lg font-bold text-emerald-600 dark:text-emerald-400">{(result.executionTimeMs / 1000).toFixed(1)} s</span>
              <span className="text-xs text-slate-500 dark:text-slate-400">total runtime</span>
            </div>
            <div className="flex flex-col items-center px-4 py-2 rounded-lg bg-slate-50 dark:bg-slate-800/60 border border-slate-200 dark:border-slate-700">
              <span className="text-lg font-bold text-emerald-600 dark:text-emerald-400">{Math.round(result.executionTimeMs / result.generationsRun)} ms</span>
              <span className="text-xs text-slate-500 dark:text-slate-400">per generation</span>
            </div>
          </div>

          {/* Download all + Save job */}
          <div className="flex justify-center gap-3 flex-wrap">
            <button
              onClick={() => downloadText(result.modelsCif, 'models.cif')}
              className="flex items-center justify-center gap-2 px-5 py-2 rounded-xl text-sm font-medium
              border border-emerald-500 dark:border-emerald-600
              text-emerald-600 dark:text-emerald-400
              hover:bg-emerald-50 dark:hover:bg-emerald-900/20
              transition-colors mb-4"
            >
              <svg className="w-4 h-4" fill="none" stroke="currentColor" viewBox="0 0 24 24">
                <path strokeLinecap="round" strokeLinejoin="round" strokeWidth={1.5} d="M4 16v1a3 3 0 003 3h10a3 3 0 003-3v-1m-4-4l-4 4m0 0l-4-4m4 4V4" />
              </svg>
              Download models.cif
            </button>
            <button
              onClick={() => downloadText(result.output, 'run.cif')}
              className="flex items-center justify-center gap-2 px-5 py-2 rounded-xl text-sm font-medium
              border border-slate-300 dark:border-slate-600
              text-slate-600 dark:text-slate-300
              hover:bg-slate-50 dark:hover:bg-slate-800/60
              transition-colors mb-4"
              title="Every individual of every generation, for `gdock select`"
            >
              <svg className="w-4 h-4" fill="none" stroke="currentColor" viewBox="0 0 24 24">
                <path strokeLinecap="round" strokeLinejoin="round" strokeWidth={1.5} d="M4 16v1a3 3 0 003 3h10a3 3 0 003-3v-1m-4-4l-4 4m0 0l-4-4m4 4V4" />
              </svg>
              Download run.cif
            </button>
            <button
              onClick={handleSaveJob}
              className="flex items-center justify-center gap-2 px-5 py-2 rounded-xl text-sm font-medium
              border border-slate-300 dark:border-slate-600
              text-slate-600 dark:text-slate-300
              hover:bg-slate-100 dark:hover:bg-slate-700
              transition-colors mb-4"
              title="Save a .gdock snapshot you can reload later"
            >
              <svg className="w-4 h-4" fill="none" stroke="currentColor" viewBox="0 0 24 24">
                <path strokeLinecap="round" strokeLinejoin="round" strokeWidth={1.5} d="M17 21H7a2 2 0 01-2-2V5a2 2 0 012-2h7l5 5v11a2 2 0 01-2 2z" />
                <path strokeLinecap="round" strokeLinejoin="round" strokeWidth={1.5} d="M13 3v4a1 1 0 001 1h4" />
                <path strokeLinecap="round" strokeLinejoin="round" strokeWidth={1.5} d="M9 17h6M9 13h6" />
              </svg>
              Save job
            </button>
          </div>

          {/* Selection controls */}
          <div className="mb-3 flex flex-wrap items-center justify-center gap-x-3 gap-y-2 px-3 py-2 rounded-lg border border-slate-200 dark:border-slate-700 bg-slate-50 dark:bg-slate-800/60">
            <span className="text-xs font-medium text-slate-500 dark:text-slate-400">Select</span>
            <select
              aria-label="Selection criterion"
              value={criterion}
              disabled={selecting}
              onChange={(e) => {
                const value = e.target.value as Criterion;
                setCriterion(value);
                void reselect({ criterion: value });
              }}
              className={selectClass}
            >
              {CRITERIA.map((c) => (
                <option key={c} value={c}>{c === 'rank' ? 'best by term' : 'cluster centres'}</option>
              ))}
            </select>
            {criterion === 'rank' && (
              <select
                aria-label="Ordered by"
                value={orderedBy}
                disabled={selecting}
                onChange={(e) => {
                  const value = e.target.value as Term;
                  setOrderedBy(value);
                  void reselect({ orderedBy: value });
                }}
                className={selectClass}
              >
                {TERMS.map((t) => <option key={t} value={t}>{t}</option>)}
              </select>
            )}
            <select
              aria-label="How many models"
              value={top}
              disabled={selecting}
              onChange={(e) => {
                const value = Number(e.target.value);
                setTop(value);
                void reselect({ top: value });
              }}
              className={selectClass}
            >
              {TOP_CHOICES.map((n) => <option key={n} value={n}>top {n}</option>)}
            </select>
            {selecting && (
              <span className="text-xs text-slate-400 dark:text-slate-500">selecting…</span>
            )}
          </div>

          {selectError && (
            <p className="mb-3 text-center text-xs text-red-600 dark:text-red-400">{selectError}</p>
          )}

          {/* Table info */}
          <div className="mb-3 text-xs text-slate-500 dark:text-slate-400 space-y-1.5 text-center">
            <p>
              {criterion === 'cluster'
                ? 'The decoys are the centre of each FCC cluster, largest cluster first.'
                : `The decoys are the best ${top} by ${orderedBy}, best first.`}{' '}
              A new selection needs no new run, because <span className="font-mono font-medium text-slate-700 dark:text-slate-200">run.cif</span> holds
              every individual of every generation.
            </p>
            <div className="flex flex-wrap justify-center gap-x-4 gap-y-1 mt-2 px-3 py-2 rounded-lg bg-slate-100 dark:bg-slate-800 text-slate-400 dark:text-slate-500">
              <span className="flex items-center gap-1.5">
                <svg className="w-3.5 h-3.5 shrink-0" fill="none" stroke="currentColor" viewBox="0 0 24 24">
                  <path strokeLinecap="round" strokeLinejoin="round" strokeWidth={1.5} d="M15 15l-2 5L9 9l11 4-5 2zm0 0l5 5" />
                </svg>
                Click a row to view the conformation
              </span>
              <span className="flex items-center gap-1.5">
                <svg className="w-3.5 h-3.5 shrink-0" fill="none" stroke="currentColor" viewBox="0 0 24 24">
                  <path strokeLinecap="round" strokeLinejoin="round" strokeWidth={1.5} d="M17 8h2a2 2 0 012 2v6a2 2 0 01-2 2h-2v4l-4-4H9a1.994 1.994 0 01-1.414-.586m0 0L11 14h4a2 2 0 002-2V6a2 2 0 00-2-2H5a2 2 0 00-2 2v6a2 2 0 002 2h2v4l.586-.586z" />
                </svg>
                Pink lines indicate restraint pairs
              </span>
            </div>
          </div>

          {/* Metrics table */}
          <div className="mb-4 rounded-lg border border-slate-200 dark:border-slate-700">
            <table className="w-full text-xs">
              <thead>
                <tr className="bg-slate-50 dark:bg-slate-800/60 border-b border-slate-200 dark:border-slate-700">
                  <th className="w-6 px-2" />
                  <th className="text-left px-3 py-2 font-medium text-slate-500 dark:text-slate-400">Decoy</th>
                  <Th label="Score" tooltip="Overall score used to rank decoys. Lower is better. Weighted sum of all energy terms." />
                  <Th label="VDW" tooltip="Van der Waals energy. Measures steric complementarity between receptor and ligand." />
                  <Th label="Elec" tooltip="Electrostatic energy. Coulombic interactions with distance-dependent dielectric." />
                  <Th label="Desolv" tooltip="Desolvation energy. Penalty for burying polar atoms; reward for burying hydrophobic atoms." />
                  <Th label="AIR" tooltip="Ambiguous Interaction Restraints. Flat-bottom harmonic penalty when restrained residue pairs exceed 7 Å." />
                  <Th label="Cluster" tooltip="Size of the cluster of a cluster centre. Larger clusters indicate how frequently this conformation was found. — if the decoy is not a cluster centre." />
                </tr>
              </thead>
              {result.models.map((m) => {
                const key = m.model;
                const isOpen = expandedRows.has(key);
                return (
                  <tbody key={key} className="divide-y divide-slate-100 dark:divide-slate-800">
                    <tr
                      className={`${m.clusterRank !== null ? 'bg-white dark:bg-slate-900/40' : 'bg-slate-50/50 dark:bg-slate-800/30'} cursor-pointer hover:bg-slate-100 dark:hover:bg-slate-800/60 transition-colors`}
                      onClick={() => toggleRow(key)}
                    >
                      <td className="px-2 py-1.5 text-slate-400 dark:text-slate-500">
                        <svg
                          className={`w-3.5 h-3.5 transition-transform ${isOpen ? 'rotate-180' : ''}`}
                          fill="none" stroke="currentColor" viewBox="0 0 24 24"
                        >
                          <path strokeLinecap="round" strokeLinejoin="round" strokeWidth={2} d="M19 9l-7 7-7-7" />
                        </svg>
                      </td>
                      <td className="px-3 py-1.5 font-mono text-slate-600 dark:text-slate-300">decoy {m.model}</td>
                      <td className="px-3 py-1.5 text-right font-mono tabular-nums text-slate-700 dark:text-slate-200">{m.score.toFixed(2)}</td>
                      <td className="px-3 py-1.5 text-right font-mono tabular-nums text-slate-500 dark:text-slate-400">{m.vdw.toFixed(2)}</td>
                      <td className="px-3 py-1.5 text-right font-mono tabular-nums text-slate-500 dark:text-slate-400">{m.elec.toFixed(2)}</td>
                      <td className="px-3 py-1.5 text-right font-mono tabular-nums text-slate-500 dark:text-slate-400">{m.desolv.toFixed(2)}</td>
                      <td className="px-3 py-1.5 text-right font-mono tabular-nums text-slate-500 dark:text-slate-400">{m.air.toFixed(2)}</td>
                      <td className="px-3 py-1.5 text-right font-mono tabular-nums text-slate-400 dark:text-slate-500">{m.clusterSize ?? '—'}</td>
                    </tr>
                    {isOpen && (
                      <tr>
                        <td colSpan={8} className="p-3 bg-slate-50 dark:bg-slate-800/40 border-t border-slate-200 dark:border-slate-700">
                          <DockResultCard model={m} receptorCif={receptorCif} restraintPairs={pairs} />
                        </td>
                      </tr>
                    )}
                  </tbody>
                );
              })}
            </table>
          </div>

          <button
            onClick={handleReset}
            className="mt-6 w-full flex items-center justify-center gap-2 py-2.5 rounded-xl text-sm font-medium text-slate-600 dark:text-slate-300 border border-slate-300 dark:border-slate-600 hover:bg-slate-100 dark:hover:bg-slate-700 transition-colors"
          >
            <svg className="w-4 h-4" fill="none" stroke="currentColor" viewBox="0 0 24 24">
              <path strokeLinecap="round" strokeLinejoin="round" strokeWidth={1.5}
                d="M16.023 9.348h4.992v-.001M2.985 19.644v-4.992m0 0h4.992m-4.993 0 3.181 3.183a8.25 8.25 0 0 0 13.803-3.7M4.031 9.865a8.25 8.25 0 0 1 13.803-3.7l3.181 3.182m0-4.991v4.99" />
            </svg>
            New job
          </button>
        </>
      )}
    </div>
  );
}
