import { loadStructure, type Structure } from "../../../hooks/useGdockWasm";
import { readStructureFile } from "./utils";

interface Props {
  label: "Receptor" | "Ligand";
  structure: Structure | null;
  onChange: (structure: Structure | null) => void;
  onError: (message: string) => void;
}

/** An mmCIF upload card, gzipped or not. A file with several chains also gets a chain picker. */
export function StructureUpload({ label, structure, onChange, onError }: Props) {
  async function handleFile(file: File | null) {
    if (!file) { onChange(null); return; }
    try {
      onChange(await loadStructure(file.name, await readStructureFile(file)));
    } catch (e) {
      onChange(null);
      onError(String(e));
    }
  }

  const name = structure?.name;

  return (
    <div className="flex flex-col gap-2">
      <label
        className={`
          group relative flex flex-col items-center justify-center gap-2
          rounded-xl border-2 border-dashed px-4 py-4 cursor-pointer
          transition-colors
          ${name
            ? "border-emerald-500 bg-emerald-500/5 dark:bg-emerald-500/10"
            : "border-slate-300 dark:border-slate-600 hover:border-accent-400 dark:hover:border-accent-400 bg-white dark:bg-slate-900/40"
          }
        `}
      >
        <input
          type="file"
          accept=".cif,.cif.gz,.gz"
          aria-label={`${label} file`}
          className="absolute inset-0 opacity-0 cursor-pointer"
          onChange={(e) => handleFile(e.target.files?.[0] ?? null)}
        />
        {name ? (
          <>
            <svg className="w-5 h-7 text-emerald-500" fill="none" stroke="currentColor" viewBox="0 0 24 24">
              <path strokeLinecap="round" strokeLinejoin="round" strokeWidth={1.5}
                d="M9 12l2 2 4-4m6 2a9 9 0 11-18 0 9 9 0 0118 0z" />
            </svg>
            <span className="text-sm font-medium text-emerald-600 dark:text-emerald-400">{label}</span>
            <span className="text-xs text-slate-500 dark:text-slate-400 truncate max-w-full px-2">{name}</span>
          </>
        ) : (
          <>
            <svg className="w-7 h-7 text-slate-400 group-hover:text-accent-400 transition-colors" fill="none" stroke="currentColor" viewBox="0 0 24 24">
              <path strokeLinecap="round" strokeLinejoin="round" strokeWidth={1.5}
                d="M3 16.5v2.25A2.25 2.25 0 005.25 21h13.5A2.25 2.25 0 0021 18.75V16.5m-13.5-9L12 3m0 0l4.5 4.5M12 3v13.5" />
            </svg>
            <span className="text-sm font-medium text-slate-600 dark:text-slate-300 group-hover:text-accent-500 transition-colors">{label}</span>
            <span className="text-xs text-slate-400 dark:text-slate-500">.cif or .cif.gz file</span>
          </>
        )}
      </label>

      {structure && structure.chains.length > 1 && (
        <select
          aria-label={`${label} chain`}
          value={structure.chain ?? ''}
          onChange={(e) => onChange({ ...structure, chain: e.target.value || null })}
          className="rounded-lg border border-slate-300 dark:border-slate-600 bg-white dark:bg-slate-900/40 px-3 py-2 text-sm text-slate-800 dark:text-slate-200 focus:outline-none focus:ring-2 focus:ring-accent-400"
        >
          <option value="">Chain</option>
          {structure.chains.map((c) => <option key={c} value={c}>Chain {c}</option>)}
        </select>
      )}
    </div>
  );
}
