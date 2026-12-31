// `like this` in a plain string becomes a code span.
export function withCode(text: string) {
  return text.split('`').map((part, i) =>
    i % 2 === 1 ? (
      <code key={i} className="text-sm bg-slate-100 dark:bg-slate-800 px-1.5 py-0.5 rounded">
        {part}
      </code>
    ) : (
      part
    ),
  )
}
