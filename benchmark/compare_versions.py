#!/usr/bin/env python3
"""Compare the benchmark of every version that has a report.

The script reads results/<version>/benchmark.json, which the report step wrote, and
prints one row for each version. It writes the same rows as CSV, so the website
can show the history of the versions.

Usage: benchmark.py compare

Input:  results/<version>/benchmark.json
Output: results/comparison.csv
"""

import csv
import json

from common import CLASSES, RESULTS_DIR, log, start_logging

# One percent column for each CAPRI class, in the order of the classes
QUALITY_COLUMNS = tuple(f"{name}_pct" for name, _ in CLASSES)
COLUMNS: tuple[str, ...] = (
    "version",
    "cases",
    *QUALITY_COLUMNS,
    "median_time_s",
    "median_cpu_s",
)


def read_reports() -> list[dict[str, object]]:
    """Read the report of every version, in the order of the directory name."""
    rows = []
    for path in sorted(RESULTS_DIR.glob("*/benchmark.json")):
        data = json.loads(path.read_text())
        timing = data.get("timing") or {}
        rows.append(
            {
                "version": data["version"],
                "cases": data["cases"],
                **dict(
                    zip(
                        QUALITY_COLUMNS,
                        (data["quality"][name]["percent"] for name, _ in CLASSES),
                    )
                ),
                "median_time_s": timing.get("median_s"),
                "median_cpu_s": timing.get("median_cpu_s"),
            }
        )
    return rows


def print_table(rows: list[dict[str, object]]) -> None:
    """Print the rows as a table, with one column for each figure."""
    text = [[str(row[name]) for name in COLUMNS] for row in rows]
    widths = [
        max(len(name), *(len(line[index]) for line in text))
        for index, name in enumerate(COLUMNS)
    ]
    log.info("  ".join(name.rjust(width) for name, width in zip(COLUMNS, widths)))
    for line in text:
        log.info("  ".join(value.rjust(width) for value, width in zip(line, widths)))


def main() -> None:
    """Print the comparison of the versions, and write it as CSV."""
    start_logging()

    rows = read_reports()
    if not rows:
        log.error(
            "No benchmark.json found under %s/. Run: benchmark.py report",
            RESULTS_DIR,
        )
        return

    print_table(rows)

    output = RESULTS_DIR / "comparison.csv"
    with output.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    log.info("\nWrote %s", output)


if __name__ == "__main__":
    main()
