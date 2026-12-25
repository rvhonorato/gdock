#!/usr/bin/env python3
"""Compare the benchmark of every version that has a report.

The script reads results/<version>/benchmark.json, which step 04 wrote, and
prints one row for each version. It writes the same rows as CSV, so the website
can show the history of the versions.

Usage: 05_compare_versions.py

Input:  results/<version>/benchmark.json
Output: results/comparison.csv
"""

import csv
import json
from pathlib import Path

from common import log, start_logging

RESULTS_DIR = Path("results")

COLUMNS: tuple[str, ...] = (
    "version",
    "cases",
    "acceptable_pct",
    "medium_pct",
    "high_pct",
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
                "acceptable_pct": data["quality"]["acceptable"]["percent"],
                "medium_pct": data["quality"]["medium"]["percent"],
                "high_pct": data["quality"]["high"]["percent"],
                "median_time_s": timing.get("median_s"),
                "median_cpu_s": timing.get("median_cpu_s"),
            }
        )
    return rows


def print_table(rows: list[dict[str, object]]) -> None:
    """Print the rows as a table, with one column for each figure."""
    widths = {
        name: max(len(name), *(len(str(row[name])) for row in rows)) for name in COLUMNS
    }
    log.info("  ".join(name.rjust(widths[name]) for name in COLUMNS))
    for row in rows:
        log.info("  ".join(str(row[name]).rjust(widths[name]) for name in COLUMNS))


def main() -> None:
    """Print the comparison of the versions, and write it as CSV."""
    start_logging()

    rows = read_reports()
    if not rows:
        log.error("No benchmark.json found under %s/. Run 04_report_results.py.", RESULTS_DIR)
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
