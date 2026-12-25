#!/usr/bin/env python3
"""Write the report of one benchmark run: the numbers and the plots.

The JSON holds the numbers that the website shows in its Benchmark section, so
the same file feeds the terminal report and the page. The plots are SVG files
of the same numbers: open one in a viewer or a browser to look at the results,
with no website and no server.

Usage: 04_report_results.py
  GDOCK_VERSION names the version directory under results/.

Input:  results/<version>/summary.csv and results/<version>/timing.tsv
Output: results/<version>/benchmark.json and results/<version>/plot_*.svg
"""

import csv
import json
import statistics
import sys
from pathlib import Path

from common import gdock_version, log, start_logging
from plots import plots_of

DATASET = "Protein-Protein Docking Benchmark 5.5"

# The DockQ classes of CAPRI. Each one holds the cases above its limit.
CLASSES = (("acceptable", 0.23), ("medium", 0.49), ("high", 0.80))

# The DockQ bands of the plots. Each case falls in one band only.
BANDS = (
    ("incorrect", 0.0, 0.23),
    ("acceptable", 0.23, 0.49),
    ("medium", 0.49, 0.80),
    ("high", 0.80, 1.01),
)

# The run time bands of the plots, in seconds. The last one has no upper end.
TIME_BANDS = (10, 20, 30, 60, 120, 300)

FAST_LIMIT = 20


def read_csv(path: Path) -> list[dict[str, str]]:
    """Read one CSV or TSV file into a list of rows."""
    delimiter = "\t" if path.suffix == ".tsv" else ","
    with path.open() as rows:
        return list(csv.DictReader(rows, delimiter=delimiter))


def percent(part: int, whole: int) -> float:
    """Give one count as a percent of another, to one decimal."""
    return round(100 * part / whole, 1) if whole else 0.0


def quality_of(dockq: list[float]) -> dict[str, dict[str, float]]:
    """Count the cases of each DockQ class."""
    return {
        name: {
            "cases": sum(1 for value in dockq if value >= limit),
            "percent": percent(sum(1 for value in dockq if value >= limit), len(dockq)),
            "limit": limit,
        }
        for name, limit in CLASSES
    }


def bands_of(dockq: list[float]) -> list[dict[str, float | str | int]]:
    """Put each case in one DockQ band, for the plot of the classes."""
    return [
        {
            "label": name,
            "from": low,
            "to": high,
            "cases": sum(1 for value in dockq if low <= value < high),
        }
        for name, low, high in BANDS
    ]


def histogram_of(times: list[int]) -> list[dict[str, str | int]]:
    """Count the cases of each run time band, for the plot of the times."""
    bars: list[dict[str, str | int]] = []
    low = 0
    for high in TIME_BANDS:
        bars.append(
            {
                "label": f"{low}-{high}s",
                "cases": sum(1 for value in times if low <= value < high),
            }
        )
        low = high
    bars.append(
        {
            "label": f">{low}s",
            "cases": sum(1 for value in times if value >= low),
        }
    )
    return bars


def timing_of(timing: list[dict[str, str]]) -> dict[str, object]:
    """Give the run time figures: the medians, the 95th percentile and the bands."""
    times = [int(row["time_s"]) for row in timing]
    if not times:
        return {}
    cpu_times = [int(row["time_s"]) * int(row["nproc"]) for row in timing]
    ordered = sorted(times)
    return {
        "cases": len(times),
        "median_s": round(statistics.median(times)),
        "p95_s": ordered[min(len(ordered) - 1, int(0.95 * len(ordered)))],
        "max_s": ordered[-1],
        "median_cpu_s": round(statistics.median(cpu_times)),
        "fast_limit_s": FAST_LIMIT,
        "fast_percent": percent(
            sum(1 for value in times if value <= FAST_LIMIT), len(times)
        ),
        "nproc": sorted({int(row["nproc"]) for row in timing}),
        "histogram": histogram_of(times),
    }


def report(version: str, results_dir: Path) -> dict[str, object]:
    """Build the report of one version from the files of step 03 and step 02."""
    summary_file = results_dir / "summary.csv"
    if not summary_file.is_file():
        sys.exit(f"ERROR: no {summary_file}. Run 03_extract_results.py first.")
    summary = read_csv(summary_file)
    if not summary:
        sys.exit(f"ERROR: {summary_file} has no case.")

    timing_file = results_dir / "timing.tsv"
    timing = read_csv(timing_file) if timing_file.is_file() else []
    seconds = {row["complex"]: int(row["time_s"]) for row in timing}
    dockq = [float(case["best_dockq"]) for case in summary]

    return {
        "version": version,
        "dataset": DATASET,
        "cases": len(summary),
        "models_per_case": max(int(case["models"]) for case in summary),
        "quality": quality_of(dockq),
        "dockq_bands": bands_of(dockq),
        "timing": timing_of(timing),
        "converged_early": sum(
            1 for case in summary if case["converged_early"] == "yes"
        ),
        "complexes": [
            {
                "complex": case["complex"],
                "best_dockq": float(case["best_dockq"]),
                "category": case["category"],
                "generations_run": int(case["generations_run"]),
                "time_s": seconds.get(case["complex"]),
            }
            for case in summary
        ],
    }


def print_report(data: dict) -> None:
    """Print the figures of the report, one line each."""
    log.info("gdock %s on %s", data["version"], data["dataset"])
    log.info("Cases: %d", data["cases"])
    for name, _ in CLASSES:
        quality = data["quality"][name]
        log.info(
            "  %s or better: %d (%.1f%%)",
            name,
            quality["cases"],
            quality["percent"],
        )
    timing = data["timing"]
    if timing:
        log.info(
            "Time: median %ds, 95th percentile %ds, within %ds %.1f%%",
            timing["median_s"],
            timing["p95_s"],
            timing["fast_limit_s"],
            timing["fast_percent"],
        )
        log.info(
            "  median CPU time: %ds on %s processors",
            timing["median_cpu_s"],
            timing["nproc"],
        )


def main() -> None:
    """Write the report of one version, and print the same figures."""
    start_logging()

    version = gdock_version()
    results_dir = Path("results") / version
    data = report(version, results_dir)

    report_json = results_dir / "benchmark.json"
    report_json.write_text(json.dumps(data, indent=2) + "\n")
    for name, drawing in plots_of(data).items():
        (results_dir / name).write_text(drawing)

    print_report(data)
    log.info("Wrote %s and the plot_*.svg files", report_json)


if __name__ == "__main__":
    main()
