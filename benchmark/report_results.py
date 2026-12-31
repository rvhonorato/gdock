#!/usr/bin/env python3
"""Write the report of one benchmark run: the numbers and the plots.

The JSON holds the numbers of the Benchmark section of the website. The plots
are SVG files of the same numbers: open one in a viewer or a browser to look at
the results, with no website and no server.

Usage: benchmark.py report
  GDOCK_VERSION names the version directory under results/.

Input:  results/<version>/summary.csv and results/<version>/timing.tsv
Output: results/<version>/benchmark.json and results/<version>/plot_*.svg
"""

import json
import statistics
import sys
from collections import Counter
from pathlib import Path

from common import (
    CLASSES,
    LOWEST_CLASS,
    gdock_version,
    log,
    read_csv,
    results_dir,
    start_logging,
)
from plots import plots_of

DATASET = "Protein-Protein Docking Benchmark 5.5"

# The DockQ bands of the plots, from the class limits. Each case falls in one
# band only, and the last band takes everything up to a perfect DockQ.
BAND_NAMES = (LOWEST_CLASS, *(name for name, _ in CLASSES))
BAND_EDGES = (0.0, *(limit for _, limit in CLASSES), 1.01)

# The edges of the run time bands of the plots, in seconds. The last band has
# no upper end.
# The run time plot counts CPU minutes, not wall clock: wall clock depends on
# the machine, so a plot of it goes stale when the next run uses other hardware.

FAST_LIMIT = 20


def percent(part: int, whole: int) -> float:
    """Give one count as a percent of another, to one decimal."""
    return round(100 * part / whole, 1) if whole else 0.0


def quality_of(bands: list[dict], cases: int) -> dict[str, dict[str, float]]:
    """Count the cases of each DockQ class, from the band counts.

    The classes build on each other: a medium case is also acceptable. So each
    class takes the cases of its own band and of every class above it.
    """
    counts = {str(band["label"]): int(band["cases"]) for band in bands}
    names = [name for name, _ in CLASSES]
    quality = {}
    for position, (name, limit) in enumerate(CLASSES):
        counted = sum(counts[above] for above in names[position:])
        quality[name] = {
            "cases": counted,
            "percent": percent(counted, cases),
            "limit": limit,
        }
    return quality


def bands_of(categories: list[str]) -> list[dict[str, float | str | int]]:
    """Count the cases of each DockQ band, for the plot of the classes.

    Step 03 named the class of each case, so the limits are read here only to
    label the bands.
    """
    counts = Counter(categories)
    return [
        {"label": name, "from": low, "to": high, "cases": counts[name]}
        for name, low, high in zip(BAND_NAMES, BAND_EDGES, BAND_EDGES[1:])
    ]


def cpu_minutes_of(cpu_times: list[int]) -> list[float]:
    """Give the CPU time of each case in minutes, from the lowest up.

    The plot of the times draws the whole list as a curve, so it needs every
    case and not a set of bins.
    """
    return sorted(round(value / 60, 2) for value in cpu_times)


def timing_of(timing: list[dict[str, str]]) -> dict[str, object]:
    """Give the run time figures: the medians, the 95th percentile and the bands."""
    times = [int(row["time_s"]) for row in timing]
    if not times:
        return {}
    cpu_times = [int(row["time_s"]) * int(row["nproc"]) for row in timing]
    ordered = sorted(times)
    return {
        "cases": len(times),
        "median_s": round(statistics.median(ordered)),
        "p95_s": ordered[min(len(ordered) - 1, int(0.95 * len(ordered)))],
        "max_s": ordered[-1],
        "median_cpu_s": round(statistics.median(cpu_times)),
        "median_cpu_min": round(statistics.median(cpu_times) / 60, 1),
        "fast_limit_s": FAST_LIMIT,
        "fast_percent": percent(
            sum(1 for value in times if value <= FAST_LIMIT), len(times)
        ),
        "nproc": sorted({int(row["nproc"]) for row in timing}),
        "cpu_minutes": cpu_minutes_of(cpu_times),
    }


def report(version: str, directory: Path) -> dict[str, object]:
    """Build the report of one version from the files of the run and extract steps."""
    summary_file = directory / "summary.csv"
    if not summary_file.is_file():
        sys.exit(f"ERROR: no {summary_file}. Run: benchmark.py extract")
    summary = read_csv(summary_file)
    if not summary:
        sys.exit(f"ERROR: {summary_file} has no case.")

    timing_file = directory / "timing.tsv"
    timing = read_csv(timing_file) if timing_file.is_file() else []
    seconds = {row["complex"]: int(row["time_s"]) for row in timing}
    bands = bands_of([case["category"] for case in summary])
    top1_bands = bands_of([case["top1_category"] for case in summary])

    return {
        "version": version,
        "dataset": DATASET,
        "cases": len(summary),
        "models_per_case": max(int(case["models"]) for case in summary),
        # What one prediction gives: the model with the best score.
        "quality": quality_of(top1_bands, len(summary)),
        # What the five models hold between them.
        "best_of_set_quality": quality_of(bands, len(summary)),
        "dockq_bands": top1_bands,
        "timing": timing_of(timing),
        "converged_early": sum(
            1 for case in summary if case["converged_early"].lower() == "true"
        ),
        "complexes": [
            {
                "complex": case["complex"],
                "top1_dockq": float(case["top1_dockq"]),
                "best_dockq": float(case["best_dockq"]),
                "category": case["top1_category"],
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
    log.info("Best-scoring model of each case:")
    for name, _ in CLASSES:
        quality = data["quality"][name]
        log.info(
            "  %s or better: %d (%.1f%%)",
            name,
            quality["cases"],
            quality["percent"],
        )
    log.info("Best of the %d models of each case:", data["models_per_case"])
    for name, _ in CLASSES:
        quality = data["best_of_set_quality"][name]
        log.info(
            "  %s or better: %d (%.1f%%)",
            name,
            quality["cases"],
            quality["percent"],
        )
    timing = data["timing"]
    if timing:
        # Always with the core count: wall clock alone is not comparable.
        log.info(
            "CPU time: median %d core-seconds (%d cases)",
            timing["median_cpu_s"],
            timing["cases"],
        )
        log.info(
            "  wall clock on %s cores: median %ds, 95th percentile %ds, within %ds %.1f%%",
            timing["nproc"],
            timing["median_s"],
            timing["p95_s"],
            timing["fast_limit_s"],
            timing["fast_percent"],
        )


def main() -> None:
    """Write the report of one version, and print the same figures."""
    start_logging()

    version = gdock_version()
    directory = results_dir(version)
    data = report(version, directory)

    report_json = directory / "benchmark.json"
    report_json.write_text(json.dumps(data, indent=2) + "\n")
    for name, drawing in plots_of(data).items():
        (directory / name).write_text(drawing)

    print_report(data)
    log.info("Wrote %s and the plot_*.svg files", report_json)


if __name__ == "__main__":
    main()
