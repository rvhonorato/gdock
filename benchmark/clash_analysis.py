#!/usr/bin/env python3
"""Show what the weights of the grid do to the clashes of the best decoy.

A weight set that ranks the near-native decoy well can still put a decoy full
of clashes at the top. This step reads the table of the grid step and shows
that trade: the correlation of each weight with the clashes, the mean clashes
per value of w_vdw and w_desolv, the weight sets with the fewest clashes, and
the best top 50 at each clash level.

Usage: GDOCK_VERSION=v3.0.0-rc.2 calibrate.py clash

Reads results/<version>/grid_search_results.tsv and writes nothing: the output
goes to the terminal.
"""

import sys
from pathlib import Path

from common import gdock_version, log, results_dir, start_logging

try:
    import numpy as np
except ImportError:
    sys.exit("ERROR: the numpy module is missing. Run: pip install numpy")

CLASH = "mean_top1_clash"

# The columns of the grid table that every part of the output shows.
SHOWN = ("top50", "top10", "top1")

# The width of one clash band of the last table.
BAND = 0.5


def read_table(path: Path) -> dict[str, np.ndarray]:
    """Read the table of the grid step, one array per column."""
    if not path.is_file():
        sys.exit(f"ERROR: no {path}. Run: calibrate.py grid")
    names = path.open().readline().rstrip("\n").split("\t")
    values = np.loadtxt(path, delimiter="\t", skiprows=1)
    if CLASH not in names:
        sys.exit(f"ERROR: {path} has no {CLASH} column. Run: calibrate.py grid")
    return dict(zip(names, values.T))


def correlations(table: dict[str, np.ndarray]) -> None:
    """Show how each weight moves with the clashes of the best decoy."""
    log.info("=== CORRELATION WITH %s ===", CLASH)
    for name in [name for name in table if name.startswith("w_")]:
        log.info("  %-10s %+.3f", name, np.corrcoef(table[name], table[CLASH])[0, 1])


def by_weight(table: dict[str, np.ndarray], weight: str) -> None:
    """Show the mean clashes and success rates for each value of one weight."""
    log.info("=== %s BY %s ===", CLASH.upper(), weight)
    log.info("  %-8s %-8s %s", weight, "clashes", "  ".join(SHOWN))
    for value in np.unique(table[weight]):
        rows = table[weight] == value
        rates = "  ".join(f"{table[name][rows].mean():5.1f}" for name in SHOWN)
        log.info("  %-8.3f %-8.1f %s", value, table[CLASH][rows].mean(), rates)


def lowest_clash(table: dict[str, np.ndarray], count: int = 10) -> None:
    """Show the weight sets with the fewest clashes at the top of the list."""
    log.info("=== THE %d WEIGHT SETS WITH THE FEWEST CLASHES ===", count)
    weights = [name for name in table if name.startswith("w_")]
    order = np.lexsort((-table["top50"], table[CLASH]))[:count]
    log.info("  %s  clashes  %s", "  ".join(weights), "  ".join(SHOWN))
    for row in order:
        values = "  ".join(f"{table[name][row]:{len(name)}.3f}" for name in weights)
        rates = "  ".join(f"{table[name][row]:5.1f}" for name in SHOWN)
        log.info("  %s  %7.1f  %s", values, table[CLASH][row], rates)


def frontier(table: dict[str, np.ndarray]) -> None:
    """Show the best top 50 at each clash level: the trade, band by band."""
    log.info("=== THE BEST top50 AT EACH CLASH LEVEL ===")
    weights = [name for name in table if name.startswith("w_")]
    log.info("  %-14s %-7s %s", "clashes", "top50", "  ".join(weights))
    edges = np.arange(
        np.floor(table[CLASH].min()), np.ceil(table[CLASH].max()) + BAND, BAND
    )
    for low in edges[:-1]:
        band = (table[CLASH] >= low) & (table[CLASH] < low + BAND)
        if not band.any():
            continue
        row = np.flatnonzero(band)[table["top50"][band].argmax()]
        values = "  ".join(f"{table[name][row]:{len(name)}.3f}" for name in weights)
        log.info(
            "  %5.1f to %-5.1f %-7.1f %s", low, low + BAND, table["top50"][row], values
        )


def main() -> None:
    """Show the clash analysis of one grid search."""
    start_logging()
    directory = results_dir(gdock_version())
    table = read_table(directory / "grid_search_results.tsv")
    log.info("%d weight sets", len(table[CLASH]))

    correlations(table)
    by_weight(table, "w_vdw")
    by_weight(table, "w_desolv")
    lowest_clash(table)
    frontier(table)

    best = int(table["top50"].argmax())
    log.info("=== SUMMARY ===")
    log.info(
        "  Clashes: %.1f to %.1f, mean %.1f",
        table[CLASH].min(),
        table[CLASH].max(),
        table[CLASH].mean(),
    )
    log.info(
        "  The highest top50 is %.1f%%, with %.1f clashes",
        table["top50"][best],
        table[CLASH][best],
    )


if __name__ == "__main__":
    main()
