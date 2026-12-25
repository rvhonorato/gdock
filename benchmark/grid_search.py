#!/usr/bin/env python3
"""Search the energy weights that rank the near-native decoy first.

Decoy 1 of each dockground ensemble is the near-native one. The search scores
every decoy again with each weight set of the grid, and counts how often decoy
1 lands in the top 1, 5, 10, 20 and 50. The best weight set is the one with the
highest top 50, and the other counts break a tie.

The search is one matrix product per complex: the terms of the decoys, times
the weight sets. That takes seconds for the whole grid, so it needs no cluster.

Usage: GDOCK_VERSION=v3.0.0-rc.2 calibrate.py grid

Reads results/<version>/raw_energies.tsv, and writes grid_search_results.tsv
and optimized_weights.json beside it. The clash step reads that table.
"""

import json
import sys
from pathlib import Path

from common import gdock_version, log, read_csv, results_dir, start_logging

try:
    import numpy as np
except ImportError:
    sys.exit("ERROR: the numpy module is missing. Run: pip install numpy")

# The terms that the search weighs. The AIR term is not one of them: the
# calibration scores without restraints, so its AIR energy is zero.
TERMS = ("vdw", "elec", "desolv", "clash")

# The grid of each weight. The region comes from the earlier searches: a low
# vdw weight, a small elec weight, and a high desolv weight.
GRID = {
    # Rounded, because a step of 0.05 gives values like 0.24000000000000002.
    "vdw": np.round(np.arange(0.1, 1.5001, 0.05), 3),
    "elec": np.round(np.arange(0.01, 0.3001, 0.01), 3),
    "desolv": np.round(np.arange(1.0, 4.0001, 0.1), 3),
    "clash": np.array([0, 0.1, 0.25, 0.5, 1, 2, 3, 5]),
}

# The places of the near-native decoy that the report counts.
TOPS = (1, 5, 10, 20, 50)


def read_energies(table: Path) -> list[tuple[str, np.ndarray, int]]:
    """Give the terms of each complex, and the row of its near-native decoy."""
    if not table.is_file():
        sys.exit(f"ERROR: no {table}. Run: calibrate.py score")
    rows = read_csv(table)
    complexes = []
    for name in dict.fromkeys(row["complex"] for row in rows):
        ensemble = [row for row in rows if row["complex"] == name]
        terms = np.array(
            [[float(row[term]) for term in TERMS] for row in ensemble],
            dtype=np.float64,
        )
        models = [int(row["model"]) for row in ensemble]
        complexes.append((name, terms, models.index(min(models))))
    return complexes


def weight_sets() -> np.ndarray:
    """Give the weight sets of the grid, one column each."""
    mesh = np.meshgrid(*GRID.values(), indexing="ij")
    return np.vstack([values.ravel() for values in mesh])


def search(
    complexes: list[tuple[str, np.ndarray, int]], weights: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Give, for each complex and weight set, the rank of the near-native decoy
    and the clash count of the decoy that scores best.

    A decoy that scores the same as the near-native one does not push it down,
    so a tie gives the near-native decoy the better rank. The clash count says
    what the weights accept at the top of the list: weights that rank well but
    pick a decoy full of clashes are a bad trade.
    """
    shape = (len(complexes), weights.shape[1])
    ranks = np.empty(shape, dtype=np.int32)
    clashes = np.empty(shape, dtype=np.float64)
    clash_column = TERMS.index("clash")
    for row, (_, terms, native) in enumerate(complexes):
        scores = terms @ weights
        ranks[row] = 1 + (scores < scores[native]).sum(axis=0)
        clashes[row] = terms[scores.argmin(axis=0), clash_column]
    return ranks, clashes


def report(best: dict[str, float], tops: dict[int, float]) -> None:
    """Write the best weight set to the terminal."""
    log.info("=== BEST RESULT ===")
    for term in TERMS:
        log.info("  w_%-7s = %.3f", term, best[f"w_{term}"])
    for top in TOPS:
        log.info("  Top%-3d        %.2f%%", top, tops[top])
    log.info("  Mean rank:    %.1f", best["mean_rank"])
    log.info("  Median rank:  %.1f", best["median_rank"])
    log.info("  Mean clashes of the best decoy: %.1f", best["mean_top1_clash"])


def write_table(path: Path, weights: np.ndarray, columns: dict, order) -> None:
    """Write every weight set and its counts, the best one first."""
    table = np.column_stack([weights.T, *columns.values()])[order]
    header = "\t".join([*(f"w_{term}" for term in TERMS), *columns])
    np.savetxt(
        path, table, fmt="%.6g", delimiter="\t", header=header, comments=""
    )


def main() -> None:
    """Search the grid, and write the best weights of the dataset."""
    start_logging()
    directory = results_dir(gdock_version())
    complexes = read_energies(directory / "raw_energies.tsv")
    weights = weight_sets()
    log.info("%d complexes, %d weight sets", len(complexes), weights.shape[1])

    ranks, clashes = search(complexes, weights)
    columns = {f"top{top}": 100 * (ranks <= top).mean(axis=0) for top in TOPS}
    columns["mean_rank"] = ranks.mean(axis=0)
    columns["median_rank"] = np.median(ranks, axis=0)
    columns["mean_top1_clash"] = clashes.mean(axis=0)

    # The highest top 50 wins. A tie goes to the higher top 20, then top 10,
    # then top 5, and last to the lower mean rank.
    order = np.lexsort(
        (
            columns["mean_rank"],
            -columns["top5"],
            -columns["top10"],
            -columns["top20"],
            -columns["top50"],
        )
    )
    first = order[0]
    best = {
        f"w_{term}": float(weights[number, first])
        for number, term in enumerate(TERMS)
    }
    best["mean_rank"] = float(columns["mean_rank"][first])
    best["median_rank"] = float(columns["median_rank"][first])
    best["mean_top1_clash"] = float(columns["mean_top1_clash"][first])
    tops = {top: float(columns[f"top{top}"][first]) for top in TOPS}
    report(best, tops)

    write_table(directory / "grid_search_results.tsv", weights, columns, order)
    weights_file = directory / "optimized_weights.json"
    weights_file.write_text(
        json.dumps(
            {
                **{f"w_{term}": best[f"w_{term}"] for term in TERMS},
                # The calibration never weighs the AIR term, so it stays at 1.
                "w_air": 1.0,
                "performance": {
                    **{f"top{top}_percent": tops[top] for top in TOPS},
                    "mean_rank": best["mean_rank"],
                    "median_rank": best["median_rank"],
                    "mean_top1_clash": best["mean_top1_clash"],
                },
                "method": "grid_search",
                "n_complexes": len(complexes),
                "n_combinations_tested": int(weights.shape[1]),
            },
            indent=2,
        )
        + "\n"
    )
    log.info("Done! Best weights: %s", weights_file)


if __name__ == "__main__":
    main()
