#!/usr/bin/env python3
"""Collect the metrics of one benchmark run into results.csv and summary.csv.

gdock 3 keeps the metrics in the mmCIF files, so the script reads them with
DuckDB and its "mmcif" community extension. In models.cif of each case,
_gdock_model names the selected models, _gdock_individual holds their metrics,
and _gdock_run holds the settings of the run.

Usage: 03_extract_results.py
  GDOCK_VERSION names the version directory under results/.

Output:
  results/<version>/results.csv: one row for each model of each case.
  results/<version>/summary.csv: one row for each case, with its best DockQ.
"""

import csv
import os
import shutil
import subprocess
import sys
from pathlib import Path

from common import gdock_version, log, start_logging

# The columns of results.csv
COLUMNS = (
    "complex",
    "model",
    "kind",
    "score",
    "vdw",
    "elec",
    "desolv",
    "air",
    "clash",
    "dockq",
    "irmsd",
    "rmsd",
    "fnat",
    "generations_run",
    "converged_early",
)

# The DockQ classes of CAPRI
CLASSES = (("acceptable", 0.23), ("medium", 0.49), ("high", 0.80))


def run_sql(sql: str) -> None:
    """Run one SQL script with the DuckDB command line, or stop."""
    if shutil.which("duckdb") is None:
        sys.exit("ERROR: duckdb is not on PATH. See https://duckdb.org/docs/installation")

    # DuckDB writes an agent report when it runs under an agent, so take the
    # variables that switch that on out of the environment.
    agent_variables = ("AI_AGENT", "CLAUDECODE")
    environment = {k: v for k, v in os.environ.items() if k not in agent_variables}
    done = subprocess.run(
        ["duckdb", "-c", sql],
        capture_output=True,
        text=True,
        check=False,
        env=environment,
    )
    if done.returncode != 0:
        sys.exit(f"ERROR: the DuckDB query failed:\n{done.stderr.strip()}")


def scan(models: list[Path], category: str) -> str:
    """Give the SQL that reads one category from the models file of each case.

    One scan takes all the cases at once. The custom _gdock_* categories need
    column_source := 'files', and every value of them arrives as text. The scan
    adds the filename column only for two files or more, so with one case the
    query names the file itself.
    """
    files = ", ".join(f"'{path}'" for path in models)
    source = f"mmcif_scan([{files}], '{category}', column_source := 'files')"
    if len(models) == 1:
        return f"SELECT *, '{models[0]}' AS filename FROM {source}"
    return f"SELECT * FROM {source}"


def read_query(models: list[Path]) -> str:
    """Give the SQL that joins the models, their metrics and the run settings."""
    values = ", ".join(
        f"CAST(i.{term} AS DOUBLE) AS {term}"
        for term in (
            "score",
            "vdw",
            "elec",
            "desolv",
            "air",
            "clash",
            "dockq",
            "irmsd",
            "rmsd",
            "fnat",
        )
    )
    return f"""
LOAD mmcif;
CREATE VIEW model AS {scan(models, "gdock_model")};
CREATE VIEW individual AS {scan(models, "gdock_individual")};
CREATE VIEW run AS {scan(models, "gdock_run")};
CREATE VIEW results AS
  SELECT regexp_extract(m.filename, '([^/]+)/models\\.cif', 1) AS complex,
         'model_' || m.model_num AS model,
         m.kind AS kind,
         {values},
         CAST(r.generations_run AS BIGINT) AS generations_run,
         r.converged_early AS converged_early
  FROM model m
  JOIN individual i
    ON i.filename = m.filename
   AND i.generation = m.generation
   AND i.individual = m.individual
  JOIN run r ON r.filename = m.filename;
"""


def write_query(results_dir: Path) -> str:
    """Give the SQL that writes the two output files from the results view."""
    category = " ".join(
        f"WHEN max(dockq) >= {limit} THEN '{name}'" for name, limit in reversed(CLASSES)
    )
    return f"""
COPY (SELECT {", ".join(COLUMNS)} FROM results
      ORDER BY complex, CAST(regexp_extract(model, '[0-9]+') AS BIGINT))
  TO '{results_dir}/results.csv' (HEADER, DELIMITER ',');
COPY (
  SELECT complex,
         count(*) AS models,
         max(dockq) AS best_dockq,
         CASE {category} ELSE 'none' END AS category,
         any_value(generations_run) AS generations_run,
         any_value(converged_early) AS converged_early
  FROM results GROUP BY complex ORDER BY complex
) TO '{results_dir}/summary.csv' (HEADER, DELIMITER ',');
"""


def report(summary: Path) -> None:
    """Log how many cases of each DockQ class the version reached."""
    with summary.open() as rows:
        cases = list(csv.DictReader(rows))
    if not cases:
        return
    log.info("Cases: %d", len(cases))
    for name, limit in CLASSES:
        # The classes build on each other: a medium case is also acceptable.
        reached = sum(1 for case in cases if float(case["best_dockq"]) >= limit)
        log.info(
            "  %s or better: %d (%.1f%%)", name, reached, 100 * reached / len(cases)
        )


def main() -> None:
    """Collect the metrics of one version into results.csv and summary.csv."""
    start_logging()

    version = gdock_version()
    results_dir = Path("results") / version
    models = sorted(results_dir.glob("*/models.cif.gz"))
    if not models:
        sys.exit(f"ERROR: no models.cif.gz under {results_dir}/. Run step 02 first.")

    log.info("Cases found: %d", len(models))
    run_sql(read_query(models) + write_query(results_dir))

    summary = results_dir / "summary.csv"
    log.info("Wrote %s and %s", results_dir / "results.csv", summary)
    report(summary)


if __name__ == "__main__":
    main()
