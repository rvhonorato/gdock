#!/usr/bin/env python3
"""Collect the metrics of one benchmark run into results.csv and summary.csv.

gdock 3 keeps the metrics in the mmCIF files, so the script reads them with
DuckDB and its "mmcif" community extension, which the query installs itself. In models.cif of each case,
_gdock_model names the selected models, _gdock_individual holds their metrics,
and _gdock_run holds the settings of the run.

Usage: benchmark.py extract
  GDOCK_VERSION names the version directory under results/.

Output:
  results/<version>/results.csv: one row for each model of each case.
  results/<version>/summary.csv: one row for each case, with the DockQ of its
    best-scoring model and of its best model.
"""

import shutil
import subprocess
import sys
from pathlib import Path

from common import (
    CLASSES,
    LOWEST_CLASS,
    gdock_version,
    log,
    results_dir,
    start_logging,
)

# The energy terms and the metrics of one model, as _gdock_individual holds them
TERMS = (
    "score",
    "vdw",
    "desolv",
    "air",
    "dockq",
    "irmsd",
    "rmsd",
    "fnat",
)

def run_sql(sql: str) -> None:
    """Run one SQL script with the DuckDB command line, or stop."""
    if shutil.which("duckdb") is None:
        sys.exit(
            "ERROR: duckdb is not on PATH. See https://duckdb.org/docs/installation"
        )

    done = subprocess.run(
        ["duckdb", "-c", sql], capture_output=True, text=True, check=False
    )
    if done.returncode != 0:
        sys.exit(f"ERROR: the DuckDB query failed:\n{done.stderr.strip()}")


def scan(models: list[Path], category: str) -> str:
    """Give the SQL that reads one category from the models file of each case.

    The custom _gdock_* categories need column_source := 'files', and every
    value of them arrives as text. Python knows the case of each file, so each
    scan carries the case name and no query has to read it back from the path.
    """
    parts = [
        f"SELECT '{path.parent.name}' AS complex, * FROM "
        f"mmcif_scan('{path}', '{category}', column_source := 'files')"
        for path in models
    ]
    return "\n  UNION ALL BY NAME\n  ".join(parts)


def read_query(models: list[Path]) -> str:
    """Give the SQL that joins the models, their metrics and the run settings.

    The column order of the results table is the column order of results.csv.
    """
    values = ", ".join(f"CAST(i.{term} AS DOUBLE) AS {term}" for term in TERMS)
    return f"""
-- INSTALL is a no-op once the extension is there, so this works offline after
-- the first run, and a new machine needs no manual step.
INSTALL mmcif FROM community;
LOAD mmcif;
CREATE TABLE model AS {scan(models, "gdock_model")};
CREATE TABLE individual AS {scan(models, "gdock_individual")};
CREATE TABLE run AS {scan(models, "gdock_run")};
CREATE TABLE results AS
  SELECT m.complex AS complex,
         'model_' || m.model_num AS model,
         m.kind AS kind,
         {values},
         CAST(r.generations_run AS BIGINT) AS generations_run,
         r.converged_early = 'yes' AS converged_early
  FROM model m
  JOIN individual i
    ON i.complex = m.complex
   AND i.generation = m.generation
   AND i.individual = m.individual
  JOIN run r ON r.complex = m.complex;
"""


def class_of(column: str) -> str:
    """Give the SQL that names the DockQ class of one column."""
    limits = " ".join(
        f"WHEN {column} >= {limit} THEN \'{name}\'" for name, limit in reversed(CLASSES)
    )
    return f"CASE {limits} ELSE \'{LOWEST_CLASS}\' END"


def write_query(directory: Path) -> str:
    """Give the SQL that writes the two output files from the results view."""
    return f"""
COPY (SELECT * FROM results
      ORDER BY complex, CAST(regexp_extract(model, '[0-9]+') AS BIGINT))
  TO '{directory}/results.csv' (HEADER, DELIMITER ',');
COPY (
  SELECT complex, models, best_dockq, top1_dockq,
         {class_of("best_dockq")} AS category,
         {class_of("top1_dockq")} AS top1_category,
         generations_run, converged_early
  FROM (
    SELECT complex,
           count(*) AS models,
           max(dockq) AS best_dockq,
           -- The model the user reads first: the best score, not the best DockQ.
           arg_min(dockq, score) AS top1_dockq,
           any_value(generations_run) AS generations_run,
           any_value(converged_early) AS converged_early
    FROM results GROUP BY complex
  ) ORDER BY complex
) TO '{directory}/summary.csv' (HEADER, DELIMITER ',');
"""


def main() -> None:
    """Collect the metrics of one version into results.csv and summary.csv."""
    start_logging()

    version = gdock_version()
    directory = results_dir(version)
    models = sorted(directory.glob("*/models.cif.gz"))
    if not models:
        sys.exit(f"ERROR: no models.cif.gz under {directory}/. Run: benchmark.py run")

    log.info("Cases found: %d", len(models))
    run_sql(read_query(models) + write_query(directory))

    log.info("Wrote %s and %s", directory / "results.csv", directory / "summary.csv")


if __name__ == "__main__":
    main()
