#!/usr/bin/env python3
"""The benchmark of gdock on Benchmark 5.5: docking, metrics and a report.

Usage: benchmark.py <subcommand>

  build        build one binary of each version, in binary/
  prepare      download Benchmark 5.5 and convert it to mmCIF
  restraints   write the restraints of each case, from the reference complex
  run          dock every case, and select its models
  extract      read the metrics of the run files into results.csv
  report       write benchmark.json and the plots of one version
  compare      put the versions of results/ in one table
  archive      pack the results of every version in one file
  restore      unpack that file again
  all          prepare, restraints, run, extract and report

Every step but build, prepare, restraints and compare needs GDOCK_VERSION.
"""

import sys

from cli import dispatch, run_script, step, steps

COMMANDS = {
    "build": lambda: run_script("build_binaries.sh"),
    "prepare": step("download_bm5"),
    "restraints": step("restraints"),
    "run": step("run_cases"),
    "extract": step("extract_results"),
    "report": step("report_results"),
    "compare": step("compare_versions"),
    "archive": lambda: run_script("archive_results.sh", "compress"),
    "restore": lambda: run_script("archive_results.sh", "decompress"),
}
COMMANDS["all"] = steps(
    COMMANDS, "prepare", "restraints", "run", "extract", "report"
)


if __name__ == "__main__":
    dispatch("benchmark.py", COMMANDS, sys.argv)
