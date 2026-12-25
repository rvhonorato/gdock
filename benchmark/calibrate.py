#!/usr/bin/env python3
"""The calibration of the gdock energy weights, on the dockground decoy set.

Usage: calibrate.py <subcommand>

  prepare   download the decoy set and convert it to mmCIF
  score     score every decoy with the weights at 1
  grid      search the weights that rank the near-native decoy first
  clash     show what the weights of the grid do to the clashes
  all       prepare, score, grid and clash

Every step but prepare needs GDOCK_VERSION. The calibration uses one binary,
because it writes one set of weights.
"""

import sys

from cli import dispatch, step, steps

COMMANDS = {
    "prepare": step("prepare_decoys"),
    "score": step("score_decoys"),
    "grid": step("grid_search"),
    "clash": step("clash_analysis"),
}
COMMANDS["all"] = steps(COMMANDS, "prepare", "score", "grid", "clash")


if __name__ == "__main__":
    dispatch("calibrate.py", COMMANDS, sys.argv)
