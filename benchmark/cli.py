"""The command line that the two pipelines share: <tool> <subcommand>.

The benchmark and the calibration are the same pipeline with other data: both
build the binaries, prepare mmCIF input, call gdock over many inputs, and read
the numbers back. Each one names its steps here, and this module runs them.
"""

import importlib
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

Command = Callable[[], None]


def step(module: str) -> Command:
    """Give the command that runs one step module.

    The module loads only when the step runs, so a missing gemmi or numpy
    stops that step alone and not the whole command line.
    """
    return lambda: importlib.import_module(module).main()


def run_script(name: str, *arguments: str) -> None:
    """Run one shell step of the pipeline, and stop if it fails."""
    done = subprocess.run([str(SCRIPT_DIR / name), *arguments], check=False)
    if done.returncode != 0:
        sys.exit(done.returncode)


def steps(commands: dict[str, Command], *names: str) -> Command:
    """Give one command that runs the named steps, in order."""

    def run_all() -> None:
        for name in names:
            print(f"===== {name} =====", flush=True)
            commands[name]()

    return run_all


def dispatch(tool: str, commands: dict[str, Command], argv: list[str]) -> None:
    """Run the subcommand that the arguments name, or print the usage."""
    if len(argv) != 2 or argv[1] not in commands:
        sys.exit(f"Usage: {tool} <{'|'.join(commands)}>")
    commands[argv[1]]()
