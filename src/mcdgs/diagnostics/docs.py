"""Remake the files of the documentation, from the diagnostics of each page.

``pixi run docs-diagnostics [INSTRUMENT ...]`` runs ``python -m mcdgs.diagnostics.docs``: every
module of the :data:`~mcdgs.diagnostics.trex.PAGES` of T-Rex, then of CSPEC and LET, or of the
instruments named, in that order, as
``python -m <module> --out docs/instruments/<instrument>/figures/<folder>``. Each runs in a
process of its own, and the first that fails stops the rest, since one may read the files of
another. Run it from the root of the repository, then commit what it changes.

Most pages run McStas each time. Those that run it in two parts, split at the sample, only reduce
the runs already in the workspace; ``--simulate`` passes ``--simulate`` to every page, so they
run McStas first, as on an empty workspace: ``pixi run docs-diagnostics --simulate``. Their
beams at the sample are made once and shared (:mod:`.diagnostics.sample_beams`).
"""

import argparse
import subprocess
import sys
from collections.abc import Sequence
from pathlib import Path
from types import ModuleType

import mcdgs.diagnostics.cspec as cspec_diagnostics
import mcdgs.diagnostics.let as let_diagnostics
import mcdgs.diagnostics.trex as trex_diagnostics

INSTRUMENTS: dict[str, ModuleType] = {
    "trex": trex_diagnostics,
    "cspec": cspec_diagnostics,
    "let": let_diagnostics,
}
DOCS = Path("docs/instruments")  # from the root of the repository


def commands(instruments: Sequence[str], simulate: bool = False) -> list[list[str]]:
    """Return the command line of each page of the instruments, in the order they run.

    Parameters
    ----------
    instruments:
        The keys of :data:`INSTRUMENTS`, in the order to run them.
    simulate:
        True adds ``--simulate``, so every page runs McStas.

    Returns
    -------
    :
        One ``python -m <module> --out <folder> [--simulate]`` per page, with the Python of this
        process.
    """
    return [
        [
            sys.executable,
            "-m",
            f"{INSTRUMENTS[instrument].__name__}.{module}",
            "--out",
            str(DOCS / instrument / "figures" / folder),
            *(["--simulate"] if simulate else []),
        ]
        for instrument in instruments
        for module, folder in INSTRUMENTS[instrument].PAGES
    ]


def main(argv: Sequence[str] | None = None) -> int:
    """Run the diagnostics of the pages, and stop at the first that fails.

    Parameters
    ----------
    argv:
        The arguments: the instruments, all of them if none, and ``--simulate``. If ``None``,
        those of the command line.

    Returns
    -------
    :
        The exit code: 0, or that of the module that failed.
    """
    first_line = (__doc__ or "").strip().splitlines()[0]
    parser = argparse.ArgumentParser(description=first_line)
    parser.add_argument(
        "instruments",
        nargs="*",
        choices=list(INSTRUMENTS),
        metavar="INSTRUMENT",
        help=f"one of {', '.join(INSTRUMENTS)}; all of them if none is given",
    )
    parser.add_argument(
        "--simulate",
        action="store_true",
        help="run McStas in every page, also in those that otherwise only reduce earlier runs",
    )
    args = parser.parse_args(argv)
    instruments = args.instruments or list(INSTRUMENTS)
    for command in commands(instruments, args.simulate):
        print(f"$ python -m {' '.join(command[2:])}", flush=True)
        returncode = subprocess.run(command, check=False).returncode
        if returncode != 0:
            print(f"failed: {command[2]}, with exit code {returncode}", file=sys.stderr)
            return returncode
    return 0


if __name__ == "__main__":
    sys.exit(main())
