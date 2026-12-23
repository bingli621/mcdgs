"""Remake the files of the documentation, from the diagnostics of each page.

``pixi run docs-diagnostics [INSTRUMENT ...]`` runs ``python -m mcdgs.diagnostics.docs``: every
module of the :data:`~mcdgs.diagnostics.trex.PAGES` of T-Rex, then of CSPEC and LET, or of the
instruments named, in that order, as
``python -m <module> --out <results>/docs/<folder>``, in the results folder of the workspace of the
instrument. Of the files it writes there, those a page of the documentation shows are copied to
``docs/instruments/<instrument>/figures/<folder>`` (:func:`copy_shown`); the others stay in the
results. Each module runs in a process of its own, and the first that fails stops the rest, since
one may read the files of another. Run it from the root of the repository, then commit what it
changes.

Most pages run McStas each time. Those that run it in two parts, split at the sample, only reduce
the runs already in the workspace; ``--simulate`` passes ``--simulate`` to every page, so they
run McStas first, as on an empty workspace: ``pixi run docs-diagnostics --simulate``. Their
beams at the sample are made once and shared (:mod:`.diagnostics.sample_beams`).
"""

import argparse
import shutil
import subprocess
import sys
from collections.abc import Sequence
from pathlib import Path
from types import ModuleType

import mcdgs.diagnostics.cspec as cspec_diagnostics
import mcdgs.diagnostics.let as let_diagnostics
import mcdgs.diagnostics.trex as trex_diagnostics
from mcdgs.instruments import CSPEC, LET, TRex
from mcdgs.mcstas import Workspace

INSTRUMENTS: dict[str, ModuleType] = {
    "trex": trex_diagnostics,
    "cspec": cspec_diagnostics,
    "let": let_diagnostics,
}
WORKFOLDERS = {"trex": TRex.name, "cspec": CSPEC.name, "let": LET.name}  # in the workspace
DOCS = Path("docs/instruments")  # from the root of the repository


def results_folder(instrument: str, folder: str) -> Path:
    """Return the folder in the workspace that a page writes all its files to.

    Parameters
    ----------
    instrument:
        A key of :data:`INSTRUMENTS`.
    folder:
        The folder of the page, as its ``PAGES`` give it.
    """
    return Workspace.find(instrument=WORKFOLDERS[instrument]).results_folder / "docs" / folder


def is_shown(name: str, folder: str, pages: str) -> bool:
    """Return whether the documentation shows a file: it has the path of it in ``figures``.

    Parameters
    ----------
    name:
        The name of the file.
    folder:
        The folder of the page that writes it.
    pages:
        The text of the pages of the documentation.

    Examples
    --------
    >>> is_shown("a.png", "source", "![The source](figures/source/a.png)")
    True
    >>> is_shown("b.png", "source", "![The source](figures/source/a.png)")
    False
    """
    return f"figures/{folder}/{name}" in pages


def pages_text(docs: Path) -> str:
    """Return the text of every Markdown page in a folder, one after the other."""
    return "\n".join(path.read_text() for path in sorted(docs.rglob("*.md")))


def copy_shown(files: Sequence[Path], target: Path, pages: str) -> list[Path]:
    """Copy the files that the documentation shows to its figures.

    Parameters
    ----------
    files:
        The files a page wrote.
    target:
        ``docs/instruments/<instrument>/figures/<folder>``, created if it is not there.
    pages:
        The text of the pages, from :func:`pages_text`.

    Returns
    -------
    :
        The copies.
    """
    target.mkdir(parents=True, exist_ok=True)
    shown = [file for file in files if is_shown(file.name, target.name, pages)]
    return [Path(shutil.copyfile(file, target / file.name)) for file in shown]


def _times(folder: Path) -> dict[Path, int]:
    """Return when each file in a folder was last written, in ns; none if there is no folder."""
    return {file: file.stat().st_mtime_ns for file in folder.glob("*") if file.is_file()}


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
            str(results_folder(instrument, folder)),
            *(["--simulate"] if simulate else []),
        ]
        for instrument in instruments
        for module, folder in INSTRUMENTS[instrument].PAGES
    ]


def main(argv: Sequence[str] | None = None) -> int:
    """Run the diagnostics of the pages, copy what the pages show, and stop at the first failure.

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
    pages = pages_text(DOCS.parent)
    targets = [
        DOCS / instrument / "figures" / folder
        for instrument in instruments
        for _, folder in INSTRUMENTS[instrument].PAGES
    ]
    for command, target in zip(commands(instruments, args.simulate), targets, strict=True):
        results = Path(command[4])
        before = _times(results)
        print(f"$ python -m {' '.join(command[2:])}", flush=True)
        returncode = subprocess.run(command, check=False).returncode
        if returncode != 0:
            print(f"failed: {command[2]}, with exit code {returncode}", file=sys.stderr)
            return returncode
        # what this run wrote, not what an earlier one left there
        written = [file for file, time in _times(results).items() if before.get(file) != time]
        copies = copy_shown(written, target, pages)
        print(f"Copied {len(copies)} of {len(written)} files to {target}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
