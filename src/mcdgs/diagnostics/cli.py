"""The command line of the diagnostics modules, and the files they write.

Each module with a ``main`` runs as ``python -m <module> [--out FOLDER] [--simulate]``
(:func:`parse_args`, :func:`parse_out`). Without ``--out``, its files go into a folder of its own in the results
folder of the workspace of its instrument (:func:`output_folder`), apart from the McStas runs
they are made from. A module that runs McStas in its ``main`` but, run as a module, only reduces
the runs already there, runs ``main`` with ``--simulate`` (:func:`run_page`); the others take the
option and run as they always do.
:func:`save_figure` and :func:`save_text` write a file and say where, and
:func:`markdown_table` lays out the tables the documentation includes.
"""

import argparse
from collections.abc import Callable, Iterable, Sequence
from pathlib import Path
from typing import NamedTuple

import matplotlib.pyplot as plt
from matplotlib.figure import Figure

from mcdgs.mcstas import Workspace


class CommandLine(NamedTuple):
    """The arguments of a diagnostics module, as :func:`parse_args` reads them."""

    out: Path | None
    """The folder of the files, from ``--out``, or ``None``."""
    simulate: bool
    """Whether ``--simulate`` was given: run McStas, not only reduce the runs already there."""


def parse_args(description: str | None, argv: Sequence[str] | None = None) -> CommandLine:
    """Read ``--out`` and ``--simulate`` from the command line.

    Parameters
    ----------
    description:
        What the module does, for ``--help``: its docstring.
    argv:
        The arguments. If ``None``, those of the command line.

    Returns
    -------
    :
        The folder given with ``--out``, or ``None``, and whether ``--simulate`` was given.
    """
    first_line = description.strip().splitlines()[0] if description else None
    parser = argparse.ArgumentParser(description=first_line)
    parser.add_argument("--out", type=Path, help="folder to write the files to")
    parser.add_argument(
        "--simulate",
        action="store_true",
        help="run McStas too, where the module would only reduce the runs already there",
    )
    args = parser.parse_args(argv)
    return CommandLine(args.out, args.simulate)


def parse_out(description: str | None, argv: Sequence[str] | None = None) -> Path | None:
    """Read ``--out`` from the command line, as :func:`parse_args`, which also takes ``--simulate``.

    Parameters
    ----------
    description:
        What the module does, for ``--help``: its docstring.
    argv:
        The arguments. If ``None``, those of the command line.

    Returns
    -------
    :
        The folder given with ``--out``, or ``None``.
    """
    return parse_args(description, argv).out


def run_page(
    description: str | None,
    analyze: Callable[..., list[Path]],
    main: Callable[..., list[Path]],
    argv: Sequence[str] | None = None,
) -> list[Path]:
    """Run a page whose McStas runs are reduced again without McStas, unless ``--simulate``.

    Parameters
    ----------
    description:
        What the module does, for ``--help``: its docstring.
    analyze:
        Reduces the runs already there. It takes the folder of the files as ``out``.
    main:
        Runs McStas, then reduces the runs, for ``--simulate``. It takes ``out`` too.
    argv:
        The arguments. If ``None``, those of the command line.

    Returns
    -------
    :
        The files written.
    """
    args = parse_args(description, argv)
    return main(out=args.out) if args.simulate else analyze(out=args.out)


def output_folder(out: Path | None, name: str, workfolder: str) -> Path:
    """Return the folder to write to, created with its parents.

    Parameters
    ----------
    out:
        The folder given with ``--out``, or ``None``.
    name:
        The name of the folder to use without ``out``, in the results folder of the workspace
        of the instrument: that of the module, e.g. ``"trex_choppers"``.
    workfolder:
        The workfolder of the instrument, its model's name, e.g. ``TRex.name``.

    Returns
    -------
    :
        ``out``, or without it ``name`` in the results folder of the workspace of the
        instrument, :meth:`.Workspace.find`.
    """
    workspace = Workspace.find(instrument=workfolder)
    folder = workspace.result_folder(name) if out is None else out
    folder.mkdir(parents=True, exist_ok=True)
    return folder


def save_figure(fig: Figure, path: Path, dpi: int = 150) -> Path:
    """Save a figure, close it and say where it went.

    Parameters
    ----------
    fig:
        The figure.
    path:
        The file, whose extension gives the format.
    dpi:
        Its resolution, in dots per inch.

    Returns
    -------
    :
        ``path``.
    """
    fig.savefig(path, dpi=dpi)
    plt.close(fig)
    print(f"Saved {path}")
    return path


def save_text(text: str, path: Path) -> Path:
    """Write a text file and say where it went.

    Parameters
    ----------
    text:
        The text.
    path:
        The file, overwritten if it exists.

    Returns
    -------
    :
        ``path``.
    """
    path.write_text(text)
    print(f"Saved {path}")
    return path


def markdown_table(header: Sequence[str], rows: Iterable[Sequence[object]]) -> str:
    """Return a Markdown table, each value as it is formatted.

    A ``-`` in a value becomes a minus sign, ``−``, as in the documentation, and an empty value
    an empty cell.

    Parameters
    ----------
    header:
        The name of each column.
    rows:
        The values of each row, one per column, already formatted, such as ``f"{x:.3f} ms"``.

    Returns
    -------
    :
        The table, one line per row, ending in a newline.

    Examples
    --------
    >>> print(markdown_table(["Chopper", "Frequency"], [["`ps2`", "-189 Hz"]]), end="")
    | Chopper | Frequency |
    | ------- | --------- |
    | `ps2` | −189 Hz |
    """
    lines = [header, ["-" * len(name) for name in header]]
    lines += [[str(value).replace("-", "\u2212") for value in row] for row in rows]
    return "".join("|" + "|".join(f" {v} " if v else " " for v in line) + "|\n" for line in lines)
