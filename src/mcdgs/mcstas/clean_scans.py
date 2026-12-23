"""Delete the scans of the workspace, after listing them and asking.

A scan keeps the events of every value, so the scans take most of the disk, though McStas makes one
again in minutes. ``pixi run clean-scans [INSTRUMENT ...]`` runs
``python -m mcdgs.mcstas.clean_scans``. It lists

- the scans, each with its size, the time it took to simulate and its run folder;
- the folders that runs which failed or were stopped left behind
  (:meth:`.Workspace.leftover_folders`);

and deletes them only if the answer is ``y``. The other runs stay, among them the beams the scans
start from, as do the figures and tables made from the scans. An instrument is skipped while McStas
runs in its workspace.

A diagnostics page needs its scan to be drawn again: run it with ``--simulate``.
"""

import argparse
import shutil
from collections.abc import Sequence
from pathlib import Path

from mcdgs.mcstas.runs import Run
from mcdgs.mcstas.workspace import Workspace


def find_scans(workspace: Workspace) -> list[Run]:
    """Return the finished scans of the workspace of an instrument, the newest first."""
    return [run for run in workspace.list_runs() if run.variable is not None]


def folder_size(folder: Path) -> float:
    """Return the size of all files in a folder, in GB."""
    return sum(path.lstat().st_size for path in folder.rglob("*") if not path.is_dir()) / 1e9


def delete(workspace: Workspace, scans: Sequence[Run], leftovers: Sequence[Path]) -> list[Path]:
    """Delete scans and leftover folders of the workspace of an instrument.

    Parameters
    ----------
    workspace:
        The workspace of the instrument.
    scans:
        The scans to delete. One simulated again since it was found is left as it is.
    leftovers:
        The leftover folders to delete, if they still are.

    Returns
    -------
    :
        The deleted folders.

    Raises
    ------
    BlockingIOError
        If McStas is running in the workspace, before anything is deleted.
    """
    with workspace.lock(wait=False):
        folders = [run.folder for run in find_scans(workspace) if run in scans]
        folders += [folder for folder in workspace.leftover_folders() if folder in leftovers]
        for folder in folders:
            shutil.rmtree(folder)
    return folders


def main(argv: Sequence[str] | None = None, root: Path | None = None) -> None:
    """List the scans and the leftover folders, ask, and delete them if the answer is ``y``.

    Parameters
    ----------
    argv:
        The names of the instruments, in any case, such as ``trex``: all of them if none. If
        ``None``, those of the command line.
    root:
        The root of the workspace. If ``None``, that of :meth:`.Workspace.find`.
    """
    top = Workspace.find(root)
    names = {path.parent.name.lower(): path.parent.name for path in top.root.glob("*/runs")}
    parser = argparse.ArgumentParser(prog="clean-scans", description=(__doc__ or "").split("\n")[0])
    parser.add_argument("instruments", nargs="*", type=str.lower, metavar="INSTRUMENT")
    chosen = parser.parse_args(argv).instruments or sorted(names)
    if unknown := sorted(set(chosen) - set(names)):
        parser.error(f"no runs of {', '.join(unknown)} in {top.root}, only of {sorted(names)}")

    found: list[tuple[Workspace, list[Run], list[Path]]] = []
    total, count = 0.0, 0
    for name in dict.fromkeys(chosen):  # each once
        workspace = top.for_instrument(names[name])
        try:
            with workspace.lock(
                wait=False
            ):  # without a run going on, an unfinished one is left over
                scans, leftovers = find_scans(workspace), workspace.leftover_folders()
        except BlockingIOError:
            print(f"Skipped {workspace.root}: McStas is running there")
            continue
        found.append((workspace, scans, leftovers))
        for folder, what in [
            *((run.folder, f"scan, took {str(run.duration).split('.')[0]}") for run in scans),
            *((folder, "left by a failed or stopped run") for folder in leftovers),
        ]:
            size = folder_size(folder)
            total, count = total + size, count + 1
            print(f"{size:8.1f} GB  {folder}  ({what})")
    if not count:
        print("Nothing to delete")
        return
    try:
        answer = input(f"Delete these {count} folders, {total:.1f} GB? [y/N] ")
    except EOFError:  # no one to answer
        answer = ""
    if answer.strip().lower() not in ("y", "yes"):
        print("Nothing deleted")
        return
    for workspace, scans, leftovers in found:
        try:
            for folder in delete(workspace, scans, leftovers):
                print(f"Deleted {folder}")
        except BlockingIOError:
            print(f"Skipped {workspace.root}: McStas is running there")


if __name__ == "__main__":
    main()
