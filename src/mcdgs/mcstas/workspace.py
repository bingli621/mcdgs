"""The folders that mcdgs writes into.

A :class:`Workspace` is one folder, its ``root``, with a folder for each kind of file. Each
instrument has a workspace of its own, in its workfolder (``Simulation.workfolder``) of the
workspace found (:meth:`Workspace.find`, :meth:`Workspace.for_instrument`)::

    mcdgs_workspace/                     the workspace found
        TRex/                            root of the workspace of T-Rex, its workfolder
            builds/<instrument name>/    the .instr and .c files and the compiled instrument
            inputs/                      files the runs read, such as the S(q, w) of a sample
            runs/<run name>/             what McStas wrote in one run
            results/<name>/              figures, tables and other files made from the runs
        CSPEC/
            ...

It gives the paths, and looks after what is in them:

- :meth:`Workspace.new_run_folder` picks the folder a run writes into until it finishes, when it
  takes the place of an earlier run of its name (:meth:`.Run.finish`). By default the folder is
  named after the start time and what the run does, e.g. ``20261022-143005_scan_omega``.
- :meth:`Workspace.lock` lets one program at a time run McStas in the workspace of an instrument.
- :meth:`Workspace.list_runs` and :meth:`Workspace.latest_run` find the finished runs, by their
  records (:class:`.Run`).
- :meth:`Workspace.clean_runs` removes older runs, not those given a name, and
  :meth:`Workspace.clean_builds` the builds. :mod:`.clean_scans` removes the scans, the largest runs.

Nothing here knows McStas or an instrument, and no folder is created before something is written
into it.
"""

import fcntl
import os
import re
import shutil
import warnings
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

from mcdgs.mcstas.runs import REPLACED, RUN_FILE, UNFINISHED, Run, RunType, unfinished_folder

ROOT_VARIABLE = "MCDGS_WORKSPACE"  # the environment variable naming the root
ROOT_NAME = "mcdgs_workspace"  # the root next to the repo, without the variable
LOCK_FILE = ".lock"  # in the root, locked while McStas runs there
TIME_NAME = re.compile(r"\d{8}-\d{6}_")  # how the name of a run that was given none starts
PACKAGE = Path(__file__).resolve().parents[1]  # src/mcdgs in a clone of the repo


def _repo(package: Path = PACKAGE) -> Path | None:
    """Return the clone of the repo ``package`` runs from, or ``None`` if it is installed.

    In a clone the package is ``src/mcdgs``, with the ``pyproject.toml`` of the repo above
    ``src``. An installed package sits in the ``site-packages`` of its Python.
    """
    repo = package.parents[1]
    return repo if package.parent.name == "src" and (repo / "pyproject.toml").is_file() else None


def _default_root() -> Path:
    """Return the root without the variable: next to the repo, else in the current folder.

    Warns if the repo holds a workspace of its own, where the root was before, as it is not
    used.
    """
    repo = _repo()
    if repo is None:
        return Path.cwd() / ROOT_NAME
    root, old = repo.parent / ROOT_NAME, repo / ROOT_NAME
    if old.is_dir():
        warnings.warn(
            f"the workspace is {root}, and {old} is not used: move its runs there, or set "
            f"{ROOT_VARIABLE} to it",
            stacklevel=3,
        )
    return root


def _check_name(folder_name: object) -> None:
    """Check that ``folder_name`` is a plain folder name.

    A plain name has letters, digits, ``.``, ``_`` and ``-``, and starts with a letter or digit.
    A run replaces an earlier one of its name, so a name like ``..``, ``/home`` or ``a/b`` must
    never get through: it would remove a folder outside the runs folder.

    Raises
    ------
    ValueError
        If ``folder_name`` is not a string or not a plain folder name.
    """
    safe = isinstance(folder_name, str) and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", folder_name)
    if not safe:
        raise ValueError(
            f"folder_name {folder_name!r}: one folder name of letters, digits, '.', '_' and '-'"
        )


def _new_name(runs_folder: Path, label: str) -> str:
    """Return a new run folder name, not yet taken in ``runs_folder``.

    The name is the local time now and ``label``, e.g. ``20261022-143005_scan_omega``. A run
    started in the same second as an earlier one gets ``-2``, ``-3``, ... appended, so it never
    overwrites the earlier run.
    """
    name = unique = f"{datetime.now().astimezone():%Y%m%d-%H%M%S}_{label}"
    n = 1
    while any(
        path.exists() for path in (runs_folder / unique, runs_folder / (UNFINISHED + unique))
    ):
        n += 1
        unique = f"{name}-{n}"
    return unique


@dataclass(frozen=True)
class Workspace:
    """The folders of the builds, the runs and the results, in one root folder.

    Parameters
    ----------
    root:
        The folder that holds them.
    """

    root: Path

    def __post_init__(self) -> None:
        object.__setattr__(self, "root", Path(self.root))

    @classmethod
    def find(cls, root: str | Path | None = None, instrument: str | None = None) -> "Workspace":
        """Return the workspace to use.

        Parameters
        ----------
        root:
            Its root folder. If ``None``, the folder the environment variable
            ``MCDGS_WORKSPACE`` names, else ``mcdgs_workspace`` next to the clone of the repo
            mcdgs runs from, wherever Python runs. If mcdgs is installed without its repo, it is
            in the current folder.
        instrument:
            The workfolder of an instrument, e.g. ``"TRex"``: the workspace of that instrument
            in it, as :meth:`for_instrument` gives it. If ``None``, the workspace itself.

        Returns
        -------
        :
            The workspace. Its root is fixed here, so a later change of the current folder
            does not move it.
        """
        if root is None:
            root = os.environ.get(ROOT_VARIABLE) or _default_root()
        workspace = cls(Path(root).expanduser())
        return workspace if instrument is None else workspace.for_instrument(instrument)

    def for_instrument(self, workfolder: str) -> "Workspace":
        """Return the workspace of one instrument, a folder of this one.

        Each instrument has its own builds, runs and results, apart from those of the others.

        Parameters
        ----------
        workfolder:
            The workfolder of the instrument, its ``Simulation.workfolder``, e.g. ``"TRex"``.

        Returns
        -------
        :
            The workspace with the root ``root/<workfolder>``.
        """
        _check_name(workfolder)
        return Workspace(self.root / workfolder)

    @contextmanager
    def lock(self, wait: bool = True) -> Iterator[None]:
        """Hold the workspace, so that no other program runs McStas in it at the same time.

        Two runs may write the same files: the build of an instrument, a beam they share or a run
        of the same name. So every run of a :class:`.Simulation` holds the lock from its build
        until it has finished, and the next one waits. A run uses all the cores anyway. The
        system releases the lock when the program ends, even if it is stopped. It is not
        reentrant: do not start a run while holding it.

        Parameters
        ----------
        wait:
            True waits for a program that holds the lock, and says so. False raises.

        Raises
        ------
        BlockingIOError
            If another program holds the lock, without ``wait``.
        """
        self.root.mkdir(parents=True, exist_ok=True)
        with (self.root / LOCK_FILE).open("w") as file:  # closing it releases the lock
            try:
                fcntl.flock(file, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                if not wait:
                    raise
                print(f"Waiting for another run in {self.root} to finish", flush=True)
                fcntl.flock(file, fcntl.LOCK_EX)
            yield

    @property
    def builds_folder(self) -> Path:
        """The folder of the builds, ``root/builds``."""
        return self.root / "builds"

    @property
    def inputs_folder(self) -> Path:
        """The folder of the files the runs read, such as S(q, w) tables, ``root/inputs``."""
        return self.root / "inputs"

    @property
    def runs_folder(self) -> Path:
        """The folder of the runs, ``root/runs``."""
        return self.root / "runs"

    @property
    def results_folder(self) -> Path:
        """The folder of the results, ``root/results``."""
        return self.root / "results"

    def build_folder(self, instrument_name: str) -> Path:
        """Return the folder of the McStas-generated files of an instrument.

        This is McStasScript's ``input_path``, where mcrun runs, and holds the .instr, .c and
        compiled binary. Each instrument name has its own folder, so two instruments do not
        overwrite each other.

        Parameters
        ----------
        instrument_name:
            The name of the instrument.

        Returns
        -------
        :
            ``builds_folder/<instrument name>``.
        """
        return self.builds_folder / instrument_name

    def run_folder(self, run_name: str) -> Path:
        """Return the folder of a run.

        Parameters
        ----------
        run_name:
            The name of the run folder.

        Returns
        -------
        :
            ``runs_folder/<run name>``.
        """
        return self.runs_folder / run_name

    def result_folder(self, name: str) -> Path:
        """Return a folder for files made from the runs, such as figures and tables.

        Parameters
        ----------
        name:
            The name of the folder, e.g. that of the diagnostic that writes it.

        Returns
        -------
        :
            ``results_folder/<name>``.
        """
        return self.results_folder / name

    def new_run_folder(self, folder_name: str | None, label: str) -> Path:
        """Return the folder a run writes into until it finishes, and clear the way for it.

        It is the :func:`.unfinished_folder` of the run: :meth:`.Run.finish` moves it to
        ``runs_folder/<folder name>``. An earlier run there stays until then, so a run that fails
        does not lose it.

        The run folder itself is not created, since McStas refuses to write into an existing
        folder. ``runs_folder`` is created with its parents, since McStas does not create them.

        Parameters
        ----------
        folder_name:
            Name of the run folder. The run replaces an earlier one of that name once it has
            finished. If ``None``, a new name from the time now and ``label`` is used, so
            each run keeps its own output.
        label:
            What the run does, for the new name, e.g. ``"run"``, ``"scan_omega"``,
            ``"run_to_arm"``.

        Returns
        -------
        :
            ``runs_folder/_unfinished_<folder name>``.

        Raises
        ------
        ValueError
            If ``folder_name`` is not a plain folder name of letters, digits, ``.``, ``_`` and
            ``-``.
        """
        if folder_name is None:
            folder_name = _new_name(self.runs_folder, label)
        _check_name(folder_name)
        path = unfinished_folder(self.run_folder(folder_name))
        shutil.rmtree(path, ignore_errors=True)
        self.runs_folder.mkdir(parents=True, exist_ok=True)
        return path

    def list_runs(self) -> list[Run]:
        """List the finished runs, newest first.

        A run is finished when its folder has a ``run.json``. Any other folder is left out: an
        unfinished run, or something else in ``runs_folder``.

        Returns
        -------
        :
            The runs, by the time they started, the newest first. Empty if there is no
            ``runs_folder``.
        """
        if not self.runs_folder.is_dir():
            return []
        runs = [
            Run.load(d)
            for d in self.runs_folder.iterdir()
            if (d / RUN_FILE).is_file() and not d.name.startswith("_")  # still being moved
        ]
        return sorted(runs, key=lambda run: run.started, reverse=True)

    def leftover_folders(self) -> list[Path]:
        """List the folders that runs which failed or were stopped left in ``runs_folder``.

        They are the unfinished folders, and an earlier run that was not removed after a new one
        had taken its place. A run going on has an unfinished folder too: hold the :meth:`lock`
        to tell them apart.

        Returns
        -------
        :
            The folders, by name. Empty if there is no ``runs_folder``.
        """
        if not self.runs_folder.is_dir():
            return []
        return sorted(
            path
            for path in self.runs_folder.iterdir()
            if path.name.startswith(UNFINISHED)
            # without the new run, the earlier one is the only one left
            or (
                path.name.startswith(REPLACED)
                and self.run_folder(path.name.removeprefix(REPLACED)).is_dir()
            )
        )

    def latest_run(self, run_type: RunType | None = None, instrument: str | None = None) -> Run:
        """Return the newest finished run of a type and of an instrument.

        Parameters
        ----------
        run_type:
            What the run did. If ``None``, any type.
        instrument:
            The name of the instrument. If ``None``, any instrument.

        Returns
        -------
        :
            The run.

        Raises
        ------
        FileNotFoundError
            If no finished run matches.
        """
        for run in self.list_runs():
            if run_type in (None, run.run_type) and instrument in (None, run.instrument):
                return run
        wanted = [
            f"{what} {value}"
            for what, value in (("type", run_type), ("instrument", instrument))
            if value is not None
        ]
        of = f" of {' and '.join(wanted)}" if wanted else ""
        raise FileNotFoundError(f"no finished run{of} in {self.runs_folder}")

    def clean_runs(
        self, keep: int = 5, run_type: RunType | None = None, named: bool = False
    ) -> list[Path]:
        """Remove all but the newest finished runs, of those named by their start time.

        A run that was given a ``folder_name`` is left as it is, and does not count, unless
        ``named``: the diagnostics read theirs again by name.

        Only a finished run is ever removed: a folder without a ``run.json``, an unfinished run
        or anything else in ``runs_folder``, is left as it is.

        Parameters
        ----------
        keep:
            Number of newest runs to keep.
        run_type:
            The type of the runs to clean: the newest ``keep`` of that type are kept, its older
            ones removed, and the runs of every other type left as they are. If ``None``, the
            runs of all types are cleaned together, but a ``run_to_arm`` is never removed: its
            beam file is the expensive simulation every run from the arm starts from, and
            its ``mccode.h5`` has the incident monitor that normalizes them. It still counts
            toward ``keep``, so fewer other runs may be kept. Clean those with
            ``run_type=RunType.RUN_TO_ARM``.
        named:
            True cleans the runs that were given a name too, together with the others.

        Returns
        -------
        :
            The removed folders, the newest first.
        """
        runs = [run for run in self.list_runs() if named or TIME_NAME.match(run.name)]
        if run_type is None:
            old = [run for run in runs[keep:] if run.run_type is not RunType.RUN_TO_ARM]
        else:
            old = [run for run in runs if run.run_type is run_type][keep:]
        if old:
            with self.lock():  # a run may be reading its beam from one of them
                for run in old:
                    shutil.rmtree(run.folder)
        return [run.folder for run in old]

    def clean_builds(self) -> list[Path]:
        """Remove the build folder of every instrument.

        Nothing is lost: every run builds its instrument anew.

        Returns
        -------
        :
            The removed folders. Empty if there is no ``builds_folder``.
        """
        if not self.builds_folder.is_dir():
            return []
        with self.lock():  # no run is using them
            builds = sorted(path for path in self.builds_folder.iterdir() if path.is_dir())
            for build in builds:
                shutil.rmtree(build)
        return builds
