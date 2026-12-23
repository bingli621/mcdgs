"""The runs of a :class:`.Simulation`: their records.

Each run writes into its own folder in the runs folder (:attr:`.Workspace.runs_folder`).

A :class:`Run` says what one run did: which instrument, with which :class:`RunType` and which
values of the instrument parameters, and when it started and finished. It is saved as
``run.json`` in the run folder once McStas has finished (:meth:`Run.finish`), so a folder with
a ``run.json`` is a finished run, and it is read back from there, also in a later session and
without the instrument.

- :func:`recorded_instr_params` gives the instrument parameters of a run as its record keeps
  them.
- :func:`monitor_file` gives the file a run is normalized by.

While it runs, a run writes into an unfinished folder beside its own (:func:`unfinished_folder`),
which :meth:`Run.finish` puts in place of an earlier run of its name. So a run that fails leaves
the earlier one as it was, and its own files, with ``mcrun.log``, in the unfinished folder.

The :class:`.Workspace` picks the folder of a new run, finds the finished runs and removes older
ones.

Nothing here knows McStas, an :class:`.Instrument` or a :class:`.Workspace`: what a run did is
read from its record, never from the name of its folder.
"""

import json
import shutil
from collections.abc import Iterable, Mapping
from dataclasses import asdict, dataclass, fields, replace
from datetime import datetime, timedelta
from enum import StrEnum
from numbers import Real
from pathlib import Path

from mcdgs.core import InstrParam

RUN_FILE = "run.json"  # the record of a run, in its folder
DATA_FILE = "mccode.h5"  # the McStas NeXus file of a run
BEAM_FILE = "beam.mcpl.gz"  # the beam a run to an arm dumps
UNFINISHED = "_unfinished_"  # before the name of a run that has not finished; no run is named so
REPLACED = "_replaced_"  # before that of an earlier run, while the new one takes its place
OPTIONAL_FIELDS = {"mcstas_version"}  # of a record: those that older records lack


class OutdatedRunError(RuntimeError):
    """A run did not simulate what its instrument is now: see :meth:`.Simulation.current_run`."""


def unfinished_folder(folder: Path) -> Path:
    """Return the folder that a run writes into until it finishes, beside its own.

    Examples
    --------
    >>> unfinished_folder(Path("runs/scan")).as_posix()
    'runs/_unfinished_scan'
    """
    return folder.with_name(UNFINISHED + folder.name)


class RunType(StrEnum):
    """What a run does: the method of :class:`.Simulation` that made it.

    ``DIAGNOSE`` is a run of :meth:`.McStasScriptDiagnostics.run`, ``ANALYSIS`` one of
    :meth:`.McStasScriptDiagnostics.run_analysis`.
    """

    RUN = "run"
    DIAGNOSE = "diagnose"
    ANALYSIS = "analysis"
    SCAN = "scan"
    RUN_TO_ARM = "run_to_arm"
    RUN_FROM_ARM = "run_from_arm"
    SCAN_FROM_ARM = "scan_from_arm"


@dataclass(frozen=True)
class Run:
    """One finished run and what it simulated.

    Parameters
    ----------
    folder:
        The run folder. It is where the record was found, and is not saved in it, so a run
        folder can be moved or renamed.
    instrument:
        The name of the instrument.
    run_type:
        What the run did.
    started:
        When the run started, with its time zone.
    instr_params:
        The value of every instrument parameter in the run, by McStas name. Of a scan, the
        ``variable`` is left out: its values are in ``values``.
    finished:
        When McStas finished, with its time zone. ``None`` while the run has not finished.
    ncount:
        The number of neutrons, of a scan per value. ``None`` from an arm, where it is the
        number in the beam file.
    seed:
        The random seed given. ``None`` if McStas picked one.
    variable:
        The instrument parameter of a scan, else ``None``.
    values:
        The values of ``variable``, in the order of the entries of the file, else ``None``.
    variable_unit:
        The unit of ``variable``, as its instrument parameter has it, ``""`` without one.
        ``None`` if the run is no scan.
    beam_run:
        The name of the run to an arm whose beam a run from an arm started from, in the same
        runs folder, else ``None``.
    arm:
        The name of the arm a run to an arm cut the beam at, or a run from an arm started at,
        else ``None``.
    instr_digest:
        What McStas ran, as :func:`.instr_digest` gives it: the McStas version and the
        ``.instr`` file, past its header. Two runs with the same digest ran the same instrument,
        cut at the same arms, with the same McStas. ``None`` for a run McStasScript starts
        itself.
    mcstas_version:
        The version of McStas that ran it. ``None`` for a run McStasScript starts itself, and in
        an older record.
    """

    folder: Path
    instrument: str
    run_type: RunType
    started: datetime
    instr_params: dict[str, float | str]
    finished: datetime | None = None
    ncount: float | None = None
    seed: int | None = None
    variable: str | None = None
    values: list[float] | None = None
    variable_unit: str | None = None
    beam_run: str | None = None
    arm: str | None = None
    instr_digest: str | None = None
    mcstas_version: str | None = None

    @property
    def name(self) -> str:
        """The name of the run: that of its folder."""
        return self.folder.name

    @property
    def data_file(self) -> Path:
        """The McStas NeXus file of the run, ``folder/mccode.h5``."""
        return self.folder / DATA_FILE

    @property
    def beam_file(self) -> Path | None:
        """The beam file of a run to an arm, ``folder/beam.mcpl.gz``, else ``None``."""
        return self.folder / BEAM_FILE if self.run_type is RunType.RUN_TO_ARM else None

    @property
    def duration(self) -> timedelta | None:
        """The time the run took, from ``started`` to ``finished``: ``None`` without ``finished``.

        It is the time of the whole run: building and compiling the instrument, and McStas.
        """
        return None if self.finished is None else self.finished - self.started

    def finish(self) -> "Run":
        """Record that the run has finished now, and save the record into the run folder.

        A run in its :func:`unfinished_folder` then moves into its own folder, and an earlier run
        there is removed.

        Returns
        -------
        :
            The run with the time now as ``finished``, in its own folder. This run is not
            changed.
        """
        finished = replace(self, finished=datetime.now().astimezone())
        finished.save()
        if not self.name.startswith(UNFINISHED):
            return finished
        name = self.name.removeprefix(UNFINISHED)
        folder, replaced = self.folder.with_name(name), self.folder.with_name(REPLACED + name)
        shutil.rmtree(replaced, ignore_errors=True)
        if folder.exists():
            folder.rename(replaced)  # removed last: a rename is quick, removing a scan is not
        self.folder.rename(folder)
        shutil.rmtree(replaced, ignore_errors=True)
        return replace(finished, folder=folder)

    def save(self) -> Path:
        """Write the record into the run folder, which must exist.

        Returns
        -------
        :
            The file written, ``folder/run.json``.
        """
        record = asdict(self) | {
            "run_type": self.run_type.value,
            "started": self.started.isoformat(),
            "finished": None if self.finished is None else self.finished.isoformat(),
        }
        del record["folder"]  # where the record is found, so a run folder can be moved
        path = self.folder / RUN_FILE
        path.write_text(json.dumps(record, indent=2) + "\n")
        return path

    @classmethod
    def load(cls, folder: str | Path) -> "Run":
        """Read the record of a run folder.

        Parameters
        ----------
        folder:
            The run folder.

        Returns
        -------
        :
            The run, with ``folder`` as its folder.

        Raises
        ------
        FileNotFoundError
            If the folder has no ``run.json``: it is not a finished run.
        ValueError
            If the record lacks a field of :class:`Run`, as one saved by an older mcdgs may.
        """
        folder = Path(folder)
        record = json.loads((folder / RUN_FILE).read_text())
        missing = (
            {field.name for field in fields(cls)} - {"folder"} - OPTIONAL_FIELDS - record.keys()
        )
        if missing:
            raise ValueError(f"the record of {folder} lacks {', '.join(sorted(missing))}")
        finished = record["finished"]
        record |= {
            "run_type": RunType(record["run_type"]),
            "started": datetime.fromisoformat(record["started"]),
            "finished": None if finished is None else datetime.fromisoformat(finished),
        }
        return cls(folder=folder, **record)


def recorded_instr_params(
    defaults: Iterable[InstrParam], given: Mapping[str, object], variable: str | None = None
) -> dict[str, float | str]:
    """Return the value of every instrument parameter in a run, as its record keeps them.

    Parameters
    ----------
    defaults:
        The instrument parameters of the instrument, with the values it has.
    given:
        The instrument parameters given to the run, by McStas name.
    variable:
        The instrument parameter of a scan, which is left out: its values are recorded apart.

    Returns
    -------
    :
        The parameters given, and the rest as the instrument has them: a number as a float,
        also a NumPy one, and anything else as its string.

    Examples
    --------
    >>> defaults = [InstrParam("omega", 0), InstrParam("b_rot", -0.4), InstrParam("mode", "FF")]
    >>> recorded_instr_params(defaults, {"omega": 30})
    {'omega': 30.0, 'b_rot': -0.4, 'mode': 'FF'}
    >>> recorded_instr_params(defaults, {}, variable="omega")
    {'b_rot': -0.4, 'mode': 'FF'}
    """
    used = {param.name: param.value for param in defaults} | dict(given)
    return {
        name: float(value) if isinstance(value, Real) else str(value)
        for name, value in used.items()
        if name != variable
    }


def monitor_file(run: Run) -> Path:
    """Return the file with the incident monitor that normalizes a run.

    A run from an arm has no monitor in its own file, so it is normalized by the run to the arm
    whose beam it started from, its ``beam_run``.

    Parameters
    ----------
    run:
        The run.

    Returns
    -------
    :
        For a run from an arm, the ``mccode.h5`` of its ``beam_run``, in the same runs folder.
        Otherwise its own ``mccode.h5``.

    Raises
    ------
    FileNotFoundError
        If a run from an arm has no ``beam_run``, or that run is not there any more.
    """
    if run.run_type not in (RunType.RUN_FROM_ARM, RunType.SCAN_FROM_ARM):
        return run.data_file
    if run.beam_run is None:
        raise FileNotFoundError(f"{run.folder}: no record of the run to the arm it started from")
    return Run.load(run.folder.parent / run.beam_run).data_file
