"""Simulate an instrument into McStas NeXus (HDF5) output, read with :func:`.read_pixels`.

A :class:`Simulation` holds the instrument to simulate and the :class:`.Workspace` its runs
write into. It offers:

- ``run``: one run, source -> detector;
- ``scan``: one run per value of an instrument parameter, source -> detector, in parallel;
- ``run_to_arm``: source -> an :class:`.Arm` once, the beam dumped into an MCPL beam file, or
  with ``reuse`` the beam of an earlier run that simulated the same beam;
- ``run_from_arm``: one run from that beam file, the arm -> detector;
- ``scan_from_arm``: one run per value from that beam file, in parallel.

McStasScript builds the instrument (``set_parameters``, ``run_to``, ``run_from``) and writes its
``.instr``; mcrun compiles and runs it (:mod:`.mcstas.mcrun`). A scan is mcrun's own list scan,
its values run in parallel (``-L --scan_split``), into one file with an entry per value.

Each of them returns the :class:`.Run` it made, which is also left as ``run.json`` in the
folder of the run. ``current_run`` returns an earlier run, if it simulated the instrument as it is
now.

``_prepare`` is the step they all share: it gives the run its folder, its instrument and its
record, which the caller finishes once McStas has run. :class:`.McStasScriptDiagnostics` starts
with it too, for the runs that McStasScript starts itself, and gives them their McStasScript
settings with ``_set_mcstasscript_settings``.

A run holds the :meth:`.Workspace.lock` from there until it has finished, so runs started by
several programs in the workspace of an instrument follow one another.
"""

import hashlib
import re
import shlex
import tempfile
from collections.abc import Mapping
from dataclasses import replace
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
from mcstasscript.interface.instr import McStas_instr
from numpy.typing import ArrayLike

from mcdgs.core import Instrument
from mcdgs.core.components import Arm
from mcdgs.mcstas.builder import build_mcstas, model_name
from mcdgs.mcstas.instr_file import instr_digest
from mcdgs.mcstas.mcrun import (
    check_scan,
    instrument_parameters,
    mcrun_command,
    mcstas_version,
    random_seed,
    run_mcrun,
)
from mcdgs.mcstas.runs import (
    BEAM_FILE,
    OutdatedRunError,
    Run,
    RunType,
    recorded_instr_params,
)
from mcdgs.mcstas.workspace import Workspace


def _contents(path: Path) -> str:
    """Return what tells the contents of a file a run reads, wherever the file is.

    A beam file is told by the time its run started, which is quicker than reading the beam, and
    any other file by the SHA-256 of its contents.
    """
    if path.name == BEAM_FILE:
        return f"beam of {Run.load(path.parent).started.isoformat()}"
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _with_contents(text: str) -> str:
    """Return an ``.instr`` file with the contents of the files it reads in place of their paths.

    These are the files given by an absolute path in quotes: beam files, S(q, w) tables and
    crystal structures. So a digest changes with a file, and not with the folder it is in. A path
    without a file is left as it is.
    """

    def contents(match: re.Match[str]) -> str:
        path = Path(match[1])
        return f'"{_contents(path)}"' if path.is_file() else match[0]

    return re.sub(r'"(/[^"\n]*)"', contents, text)


def write_instr(inst: McStas_instr, version: str | None = None) -> str:
    """Write the ``.instr`` file of a McStasScript instrument, and return its digest.

    Parameters
    ----------
    inst:
        The instrument, as :func:`.build_mcstas` builds it, cut for a split run or not.
    version:
        The McStas version of the digest. If ``None``, the one mcrun runs.

    Returns
    -------
    :
        The :func:`.instr_digest` of the file written, ``<input_path>/<name>.instr``, with the
        contents of the files it reads in place of their paths.
    """
    inst.write_full_instrument()  # the .instr, in the build folder
    text = (Path(inst.input_path) / f"{inst.name}.instr").read_text()
    return instr_digest(_with_contents(text), version or mcstas_version())


def _cut_to(inst: McStas_instr, arm: str, ncount: float) -> None:
    """Cut a McStasScript instrument at ``arm``, to dump the beam there into ``beam.mcpl``."""
    inst.run_to(
        arm,
        run_name="beam",
        comment=f"{ncount:g} neutrons",
        filename='"beam.mcpl"',
        # the ray count is stored in the file and the weights scaled by it; McStas 3.9 would
        # default to the raw weights of mode 2, which are deprecated
        weight_mode=1,
    )


def _start_at(inst: McStas_instr, arm: str, beam_folder: Path) -> None:
    """Cut a McStasScript instrument at ``arm``, to start there from the beam of a run."""
    # in C quotes, and absolute, because mcrun runs in the build folder
    inst.run_from(arm, filename=f'"{(beam_folder / BEAM_FILE).resolve()}"')


class Simulation:
    """Run McStas simulations of an instrument.

    Every run builds the instrument anew, into its build folder, so a change to the instrument
    applies to the next run.

    Parameters
    ----------
    instrument:
        The instrument to simulate.
    workspace:
        The workspace whose folder ``workfolder`` to write into: the McStas files into its build
        folder of the instrument, each run into a folder of its runs folder. If ``None``,
        :meth:`.Workspace.find`, fixed when the simulation is created.
    workfolder:
        The folder of the workspace to work in, e.g. ``TRex.name``. If ``None``, the name of the
        instrument's model, :func:`.model_name`: every variant of T-Rex works in ``"TRex"``. A
        model of one part of an instrument, such as its source, names the folder of the
        instrument.

    Attributes
    ----------
    workfolder:
        The folder of the workspace it works in.
    workspace:
        The workspace of that folder, ``workfolder`` in the one given.
    beam_run:
        The name of the last :meth:`run_to_arm` of this simulation, whose beam the runs from
        the arm start from unless they name another. ``None`` before the first one: a beam of
        an earlier session is never guessed, it is named.

    Notes
    -----
    Each run writes into a new folder of the runs folder, named by its start time and type:
    ``<time>_run``, ``<time>_scan_<variable>``, ``<time>_run_to_arm``,
    ``<time>_run_from_arm`` and ``<time>_scan_<variable>_from_arm``, with ``<time>`` e.g.
    ``20261022-143005``. A ``folder_name`` names the folder instead, and an earlier run of that
    name is then replaced, once the new one has finished. :meth:`.Workspace.list_runs` and
    :meth:`.Workspace.latest_run` find finished runs, and :meth:`.Workspace.clean_runs` removes
    older ones.

    Runs in the same workspace follow one another, also those of other programs: a run waits for
    the one going on (:meth:`.Workspace.lock`).

    The ``instr_params`` of a run are its instrument parameters by McStas name
    (``Instrument.instr_params``). Those not given keep the instrument's values.

    A split run (:meth:`run_to_arm`, ...) cuts the beam at an :class:`.Arm` of the instrument,
    e.g. its ``sample_pos``. Its second part puts the arm at the origin, unrotated, and the beam
    file holds the neutrons in the frame of the arm. So the frame of that part is the frame of the
    arm, and a component after it must be placed ``relative`` to it, not in the lab frame.
    """

    def __init__(
        self,
        instrument: Instrument,
        workspace: Workspace | None = None,
        workfolder: str | None = None,
    ) -> None:
        self.instrument = instrument
        self.workfolder = model_name(instrument) if workfolder is None else workfolder
        self.workspace = (workspace or Workspace.find()).for_instrument(self.workfolder)
        self.beam_run: str | None = None

    def _prepare(
        self,
        folder_name: str | None,
        run_type: RunType = RunType.RUN,
        instr_params: Mapping[str, float] | None = None,
        *,
        ncount: float | None = None,
        seed: int | None = None,
        variable: str | None = None,
        values: list[float] | None = None,
        beam_run: str | None = None,
        arm: str | None = None,
    ) -> tuple[Run, McStas_instr]:
        """Pick the run folder, build the instrument and make the record of the run.

        Every method of the simulation starts with it, and so does every run of
        :class:`.McStasScriptDiagnostics`, which McStasScript starts itself. The caller runs
        ``inst``, then saves the record with ``run.finish()``, all while it holds the lock of
        the workspace.

        Parameters
        ----------
        folder_name:
            Run folder name. If ``None``, the start time and what the run does, e.g.
            ``<time>_scan_omega``.
        run_type:
            What the run does.
        instr_params:
            The instrument parameters given to the run, of a scan those other than
            ``variable``. They are recorded and set. If ``None``, none: all keep the
            instrument's values.
        ncount:
            Number of neutrons, recorded. If ``None``, as from an arm, it is not.
        seed:
            Random seed, recorded. If ``None``, McStas picks one.
        variable, values:
            The instrument parameter of a scan and its values. Its unit is recorded with them.
        beam_run:
            The name of the run to an arm a run from an arm starts from.
        arm:
            The name of the arm a run to an arm cuts the beam at, or a run from an arm starts at.

        Returns
        -------
        :
            The record of the run, not saved yet, and the McStasScript instrument, built in the
            build folder of the instrument. The run folder is only named: mcrun makes it. It is
            the unfinished folder of the run until ``run.finish()``.
        """
        instr_params = {} if instr_params is None else instr_params
        started = datetime.now().astimezone()
        label = (
            run_type.value
            if variable is None
            else run_type.value.replace("scan", f"scan_{variable}")
        )
        folder = self.workspace.new_run_folder(folder_name, label)
        input_path = self.workspace.build_folder(self.instrument.name)
        inst = build_mcstas(self.instrument, input_path=input_path)
        inst.set_parameters(**instr_params)  # the rest keep the instrument's values
        units = {param.name: param.unit for param in self.instrument.instr_params}
        run = Run(
            folder=folder,
            instrument=self.instrument.name,
            run_type=run_type,
            started=started,
            instr_params=recorded_instr_params(
                self.instrument.instr_params, instr_params, variable
            ),
            ncount=ncount,
            seed=seed,
            variable=variable,
            values=values,
            variable_unit=None if variable is None else units[variable],
            beam_run=beam_run,
            arm=arm,
        )
        return run, inst

    def _prepare_from_arm(
        self,
        beam: Run,
        folder_name: str | None,
        run_type: RunType,
        instr_params: Mapping[str, float],
        **prepare: Any,
    ) -> tuple[Run, McStas_instr]:
        """Prepare a run from an arm: as :meth:`_prepare`, cut to start from a beam file.

        Parameters
        ----------
        beam:
            The run to the arm to start from, as :meth:`_find_beam_at` gives it.
        folder_name, run_type, instr_params:
            As in :meth:`_prepare`.
        **prepare:
            The other keywords of :meth:`_prepare`.

        Returns
        -------
        :
            The record of the run, not saved yet, and the McStasScript instrument starting at
            the arm from the beam file.
        """
        assert beam.arm is not None  # it is a run to an arm
        run, inst = self._prepare(
            folder_name, run_type, instr_params, beam_run=beam.name, arm=beam.arm, **prepare
        )
        _start_at(inst, beam.arm, beam.folder)
        return run, inst

    def _find_beam_at(self, arm: Arm, beam_run: str | None, folder_name: str | None) -> Run:
        """Return the run to ``arm`` that a run from it starts from, before anything runs.

        Parameters
        ----------
        arm:
            The arm of the instrument to start at: the one the beam was cut at.
        beam_run, folder_name:
            As in :meth:`find_beam_run`.

        Returns
        -------
        :
            The run to the arm.

        Raises
        ------
        TypeError
            If ``arm`` is not an :class:`.Arm`, before anything runs.
        ValueError
            If ``arm`` is not an arm of the instrument, or the beam was cut at another arm,
            before anything runs.
        FileNotFoundError
            If there is no run to the arm to start from, before anything runs.
        """
        name = self._check_arm(arm)  # before anything
        beam = self.find_beam_run(beam_run, folder_name)
        if beam.arm != name:
            raise ValueError(f"{beam.name!r} cut the beam at {beam.arm!r}, not at {name!r}")
        return beam

    @staticmethod
    def _set_mcstasscript_settings(
        inst: McStas_instr, run: Run, nexus: bool = True, **settings: object
    ) -> None:
        """Give a run that McStasScript starts itself its McStasScript settings.

        These are the runs of :class:`.McStasScriptDiagnostics`.

        Parameters
        ----------
        inst:
            The McStasScript instrument, as :meth:`_prepare` builds it.
        run:
            Its record, as :meth:`_prepare` makes it: its folder, ``ncount`` and ``seed``.
        nexus:
            True writes McStas NeXus, the ``mccode.h5`` of the record. False writes McStas's own
            format, which McStasScript's diagnostics and diagram read, and ``ms.load_data``:
            the record then names a ``data_file`` that does not exist.
        **settings:
            The run's other McStasScript settings, e.g. ``mpi``.
        """
        if run.ncount is not None:
            settings["ncount"] = run.ncount
        inst.settings(
            NeXus=nexus,
            increment_folder_name=False,
            suppress_output=True,
            output_path=str(run.folder),
            force_compile=True,
            seed=run.seed,
            **settings,  # pyright: ignore[reportArgumentType]
        )

    @staticmethod
    def _run_mcrun(
        run: Run,
        inst: McStas_instr,
        mpi: int | str | None = None,
        custom_flags: str | None = None,
        n_jobs: int | None = None,
    ) -> Run:
        """Write the instrument, run it with mcrun, then save and return the finished record.

        A scan, a run with a ``variable``, is mcrun's own list scan of its ``values``, which
        run in parallel; a scan of one value is a single run, whose seed is that of the first
        value of a scan.

        Parameters
        ----------
        run:
            The record of the run, as :meth:`_prepare` makes it.
        inst:
            The McStasScript instrument, as :meth:`_prepare` builds it, cut for a split run.
        mpi:
            Number of MPI processes, or ``"auto"``. If ``None``, no MPI, as for a scan.
        custom_flags:
            Extra flags for mcrun, as one string.
        n_jobs:
            Of a scan, the number of values run at a time. If ``None``, the number of cores less
            one.

        Raises
        ------
        RuntimeError
            If mcrun fails, or a scan misses a value.
        """
        run = replace(run, instr_digest=write_instr(inst), mcstas_version=mcstas_version())
        parameters = instrument_parameters(inst)
        scan_split: int | str | None = None
        if run.variable is not None and run.values is not None:
            many = len(run.values) > 1
            parameters[run.variable] = list(run.values) if many else run.values[0]
            scan_split = (n_jobs or "auto") if many else None
        command = mcrun_command(
            f"{inst.name}.instr",
            run.folder,
            parameters,
            ncount=run.ncount,
            seed=run.seed,
            mpi=mpi,
            scan_split=scan_split,
            custom_flags=shlex.split(custom_flags or ""),
        )
        run_mcrun(command, cwd=Path(inst.input_path), folder=run.folder)  # compiles there too
        if run.variable is not None and run.values is not None:
            check_scan(run.folder, run.variable, run.values)
        return run.finish()

    def _check_arm(self, arm: Arm) -> str:
        """Check that a split run can cut the beam at an arm: one of the instrument's own.

        Parameters
        ----------
        arm:
            The arm to cut the beam at.

        Returns
        -------
        :
            The name of the arm in the instrument.

        Raises
        ------
        TypeError
            If ``arm`` is not an :class:`.Arm`.
        ValueError
            If ``arm`` is not a component of the instrument.
        """
        if not isinstance(arm, Arm):
            raise TypeError(f"a split run cuts the beam at an Arm, not at a {type(arm).__name__}")
        if arm.name is None or self.instrument.components.get(arm.name) is not arm:
            raise ValueError(f"{self.instrument.name} has no arm {arm.name!r} to split at")
        return arm.name

    def find_beam_run(self, beam_run: str | None = None, folder_name: str | None = None) -> Run:
        """Return the run to an arm that a run from the arm starts from.

        Parameters
        ----------
        beam_run:
            The name of the run to the arm, in the runs folder of the workspace. If ``None``,
            :attr:`beam_run`.
        folder_name:
            The folder name of the run from the arm, which must not be that of the run to the
            arm: the run would remove the beam it starts from.

        Returns
        -------
        :
            The run to the arm.

        Raises
        ------
        FileNotFoundError
            If both ``beam_run`` and :attr:`beam_run` are ``None``, or the run is not a
            finished run of the workspace.
        ValueError
            If the run is not a ``run_to_arm``, or ``folder_name`` is its name.
        """
        beam_run = beam_run or self.beam_run
        if beam_run is None:
            raise FileNotFoundError(
                "no run to an arm: run run_to_arm first, or name an earlier one as beam_run"
            )
        try:
            run = Run.load(self.workspace.run_folder(beam_run))
        except FileNotFoundError:
            raise FileNotFoundError(
                f"no finished run {beam_run!r} in {self.workspace.runs_folder}"
            ) from None
        if run.run_type is not RunType.RUN_TO_ARM:
            raise ValueError(f"{beam_run!r} is a {run.run_type} run, not a run_to_arm")
        if folder_name == beam_run:
            raise ValueError(f"folder_name {folder_name!r} is the run to the arm it starts from")
        return run

    def _digest_now(
        self, run: Run, instr_params: Mapping[str, float], version: str | None = None
    ) -> str:
        """Return the digest a run would have now: of this instrument, cut as the run was.

        Nothing runs. The ``.instr`` is written into a temporary folder, to sum it up, as a run
        may be using the build folder.
        """
        with tempfile.TemporaryDirectory() as folder:
            inst = build_mcstas(self.instrument, input_path=folder)
            inst.set_parameters(**instr_params)
            if run.run_type is RunType.RUN_TO_ARM and run.arm and run.ncount:
                _cut_to(inst, run.arm, run.ncount)
            elif run.beam_run and run.arm:
                _start_at(inst, run.arm, self.workspace.run_folder(run.beam_run))
            return write_instr(inst, version)

    def current_run(self, folder_name: str, **instr_params: float) -> Run:
        """Return the run in ``folder_name``, if it simulated the instrument as it is now.

        It did if it had these instrument parameters, and its ``instr_digest`` is that of the
        instrument now, cut as the run was: the same components, reading the same files, such as
        the beam it starts from. The McStas version may be another, as may the number of neutrons,
        the seed and the values of a scan. McStas does not run.

        Of a run from an arm, only the part after the arm is compared. Its beam, the run
        ``beam_run``, is another run, to check with the instrument that made it.

        Parameters
        ----------
        folder_name:
            The run folder to look in.
        **instr_params:
            Instrument parameters by McStas name, as given to the run.

        Returns
        -------
        :
            The run.

        Raises
        ------
        FileNotFoundError
            If there is no finished run in the folder.
        OutdatedRunError
            If the run simulated something else.
        """
        folder = self.workspace.run_folder(folder_name)
        again = "simulate it again, on a diagnostics page with --simulate"
        try:
            run = Run.load(folder)
        except FileNotFoundError:
            raise FileNotFoundError(f"no finished run in {folder}: {again}") from None
        defaults = self.instrument.instr_params
        if run.instr_params != recorded_instr_params(defaults, instr_params, run.variable):
            changed = "the instrument parameters"
        elif run.instr_digest != self._digest_now(run, instr_params, run.mcstas_version):
            changed = "the instrument, or a file it reads,"
        else:
            return run
        raise OutdatedRunError(f"{folder} is out of date, {changed} changed since: {again}")

    def get_scan_points(
        self, variable: str, values: ArrayLike, instr_params: Mapping[str, float]
    ) -> list[dict[str, float]]:
        """Return the points of a scan.

        Parameters
        ----------
        variable:
            Instrument parameter to scan.
        values:
            Values of ``variable``.
        instr_params:
            The other instrument parameters, the same for every point.

        Returns
        -------
        :
            ``{**instr_params, variable: value}`` for each value.

        Raises
        ------
        KeyError
            If a name is not an instrument parameter, before any run.
        """
        names = {p.name for p in self.instrument.instr_params}
        if unknown := sorted({variable, *instr_params} - names):
            raise KeyError(f"no instrument parameter {unknown}, only {sorted(names)}")
        return [
            {**instr_params, variable: value} for value in np.asarray(values, dtype=float).tolist()
        ]

    def run(
        self,
        folder_name: str | None = None,
        ncount: float = 1e7,
        seed: int | None = None,
        mpi: int | str | None = "auto",
        custom_flags: str | None = None,
        **instr_params: float,
    ) -> Run:
        """Simulate source -> detector once.

        Parameters
        ----------
        folder_name:
            Run folder name. If ``None``, ``<time>_run``.
        ncount:
            Number of neutrons.
        seed:
            Random seed. If ``None``, McStas picks one.
        mpi:
            Number of MPI processes, or ``"auto"``. If ``None``, no MPI.
        custom_flags:
            Extra flags for mcrun.
        **instr_params:
            Instrument parameters by McStas name.

        Returns
        -------
        :
            The run, with its file ``data_file``, ``<runs folder>/<folder>/mccode.h5``.
        """
        with self.workspace.lock():
            run, inst = self._prepare(
                folder_name, RunType.RUN, instr_params, ncount=ncount, seed=seed
            )
            return self._run_mcrun(run, inst, mpi, custom_flags)

    def scan(
        self,
        variable: str,
        values: ArrayLike,
        folder_name: str | None = None,
        ncount: float = 1e7,
        n_jobs: int | None = None,
        seed: int | None = None,
        custom_flags: str | None = None,
        **instr_params: float,
    ) -> Run:
        """Simulate source -> detector for every value of an instrument parameter.

        It is mcrun's own list scan: the values run in parallel, without MPI, into one file.
        mcrun counts a value only if the instrument has a histogram monitor, which prints its
        ``Detector:`` line: with event lists alone, it skips every value.

        Parameters
        ----------
        variable:
            Instrument parameter to scan, e.g. ``"b_rot"``.
        values:
            Values of ``variable``, e.g. ``np.linspace(-0.5, -0.3, 11)``.
        folder_name:
            Run folder name. If ``None``, ``<time>_scan_<variable>``.
        ncount:
            Number of neutrons per value.
        n_jobs:
            Number of values run at a time. If ``None``, the number of cores less one.
        seed:
            Random seed; value ``n`` gets ``seed + n * 1024``, as mcrun gives it, so the values
            do not repeat each other's random numbers. If ``None``, a random seed.
        custom_flags:
            Extra flags for mcrun.
        **instr_params:
            The other instrument parameters by McStas name.

        Returns
        -------
        :
            The run, with its file ``data_file``, ``<runs folder>/<folder>/mccode.h5``, which
            has one entry per value.

        Raises
        ------
        KeyError
            If a name is not an instrument parameter, before anything runs.
        RuntimeError
            If mcrun fails, or skips a value.
        """
        points = self.get_scan_points(variable, values, instr_params)  # checked before anything
        with self.workspace.lock():
            run, inst = self._prepare(
                folder_name,
                RunType.SCAN,
                instr_params,
                ncount=ncount,
                seed=random_seed() if seed is None else seed,  # picked here, to record it
                variable=variable,
                values=[point[variable] for point in points],
            )
            # no MPI: the values run in parallel instead
            return self._run_mcrun(run, inst, custom_flags=custom_flags, n_jobs=n_jobs)

    def run_to_arm(
        self,
        arm: Arm,
        folder_name: str | None = None,
        ncount: float = 1e8,
        seed: int | None = None,
        mpi: int | str | None = "auto",
        reuse: bool = False,
        **instr_params: float,
    ) -> Run:
        """Simulate source -> ``arm`` and dump the beam to an MCPL file.

        This is part 1 of a split run: run it once, with a large ``ncount``. The run folder also
        holds a ``mccode.h5`` with the incident monitor.

        The beam file only fits instruments with the same components up to ``arm``, and the same
        instrument parameters they use. With ``reuse``, a run already in ``folder_name`` is kept
        if it simulated the same beam (:meth:`same_beam`), and McStas does not run.

        Parameters
        ----------
        arm:
            The arm of the instrument to cut the beam at, e.g. ``instrument.sample_pos``. The
            beam is dumped in its frame.
        folder_name:
            Run folder name. If ``None``, ``<time>_run_to_arm``.
        ncount:
            Number of neutrons.
        seed:
            Random seed. If ``None``, McStas picks one.
        mpi:
            Number of MPI processes, or ``"auto"``.
        reuse:
            True keeps the run in ``folder_name`` if it simulated the same beam, which needs a
            ``folder_name`` and a ``seed``. False always runs, and replaces that run.
        **instr_params:
            Instrument parameters by McStas name.

        Returns
        -------
        :
            The run, with its beam ``beam_file``, ``<runs folder>/<folder>/beam.mcpl.gz``. It
            also becomes :attr:`beam_run`.

        Raises
        ------
        TypeError
            If ``arm`` is not an :class:`.Arm`, before anything runs.
        ValueError
            If ``arm`` is not an arm of the instrument, or ``reuse`` lacks a ``folder_name`` or
            a ``seed``, before anything runs.
        """
        name = self._check_arm(arm)  # before anything
        if reuse and (folder_name is None or seed is None):
            raise ValueError("reuse needs a folder_name and a seed, to find the same beam")
        with self.workspace.lock():  # before looking: another program may be making this beam
            if reuse and folder_name is not None and seed is not None:
                earlier = self.same_beam(arm, folder_name, ncount, seed, **instr_params)
                if earlier is not None:
                    self.beam_run = earlier.name
                    return earlier
            run, inst = self._prepare(
                folder_name, RunType.RUN_TO_ARM, instr_params, ncount=ncount, seed=seed, arm=name
            )
            _cut_to(inst, name, ncount)
            run = self._run_mcrun(run, inst, mpi)
        self.beam_run = run.name
        return run

    def same_beam(
        self, arm: Arm, folder_name: str, ncount: float, seed: int, **instr_params: float
    ) -> Run | None:
        """Return the run to ``arm`` in ``folder_name`` if it simulated this beam, else ``None``.

        It did if its record is that of a finished :meth:`run_to_arm` at ``arm``, with
        ``ncount``, ``seed`` and these instrument parameters, its beam file is there, and its
        ``instr_digest`` is that of the instrument cut at ``arm`` now: the same components up
        to ``arm``, with the same McStas. Nothing runs, and the run folder is left as it is.

        Parameters
        ----------
        arm:
            The arm of the instrument the beam is cut at.
        folder_name:
            The run folder to look in.
        ncount, seed:
            The number of neutrons and the random seed of the beam.
        **instr_params:
            Instrument parameters by McStas name, as :meth:`run_to_arm` takes them.

        Returns
        -------
        :
            The run, or ``None`` if there is none or it simulated another beam.

        Raises
        ------
        TypeError
            If ``arm`` is not an :class:`.Arm`.
        ValueError
            If ``arm`` is not an arm of the instrument.
        """
        name = self._check_arm(arm)
        try:
            run = Run.load(self.workspace.run_folder(folder_name))
        except FileNotFoundError:
            return None
        same_record = (
            run.run_type is RunType.RUN_TO_ARM
            and run.finished is not None
            and run.arm == name
            and run.ncount == ncount
            and run.seed == seed
            and run.instr_params
            == recorded_instr_params(self.instrument.instr_params, instr_params)
            and run.instr_digest is not None
            and run.beam_file is not None
            and run.beam_file.is_file()
        )
        if not same_record:
            return None
        return run if self._digest_now(run, instr_params) == run.instr_digest else None

    def run_from_arm(
        self,
        arm: Arm,
        folder_name: str | None = None,
        beam_run: str | None = None,
        seed: int | None = None,
        mpi: int | str | None = "auto",
        **instr_params: float,
    ) -> Run:
        """Simulate ``arm`` -> detector once, from a beam file.

        This is part 2 of a split run, and may run any time later, even in another session. The
        number of neutrons is the number in the beam file.

        Parameters
        ----------
        arm:
            The arm of the instrument to start at: the one :meth:`run_to_arm` cut the beam at.
        folder_name:
            Run folder name. If ``None``, ``<time>_run_from_arm``.
        beam_run:
            Name of the run to the arm whose beam to start from, in the runs folder of the
            workspace. If ``None``, :attr:`beam_run`, the last one of this simulation.
        seed:
            Random seed. If ``None``, McStas picks one.
        mpi:
            Number of MPI processes, or ``"auto"``. Each reads its own part of the beam file.
        **instr_params:
            Instrument parameters by McStas name. Those the beam depends on must be the ones of the
            beam file.

        Returns
        -------
        :
            The run, with its file ``data_file``, ``<runs folder>/<folder>/mccode.h5``.

        Raises
        ------
        TypeError
            If ``arm`` is not an :class:`.Arm`, before anything runs.
        ValueError
            If ``arm`` is not an arm of the instrument, or the beam was cut at another arm,
            before anything runs.
        FileNotFoundError
            If there is no run to the arm to start from, before anything runs.
        """
        beam = self._find_beam_at(arm, beam_run, folder_name)  # before anything
        with self.workspace.lock():
            run, inst = self._prepare_from_arm(
                beam, folder_name, RunType.RUN_FROM_ARM, instr_params, seed=seed
            )
            return self._run_mcrun(run, inst, mpi)

    def scan_from_arm(
        self,
        arm: Arm,
        variable: str,
        values: ArrayLike,
        folder_name: str | None = None,
        beam_run: str | None = None,
        n_jobs: int | None = None,
        seed: int | None = None,
        **instr_params: float,
    ) -> Run:
        """Simulate ``arm`` -> detector from a beam file, for every value of a parameter.

        This is part 2 of a split run, for a scan. It is mcrun's own list scan: the values run in
        parallel, without MPI, all starting from the same beam file. mcrun counts a value only if
        the instrument has a histogram monitor after ``arm``, which prints its ``Detector:``
        line: with event lists alone, it skips every value.

        Parameters
        ----------
        arm:
            The arm of the instrument to start at: the one :meth:`run_to_arm` cut the beam at.
        variable:
            Instrument parameter to scan, e.g. ``"b_rot"``.
        values:
            Values of ``variable``, e.g. ``np.linspace(-0.5, -0.3, 11)``.
        folder_name:
            Run folder name. If ``None``, ``<time>_scan_<variable>_from_arm``.
        beam_run:
            Name of the run to the arm whose beam to start from, in the runs folder of the
            workspace. If ``None``, :attr:`beam_run`, the last one of this simulation.
        n_jobs:
            Number of values run at a time. If ``None``, the number of cores less one.
        seed:
            Random seed; value ``n`` gets ``seed + n * 1024``, as mcrun gives it, so the values
            do not repeat each other's random numbers. If ``None``, a random seed.
        **instr_params:
            The other instrument parameters by McStas name.

        Returns
        -------
        :
            The run, with its file ``data_file``, ``<runs folder>/<folder>/mccode.h5``, which
            has one entry per value.

        Raises
        ------
        KeyError
            If a name is not an instrument parameter, before anything runs.
        TypeError
            If ``arm`` is not an :class:`.Arm`, before anything runs.
        ValueError
            If ``arm`` is not an arm of the instrument, or the beam was cut at another arm,
            before anything runs.
        FileNotFoundError
            If there is no run to the arm to start from, before anything runs.
        RuntimeError
            If mcrun fails, or skips a value.
        """
        points = self.get_scan_points(variable, values, instr_params)  # checked before anything
        beam = self._find_beam_at(arm, beam_run, folder_name)
        with self.workspace.lock():
            run, inst = self._prepare_from_arm(
                beam,
                folder_name,
                RunType.SCAN_FROM_ARM,
                instr_params,
                seed=random_seed() if seed is None else seed,  # picked here, to record it
                variable=variable,
                values=[point[variable] for point in points],
            )
            # no MPI: the values run in parallel instead
            return self._run_mcrun(run, inst, n_jobs=n_jobs)
