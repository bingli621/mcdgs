"""The beams at the sample that the diagnostics with a sample share.

A diagnostic with a sample runs McStas in two parts, split at the arm of the sample. The beam at the
arm does not depend on the sample, so the diagnostics with the same control parameters share it, and
:func:`run_beam` makes it only if its folder does not hold it already
(:meth:`.Simulation.same_beam`). Every beam is made with the masked source, ``source_masked``, and
with the parameters that act on the sample alone at their defaults (:func:`beam_params`).
:func:`run_folders` gives the two parts of an earlier run, to reduce them again, if they simulated
the instrument as it is now.
"""

from collections.abc import Iterable
from dataclasses import fields, replace
from pathlib import Path
from typing import Any

from mcdgs.core import Instrument
from mcdgs.core.components import Arm
from mcdgs.mcstas import Run, Simulation

SAMPLE = "sample_pos"  # the arm every run is split at
BEAM_DIRECTION = (0.0, 0.0, 1.0)  # the incident beam in the frame of SAMPLE
BEAM_SEED = 1  # the random seed of every beam
SAMPLE_SEED = 2  # that of the second parts, from the beam through the sample
BEAM_NCOUNT = 1e9  # McStas rays of a beam, from the masked source, if it needs no more
# the control parameters that act on the sample alone: a beam has their defaults
SAMPLE_PARAMS = ("omega",)
MASKED = "source_masked"  # the control parameter of the masked source, True for every beam


def sample_free[P](ctrl_params: P, sample_params: Iterable[str]) -> P:
    """Return ``ctrl_params`` with those of ``sample_params`` at their defaults.

    Parameters
    ----------
    ctrl_params:
        The control parameters, a frozen dataclass whose fields all have defaults.
    sample_params:
        The names of the parameters that act on the sample alone.

    Examples
    --------
    >>> from mcdgs.instruments.trex.model import TRexCtrlParams
    >>> sample_free(TRexCtrlParams(omega=30.0, mode="RR"), ["omega"]) == TRexCtrlParams(mode="RR")
    True
    """
    defaults: Any = type(ctrl_params)()
    return replace(ctrl_params, **{name: getattr(defaults, name) for name in sample_params})  # type: ignore[type-var]


def beam_params[P](ctrl_params: P, sample_params: Iterable[str]) -> P:
    """Return the control parameters a beam is made with: those of :func:`sample_free`, masked.

    Every beam comes from the masked source, which spends the rays where the choppers let
    neutrons through: ``MASKED``, ``source_masked``, is True.

    Parameters
    ----------
    ctrl_params:
        The control parameters, a frozen dataclass whose fields all have defaults, with
        ``source_masked``.
    sample_params:
        The names of the parameters that act on the sample alone.

    Examples
    --------
    >>> from mcdgs.instruments.trex.model import TRexCtrlParams
    >>> beam_params(TRexCtrlParams(omega=30.0), ["omega"]) == TRexCtrlParams(source_masked=True)
    True
    """
    return replace(sample_free(ctrl_params, sample_params), **{MASKED: True})  # type: ignore[type-var]


def name_suffix(ctrl_params: object, named: Iterable[str]) -> str:
    """Name the parameters away from their defaults that a beam name does not give already.

    Parameters
    ----------
    ctrl_params:
        The control parameters, a frozen dataclass whose fields all have defaults.
    named:
        The names of the parameters the beam name gives. ``MASKED`` is always left out: every
        beam is masked.

    Returns
    -------
    :
        ``_<name>_<value>`` for each other parameter away from its default, in the order of the
        fields; empty if there is none. A float is written with ``:g``.

    Examples
    --------
    >>> from mcdgs.instruments.trex.model import TRexCtrlParams
    >>> name_suffix(TRexCtrlParams(mode="RR", b_rot=-0.5, rrm=12), ["mode"])
    '_rrm_12_b_rot_-0.5'
    >>> name_suffix(TRexCtrlParams(mode="RR"), ["mode"])
    ''
    """
    defaults: Any = type(ctrl_params)()
    named = {*named, MASKED}
    suffix = ""
    for field in fields(ctrl_params):  # type: ignore[arg-type]
        value = getattr(ctrl_params, field.name)
        if field.name in named or value == getattr(defaults, field.name):
            continue
        suffix += (
            f"_{field.name}_{value:g}" if isinstance(value, float) else f"_{field.name}_{value}"
        )
    return suffix


def run_beam(
    instrument: Instrument,
    arm: Arm,
    name: str,
    ncount: float,
    seed: int,
    mpi: int | str | None = "auto",
) -> Run:
    """Return the beam of ``instrument`` at ``arm``, and run McStas only if it is not there yet.

    The beam is a :meth:`.Simulation.run_to_arm` into the run folder ``name``. A run already
    there is kept if it simulated the same beam (:meth:`.Simulation.same_beam`): the same
    components up to ``arm``, the same instrument parameters, rays and seed, and the same McStas.
    Otherwise McStas makes the beam again, in its place.

    Parameters
    ----------
    instrument:
        The instrument the beam is made with.
    arm:
        Its arm to cut the beam at.
    name:
        The run folder of the beam.
    ncount:
        The number of McStas rays.
    seed:
        The random seed.
    mpi:
        Number of MPI processes, or ``"auto"``, if McStas runs.

    Returns
    -------
    :
        The run to ``arm``, with its beam file.
    """
    return Simulation(instrument).run_to_arm(
        arm, folder_name=name, ncount=ncount, seed=seed, mpi=mpi, reuse=True
    )


def run_folders(
    instrument: Instrument,
    beam_instrument: Instrument,
    from_name: str,
    to_sample: str | Path | None = None,
    from_sample: str | Path | None = None,
) -> tuple[Path, Path]:
    """Return the folders of the two parts of an earlier run, to reduce it without McStas.

    Those not given are looked up in the workspace: the second part by its name, and the first as
    the beam it started from. Both must have simulated their instrument as it is now, as
    :meth:`.Simulation.current_run` decides. A folder given is taken as it is.

    Parameters
    ----------
    instrument:
        The instrument of the second part.
    beam_instrument:
        The instrument the beam is made with.
    from_name:
        The run folder of the second part, a run or a scan from the arm.
    to_sample, from_sample:
        The folders of the first and the second part, if they are known.

    Returns
    -------
    :
        The folders of the first and the second part.

    Raises
    ------
    FileNotFoundError
        If there is no such run.
    OutdatedRunError
        If either part simulated something else.
    """
    if to_sample is None or from_sample is None:
        run = Simulation(instrument).current_run(from_name)
        if run.beam_run is None:
            raise ValueError(f"{from_name} is not a run from an arm: it has no beam")
        beam = Simulation(beam_instrument).current_run(run.beam_run)
        to_sample, from_sample = to_sample or beam.folder, from_sample or run.folder
    return Path(to_sample), Path(from_sample)
