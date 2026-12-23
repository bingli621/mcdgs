"""The beams at the sample that the diagnostics with a sample share.

A diagnostic with a sample runs McStas in two parts, split at the arm of the sample: from the
source to the arm, which dumps the beam there into a beam file, then from that beam through the
sample to the detector (the ``sample_runs`` module of each instrument). The beam at the arm does
not depend on the sample, so the diagnostics with the same control parameters share it, and
McStas makes it once:

- :func:`sample_free` gives the control parameters of the beam: those that act on the sample
  alone, such as the angle of the goniometer, at their defaults; :func:`beam_params` those, with
  the masked source, ``source_masked``, which every beam is made with.
- :func:`name_suffix` names the parameters of a beam that its name does not already give.
  ``source_masked``, ``MASKED``, is the same for every beam, so a name leaves it out.
- :func:`run_beam` gives the beam, and runs McStas only if its folder does not hold that beam
  already, as :meth:`.Simulation.same_beam` decides.
- :func:`run_folders` gives the folders of the two parts of an earlier run, to reduce them again,
  if they simulated the instrument as it is now.

The ``sample_runs`` module of each instrument says which parameters act on the sample alone, how
its beams are named, and how many rays each takes.
"""

from collections.abc import Iterable
from dataclasses import fields, replace
from pathlib import Path
from typing import Any

from mcdgs.core import Instrument
from mcdgs.core.components import Arm
from mcdgs.mcstas import Run, Simulation

MASKED = "source_masked"  # the control parameter of the masked source, True for every beam


def sample_free[P](params: P, sample_params: Iterable[str]) -> P:
    """Return ``params`` with those of ``sample_params`` at their defaults.

    Parameters
    ----------
    params:
        The control parameters, a frozen dataclass whose fields all have defaults.
    sample_params:
        The names of the parameters that act on the sample alone.

    Examples
    --------
    >>> from mcdgs.instruments.trex.model import Params
    >>> sample_free(Params(omega=30.0, mode="RR"), ["omega"]) == Params(mode="RR")
    True
    """
    defaults: Any = type(params)()
    return replace(params, **{name: getattr(defaults, name) for name in sample_params})  # type: ignore[type-var]


def beam_params[P](params: P, sample_params: Iterable[str]) -> P:
    """Return the control parameters a beam is made with: those of :func:`sample_free`, masked.

    Every beam comes from the masked source, which spends the rays where the choppers let
    neutrons through: ``MASKED``, ``source_masked``, is True.

    Parameters
    ----------
    params:
        The control parameters, a frozen dataclass whose fields all have defaults, with
        ``source_masked``.
    sample_params:
        The names of the parameters that act on the sample alone.

    Examples
    --------
    >>> from mcdgs.instruments.trex.model import Params
    >>> beam_params(Params(omega=30.0), ["omega"]) == Params(source_masked=True)
    True
    """
    return replace(sample_free(params, sample_params), **{MASKED: True})  # type: ignore[type-var]


def name_suffix(params: object, named: Iterable[str]) -> str:
    """Name the parameters away from their defaults that a beam name does not give already.

    Parameters
    ----------
    params:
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
    >>> from mcdgs.instruments.trex.model import Params
    >>> name_suffix(Params(mode="RR", b_rot=-0.5, rrm=9), ["mode"])
    '_rrm_9_b_rot_-0.5'
    >>> name_suffix(Params(mode="RR"), ["mode"])
    ''
    """
    defaults: Any = type(params)()
    named = {*named, MASKED}
    suffix = ""
    for field in fields(params):  # type: ignore[arg-type]
        value = getattr(params, field.name)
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
