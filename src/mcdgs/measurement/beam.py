"""The beam at the sample, which the measurements at the same settings share.

The beam at the sample does not depend on the sample, so McStas simulates it once: a :class:`Beam`
is kept in a run folder of its own, and :meth:`Beam.run` makes it only if it is not there yet. Every
beam that measurements share is made with :func:`beam_params`.
"""

from collections.abc import Iterable
from dataclasses import dataclass, fields, replace
from typing import Any

from mcdgs.core import Instrument
from mcdgs.mcstas import Run, Simulation

SAMPLE = "sample_pos"  # the arm a measurement is split at
BEAM_NCOUNT = 1e9  # McStas rays of a beam, from the masked source, if it needs no more
BEAM_SEED = 1  # the random seed of every beam
# the control parameters that act on the sample alone: a beam has their defaults
SAMPLE_PARAMS = ("omega",)
MASKED = "source_masked"  # the control parameter of the masked source, True for every beam


def beam_params[P](ctrl_params: P) -> P:
    """Return the control parameters of the beam of a measurement.

    They are those of the measurement, with the masked source, which spends the rays where the
    choppers let neutrons through, and with those of ``SAMPLE_PARAMS`` at their defaults.

    Parameters
    ----------
    ctrl_params:
        The control parameters of the measurement, whose fields all have defaults.

    Examples
    --------
    >>> from mcdgs.instruments.trex.model import TRexCtrlParams
    >>> beam_params(TRexCtrlParams(omega=30.0)) == TRexCtrlParams(source_masked=True)
    True
    """
    defaults: Any = type(ctrl_params)()
    unturned = {name: getattr(defaults, name) for name in SAMPLE_PARAMS}
    return replace(ctrl_params, **unturned, **{MASKED: True})  # type: ignore[type-var]


def name_suffix(ctrl_params: object, named: Iterable[str]) -> str:
    """Name the parameters away from their defaults that a beam name does not give already.

    Parameters
    ----------
    ctrl_params:
        The control parameters of the beam, whose fields all have defaults.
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


@dataclass(frozen=True)
class Beam:
    """The beam of an instrument at ``SAMPLE``, in a run folder.

    Parameters
    ----------
    instrument:
        The instrument it is made with. A measurement can start from it if its instrument has the
        same components up to ``SAMPLE``.
    name:
        Its run folder.
    ncount:
        The number of McStas rays.
    """

    instrument: Instrument
    name: str
    ncount: float = BEAM_NCOUNT

    def run(self) -> Run:
        """Return the run to ``SAMPLE``, and run McStas only if it is not there yet.

        The run in the folder ``name`` is kept if it simulated this beam, as
        :meth:`.Simulation.same_beam` decides; otherwise McStas makes it again, in its place.
        """
        return Simulation(self.instrument).run_to_arm(
            self.instrument.sample_pos,
            folder_name=self.name,
            ncount=self.ncount,
            seed=BEAM_SEED,
            reuse=True,
        )
