"""The source of LET: the hydrogen moderator of ISIS target station 2, from its McStas table.

:func:`source` is the moderator, plain or, given the chopper train, masked by the choppers. LET
emits from the masked source, whose mask the instrument parameter ``source_masked`` switches on
or off: off, every ray is that of the plain source.

``Commodus_I3`` draws the neutrons from the MCNP table of the LET beamline, in an energy band
(:func:`energy_band`), toward the opening of the shutter, 1.68 m on. The band is ``ei / de`` to
``ei * de``, as LET_vanad.instr has it, or, with ``de`` ``None``, the widest band, ``L_MIN`` to
``L_MAX`` in wavelength, as for T-Rex and CSPEC. The other values are those of LET_vanad.instr.

``Polygon_Commodus_I3``, the masked source, emits only what the choppers would pass: each ray is
drawn from the table again, its emission time only within the times every disk is open for it,
and its weight carries the share of the table it is drawn from.
"""

from typing import Any, overload

from mcdgs.core import SE2V, speed_from_energy, speed_from_wavelength
from mcdgs.core.components import Commodus_I3, Polygon_Commodus_I3
from mcdgs.core.components.sources.chopper_train import ChopperTrainParameters
from mcdgs.core.components.sources.ess import L_MAX, L_MIN

TABLE = "Let_TS2_HydroMod_Upgrade2021_8cmThick.mcstas"  # one of McStas's ISIS tables
MODERATOR_WIDTH = 0.12  # m
MODERATOR_HEIGHT = 0.12  # m
FOCUS_DISTANCE = 1.68  # m, to the entrance of the shutter
FOCUS_WIDTH = 0.04  # m, the entrance of the shutter
FOCUS_HEIGHT = 0.09  # m, the entrance of the shutter
FILE_DE = 1.1  # de of LET_vanad.instr: the band of one incident energy, ei
# the moderator emits 99.9 % of its neutrons within this long after the start of the pulse
EMISSION_TIME = 3.2e-3  # s
# extra flight path a neutron may have, as a fraction of each disk's path: the guides are not a
# straight line. FIXME, not from LET: Polygon_ESS_butterfly's "realistic figure", as for T-Rex
PATH_SPREAD_FRACTION = 1e-4


def energy_of(wavelength: float) -> float:
    """Return the energy McStas gives a neutron of a wavelength: that of its speed, ``SE2V √E``.

    Parameters
    ----------
    wavelength:
        In Å.

    Returns
    -------
    :
        In meV.

    Examples
    --------
    >>> round(energy_of(10.0), 6)
    0.818042
    """
    return (speed_from_wavelength(wavelength) / SE2V) ** 2


def energy_band(ei: float, de: float | None) -> tuple[float, float]:
    """Return the energy band the source simulates.

    Parameters
    ----------
    ei:
        Incident energy, in meV.
    de:
        Factor from ``ei`` to each end of the band, above 1. ``None`` is the widest band, of
        ``L_MAX`` to ``L_MIN``, whatever ``ei``.

    Returns
    -------
    :
        ``ei / de`` and ``ei * de``, ``emin`` and ``emax`` of LET_vanad.instr, or the energies of
        ``L_MAX`` and ``L_MIN``, in meV.

    Raises
    ------
    ValueError
        If ``ei`` is not positive, or ``de`` is not above 1: the band would be empty.

    Examples
    --------
    >>> [round(e, 6) for e in energy_band(3.7, 1.1)]
    [3.363636, 4.07]
    >>> [round(e, 3) for e in energy_band(3.7, None)]
    [0.818, 8180.42]
    """
    if ei <= 0:
        raise ValueError(f"ei {ei} meV is not positive")
    if de is None:
        return energy_of(L_MAX), energy_of(L_MIN)
    if de <= 1:
        raise ValueError(f"de {de}: no band; de must be above 1, or None for the widest band")
    return ei / de, ei * de


def wavelength_band(ei: float, de: float | None) -> tuple[float, float]:
    """Return the band the source simulates in wavelength, as McStas flies its neutrons.

    The wavelength of a neutron of energy E is that of the speed McStas gives it,
    ``SE2V √E``, as tof takes it.

    Parameters
    ----------
    ei:
        Incident energy, in meV.
    de:
        Factor from ``ei`` to each end of the band, above 1, or ``None`` for the widest band.

    Returns
    -------
    :
        The shortest wavelength, of ``ei * de``, and the longest, of ``ei / de``, in Å; or
        ``L_MIN`` and ``L_MAX``.

    Raises
    ------
    ValueError
        If the band is empty, as :func:`energy_band` says.

    Examples
    --------
    >>> [round(wavelength, 4) for wavelength in wavelength_band(3.7, 1.1)]
    [4.4832, 4.9315]
    >>> wavelength_band(3.7, None)
    (0.1, 10.0)
    """
    e_min, e_max = energy_band(ei, de)  # also checks them
    if de is None:
        return L_MIN, L_MAX
    h_over_m_n = speed_from_wavelength(1.0)  # m·Å/s: the speed of a neutron of 1 Å
    return h_over_m_n / speed_from_energy(e_max), h_over_m_n / speed_from_energy(e_min)


def _source(e_min: float, e_max: float) -> dict[str, Any]:
    """Return the values of :func:`source`, plain or masked, by McStas parameter."""
    return {
        "Face": TABLE,
        "E0": e_min,
        "E1": e_max,
        "modPosition": 0,
        "dist": FOCUS_DISTANCE,
        "verbose": 0,
        "beamcurrent": 1,
        "modXsize": MODERATOR_WIDTH,
        "modZsize": MODERATOR_HEIGHT,
        "xw": FOCUS_WIDTH,
        "yh": FOCUS_HEIGHT,
        "at": [0, 0, 0],
        "relative": "origin",
    }


@overload
def source(e_min: float, e_max: float, choppers: None = None) -> Commodus_I3: ...


@overload
def source(
    e_min: float,
    e_max: float,
    *,
    choppers: list[ChopperTrainParameters],
    mask: int | str = ...,
) -> Polygon_Commodus_I3: ...


def source(
    e_min: float,
    e_max: float,
    choppers: list[ChopperTrainParameters] | None = None,
    mask: int | str = 1,
) -> Commodus_I3:
    """Create the source of LET: plain, or masked by its choppers.

    Without ``choppers``, it is the plain ``Commodus_I3``. With them, it is
    ``Polygon_Commodus_I3``, the same source emitting only where the disks of ``choppers`` let
    neutrons through, with :data:`PATH_SPREAD_FRACTION`: every ray then reaches the choppers in a
    window they are open in, with its weight multiplied by the share of the table it is drawn
    from.

    Parameters
    ----------
    e_min, e_max:
        Energy band, in meV, from :func:`energy_band`.
    choppers:
        The chopper train, as :func:`.masked_chopper_train` describes the disks of the
        instrument; ``None`` for the plain source.
    mask:
        Only with ``choppers``: 1 masks the source, 0 does not, every ray then that of the plain
        source. Or the instrument parameter that gives it, such as ``"source_masked"``: its
        ``use_region``.

    Returns
    -------
    :
        A new source, at the origin.
    """
    if choppers is None:
        return Commodus_I3(**_source(e_min, e_max))
    return Polygon_Commodus_I3(
        **_source(e_min, e_max),
        choppers=choppers,
        path_spread_fraction=PATH_SPREAD_FRACTION,
        use_region=mask,
    )
