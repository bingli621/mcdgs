"""The source of LET: the hydrogen moderator of ISIS target station 2, from its McStas table.

``Commodus_I3`` draws the neutrons from the MCNP table of the LET beamline, in the energy band
``ei / de`` to ``ei * de`` (:func:`energy_band`), toward the opening of the shutter, 1.68 m on.
The values are those of LET_vanad.instr.
"""

from mcdgs.core import speed_from_energy, speed_from_wavelength
from mcdgs.core.components import Commodus_I3

TABLE = "Let_TS2_HydroMod_Upgrade2021_8cmThick.mcstas"  # one of McStas's ISIS tables
MODERATOR_WIDTH = 0.12  # m
MODERATOR_HEIGHT = 0.12  # m
FOCUS_DISTANCE = 1.68  # m, to the entrance of the shutter
FOCUS_WIDTH = 0.04  # m, the entrance of the shutter
FOCUS_HEIGHT = 0.09  # m, the entrance of the shutter


def energy_band(ei: float, de: float) -> tuple[float, float]:
    """Return the energy band the source simulates, ``emin`` and ``emax`` of LET_vanad.instr.

    Parameters
    ----------
    ei:
        Incident energy, in meV.
    de:
        Factor from ``ei`` to each end of the band, above 1.

    Returns
    -------
    :
        ``ei / de`` and ``ei * de``, in meV.

    Raises
    ------
    ValueError
        If ``ei`` is not positive, or ``de`` is not above 1: the band would be empty.

    Examples
    --------
    >>> [round(e, 6) for e in energy_band(3.7, 1.1)]
    [3.363636, 4.07]
    """
    if ei <= 0 or de <= 1:
        raise ValueError(f"ei {ei} meV and de {de}: no band; ei must be positive and de above 1")
    return ei / de, ei * de


def wavelength_band(ei: float, de: float) -> tuple[float, float]:
    """Return the band the source simulates in wavelength, as McStas flies its neutrons.

    The wavelength of a neutron of energy E is that of the speed McStas gives it,
    ``SE2V √E``, as tof takes it.

    Parameters
    ----------
    ei:
        Incident energy, in meV.
    de:
        Factor from ``ei`` to each end of the band, above 1.

    Returns
    -------
    :
        The shortest wavelength, of ``ei * de``, and the longest, of ``ei / de``, in Å.

    Raises
    ------
    ValueError
        If the band is empty, as :func:`energy_band` says.

    Examples
    --------
    >>> [round(wavelength, 4) for wavelength in wavelength_band(3.7, 1.1)]
    [4.4832, 4.9315]
    """
    e_min, e_max = energy_band(ei, de)
    h_over_m_n = speed_from_wavelength(1.0)  # m·Å/s: the speed of a neutron of 1 Å
    return h_over_m_n / speed_from_energy(e_max), h_over_m_n / speed_from_energy(e_min)


def source(e_min: float, e_max: float) -> Commodus_I3:
    """Create the source of LET.

    Parameters
    ----------
    e_min, e_max:
        Energy band, in meV, from :func:`energy_band`.

    Returns
    -------
    :
        A new source, at the origin.
    """
    return Commodus_I3(
        Face=TABLE,
        E0=e_min,
        E1=e_max,
        modPosition=0,
        dist=FOCUS_DISTANCE,
        verbose=0,
        beamcurrent=1,
        modXsize=MODERATOR_WIDTH,
        modZsize=MODERATOR_HEIGHT,
        xw=FOCUS_WIDTH,
        yh=FOCUS_HEIGHT,
        at=[0, 0, 0],
        relative="origin",
    )
