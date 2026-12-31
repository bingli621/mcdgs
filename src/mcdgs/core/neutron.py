"""The speed, energy and wavelength of a neutron, and when a band of them arrives.

Computed from Planck's constant and the neutron mass, as scipy gives them. McStas rounds its own
constants: a neutron of an energy is 3e-8 faster there, 1 ns in a flight of 30 ms.

Each conversion takes a number or an array.
"""

import numpy as np
from scipy.constants import angstrom, electron_volt, h, m_n

meV = 1e-3 * electron_volt  # J


def speed_from_wavelength[T: (float, np.ndarray)](wavelength: T) -> T:
    """Compute the speed, in m/s, of a neutron of a wavelength, in Å.

    Examples
    --------
    >>> round(speed_from_wavelength(1.0), 3)
    3956.034
    """
    return h / (m_n * wavelength * angstrom)


def speed_from_energy[T: (float, np.ndarray)](energy: T) -> T:
    """Compute the speed, in m/s, of a neutron of an energy, in meV.

    Examples
    --------
    >>> round(speed_from_energy(3.7), 3)
    841.343
    """
    return (2 * energy * meV / m_n) ** 0.5  # type: ignore


def energy_from_wavelength[T: (float, np.ndarray)](wavelength: T) -> T:
    """Compute the energy, in meV, of a neutron of a wavelength, in Å.

    Examples
    --------
    >>> round(energy_from_wavelength(2.0), 2)
    20.45
    """
    return (h / (wavelength * angstrom)) ** 2 / (2 * m_n) / meV


def wavelength_from_energy[T: (float, np.ndarray)](energy: T) -> T:
    """Compute the wavelength, in Å, of a neutron of an energy, in meV.

    Examples
    --------
    >>> round(wavelength_from_energy(20.45), 3)
    2.0
    """
    return h / (2 * m_n * energy * meV) ** 0.5 / angstrom  # type: ignore


def time_range_from_band(
    distance: float, lambda_range: tuple[float, float], pulse_length: float = 0
) -> tuple[float, float]:
    """Compute the time range, in s, in which the neutrons of a band reach a distance.

    It runs from the fastest neutron, leaving at 0, to the slowest, leaving at the end of the
    pulse.

    Parameters
    ----------
    distance:
        Flight path, in m.
    lambda_range:
        Start and stop of the band, in Å. The start must be above 0 Å.
    pulse_length:
        Time over which the neutrons leave, in s. By default, they all leave at 0.

    Returns
    -------
    :
        Start and stop of the time range, in s.
    """
    fastest, slowest = (distance / speed_from_wavelength(limit) for limit in lambda_range)
    return (fastest, slowest + pulse_length)
