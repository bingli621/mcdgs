"""The count rate of a beam monitor, from a time and wavelength map.

:func:`count_rate` reads from a map of the beam the rate a real monitor at that place would count,
on average and at the peak of the pulse, for an efficiency ε(λ) or for the flux itself.
"""

from collections.abc import Callable, Mapping
from dataclasses import dataclass

import numpy as np
import scipp as sc
from numpy.typing import NDArray

from mcdgs.core.components.sources.ess import ESS_SOURCE_FREQUENCY

__all__ = ["CountRate", "count_rate"]


@dataclass(frozen=True)
class CountRate:
    """What a monitor counts, from a time and wavelength map.

    Parameters
    ----------
    average:
        The rate averaged over the pulses, in counts/s.
    peak:
        The highest rate while a pulse passes, in counts/s.
    peak_time:
        When in the pulse it is reached, in ms: the center of its time bin.
    """

    average: float
    peak: float
    peak_time: float


# --8<-- [start:count_rate]
def count_rate(
    intensity: NDArray,
    bins: Mapping[str, sc.Variable],
    efficiency: Callable[[NDArray], NDArray] | None = None,
    frequency: float = ESS_SOURCE_FREQUENCY,
) -> CountRate:
    """Return the average and the peak rate a monitor counts, from a map of the beam on it.

    Each bin of the map is in n/s, averaged over the pulses. Weighted by the efficiency at its
    wavelength, it is in counts/s; summed over wavelength, a time profile. Divided by the
    frequency and by the width of its time bin, a bin of that profile is the rate while the
    pulse passes it.

    Parameters
    ----------
    intensity:
        The map, in n/s per bin, with the shape (time bins, wavelength bins).
    bins:
        Its bin edges, ``"toa"`` and ``"wavelength"``, in that order.
    efficiency:
        The efficiency ε of the monitor at a wavelength in Å, applied to the centers of the
        wavelength bins. If ``None``, 1: the rate of neutrons through the opening.
    frequency:
        The pulse frequency of the source, in Hz.

    Returns
    -------
    :
        The average and the peak rate, and the time of the peak.
    """
    time_edges = bins["toa"].to(unit="s").values
    wavelength_centers = sc.midpoints(bins["wavelength"]).to(unit="Å").values
    counted = intensity if efficiency is None else intensity * efficiency(wavelength_centers)
    profile = counted.sum(axis=1)  # counts/s per time bin, averaged over the pulses
    instantaneous = profile / frequency / np.diff(time_edges)  # counts/s while the pulse passes
    peak_bin = int(np.argmax(instantaneous))
    peak_time = float(sc.midpoints(bins["toa"]).to(unit="ms").values[peak_bin])
    return CountRate(
        average=float(profile.sum()), peak=float(instantaneous[peak_bin]), peak_time=peak_time
    )
    # --8<-- [end:count_rate]
