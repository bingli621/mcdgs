"""The count rates of a beam monitor, printed, for any instrument.

:func:`print_rates` prints the rates of :func:`.count_rate` for the flux, and for an example monitor
with ε = C λ. The beam monitor diagnostic of each instrument gives its own map.
"""

from collections.abc import Mapping

import scipp as sc
from numpy.typing import NDArray

from mcdgs.core.components.sources.ess import ESS_SOURCE_FREQUENCY
from mcdgs.reduction.count_rate import count_rate

# 1/Å: C of the example efficiency ε = C λ, 1e-4 at 2 Å, within the 1e-5 to 1e-3 of beam
# monitors
EFFICIENCY_PER_ANGSTROM = 5e-5
DEAD_TIME = 100e-9  # s: the dead time of the example monitor


def print_rates(intensity: NDArray, bins: Mapping[str, sc.Variable], area: float) -> None:
    """Print the rates of the flux, and of the example monitor with ε = C λ.

    Parameters
    ----------
    intensity, bins:
        The map and its bin edges, as in :func:`.count_rate`.
    area:
        The opening of the monitor, in cm².
    """
    flux = count_rate(intensity, bins)
    print(
        f"flux: {flux.average:.3g} n/s, {flux.average / ESS_SOURCE_FREQUENCY:.3g} n per pulse, "
        f"{flux.average / area:.3g} n/s/cm², peak {flux.peak:.3g} n/s at {flux.peak_time:.2f} ms"
    )
    counted = count_rate(intensity, bins, lambda wavelength: EFFICIENCY_PER_ANGSTROM * wavelength)
    print(
        f"ε = {EFFICIENCY_PER_ANGSTROM:g} λ/Å: {counted.average:.3g} counts/s, "
        f"peak {counted.peak:.3g} counts/s at {counted.peak_time:.2f} ms, "
        f"peak × dead time {counted.peak * DEAD_TIME:.3g}"
    )
