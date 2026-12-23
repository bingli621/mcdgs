"""The ESS butterfly moderator, and the pulse and the band of the ESS source."""

from dataclasses import dataclass
from typing import Any

from ...utils import speed_from_wavelength
from ..base import Component

ESS_SOURCE_FREQUENCY = 14  # Hz, the pulse frequency
ESS_SOURCE_LENGTH = 3.5e-3  # s, the pulse length
# the widest band the source simulates: the band is clipped to it
L_MIN = 0.1  # Å
L_MAX = 10.0  # Å


def ess_wavelength_band(
    lambda0: float | None, path: float, l_min: float = L_MIN, l_max: float = L_MAX
) -> tuple[float, float]:
    """Return the wavelength band an ESS source simulates around ``lambda0``.

    The band is the wavelengths that reach the sample in one source period plus the pulse
    length, centered on ``lambda0`` and clipped to ``l_min`` and ``l_max``.

    Parameters
    ----------
    lambda0:
        Central wavelength, in Å, or ``None`` for the white beam, the whole of ``l_min`` to
        ``l_max``.
    path:
        The flight path from the source to the sample, in m.
    l_min, l_max:
        The widest band, in Å.

    Returns
    -------
    :
        ``Lmin`` and ``Lmax`` of the source, in Å.

    Raises
    ------
    ValueError
        If the clipped band is empty: ``lambda0`` is half the band or more outside ``l_min`` to
        ``l_max``.

    Examples
    --------
    >>> [round(wavelength, 3) for wavelength in ess_wavelength_band(2.0, 163.8)]
    [1.095, 2.905]
    """
    if lambda0 is None:
        return (l_min, l_max)
    # h / m_n = 3956.034 m·Å/s, Planck's constant over the neutron mass: a neutron of
    # wavelength λ in Å flies at h / (m_n λ) m/s, so the one of 1 Å at 3956.034 m/s
    h_over_m_n = speed_from_wavelength(1.0)  # m·Å/s
    # t = L λ m_n / h, so Δλ = (h / m_n) (1 / f + pulse length) / L
    half_band = 0.5 * h_over_m_n * (1 / ESS_SOURCE_FREQUENCY + ESS_SOURCE_LENGTH) / path  # Å
    start, stop = max(l_min, lambda0 - half_band), min(l_max, lambda0 + half_band)
    if start >= stop:
        raise ValueError(f"lambda0 = {lambda0} Å leaves no band between {l_min} and {l_max} Å")
    return (start, stop)


@dataclass(kw_only=True, repr=False)  # repr: Component's
class ESS_butterfly(Component):
    """The ESS butterfly moderator, as McStas ``ESS_butterfly``.

    Name and instance keywords (``name``, ``at``, ...) are as in :class:`.Component`.

    Parameters
    ----------
    Lmin, Lmax:
        Wavelength band simulated in Å, or the instrument parameters that provide it.
    sector:
        Sector of the beamline, "N", "S", "E" or "W".
    beamline:
        Beamline number in the sector, 1 to 10 or 11 depending on the sector.
    acc_power:
        Accelerator power in MW.
    yheight:
        Moderator height in m, 0.03 or 0.06.
    cold_frac:
        Fraction of the events emitted from the cold moderator, 0 to 1.
    dist:
        Distance in m from the source to the focusing rectangle, at (0, 0, ``dist``).
    focus_xw, focus_yh:
        Width and height of the focusing rectangle in m.
    n_pulses:
        Number of pulses simulated; 0 and 1 are one pulse.
    c_performance, t_performance:
        Factors on the cold and the thermal brilliance, > 0.
    target_index:
        Index of the component to focus on, relative to this one (+1 is the next); McStas then
        computes ``dist`` from it. 0 uses ``dist``.
    tmax_multiplier:
        Maximum emission time, in units of the ESS pulse duration.
    tfocus_dist:
        Position in m of the time-focusing window along z. 0 is no time focusing.
    tfocus_time, tfocus_width:
        Time and width of the time-focusing window in s.

    Notes
    -----
    ``Lmin`` and ``Lmax`` are required, as in McStas. ``sector``, ``beamline`` and
    ``acc_power`` default to ``"W"``, 7 and 2 MW; every other default is McStas's.

    Examples
    --------
    >>> source = ESS_butterfly(
    ...     name="source",
    ...     sector="W",
    ...     beamline=7,
    ...     acc_power=2,
    ...     yheight=0.03,
    ...     cold_frac=0.3,
    ...     dist=2,
    ...     focus_xw=0.095,
    ...     focus_yh=0.035,
    ...     n_pulses=1,
    ...     Lmin=0.1,
    ...     Lmax=10.0,
    ... )
    >>> source.mcstas_parameters()["sector"]
    'W'
    """

    Lmin: float | str
    Lmax: float | str
    sector: str = "W"
    beamline: int = 7
    acc_power: float = 2
    yheight: float = 0.03
    cold_frac: float = 0.5
    dist: float = 0
    focus_xw: float = 0
    focus_yh: float = 0
    n_pulses: int = 1
    c_performance: float = 1
    t_performance: float = 1
    target_index: int = 0
    tmax_multiplier: float = 3
    tfocus_dist: float = 0
    tfocus_time: float = 0
    tfocus_width: float = 0

    @property
    def frequency(self) -> float:
        """Pulse frequency in Hz, for an instrument's choppers to be phased to.

        McStas fixes it at 14 Hz (``ESS_SOURCE_FREQUENCY`` in ess_source-lib.h), so it is read
        only, and no McStas parameter.
        """
        return ESS_SOURCE_FREQUENCY

    @property
    def pulse_length(self) -> float:
        """Pulse length in s, for an instrument's choppers to be phased to.

        3.5 ms, ``ESS_SOURCE_LENGTH``. It is read only, and no McStas parameter: McStas's own
        pulse, ``ESS_SOURCE_DURATION`` in ess_source-lib.h, is 2.857 ms.
        """
        return ESS_SOURCE_LENGTH

    def mcstas_parameters(self) -> dict[str, Any]:
        """Return the McStas parameters, once ``sector`` is checked.

        Returns
        -------
        :
            The fields.

        Raises
        ------
        ValueError
            If ``sector`` is not N, S, E or W.
        """
        if self.sector not in ("N", "S", "E", "W"):
            raise ValueError(f"{self.name}: sector {self.sector!r} is not 'N', 'S', 'E' or 'W'")
        return super().mcstas_parameters()
