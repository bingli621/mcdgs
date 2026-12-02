"""The neutron sources: the ESS butterfly moderator, and the moderators of ISIS."""

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .base import Component

# the pulse frequency of each ISIS target station, in Hz: TS1 takes 4 of the 5 pulses of the
# 50 Hz synchrotron, TS2 the fifth
ISIS_FREQUENCIES = {"TS1": 40.0, "TS2": 10.0}
ESS_SOURCE_FREQUENCY = 14  # Hz, the pulse frequency
ESS_SOURCE_LENGTH = 3.5e-3  # s, the pulse length
# the widest band the source simulates: the band is clipped to it
L_MIN = 0.1  # Å
L_MAX = 10.0  # Å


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


@dataclass(kw_only=True, repr=False)  # repr: Component's
class Commodus_I3(Component):
    """An ISIS moderator, from a table of its beamline, as McStas ``Commodus_I3``.

    The table, ``Face``, is a McStas data file of an MCNP tally of the neutrons leaving the
    moderator toward one beamline of target station 1 or 2: their intensity in energy and
    emission time. Each neutron gets an energy in ``E0`` to ``E1`` and an emission time from it,
    and leaves the moderator face toward the focusing rectangle. Intensities are per µA of
    proton current. Name and instance keywords (``name``, ``at``, ...) are as in
    :class:`.Component`.

    Parameters
    ----------
    Face:
        File name of the table, which McStas also finds among its own data files.
    E0, E1:
        Energy band simulated in meV, or the instrument parameters that provide it. A negative
        value is a wavelength, in Å.
    modPosition:
        Where the neutrons start: 0 at the moderator, 1 at the shutter insert.
    dist:
        Distance in m from the moderator face to the focusing rectangle. Negative takes the
        distance in the table.
    verbose:
        1 prints debugging information.
    beamcurrent:
        Proton current in µA.
    modXsize, modZsize:
        Width and height of the moderator face in m.
    xw, yh:
        Width and height of the focusing rectangle in m.

    Notes
    -----
    ``E0`` and ``E1`` are required, as in McStas. Every default is McStas's.

    Examples
    --------
    >>> source = Commodus_I3(
    ...     name="source",
    ...     Face="Let_TS2_HydroMod_Upgrade2021_8cmThick.mcstas",
    ...     E0="emin",
    ...     E1="emax",
    ...     dist=1.68,
    ...     xw=0.04,
    ...     yh=0.09,
    ... )
    >>> parameters = source.mcstas_parameters()
    >>> parameters["E0"], parameters["modXsize"], parameters["beamcurrent"]
    ('emin', 0.12, 1)
    """

    Face: str = "TS1_S04_Merlin.mcstas"
    E0: float | str
    E1: float | str
    modPosition: int = 0
    dist: float = 1.7
    verbose: int = 0
    beamcurrent: float = 1
    modXsize: float = 0.12
    modZsize: float = 0.12
    xw: float = 0.094
    yh: float = 0.094

    @property
    def target_station(self) -> str:
        """The ISIS target station of the table, ``"TS1"`` or ``"TS2"``, from its file name.

        Raises
        ------
        ValueError
            If the file name of ``Face`` names neither target station, or both.
        """
        stations = set(re.findall(r"TS[12](?!\d)", Path(self.Face).name))
        if len(stations) != 1:
            raise ValueError(
                f"{self.name}: the table {self.Face!r} names no one target station, TS1 or TS2"
            )
        return stations.pop()

    @property
    def frequency(self) -> float:
        """Pulse frequency in Hz, of :attr:`target_station`, for an instrument's choppers.

        It is read only, and no McStas parameter: McStas does not know it.
        """
        return ISIS_FREQUENCIES[self.target_station]
