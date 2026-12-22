"""The moderators of ISIS, from a table of their beamline."""

import re
from dataclasses import dataclass
from pathlib import Path

from ..base import Component

# the pulse frequency of each ISIS target station, in Hz: TS1 takes 4 of the 5 pulses of the
# 50 Hz synchrotron, TS2 the fifth
ISIS_FREQUENCIES = {"TS1": 40.0, "TS2": 10.0}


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
