"""Monitors: Monitor_nD, and what its ``options`` say of its axes.

:func:`monitor_options` writes the axes of a monitor, of any variable, and
:func:`monitor_time_limits` gives the time window in which a band reaches it.
"""

import math
import re
from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

from mcdgs.core.neutron import speed_from_wavelength

from .base import Component
from .sources.ess import ESS_SOURCE_LENGTH

# one axis of ``options`` as :func:`monitor_options` writes it: ``<variable> limits=[<start> <stop>] bins=<bins>``
_AXIS = re.compile(r"(\w+)\s+limits=\[\s*(\S+)\s+(\S+)\s*\]\s+bins=(\d+)")
_CURVED_SHAPES = ("cylinder", "banana", "sphere")  # the shapes McStas centers on the sample

type MonitorAxes = Mapping[str, tuple[tuple[float, float] | None, float]]
"""The axes of a monitor by variable, each as its range, start and stop, and its step."""


def monitor_time_limits(
    distance: float, lambda_limits: tuple[float, float], pulse_length: float
) -> tuple[float, float]:
    """Return the time window in which a band of the source reaches a monitor.

    The window runs from the fastest neutron of the band, leaving at the start of the pulse, to
    the slowest, leaving at its end.

    Parameters
    ----------
    distance:
        Flight path from the moderator to the monitor, in m.
    lambda_limits:
        Start and stop of the band, in Å. The start must be above 0 Å.
    pulse_length:
        Time over which the neutrons leave the moderator, in s.

    Returns
    -------
    :
        Start and stop of the window, in s.
    """
    l_start, l_stop = lambda_limits
    t_start = distance / speed_from_wavelength(l_start)
    t_stop = distance / speed_from_wavelength(l_stop) + pulse_length
    return (t_start, t_stop)


def monitor_options(
    axes: MonitorAxes,
    distance: float | None = None,
    pulse_length: float = ESS_SOURCE_LENGTH,
) -> str:
    """Return the ``options`` of a :class:`Monitor_nD` that records ``axes``.

    One axis makes a spectrum, two a 2D map. Each axis starts at the start of its range and has the
    fewest bins, each as wide as its step, that cover the range, so its stop moves up to the end of
    the last bin, by less than one bin.

    Parameters
    ----------
    axes:
        Range, start and stop, and step of each axis, by variable, as McStas names it and in its
        unit: ``"time"`` in s, ``"lambda"`` in Å, ``"energy"`` in meV, ``"x"`` and ``"y"`` in m,
        ``"hdiv"`` and ``"vdiv"`` in deg, and so on. McStas ignores, with a warning, a name it does
        not know. The range of ``"time"`` may be ``None``: it then covers the times at which the
        wavelengths of ``"lambda"`` reach the monitor, see :func:`monitor_time_limits`.
    distance:
        Flight path from the moderator to the monitor, in m, for a ``"time"`` without a range.
    pulse_length:
        Time over which the neutrons leave the moderator, in s, likewise.

    Returns
    -------
    :
        The axes, with every digit of their limits, as :attr:`Monitor_nD.bin_limits` reads them.

    Raises
    ------
    ValueError
        If a step is not positive, a stop is not above its start, or an axis has no range and it
        does not follow from ``"lambda"`` and ``distance``.

    Examples
    --------
    >>> monitor_options({"energy": ((0.0, 1.1), 0.5)})  # 2.2 bins: 3, up to 1.5
    'energy limits=[0.0 1.5] bins=3'
    >>> monitor_options({"hdiv": ((-3.0, 3.0), 0.5), "vdiv": ((-2.0, 2.0), 0.5)})
    'hdiv limits=[-3.0 3.0] bins=12 vdiv limits=[-2.0 2.0] bins=8'
    """
    options = []
    for variable, (limits, step) in axes.items():
        if limits is None:
            wavelengths, _ = axes.get("lambda", (None, None))
            if variable != "time" or wavelengths is None or distance is None:
                raise ValueError(
                    f"{variable}: give its range; only that of time can be None, with a range of "
                    "lambda and the distance of the monitor"
                )
            limits = monitor_time_limits(distance, wavelengths, pulse_length)
        start, stop = limits
        if step <= 0 or stop <= start:
            raise ValueError(
                f"{variable}: need stop > start and a positive step, not {limits} and {step}"
            )
        bins = math.ceil((stop - start) / step - 1e-9)  # an exact multiple is not one more
        last = start + bins * step
        if not math.isclose(last, stop, rel_tol=1e-9):  # an exact multiple keeps the stop given
            stop = last
        options.append(f"{variable} limits=[{start} {stop}] bins={bins}")
    return " ".join(options)


@dataclass(kw_only=True, repr=False)  # repr: Component's
class Monitor_nD(Component):
    """A general monitor of 0D, 1D or 2D signals or event lists, as McStas ``Monitor_nD``.

    What it records, and its shape, are set by ``options`` (see the McStas documentation).
    Name and instance keywords (``name``, ``at``, ...) are as in :class:`.Component`. The
    McStas parameters left out here (the user variables ``user0`` and ``user4`` to ``user9``, and
    their names) keep McStas's defaults.

    Parameters
    ----------
    xwidth, yheight, zdepth:
        Width, height and thickness of the detector in m. ``xwidth`` is the diameter of a
        disk, sphere, cylinder or banana.
    xmin, xmax, ymin, ymax, zmin, zmax:
        Lower and upper bounds of the opening in m, in place of the width, height and
        thickness.
    bins:
        Number of bins of every variable. 0 uses those in ``options``.
    min, max:
        Range of every variable, in its unit. The defaults use those in ``options``.
    restore_neutron:
        1 leaves the neutron unchanged, as the ``parallel`` option; 0 does not.
    radius:
        Radius of a sphere, cylinder or banana in m. 0 uses ``xwidth``.
    options:
        What to record and the shape, such as ``"lambda limits=[0.5 5] bins=50"``. If ``None``,
        it is unset.
    filename:
        Output file name, in place of the ``file=`` option. If ``None``, McStas names it.
    geometry:
        OFF or PLY file of a detector of any shape. If ``None``, there is none.
    nowritefile:
        1 writes no file; 0 does.
    nexus_bins:
        NeXus output only: -1 stores no bin information, 0 stores it for event lists, 1 for any
        monitor.
    user1, user2, user3:
        A user variable of the instrument (:attr:`.Instrument.user_vars`) recorded as ``user1``,
        ``user2`` or ``user3`` of ``options``. If ``None``, none, and McStas is not given it.
    username1, username2, username3:
        Their names in the output. If ``None``, McStas's.

    Attributes
    ----------
    bin_limits:
        Start, stop and number of bins of each axis in ``options``, by variable.
    curved_radius:
        Radius of a cylinder, sphere or banana in m; ``None`` for a flat monitor.

    Notes
    -----
    Every default is McStas's; ``None`` is McStas's unset string, ``"NULL"``.

    Examples
    --------
    >>> lambda_monitor = Monitor_nD(
    ...     name="lambda_monitor",
    ...     xwidth=0.1,
    ...     yheight=0.1,
    ...     options="lambda limits=[0.5 5] bins=50",
    ... )
    >>> lambda_monitor.mcstas_parameters()["options"]
    'lambda limits=[0.5 5] bins=50'
    >>> lambda_monitor.bin_limits
    {'lambda': (0.5, 5.0, 50)}
    """

    xwidth: float = 0
    yheight: float = 0
    zdepth: float = 0
    xmin: float = 0
    xmax: float = 0
    ymin: float = 0
    ymax: float = 0
    zmin: float = 0
    zmax: float = 0
    bins: int = 0
    min: float = -1e40
    max: float = 1e40
    restore_neutron: int = 0
    radius: float = 0
    options: str | None = None
    filename: str | None = None
    geometry: str | None = None
    nowritefile: int = 0
    nexus_bins: int = 0
    user1: str | None = None
    user2: str | None = None
    user3: str | None = None
    username1: str | None = None
    username2: str | None = None
    username3: str | None = None

    def mcstas_parameters(self) -> dict[str, Any]:
        """Return the McStas parameters, without the user variables left unset.

        A user variable that is ``None``, and its name, are not given, so the instrument file of
        a monitor without them is as before they were fields.

        Returns
        -------
        :
            Values by McStas parameter name.
        """
        unset = {
            name
            for i in (1, 2, 3)
            for name in (f"user{i}", f"username{i}")
            if getattr(self, name) is None
        }
        return {k: v for k, v in super().mcstas_parameters().items() if k not in unset}

    @property
    def bin_limits(self) -> dict[str, tuple[float, float, int]]:
        """Start, stop and number of bins of each axis in ``options``, by variable.

        Reads every axis written as ``<variable> limits=[<start> <stop>] bins=<bins>``, in the
        order of ``options``, such as ``{"time": (0.01, 0.1, 1800), "lambda": (0.1, 10.0, 495)}``.
        An axis written in another form McStas accepts (``bins`` before ``limits``, or no
        ``limits``) is left out. Empty if ``options`` is ``None`` or has no such axis.
        """
        return {
            variable: (float(start), float(stop), int(bins))
            for variable, start, stop, bins in _AXIS.findall(self.options or "")
        }

    @property
    def curved_radius(self) -> float | None:
        """Radius of a cylinder, sphere or banana in m; ``None`` for a flat monitor.

        As McStas: the shape is curved if ``options`` names one of them, or if ``radius`` is
        set; the radius is ``radius``, else half ``xwidth``, else half ``zdepth``. A curved
        monitor is centered on the scattering point, so a neutron reaches it that far from its
        position.
        """
        curved = self.radius != 0 or any(shape in (self.options or "") for shape in _CURVED_SHAPES)
        if not curved:
            return None
        return self.radius or (self.xwidth / 2 if self.xwidth else self.zdepth / 2)

    @property
    def lists_pixels(self) -> bool:
        """Whether it lists each neutron with its pixel, as a detector does.

        True if ``options`` records ``pixel`` in a ``list``, which
        :func:`mcdgs.mcstas.reader.read_pixels` needs; a monitor that histograms is False.
        """
        options = self.options or ""
        return "pixel" in options and "list" in options
