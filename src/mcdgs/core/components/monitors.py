"""Monitors: Monitor_nD, and the time window and the options of its map of time and wavelength.

:func:`monitor_time_limits` gives the time window in which a band reaches a monitor, and
:func:`time_lambda_options` the ``options`` of a monitor that maps time against wavelength.
"""

import re
from dataclasses import dataclass
from typing import Any

from mcdgs.core.neutron import speed_from_wavelength
from mcdgs.core.utils import bins_from_limits

from .base import Component
from .sources.ess import ESS_SOURCE_LENGTH, L_MAX, L_MIN

# one axis of ``options`` as written here: ``<variable> limits=[<start> <stop>] bins=<bins>``
_AXIS = re.compile(r"(\w+)\s+limits=\[\s*(\S+)\s+(\S+)\s*\]\s+bins=(\d+)")
_CURVED_SHAPES = ("cylinder", "banana", "sphere")  # the shapes McStas centers on the sample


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


def time_lambda_options(
    distance: float,
    time_limits: tuple[float, float] | None,
    lambda_limits: tuple[float, float] | None,
    lambda_resolution: float,
    time_resolution: float,
) -> str:
    """Return the ``options`` of a monitor that records one 2D map of time against wavelength.

    Parameters
    ----------
    distance:
        Flight path from the moderator to the monitor, in m.
    time_limits:
        Start and stop of the time axis, in s. ``None`` takes them from
        :func:`monitor_time_limits` at ``distance``, for ``lambda_limits`` and a pulse of
        ``ESS_SOURCE_LENGTH``.
    lambda_limits:
        Start and stop of the wavelength axis, in Å. ``None`` takes the widest band the source
        simulates, ``L_MIN`` to ``L_MAX``.
    lambda_resolution:
        Width of a wavelength bin, in Å. The axis has the fewest bins that cover
        ``lambda_limits``, see :func:`.bins_from_limits`.
    time_resolution:
        Width of a time bin, in s, likewise.

    Returns
    -------
    :
        Such as ``"time limits=[0.0016 0.0078] bins=124 lambda limits=[1.095 2.915] bins=91"``.
    """
    if lambda_limits is None:
        lambda_limits = (L_MIN, L_MAX)
    if time_limits is None:
        time_limits = monitor_time_limits(distance, lambda_limits, ESS_SOURCE_LENGTH)
    t_start, t_stop, t_bins = bins_from_limits(time_limits, time_resolution)
    l_start, l_stop, l_bins = bins_from_limits(lambda_limits, lambda_resolution)
    return (  # time in s, lambda in Å: one 2D map
        f"time limits=[{t_start} {t_stop}] bins={t_bins} "
        f"lambda limits=[{l_start} {l_stop}] bins={l_bins}"
    )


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
