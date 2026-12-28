"""The chopper acceptance diagram of any :class:`.Instrument`.

scippneutron's chopper cascade (:mod:`scippneutron.tof.chopper_cascade`) follows the outline of
a pulse, a polygon in time and wavelength, through the choppers: each one cuts away what reaches
it while it is closed. Moved back to the source, the polygon left after each chopper shows which
times and wavelengths it accepts, and the last one what the whole cascade lets through (J.R.D.
Copley, https://doi.org/10.1016/S0168-9002(03)01731-5).

It takes the same choppers at the same distances as :func:`.build_tof`, through
:func:`.get_choppers`. The pulse is a rectangle: from 0 to the source's pulse length, over the
source's band (:func:`.wavelength_band`), unless given, and repeated for ``n_pulses``, 1 by
default. An ISIS moderator has no pulse length: its pulse tails off over ms, so the time it ends
must be given.
Unlike tof it has no neutrons, so it is exact and fast, but it does not show the shape of the
pulse.
"""

import math

import matplotlib.pyplot as plt
import numpy as np
import scipp as sc
from matplotlib.figure import Figure
from matplotlib.patches import Polygon
from numpy.typing import NDArray
from scippneutron.chopper.disk_chopper import DiskChopper
from scippneutron.tof.chopper_cascade import Chopper, FrameSequence

from mcdgs.core import Instrument, speed_from_wavelength
from mcdgs.core.components import ESS_butterfly

from .builder import distances_from_source, get_choppers, wavelength_band


def chopper_cascade(
    instrument: Instrument,
    *,
    wavelength_min: float | None = None,
    wavelength_max: float | None = None,
    time_min: float | None = None,
    time_max: float | None = None,
    n_pulses: int = 1,
) -> tuple[FrameSequence, list[str]]:
    """Follow the pulse of an instrument through its choppers.

    Parameters
    ----------
    instrument:
        The instrument, at its current parameters.
    wavelength_min, wavelength_max:
        Band of the pulse, in Å. ``None`` takes the source's (:func:`.wavelength_band`).
    time_min, time_max:
        Times at the source the pulse starts and ends, in s. ``None`` takes 0 or the
        ``pulse_length`` of an ``ESS_butterfly``; an ISIS moderator needs ``time_max``.
    n_pulses:
        Number of pulses, one source period apart.

    Returns
    -------
    :
        The frames: the pulse at the source, then the one after each chopper, in beam order;
        and the name of each frame, ``"source"`` then the choppers'.

    Raises
    ------
    ValueError
        If the instrument has no source, ``ESS_butterfly``, ``Polygon_ESS_butterfly`` or
        ``Commodus_I3``, or more than one; if a chopper is parked; if the source is a
        ``Commodus_I3`` and ``time_max`` is not given; or if the pulse ends before it starts.
    """
    source, _ = distances_from_source(instrument)
    params = instrument.instr_params.numbers()
    band = wavelength_band(source, params)
    l_min = band[0] if wavelength_min is None else float(wavelength_min)
    l_max = band[1] if wavelength_max is None else float(wavelength_max)
    frequency = sc.scalar(float(source.frequency), unit="Hz")
    t_min = 0.0 if time_min is None else float(time_min)
    if time_max is not None:
        t_max = float(time_max)
    elif isinstance(source, ESS_butterfly):
        t_max = source.pulse_length
    else:
        raise ValueError(
            f"{instrument.name}: the {source.component_name} has no pulse length, give time_max"
        )
    if t_max <= t_min:
        raise ValueError(f"the pulse ends at {t_max} s, not after it starts at {t_min} s")

    disks = get_choppers(instrument)
    # the slowest neutron of the last pulse passes the last chopper by this time, in s
    last_distance = max((sc.norm(d.axle_position).value for d in disks.values()), default=0.0)
    t_end = (n_pulses - 1) / frequency.value + t_max
    t_end += last_distance / speed_from_wavelength(l_max)
    choppers = [_openings(disk, t_min, t_end) for disk in disks.values()]

    pulse = FrameSequence.from_source_pulse(
        time_min=sc.scalar(t_min, unit="s"),
        time_max=sc.scalar(t_max, unit="s"),
        wavelength_min=sc.scalar(l_min, unit="angstrom"),
        wavelength_max=sc.scalar(l_max, unit="angstrom"),
        npulses=n_pulses,
        pulse_period=1 / frequency,
    )
    return pulse.chop(choppers), ["source", *disks]


def _openings(disk: DiskChopper, t_start: float, t_end: float) -> Chopper:
    """Return the openings of a disk chopper from ``t_start`` to ``t_end``, as a cascade chopper.

    The openings of one rotation, repeated every rotation over the time from ``t_start`` to
    ``t_end``. :meth:`DiskChopper.time_offset_open` and :meth:`Chopper.from_disk_chopper`
    repeat them per source period instead, so they need a frequency that is a whole multiple or
    fraction of the source's; the pulse-shaping choppers of T-Rex, at 13.5 times 14 Hz, are not.
    Their opening times also follow the delay, so they need not start within the first period.

    Parameters
    ----------
    disk:
        The scippneutron disk chopper.
    t_start:
        Earliest time a neutron reaches the chopper, in s.
    t_end:
        Latest time a neutron reaches the chopper, in s.

    Returns
    -------
    :
        The chopper, at the distance of the disk's axle.
    """
    period = 1 / abs(disk.frequency.to(unit="Hz").value)  # s, one rotation
    # the edge that passes the beam first opens a slit, as in time_offset_open and _close
    first_edge, last_edge = (
        (disk.slit_begin, disk.slit_end) if disk.is_clockwise else (disk.slit_end, disk.slit_begin)
    )
    # scippneutron gives the rotation before as well, then this one: keep this one
    n_slits = first_edge.sizes["slit"]
    t_open = disk.time_offset_angle_at_beam(angle=first_edge).to(unit="s")["slit", n_slits:]
    t_close = disk.time_offset_angle_at_beam(angle=last_edge).to(unit="s")["slit", n_slits:]
    first = math.floor((t_start - t_close.max().value) / period)
    last = math.ceil((t_end - t_open.min().value) / period)
    shifts = sc.arange("rotation", first, last + 1) * sc.scalar(period, unit="s")
    return Chopper(
        distance=sc.norm(disk.axle_position),
        time_open=(shifts + t_open).flatten(to=t_open.dim),
        time_close=(shifts + t_close).flatten(to=t_close.dim),
    )


def acceptance_vertices(
    instrument: Instrument,
    *,
    wavelength_min: float | None = None,
    wavelength_max: float | None = None,
    time_min: float | None = None,
    time_max: float | None = None,
    n_pulses: int = 1,
) -> dict[str, list[NDArray[np.float64]]]:
    """Return the vertices of what each chopper lets through, by time at the source and wavelength.

    These are the polygons that :func:`acceptance_diagram` draws.

    Parameters
    ----------
    instrument:
        The instrument, at its current parameters.
    wavelength_min, wavelength_max, time_min, time_max, n_pulses:
        The pulse, as for :func:`chopper_cascade`: wavelengths in Å, times in s.

    Returns
    -------
    :
        The polygons left after the source and after each chopper, by its name, in beam order.
        Each is an array with a row for each vertex: the time it leaves the source, in ms, and its
        wavelength, in Å.

    Examples
    --------
    The last chopper of SimpleDGS lets three wavelengths through:

    >>> from mcdgs.instruments.simple_dgs.model import SimpleDGS, SimpleDGSCtrlParams
    >>> vertices = acceptance_vertices(SimpleDGS(SimpleDGSCtrlParams(lambda0=2.0, rrm=4)))
    >>> list(vertices)
    ['source', 'bw', 'ps', 'mc']
    >>> [round(float(polygon[:, 1].mean()), 1) for polygon in vertices["mc"]]
    [1.6, 2.0, 2.4]
    """
    frames, names = chopper_cascade(
        instrument,
        wavelength_min=wavelength_min,
        wavelength_max=wavelength_max,
        time_min=time_min,
        time_max=time_max,
        n_pulses=n_pulses,
    )
    source = frames.frames[0].distance
    return {
        name: [
            np.stack(
                (
                    polygon.time.to(unit="ms").values,
                    polygon.wavelength.to(unit="angstrom").values,
                ),
                axis=1,
            )
            for polygon in frame.propagate_to(source).subframes
        ]
        for name, frame in zip(names, frames.frames, strict=True)
    }


def acceptance_diagram(
    instrument: Instrument,
    *,
    wavelength_min: float | None = None,
    wavelength_max: float | None = None,
    time_min: float | None = None,
    time_max: float | None = None,
    n_pulses: int = 1,
) -> tuple[Figure, dict[str, list[NDArray[np.float64]]]]:
    """Draw the chopper acceptance diagram of an instrument, and return it with its vertices.

    The pulse at the source and what each chopper accepts of it, moved back to the source,
    time on x and wavelength on y. Each chopper is drawn over the ones before it, in turbo from the
    source to the last chopper, so the last color is what reaches the end of the cascade. The
    title is the instrument's :meth:`.Instrument.running_conditions`.

    Parameters
    ----------
    instrument:
        The instrument, at its current parameters.
    wavelength_min, wavelength_max:
        Band of the pulse, in Å. ``None`` takes the source's (:func:`.wavelength_band`).
    time_min, time_max:
        Times at the source the pulse starts and ends, in s. ``None`` takes 0 or the
        ``pulse_length`` of an ``ESS_butterfly``; an ISIS moderator needs ``time_max``.
    n_pulses:
        Number of pulses, one source period apart.

    Returns
    -------
    :
        The figure, and the vertices of the polygons in it, as :func:`acceptance_vertices` gives
        them.

    Raises
    ------
    ValueError
        If the instrument has no source, ``ESS_butterfly``, ``Polygon_ESS_butterfly`` or
        ``Commodus_I3``, or more than one; if a chopper is parked; if the source is a
        ``Commodus_I3`` and ``time_max`` is not given; or if the pulse ends before it starts.
    """
    vertices = acceptance_vertices(
        instrument,
        wavelength_min=wavelength_min,
        wavelength_max=wavelength_max,
        time_min=time_min,
        time_max=time_max,
        n_pulses=n_pulses,
    )
    disks = get_choppers(instrument)
    colors = plt.get_cmap("turbo")(np.linspace(0, 1, len(vertices)))

    fig, ax = plt.subplots(figsize=(8, 5), layout="constrained")
    for (name, polygons), color in zip(vertices.items(), colors, strict=True):
        label = name
        if name in disks:
            label += f" ({sc.norm(disks[name].axle_position).value:.2f} m)"
        ax.plot([], [], color=color, linewidth=6, label=label)  # one legend entry per frame
        for polygon in polygons:
            ax.add_patch(Polygon(polygon, closed=True, color=color))
    ax.autoscale_view()
    ax.set_xlabel("Time at the source (ms)")
    ax.set_ylabel("Wavelength (Å)")
    ax.set_title(instrument.running_conditions(), wrap=True)  # a long one on two lines
    ax.grid(True, linewidth=0.5, alpha=0.5)
    ax.legend(loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
    return fig, vertices
