"""The region of (inverse velocity, emission time) that the choppers of T-Rex let through.

``Polygon_ESS_butterfly``, the masked source, draws its neutrons from this region only.
:func:`transmit_train` computes it disk by disk, as chopper-lib's
``chopper_polygon_set_transmit_train_depth`` does for the component, from the train of
:func:`numeric_train` and the rectangle of :func:`sampled_rectangle`. :func:`read_region` and
:func:`read_emission_depth` read what the component wrote in a run, and :func:`draw_region` and
:func:`frame_rectangle` draw a region against the emission time and the wavelength.

:mod:`.diagnostics.trex.mask_a_source` and :mod:`.diagnostics.trex.mask_validation` share it.
"""

import json
import math
import re
from collections.abc import Sequence
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Polygon as PolygonPatch
from matplotlib.patches import Rectangle
from numpy.typing import NDArray

from mcdgs.core import speed_from_wavelength
from mcdgs.core.components.sources.chopper_train import ChopperTrainParameters
from mcdgs.diagnostics.trex.to_sample_monitor import TRexToSampleMonitor

H_OVER_M_N = speed_from_wavelength(1.0)  # m·Å/s: λ in Å is h/m_n times 1/v in s/m

# a polygon of the region: its vertices in order, (inverse velocity in s/m, emission time in s)
Polygon = NDArray[np.float64]


def numeric_train(instrument: TRexToSampleMonitor) -> list[ChopperTrainParameters]:
    """Return the chopper train of a masked T-Rex with its speeds and delays as numbers.

    Parameters
    ----------
    instrument:
        T-Rex, whose masked source is to be read: with ``source_masked`` or without.

    Returns
    -------
    :
        The ``choppers`` of the source, with ``speed`` and ``delay`` the values of the instrument
        parameters they name.

    Raises
    ------
    TypeError
        If the source has no chopper train.
    """
    train = instrument.source.choppers
    if not train:
        raise TypeError(f"{instrument.name}: the source has no chopper train")
    values = instrument.numeric_instr_params()
    return [
        {  # type: ignore[typeddict-item]  # every key of the disk, two of them replaced
            **disk,
            "speed": values[disk["speed"]] if isinstance(disk["speed"], str) else disk["speed"],
            "delay": values[disk["delay"]] if isinstance(disk["delay"], str) else disk["delay"],
        }
        for disk in train
    ]


def opening_times(disk: ChopperTrainParameters) -> list[tuple[float, float]]:
    """Return when each opening of a disk is on the beam, in its first turn, as chopper-lib does.

    The disk angle ``a`` is on the beam at ``delay + (beam - a) / (360 speed)``, and the
    ``aperture`` of the beam widens each opening by half of it on either side.

    Parameters
    ----------
    disk:
        The disk, with numbers for its ``speed`` and ``delay``.

    Returns
    -------
    :
        The start and end of each opening, in s.

    Examples
    --------
    >>> disk = {"speed": 10.0, "delay": 0.0, "beam": 0.0, "edges": [-18.0, 18.0], "path": 1.0,
    ...         "aperture": 0.0}
    >>> [(round(low, 6), round(high, 6)) for low, high in opening_times(disk)]
    [(-0.005, 0.005)]
    """
    speed, delay = float(disk["speed"]), float(disk["delay"])
    widen = disk["aperture"] / 2 / 360 / abs(speed) if disk["aperture"] > 0 else 0.0
    edges = disk["edges"]
    times = []
    for first, second in zip(edges[::2], edges[1::2], strict=True):
        low, high = sorted(
            delay + (disk["beam"] - angle) / 360 / speed for angle in (first, second)
        )
        times.append((low - widen, high + widen))
    return times


def clip_halfplane(polygon: Polygon, alpha: float, beta: float, c: float) -> Polygon:
    """Keep the part of a convex polygon where ``alpha a + beta t <= c``.

    Parameters
    ----------
    polygon:
        The vertices, in order, (inverse velocity, time).
    alpha, beta, c:
        The half-plane.

    Returns
    -------
    :
        The vertices of what is left, none if fewer than three.
    """
    kept = []
    count = len(polygon)
    for i in range(count):
        p, q = polygon[i], polygon[(i + 1) % count]
        dp = alpha * p[0] + beta * p[1] - c
        dq = alpha * q[0] + beta * q[1] - c
        if dp <= 0:
            kept.append(p)
        if (dp < 0 < dq) or (dq < 0 < dp):
            kept.append(p + dp / (dp - dq) * (q - p))
    return np.array(kept) if len(kept) >= 3 else np.empty((0, 2))


def polygon_area(polygon: Polygon) -> float:
    """Return the area of a polygon, in s²/m."""
    a, t = polygon[:, 0], polygon[:, 1]
    return float(abs(np.dot(a, np.roll(t, -1)) - np.dot(t, np.roll(a, -1))) / 2)


def transmit(
    polygons: Sequence[Polygon],
    disk: ChopperTrainParameters,
    emission_z: tuple[float, float],
    path_spread: float,
) -> list[Polygon]:
    """Keep what one disk lets through of a region, as chopper-lib's ``transmit_depth`` does.

    A neutron emitted at time ``t`` with inverse velocity ``a``, from ``z`` along the beam,
    reaches the disk at ``t + (path - z) a``, its path also up to ``path_spread`` longer. It passes
    if some such path reaches the disk while an opening is on the beam: between the line of the
    shortest path and the window's end, and that of the longest path and its start. Each convex
    polygon is cut by every opening of every turn it can reach, so the region stays a union of
    convex polygons.

    Parameters
    ----------
    polygons:
        The region, convex polygons of (inverse velocity, emission time).
    disk:
        The disk, with numbers for its ``speed`` and ``delay``.
    emission_z:
        The nearest and the furthest point the moderator emits from along the beam, in m.
    path_spread:
        The longest extra path through the guides to the disk, in m.

    Returns
    -------
    :
        What is left of the region.
    """
    period = 1 / abs(float(disk["speed"]))
    shortest = disk["path"] - emission_z[1]
    longest = disk["path"] - emission_z[0] + path_spread
    out = []
    for polygon in polygons:
        earliest = float(np.min(shortest * polygon[:, 0] + polygon[:, 1]))
        latest = float(np.max(longest * polygon[:, 0] + polygon[:, 1]))
        for low, high in opening_times(disk):
            for turn in range(
                math.floor((earliest - high) / period), math.ceil((latest - low) / period) + 1
            ):
                piece = clip_halfplane(polygon, shortest, 1.0, high + turn * period)
                if len(piece):
                    piece = clip_halfplane(piece, -longest, -1.0, -(low + turn * period))
                if len(piece) and polygon_area(piece) > 1e-12 * np.ptp(piece[:, 0]) * np.ptp(
                    piece[:, 1]
                ):
                    out.append(piece)
    return out


def sampled_rectangle(inverse_velocities: tuple[float, float], emission_end: float) -> Polygon:
    """Return the rectangle the source draws from: its inverse velocities, and 0 to ``emission_end``.

    Parameters
    ----------
    inverse_velocities:
        The band of the source, as inverse velocities in s/m: its ``Lmin`` and ``Lmax`` over
        :data:`H_OVER_M_N`.
    emission_end:
        The end of its emission, in s.

    Returns
    -------
    :
        Its vertices, counter-clockwise.
    """
    a0, a1 = inverse_velocities
    return np.array([[a0, 0.0], [a1, 0.0], [a1, emission_end], [a0, emission_end]])


def transmit_train(
    rectangle: Polygon,
    train: Sequence[ChopperTrainParameters],
    emission_z: tuple[float, float],
    path_spread_fraction: float,
) -> list[list[Polygon]]:
    """Follow the sampled rectangle through the disks, in the order of the train.

    Parameters
    ----------
    rectangle:
        The sampled rectangle, from :func:`sampled_rectangle`.
    train:
        The disks, with numbers for their ``speed`` and ``delay``.
    emission_z:
        As in :func:`transmit`.
    path_spread_fraction:
        The extra path to each disk, as a fraction of its ``path``.

    Returns
    -------
    :
        The region after each disk, one stage per disk.
    """
    stages: list[list[Polygon]] = []
    region = [rectangle]
    for disk in train:
        region = transmit(region, disk, emission_z, path_spread_fraction * disk["path"])
        stages.append(region)
    return stages


def region_area(region: Sequence[Polygon]) -> float:
    """Return the area of a region, in s²/m: its polygons do not overlap."""
    return sum(polygon_area(polygon) for polygon in region)


def read_region(folder: Path, name: str = "source") -> dict:
    """Read the region ``Polygon_ESS_butterfly`` writes, ``<name>.json`` in the run folder.

    Parameters
    ----------
    folder:
        The run folder.
    name:
        The name of the source component.

    Returns
    -------
    :
        The file, with ``polygons`` as a list of :data:`Polygon`.
    """
    region = json.loads((folder / f"{name}.json").read_text())
    region["polygons"] = [np.array(p["vertices"]) for p in region["polygons"]]
    return region


def read_emission_depth(folder: Path) -> tuple[float, float]:
    """Read from the log of a run how deep the moderator emits along the beam, in m.

    ``Polygon_ESS_butterfly`` prints, with ``emission_depth`` 1, ``emitting from A m to B m along
    the beam``.

    Parameters
    ----------
    folder:
        The run folder, with ``mcrun.log``.

    Returns
    -------
    :
        ``A`` and ``B``.

    Raises
    ------
    ValueError
        If the log does not say.
    """
    found = re.search(
        r"emitting from (\S+) m to (\S+) m along the beam", (folder / "mcrun.log").read_text()
    )
    if found is None:
        raise ValueError(f"{folder}: the source does not say where it emits from")
    return float(found[1]), float(found[2])


def to_plane(polygon: Polygon) -> NDArray:
    """Return a polygon in the plane drawn: emission time in ms, wavelength in Å."""
    return np.column_stack((polygon[:, 1] * 1e3, polygon[:, 0] * H_OVER_M_N))


def draw_region(ax: plt.Axes, region: Sequence[Polygon], **style: object) -> None:
    """Draw the polygons of a region on the (time, wavelength) plane."""
    for polygon in region:
        ax.add_patch(PolygonPatch(to_plane(polygon), closed=True, **style))


def frame_rectangle(ax: plt.Axes, rectangle: Polygon) -> None:
    """Draw the sampled rectangle and fit the axes to it."""
    corners = to_plane(rectangle)
    (t0, l0), (t1, l1) = corners.min(axis=0), corners.max(axis=0)
    ax.add_patch(Rectangle((t0, l0), t1 - t0, l1 - l0, fill=False, color="0.4", linewidth=0.8))
    ax.set(xlim=(t0 - 0.1, t1 + 0.1), ylim=(l0 - 0.02, l1 + 0.02))
    ax.set(xlabel="Emission time (ms)", ylabel="Wavelength (Å)")
