"""How the choppers of T-Rex mask its source, for the how-to page Mask a source.

It looks inside ``Polygon_ESS_butterfly``, the masked source of
:mod:`mcdgs.diagnostics.trex.masked_source`, at T-Rex's defaults (``lambda0`` = 2 Å, ``rrm`` = 18,
mode ``"FF"``):

- :func:`transmit_train` computes the region of (inverse velocity, emission time) the six disks
  let through, disk by disk, as chopper-lib's ``chopper_polygon_set_transmit_train_depth`` does
  for the component. :func:`main` checks that the last stage is the region McStas writes to
  ``source.json``.
- :func:`plot_disks` draws what each disk lets through of the sampled rectangle, and the region
  left after it; :func:`plot_region` the region, and a zoom on one of its polygons with the
  edge of each disk that bounds it.
- :func:`plot_rays` draws the rays of both sources at the entrance of guide 1, on a monitor with
  finer bins than T-Rex's source monitor, with the region carried there.
- :func:`plot_statistics` and :func:`statistics_table` compare both sources at the sample
  monitor, for each number of rays of ``NCOUNTS``, with :func:`.masked_source.run_source`.

:func:`main` runs both sources and saves the figures and the tables. Run the module to do it::

    pixi run python -m mcdgs.diagnostics.trex.mask_a_source
"""

import json
import math
import re
from collections.abc import Sequence
from dataclasses import replace
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import scipp as sc
from matplotlib.colors import LogNorm
from matplotlib.figure import Figure
from matplotlib.patches import Polygon as PolygonPatch
from matplotlib.patches import Rectangle
from numpy.typing import NDArray
from scipy.spatial import ConvexHull

from mcdgs.core import speed_from_wavelength
from mcdgs.core.components.masked_source import ChopperTrainParameters, Polygon_ESS_butterfly
from mcdgs.core.components.monitors import time_lambda_options
from mcdgs.diagnostics import cli
from mcdgs.diagnostics.masked_source import MONITOR, SourceRun, run_source
from mcdgs.diagnostics.trex.masked_source import TRexToSampleMonitor
from mcdgs.instruments.trex.model import Params, TRex
from mcdgs.instruments.trex.monitors import SOURCE_MONITOR_Z
from mcdgs.instruments.trex.sources import wavelength_band
from mcdgs.mcstas import read_mcstas_maps
from mcdgs.mcstas.runs import Run
from mcdgs.reduction.binning import monitor_bins

LAMBDA0 = 2.0  # Å, the central wavelength of the example
NCOUNTS = (1e6, 1e7, 1e8)  # the rays of each pair of runs, plain and masked
RAYS_NCOUNT = 1e7  # the runs whose source monitor plot_rays draws
SOURCE_LAMBDA_RESOLUTION = 0.005  # Å, the wavelength bin of the finer source monitor
SOURCE_TIME_RESOLUTION = 5e-6  # s, its time bin: a tenth of that of T-Rex
SOURCE_MONITOR = "source_monitor"
# the emission depth is read from McStas's printout, to 6 digits, which moves the edges of the
# region by about a part in 1e7 of a window: the areas agree to that
REGION_TOLERANCE = 1e-5
ESS_SOURCE_DURATION = 2.857e-3  # s, the pulse McStas draws emission times in, tmax_multiplier times
H_OVER_M_N = speed_from_wavelength(1.0)  # m·Å/s: λ in Å is h/m_n times 1/v in s/m

# a polygon of the region: its vertices in order, (inverse velocity in s/m, emission time in s)
Polygon = NDArray[np.float64]


# --8<-- [start:instrument]
class TRexMaskASource(TRexToSampleMonitor):
    """T-Rex to its sample monitor, as in :mod:`.masked_source`, with a finer source monitor.

    The source monitor, at the entrance of guide 1, spans the band of ``lambda0`` and every time a
    ray of the source reaches it, from the earliest fastest to the latest slowest, with bins of
    ``SOURCE_LAMBDA_RESOLUTION`` and ``SOURCE_TIME_RESOLUTION``, to show the region.

    Parameters
    ----------
    params:
        Control parameters. If ``None``, the defaults with ``lambda0`` = ``LAMBDA0``.
    source_masked:
        As in :class:`.TRex`: False for the plain source, True for the masked one.
    """

    name = "trex_mask_a_source"  # the McStas instrument name

    def __init__(self, params: Params | None = None, source_masked: bool = False) -> None:
        params = Params(lambda0=LAMBDA0) if params is None else params
        super().__init__(params=params, source_masked=source_masked)
        band = wavelength_band(params.lambda0)
        slowest = band[1] / H_OVER_M_N  # s/m
        fastest = band[0] / H_OVER_M_N
        emission_end = self.source.tmax_multiplier * ESS_SOURCE_DURATION  # s
        # the moderator surfaces reach up to 5 cm before the source's origin
        time_limits = (
            SOURCE_MONITOR_Z * fastest,
            emission_end + (SOURCE_MONITOR_Z + 0.05) * slowest,
        )
        options = time_lambda_options(
            SOURCE_MONITOR_Z,
            time_limits,
            band,
            SOURCE_LAMBDA_RESOLUTION,
            SOURCE_TIME_RESOLUTION,
        )
        self.source_monitor = replace(self.source_monitor, options=options)
        if source_masked:
            self.name = "trex_mask_a_source_masked"  # a build folder of its own


def define_instrument(source_masked: bool = False) -> TRexMaskASource:
    """Return an instrument of this diagnostic: :class:`TRexMaskASource` with one source.

    Parameters
    ----------
    source_masked:
        True for the masked source, ``Polygon_ESS_butterfly``, False for ``ESS_butterfly``.

    Returns
    -------
    :
        The instrument, at the defaults with ``lambda0`` = ``LAMBDA0``.
    """
    params = Params(lambda0=LAMBDA0)
    return TRexMaskASource(params, source_masked=source_masked)


# --8<-- [end:instrument]


def numeric_train(instrument: TRexToSampleMonitor) -> list[ChopperTrainParameters]:
    """Return the chopper train of a masked T-Rex with its speeds and delays as numbers.

    Parameters
    ----------
    instrument:
        T-Rex with the masked source.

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
    train = getattr(instrument.source, "choppers", None)
    if not train:
        raise TypeError(f"{instrument.name}: the source is not masked")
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


def _area(polygon: Polygon) -> float:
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
                if len(piece) and _area(piece) > 1e-12 * np.ptp(piece[:, 0]) * np.ptp(piece[:, 1]):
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
    return sum(_area(polygon) for polygon in region)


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
    found = re.search(r"emitting from (\S+) m to (\S+) m along the beam", _log(folder))
    if found is None:
        raise ValueError(f"{folder}: the source does not say where it emits from")
    return float(found[1]), float(found[2])


def read_ray_count(folder: Path, monitor: str = MONITOR) -> int:
    """Read from the log of a run how many rays reached a monitor: McStas's ``<monitor>_N``.

    Parameters
    ----------
    folder:
        The run folder, with ``mcrun.log``.
    monitor:
        The name of the monitor.

    Returns
    -------
    :
        The number of rays, unweighted.

    Raises
    ------
    ValueError
        If the log has no ``Detector:`` line of the monitor.
    """
    found = re.search(rf"\b{monitor}_N=(\S+)", _log(folder))
    if found is None:
        raise ValueError(f"{folder}: no count of {monitor}")
    return int(float(found[1]))


def _log(folder: Path) -> str:
    """Return the log of a run."""
    return (folder / "mcrun.log").read_text()


def _to_plane(polygon: Polygon) -> NDArray:
    """Return a polygon in the plane drawn: emission time in ms, wavelength in Å."""
    return np.column_stack((polygon[:, 1] * 1e3, polygon[:, 0] * H_OVER_M_N))


def _draw(ax: plt.Axes, region: Sequence[Polygon], **style: object) -> None:
    """Draw the polygons of a region on the (time, wavelength) plane."""
    for polygon in region:
        ax.add_patch(PolygonPatch(_to_plane(polygon), closed=True, **style))


def _frame(ax: plt.Axes, rectangle: Polygon) -> None:
    """Draw the sampled rectangle and fit the axes to it."""
    corners = _to_plane(rectangle)
    (t0, l0), (t1, l1) = corners.min(axis=0), corners.max(axis=0)
    ax.add_patch(Rectangle((t0, l0), t1 - t0, l1 - l0, fill=False, color="0.4", linewidth=0.8))
    ax.set(xlim=(t0 - 0.1, t1 + 0.1), ylim=(l0 - 0.02, l1 + 0.02))
    ax.set(xlabel="Emission time (ms)", ylabel="Wavelength (Å)")


def plot_disks(
    rectangle: Polygon,
    train: Sequence[ChopperTrainParameters],
    names: Sequence[str],
    emission_z: tuple[float, float],
    path_spread_fraction: float,
    title: str,
) -> Figure:
    """Draw what each disk passes of the sampled rectangle, and the region left after it.

    One panel per disk, in the order of the train: in light, the disk alone; in dark, the region
    of all the disks up to it.

    Parameters
    ----------
    rectangle, train, emission_z, path_spread_fraction:
        As in :func:`transmit_train`.
    names:
        The name of each disk.
    title:
        The title of the figure.

    Returns
    -------
    :
        The figure, three panels to a row.
    """
    stages = transmit_train(rectangle, train, emission_z, path_spread_fraction)
    full = _area(rectangle)
    fig, axes = plt.subplots(2, 3, figsize=(15, 8.5), layout="constrained", sharex=True)
    fig.suptitle(title)
    for ax, disk, name, stage in zip(axes.flat, train, names, stages, strict=True):
        alone = transmit([rectangle], disk, emission_z, path_spread_fraction * disk["path"])
        _draw(ax, alone, color="tab:blue", alpha=0.25, linewidth=0)
        _draw(ax, stage, color="tab:red", linewidth=0)
        _frame(ax, rectangle)
        ax.set_title(
            f"{name}, {disk['path']:.2f} m, {float(disk['speed']):g} Hz\n"
            f"alone {region_area(alone) / full:.3f}, "
            f"train so far {region_area(stage) / full:.3g}, {len(stage)} polygons",
            fontsize=10,
        )
    for ax in axes[0]:
        ax.set_xlabel("")
    handles = [
        Rectangle((0, 0), 1, 1, color="tab:blue", alpha=0.25),
        Rectangle((0, 0), 1, 1, color="tab:red"),
        Rectangle((0, 0), 1, 1, fill=False, color="0.4"),
    ]
    fig.legend(
        handles,
        ["what the disk alone passes", "what all disks so far pass", "sampled rectangle"],
        loc="outside lower center",
        ncols=3,
    )
    return fig


def _edge_lines(
    disk: ChopperTrainParameters,
    emission_z: tuple[float, float],
    path_spread: float,
    inverse_velocities: NDArray,
    turns: range,
) -> list[NDArray]:
    """Return the emission time of each window edge of a disk, as lines over inverse velocity.

    The end of each window through the shortest path, and its start through the longest, for
    each of ``turns``, as :func:`transmit` cuts the region with them.
    """
    period = 1 / abs(float(disk["speed"]))
    shortest = disk["path"] - emission_z[1]
    longest = disk["path"] - emission_z[0] + path_spread
    lines = []
    for low, high in opening_times(disk):
        for turn in turns:
            lines.append(high + turn * period - shortest * inverse_velocities)
            lines.append(low + turn * period - longest * inverse_velocities)
    return lines


def plot_region(
    rectangle: Polygon,
    region: Sequence[Polygon],
    train: Sequence[ChopperTrainParameters],
    names: Sequence[str],
    emission_z: tuple[float, float],
    path_spread_fraction: float,
    title: str,
) -> Figure:
    """Draw the region, and a zoom on its polygon nearest ``LAMBDA0`` with the disks' edges.

    The zoom has the time a neutron of the polygon would reach the last disk, flying straight
    from the source's origin, on x: there the edges of the monochromatic choppers stand nearly
    upright, and the polygon, a long thin sliver at emission, is a few of them wide.

    Parameters
    ----------
    rectangle:
        The sampled rectangle.
    region:
        The region, as McStas writes it.
    train, emission_z, path_spread_fraction:
        As in :func:`transmit_train`.
    names:
        The name of each disk.
    title:
        The title of the figure.

    Returns
    -------
    :
        The figure: the whole region on the left, the zoom on the right.
    """
    fig, (whole, zoom) = plt.subplots(
        1, 2, figsize=(15, 6), layout="constrained", width_ratios=(1.3, 1)
    )
    fig.suptitle(title)
    colors = plt.get_cmap("viridis")(np.linspace(0, 0.9, len(region)))
    for polygon, color in zip(region, colors, strict=True):
        _draw(whole, [polygon], color=color, linewidth=1.5)
    _frame(whole, rectangle)
    whole.set_title(
        f"{len(region)} polygons, acceptance {region_area(region) / _area(rectangle):.4g}"
    )
    target = LAMBDA0 / H_OVER_M_N
    nearest = min(region, key=lambda p: abs(p[:, 0].mean() - target))
    _draw(whole, [nearest], fill=False, color="tab:red", linewidth=3)

    reference = train[-1]["path"]  # m, the last disk
    shown = np.column_stack(
        ((nearest[:, 1] + reference * nearest[:, 0]) * 1e3, nearest[:, 0] * H_OVER_M_N)
    )
    (t0, l0), (t1, l1) = shown.min(axis=0), shown.max(axis=0)
    pad_t, pad_l = 1.5 * (t1 - t0), 0.4 * (l1 - l0)
    zoom.add_patch(PolygonPatch(shown, closed=True, color="0.75", label="region"))
    inverse_velocities = np.linspace(l0 - pad_l, l1 + pad_l, 50) / H_OVER_M_N
    emission = nearest[:, 1]
    line_colors = plt.get_cmap("tab10")(np.arange(len(train)))
    for disk, name, color in zip(train, names, line_colors, strict=True):
        period = 1 / abs(float(disk["speed"]))
        arrival = emission + disk["path"] * nearest[:, 0]  # s, when the polygon reaches it
        first, last = opening_times(disk)[0][0], opening_times(disk)[-1][1]
        turns = range(
            math.floor((arrival.min() - last) / period) - 1,
            math.ceil((arrival.max() - first) / period) + 2,
        )
        lines = _edge_lines(
            disk, emission_z, path_spread_fraction * disk["path"], inverse_velocities, turns
        )
        for i, times in enumerate(lines):
            zoom.plot(
                (times + reference * inverse_velocities) * 1e3,
                inverse_velocities * H_OVER_M_N,
                color=color,
                linewidth=1.2,
                label=name if i == 0 else None,
            )
    zoom.set(
        xlim=(t0 - pad_t, t1 + pad_t),
        ylim=(l0 - pad_l, l1 + pad_l),
        xlabel=f"Emission time + {reference:.2f} m / v (ms)",
        ylabel="Wavelength (Å)",
        title="The polygon in red on the left, and the window edges of each disk",
    )
    zoom.legend(loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
    return fig


def _at_monitor(polygon: Polygon, emission_z: tuple[float, float]) -> NDArray:
    """Return a polygon of the region where it reaches the source monitor, in ms and Å.

    Each point moves by its flight time, from the nearest and the furthest point of the
    moderator: the region swept is the convex hull of both.
    """
    moved = np.vstack(
        [
            np.column_stack((polygon[:, 1] + (SOURCE_MONITOR_Z - z) * polygon[:, 0], polygon[:, 0]))
            for z in emission_z
        ]
    )
    hull = moved[ConvexHull(moved).vertices]
    return np.column_stack((hull[:, 0] * 1e3, hull[:, 1] * H_OVER_M_N))


def plot_rays(
    maps: tuple[sc.DataArray, sc.DataArray],
    region: Sequence[Polygon],
    emission_z: tuple[float, float],
    title: str,
) -> Figure:
    """Draw the maps of the source monitor of both sources, with the region carried there.

    Parameters
    ----------
    maps:
        The map of the source monitor of the plain and of the masked source.
    region:
        The region, as McStas writes it.
    emission_z:
        The nearest and the furthest point the moderator emits from along the beam, in m.
    title:
        The title of the figure.

    Returns
    -------
    :
        The figure, a panel per source, on one log color scale.
    """
    highest = max(float(m.values.max()) for m in maps)
    norm = LogNorm(highest / 1e5, highest)
    fig, axes = plt.subplots(1, 2, figsize=(15, 5.5), layout="constrained", sharey=True)
    fig.suptitle(title)
    for ax, data, label in zip(axes, maps, ("ESS_butterfly", "Polygon_ESS_butterfly"), strict=True):
        time = data.coords["toa"].to(unit="ms").values
        wavelength = data.coords["wavelength"].values
        values = np.where(data.values > 0, data.values, np.nan)
        mesh = ax.pcolormesh(time, wavelength, values.T, norm=norm, cmap="viridis")
        for polygon in region:
            ax.add_patch(
                PolygonPatch(
                    _at_monitor(polygon, emission_z),
                    closed=True,
                    fill=False,
                    color="tab:red",
                    linewidth=0.5,
                )
            )
        ax.set(xlabel="Time at the source monitor (ms)", title=label)
    axes[0].set_ylabel("Wavelength (Å)")
    fig.colorbar(mesh, ax=axes, label=f"Intensity ({maps[0].unit} per bin)")
    return fig


def statistics_table(runs: Sequence[tuple[float, SourceRun, int]]) -> str:
    """Return, for each run, its rays, those reaching the sample and its statistics, as Markdown.

    Parameters
    ----------
    runs:
        Each run with its number of rays and the rays its sample monitor counted.

    Returns
    -------
    :
        The table, a row per run.
    """
    header = [
        "Source", "Rays", "Rays at the sample", "Share", "At the sample", "Relative error", "Time",
        "Figure of merit",
    ]  # fmt: skip
    rows = [
        (
            f"`{run.component}`",
            f"{ncount:.0e}",
            f"{reached:.3g}",
            f"{reached / ncount:.2g}",
            f"{run.total:.4g} n/s",
            f"{run.relative_error:.2%}",
            f"{run.seconds:.0f} s",
            f"{run.figure_of_merit:.3g} /s",
        )
        for ncount, run, reached in runs
    ]
    return cli.markdown_table(header, rows)


def plot_statistics(runs: Sequence[tuple[float, SourceRun, int]], title: str) -> Figure:
    """Draw the intensity at the sample and its relative error against the number of rays.

    Parameters
    ----------
    runs:
        As in :func:`statistics_table`.
    title:
        The title of the figure.

    Returns
    -------
    :
        The figure: the intensity with its error bars, the relative error, with a line of slope
        -1/2 through the first run of each source, and the share of the rays reaching the sample.
    """
    fig, (intensity, error, reached) = plt.subplots(1, 3, figsize=(16, 5), layout="constrained")
    fig.suptitle(title)
    for component, marker in (("ESS_butterfly", "o"), ("Polygon_ESS_butterfly", "s")):
        mine = [(n, run, count) for n, run, count in runs if run.component == component]
        ncounts = np.array([n for n, _, _ in mine])
        totals = np.array([run.total for _, run, _ in mine])
        errors = np.array([run.relative_error for _, run, _ in mine])
        line = intensity.errorbar(
            ncounts, totals, yerr=totals * errors, fmt=f"{marker}-", capsize=3, label=component
        )[0]
        color = line.get_color()
        error.loglog(ncounts, errors, f"{marker}-", color=color, label=component)
        error.loglog(
            ncounts, errors[0] * np.sqrt(ncounts[0] / ncounts), ":", color=color, linewidth=1
        )
        reached.loglog(
            ncounts, [count / n for n, _, count in mine], f"{marker}-", color=color,
            label=component,
        )  # fmt: skip
    intensity.set(xscale="log", xlabel="Rays", ylabel="At the sample (n/s)")
    error.set(xlabel="Rays", ylabel="Relative error", title="dotted: 1/√rays")
    reached.set(xlabel="Rays", ylabel="Share of the rays reaching the sample monitor")
    for ax in (intensity, error, reached):
        ax.grid(True, which="both", linewidth=0.5, alpha=0.5)
        ax.legend()
    return fig


def check_region(computed: Sequence[Polygon], written: Sequence[Polygon]) -> float:
    """Check that the region of :func:`transmit_train` is the one McStas wrote.

    Parameters
    ----------
    computed, written:
        Both regions.

    Returns
    -------
    :
        The relative difference of their areas.

    Raises
    ------
    ValueError
        If they do not have the same number of polygons, or their areas differ by more than
        ``REGION_TOLERANCE``.
    """
    if len(computed) != len(written):
        raise ValueError(f"{len(computed)} polygons computed, {len(written)} written")
    difference = abs(region_area(computed) / region_area(written) - 1)
    if difference > REGION_TOLERANCE:
        raise ValueError(f"the areas differ by {difference:.2g}")
    return difference


def main(out: Path | None = None, ncounts: Sequence[float] = NCOUNTS, seed: int = 1) -> list[Path]:
    """Run both sources for every number of rays, check the region, and save the files.

    The figures are ``mask_a_source_disks.png`` (:func:`plot_disks`), ``mask_a_source_region.png``
    (:func:`plot_region`), ``mask_a_source_rays.png`` (:func:`plot_rays`, from the runs of
    ``RAYS_NCOUNT`` rays, or the largest of ``ncounts`` without them) and
    ``mask_a_source_statistics.png`` (:func:`plot_statistics`); the tables are
    ``mask_a_source.txt`` (:func:`statistics_table`) and ``mask_a_source_region.txt``, the
    region.

    Parameters
    ----------
    out:
        Folder of the files. If ``None``, ``trex_mask_a_source`` in the results folder of
        :meth:`.Workspace.find`.
    ncounts:
        The numbers of rays of each pair of runs.
    seed:
        Seed of the random numbers of every run.

    Returns
    -------
    :
        The paths of the figures and the tables.
    """
    name = "mask_a_source"
    plain_instrument, masked_instrument = (define_instrument(masked) for masked in (False, True))
    bins = {SOURCE_MONITOR: monitor_bins(plain_instrument.source_monitor.bin_limits)}

    runs: list[tuple[float, SourceRun, int]] = []
    source_maps: dict[float, list[sc.DataArray]] = {}
    for ncount in ncounts:
        for instrument, label in ((plain_instrument, "plain"), (masked_instrument, "masked")):
            run = run_source(instrument, f"{name}_{label}_{int(ncount)}", ncount, seed)
            runs.append((ncount, run, read_ray_count(run.folder)))
            source_maps.setdefault(ncount, []).append(
                read_mcstas_maps(Run.load(run.folder), bins)[SOURCE_MONITOR]
            )
    masked_folder = runs[-1][1].folder

    train = numeric_train(masked_instrument)
    names = list(masked_instrument.upstream_guides)
    emission_z = read_emission_depth(masked_folder)
    source = masked_instrument.source
    if not isinstance(source, Polygon_ESS_butterfly):
        raise TypeError(f"{masked_instrument.name}: the source is not masked")
    spread = source.path_spread_fraction
    written = read_region(masked_folder)
    lo, hi = written["sampled"]["inverse_velocity"], written["sampled"]["time"]
    rectangle = sampled_rectangle((lo[0], lo[1]), hi[1])
    computed = transmit_train(rectangle, train, emission_z, spread)[-1]
    difference = check_region(computed, written["polygons"])
    region_table = cli.markdown_table(
        ["Quantity", "Value"],
        [
            ("Sampled wavelengths", f"{lo[0] * H_OVER_M_N:.3f} to {lo[1] * H_OVER_M_N:.3f} Å"),
            ("Sampled emission times", f"{hi[0] * 1e3:g} to {hi[1] * 1e3:.3f} ms"),
            (
                "Emission depth along the beam",
                f"{emission_z[0] * 1e3:.1f} to {emission_z[1] * 1e3:.1f} mm",
            ),
            ("Path spread", f"{spread:g} of each path"),
            ("Polygons", f"{len(written['polygons'])}"),
            ("Wavelength bands", f"{len(written['inverse_velocity_bands'])}"),
            ("Acceptance", f"{written['acceptance']:.6g}"),
            ("Python against McStas, area", f"{difference:.1e}"),
        ],
    )  # fmt: skip
    table = statistics_table(runs)
    print(region_table, table, sep="\n", end="")

    folder = cli.output_folder(out, "trex_mask_a_source", TRex.name)
    conditions = masked_instrument.running_conditions()
    rays_ncount = RAYS_NCOUNT if RAYS_NCOUNT in source_maps else max(ncounts)
    plain_map, masked_map = source_maps[rays_ncount]
    return [
        cli.save_figure(
            plot_disks(
                rectangle, train, names, emission_z, spread,
                f"What each disk lets through, at emission\n{conditions}",
            ),
            folder / f"{name}_disks.png",
        ),
        cli.save_figure(
            plot_region(
                rectangle, written["polygons"], train, names, emission_z, spread,
                f"The region of Polygon_ESS_butterfly\n{conditions}",
            ),
            folder / f"{name}_region.png",
        ),
        cli.save_figure(
            plot_rays(
                (plain_map, masked_map), written["polygons"], emission_z,
                f"At the source monitor, {int(rays_ncount):,} rays each, the region in red\n"
                f"{conditions}",
            ),
            folder / f"{name}_rays.png",
        ),
        cli.save_figure(
            plot_statistics(runs, f"At the sample monitor, seed {seed}\n{conditions}"),
            folder / f"{name}_statistics.png",
        ),
        cli.save_text(table, folder / f"{name}.txt"),
        cli.save_text(region_table, folder / f"{name}_region.txt"),
    ]  # fmt: skip


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
