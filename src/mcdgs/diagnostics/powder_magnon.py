"""The S(Q, E) of a powder magnon in every sub-pulse, drawn for any instrument.

The powder-magnon diagnostic of each instrument writes the S(|Q|, E) of its powder with
:func:`.write_magnon_sqw`, runs McStas, and reduces its detector to the S(Q, E) of each sub-pulse
with :func:`.q_e_maps`, as for vanadium. Each chooses a magnon in reach of its sub-pulses. This
module does the rest:

- :func:`reduce_magnon` reduces the detector to those maps, and to one of all the sub-pulses.
- :func:`plot_magnon_maps` draws the maps of :func:`.plot_q_e_maps` over the whole arrival
  windows, energy gain and energy loss, with the edges of the band of the model,
  :func:`.magnon_band`, over them: how far the intensity spreads past them is the resolution of
  each sub-pulse, and whatever lies elsewhere comes from the instrument or the reduction.
- :func:`plot_combined_magnon_map` draws the one map of :func:`.combined_q_e_map`, the neutrons of
  all the sub-pulses pooled, beside the S(|Q|, E) of the model, :func:`.magnon_powder_map`, in the
  same bins and where the sub-pulses reach, with the same edges over both, and the outline of
  the (|Q|, E) each Ei reaches.
- A powder may also scatter elastically, at E = 0: the Bragg rings of its cell in its table
  (:func:`.write_magnon_sqw`, :func:`.bragg_rings`) and an incoherent line from a ``sigma_inc``.
  With ``rings`` and ``incoherent``, the model of :func:`plot_combined_magnon_map` holds them
  too. The color scale of every map is set by the bins of the magnon, at |E| from its gap up:
  the elastic line, far brighter, saturates, and the band spans the scale. With ``log``, the
  maps are on a log scale, as :func:`.map_color_scale`.
- :func:`plot_time_distance` draws the time-distance diagram of tof, zoomed in on the flight from
  a monitor before the sample to the detector: there the tof sample of the powder
  (:mod:`.tof.sample`) gives each neutron an energy transfer over both sides of the band of its
  S(|Q|, E), so the rays fan out from the sample, and show which sub-pulses reach the detector at
  the same time.
"""

import matplotlib.pyplot as plt
import numpy as np
import scipp as sc
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from mcdgs.core import Instrument
from mcdgs.diagnostics.elastic_resolution import (
    FONT_SIZE,
    MAP_COLUMNS,
    MAP_PERCENTILE,
    combined_q_e_map,
    map_color_scale,
    masked_map,
    plot_q_e_maps,
    q_e_maps,
    two_theta,
)
from mcdgs.reduction.binning import bins_title
from mcdgs.reduction.inelastic import normalized_events
from mcdgs.samples.inelastic.powder import (
    MAGNON_A,
    magnon_band,
    magnon_powder_map,
    powder_elastic_map,
    sphere_directions,
)
from mcdgs.tof import time_distance_diagram
from mcdgs.tof.builder import DETECTOR

EDGE_COLOR = "white"  # of the edges of the band of the model, over the maps
# over a log map, whose empty bins are white: a color viridis does not have
LOG_EDGE_COLOR = "red"
# the directions the model beside the map of all the sub-pulses averages over: 10 times those
# of the table of the powder, so that its bins are smooth
MODEL_DIRECTIONS = 200_000
REACH_WIDTH = 0.6  # pt, of the outline of the (|Q|, E) each sub-pulse reaches
# the time-distance diagram: tof neutrons, of one pulse, whose sub-pulses overlap each other
TIME_DISTANCE_NEUTRONS = 1_000_000
TIME_DISTANCE_PULSES = 1
# the end of its time axis, as a percentile of the arrivals at the detector: the few neutrons the
# powder leaves with almost no energy arrive far later than the rest, and run past it
TIME_DISTANCE_END_PERCENTILE = 99.0
# Å above the longest incident wavelength at the top of its color scale, so that the rays the
# powder slows down keep colors of their own after the sample
TIME_DISTANCE_COLOR_HEADROOM = 3.0


def reduce_magnon(
    binned: sc.DataArray,
    pulses: sc.DataArray,
    solid_angle: sc.Variable,
    energy_step: float,
    q_step: float,
    energy_limit: float | None = None,
    q_limit: float | None = None,
) -> tuple[sc.DataArray, sc.DataArray]:
    """Reduce the detector to S(Q, E), of each sub-pulse and of all of them together.

    Parameters
    ----------
    binned:
        The neutrons by pixel, as :func:`.read_events` reads them.
    pulses:
        The sub-pulses, with their flux, incident energy and time at the sample.
    solid_angle:
        The solid angle of each pixel.
    energy_step, q_step, energy_limit, q_limit:
        The bins, as :func:`.q_e_maps` takes them.

    Returns
    -------
    :
        The maps of :func:`.q_e_maps`, and the map of :func:`.combined_q_e_map`.
    """
    events = normalized_events(binned, pulses, solid_angle)
    maps, combined = (
        reduce(
            events,
            pulses,
            two_theta(binned),
            solid_angle,
            energy_step=energy_step,
            q_step=q_step,
            energy_limit=energy_limit,
            q_limit=q_limit,
        )
        for reduce in (q_e_maps, combined_q_e_map)
    )
    return maps, combined


def plot_magnon_maps(
    maps: sc.DataArray,
    title: str,
    js: float,
    gap: float,
    a: float = MAGNON_A,
    percentile: float = MAP_PERCENTILE,
    columns: int = MAP_COLUMNS,
    log: bool = False,
) -> Figure:
    """Draw the S(Q, E) of every sub-pulse, with the edges of the band of the model over it.

    The maps are those of :func:`.plot_q_e_maps`, over all their E, from the energy gain to the
    energy loss of the arrival window of the highest Ei: one panel per sub-pulse, from the
    highest Ei, on one color scale, white where the sub-pulse cannot reach.

    Over each, the lowest and the highest energy of the magnon at each |Q|, :func:`.magnon_band`,
    are dashed lines, at positive E, where the powder creates the magnon, and mirrored at negative
    E, where it annihilates it: the band of the powder has sharp edges, and how far the intensity
    spreads past them is the resolution of the sub-pulse. Whatever lies outside both bands comes
    from the instrument or the reduction.

    Parameters
    ----------
    maps:
        The maps of :func:`.q_e_maps`.
    title:
        The title of the figure.
    js, gap, a:
        The magnon of the powder, as :func:`.magnon_energies`.
    percentile:
        The top of the color scale, as :func:`.plot_q_e_maps`.
    columns:
        The panels in each row, as :func:`.plot_q_e_maps`.
    log:
        True for a log color scale, as :func:`.plot_q_e_maps`.

    Returns
    -------
    :
        The figure.
    """
    energy = maps.coords["energy_transfer"].to(unit="meV").values
    fig = plot_q_e_maps(
        maps,
        title,
        columns=columns,
        percentile=percentile,
        log=log,
        scale_bins=_band_bins(energy, gap)[:, None],
    )
    q_edges = maps.coords["Q"].to(unit="1/Å").values
    q = np.linspace(q_edges[0], q_edges[-1], 400)
    low, high = magnon_band(q, a=a, js=js, gap=gap)
    color = LOG_EDGE_COLOR if log else EDGE_COLOR
    panels = [ax for ax in fig.axes[: maps.sizes["subpulse"]] if ax.get_visible()]
    for ax in panels:
        _draw_band(ax, q, low, high, color)
    if panels:
        _band_legend(panels[-1], color, log=log)  # the lowest Ei: its upper right is white
    return fig


def plot_combined_magnon_map(
    combined: sc.DataArray,
    maps: sc.DataArray,
    title: str,
    js: float,
    gap: float,
    a: float = MAGNON_A,
    percentile: float = MAP_PERCENTILE,
    directions: int = MODEL_DIRECTIONS,
    rings: bool = False,
    incoherent: float = 0.0,
    log: bool = False,
    model_percentile: float | None = None,
) -> Figure:
    """Draw the S(Q, E) of all the sub-pulses together beside that of the model, where they reach.

    On the left, the map of :func:`.combined_q_e_map`, drawn as each map of :func:`.plot_q_e_maps`:
    turbo, from 0 to the ``percentile`` percentile of the bins with neutrons, white where no
    sub-pulse reaches. On the right, the S(|Q|, E) of the model, :func:`.magnon_powder_map`, in the
    same bins, at the center of each bin of |Q|, without resolution, and white where the left one
    is: so both show the same part of (|Q|, E). The two have color scales of their own, to the
    same percentile unless ``model_percentile`` is given: the model is one magnon per side, in 1/meV, and the map of the neutrons per
    steradian and per incident neutron, so they differ by a scale that this figure does not set.
    Over both, the edges of the band of :func:`.magnon_band`, dashed, as :func:`plot_magnon_maps`
    draws them, and the outline of the bins each sub-pulse reaches, its map of ``maps`` where it is
    not NaN, in solid lines: the (|Q|, E) of each Ei, whose union is the colored area.

    With ``rings`` or ``incoherent``, the model holds the elastic part of the powder too,
    :func:`.powder_elastic_map`, at E = 0: its Bragg rings and its incoherent line. With ``log``,
    both color scales are log, as :func:`.map_color_scale`.

    Parameters
    ----------
    combined:
        The map of :func:`.combined_q_e_map`.
    maps:
        The maps of :func:`.q_e_maps` of the same neutrons, in the same bins.
    title:
        The title of the figure.
    js, gap, a:
        The magnon of the powder, as :func:`.magnon_energies`.
    percentile:
        The top of each color scale, as :func:`.plot_q_e_maps`.
    model_percentile:
        The top of the color scale of the model, if not ``percentile``: the map of the neutrons
        is noisy where few sub-pulses reach, which a lower ``percentile`` leaves out of its
        scale, while the model is smooth.
    directions:
        The number of directions of :func:`.sphere_directions` the model averages over: more than
        the table of the powder, so that it is smooth on the bins of the map.
    rings:
        True if the powder has the Bragg rings of its cell.
    incoherent:
        The ratio of ``sigma_inc`` to ``sigma_coh`` of the powder; 0 for no incoherent line.
    log:
        True for log color scales.

    Returns
    -------
    :
        The figure.

    Raises
    ------
    ValueError
        If ``maps`` and ``combined`` have different bins.
    """
    combined = combined.transpose(["energy_transfer", "Q"])
    maps = maps.transpose(["subpulse", "energy_transfer", "Q"])
    for dim in ("energy_transfer", "Q"):
        if not sc.allclose(maps.coords[dim], combined.coords[dim]):
            raise ValueError(f"The maps and the combined map have different bins of {dim}.")
    q_edges = combined.coords["Q"].to(unit="1/Å").values
    energy = combined.coords["energy_transfer"].to(unit="meV").values
    reached = np.isfinite(combined.values)
    model = magnon_powder_map(
        0.5 * (q_edges[1:] + q_edges[:-1]),
        energy,
        a=a,
        js=js,
        gap=gap,
        directions=sphere_directions(directions),
    )
    if rings or incoherent:
        model += powder_elastic_map(q_edges, energy, rings=rings, incoherent=incoherent, a=a)
    model[~reached] = np.nan  # only where the sub-pulses reach
    q = np.linspace(q_edges[0], q_edges[-1], 400)
    low, high = magnon_band(q, a=a, js=js, gap=gap)
    color = LOG_EDGE_COLOR if log else EDGE_COLOR
    elastic = " and the elastic part" if rings or incoherent else ""
    panels = (
        (
            "McStas: the neutrons of all the sub-pulses",
            combined.values,
            "S(Q, E) [1/(sr·meV)], normalized by the coverage of each bin",
            percentile,
        ),
        (
            "Model, without resolution, where the sub-pulses reach",
            model,
            f"S(|Q|, E) [1/meV], one magnon on each side{elastic}",
            percentile if model_percentile is None else model_percentile,
        ),
    )
    with plt.rc_context({"font.size": FONT_SIZE}):
        fig, axes = plt.subplots(1, 2, figsize=(26, 10), sharey=True, layout="constrained")
        bins = {"|Q|": combined.coords["Q"], "E": combined.coords["energy_transfer"]}
        fig.suptitle(f"{title}\n{bins_title(bins)}")
        for ax, (name, values, label, top) in zip(axes, panels, strict=True):
            band = _band_bins(energy, gap)[:, None]
            cmap, norm = map_color_scale(values, top, log, band)
            mesh = ax.pcolormesh(q_edges, energy, masked_map(values, log), cmap=cmap, norm=norm)
            _draw_band(ax, q, low, high, color)
            _draw_reach(ax, maps, color)
            _band_legend(ax, color, reach=True, log=log)
            ax.set(
                title=name,
                xlim=(q_edges[0], q_edges[-1]),
                ylim=(energy[0], energy[-1]),
                xlabel="|Q| [1/Å]",
            )
            fig.colorbar(mesh, ax=ax, extend="both" if log else "max", label=label)
        axes[0].set_ylabel("E = Ei − Ef [meV]")
    return fig


def _band_bins(energy_edges: np.ndarray, gap: float) -> np.ndarray:
    """Return True for the bins of E where the magnon can be: the center at |E| of ``gap`` or more.

    Examples
    --------
    >>> _band_bins(np.arange(-8.0, 9.0, 2.0), 5.0).tolist()
    [True, True, False, False, False, False, True, True]
    """
    centers = 0.5 * (energy_edges[1:] + energy_edges[:-1])
    return np.abs(centers) >= gap


def _draw_band(
    ax: Axes, q: np.ndarray, low: np.ndarray, high: np.ndarray, color: str = EDGE_COLOR
) -> None:
    """Draw the edges of the band, dashed, on the loss side and mirrored on the gain side."""
    for edge in (low, high, -low, -high):
        ax.plot(q, edge, color=color, lw=0.8, ls="--")


def _draw_reach(ax: Axes, maps: sc.DataArray, color: str = EDGE_COLOR) -> None:
    """Outline the bins each sub-pulse of ``maps`` reaches, those that are not NaN, in solid lines."""
    q_edges = maps.coords["Q"].to(unit="1/Å").values
    energy = maps.coords["energy_transfer"].to(unit="meV").values
    q = 0.5 * (q_edges[1:] + q_edges[:-1])
    e = 0.5 * (energy[1:] + energy[:-1])
    for i in range(maps.sizes["subpulse"]):
        reached = np.isfinite(maps["subpulse", i].values).astype(float)
        if reached.any():
            ax.contour(q, e, reached, levels=[0.5], colors=color, linewidths=REACH_WIDTH)


def _band_legend(
    ax: Axes,
    color: str = EDGE_COLOR,
    reach: bool = False,
    log: bool = False,
) -> None:
    """Name what is drawn over a map, in its upper right.

    The edges of the band, and the reach of each Ei if drawn. On a log map, whose empty bins are
    white, the box is white too.
    """
    handles = [Line2D([], [], color=color, lw=0.8, ls="--")]
    labels = ["Edges of the band, without resolution"]
    if reach:
        handles.append(Line2D([], [], color=color, lw=REACH_WIDTH))
        labels.append("Reach of each Ei")
    ax.legend(
        handles,
        labels,
        loc="upper right",
        fontsize="small",
        facecolor="white" if log else "0.3",
        labelcolor=color,
    )


def plot_time_distance(
    instrument: Instrument,
    monitor: str,
    title: str,
    neutrons: int = TIME_DISTANCE_NEUTRONS,
    seed: int = 1,
) -> Figure:
    """Draw the time-distance diagram of tof, from a monitor before the sample to the detector.

    It is :func:`.time_distance_diagram` of ``TIME_DISTANCE_PULSES`` pulse, zoomed in on the
    flight from ``monitor`` to the detector, ``DETECTOR``, of the neutrons that reach it, without
    the neutrons the choppers stop. The time axis ends at the ``TIME_DISTANCE_END_PERCENTILE``
    percentile of their arrivals. The color scale spans the wavelengths at ``monitor``, the
    incident ones, and ``TIME_DISTANCE_COLOR_HEADROOM`` more: each stretch of a ray takes the
    wavelength where it starts, so before the sample each sub-pulse has its own color, and after
    it the energy gain and the energy loss move the rays along the scale, past its ends for the
    larger transfers.

    Parameters
    ----------
    instrument:
        The instrument, with its powder, whose S(|Q|, E) file must exist.
    monitor:
        The name of the monitor before the sample that the diagram starts from.
    title:
        A line above the running conditions.
    neutrons:
        Number of tof neutrons.
    seed:
        Seed of the random numbers.

    Returns
    -------
    :
        The figure.
    """
    return time_distance_diagram(
        instrument,
        neutrons,
        seed=seed,
        n_pulses=TIME_DISTANCE_PULSES,
        blocked_rays=0,
        between=(monitor, DETECTOR),
        title=title,
        color_by=monitor,
        color_headroom=TIME_DISTANCE_COLOR_HEADROOM,
        time_percentile=TIME_DISTANCE_END_PERCENTILE,
    )
