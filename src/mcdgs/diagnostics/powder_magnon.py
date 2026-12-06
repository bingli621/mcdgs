"""The S(Q, E) of a powder magnon in every sub-pulse, drawn for any instrument.

The powder-magnon diagnostic of each instrument writes the S(|Q|, E) of its powder with
:func:`.write_magnon_sqw`, runs McStas, and reduces its detector to the S(Q, E) of each sub-pulse
with :func:`.q_e_maps`, as for vanadium. Each chooses a magnon in reach of its sub-pulses. This
module does the rest:

- :func:`plot_magnon_maps` draws the maps of :func:`.plot_q_e_maps` over the whole arrival
  windows, energy gain and energy loss, with the edges of the band of the model,
  :func:`.magnon_band`, over them: how far the intensity spreads past them is the resolution of
  each sub-pulse, and whatever lies elsewhere comes from the instrument or the reduction.
- :func:`plot_combined_magnon_map` draws the one map of :func:`.combined_q_e_map`, the neutrons of
  all the sub-pulses pooled, with the same edges over it: the coverage of all the Ei together.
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
    plot_q_e_maps,
)
from mcdgs.reduction.binning import bins_title
from mcdgs.samples.inelastic.powder import MAGNON_A, magnon_band
from mcdgs.tof import time_distance_diagram
from mcdgs.tof.builder import DETECTOR

EDGE_COLOR = "white"  # of the edges of the band of the model, over the maps
# the time-distance diagram: tof neutrons, of one pulse, whose sub-pulses overlap each other
TIME_DISTANCE_NEUTRONS = 1_000_000
TIME_DISTANCE_PULSES = 1
# the end of its time axis, as a percentile of the arrivals at the detector: the few neutrons the
# powder leaves with almost no energy arrive far later than the rest, and run past it
TIME_DISTANCE_END_PERCENTILE = 99.0
# Å above the longest incident wavelength at the top of its color scale, so that the rays the
# powder slows down keep colors of their own after the sample
TIME_DISTANCE_COLOR_HEADROOM = 3.0


def plot_magnon_maps(
    maps: sc.DataArray,
    title: str,
    js: float,
    gap: float,
    a: float = MAGNON_A,
    percentile: float = MAP_PERCENTILE,
    columns: int = MAP_COLUMNS,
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

    Returns
    -------
    :
        The figure.
    """
    fig = plot_q_e_maps(maps, title, columns=columns, percentile=percentile)
    q_edges = maps.coords["Q"].to(unit="1/Å").values
    q = np.linspace(q_edges[0], q_edges[-1], 400)
    low, high = magnon_band(q, a=a, js=js, gap=gap)
    panels = [ax for ax in fig.axes[: maps.sizes["subpulse"]] if ax.get_visible()]
    for ax in panels:
        _draw_band(ax, q, low, high)
    if panels:
        _band_legend(panels[-1])  # the lowest Ei, whose map leaves the upper right white
    return fig


def plot_combined_magnon_map(
    combined: sc.DataArray,
    title: str,
    js: float,
    gap: float,
    a: float = MAGNON_A,
    percentile: float = MAP_PERCENTILE,
) -> Figure:
    """Draw the S(Q, E) of all the sub-pulses together, with the edges of the band over it.

    The map is that of :func:`.combined_q_e_map`, drawn as each map of :func:`.plot_q_e_maps`:
    turbo, from 0 to the ``percentile`` percentile of the bins with neutrons, white where no
    sub-pulse reaches. Over it, the edges of the band of :func:`.magnon_band`, as
    :func:`plot_magnon_maps` draws them.

    Parameters
    ----------
    combined:
        The map of :func:`.combined_q_e_map`.
    title:
        The title of the figure.
    js, gap, a:
        The magnon of the powder, as :func:`.magnon_energies`.
    percentile:
        The top of the color scale, as :func:`.plot_q_e_maps`.

    Returns
    -------
    :
        The figure.
    """
    combined = combined.transpose(["energy_transfer", "Q"])
    q_edges = combined.coords["Q"].to(unit="1/Å").values
    energy = combined.coords["energy_transfer"].to(unit="meV").values
    top = float(np.nanpercentile(combined.values[combined.values > 0], percentile))
    cmap = plt.get_cmap("turbo").with_extremes(bad="white")
    q = np.linspace(q_edges[0], q_edges[-1], 400)
    low, high = magnon_band(q, a=a, js=js, gap=gap)
    with plt.rc_context({"font.size": FONT_SIZE}):
        fig, ax = plt.subplots(figsize=(14, 8), layout="constrained")
        bins = {"|Q|": combined.coords["Q"], "E": combined.coords["energy_transfer"]}
        ax.set_title(f"{title}\n{bins_title(bins)}")
        mesh = ax.pcolormesh(
            q_edges,
            energy,
            np.ma.masked_invalid(combined.values),  # white where no sub-pulse reaches
            cmap=cmap,
            vmin=0.0,
            vmax=top,
        )
        _draw_band(ax, q, low, high)
        _band_legend(ax)
        ax.set(
            xlim=(q_edges[0], q_edges[-1]),
            ylim=(energy[0], energy[-1]),
            xlabel="|Q| [1/Å]",
            ylabel="E = Ei − Ef [meV]",
        )
        fig.colorbar(
            mesh,
            ax=ax,
            extend="max",
            label="S(Q, E) [1/(sr·meV)], normalized by the coverage of each bin",
        )
    return fig


def _draw_band(ax: Axes, q: np.ndarray, low: np.ndarray, high: np.ndarray) -> None:
    """Draw the edges of the band, dashed, on the loss side and mirrored on the gain side."""
    for edge in (low, high, -low, -high):
        ax.plot(q, edge, color=EDGE_COLOR, lw=0.8, ls="--")


def _band_legend(ax: Axes) -> None:
    """Name the edges of the band in the upper right of a map."""
    ax.legend(
        [Line2D([], [], color=EDGE_COLOR, lw=0.8, ls="--")],
        ["Edges of the band, without resolution"],
        loc="upper right",
        fontsize="small",
        facecolor="0.3",
        labelcolor=EDGE_COLOR,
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
