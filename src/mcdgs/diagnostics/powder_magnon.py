"""The S(Q, E) of a powder magnon in every sub-pulse, drawn for any instrument.

Each instrument chooses a magnon in reach of its sub-pulses. :func:`reduce_magnon` reduces the
detector to the S(Q, E) of each sub-pulse, and to one of all of them. The figures draw the edges of
the band of the model, :func:`.magnon_band`, over them: how far the intensity spreads past them is
the resolution of each sub-pulse, and whatever lies elsewhere comes from the instrument or the
reduction.

A powder may also scatter elastically: the Bragg rings of its cell in its table, and an incoherent
line from a ``sigma_inc``. The color scale is set by the bins of the magnon, at |E| from its gap up,
so that the elastic line, far brighter, saturates.

:func:`save_magnon_files` saves the figures and the table of a page: the same for every instrument.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import scipp as sc
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from mcdgs.core import Instrument
from mcdgs.diagnostics import cli
from mcdgs.diagnostics.elastic_resolution import (
    FONT_SIZE,
    MAP_COLUMNS,
    MAP_PERCENTILE,
    map_color_scale,
    masked_map,
    plot_q_e_maps,
)
from mcdgs.diagnostics.magnon import INCOHERENT, Magnon
from mcdgs.reduction.binning import bins_title
from mcdgs.reduction.inelastic import normalized_events
from mcdgs.reduction.pixels import two_theta
from mcdgs.reduction.q_e_maps import combined_q_e_map, q_e_maps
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

# what measure_magnon leaves out around the edges of the band, and twice that around E = 0, as a
# fraction of Ei: more than the FWHM of the elastic line of every sub-pulse of T-Rex and CSPEC at 3 Å
EDGE_MARGIN = 0.05
Q_LOWEST = 0.2  # 1/Å, the lowest |Q| measured: the direct beam is below it
STRIPE_ROWS = 5  # rows of E at the top of a window, and as many below them
MIN_BINS = 20  # the fewest bins a mean is taken over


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


def measure_magnon(maps: sc.DataArray, js: float, gap: float, a: float = MAGNON_A) -> sc.Dataset:
    """Measure the magnon of each sub-pulse, and the intensity where the powder scatters none.

    The band is that of :func:`.magnon_band`. The powder is as strong on both sides of E and has
    nothing between its bands but the elastic line, so any other intensity there is frame overlap or
    the tails of the resolution. Between the bands, the bins closer than ``EDGE_MARGIN`` of Ei to an
    edge, or than twice that to E = 0, are left out. |Q| starts at ``Q_LOWEST``. Every mean but
    ``stripe`` leaves out the ``STRIPE_ROWS`` rows of the highest E a sub-pulse reaches, which frame
    overlap can fill.

    Parameters
    ----------
    maps:
        The maps of :func:`.q_e_maps`.
    js, gap, a:
        The magnon of the powder, as :func:`.magnon_energies`.

    Returns
    -------
    :
        Along ``subpulse``, NaN where a sub-pulse reaches fewer than ``MIN_BINS`` bins:

        - ``band``, the mean of the map in the band, on both sides;
        - ``gain_over_loss``, the mean in the band at negative E over that at positive E, in the bins
          reached on both sides;
        - ``between``, the mean between the two bands, over ``band``;
        - ``stripe``, the brightest of the ``STRIPE_ROWS`` rows of the highest E reached, over the
          mean of as many below them.
    """
    maps = maps.transpose(["subpulse", "energy_transfer", "Q"])
    energy = sc.midpoints(maps.coords["energy_transfer"].to(unit="meV")).values[:, None]
    q = sc.midpoints(maps.coords["Q"].to(unit="1/Å")).values
    low, high = magnon_band(q, a=a, js=js, gap=gap)
    size = np.abs(energy)
    in_band = (size >= low) & (size <= high) & (q > Q_LOWEST)
    names = ("band", "gain_over_loss", "between", "stripe")
    measured: dict[str, list[float]] = {name: [] for name in names}
    for values, ei in zip(maps.values, maps.coords["incident_energy"].to(unit="meV").values):
        stripe = _stripe(values)
        values = values.copy()
        values[np.flatnonzero(np.isfinite(values).any(axis=1))[-STRIPE_ROWS:]] = np.nan
        both = np.isfinite(values) & np.isfinite(values[::-1])
        margin = EDGE_MARGIN * ei
        band = _mean(values, in_band)
        between = (size < low - margin) & (size > 2 * margin) & (q > Q_LOWEST)
        gain = _mean(values, in_band & both & (energy < 0))
        measured["band"].append(band)
        measured["gain_over_loss"].append(gain / _mean(values, in_band & both & (energy > 0)))
        measured["between"].append(_mean(values, between) / band)
        measured["stripe"].append(stripe)
    return sc.Dataset(
        {
            name: sc.array(
                dims=["subpulse"], values=numbers, unit=maps.unit if name == "band" else ""
            )
            for name, numbers in measured.items()
        },
        coords={"incident_energy": maps.coords["incident_energy"]},
    )


def _mean(values: np.ndarray, bins: np.ndarray) -> float:
    """Return the mean of the bins chosen that are reached, NaN if fewer than ``MIN_BINS``."""
    chosen = values[bins & np.isfinite(values)]
    return float(chosen.mean()) if chosen.size >= MIN_BINS else np.nan


def _stripe(values: np.ndarray) -> float:
    """Return the brightest of the top rows of a map over the mean of those below them.

    NaN if the rows below them are empty.

    Examples
    --------
    >>> _stripe(np.repeat([1.0] * 9 + [4.0, np.nan], 3).reshape(11, 3))
    4.0
    """
    rows = np.array([row[np.isfinite(row)].mean() for row in values if np.isfinite(row).any()])
    below = rows[-2 * STRIPE_ROWS : -STRIPE_ROWS]
    return float(rows[-STRIPE_ROWS:].max() / below.mean()) if below.sum() > 0 else np.nan


def measures_table(measures: sc.Dataset) -> str:
    """Return the measures of :func:`measure_magnon` as a Markdown table, one row per sub-pulse.

    A dash is a measure the sub-pulse does not reach.
    """

    def shown(value: float, form: str) -> str:
        return "–" if np.isnan(value) else form.format(value)

    energies = measures.coords["incident_energy"].to(unit="meV").values
    columns = (measures[name].values for name in ("gain_over_loss", "between", "stripe"))
    rows = [
        [
            f"{i}",
            f"{ei:.2f} meV",
            shown(ratio, "{:.2f}"),
            "< 0.1 %" if between < 1e-3 else shown(between, "{:.1%}").replace("%", " %"),
            shown(stripe, "{:.1f}"),
        ]
        for i, (ei, ratio, between, stripe) in enumerate(zip(energies, *columns))
    ]
    header = ["Sub-pulse", "Ei", "Gain / loss", "Between the bands", "Top stripe"]
    return cli.markdown_table(header, rows)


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

    The maps are those of :func:`.plot_q_e_maps`. The dashed lines are the lowest and the highest
    energy of the magnon at each |Q|, :func:`.magnon_band`, at positive E, where the powder creates
    the magnon, and mirrored at negative E, where it annihilates it.

    Parameters
    ----------
    maps:
        The maps of :func:`.q_e_maps`.
    js, gap, a:
        The magnon of the powder, as :func:`.magnon_energies`.
    percentile, columns, log:
        As :func:`.plot_q_e_maps`.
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

    On the left, the map of :func:`.combined_q_e_map`; on the right, the model,
    :func:`.magnon_powder_map`, in the same bins, without resolution. Each has its own color scale:
    the model is one magnon per side, in 1/meV, and the map is per steradian and per incident
    neutron, so they differ by a factor this figure does not set. The dashed lines are the edges of
    the band, as in :func:`plot_magnon_maps`; the solid ones outline the bins each sub-pulse
    reaches.

    Parameters
    ----------
    combined:
        The map of :func:`.combined_q_e_map`.
    maps:
        The maps of :func:`.q_e_maps` of the same neutrons, in the same bins.
    js, gap, a:
        The magnon of the powder, as :func:`.magnon_energies`.
    percentile:
        The top of each color scale, as :func:`.plot_q_e_maps`.
    model_percentile:
        That of the model, if not ``percentile``: the map of the neutrons is noisy where few
        sub-pulses reach, which a lower ``percentile`` leaves out of its scale, while the model is
        smooth.
    directions:
        The number of directions of :func:`.sphere_directions` the model averages over: more than
        the table of the powder, so that it is smooth on the bins of the map.
    rings:
        True if the powder has the Bragg rings of its cell; the model then has them too, at E = 0.
    incoherent:
        The ratio of ``sigma_inc`` to ``sigma_coh`` of the powder; 0 for no incoherent line.
    log:
        True for log color scales.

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
        fig.suptitle(f"{title}\n{bins_title(bins)}", wrap=True)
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

    The color scale spans the wavelengths at ``monitor`` and ``TIME_DISTANCE_COLOR_HEADROOM`` more,
    so before the sample each sub-pulse has its own color, and after it the energy gain and the
    energy loss move the rays along the scale. The time axis ends at the
    ``TIME_DISTANCE_END_PERCENTILE`` percentile of the arrivals. The neutrons the choppers stop are
    left out.

    Parameters
    ----------
    instrument:
        The instrument, with its powder, whose S(|Q|, E) file must exist.
    monitor:
        The name of the monitor before the sample that the diagram starts from.
    title:
        A line above the running conditions.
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


def save_magnon_files(
    instrument: Instrument,
    magnon: Magnon,
    maps: sc.DataArray,
    combined: sc.DataArray,
    folder: Path,
    name: str,
    *,
    instrument_label: str,
    monitor: str,
    percentile: float,
    combined_percentile: float | None = None,
    columns: int = MAP_COLUMNS,
    sample_label: str = "a powder magnon",
    note: str = "",
) -> list[Path]:
    """Draw and measure the S(Q, E) of a run, and save the files of its page.

    The figures are ``<name>_sqe.png``, from :func:`plot_magnon_maps`, ``<name>_combined_sqe.png``,
    the sub-pulses together, from :func:`plot_combined_magnon_map`, and
    ``<name>_time_distance.png``, from :func:`plot_time_distance`. ``<name>_measures.txt`` is the
    table of :func:`measure_magnon`.

    Parameters
    ----------
    instrument:
        The instrument of the run, with the powder.
    magnon:
        The magnon of the powder.
    maps, combined:
        The S(Q, E) of the run, from :func:`reduce_magnon`.
    folder:
        The folder of the files.
    name:
        What the names of the files start with.
    instrument_label, sample_label:
        What the titles call the instrument and the sample.
    monitor:
        Where the time-distance diagram starts: the last monitor before the sample.
    percentile:
        The top of the color scales, as a percentile of the bins of the magnon.
    combined_percentile:
        That of the map of all the sub-pulses together; its model keeps ``percentile``. If
        ``None``, ``percentile``.
    columns:
        The panels in each row of the maps, as :func:`plot_magnon_maps`.
    note:
        What the titles add to the running conditions.

    Returns
    -------
    :
        The files, in the order above.
    """
    title = f"{instrument_label}, {sample_label}"
    conditions = f"{instrument.running_conditions()}{note}"
    n = maps.sizes["subpulse"]
    figures = {
        "sqe": plot_magnon_maps(
            maps,
            f"{title}: S(Q, E) of each of the {n} sub-pulses\n{conditions}",
            js=magnon.js,
            gap=magnon.gap,
            percentile=percentile,
            columns=columns,
        ),
        "combined_sqe": plot_combined_magnon_map(
            combined,
            maps,
            f"{title}: S(Q, E) of all the {n} sub-pulses together\n{conditions}",
            js=magnon.js,
            gap=magnon.gap,
            percentile=percentile if combined_percentile is None else combined_percentile,
            model_percentile=percentile,
            rings=True,
            incoherent=INCOHERENT,
        ),
        "time_distance": plot_time_distance(
            instrument, monitor, f"{title}: from {monitor} to the detector"
        ),
    }
    files = []
    for kind, fig in figures.items():
        files.append(cli.save_figure(fig, folder / f"{name}_{kind}.png"))
        plt.close(fig)
    measures = measures_table(measure_magnon(maps, js=magnon.js, gap=magnon.gap))
    return [*files, cli.save_text(measures, folder / f"{name}_measures.txt")]
