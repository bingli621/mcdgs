"""The elastic resolution of T-Rex in its four modes, against the analytic model, in figures and tables.

What the pages of the elastic resolution share to compare the modes of ``MODES`` at one
``lambda0``: the functions take the fits of :func:`.fit_elastic_lines` and the sub-pulses of
:func:`.sample_runs.subpulse_timing`, by mode, and the geometries of :func:`.model_geometry`.

- :func:`plot_resolutions` and :func:`resolution_table`: the FWHM and the flux of the modes.
- :func:`model_resolutions` and :func:`model_table`: the FWHM of :mod:`.elastic_resolution_model`
  against that of McStas; :func:`model_terms`, :func:`terms_table` and :func:`plot_model_terms`:
  its terms at the Ei of ``lambda0``.
- :func:`literature_resolutions`, :func:`calculations`, :func:`plot_calculations`,
  :func:`calculations_table` and :func:`lechner_table`: the formula of Lechner (2000), the model
  and McStas together.
"""

import matplotlib.pyplot as plt
import numpy as np
import scipp as sc
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.elastic_resolution import FIT_FRACTION, FONT_SIZE
from mcdgs.diagnostics.trex import elastic_resolution_model as model
from mcdgs.instruments.trex.choppers import Mode

MODES: tuple[Mode, ...] = ("FF", "FR", "RF", "RR")  # coarse to fine; FF, first, is the reference
# C0 to C3 from the finest resolution to the coarsest
MODE_COLORS: dict[Mode, str] = {"RR": "C0", "RF": "C1", "FR": "C2", "FF": "C3"}
MODE_LABELS: dict[Mode, str] = {
    "FF": "FF, high flux",
    "FR": "FR, narrow monochromatic slits",
    "RF": "RF, narrow pulse-shaping slits",
    "RR": "RR, high resolution",
}
MODEL_POINTS = 60  # the incident energies of the analytic model, across those of the sub-pulses
TERMS = ("pulse_shaping", "monochromatic", "sample", "total")  # of the analytic model
TERM_LABELS = {
    "pulse_shaping": "Pulse-shaping choppers",
    "monochromatic": "Monochromatic choppers",
    "sample": "Sample",
    "total": "All three",
}
TERM_COLORS = {"pulse_shaping": "C4", "monochromatic": "C5", "sample": "C7", "total": "k"}
# the calculations of the width, with their label and line style: eq. (3) of Lechner (2000) with
# the opening times of the slits, the same with those of the beam, and the model
CALCULATIONS = {
    "literature": ("Lechner eq. (3): slit openings, quadrature", "--"),
    "beam": ("Beam openings, quadrature", ":"),
    "model": ("Model: beam openings, convolution", "-"),
}
RATIO_LEGEND_ROOM = 1.4  # the y axis of the ratios of plot_resolutions, past the highest


def model_resolutions(
    lines: dict[Mode, sc.Dataset],
    geometries: dict[Mode, model.ResolutionGeometry],
    points: int | None = MODEL_POINTS,
) -> dict[Mode, sc.Dataset]:
    """Compute the analytic FWHM of :mod:`.elastic_resolution_model` across the Ei of each mode.

    Parameters
    ----------
    lines:
        The fits of :func:`.fit_elastic_lines`, by mode: the model spans their Ei.
    geometries:
        The geometries of :func:`.model_geometry`, by mode, those of ``lines`` among them.
    points:
        The incident energies of the model, evenly spaced. If ``None``, the Ei of the sub-pulses.

    Returns
    -------
    :
        The widths of :func:`.elastic_resolution_model.elastic_resolution` in ``geometries``,
        by mode.
    """
    models = {}
    for mode, fits in lines.items():
        ei = fits.coords["incident_energy"].to(unit="meV")
        if points is not None:
            ei = sc.linspace("incident_energy", ei.min(), ei.max(), points)
        models[mode] = model.elastic_resolution(geometries[mode], ei, FIT_FRACTION)
    return models


def literature_resolutions(
    lines: dict[Mode, sc.Dataset],
    geometries: dict[Mode, model.ResolutionGeometry],
    points: int | None = MODEL_POINTS,
    openings: str = "slit",
) -> dict[Mode, sc.Dataset]:
    """Compute the FWHM of the formula of the literature across the Ei of each mode.

    Parameters
    ----------
    lines:
        The fits of :func:`.fit_elastic_lines`, by mode: the curves span their Ei.
    geometries:
        As :func:`model_resolutions`.
    points:
        As :func:`model_resolutions`.
    openings:
        As :func:`.elastic_resolution_model.literature_resolution`.

    Returns
    -------
    :
        The widths of :func:`.elastic_resolution_model.literature_resolution` in
        ``geometries``, by mode.
    """
    curves = {}
    for mode, fits in lines.items():
        ei = fits.coords["incident_energy"].to(unit="meV")
        if points is not None:
            ei = sc.linspace("incident_energy", ei.min(), ei.max(), points)
        curves[mode] = model.literature_resolution(geometries[mode], ei, openings)
    return curves


def calculations(
    lines: dict[Mode, sc.Dataset],
    geometries: dict[Mode, model.ResolutionGeometry],
    points: int | None,
) -> dict[str, dict[Mode, sc.Dataset]]:
    """Compute the FWHM of the three calculations of ``CALCULATIONS`` across the Ei of each mode.

    Parameters
    ----------
    lines:
        The fits of :func:`.fit_elastic_lines`, by mode.
    geometries:
        As :func:`model_resolutions`.
    points:
        As :func:`model_resolutions`.

    Returns
    -------
    :
        By calculation, as ``CALCULATIONS`` names them, the widths by mode.
    """
    return {
        "literature": literature_resolutions(lines, geometries, points, "slit"),
        "beam": literature_resolutions(lines, geometries, points, "beam"),
        "model": model_resolutions(lines, geometries, points),
    }


def model_terms(
    geometries: dict[Mode, model.ResolutionGeometry], calculation: str = "model"
) -> tuple[float, dict[Mode, sc.Dataset]]:
    """Compute the FWHM of each term at the Ei of ``lambda0``, in every mode.

    Parameters
    ----------
    geometries:
        The geometries of :func:`.model_geometry`, by mode, with the same ``lambda0``.
    calculation:
        ``"model"``, :func:`.elastic_resolution_model.elastic_resolution`, or ``"literature"``,
        :func:`.elastic_resolution_model.literature_resolution` with the openings of the slits.

    Returns
    -------
    :
        The Ei of ``lambda0``, in meV, and the widths there, by mode.

    Raises
    ------
    ValueError
        If ``calculation`` is neither ``"model"`` nor ``"literature"``.
    """
    if calculation not in ("model", "literature"):
        raise ValueError(f"calculation {calculation!r} is not 'model' or 'literature'")
    ei = model.energy_of(next(iter(geometries.values())).lambda0)
    energies = sc.array(dims=["incident_energy"], values=[ei], unit="meV")
    if calculation == "literature":
        return ei, {
            mode: model.literature_resolution(geometry, energies)
            for mode, geometry in geometries.items()
        }
    return ei, {
        mode: model.elastic_resolution(geometry, energies, FIT_FRACTION)
        for mode, geometry in geometries.items()
    }


def resolution_table(lines: dict[Mode, sc.Dataset], pulses: dict[Mode, sc.DataArray]) -> str:
    """Return the FWHM and the flux of each sub-pulse in every mode, as a Markdown table.

    The n-th sub-pulse of one mode is the n-th of another: the modes share ``lambda0`` and
    ``rrm``, so the sub-pulses have the same Ei.

    Parameters
    ----------
    lines:
        The fits of :func:`.fit_elastic_lines`, by mode, with the same sub-pulses.
    pulses:
        The sub-pulses of :func:`.sample_runs.subpulse_timing`, by mode, with their flux at the
        pre-sample monitor.

    Returns
    -------
    :
        One row per sub-pulse: its Ei in the first mode, the FWHM, FWHM / Ei and flux of each
        mode, and the FWHM and the flux of each mode after the first over those of the first.
    """
    modes = list(lines)
    first = modes[0]
    header = ["Sub-pulse", f"Ei {first}"]
    for mode in modes:
        header += [f"FWHM {mode}", f"FWHM / Ei {mode}", f"Flux {mode}"]
    for mode in modes[1:]:
        header += [f"FWHM {mode} / {first}", f"Flux {mode} / {first}"]
    rows = []
    for i, ei in enumerate(lines[first].coords["incident_energy"].to(unit="meV").values):
        row = [f"{i}", f"{ei:.2f} meV"]
        for mode in modes:
            fwhm = lines[mode]["fwhm"]
            row += [
                f"{fwhm.values[i]:.3f} ± {np.sqrt(fwhm.variances[i]):.3f} meV",
                f"{100 * fwhm.values[i] / ei:.2f} %",
                f"{pulses[mode].values[i]:.2e} n/s",
            ]
        for mode in modes[1:]:
            width = lines[mode]["fwhm"].values[i] / lines[first]["fwhm"].values[i]
            flux = pulses[mode].values[i] / pulses[first].values[i]
            row += [f"{width:.2f}", f"{flux:.2f}"]
        rows.append(row)
    return cli.markdown_table(header, rows)


def model_table(lines: dict[Mode, sc.Dataset], models: dict[Mode, sc.Dataset]) -> str:
    """Return the FWHM of the simulated lines and of the analytic model, as a Markdown table.

    Parameters
    ----------
    lines:
        The fits of :func:`.fit_elastic_lines`, by mode, with the same sub-pulses.
    models:
        The widths of :func:`model_resolutions` at the Ei of the sub-pulses, by mode.

    Returns
    -------
    :
        One row per sub-pulse: its Ei in the first mode, then in each mode the FWHM of McStas, of
        the model, and the model over McStas.
    """
    modes = list(lines)
    first = modes[0]
    header = ["Sub-pulse", f"Ei {first}"]
    for mode in modes:
        header += [f"McStas {mode}", f"Model {mode}", f"Model / McStas {mode}"]
    rows = []
    for i, ei in enumerate(lines[first].coords["incident_energy"].to(unit="meV").values):
        row = [f"{i}", f"{ei:.2f} meV"]
        for mode in modes:
            fwhm = lines[mode]["fwhm"]
            width = models[mode]["fwhm"].values[i]
            row += [
                f"{fwhm.values[i]:.3f} ± {np.sqrt(fwhm.variances[i]):.3f} meV",
                f"{width:.3f} meV",
                f"{width / fwhm.values[i]:.3f}",
            ]
        rows.append(row)
    return cli.markdown_table(header, rows)


def terms_table(ei: float, terms: dict[Mode, sc.Dataset]) -> str:
    """Return the FWHM of each term of the analytic model at one Ei, as a Markdown table.

    Parameters
    ----------
    ei:
        The incident energy, in meV.
    terms:
        The widths of :func:`model_terms`, by mode.

    Returns
    -------
    :
        One row per mode: the FWHM of the pulse-shaping choppers, of the monochromatic choppers
        and of the sample, each alone, and of the three together, in meV and as a fraction of Ei.
    """
    header = ["Mode", "Pulse-shaping", "Monochromatic", "Sample", "All three", "All three / Ei"]
    rows = []
    for mode, widths in terms.items():
        # the dataset names the width of the three together fwhm
        values = [widths["fwhm" if name == "total" else name].values[0] for name in TERMS]
        rows.append(
            [mode, *(f"{value:.3f} meV" for value in values), f"{100 * values[-1] / ei:.2f} %"]
        )
    return cli.markdown_table(header, rows)


def calculations_table(
    lines: dict[Mode, sc.Dataset], at_subpulses: dict[str, dict[Mode, sc.Dataset]]
) -> str:
    """Return each calculation of ``CALCULATIONS`` over McStas at each sub-pulse, as Markdown.

    Parameters
    ----------
    lines:
        The fits of :func:`.fit_elastic_lines`, by mode, with the same sub-pulses.
    at_subpulses:
        The widths of :func:`calculations` at the Ei of the sub-pulses, by calculation and mode.

    Returns
    -------
    :
        One row per sub-pulse: its Ei in the first mode, then in each mode each calculation over
        the FWHM of McStas.
    """
    modes = list(lines)
    first = modes[0]
    short = {"literature": "Lechner", "beam": "Beam, quadrature", "model": "Model"}
    header = ["Sub-pulse", f"Ei {first}"]
    for mode in modes:
        header += [f"{short[name]} / McStas {mode}" for name in CALCULATIONS]
    rows = []
    for i, ei in enumerate(lines[first].coords["incident_energy"].to(unit="meV").values):
        row = [f"{i}", f"{ei:.2f} meV"]
        for mode in modes:
            mcstas = lines[mode]["fwhm"].values[i]
            row += [
                f"{at_subpulses[name][mode]['fwhm'].values[i] / mcstas:.3f}"
                for name in CALCULATIONS
            ]
        rows.append(row)
    return cli.markdown_table(header, rows)


def lechner_table(
    pulses: dict[Mode, sc.DataArray], geometries: dict[Mode, model.ResolutionGeometry]
) -> str:
    """Return the opening times, their ratio and the intensity rule of Lechner (2000), as Markdown.

    At the sub-pulse nearest the Ei of ``lambda0``: the FWHM ``τ1`` and ``τ2`` of the openings of
    the pulse-shaping and monochromatic pairs, :func:`.elastic_resolution_model.opening_of`, their
    ratio ``ρ`` against the optimum ``ρ_opt`` of eq. (4), and the intensity over that of the first
    mode three ways: ``τ1 τ2`` as eq. (1) has it, the product of the areas of the two openings, and
    the flux of McStas at the pre-sample monitor.

    Parameters
    ----------
    pulses:
        The sub-pulses of :func:`.sample_runs.subpulse_timing`, by mode, with their flux.
    geometries:
        The geometries of :func:`.model_geometry`, by mode, those of ``pulses`` among them.

    Returns
    -------
    :
        One row per mode.
    """
    modes = list(pulses)
    openings = {}
    for mode in modes:
        geometry = geometries[mode]
        openings[mode] = [model.opening_of(getattr(geometry, name)) for name in model.PAIRS]
    ei = model.energy_of(geometries[modes[0]].lambda0)
    first = pulses[modes[0]]
    index = int(np.argmin(np.abs(first.coords["incident_energy"].to(unit="meV").values - ei)))
    (tau1_first, area1_first), (tau2_first, area2_first) = openings[modes[0]]
    header = [
        "Mode",
        "τ1",
        "τ2",
        "ρ = τ1 / τ2",
        "ρ_opt",
        f"τ1 τ2 / {modes[0]}",
        f"Areas / {modes[0]}",
        f"McStas flux / {modes[0]}",
    ]
    rows = []
    for mode in modes:
        (tau1, area1), (tau2, area2) = openings[mode]
        flux = pulses[mode].values[index] / first.values[index]
        rows.append(
            [
                mode,
                f"{tau1 * 1e6:.0f} µs",
                f"{tau2 * 1e6:.1f} µs",
                f"{tau1 / tau2:.1f}",
                f"{model.optimal_ratio(geometries[mode]):.1f}",
                f"{tau1 * tau2 / (tau1_first * tau2_first):.2f}",
                f"{area1 * area2 / (area1_first * area2_first):.2f}",
                f"{flux:.2f}",
            ]
        )
    return cli.markdown_table(header, rows)


def plot_resolutions(
    lines: dict[Mode, sc.Dataset],
    pulses: dict[Mode, sc.DataArray],
    title: str,
    models: dict[Mode, sc.Dataset] | None = None,
) -> Figure:
    """Draw the FWHM of the elastic line and the flux of each sub-pulse against Ei, in every mode.

    Four panels on one Ei axis, each with one linear y axis: the FWHM, the FWHM as a fraction of Ei,
    the flux at the pre-sample monitor, and the FWHM and the flux of each mode after the first over
    those of the first, the price of the resolution. Each sub-pulse is a point, not joined, in the
    color of its mode, ``MODE_COLORS``; in the last panel an open circle is the FWHM and an open
    square the flux. The FWHM has the error of the fit of :func:`.fit_elastic_lines`; the flux has
    none: :func:`.find_patches` sums the intensity of the monitor without its errors, which are
    small from 1e9 rays. The n-th sub-pulse of one mode is the n-th of another, as in
    :func:`resolution_table`. The first panel also draws the FWHM of ``models``, the analytic
    model of :mod:`.elastic_resolution_model`, as a line in the color of its mode.

    Parameters
    ----------
    lines:
        The fits of :func:`.fit_elastic_lines`, by mode, with the same sub-pulses.
    pulses:
        The sub-pulses of :func:`.sample_runs.subpulse_timing`, by mode, with their flux.
    title:
        The title of the figure.
    models:
        The widths of :func:`model_resolutions`, by mode. If ``None``, no lines.

    Returns
    -------
    :
        The figure.
    """
    modes = list(lines)
    first = modes[0]
    with plt.rc_context({"font.size": FONT_SIZE}):
        fig, axes = plt.subplots(2, 2, figsize=(16, 11), sharex=True, layout="constrained")
        fig.suptitle(title)
        (absolute, relative), (flux_panel, ratios) = axes
        for mode in modes:
            color = MODE_COLORS.get(mode, "k")
            ei = lines[mode].coords["incident_energy"].to(unit="meV").values
            fwhm = lines[mode]["fwhm"]
            error = np.sqrt(fwhm.variances)
            style = {"color": color, "fmt": "o", "ms": 7, "capsize": 3}
            label = MODE_LABELS.get(mode, mode)
            absolute.errorbar(ei, fwhm.values, yerr=error, label=label, **style)
            if models is not None and mode in models:
                curve = models[mode]
                absolute.plot(
                    curve.coords["incident_energy"].values,
                    curve["fwhm"].values,
                    color=color,
                    lw=1.5,
                )
            relative.errorbar(ei, 100 * fwhm.values / ei, yerr=100 * error / ei, **style)
            flux_ei = pulses[mode].coords["incident_energy"].to(unit="meV").values
            flux = pulses[mode].to(unit="1/s").values / 1e6
            flux_panel.plot(flux_ei, flux, linestyle="none", marker="o", ms=7, color=color)
        ei = lines[first].coords["incident_energy"].to(unit="meV").values
        for mode in modes[1:]:
            color = MODE_COLORS.get(mode, "k")
            width = lines[mode]["fwhm"].data / lines[first]["fwhm"].data  # with the fit errors
            flux = pulses[mode].values / pulses[first].values
            ratios.errorbar(
                ei,
                width.values,
                yerr=np.sqrt(width.variances),
                color=color,
                fmt="o",
                ms=7,
                markerfacecolor="none",
                capsize=3,
                label=f"FWHM {mode} / {first}",
            )
            ratios.plot(
                ei,
                flux,
                linestyle="none",
                marker="s",
                ms=7,
                markerfacecolor="none",
                color=color,
                label=f"Flux {mode} / {first}",
            )
        absolute.set(ylabel="FWHM [meV]", title="The width of the elastic line")
        relative.set(ylabel="FWHM / Ei [%]", title="As a fraction of Ei")
        flux_panel.set(
            xlabel="Ei [meV]",
            ylabel="Neutrons through the whole monitor [$10^6$ n/s]",
            title="The flux at the pre-sample monitor",
        )
        ratios.set(
            xlabel="Ei [meV]",
            ylabel=f"Ratio to {first}",
            title=f"The price of the resolution, over {first}",
        )
        for ax in axes.flat:
            ax.grid(True, alpha=0.3)
            ax.set_ylim(bottom=0)
        ratios.set_ylim(top=RATIO_LEGEND_ROOM * ratios.get_ylim()[1])  # the legend above the data
        handles, labels = absolute.get_legend_handles_labels()
        if models:
            handles.append(Line2D([], [], color="gray", lw=1.5))
            labels.append("Lines: the analytic model")
        absolute.legend(handles, labels, loc="upper left")
        handles, labels = ratios.get_legend_handles_labels()  # the FWHM in one column, the flux
        order = sorted(range(len(labels)), key=lambda i: not labels[i].startswith("FWHM"))
        ratios.legend(
            [handles[i] for i in order],
            [labels[i] for i in order],
            ncols=2,
            fontsize="small",
            loc="upper center",
        )
    return fig


def plot_calculations(
    lines: dict[Mode, sc.Dataset],
    curves: dict[str, dict[Mode, sc.Dataset]],
    at_subpulses: dict[str, dict[Mode, sc.Dataset]],
    title: str,
) -> Figure:
    """Draw the FWHM of McStas and of the three calculations of ``CALCULATIONS``, in every mode.

    One column per mode. The top row draws the FWHM of the simulated lines, points with the error
    of their fit, and of each calculation, a line; the bottom row each calculation over McStas at
    the Ei of the sub-pulses, with the error of the fit.

    Parameters
    ----------
    lines:
        The fits of :func:`.fit_elastic_lines`, by mode.
    curves:
        The widths of :func:`calculations` across the Ei, by calculation and mode.
    at_subpulses:
        The widths of :func:`calculations` at the Ei of the sub-pulses, by calculation and mode.
    title:
        The title of the figure.

    Returns
    -------
    :
        The figure.
    """
    modes = list(lines)
    with plt.rc_context({"font.size": FONT_SIZE}):
        fig, axes = plt.subplots(
            2,
            len(modes),
            figsize=(5 * len(modes), 10),
            sharex=True,
            sharey="row",
            squeeze=False,
            layout="constrained",
        )
        fig.suptitle(title)
        for column, mode in enumerate(modes):
            top, bottom = axes[0, column], axes[1, column]
            color = MODE_COLORS.get(mode, "k")
            ei = lines[mode].coords["incident_energy"].to(unit="meV").values
            fwhm = lines[mode]["fwhm"]
            error = np.sqrt(fwhm.variances)
            top.errorbar(
                ei, fwhm.values, yerr=error, fmt="o", ms=6, capsize=3, color=color, label="McStas"
            )
            for name, (label, style) in CALCULATIONS.items():
                curve = curves[name][mode]
                top.plot(
                    curve.coords["incident_energy"].values,
                    curve["fwhm"].values,
                    color="k",
                    linestyle=style,
                    lw=1.5,
                    label=label,
                )
                ratio = at_subpulses[name][mode]["fwhm"].values / fwhm.values
                bottom.errorbar(
                    ei,
                    ratio,
                    yerr=ratio * error / fwhm.values,
                    fmt="o",
                    ms=5,
                    capsize=2,
                    color="k",
                    markerfacecolor="none" if name != "model" else "k",
                    linestyle=style,
                    lw=1,
                    label=label,
                )
            bottom.axhline(1, color=color, lw=1.5)
            top.set(title=MODE_LABELS.get(mode, mode))
            bottom.set(xlabel="Ei [meV]")
            for ax in (top, bottom):
                ax.grid(True, alpha=0.3)
            top.set_ylim(bottom=0)
        axes[0, 0].set(ylabel="FWHM [meV]")
        axes[1, 0].set(ylabel="Calculation / McStas")
        axes[0, 0].legend(fontsize="small", loc="upper left")
    return fig


def plot_model_terms(
    ei: float, geometries: dict[Mode, model.ResolutionGeometry], title: str
) -> Figure:
    """Draw the distribution of δE of each term of the analytic model, and of the three together.

    One panel per mode, at one Ei, each distribution over its own highest value, so that their
    widths compare. The legend gives the FWHM of each, as :func:`.elastic_resolution_model.fwhm_of`
    fits it.

    Parameters
    ----------
    ei:
        The incident energy, in meV.
    geometries:
        The geometries of :func:`.model_geometry`, by mode, one panel each.
    title:
        The title of the figure.

    Returns
    -------
    :
        The figure.
    """
    modes = list(geometries)
    columns = 2
    rows = -(-len(modes) // columns)
    with plt.rc_context({"font.size": FONT_SIZE}):
        fig, axes = plt.subplots(
            rows,
            columns,
            figsize=(16, 5.5 * rows),
            sharex=True,
            squeeze=False,
            layout="constrained",
        )
        fig.suptitle(title)
        for ax, mode in zip(axes.flat, modes):
            shapes = model.line_shapes(geometries[mode], ei)
            for name in TERMS:
                energies, density = shapes[name]
                fwhm = model.fwhm_of(energies, density, FIT_FRACTION)
                ax.plot(
                    energies,
                    density / density.max(),
                    color=TERM_COLORS[name],
                    lw=2.5 if name == "total" else 1.5,
                    label=f"{TERM_LABELS[name]}: FWHM {fwhm:.3f} meV",
                )
            ax.set(title=MODE_LABELS.get(mode, mode), ylabel="Over its highest value")
            ax.set_ylim(0, 1.45)  # the legend above the lines
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize="small", loc="upper left")
        for ax in axes.flat[len(modes) :]:
            ax.set_visible(False)
        for ax in axes[-1]:
            ax.set(xlabel="δE, the error of the energy transfer [meV]")
            ax.set_xlim(-2.5, 2.5)
    return fig
