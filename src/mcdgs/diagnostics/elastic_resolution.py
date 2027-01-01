"""The elastic resolution from vanadium, and S(Q, E) maps, drawn for any instrument.

The spectra are those of :func:`.energy_spectra`, the fits those of :func:`.fit_elastic_lines`, and
the maps those of :func:`.q_e_maps`.
"""

import matplotlib.pyplot as plt
import numpy as np
import scipp as sc
from matplotlib.colors import Colormap, LogNorm, Normalize
from matplotlib.figure import Figure

from mcdgs.diagnostics import cli
from mcdgs.reduction.binning import bins_title
from mcdgs.reduction.elastic_lines import gaussian
from mcdgs.reduction.inelastic import DEFAULT_ENERGY_TRANSFER_RATIO

SHIFT = 0.4  # each sub-pulse is lifted above the one below by this much of the highest bin
FONT_SIZE = 14  # pt, of every text of the figure
MAP_COLUMNS = 5  # the maps of the sub-pulses, in rows of this many
# the top of the color scale of the maps, as a percentile of the bins with neutrons: a bin on the
# edge of the coverage, with little of it, can stand far above the rest
MAP_PERCENTILE = 99.9
# the bottom of a log color scale, as a percentile of the bins with neutrons: the few emptiest
# bins, single neutrons of a small weight, would stretch it over decades of nothing else
LOG_FLOOR_PERCENTILE = 1.0


def with_error(value: float, error: float, unit: str = "meV", decimals: int = 3) -> str:
    """Return a value and its error, with as many decimals as the first digit of the error needs.

    At least ``decimals``; more when the error is smaller, so that a narrow line at a long
    wavelength does not read as "± 0.000".

    Parameters
    ----------
    value, error:
        The value and its error, in ``unit``.
    unit:
        The unit written after them.
    decimals:
        The fewest decimals.

    Examples
    --------
    >>> with_error(0.279, 0.004), with_error(0.00842, 0.00017), with_error(0.1013, 0.00097)
    ('0.279 ± 0.004 meV', '0.0084 ± 0.0002 meV', '0.101 ± 0.001 meV')
    """
    if np.isfinite(error) and error > 0:
        first = float(f"{error:.0e}")  # the error to its first digit: 0.00097 is 0.001
        decimals = max(decimals, -int(np.floor(np.log10(first))))
    return f"{value:.{decimals}f} ± {error:.{decimals}f} {unit}"


def lines_table(lines: sc.Dataset) -> str:
    """Return the Gaussian of the elastic line of each sub-pulse as a Markdown table.

    Parameters
    ----------
    lines:
        The fits of :func:`.fit_elastic_lines`.

    Returns
    -------
    :
        One row per sub-pulse: its λi and Ei, the center Ef, σ and FWHM of its Gaussian with
        their errors, as :func:`with_error`, the FWHM as a fraction of Ei, the χ² of the fit per
        degree of freedom, and the intensity of its spectrum. A line not fitted reads "not fitted"
        in place of its fit.
    """

    def fitted(line: sc.DataArray, i: int) -> str:
        return with_error(line.values[i], np.sqrt(line.variances[i]))

    rows = []
    energies = lines.coords["incident_energy"].to(unit="meV").values
    wavelengths = lines.coords["incident_wavelength"].to(unit="Å").values
    for i, (wavelength, ei) in enumerate(zip(wavelengths, energies)):
        fwhm = lines["fwhm"].values[i]
        if np.isnan(fwhm):
            fit = ["not fitted"] * 5
        else:
            fit = [
                fitted(lines["center"], i),
                fitted(lines["sigma"], i),
                fitted(lines["fwhm"], i),
                f"{100 * fwhm / ei:.2f} %",
                f"{lines['reduced_chi2'].values[i]:.1f}",
            ]
        rows.append(
            [
                f"{i}",
                f"{wavelength:.3f} Å",
                f"{ei:.2f} meV",
                *fit,
                f"{lines['intensity'].values[i]:.3e}",
            ]
        )
    header = [
        "Sub-pulse",
        "λi",
        "Ei",
        "Center Ef",
        "σ",
        "FWHM",
        "FWHM / Ei",
        "χ² / dof",
        "Intensity [1/sr]",
    ]
    return cli.markdown_table(header, rows)


def _subpulse_colors(n: int) -> list[tuple[float, float, float, float]]:
    """Return a color of turbo for each of ``n`` sub-pulses, from the shortest wavelength."""
    cmap = plt.get_cmap("turbo")
    return [cmap(x) for x in np.linspace(0.05, 0.95, n)]


def plot_spectra(
    spectra: sc.DataArray,
    lines: sc.Dataset,
    title: str,
    window: tuple[float, float] = DEFAULT_ENERGY_TRANSFER_RATIO,
    shift: float = SHIFT,
) -> Figure:
    """Draw the spectrum of every sub-pulse against E, with its Gaussian and its FWHM.

    Every sub-pulse is drawn over its arrival window, on a linear scale, the empty bins too. They
    are stacked from the highest Ei at the top to the lowest at the bottom.

    Parameters
    ----------
    spectra:
        The spectra of :func:`.energy_spectra`, with their variances.
    lines:
        The fits of :func:`.fit_elastic_lines`.
    window:
        The smallest and the largest ``E / Ei`` of the arrival windows.
    shift:
        How far each sub-pulse is lifted above the one below, as a fraction of the highest bin of
        all.
    """
    spectra = spectra.transpose(["subpulse", "energy_transfer"])
    transfer = sc.midpoints(spectra.coords["energy_transfer"].to(unit="meV")).values
    energies = spectra.coords["incident_energy"].to(unit="meV").values
    colors = _subpulse_colors(spectra.sizes["subpulse"])
    step = shift * float(spectra.values.max())
    levels = np.argsort(np.argsort(energies))  # 0 for the lowest Ei, at the bottom
    highest = energies.max()

    with plt.rc_context({"font.size": FONT_SIZE}):  # every text of the figure
        fig, ax = plt.subplots(figsize=(13, 12), layout="constrained")
        fig.suptitle(f"{title}\n{bins_title({'E': spectra.coords['energy_transfer']})}", wrap=True)
        for i, (values, variances, ei, color, level) in enumerate(
            zip(spectra.values, spectra.variances, energies, colors, levels)
        ):
            inside = (transfer >= window[0] * ei) & (transfer <= window[1] * ei)
            x, y, error = transfer[inside], values[inside], np.sqrt(variances[inside])
            height, center, sigma = (
                lines[name].values[i] for name in ("height", "center", "sigma")
            )
            dense = np.linspace(window[0] * ei, window[1] * ei, 4000)
            lift = level * step
            ax.errorbar(  # points, not joined
                x, y + lift, yerr=error, color=color, fmt="o", ms=1.5, elinewidth=0.5, capsize=0
            )
            # E = Ei - Ef: the Gaussian of Ef, centered at Ei - center in E
            ax.plot(dense, gaussian(dense, height, ei - center, sigma) + lift, color=color, lw=1.0)
            fwhm = lines["fwhm"].values[i]
            width = (
                "not fitted"
                if np.isnan(fwhm)
                else f"FWHM = {fwhm:.2f} meV = {100 * fwhm / ei:.1f} % of Ei"
            )
            ax.annotate(
                f"{i}: Ei = {ei:.1f} meV, {width}",
                (window[0] * highest, lift),
                xytext=(4, 5),
                textcoords="offset points",
                va="bottom",
                color=color,
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.8, "pad": 1},
            )
        ax.set(
            xlim=(window[0] * highest, window[1] * highest),
            xlabel="Energy transfer E = Ei − Ef [meV]",
            ylabel=f"Intensity [{spectra.unit}], each sub-pulse {step:.2g} above the one below",
            title="The elastic line of each sub-pulse, with its Gaussian fit",
        )
        ax.grid(True, alpha=0.3)
    return fig


def plot_resolution(
    lines: sc.Dataset, pulses: sc.DataArray, title: str, monitor: str, log: bool = False
) -> Figure:
    """Draw the FWHM of the elastic line, the FWHM / Ei and the flux of each sub-pulse against Ei.

    The FWHM has the error of its fit. The flux has none: :func:`.find_patches` sums the intensity
    of the monitor without its errors, which are small from 1e9 rays.

    Parameters
    ----------
    lines:
        The fits of :func:`.fit_elastic_lines`.
    pulses:
        The sub-pulses, with their flux.
    monitor:
        The name of the monitor that gives the flux.
    log:
        True for logarithmic axes of Ei and of the FWHM, for Ei over orders of magnitude.
    """
    ei = lines.coords["incident_energy"].to(unit="meV").values
    fwhm = lines["fwhm"]
    error = np.sqrt(fwhm.variances)
    style = {"color": "C0", "fmt": "o", "ms": 7, "capsize": 3}
    with plt.rc_context({"font.size": FONT_SIZE}):
        fig, axes = plt.subplots(1, 3, figsize=(21, 6), sharex=True, layout="constrained")
        fig.suptitle(title, wrap=True)
        absolute, relative, flux_panel = axes
        absolute.errorbar(ei, fwhm.values, yerr=error, **style)
        relative.errorbar(ei, 100 * fwhm.values / ei, yerr=100 * error / ei, **style)
        flux_panel.plot(
            pulses.coords["incident_energy"].to(unit="meV").values,
            pulses.to(unit="1/s").values / 1e6,
            linestyle="none",
            marker="o",
            ms=7,
            color="C0",
        )
        absolute.set(ylabel="FWHM [meV]", title="The width of the elastic line")
        relative.set(ylabel="FWHM / Ei [%]", title="As a fraction of Ei")
        flux_panel.set(
            ylabel="Neutrons through the whole monitor [$10^6$ n/s]",
            title=f"The flux at {monitor}",
        )
        if log:
            absolute.set(xscale="log", yscale="log")  # the panels share the Ei axis
        for ax in axes:
            ax.set(xlabel="Ei [meV]")
            ax.grid(True, which="both" if log else "major", alpha=0.3)
            if ax.get_yscale() == "linear":
                ax.set_ylim(bottom=0)
    return fig


def map_color_scale(
    values: np.ndarray,
    percentile: float = MAP_PERCENTILE,
    log: bool = False,
    scale_bins: np.ndarray | None = None,
) -> tuple[Colormap, Normalize]:
    """Return the colormap and the color scale of S(Q, E) maps of ``values``.

    Linear: turbo, from 0 to the ``percentile`` percentile of the bins with neutrons, those above
    0. Log: viridis, from the ``LOG_FLOOR_PERCENTILE`` percentile of those bins to the
    ``percentile`` one. :func:`masked_map` masks what is white on either: a bin no neutron can
    reach, NaN, and on a log scale an empty one, 0; a bin below the floor has its color.

    Parameters
    ----------
    values:
        The values of all the maps that share the scale; NaN where no neutron can reach.
    percentile:
        The top of the scale, as a percentile of the bins with neutrons.
    log:
        True for a log scale.
    scale_bins:
        True for the bins that set the scale, of the shape of ``values``: such as those of an
        excitation, so that a far brighter elastic line saturates instead. If ``None``, all.

    Returns
    -------
    :
        The colormap and the color scale, for ``pcolormesh``.

    Examples
    --------
    >>> cmap, norm = map_color_scale(np.array([0.0, 1.0, 10.0, 100.0, np.nan]), 100.0, log=True)
    >>> cmap.name, type(norm).__name__, float(norm.vmax)
    ('viridis', 'LogNorm', 100.0)
    >>> bins = np.array([True, True, True, False, False])
    >>> float(map_color_scale(np.array([0.0, 1.0, 10.0, 100.0, np.nan]), 100.0, scale_bins=bins)[1].vmax)
    10.0
    """
    chosen = values if scale_bins is None else values[np.broadcast_to(scale_bins, values.shape)]
    filled = chosen[chosen > 0]
    top = float(np.nanpercentile(filled, percentile))
    if log:
        cmap = plt.get_cmap("viridis").with_extremes(bad="white")
        return cmap, LogNorm(vmin=float(np.nanpercentile(filled, LOG_FLOOR_PERCENTILE)), vmax=top)
    return plt.get_cmap("turbo").with_extremes(bad="white"), Normalize(vmin=0.0, vmax=top)


def masked_map(values: np.ndarray, log: bool = False) -> np.ma.MaskedArray:
    """Return the values of a map to draw: masked where NaN, and, on a log scale, where 0 or less.

    Examples
    --------
    >>> masked_map(np.array([0.0, 1.0, np.nan]), log=True).mask.tolist()
    [True, False, True]
    """
    masked = np.ma.masked_invalid(values)
    return np.ma.masked_less_equal(masked, 0.0) if log else masked


def plot_q_e_maps(
    maps: sc.DataArray,
    title: str,
    columns: int = MAP_COLUMNS,
    percentile: float = MAP_PERCENTILE,
    log: bool = False,
    scale_bins: np.ndarray | None = None,
) -> Figure:
    """Draw the S(Q,E) map of every sub-pulse, |Q| across and E up, from the highest Ei.

    The maps share one color scale, that of :func:`map_color_scale`. A bin a sub-pulse cannot reach
    is white, so the colored area of each map is its coverage; on a log scale the empty bins are
    white too.

    Parameters
    ----------
    maps:
        The maps of :func:`.q_e_maps`.
    columns:
        The number of maps in a row.
    percentile:
        The top of the color scale, as a percentile of the bins with neutrons.
    log:
        True for a log color scale, for maps whose bins span decades, such as Bragg rings over a
        magnon.
    scale_bins:
        The bins that set the color scale, along ``energy_transfer`` then ``Q``, the same in every
        map, or also along ``subpulse`` first. If ``None``, all.
    """
    maps = maps.transpose(["subpulse", "energy_transfer", "Q"])
    q = maps.coords["Q"].to(unit="1/Å").values
    energy = maps.coords["energy_transfer"].to(unit="meV").values
    energies = maps.coords["incident_energy"].to(unit="meV").values
    order = np.argsort(-energies)  # the highest Ei first
    rows = -(-order.size // columns)
    cmap, norm = map_color_scale(maps.values, percentile, log, scale_bins)
    with plt.rc_context({"font.size": FONT_SIZE}):
        fig, axes = plt.subplots(
            rows,
            columns,
            figsize=(5.5 * columns, 4.5 * rows),
            sharex=True,
            sharey=True,
            layout="constrained",
            squeeze=False,
        )
        fig.suptitle(
            f"{title}\n{bins_title({'|Q|': maps.coords['Q'], 'E': maps.coords['energy_transfer']})}",
            wrap=True,
        )
        mesh = None
        for ax, i in zip(axes.flat, order):
            ei = float(energies[i])
            mesh = ax.pcolormesh(
                q,
                energy,
                masked_map(maps.values[i], log),  # white where the sub-pulse cannot reach
                cmap=cmap,
                norm=norm,
            )
            ax.set(
                xlim=(q[0], q[-1]), ylim=(energy[0], energy[-1]), title=f"{i}: Ei = {ei:.1f} meV"
            )
        for ax in axes.flat[order.size :]:
            ax.set_visible(False)
        for ax in axes[-1]:
            ax.set_xlabel("|Q| [1/Å]")
        for ax in axes[:, 0]:
            ax.set_ylabel("E = Ei − Ef [meV]")
        if mesh is not None:
            fig.colorbar(
                mesh,
                ax=axes,
                shrink=0.6,
                extend="both" if log else "max",
                label="S(Q, E) [1/(sr·meV)], normalized by the coverage of each bin",
            )
    return fig
