"""The elastic resolution of T-Rex at the three wavelengths, from vanadium, in one figure.

:mod:`.elastic_resolution_incoherent_short`, :mod:`.elastic_resolution_incoherent_middle` and
:mod:`.elastic_resolution_incoherent_long` each run the vanadium cylinder in the four modes of
``MODES``, at a ``lambda0`` of 1, 2 and 3 Å. :func:`analyze` reduces the runs of all three with
their own ``reduce_runs``, fits the elastic lines with :func:`.fit_elastic_lines`, and draws them
together with :func:`plot_wavelengths`: the FWHM, the FWHM as a fraction of Ei, and the flux of
each sub-pulse, against Ei. It runs no McStas: the three modules make the runs.

Run it with::

    pixi run python -m mcdgs.diagnostics.trex.elastic_resolution_wavelengths
"""

from pathlib import Path
from types import ModuleType

import matplotlib.pyplot as plt
import numpy as np
import scipp as sc
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.elastic_resolution import FONT_SIZE, fit_elastic_lines
from mcdgs.diagnostics.trex import elastic_resolution_incoherent_long as long
from mcdgs.diagnostics.trex import elastic_resolution_incoherent_middle as middle
from mcdgs.diagnostics.trex import elastic_resolution_incoherent_short as short
from mcdgs.diagnostics.trex.elastic_resolution_incoherent_short import (
    MODE_COLORS,
    MODE_LABELS,
    MODES,
)
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.model import TRex

NAME = "trex_elastic_resolution_wavelengths"
DIAGNOSTICS: tuple[ModuleType, ...] = (short, middle, long)  # by lambda0, short to long
LAMBDA0_MARKERS = {1.0: "o", 2.0: "s", 3.0: "^"}  # Å: the marker of the sub-pulses of each lambda0


def lambda0_of(diagnostic: ModuleType) -> float:
    """Return the ``lambda0`` of one of ``DIAGNOSTICS``, in Å.

    Examples
    --------
    >>> [lambda0_of(diagnostic) for diagnostic in DIAGNOSTICS]
    [1.0, 2.0, 3.0]
    """
    return float(diagnostic.LAMBDA0)


def reduce_wavelengths(
    modes: tuple[Mode, ...] = MODES,
) -> dict[float, tuple[dict[Mode, sc.Dataset], dict[Mode, sc.DataArray]]]:
    """Reduce the runs of every mode at every ``lambda0``, and fit their elastic lines.

    Parameters
    ----------
    modes:
        The modes, whose runs each of ``DIAGNOSTICS`` made.

    Returns
    -------
    :
        By ``lambda0`` in Å: the fits of :func:`.fit_elastic_lines` and the sub-pulses of
        :func:`.sample_runs.subpulse_timing`, with their flux, each by mode.
    """
    reduced = {}
    for diagnostic in DIAGNOSTICS:
        lines: dict[Mode, sc.Dataset] = {}
        pulses: dict[Mode, sc.DataArray] = {}
        for mode in modes:
            reduction = diagnostic.reduce_runs(mode)
            lines[mode] = fit_elastic_lines(reduction.spectra)
            pulses[mode] = reduction.pulses
        reduced[lambda0_of(diagnostic)] = (lines, pulses)
    return reduced


def plot_wavelengths(
    reduced: dict[float, tuple[dict[Mode, sc.Dataset], dict[Mode, sc.DataArray]]], title: str
) -> Figure:
    """Draw the FWHM, the FWHM over Ei and the flux of each sub-pulse, at every ``lambda0``.

    Three panels on one logarithmic Ei axis: the FWHM of the elastic line, on a logarithmic axis,
    with the error of its fit; the FWHM as a fraction of Ei; and the flux at the pre-sample
    monitor, without errors, as :func:`.elastic_resolution_incoherent_short.plot_resolutions`
    draws it. Each sub-pulse is a point in the color of its mode, ``MODE_COLORS``, and with the
    marker of its ``lambda0``, ``LAMBDA0_MARKERS``; in the flux, the sub-pulses of one mode and
    ``lambda0`` are joined.

    Parameters
    ----------
    reduced:
        As :func:`reduce_wavelengths` returns it.
    title:
        The title of the figure.

    Returns
    -------
    :
        The figure.
    """
    with plt.rc_context({"font.size": FONT_SIZE}):
        fig, axes = plt.subplots(1, 3, figsize=(21, 6.5), sharex=True, layout="constrained")
        fig.suptitle(title)
        absolute, relative, flux_panel = axes
        modes: list[Mode] = []
        for lambda0, (lines, pulses) in reduced.items():
            marker = LAMBDA0_MARKERS[lambda0]
            for mode, fits in lines.items():
                if mode not in modes:
                    modes.append(mode)
                color = MODE_COLORS.get(mode, "k")
                ei = fits.coords["incident_energy"].to(unit="meV").values
                fwhm = fits["fwhm"]
                error = np.sqrt(fwhm.variances)
                style = {"color": color, "fmt": marker, "ms": 6, "capsize": 2, "lw": 1}
                absolute.errorbar(ei, fwhm.values, yerr=error, **style)
                relative.errorbar(ei, 100 * fwhm.values / ei, yerr=100 * error / ei, **style)
                flux_ei = pulses[mode].coords["incident_energy"].to(unit="meV").values
                flux = pulses[mode].to(unit="1/s").values / 1e6
                # joined within a mode and lambda0: the flux follows the spectrum of the frame
                flux_panel.plot(flux_ei, flux, marker=marker, ms=6, lw=1, color=color)
        absolute.set(ylabel="FWHM [meV]", yscale="log", title="The width of the elastic line")
        relative.set(ylabel="FWHM / Ei [%]", title="As a fraction of Ei")
        flux_panel.set(
            ylabel="Neutrons through the whole monitor [$10^6$ n/s]",
            title="The flux at the pre-sample monitor",
        )
        relative.set_ylim(bottom=0)
        flux_panel.set_ylim(bottom=0)
        for ax in axes:
            ax.set(xlabel="Ei [meV]", xscale="log")
            ax.grid(True, which="both", alpha=0.3)
        mode_handles = [
            Line2D([], [], color=MODE_COLORS.get(mode, "k"), marker="o", linestyle="none", ms=7)
            for mode in modes
        ]
        absolute.legend(
            mode_handles,
            [MODE_LABELS.get(mode, mode) for mode in modes],
            fontsize="small",
            loc="upper left",
        )
        lambda0_handles = [
            Line2D([], [], color="k", marker=LAMBDA0_MARKERS[lambda0], linestyle="none", ms=7)
            for lambda0 in reduced
        ]
        flux_panel.legend(
            lambda0_handles,
            [f"λ0 = {lambda0:g} Å" for lambda0 in reduced],
            fontsize="small",
            loc="upper right",
        )
    return fig


def analyze(out: Path | None = None, modes: tuple[Mode, ...] = MODES) -> list[Path]:
    """Reduce the runs of every ``lambda0`` and mode, and draw them in one figure.

    It runs no McStas. The file is ``NAME.png``, from :func:`plot_wavelengths`, with ``NAME``
    ``trex_elastic_resolution_wavelengths``.

    Parameters
    ----------
    out:
        Folder of the file. If ``None``, ``trex_elastic_resolution_wavelengths`` in the results
        folder of :meth:`.Workspace.find`.
    modes:
        The modes to reduce, whose runs each of ``DIAGNOSTICS`` made.

    Returns
    -------
    :
        The paths of the files.
    """
    folder = cli.output_folder(out, NAME, TRex.name)
    reduced = reduce_wavelengths(modes)
    # the conditions shared by every lambda0 and mode: those after lambda0
    conditions = short.define_instrument().running_conditions().split(" · ")
    shared = " · ".join(
        part for part in conditions[1:] if part not in modes and not part.startswith("λ0")
    )
    *rest, last = (f"{lambda0:g}" for lambda0 in reduced)
    wavelengths = f"{', '.join(rest)} and {last}" if rest else last
    fig = plot_wavelengths(
        reduced,
        f"T-Rex, vanadium: the elastic resolution at λ0 = {wavelengths} Å, in "
        f"{', '.join(modes)}\n{shared}",
    )
    return [cli.save_figure(fig, folder / f"{NAME}.png")]


if __name__ == "__main__":
    analyze(out=cli.parse_out(__doc__))  # McStas runs only with the main of each diagnostic
