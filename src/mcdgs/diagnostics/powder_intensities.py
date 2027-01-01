"""The integrated intensity of each Bragg line of a powder, drawn against the expected one.

The lines are those of :func:`.measurement.powder.bragg_lines`.
"""

import matplotlib.pyplot as plt
import numpy as np
import scipp as sc
from matplotlib.figure import Figure

from mcdgs.diagnostics.powder_diffraction import HEADROOM
from mcdgs.reduction.binning import bin_edges, bins_title
from mcdgs.reduction.bragg_lines import LINE_HALF_WIDTH
from mcdgs.reduction.inelastic import DEFAULT_ENERGY_TRANSFER_RATIO


def ratio_summary(lines: sc.DataArray) -> str:
    """Write the mean and the spread of the reduced over the expected intensity of the lines.

    Parameters
    ----------
    lines:
        The lines of :func:`.integrated_intensities`.

    Returns
    -------
    :
        One line, over every line of every sub-pulse that is seen.
    """
    ratio = lines.values / lines.coords["expected"].values
    return (
        f"Bragg lines: reduced / expected = {np.nanmean(ratio):.3f} ± {np.nanstd(ratio):.3f}"
        f" (mean ± spread of {np.isfinite(ratio).sum()} lines of all sub-pulses)"
    )


def plot_integrated_intensities(
    lines: sc.DataArray,
    patterns: sc.DataArray,
    title: str,
    monitor: str,
    half_width: float = LINE_HALF_WIDTH,
    window: tuple[float, float] = DEFAULT_ENERGY_TRANSFER_RATIO,
) -> Figure:
    """Draw the integrated intensity of each line against the expected one, for every sub-pulse.

    On the left, one against the other, with the line where they are equal; on the right, their
    ratio along |Q|, labeled with the Miller indices of the strongest reflection of each line.

    Parameters
    ----------
    lines:
        The lines of :func:`.integrated_intensities`.
    patterns:
        The patterns they are integrated from, for their bins.
    monitor:
        The monitor the intensities are normalized by, as :func:`.plot_powder_patterns`.
    half_width:
        The half width of the windows, in 1/Å, for the title.
    window:
        The smallest and the largest ``E / Ei`` of the arrival windows, which the patterns sum over.
    """
    expected = lines.coords["expected"].values
    q = lines.coords["Q"].values
    wavelengths = lines.coords["incident_wavelength"].to(unit="Å").values
    energies = lines.coords["incident_energy"].to(unit="meV").values
    cmap = plt.get_cmap("turbo")
    colors = [cmap(x) for x in np.linspace(0.05, 0.95, lines.sizes["subpulse"])]

    fig, (direct, ratio) = plt.subplots(1, 2, figsize=(16, 7.5), layout="constrained")
    bins = bins_title({"|Q|": patterns.coords["Q"], "E/Ei": bin_edges("E/Ei", *window)})
    fig.suptitle(f"{title}\n{bins}, each line ±{half_width} 1/Å about its reflections", wrap=True)
    for i, (values, variances, color) in enumerate(zip(lines.values, lines.variances, colors)):
        seen = np.isfinite(values)
        errors = np.sqrt(variances[seen])
        style = {"color": color, "fmt": "o", "ms": 4, "elinewidth": 0.8, "capsize": 2}
        direct.errorbar(
            expected[i, seen],
            values[seen],
            yerr=errors,
            label=f"{i}: λi = {wavelengths[i]:.3f} Å, Ei = {energies[i]:.2f} meV",
            **style,
        )
        ratio.errorbar(
            q[seen], values[seen] / expected[i, seen], yerr=errors / expected[i, seen], **style
        )
    top = HEADROOM * float(np.nanmax([np.nanmax(expected), np.nanmax(lines.values)]))
    direct.plot([0, top], [0, top], color="gray", ls="--", lw=1, label="reduced = expected")
    unit = f"{lines.unit} per neutron at the {monitor}"
    direct.set(
        xlim=(0, top),
        ylim=(0, top),
        xlabel=f"Expected ∫ I d|Q| [{unit}]",
        ylabel=f"Reduced ∫ I d|Q| [{unit}]",
    )
    direct.grid(True, alpha=0.3)
    direct.legend(title="sub-pulse", fontsize="small", loc="upper left")
    ratio.axhline(1.0, color="gray", ls="--", lw=1)
    ratio.set(xlabel="|Q| [1/Å]", ylabel="Reduced / expected")
    ratio.grid(True, alpha=0.3)
    labels = ratio.secondary_xaxis("top")
    labels.set_xticks(q, lines.coords["hkl"].values, rotation=90, fontsize="small")
    return fig
