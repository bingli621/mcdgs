"""Diffraction from a powder, reduced to I(|Q|) and drawn, for any instrument.

A powder scatters the same way about the beam, so its pattern depends on |Q| alone.
:func:`reduce_powder` reduces the detector to the pattern of each sub-pulse in |Q|
(:func:`.powder_patterns`), and to its view on the detector, in the horizontal angle θ and the height
of the pixels (:func:`.detector_views`), where each Bragg cone is a Debye-Scherrer ring. Both are per
incident neutron and per steradian.
"""

import matplotlib.pyplot as plt
import numpy as np
import scipp as sc
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LogNorm
from matplotlib.figure import Figure

from mcdgs.reduction.binning import bin_edges, bins_title
from mcdgs.reduction.inelastic import DEFAULT_ENERGY_TRANSFER_RATIO, normalized_events
from mcdgs.reduction.pixels import DIRECT_BEAM_RADIUS
from mcdgs.reduction.pixels import two_theta as pixel_two_theta
from mcdgs.reduction.powder import detector_views, powder_patterns

HEADROOM = 1.05  # the intensity axis reaches this much above the highest bin past the direct beam
DIRECT_BEAM_THETA = 5.0  # deg: the color scale of the detector views leaves out |θ| below this
# the color scale of the detector views spans this many decades below the strongest line, down to
# the incoherent scattering of the powder, about 1e-5 of it
VIEW_LOG_DECADES = 6
DETECTOR_COLUMNS = 2  # the detector views of the sub-pulses are drawn this many to a row
DETECTOR_PANEL_WIDTH = 9.0  # inches, of each detector view


def reduce_powder(
    binned: sc.DataArray, pulses: sc.DataArray, solid_angle: sc.Variable
) -> tuple[sc.DataArray, sc.DataArray, sc.DataArray]:
    """Reduce the detector to the patterns and the detector views of the sub-pulses.

    Parameters
    ----------
    binned:
        The neutrons by pixel, as :func:`.read_events` reads them.
    pulses:
        The sub-pulses, with their flux, incident energy and time at the sample.
    solid_angle:
        The solid angle of each pixel.

    Returns
    -------
    :
        The neutrons of :func:`.normalized_events`, the patterns of :func:`.powder_patterns`, from
        every pixel, and the views of :func:`.detector_views`.
    """
    angles = pixel_two_theta(binned)
    binned.bins.coords["two_theta"] = sc.bins_like(binned, angles)  # each neutron, its pixel's
    events = normalized_events(binned, pulses, solid_angle)
    patterns = powder_patterns(events, pulses, angles, solid_angle)
    positions = (binned.coords["position"], binned.coords["sample_position"])
    return events, patterns, detector_views(events, pulses, *positions, solid_angle)


def plot_powder_patterns(
    patterns: sc.DataArray,
    title: str,
    monitor: str,
    window: tuple[float, float] = DEFAULT_ENERGY_TRANSFER_RATIO,
    direct_beam_radius: float = DIRECT_BEAM_RADIUS,
) -> Figure:
    """Draw the intensity in |Q| of every sub-pulse over each other, with its errors.

    The intensity axis is linear, up to the highest bin past the direct beam, which runs off the
    top.

    Parameters
    ----------
    patterns:
        The patterns of :func:`.powder_patterns`.
    monitor:
        The monitor the patterns are normalized by, such as ``"pre-sample monitor"``, for the label
        of the intensity axis.
    window:
        The smallest and the largest ``E / Ei`` of the arrival windows, which the patterns sum over.
    direct_beam_radius:
        The |Q| of the direct beam, in 1/Å, that the intensity axis leaves out.
    """
    q = sc.midpoints(patterns.coords["Q"]).values
    wavelengths = patterns.coords["incident_wavelength"].to(unit="Å").values
    energies = patterns.coords["incident_energy"].to(unit="meV").values
    cmap = plt.get_cmap("turbo")
    colors = [cmap(x) for x in np.linspace(0.05, 0.95, patterns.sizes["subpulse"])]

    fig, ax = plt.subplots(figsize=(14, 8), layout="constrained")
    bins = bins_title({"|Q|": patterns.coords["Q"], "E/Ei": bin_edges("E/Ei", *window)})
    fig.suptitle(f"{title}\n{bins}", wrap=True)
    for i, (values, variances, color) in enumerate(
        zip(patterns.values, patterns.variances, colors)
    ):
        seen = np.isfinite(values)  # where the pixels of the sub-pulse see the bin
        ax.errorbar(
            q[seen],
            values[seen],
            yerr=np.sqrt(variances[seen]),
            color=color,
            fmt="o-",  # points, joined
            ms=1.5,
            lw=0.8,
            elinewidth=0.5,
            capsize=0,
            label=f"{i}: λi = {wavelengths[i]:.3f} Å, Ei = {energies[i]:.2f} meV",
        )
    past_beam = patterns.values[:, q > direct_beam_radius]
    ax.set(
        ylim=(0, HEADROOM * float(np.nanmax(past_beam))),
        xlim=(0, q[-1]),
        xlabel="|Q| [1/Å]",
        ylabel=f"Intensity [{patterns.unit} per neutron at the {monitor}]",
    )
    ax.grid(True, alpha=0.3)
    ax.legend(title="sub-pulse", fontsize="small", loc="upper right")  # above the high-|Q| peaks
    return fig


def plot_detector_views(
    views: sc.DataArray,
    title: str,
    monitor: str,
    window: tuple[float, float] = DEFAULT_ENERGY_TRANSFER_RATIO,
    log_decades: float = VIEW_LOG_DECADES,
    direct_beam_theta: float = DIRECT_BEAM_THETA,
    headroom: float = 1.0,
    columns: int = DETECTOR_COLUMNS,
) -> Figure:
    """Draw the detector view of each sub-pulse on its own panel, θ across, from high to low, height up.

    A degree of θ is as long as its arc on the detector, so that near the beam a Debye-Scherrer ring
    is round. The panels share one log color scale, in turbo, with the bins without a neutron or a
    pixel in white; the direct beam past the beamstop takes the color of its top.

    Parameters
    ----------
    views:
        The views of :func:`.detector_views`.
    monitor:
        The monitor the views are normalized by, as :func:`plot_powder_patterns`.
    window:
        The smallest and the largest ``E / Ei`` of the arrival windows, which the views sum over.
    log_decades:
        How many decades below the highest bin past the direct beam the color scale starts.
    direct_beam_theta:
        The |θ| of the direct beam, in deg, that the color scale leaves out.
    headroom:
        The top of the color scale, as a multiple of that highest bin. Above 1, the strongest lines
        are no longer at the red end.
    columns:
        How many panels to a row.
    """
    theta = views.coords["theta"].values
    height = views.coords["height"].values
    past_beam = np.abs(sc.midpoints(views.coords["theta"]).values) > direct_beam_theta
    highest = float(np.nanmax(views.values[..., past_beam]))
    norm = LogNorm(vmin=highest / 10**log_decades, vmax=highest * headroom, clip=True)
    cmap = plt.get_cmap("turbo").with_extremes(bad="white")
    wavelengths = views.coords["incident_wavelength"].to(unit="Å").values
    energies = views.coords["incident_energy"].to(unit="meV").values
    # a meter of height is as long as a meter of arc, 180 / (π · radius) degrees of θ
    aspect = 180 / (np.pi * views.coords["radius"].to(unit="m").value)

    n = views.sizes["subpulse"]
    rows = -(-n // columns)  # ceiling division
    # panels as high as their aspect, plus room for their titles
    span = aspect * (height[-1] - height[0]) / (theta[-1] - theta[0])
    row_height = DETECTOR_PANEL_WIDTH * span + 0.6
    fig, axes = plt.subplots(
        rows,
        columns,
        figsize=(DETECTOR_PANEL_WIDTH * columns + 1.5, row_height * rows + 1.2),
        sharex=True,
        sharey=True,
        squeeze=False,
        layout="constrained",
    )
    bins = bins_title(
        {
            "θ": views.coords["theta"],
            "height": views.coords["height"],
            "E/Ei": bin_edges("E/Ei", *window),
        }
    )
    fig.suptitle(f"{title}\n{bins}", wrap=True)
    for i, ax in enumerate(axes.flat):
        if i >= n:
            ax.set_visible(False)  # the panels left over in the last row
            continue
        values = views["subpulse", i].values
        ax.pcolormesh(
            theta,
            height,
            np.ma.masked_where(~(values > 0), values),  # no neutron or no pixel: white
            cmap=cmap,
            norm=norm,
        )
        ax.set_aspect(aspect)  # to the scale of the detector: the rings are round
        ax.set_xlim(theta[-1], theta[0])  # θ from high to low
        ax.set_title(
            f"sub-pulse {i}\nλi = {wavelengths[i]:.3f} Å, Ei = {energies[i]:.2f} meV",
            fontsize="small",
        )
        ax.grid(True, alpha=0.3)
    for ax in axes[-1]:
        ax.set_xlabel("θ [deg], from the beam")
    for ax in axes[:, 0]:
        ax.set_ylabel("Height [m]")
    fig.colorbar(
        ScalarMappable(norm=norm, cmap=cmap),  # the scale that all the panels share
        ax=axes,
        shrink=0.6,
        label=f"Intensity [{views.unit} per neutron at the {monitor}]",
        extend="max",
    )
    return fig
