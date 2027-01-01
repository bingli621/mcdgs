"""The diffraction of a powder: its patterns in |Q|, and its rings on the detector.

A powder scatters the same way about the beam, so its pattern depends on |Q| alone.
:func:`powder_patterns` gives that of each sub-pulse, and :func:`detector_views` its view on the
detector, in the horizontal angle θ and the height of the pixels, where each Bragg cone is a
Debye-Scherrer ring. Both are per incident neutron and per steradian.
"""

import numpy as np
import scipp as sc

from mcdgs.reduction.binning import bin_edges
from mcdgs.reduction.pixels import horizontal_angle, two_theta

__all__ = ["detector_views", "powder_patterns"]

PATTERN_Q_STEP = 0.01  # 1/Å, the bin width in |Q| of the patterns
# the bins of the detector views, at least the pixels of both detectors, so that no bin inside a
# detector is empty: the banana detector of T-Rex has 0.625° by 16 mm pixels, the panels of
# CSPEC tubes 0.42° apart, 13.7 mm pixels
THETA_STEP = 1.0  # deg
HEIGHT_STEP = 0.02  # m


def powder_patterns(
    events: sc.DataArray,
    pulses: sc.DataArray,
    binned: sc.DataArray,
    solid_angle: sc.Variable,
    step: float = PATTERN_Q_STEP,
) -> sc.DataArray:
    """Return the intensity in the elastic |Q| of each sub-pulse, over the coverage of each bin.

    Each neutron is put at the elastic |Q| of its pixel, ``2 ki sin θ``, not at that of its time of
    flight: a neutron and its pixel then fall in the same bin, whose sum is divided by the solid
    angle of its pixels. With the |Q| of the time of flight, a neutron could fall between two
    columns of pixels, in a bin none of them covers. The powder scatters elastically, so the two
    differ only by the resolution. A bin has the error √Σw².

    Parameters
    ----------
    events:
        The neutrons of :func:`.normalized_events`, in 1/sr, with the ``solid_angle`` and
        ``position`` of their pixel.
    pulses:
        The sub-pulses, with their ``incident_wavelength`` and ``incident_energy``.
    binned, solid_angle:
        Every pixel of the detector, as :func:`.read_events`, and its solid angle.
    step:
        The bin width in |Q|, in 1/Å.

    Returns
    -------
    :
        The intensity per incident neutron and per steradian, along ``subpulse`` and ``Q``. A bin no
        pixel of its sub-pulse sees is NaN.
    """
    ki = 2 * np.pi / pulses.coords["incident_wavelength"].to(unit="Å").values
    index = events.coords["subpulse"]
    fractions = events.copy(deep=False)
    fractions.data = events.data * events.coords["solid_angle"]
    fractions.variances = fractions.values**2  # a neutron of weight w counts with variance w²
    # the elastic |Q| of the pixel of each neutron, 2 ki sin θ, with the ki of its sub-pulse
    half_angle = np.radians(two_theta(events).values) / 2
    fractions.coords["Q"] = sc.array(
        dims=events.dims, values=2 * ki[index.values] * np.sin(half_angle), unit="1/Å"
    )
    # that of every pixel, for every sub-pulse
    pixel_half_angle = np.radians(two_theta(binned).values) / 2
    pixel_q = 2 * ki[:, np.newaxis] * np.sin(pixel_half_angle)[np.newaxis, :]
    top = float(np.ceil(pixel_q.max() * 10) / 10)
    edges = bin_edges("Q", 0.0, top, step, unit="1/Å")
    n = pulses.sizes["subpulse"]
    groups = sc.arange("subpulse", n, unit=index.unit, dtype=index.dtype)
    scattered = fractions.group(groups).hist(Q=edges).transpose(["subpulse", "Q"])
    weights = solid_angle.to(unit="sr").values
    coverage = np.stack([np.histogram(q, edges.values, weights=weights)[0] for q in pixel_q])
    covered = coverage > 0
    values = np.full(coverage.shape, np.nan)
    variances = np.full(coverage.shape, np.nan)
    values[covered] = scattered.values[covered] / coverage[covered]
    variances[covered] = scattered.variances[covered] / coverage[covered] ** 2
    patterns = sc.DataArray(
        sc.array(
            dims=["subpulse", "Q"],
            values=values,
            variances=variances,
            unit=scattered.unit,
        )
        / sc.scalar(1.0, unit="sr"),
        coords={"Q": edges},
    )
    for name in ("incident_wavelength", "incident_energy"):
        patterns.coords[name] = pulses.coords[name].copy()
    return patterns


def covering_range(values: np.ndarray, step: float) -> tuple[float, float]:
    """Return the first and the last edge of bins of ``step`` aligned on 0, covering ``values``.

    Parameters
    ----------
    values:
        The values to cover.
    step:
        The bin width.

    Returns
    -------
    :
        The edges, multiples of ``step``, the last above the largest value.
    """
    return float(np.floor(values.min() / step) * step), float(
        (np.floor(values.max() / step) + 1) * step
    )


def detector_views(
    events: sc.DataArray,
    pulses: sc.DataArray,
    binned: sc.DataArray,
    solid_angle: sc.Variable,
    theta_step: float = THETA_STEP,
    height_step: float = HEIGHT_STEP,
) -> sc.DataArray:
    """Return the intensity of each sub-pulse on the detector, in θ and height.

    Each neutron is put at the horizontal angle θ (:func:`.horizontal_angle`) and the height of the
    center of its pixel, as a detector shows it, unrolled about the vertical through the sample. In
    each bin, the sum is divided by the solid angle of the pixels whose center falls in it, as in
    :func:`powder_patterns`. A bin wider than a pixel has at least one, inside the detector.

    Parameters
    ----------
    events:
        The neutrons of :func:`.normalized_events`, in 1/sr, with the ``solid_angle`` and
        ``position`` of their pixel.
    pulses:
        The sub-pulses, with their ``incident_wavelength`` and ``incident_energy``.
    binned, solid_angle:
        Every pixel of the detector, as :func:`.read_events`, and its solid angle.
    theta_step, height_step:
        The bin widths, in deg and in m.

    Returns
    -------
    :
        The intensity per incident neutron and per steradian, along ``subpulse``, ``height``, in m, and
        ``theta``, in deg, with the ``radius`` of the detector, the median horizontal distance of the
        pixels from the sample. A bin without a pixel is NaN.
    """
    position, sample_position = binned.coords["position"], binned.coords["sample_position"]
    pixel_theta = horizontal_angle(position, sample_position).values
    pixel_offset = position - sample_position
    pixel_height = pixel_offset.fields.y.to(unit="m").values
    radius = np.median(np.hypot(pixel_offset.fields.x.values, pixel_offset.fields.z.values))
    edges = {
        "theta": bin_edges("theta", *covering_range(pixel_theta, theta_step), theta_step, "deg"),
        "height": bin_edges("height", *covering_range(pixel_height, height_step), height_step, "m"),
    }
    fractions = events.copy(deep=False)
    fractions.data = events.data * events.coords["solid_angle"]
    fractions.variances = fractions.values**2  # a neutron of weight w counts with variance w²
    offset = events.coords["position"] - sample_position
    fractions.coords["theta"] = horizontal_angle(events.coords["position"], sample_position)
    fractions.coords["height"] = offset.fields.y.to(unit="m")
    index = events.coords["subpulse"]
    groups = sc.arange("subpulse", pulses.sizes["subpulse"], unit=index.unit, dtype=index.dtype)
    scattered = fractions.group(groups).hist(height=edges["height"], theta=edges["theta"])
    coverage, _, _ = np.histogram2d(
        pixel_height,
        pixel_theta,
        bins=[edges["height"].values, edges["theta"].values],
        weights=solid_angle.to(unit="sr").values,
    )
    covered = np.broadcast_to(coverage > 0, scattered.shape)
    values = np.divide(
        scattered.values, coverage, out=np.full(scattered.shape, np.nan), where=covered
    )
    variances = np.divide(
        scattered.variances, coverage**2, out=np.full(scattered.shape, np.nan), where=covered
    )
    views = sc.DataArray(
        sc.array(
            dims=["subpulse", "height", "theta"],
            values=values,
            variances=variances,
            unit=scattered.unit,
        )
        / sc.scalar(1.0, unit="sr"),
        coords=edges,
    )
    for name in ("incident_wavelength", "incident_energy"):
        views.coords[name] = pulses.coords[name].copy()
    views.coords["radius"] = sc.scalar(float(radius), unit=pixel_offset.unit).to(unit="m")
    return views
