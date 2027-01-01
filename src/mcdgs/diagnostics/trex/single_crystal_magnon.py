"""The magnons of a single crystal on T-Rex: S(Q, E) along Qx, and in a plane, from a scan.

:class:`TRexWithRotatingMagnonCrystal` turns the antiferromagnet of :func:`.crystal_magnon` by
``omega`` about the vertical. At ``omega`` = 0, its cubic axis a is along x, across the beam, and c
along z, the beam. It runs and is reduced as a scan of a :class:`.TRexMeasurement`, once per angle of
``OMEGAS``, from the beam that :mod:`.diagnostics.trex.powder_magnon_middle` starts from too.

:func:`magnon_maps` sums the angles into S(Q, E) along Qx, (h 0 0), and in the horizontal plane of
the crystal, (Qx, Qz), at E within ``PLANE_ENERGY``. The fraction of the incident neutrons in each
bin, divided by their kf / ki and summed over the angles, is divided by the coverage of the bin
(:func:`.cut_coverage`, :func:`.plane_coverage`): the solid angle of every pixel times the length in
E of its trajectory inside the bin, over every angle. That is S(Q, E) per steradian and per meV of
each sub-pulse. Pooled, each sub-pulse weighs by its flux times its coverage, as in
:func:`.combined_q_e_map`.

The pooled maps stand beside the S(Q, E) of the model, :func:`model_cut` and :func:`model_plane`:
the one-magnon cross-section of the crystal, as McStas weighs it, averaged over each bin, without
the resolution of the instrument, scaled to the simulation by one factor.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.trex.single_crystal_magnon [--simulate]
"""

from collections.abc import Iterable
from pathlib import Path
from typing import NamedTuple

import matplotlib.pyplot as plt
import numpy as np
import scipp as sc
from matplotlib.axes import Axes
from matplotlib.collections import QuadMesh
from matplotlib.colors import Colormap, Normalize
from matplotlib.figure import Figure

from mcdgs.core import rotation_from_angles
from mcdgs.core.components import SpinWave_BCO
from mcdgs.diagnostics import cli
from mcdgs.diagnostics.trex.elastic_resolution import MIN_TWO_THETA
from mcdgs.instruments.trex.detectors import detector_window
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
from mcdgs.measurement import Reduced, TRexMeasurement
from mcdgs.reduction.binning import bin_edges, bins_title
from mcdgs.reduction.frame import crystal_frame
from mcdgs.reduction.inelastic import DEFAULT_ENERGY_TRANSFER_RATIO, scattered_fractions
from mcdgs.reduction.mdnorm import cut_coverage, plane_coverage
from mcdgs.samples import crystal_magnon

NAME = "trex_single_crystal_magnon"
SCAN = f"{NAME}_omega_from_sample"  # the run folder of the scan, sample_pos -> detector
OMEGAS = np.arange(30.0, 91.0, 1.0)  # deg, the angles of the scan
# McStas SPLIT on the crystal, at each angle: the scan holds some 30 GB of neutrons per split
SAMPLE_SPLIT = 2
Q_HALF_WIDTH = 0.1  # 1/Å, half the width of the cut in Qy and in Qz
QX_LIMITS = (-6.0, 6.0, 0.05)  # 1/Å: start, stop and step of the bins in Qx
ENERGY_LIMITS = (-5.0, 20.0, 0.25)  # meV: start, stop and step of the bins in E
PLANE_ENERGY = (9.0, 11.0)  # meV: the energy transfers the plane sums over
# meV: the step its coverage is followed in E at; it divides PLANE_ENERGY into whole bins
PLANE_ENERGY_STEP = 0.25
PLANE_Q_LIMITS = (-6.0, 6.0, 0.05)  # 1/Å: start, stop and step of the bins in Qx and in Qz
SUBPULSE_COLUMNS = 5  # the cuts of the sub-pulses, in rows of this many
# the top of the linear color scale, as a percentile of the covered bins: above it are the few
# bins at the edge of the coverage, where one neutron over a sliver of coverage stands high
MAP_PERCENTILE = 99.0
MODEL_COLOR = "white"  # of the dispersion of the model, over the maps
LEGEND_FACE = "0.35"  # gray: the white line of the model shows on it
# the points the model is averaged over in each bin: along each Q of the bin, and of its slice
MODEL_CUT_POINTS = (8, 6)  # along Qx; along each of Qy and Qz
MODEL_PLANE_POINTS = (4, 4)  # along each of Qx and Qz; along Qy


# --8<-- [start:instrument]
def scan_window(omegas: np.ndarray = OMEGAS) -> dict[str, float]:
    """Return the focusing window of the crystal that covers the detector at every angle.

    The crystal aims its window in its own frame, which turns with ``omega``. The window points
    at the middle of the detector, that of :func:`.trex.detectors.detector_window`, when the
    crystal is at the middle of the scan, and is wider by the span of the scan, so at either end
    it still covers the whole detector.

    Parameters
    ----------
    omegas:
        The angles of the scan, in deg.

    Returns
    -------
    :
        ``target_x``, ``target_z``, ``focus_aw`` and ``focus_ah`` of the crystal, in its own
        frame.

    Examples
    --------
    >>> window = scan_window(np.array([0.0]))  # no turn: the window of the detector
    >>> all(np.isclose(window[key], value) for key, value in detector_window().items())
    True
    >>> round(scan_window()["focus_aw"] - detector_window()["focus_aw"], 6)  # the span, 60°
    60.0
    """
    lab = detector_window()
    middle = (float(np.min(omegas)) + float(np.max(omegas))) / 2
    target = rotation_from_angles(0.0, middle, 0.0) @ [lab["target_x"], 0.0, lab["target_z"]]
    return {
        "target_x": float(target[0]),
        "target_z": float(target[2]),
        "focus_aw": lab["focus_aw"] + float(np.ptp(omegas)),
        "focus_ah": lab["focus_ah"],
    }


def crystal(split: int = SAMPLE_SPLIT) -> SpinWave_BCO:
    """Return the crystal of the scan, turned by ``omega`` about the vertical.

    Parameters
    ----------
    split:
        McStas SPLIT on the crystal.

    Returns
    -------
    :
        The crystal of :func:`.crystal_magnon`, scattering into the window of :func:`scan_window`.
    """
    return crystal_magnon(name="sample", split=split, rotated=[0, "omega", 0], **scan_window())


class TRexWithRotatingMagnonCrystal(TRex):
    """T-Rex with a magnon crystal on a goniometer, turned by ``omega`` about the vertical.

    The crystal is that of :func:`crystal`.
    """

    name = "trex_magnon_crystal_scan"  # the McStas instrument name

    def __init__(self, ctrl_params: TRexCtrlParams) -> None:
        super().__init__(sample=crystal(), ctrl_params=ctrl_params)


def define_instrument() -> TRexWithRotatingMagnonCrystal:
    """Return the instrument of this diagnostic: the default :class:`.TRexCtrlParams`, 2 Å, FF."""
    ctrl_params = TRexCtrlParams(source_masked=True)  # the defaults, with the masked source
    return TRexWithRotatingMagnonCrystal(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def define_measurement() -> TRexMeasurement:
    """Return the measurement of this page, from the beam shared by those at its settings."""
    return TRexMeasurement(define_instrument(), SCAN)


class MagnonMaps(NamedTuple):
    """S(Q, E) of a scan, of each sub-pulse and of all of them pooled, from :func:`magnon_maps`.

    Each is per steradian and per meV; a bin no trajectory reaches is NaN.
    """

    cuts: sc.DataArray
    """Along Qx, of each sub-pulse: along ``subpulse``, ``energy_transfer`` and ``Qx``, with the
    ``incident_energy`` of each."""
    cut: sc.DataArray
    """Along Qx, of all the sub-pulses pooled: along ``energy_transfer`` and ``Qx``."""
    planes: sc.DataArray
    """In the plane, of each sub-pulse: along ``subpulse``, ``Qz`` and ``Qx``, with the
    ``incident_energy`` of each and the ``energy_transfer`` summed over, its two edges."""
    plane: sc.DataArray
    """In the plane, of all the sub-pulses pooled: along ``Qz`` and ``Qx``."""
    omegas: sc.Variable
    """The angles of the scan, along ``omega``, in deg."""


def _normalize(
    counts: np.ndarray, coverage: np.ndarray, flux: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Divide the fractions by the coverage, of each sub-pulse and of them pooled by flux.

    Parameters
    ----------
    counts, coverage:
        The fractions of the incident neutrons and the coverage in sr meV of each bin, along
        the sub-pulses first.
    flux:
        The flux of each sub-pulse: the pooled bins weigh each sub-pulse by it, as its neutrons
        do, as :func:`.combined_q_e_map` does.

    Returns
    -------
    :
        S(Q, E) of each sub-pulse, and of them pooled, NaN where nothing covers a bin.
    """

    def divided(top: np.ndarray, bottom: np.ndarray) -> np.ndarray:
        values = np.full(bottom.shape, np.nan)
        covered = bottom > 0
        values[covered] = top[covered] / bottom[covered]
        return values

    weights = flux.reshape(-1, *([1] * (counts.ndim - 1)))
    pooled = divided((weights * counts).sum(axis=0), (weights * coverage).sum(axis=0))
    return divided(counts, coverage), pooled


def magnon_maps(scan: Iterable[tuple[float, Reduced]], pulses: sc.DataArray) -> MagnonMaps:
    """Sum a scan into S(Q, E) along Qx and in the plane, per sub-pulse and pooled.

    Parameters
    ----------
    scan:
        Each angle ``omega``, in deg, and its neutrons, from :meth:`.Measurement.reduce_scan`.
    pulses:
        The sub-pulses of the scan.
    """
    n_pulses = pulses.sizes["subpulse"]
    energy = bin_edges("energy_transfer", *ENERGY_LIMITS, unit="meV")
    qx = bin_edges("Qx", *QX_LIMITS, unit="1/Å")
    plane_band = bin_edges("energy_transfer", *PLANE_ENERGY, unit="meV")  # one bin
    plane_qz = bin_edges("Qz", *PLANE_Q_LIMITS, unit="1/Å")
    plane_qx = bin_edges("Qx", *PLANE_Q_LIMITS, unit="1/Å")
    cut_counts = np.zeros((n_pulses, energy.sizes["energy_transfer"] - 1, qx.sizes["Qx"] - 1))
    plane_counts = np.zeros((n_pulses, plane_qz.sizes["Qz"] - 1, plane_qx.sizes["Qx"] - 1))
    omegas = []
    for omega, reduced in scan:
        fractions = crystal_frame(scattered_fractions(reduced.events, pulses), omega)
        qy = np.abs(fractions.coords["Qy"].to(unit="1/Å").values) < Q_HALF_WIDTH
        qz = np.abs(fractions.coords["Qz"].to(unit="1/Å").values) < Q_HALF_WIDTH
        (dim,) = fractions.dims
        pulse_edges = sc.arange("subpulse", n_pulses)
        near = fractions[dim, np.flatnonzero(qy & qz)]
        cut_counts += (
            near.group(pulse_edges)
            .hist(energy_transfer=energy, Qx=qx)
            .transpose(["subpulse", "energy_transfer", "Qx"])
            .values
        )
        flat = fractions[dim, np.flatnonzero(qy)]
        plane_counts += (
            flat.group(pulse_edges)
            .hist(energy_transfer=plane_band, Qz=plane_qz, Qx=plane_qx)
            .transpose(["subpulse", "energy_transfer", "Qz", "Qx"])
            .values[:, 0]
        )
        omegas.append(omega)
        print(
            f"omega {omega:+6.1f}°: {near.sizes[dim]:9d} neutrons in the cut, "
            f"{flat.sizes[dim]:9d} in the plane"
        )

    # every pixel, also those no neutron reached, counts in the coverage: the same at every angle
    pixels = reduced.binned
    offsets = pixels.coords["position"] - pixels.coords["sample_position"]
    directions = (offsets / sc.norm(offsets)).values
    energies = pulses.coords["incident_energy"].to(unit="meV")
    plane_steps = bin_edges("energy_transfer", *PLANE_ENERGY, PLANE_ENERGY_STEP, unit="meV")
    limits = (Q_HALF_WIDTH, DEFAULT_ENERGY_TRANSFER_RATIO)
    cut_cover, plane_cover = [], []
    for pulse in range(n_pulses):
        trajectories = (directions, reduced.solid_angle, energies[pulse], omegas)
        cut_cover.append(cut_coverage(*trajectories, energy, qx, *limits).to(unit="sr*meV").values)
        plane_cover.append(
            plane_coverage(*trajectories, plane_steps, plane_qz, plane_qx, *limits)
            .sum("energy_transfer")
            .to(unit="sr*meV")
            .values
        )
    flux = pulses.data.values
    per_coverage = sc.scalar(1.0, unit=fractions.unit) / sc.scalar(1.0, unit="sr*meV")
    cuts, cut = _normalize(cut_counts, np.stack(cut_cover), flux)
    planes, plane = _normalize(plane_counts, np.stack(plane_cover), flux)
    cut_coords = {"energy_transfer": energy, "Qx": qx}
    plane_coords = {"Qz": plane_qz, "Qx": plane_qx, "energy_transfer": plane_band}
    return MagnonMaps(
        cuts=sc.DataArray(
            sc.array(dims=["subpulse", "energy_transfer", "Qx"], values=cuts) * per_coverage,
            coords={**cut_coords, "incident_energy": energies},
        ),
        cut=sc.DataArray(
            sc.array(dims=["energy_transfer", "Qx"], values=cut) * per_coverage,
            coords=cut_coords,
        ),
        planes=sc.DataArray(
            sc.array(dims=["subpulse", "Qz", "Qx"], values=planes) * per_coverage,
            coords={**plane_coords, "incident_energy": energies},
        ),
        plane=sc.DataArray(
            sc.array(dims=["Qz", "Qx"], values=plane) * per_coverage, coords=plane_coords
        ),
        omegas=sc.array(dims=["omega"], values=omegas, unit="deg"),
    )


def _reached(cut: sc.DataArray, dims: tuple[str, ...] = ("Qx",)) -> sc.DataArray:
    """Cut a map along each of ``dims`` to the bins from the first to the last covered."""
    for dim in dims:
        other = [d for d in cut.dims if d != dim]
        values = cut.transpose([*other, dim]).values.reshape(-1, cut.sizes[dim])
        index = np.flatnonzero(np.isfinite(values).any(axis=0))
        if index.size:
            cut = cut[dim, index[0] : index[-1] + 1]
    return cut


def _linear_norm(values: np.ndarray, percentile: float) -> Normalize:
    """Return the linear color scale from 0 to the ``percentile`` of the covered bins."""
    covered = values[np.isfinite(values)]
    top = float(np.percentile(covered, percentile)) if covered.size else 1.0
    return Normalize(vmin=0.0, vmax=top if top > 0 else 1.0)


def _colormap() -> Colormap:
    """Return turbo, with the bins no trajectory reaches white."""
    cmap = plt.get_cmap("turbo").copy()
    cmap.set_bad("white")
    return cmap


def _draw_cut(ax: Axes, cut: sc.DataArray, sample: SpinWave_BCO, norm: Normalize) -> QuadMesh:
    """Draw one map along ``energy_transfer`` and ``Qx``, uncovered bins white, with the model."""
    qx = cut.coords["Qx"].to(unit="1/Å").values
    mesh = ax.pcolormesh(
        qx,
        cut.coords["energy_transfer"].to(unit="meV").values,
        cut.transpose(["energy_transfer", "Qx"]).values,
        cmap=_colormap(),
        norm=norm,
    )
    centers = np.linspace(qx[0], qx[-1], 1000)
    model = sample.dispersion(
        np.column_stack([centers, np.zeros_like(centers), np.zeros_like(centers)])
    )
    ax.plot(centers, model, color=MODEL_COLOR, linewidth=0.8, linestyle="--", label="model")
    return mesh


def _draw_plane(ax: Axes, plane: sc.DataArray, sample: SpinWave_BCO, norm: Normalize) -> QuadMesh:
    """Draw one map along ``Qz`` and ``Qx``, uncovered bins white, with the model's contours.

    The contours are where the model's energy, at Qy = 0, is at either edge of the
    ``energy_transfer`` the map sums over.
    """
    qx = plane.coords["Qx"].to(unit="1/Å").values
    qz = plane.coords["Qz"].to(unit="1/Å").values
    mesh = ax.pcolormesh(qx, qz, plane.transpose(["Qz", "Qx"]).values, cmap=_colormap(), norm=norm)
    gx, gz = np.meshgrid(np.linspace(qx[0], qx[-1], 400), np.linspace(qz[0], qz[-1], 400))
    model = sample.dispersion(np.stack([gx, np.zeros_like(gx), gz], axis=-1))
    levels = plane.coords["energy_transfer"].to(unit="meV").values
    ax.contour(gx, gz, model, levels=levels, colors=MODEL_COLOR, linewidths=0.8, linestyles="--")
    ax.plot([], [], color=MODEL_COLOR, linewidth=0.8, linestyle="--", label="model")
    ax.set_aspect("equal")
    return mesh


def _bins(cut: sc.DataArray, omegas: sc.Variable, q_half_width: float) -> dict[str, sc.Variable]:
    """Return the bins of a cut, and the slice and the angles summed over, for its title."""
    return {
        "Qx": cut.coords["Qx"].to(unit="1/Å"),
        "E": cut.coords["energy_transfer"].to(unit="meV"),
        "Qy": bin_edges("Qy", -q_half_width, q_half_width, unit="1/Å"),
        "Qz": bin_edges("Qz", -q_half_width, q_half_width, unit="1/Å"),
        "omega": omegas.to(unit="deg"),
    }


def _plane_bins(
    plane: sc.DataArray, omegas: sc.Variable, q_half_width: float
) -> dict[str, sc.Variable]:
    """Return the bins of a plane, and the slice and the angles summed over, for its title."""
    return {
        "Qx": plane.coords["Qx"].to(unit="1/Å"),
        "Qz": plane.coords["Qz"].to(unit="1/Å"),
        "Qy": bin_edges("Qy", -q_half_width, q_half_width, unit="1/Å"),
        "E": plane.coords["energy_transfer"].to(unit="meV"),
        "omega": omegas.to(unit="deg"),
    }


def _legend(ax: Axes, **kwargs: float | str) -> None:
    """Add the legend of the model, on gray, where its white line shows."""
    ax.legend(loc="upper right", facecolor=LEGEND_FACE, labelcolor="white", **kwargs)


def _panels(n: int, columns: int, width: float, height: float) -> tuple[Figure, np.ndarray]:
    """Return a figure of ``n`` panels sharing their axes, in rows of ``columns``."""
    rows = -(-n // columns)
    fig, axes = plt.subplots(
        rows,
        columns,
        figsize=(width * columns, height * rows),
        sharex=True,
        sharey=True,
        layout="constrained",
        squeeze=False,
    )
    for ax in axes.flat[n:]:
        ax.set_visible(False)
    return fig, axes


def _branches(sample: SpinWave_BCO) -> list[int]:
    """Return the branches McStas scatters from: one of a ferromagnet, those of ``mode_input``."""
    if sample.FM or sample.mode_input != 2:
        return [0 if sample.FM else sample.mode_input]
    return [0, 1]  # either at random, as often


def _points(edges: np.ndarray, n: int) -> np.ndarray:
    """Return ``n`` evenly spaced points in each bin of ``edges``, at the middles of n parts."""
    fraction = (np.arange(n) + 0.5) / n
    return (edges[:-1, None] + np.diff(edges)[:, None] * fraction).ravel()


def _model_weights(sample: SpinWave_BCO, q: np.ndarray) -> list[tuple[np.ndarray, np.ndarray]]:
    """Return the energy and the weight of each branch at each Q, each branch as often."""
    branches = _branches(sample)
    return [
        (sample.dispersion(q, mode), sample.intensity(q, mode) / len(branches)) for mode in branches
    ]


def model_cut(
    sample: SpinWave_BCO,
    energy_edges: sc.Variable,
    qx_edges: sc.Variable,
    q_half_width: float = Q_HALF_WIDTH,
    points: tuple[int, int] = MODEL_CUT_POINTS,
) -> sc.DataArray:
    """Return the S(Q, E) of the model along Qx, in the bins of a cut, without resolution.

    The one-magnon S(Q, E) of :meth:`.SpinWave_BCO.intensity`, a delta function in E at the
    energy of :meth:`.SpinWave_BCO.dispersion`, averaged over each bin: over its Qx and the
    slice of ``|Qy|`` and ``|Qz|`` below ``q_half_width``, at evenly spaced points, and per meV
    of its E. It is in the units of the weights, up to one factor.

    Parameters
    ----------
    energy_edges, qx_edges:
        The bin edges in E, in meV, and in Qx, in 1/Å.
    q_half_width:
        Half the width of the cut in Qy and in Qz, in 1/Å.
    points:
        The points in each bin along Qx, and along each of Qy and Qz.

    Returns
    -------
    :
        S(Q, E) along ``energy_transfer`` and ``Qx``, with their bin edges.
    """
    energy = energy_edges.to(unit="meV").values
    qx = qx_edges.to(unit="1/Å").values
    along, across = points
    xs = _points(qx, along)
    slab = _points(np.array([-q_half_width, q_half_width]), across)
    gx, gy, gz = np.meshgrid(xs, slab, slab, indexing="ij")
    q = np.stack([gx, gy, gz], axis=-1).reshape(-1, 3)
    per_bin = along * across**2
    total = np.zeros((energy.size - 1, qx.size - 1))
    for energies, weights in _model_weights(sample, q):
        ok = np.isfinite(energies) & np.isfinite(weights)
        histogram, _, _ = np.histogram2d(
            energies[ok], q[ok, 0], bins=[energy, qx], weights=weights[ok]
        )
        total += histogram
    values = total / per_bin / np.diff(energy)[:, None]  # the mean over the bin, per meV
    return sc.DataArray(
        sc.array(dims=["energy_transfer", "Qx"], values=values, unit="1/meV"),
        coords={"energy_transfer": energy_edges, "Qx": qx_edges},
    )


def model_plane(
    sample: SpinWave_BCO,
    energy_band: sc.Variable,
    qz_edges: sc.Variable,
    qx_edges: sc.Variable,
    qy_half_width: float = Q_HALF_WIDTH,
    points: tuple[int, int] = MODEL_PLANE_POINTS,
) -> sc.DataArray:
    """Return the S(Q, E) of the model in the plane, over an energy band, without resolution.

    As :func:`model_cut`, averaged over each bin of (Qz, Qx), the slice of ``|Qy|`` below
    ``qy_half_width``, and per meV of the band.

    Parameters
    ----------
    energy_band:
        The two edges of the band in E, in meV.
    qz_edges, qx_edges:
        The bin edges in Qz and in Qx, in 1/Å.
    qy_half_width:
        Half the width of the plane in Qy, in 1/Å.
    points:
        The points in each bin along each of Qx and Qz, and along Qy.

    Returns
    -------
    :
        S(Q, E) along ``Qz`` and ``Qx``, with their bin edges and the ``energy_transfer`` band.
    """
    low, high = energy_band.to(unit="meV").values
    qz = qz_edges.to(unit="1/Å").values
    qx = qx_edges.to(unit="1/Å").values
    along, across = points
    slab = _points(np.array([-qy_half_width, qy_half_width]), across)
    total = np.zeros((qz.size - 1, qx.size - 1))
    xs = _points(qx, along)
    for z in _points(qz, along):  # a row of points at a time, to bound the memory
        gx, gy = np.meshgrid(xs, slab, indexing="ij")
        q = np.stack([gx, gy, np.full_like(gx, z)], axis=-1).reshape(-1, 3)
        row = min(int(np.floor((z - qz[0]) / (qz[1] - qz[0]))), qz.size - 2)
        for energies, weights in _model_weights(sample, q):
            inside = (energies >= low) & (energies < high) & np.isfinite(weights)
            total[row] += np.bincount(
                np.floor((q[inside, 0] - qx[0]) / (qx[1] - qx[0])).astype(np.int64),
                weights[inside],
                minlength=qx.size - 1,
            )[: qx.size - 1]
    values = total / (along**2 * across) / (high - low)  # the mean over the bin, per meV
    return sc.DataArray(
        sc.array(dims=["Qz", "Qx"], values=values, unit="1/meV"),
        coords={"Qz": qz_edges, "Qx": qx_edges, "energy_transfer": energy_band},
    )


def _scaled_to(model: sc.DataArray, data: sc.DataArray) -> tuple[np.ndarray, float]:
    """Scale the model to the data by one factor, least squares over the bins the data covers.

    Returns
    -------
    :
        The model, scaled, NaN where the data is, and the factor.
    """
    values = model.transpose(data.dims).values
    covered = np.isfinite(data.values)
    top = float(np.sum(values[covered] ** 2))
    factor = float(np.sum(values[covered] * data.values[covered])) / top if top > 0 else 0.0
    return np.where(covered, values * factor, np.nan), factor


def _side_by_side(width: float, height: float) -> tuple[Figure, np.ndarray]:
    """Return a figure of two panels side by side sharing their axes: simulation, then model."""
    fig, axes = plt.subplots(
        1, 2, figsize=(width, height), sharex=True, sharey=True, layout="constrained"
    )
    return fig, axes


def plot_cut(
    combined: sc.DataArray,
    model: sc.DataArray,
    omegas: sc.Variable,
    sample: SpinWave_BCO,
    title: str,
    q_half_width: float = Q_HALF_WIDTH,
    percentile: float = MAP_PERCENTILE,
) -> Figure:
    """Draw the S(Q, E) along Qx of all the sub-pulses pooled beside that of the model.

    The model is scaled to the simulation by one factor, least squares over the bins the simulation
    covers, and drawn over them only, on the same linear color scale.

    Parameters
    ----------
    combined, model:
        The map of :attr:`MagnonMaps.cut`, and that of :func:`model_cut` on the same bins.
    omegas:
        The angles of the scan, in deg.
    sample:
        The crystal, whose dispersion along (h 0 0) to draw.
    q_half_width:
        Half the width of the cut in Qy and in Qz the neutrons were summed over, in 1/Å.
    percentile:
        The top of the color scale, as a percentile of the covered bins of the simulation.
    """
    cut = _reached(combined)
    scaled, factor = _scaled_to(model["Qx", _qx_slice(combined, cut)], cut)
    theory = cut.copy()
    theory.values = scaled
    norm = _linear_norm(cut.values, percentile)
    fig, axes = _side_by_side(16, 5.5)
    for ax, data, name in (
        (axes[0], cut, "McStas simulation"),
        (axes[1], theory, f"model, without resolution, scaled by {factor:.3g}"),
    ):
        mesh = _draw_cut(ax, data, sample, norm)
        ax.set_title(name, fontsize=10)
        ax.set_xlabel("Qx [1/Å], along (h 0 0)")
    axes[0].set_ylabel("E [meV]")
    _legend(axes[0])
    fig.colorbar(mesh, ax=axes, label=f"S(Q, E) [{cut.unit}]", extend="max")
    fig.suptitle(f"{title}\n{bins_title(_bins(cut, omegas, q_half_width))}", fontsize=10, wrap=True)
    return fig


def _qx_slice(full: sc.DataArray, cropped: sc.DataArray) -> slice:
    """Return the bins of ``full`` along Qx that :func:`_reached` kept in ``cropped``."""
    first = int(np.argmin(np.abs(full.coords["Qx"].values - cropped.coords["Qx"].values[0])))
    return slice(first, first + cropped.sizes["Qx"])


def plot_cuts_by_subpulse(
    maps: sc.DataArray,
    omegas: sc.Variable,
    sample: SpinWave_BCO,
    title: str,
    q_half_width: float = Q_HALF_WIDTH,
    percentile: float = MAP_PERCENTILE,
    columns: int = SUBPULSE_COLUMNS,
) -> Figure:
    """Draw the S(Q, E) along Qx of each sub-pulse, on one linear color scale, from the highest Ei.

    Parameters
    ----------
    maps:
        The maps of :attr:`MagnonMaps.cuts`, with the ``incident_energy`` of each sub-pulse.
    omegas, sample, title, q_half_width, percentile:
        As :func:`plot_cut`.
    columns:
        How many panels to a row.
    """
    cuts = _reached(maps.transpose(["subpulse", "energy_transfer", "Qx"]))
    energies = cuts.coords["incident_energy"].to(unit="meV").values
    norm = _linear_norm(cuts.values, percentile)
    fig, axes = _panels(cuts.sizes["subpulse"], columns, 3.4, 2.9)
    for index, ax in enumerate(axes.flat[: cuts.sizes["subpulse"]]):
        mesh = _draw_cut(ax, cuts["subpulse", index], sample, norm)
        ax.set_title(f"Ei = {energies[index]:.1f} meV", fontsize=10)
    for ax in axes[-1]:
        ax.set_xlabel("Qx [1/Å], along (h 0 0)")
    for ax in axes[:, 0]:
        ax.set_ylabel("E [meV]")
    _legend(axes.flat[0], fontsize=8)
    fig.colorbar(mesh, ax=axes, label=f"S(Q, E) [{cuts.unit}]", extend="max", shrink=0.6)
    bins = bins_title(_bins(cuts, omegas, q_half_width), per_line=5)
    fig.suptitle(f"{title}\n{bins}", fontsize=11, wrap=True)
    return fig


def plot_plane(
    combined: sc.DataArray,
    model: sc.DataArray,
    omegas: sc.Variable,
    sample: SpinWave_BCO,
    title: str,
    q_half_width: float = Q_HALF_WIDTH,
    percentile: float = MAP_PERCENTILE,
) -> Figure:
    """Draw the S(Q, E) in the plane of all the sub-pulses pooled beside that of the model.

    Parameters
    ----------
    combined, model:
        The map of :attr:`MagnonMaps.plane`, and that of :func:`model_plane` on the same bins.
    omegas, sample, title, percentile:
        As :func:`plot_cut`.
    q_half_width:
        Half the width of the plane in Qy the neutrons were summed over, in 1/Å.
    """
    plane = _reached(combined, ("Qz", "Qx"))
    qz = _qz_slice(combined, plane)
    scaled, factor = _scaled_to(model["Qz", qz]["Qx", _qx_slice(combined, plane)], plane)
    theory = plane.copy()
    theory.values = scaled
    norm = _linear_norm(plane.values, percentile)
    fig, axes = _side_by_side(12, 7)
    for ax, data, name in (
        (axes[0], plane, "McStas simulation"),
        (axes[1], theory, f"model, without resolution, scaled by {factor:.3g}"),
    ):
        mesh = _draw_plane(ax, data, sample, norm)
        ax.set_title(name, fontsize=10)
        ax.set_xlabel("Qx [1/Å], along (h 0 0)")
    axes[0].set_ylabel("Qz [1/Å], along (0 0 l)")
    _legend(axes[0])
    fig.colorbar(mesh, ax=axes, label=f"S(Q, E) [{plane.unit}]", extend="max")
    bins = bins_title(_plane_bins(plane, omegas, q_half_width))
    fig.suptitle(f"{title}\n{bins}", fontsize=10, wrap=True)
    return fig


def _qz_slice(full: sc.DataArray, cropped: sc.DataArray) -> slice:
    """Return the bins of ``full`` along Qz that :func:`_reached` kept in ``cropped``."""
    first = int(np.argmin(np.abs(full.coords["Qz"].values - cropped.coords["Qz"].values[0])))
    return slice(first, first + cropped.sizes["Qz"])


def plot_planes_by_subpulse(
    maps: sc.DataArray,
    omegas: sc.Variable,
    sample: SpinWave_BCO,
    title: str,
    q_half_width: float = Q_HALF_WIDTH,
    percentile: float = MAP_PERCENTILE,
    columns: int = SUBPULSE_COLUMNS,
) -> Figure:
    """Draw the S(Q, E) in the plane of each sub-pulse, on one linear color scale, from the highest Ei.

    Parameters
    ----------
    maps:
        The maps of :attr:`MagnonMaps.planes`, with the ``incident_energy`` of each sub-pulse.
    omegas, sample, title, q_half_width, percentile:
        As :func:`plot_plane`.
    columns:
        How many panels to a row.
    """
    planes = _reached(maps.transpose(["subpulse", "Qz", "Qx"]), ("Qz", "Qx"))
    energies = planes.coords["incident_energy"].to(unit="meV").values
    norm = _linear_norm(planes.values, percentile)
    fig, axes = _panels(planes.sizes["subpulse"], columns, 3.4, 3.4)
    for index, ax in enumerate(axes.flat[: planes.sizes["subpulse"]]):
        mesh = _draw_plane(ax, planes["subpulse", index], sample, norm)
        ax.set_title(f"Ei = {energies[index]:.1f} meV", fontsize=10)
    for ax in axes[-1]:
        ax.set_xlabel("Qx [1/Å], along (h 0 0)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Qz [1/Å], along (0 0 l)")
    _legend(axes.flat[0], fontsize=8)
    fig.colorbar(mesh, ax=axes, label=f"S(Q, E) [{planes.unit}]", extend="max", shrink=0.6)
    bins = bins_title(_plane_bins(planes, omegas, q_half_width), per_line=5)
    fig.suptitle(f"{title}\n{bins}", fontsize=11, wrap=True)
    return fig


def analyze(out: Path | None = None) -> list[Path]:
    """Reduce the earlier scan and save its S(Q, E) along Qx and in the plane, per sub-pulse and pooled.

    The files are ``trex_single_crystal_magnon_subpulses_sqe.png``, from
    :func:`plot_cuts_by_subpulse`, ``trex_single_crystal_magnon_sqe.png``, from :func:`plot_cut`,
    ``trex_single_crystal_magnon_subpulses_plane.png``, from :func:`plot_planes_by_subpulse`,
    and ``trex_single_crystal_magnon_plane.png``, from :func:`plot_plane`. It runs no McStas.

    Parameters
    ----------
    out:
        Folder of the files; by default ``trex_single_crystal_magnon`` in the results folder.
    """
    measurement = define_measurement()
    runs = measurement.find_runs()
    pulses = measurement.subpulses(runs)
    maps = magnon_maps(measurement.reduce_scan(runs, pulses, min_two_theta=MIN_TWO_THETA), pulses)
    conditions = measurement.instrument.running_conditions("omega")
    sample = crystal()
    folder = cli.output_folder(out, NAME, TRex.name)
    n = maps.cuts.sizes["subpulse"]
    head = "T-Rex, a bcc antiferromagnet: S(Q, E)"
    figures = [
        (
            plot_cuts_by_subpulse(
                maps.cuts,
                maps.omegas,
                sample,
                f"{head} along (h 0 0) of each of the {n} sub-pulses\n{conditions}",
            ),
            "subpulses_sqe",
        ),
        (
            plot_cut(
                maps.cut,
                model_cut(
                    sample,
                    maps.cut.coords["energy_transfer"],
                    maps.cut.coords["Qx"],
                ),
                maps.omegas,
                sample,
                f"{head} along (h 0 0) of all the {n} sub-pulses together\n{conditions}",
            ),
            "sqe",
        ),
        (
            plot_planes_by_subpulse(
                maps.planes,
                maps.omegas,
                sample,
                f"{head} in the (h 0 l) plane of each of the {n} sub-pulses\n{conditions}",
            ),
            "subpulses_plane",
        ),
        (
            plot_plane(
                maps.plane,
                model_plane(
                    sample,
                    maps.plane.coords["energy_transfer"],
                    maps.plane.coords["Qz"],
                    maps.plane.coords["Qx"],
                ),
                maps.omegas,
                sample,
                f"{head} in the (h 0 l) plane of all the {n} sub-pulses together\n{conditions}",
            ),
            "plane",
        ),
    ]
    return [cli.save_figure(fig, folder / f"{NAME}_{suffix}.png") for fig, suffix in figures]


def main(out: Path | None = None) -> list[Path]:
    """Run the scan, then reduce and draw it with :func:`analyze`, into the folder ``out``."""
    define_measurement().scan("omega", OMEGAS)
    return analyze(out)


if __name__ == "__main__":
    cli.run_page(__doc__, analyze, main)
