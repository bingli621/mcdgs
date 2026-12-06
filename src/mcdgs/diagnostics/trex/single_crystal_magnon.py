"""The magnons of a single crystal on T-Rex: S(Q, E) along Qx, from a scan of its angle.

:class:`TRexWithRotatingMagnonCrystal` is :class:`.TRex` with the antiferromagnet of
:func:`.crystal_magnon` on ``sample_pos``, on a goniometer that turns it by the instrument
parameter ``omega`` about the vertical. At ``omega`` = 0 its cubic axes are those of
``sample_pos``: a along x, across the beam, and c along z, the beam. It scatters every neutron
that reaches it once, from one magnon, into the window of :func:`scan_window`, split
``SAMPLE_SPLIT`` times.

:func:`simulate` runs only the part from ``sample_pos`` to the detector, once per angle of
``OMEGAS``, 30° to 60°, from the beam file ``BEAM_RUN`` of
:mod:`.diagnostics.trex.powder_diffraction`, at the default ``lambda0`` of :class:`.Params`,
2 Å, in FF: the beam before the sample does not depend on the sample.

:func:`reduce_cut` reduces each angle to S(Q, E) along Qx, (h 0 0), the Q with ``|Qy|`` and
``|Qz|`` below ``Q_HALF_WIDTH`` in the frame of the crystal at ``omega`` = 0. It leaves out the
pixels within ``MIN_TWO_THETA`` of the beam, which see the direct beam past the beamstop, as the
vanadium does. Each neutron, per incident neutron of its sub-pulse and per steradian from
:func:`.normalized_events`, times the solid angle of its pixel, is the fraction of the incident
neutrons it stands for; divided by its kf / ki, :func:`.scattered_fractions`, they sum to
S(Q, E). Their histogram, summed over the angles, is divided by the coverage of each bin,
:func:`.cut_coverage`: the solid angle of every pixel times the length in E of its trajectory
inside the bin, over every angle. That is S(Q, E) per steradian and per meV of each sub-pulse,
normalized by the solid angle of the detector, the width in E and the incoming flux of its Ei.
The sub-pulses pooled, each weighed by its flux times its coverage, as
:func:`.combined_q_e_map` does for the powder, give one S(Q, E) of them all.

:func:`plot_cuts_by_subpulse` draws the cut of each sub-pulse, at its incident energy, and
:func:`plot_cut` that of all of them together, on a linear color scale, with the dispersion of
the model over them. :func:`main` is :func:`simulate`, then :func:`analyze`. Run it to do both::

    pixi run python -c "from mcdgs.diagnostics.trex.single_crystal_magnon import main; main()"

Running the module only reduces the scan again, without McStas, with :func:`analyze`::

    pixi run python -m mcdgs.diagnostics.trex.single_crystal_magnon
"""

from pathlib import Path

import matplotlib.pyplot as plt
import mcstastox
import numpy as np
import scipp as sc
from matplotlib.axes import Axes
from matplotlib.collections import QuadMesh
from matplotlib.colors import Normalize
from matplotlib.figure import Figure

from mcdgs.core import rotation
from mcdgs.core.components import SpinWave_BCO
from mcdgs.diagnostics import cli
from mcdgs.diagnostics.diffraction_scan import crystal_frame
from mcdgs.diagnostics.elastic_resolution import scattered_fractions, scattered_pixels
from mcdgs.diagnostics.trex import powder_diffraction as beam
from mcdgs.diagnostics.trex import sample_runs as runs
from mcdgs.diagnostics.trex.elastic_resolution_incoherent_short import MIN_TWO_THETA
from mcdgs.diagnostics.trex.solid_angles import detector_window
from mcdgs.instruments.trex.model import DEFAULT_PARAMS, Params, TRex
from mcdgs.mcstas import Simulation, Workspace, numeric_parameters
from mcdgs.reduction.binning import bin_edges, bins_title
from mcdgs.reduction.inelastic import DEFAULT_ENERGY_TRANSFER_RATIO, normalized_events
from mcdgs.reduction.mdnorm import cut_coverage
from mcdgs.samples import crystal_magnon

NAME = "trex_single_crystal_magnon"
SCAN = f"{NAME}_omega_from_sample"  # the run folder of the scan, sample_pos -> detector
BEAM_RUN = beam.TO_SAMPLE  # 2 Å, FF, 1e9 rays from the masked source
OMEGAS = np.arange(30.0, 61.0, 1.0)  # deg, the angles of the scan
SAMPLE_SPLIT = 1  # McStas SPLIT on the crystal, at each angle: low counts first
Q_HALF_WIDTH = 0.1  # 1/Å, half the width of the cut in Qy and in Qz
QX_LIMITS = (-6.0, 6.0, 0.05)  # 1/Å: start, stop and step of the bins in Qx
ENERGY_LIMITS = (-5.0, 20.0, 0.25)  # meV: start, stop and step of the bins in E
SUBPULSE_COLUMNS = 5  # the cuts of the sub-pulses, in rows of this many
# the top of the linear color scale, as a percentile of the covered bins: above it are the few
# bins at the edge of the coverage, where one neutron over a sliver of coverage stands high
MAP_PERCENTILE = 99.0
MODEL_COLOR = "white"  # of the dispersion of the model, over the maps
LEGEND_FACE = "0.35"  # gray: the white line of the model shows on it


# --8<-- [start:instrument]
def scan_window(omegas: np.ndarray = OMEGAS) -> dict[str, float]:
    """Return the focusing window of the crystal that covers the detector at every angle.

    The crystal aims its window in its own frame, which turns with ``omega``. The window points
    at the middle of the detector, that of :func:`.solid_angles.detector_window`, when the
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
    >>> round(scan_window()["focus_aw"] - detector_window()["focus_aw"], 6)  # the span, 30°
    30.0
    """
    lab = detector_window()
    middle = (float(np.min(omegas)) + float(np.max(omegas))) / 2
    target = rotation(0.0, middle, 0.0) @ [lab["target_x"], 0.0, lab["target_z"]]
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

    Parameters
    ----------
    params:
        Control parameters.
    source_masked:
        As in :class:`.TRex`. True by default: the masked source of
        :func:`.sources.masked_source` spends the rays where the choppers let neutrons through.
    """

    name = "trex_magnon_crystal_scan"  # the McStas instrument name

    def __init__(self, params: Params = DEFAULT_PARAMS, source_masked: bool = True) -> None:
        super().__init__(sample=crystal(), params=params, source_masked=source_masked)


def define_instrument() -> TRexWithRotatingMagnonCrystal:
    """Return the instrument of this diagnostic: at the defaults of :class:`.Params`, 2 Å, FF."""
    params = Params()  # the default control parameters
    return TRexWithRotatingMagnonCrystal(params=params)


# --8<-- [end:instrument]


def simulate(omegas: np.ndarray = OMEGAS, beam_run: str = BEAM_RUN, seed: int = 1) -> Path:
    """Run the scan from ``sample_pos`` to the detector, once per angle, from a beam file.

    Parameters
    ----------
    omegas:
        The angles of the crystal, in deg.
    beam_run:
        The name of the run to the sample whose beam to start from: by default that of
        :mod:`.diagnostics.trex.powder_diffraction`. Every neutron of it runs at every angle.
    seed:
        Seed of the random numbers; angle ``n`` takes ``seed + n * 1024``.

    Returns
    -------
    :
        The scan folder, ``SCAN`` in the runs folder of :meth:`.Workspace.find`, with one entry
        per angle.
    """
    sim = Simulation(define_instrument())
    scan = sim.scan_from_sample("omega", omegas, folder_name=SCAN, beam_run=beam_run, seed=seed)
    return scan.folder


def reduce_cut(
    scan: str | Path | None = None,
    to_sample: str | Path | None = None,
    q_half_width: float = Q_HALF_WIDTH,
    window: tuple[float, float] = DEFAULT_ENERGY_TRANSFER_RATIO,
) -> tuple[sc.DataArray, sc.DataArray, sc.Variable]:
    """Reduce a scan to S(Q, E) along Qx, in the crystal's frame, per sub-pulse and pooled.

    Each angle is read and reduced on its own, so the scan never needs all its neutrons in memory
    at once. The coverage of :func:`.cut_coverage` is that of every pixel of the detector
    the neutrons are kept from, also those no neutron reached, over every angle.

    Parameters
    ----------
    scan:
        The scan folder of :func:`simulate`. If ``None``, ``SCAN`` in the runs folder of
        :meth:`.Workspace.find`.
    to_sample:
        The run to the sample the scan started from. If ``None``, ``BEAM_RUN`` there.
    q_half_width:
        Half the width of the cut in Qy and in Qz, in the crystal's frame, in 1/Å.
    window:
        The smallest and the largest ``E / Ei`` of the arrival windows, as
        :func:`.normalized_events`.

    Returns
    -------
    :
        S(Q, E) per steradian and per meV of each sub-pulse, along ``subpulse``,
        ``energy_transfer`` and ``Qx``, with the ``incident_energy`` of each and the bin edges
        in meV and 1/Å; that of all the sub-pulses pooled, along ``energy_transfer`` and
        ``Qx``; and the angles of the scan, along ``omega``, in deg. A bin no trajectory
        reaches is NaN.

    Raises
    ------
    ValueError
        If the scan has no angles.
    """
    workspace = Workspace.find()
    scan = Path(scan or workspace.run_folder(SCAN))
    to_sample = Path(to_sample or workspace.run_folder(BEAM_RUN))
    # the beam of the scan is that of powder_diffraction, which its instrument ran
    pulses = runs.subpulse_timing_of_run(to_sample, beam.define_instrument())
    energy = bin_edges("energy_transfer", *ENERGY_LIMITS, unit="meV")
    qx = bin_edges("Qx", *QX_LIMITS, unit="1/Å")
    with mcstastox.Read(str(scan)) as data:
        n_entries = data.get_number_of_entries()
    if n_entries == 0:
        raise ValueError(f"{scan}: the scan has no angles")
    scattered: sc.DataArray | None = None
    omegas = []
    for entry in range(1, n_entries + 1):
        with mcstastox.Read(str(scan), entry_number=entry) as data:
            omega = numeric_parameters(data.get_instrument_parameters())["omega"]
        # the pixels close to the beam see the direct beam past the beamstop, not the crystal
        binned = scattered_pixels(runs.read_detector(scan, entry), MIN_TWO_THETA)
        events = normalized_events(
            binned, pulses, runs.pixel_solid_angle(binned), energy_transfer_ratio=window
        )
        fractions = crystal_frame(scattered_fractions(events, pulses), omega)
        qy = fractions.coords["Qy"].to(unit="1/Å").values
        qz = fractions.coords["Qz"].to(unit="1/Å").values
        (dim,) = fractions.dims
        near = fractions[
            dim, np.flatnonzero((np.abs(qy) < q_half_width) & (np.abs(qz) < q_half_width))
        ]
        grouped = near.group(sc.arange("subpulse", pulses.sizes["subpulse"]))
        histogram = grouped.hist(energy_transfer=energy, Qx=qx)
        scattered = histogram if scattered is None else scattered + histogram
        omegas.append(omega)
        print(f"omega {omega:+6.1f}°: {near.sizes[dim]:9d} neutrons in the cut")
    assert scattered is not None  # n_entries > 0
    scattered = scattered.transpose(["subpulse", "energy_transfer", "Qx"]).copy()

    # every pixel the neutrons are kept from, also those none reached, counts in the coverage
    pixels = scattered_pixels(runs.detector_pixels(scan), MIN_TWO_THETA)
    offsets = pixels.coords["position"] - pixels.coords["sample_position"]
    directions = (offsets / sc.norm(offsets)).values
    solid_angle = runs.pixel_solid_angle(pixels)
    energies = pulses.coords["incident_energy"].to(unit="meV")
    coverage = np.stack(
        [
            cut_coverage(
                directions,
                solid_angle,
                energies[pulse],
                omegas,
                energy,
                qx,
                q_half_width,
                window,
            )
            .to(unit="sr*meV")
            .values
            for pulse in range(pulses.sizes["subpulse"])
        ]
    )
    flux = pulses.data.values[:, None, None]
    per_coverage = sc.scalar(1.0, unit=scattered.unit) / sc.scalar(1.0, unit="sr*meV")

    def normalized(counts: np.ndarray, norm: np.ndarray) -> sc.Variable:
        values = np.full(norm.shape, np.nan)
        covered = norm > 0
        values[covered] = counts[covered] / norm[covered]
        return sc.array(dims=["energy_transfer", "Qx"][-values.ndim :], values=values)

    maps = sc.DataArray(
        sc.concat(
            [normalized(scattered.values[p], coverage[p]) for p in range(coverage.shape[0])],
            "subpulse",
        )
        * per_coverage,
        coords={"energy_transfer": energy, "Qx": qx, "incident_energy": energies},
    )
    combined = sc.DataArray(
        normalized((flux * scattered.values).sum(axis=0), (flux * coverage).sum(axis=0))
        * per_coverage,
        coords={"energy_transfer": energy, "Qx": qx},
    )
    return maps, combined, sc.array(dims=["omega"], values=omegas, unit="deg")


def _reached(cut: sc.DataArray) -> sc.DataArray:
    """Cut a map along ``Qx`` to the bins from the first to the last that is covered."""
    other = [dim for dim in cut.dims if dim != "Qx"]
    values = cut.transpose([*other, "Qx"]).values.reshape(-1, cut.sizes["Qx"])
    columns = np.flatnonzero(np.isfinite(values).any(axis=0))
    return cut["Qx", columns[0] : columns[-1] + 1] if columns.size else cut


def _linear_norm(values: np.ndarray, percentile: float) -> Normalize:
    """Return the linear color scale from 0 to the ``percentile`` of the covered bins."""
    covered = values[np.isfinite(values)]
    top = float(np.percentile(covered, percentile)) if covered.size else 1.0
    return Normalize(vmin=0.0, vmax=top if top > 0 else 1.0)


def _draw_cut(ax: Axes, cut: sc.DataArray, sample: SpinWave_BCO, norm: Normalize) -> QuadMesh:
    """Draw one map along ``energy_transfer`` and ``Qx``, uncovered bins white, with the model."""
    qx = cut.coords["Qx"].to(unit="1/Å").values
    cmap = plt.get_cmap("turbo").copy()
    cmap.set_bad("white")
    mesh = ax.pcolormesh(
        qx,
        cut.coords["energy_transfer"].to(unit="meV").values,
        cut.transpose(["energy_transfer", "Qx"]).values,
        cmap=cmap,
        norm=norm,
    )
    centers = np.linspace(qx[0], qx[-1], 1000)
    model = sample.dispersion(
        np.column_stack([centers, np.zeros_like(centers), np.zeros_like(centers)])
    )
    ax.plot(centers, model, color=MODEL_COLOR, linewidth=0.8, linestyle="--", label="model")
    return mesh


def _bins(cut: sc.DataArray, omegas: sc.Variable, q_half_width: float) -> dict[str, sc.Variable]:
    """Return the bins of a map, and the slice and the angles summed over, for its title."""
    return {
        "Qx": cut.coords["Qx"].to(unit="1/Å"),
        "E": cut.coords["energy_transfer"].to(unit="meV"),
        "Qy": bin_edges("Qy", -q_half_width, q_half_width, unit="1/Å"),
        "Qz": bin_edges("Qz", -q_half_width, q_half_width, unit="1/Å"),
        "omega": omegas.to(unit="deg"),
    }


def plot_cut(
    combined: sc.DataArray,
    omegas: sc.Variable,
    sample: SpinWave_BCO,
    title: str,
    q_half_width: float = Q_HALF_WIDTH,
    percentile: float = MAP_PERCENTILE,
) -> Figure:
    """Draw the S(Q, E) of all the sub-pulses pooled of :func:`reduce_cut`, with the model.

    Parameters
    ----------
    combined:
        The map, along ``energy_transfer`` and ``Qx``.
    omegas:
        The angles of the scan, in deg.
    sample:
        The crystal, whose dispersion along (h 0 0) to draw.
    title:
        The title of the figure; the bins, with the cut and the angles summed over, are added
        below it, as :func:`.bins_title`.
    q_half_width:
        Half the width of the cut in Qy and in Qz the neutrons were summed over, in 1/Å.
    percentile:
        The top of the linear color scale, as a percentile of the covered bins.

    Returns
    -------
    :
        The figure, Qx along (h 0 0) of the crystal at ``omega`` = 0, over the bins covered.
    """
    cut = _reached(combined)
    fig, ax = plt.subplots(figsize=(9, 5.5), layout="constrained")
    mesh = _draw_cut(ax, cut, sample, _linear_norm(cut.values, percentile))
    fig.colorbar(mesh, ax=ax, label=f"S(Q, E) [{cut.unit}]", extend="max")
    ax.legend(loc="upper right", facecolor=LEGEND_FACE, labelcolor="white")
    ax.set_xlabel("Qx [1/Å], along (h 0 0)")
    ax.set_ylabel("E [meV]")
    ax.set_title(f"{title}\n{bins_title(_bins(cut, omegas, q_half_width))}", fontsize=9)
    return fig


def plot_cuts_by_subpulse(
    maps: sc.DataArray,
    omegas: sc.Variable,
    sample: SpinWave_BCO,
    title: str,
    q_half_width: float = Q_HALF_WIDTH,
    percentile: float = MAP_PERCENTILE,
    columns: int = SUBPULSE_COLUMNS,
) -> Figure:
    """Draw the S(Q, E) of each sub-pulse of :func:`reduce_cut`, at its incident energy.

    Every panel has the same axes and the same linear color scale, so they compare: from 0 to
    the ``percentile`` of the covered bins of all the sub-pulses.

    Parameters
    ----------
    maps:
        The maps, along ``subpulse``, ``energy_transfer`` and ``Qx``, with the
        ``incident_energy`` of each sub-pulse.
    omegas, sample, title, q_half_width, percentile:
        As :func:`plot_cut`.
    columns:
        The panels, in rows of this many.

    Returns
    -------
    :
        The figure, one panel per sub-pulse, from the highest incident energy.
    """
    cuts = _reached(maps.transpose(["subpulse", "energy_transfer", "Qx"]))
    energies = cuts.coords["incident_energy"].to(unit="meV").values
    norm = _linear_norm(cuts.values, percentile)
    n = cuts.sizes["subpulse"]
    rows = -(-n // columns)
    fig, axes = plt.subplots(
        rows,
        columns,
        figsize=(3.4 * columns, 2.9 * rows),
        sharex=True,
        sharey=True,
        layout="constrained",
        squeeze=False,
    )
    mesh = None
    for index, ax in enumerate(axes.flat):
        if index >= n:
            ax.set_visible(False)
            continue
        mesh = _draw_cut(ax, cuts["subpulse", index], sample, norm)
        ax.set_title(f"Ei = {energies[index]:.1f} meV", fontsize=10)
    for ax in axes[-1]:
        ax.set_xlabel("Qx [1/Å], along (h 0 0)")
    for ax in axes[:, 0]:
        ax.set_ylabel("E [meV]")
    axes.flat[0].legend(loc="upper right", fontsize=8, facecolor=LEGEND_FACE, labelcolor="white")
    if mesh is not None:
        fig.colorbar(mesh, ax=axes, label=f"S(Q, E) [{cuts.unit}]", extend="max", shrink=0.6)
    bins = bins_title(_bins(cuts, omegas, q_half_width), per_line=5)
    fig.suptitle(f"{title}\n{bins}", fontsize=11)
    return fig


def analyze(
    out: Path | None = None,
    scan: str | Path | None = None,
    to_sample: str | Path | None = None,
) -> list[Path]:
    """Reduce a scan and save its S(Q, E) along Qx, of each sub-pulse and of all of them.

    The files are ``trex_single_crystal_magnon_subpulses_sqe.png``, from
    :func:`plot_cuts_by_subpulse`, and ``trex_single_crystal_magnon_sqe.png``, from
    :func:`plot_cut`. It runs no McStas, so it can run again on the same scan.

    Parameters
    ----------
    out:
        Folder of the files. If ``None``, ``trex_single_crystal_magnon`` in the results folder
        of :meth:`.Workspace.find`.
    scan, to_sample:
        As :func:`reduce_cut`.

    Returns
    -------
    :
        The paths of the figures.
    """
    maps, combined, omegas = reduce_cut(scan, to_sample)
    conditions = define_instrument().running_conditions()
    sample = crystal()
    folder = cli.output_folder(out, NAME)
    fig = plot_cuts_by_subpulse(
        maps,
        omegas,
        sample,
        f"T-Rex, a bcc antiferromagnet: S(Q, E) along (h 0 0) of each of the "
        f"{maps.sizes['subpulse']} sub-pulses\n{conditions}",
    )
    files = [cli.save_figure(fig, folder / f"{NAME}_subpulses_sqe.png")]
    fig = plot_cut(
        combined,
        omegas,
        sample,
        f"T-Rex, a bcc antiferromagnet: S(Q, E) along (h 0 0) of all the "
        f"{maps.sizes['subpulse']} sub-pulses together\n{conditions}",
    )
    files.append(cli.save_figure(fig, folder / f"{NAME}_sqe.png"))
    return files


def main(out: Path | None = None, seed: int = 1) -> list[Path]:
    """Run the scan with :func:`simulate`, then reduce and draw it with :func:`analyze`.

    The beam file must exist: run :mod:`.diagnostics.trex.powder_diffraction` first.

    Parameters
    ----------
    out:
        Folder of the files, as :func:`analyze`.
    seed:
        As :func:`simulate`.

    Returns
    -------
    :
        The paths of the figures.
    """
    simulate(seed=seed)
    return analyze(out)


if __name__ == "__main__":
    analyze(out=cli.parse_out(__doc__))  # McStas runs only with main
