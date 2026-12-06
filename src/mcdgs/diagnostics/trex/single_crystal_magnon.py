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

:func:`reduce_cut` reduces each angle as :mod:`.diagnostics.trex.diffraction_scan` does, per
incident neutron and per steradian, with the sub-pulses of the run to the sample, leaves out
the pixels within ``MIN_TWO_THETA`` of the beam, which see the direct beam past the beamstop, as
the vanadium does, turns the momentum transfer into the frame of the crystal, as it stands at ``omega`` = 0, with
:func:`.crystal_frame`, divides each neutron by its kf / ki, and keeps those with ``|Qy|`` and
``|Qz|`` below ``Q_HALF_WIDTH``: a cut along Qx, (h 0 0), summed over every angle, one per
sub-pulse. It is not normalized by the coverage of each bin, as the powder magnon is: a bin
that more angles and sub-pulses reach stands higher. :func:`plot_cut` draws the sum of the
sub-pulses, and :func:`plot_cuts_by_subpulse` each sub-pulse on its own, at its incident energy,
both with the dispersion of the model over them. :func:`main` is :func:`simulate`, then :func:`analyze`. Run it
to do both::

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
from matplotlib.colors import LogNorm
from matplotlib.figure import Figure

from mcdgs.core import rotation
from mcdgs.core.components import SpinWave_BCO
from mcdgs.diagnostics import cli
from mcdgs.diagnostics.diffraction import LOG_DECADES
from mcdgs.diagnostics.diffraction_scan import crystal_frame
from mcdgs.diagnostics.elastic_resolution import scattered_pixels
from mcdgs.diagnostics.trex import powder_diffraction as beam
from mcdgs.diagnostics.trex import sample_runs as runs
from mcdgs.diagnostics.trex.elastic_resolution_incoherent_short import MIN_TWO_THETA
from mcdgs.diagnostics.trex.solid_angles import detector_window
from mcdgs.instruments.trex.model import DEFAULT_PARAMS, Params, TRex
from mcdgs.mcstas import Simulation, Workspace, numeric_parameters
from mcdgs.reduction.binning import bin_edges, bins_title
from mcdgs.reduction.inelastic import kf_over_ki, normalized_events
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
) -> sc.DataArray:
    """Reduce a scan into one cut along Qx, in the crystal's frame, of every angle together.

    Each angle is read and reduced on its own, so the scan never needs all its neutrons in memory
    at once.

    Parameters
    ----------
    scan:
        The scan folder of :func:`simulate`. If ``None``, ``SCAN`` in the runs folder of
        :meth:`.Workspace.find`.
    to_sample:
        The run to the sample the scan started from. If ``None``, ``BEAM_RUN`` there.
    q_half_width:
        Half the width of the cut in Qy and in Qz, in the crystal's frame, in 1/Å.

    Returns
    -------
    :
        The neutrons of :func:`.normalized_events`, per incident neutron and per steradian,
        divided by kf / ki, summed over the cut, along ``omega``, ``subpulse``,
        ``energy_transfer`` and ``Qx``, with the angle of each as the coordinate ``omega``, in
        deg, the ``incident_energy`` of each sub-pulse, and the bin edges ``energy_transfer``
        and ``Qx``, in meV and 1/Å.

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
    edges = {
        "energy_transfer": bin_edges("energy_transfer", *ENERGY_LIMITS, unit="meV"),
        "Qx": bin_edges("Qx", *QX_LIMITS, unit="1/Å"),
    }
    with mcstastox.Read(str(scan)) as data:
        n_entries = data.get_number_of_entries()
    if n_entries == 0:
        raise ValueError(f"{scan}: the scan has no angles")
    cuts, omegas = [], []
    for entry in range(1, n_entries + 1):
        with mcstastox.Read(str(scan), entry_number=entry) as data:
            omega = numeric_parameters(data.get_instrument_parameters())["omega"]
        # the pixels close to the beam see the direct beam past the beamstop, not the crystal
        binned = scattered_pixels(runs.read_detector(scan, entry), MIN_TWO_THETA)
        events = crystal_frame(
            normalized_events(binned, pulses, runs.pixel_solid_angle(binned)), omega
        )
        events.data = events.data / kf_over_ki(
            events.coords["incident_energy"], events.coords["energy_transfer"]
        )
        qy = events.coords["Qy"].to(unit="1/Å").values
        qz = events.coords["Qz"].to(unit="1/Å").values
        (dim,) = events.dims
        near = events[
            dim, np.flatnonzero((np.abs(qy) < q_half_width) & (np.abs(qz) < q_half_width))
        ]
        grouped = near.group(sc.arange("subpulse", pulses.sizes["subpulse"]))
        cuts.append(grouped.hist(energy_transfer=edges["energy_transfer"], Qx=edges["Qx"]))
        omegas.append(omega)
        print(f"omega {omega:+6.1f}°: {near.sizes[dim]:9d} neutrons in the cut")
    cut = sc.concat(cuts, "omega")
    cut.coords["omega"] = sc.array(dims=["omega"], values=omegas, unit="deg")
    cut.coords["incident_energy"] = pulses.coords["incident_energy"].to(unit="meV")
    return cut


def _reached(cut: sc.DataArray) -> sc.DataArray:
    """Cut a histogram along ``Qx`` to the bins from the first to the last with neutrons."""
    other = [dim for dim in cut.dims if dim != "Qx"]
    filled = (cut.transpose([*other, "Qx"]).values > 0).reshape(-1, cut.sizes["Qx"]).any(axis=0)
    columns = np.flatnonzero(filled)
    return cut["Qx", columns[0] : columns[-1] + 1] if columns.size else cut


def _log_norm(values: np.ndarray, log_decades: float) -> LogNorm | None:
    """Return the log color scale over ``log_decades`` below the highest bin, if any."""
    filled = values[np.isfinite(values) & (values > 0)]
    if not filled.size:
        return None
    return LogNorm(vmin=filled.max() / 10**log_decades, vmax=filled.max())


def _draw_cut(ax: Axes, cut: sc.DataArray, sample: SpinWave_BCO, norm: LogNorm | None) -> QuadMesh:
    """Draw one cut along ``energy_transfer`` and ``Qx``, empty bins white, with the model."""
    qx = cut.coords["Qx"].to(unit="1/Å").values
    values = cut.transpose(["energy_transfer", "Qx"]).values.copy()
    values[values <= 0] = np.nan  # empty bins white
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad("white")
    mesh = ax.pcolormesh(
        qx, cut.coords["energy_transfer"].to(unit="meV").values, values, cmap=cmap, norm=norm
    )
    centers = np.linspace(qx[0], qx[-1], 1000)
    model = sample.dispersion(
        np.column_stack([centers, np.zeros_like(centers), np.zeros_like(centers)])
    )
    ax.plot(centers, model, color="red", linewidth=0.8, linestyle="--", label="model")
    return mesh


def _bins(cut: sc.DataArray, q_half_width: float) -> dict[str, sc.Variable]:
    """Return the bins of a cut, and the slice and the angles summed over, for its title."""
    return {
        "Qx": cut.coords["Qx"].to(unit="1/Å"),
        "E": cut.coords["energy_transfer"].to(unit="meV"),
        "Qy": bin_edges("Qy", -q_half_width, q_half_width, unit="1/Å"),
        "Qz": bin_edges("Qz", -q_half_width, q_half_width, unit="1/Å"),
        "omega": cut.coords["omega"].to(unit="deg"),
    }


def plot_cut(
    cut: sc.DataArray,
    sample: SpinWave_BCO,
    title: str,
    q_half_width: float = Q_HALF_WIDTH,
    log_decades: float = LOG_DECADES,
) -> Figure:
    """Draw a cut of :func:`reduce_cut`, summed over its sub-pulses, with the model over it.

    Parameters
    ----------
    cut:
        The cut, along ``omega``, ``subpulse``, ``energy_transfer`` and ``Qx``: the angles and
        the sub-pulses are summed.
    sample:
        The crystal, whose dispersion along (h 0 0) to draw.
    title:
        The title of the figure; the bins, with the cut and the angles summed over, are added
        below it, as :func:`.bins_title`.
    q_half_width:
        Half the width of the cut in Qy and in Qz the neutrons were summed over, in 1/Å.
    log_decades:
        The color scale spans this many decades below the highest bin.

    Returns
    -------
    :
        The figure, Qx along (h 0 0) of the crystal at ``omega`` = 0, over the bins with
        neutrons, on a log color scale.
    """
    bins = _bins(cut, q_half_width)
    summed = _reached(cut.sum("omega").sum("subpulse"))
    fig, ax = plt.subplots(figsize=(9, 5.5), layout="constrained")
    mesh = _draw_cut(ax, summed, sample, _log_norm(summed.values, log_decades))
    fig.colorbar(mesh, ax=ax, label=f"intensity [{summed.unit}]")
    ax.legend(loc="upper right")
    ax.set_xlabel("Qx [1/Å], along (h 0 0)")
    ax.set_ylabel("E [meV]")
    bins["Qx"] = summed.coords["Qx"].to(unit="1/Å")
    ax.set_title(f"{title}\n{bins_title(bins)}", fontsize=9)
    return fig


def plot_cuts_by_subpulse(
    cut: sc.DataArray,
    sample: SpinWave_BCO,
    title: str,
    q_half_width: float = Q_HALF_WIDTH,
    log_decades: float = LOG_DECADES,
    columns: int = SUBPULSE_COLUMNS,
) -> Figure:
    """Draw the cut of each sub-pulse of :func:`reduce_cut` on its own, at its incident energy.

    Every panel has the same axes and the same log color scale, so they compare: the highest
    bin of all the sub-pulses, down ``log_decades``.

    Parameters
    ----------
    cut:
        The cut, along ``omega``, ``subpulse``, ``energy_transfer`` and ``Qx``, with the
        ``incident_energy`` of each sub-pulse: the angles are summed.
    sample, title, q_half_width, log_decades:
        As :func:`plot_cut`.
    columns:
        The panels, in rows of this many.

    Returns
    -------
    :
        The figure, one panel per sub-pulse, from the highest incident energy.
    """
    bins = _bins(cut, q_half_width)
    summed = _reached(cut.sum("omega").transpose(["subpulse", "energy_transfer", "Qx"]))
    energies = summed.coords["incident_energy"].to(unit="meV").values
    norm = _log_norm(summed.values, log_decades)
    n = summed.sizes["subpulse"]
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
        mesh = _draw_cut(ax, summed["subpulse", index], sample, norm)
        ax.set_title(f"Ei = {energies[index]:.1f} meV", fontsize=10)
    for ax in axes[-1]:
        ax.set_xlabel("Qx [1/Å], along (h 0 0)")
    for ax in axes[:, 0]:
        ax.set_ylabel("E [meV]")
    axes.flat[0].legend(loc="upper right", fontsize=8)
    if mesh is not None:
        fig.colorbar(mesh, ax=axes, label=f"intensity [{summed.unit}]", shrink=0.6)
    bins["Qx"] = summed.coords["Qx"].to(unit="1/Å")
    fig.suptitle(f"{title}\n{bins_title(bins, per_line=5)}", fontsize=11)
    return fig


def analyze(
    out: Path | None = None,
    scan: str | Path | None = None,
    to_sample: str | Path | None = None,
) -> list[Path]:
    """Reduce a scan and save its cut along Qx, of all the sub-pulses and of each.

    The files are ``trex_single_crystal_magnon_sqe.png``, from :func:`plot_cut`, and
    ``trex_single_crystal_magnon_subpulses_sqe.png``, from :func:`plot_cuts_by_subpulse`. It
    runs no McStas, so it can run again on the same scan.

    Parameters
    ----------
    out:
        Folder of the files. If ``None``, ``trex_single_crystal_magnon`` in the results folder of
        :meth:`.Workspace.find`.
    scan, to_sample:
        As :func:`reduce_cut`.

    Returns
    -------
    :
        The paths of the figures.
    """
    cut = reduce_cut(scan, to_sample)
    title = (
        f"T-Rex, a bcc antiferromagnet: S(Q, E) along (h 0 0), summed over the scan, "
        f"not normalized by coverage\n{define_instrument().running_conditions()}"
    )
    folder = cli.output_folder(out, NAME)
    files = [cli.save_figure(plot_cut(cut, crystal(), title), folder / f"{NAME}_sqe.png")]
    title = (
        f"T-Rex, a bcc antiferromagnet: S(Q, E) along (h 0 0) of each of the "
        f"{cut.sizes['subpulse']} sub-pulses, summed over the scan, not normalized by coverage"
        f"\n{define_instrument().running_conditions()}"
    )
    fig = plot_cuts_by_subpulse(cut, crystal(), title)
    files.append(cli.save_figure(fig, folder / f"{NAME}_subpulses_sqe.png"))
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
