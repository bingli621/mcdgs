"""The unfocused guide and the focusing nose of CSPEC compared: the beam on the sample, and a powder.

The guide exchanger of CSPEC holds either the unfocused guide W03-10-01, with ``focused`` 0, or
the focusing nose, with ``focused`` 1. Everything before it is the same, so McStas runs in three
parts with :class:`.Simulation`: once from the source to ``arm_guide_exchanger``, at the start of
the guide exchanger, which dumps the beam there into a beam file, then from that beam to the
detector panels twice, once with each end.

:class:`CSPECNoseComparison` is :class:`.powder_diffraction.CSPECWithAl2O3`, the Al2O3 powder on
``sample_pos``, with two monitors of ``WINDOW_WIDTH`` by ``WINDOW_HEIGHT``, 1 × 1 cm, at the
sample position, before the powder:

- ``sample_divergence_monitor``, the horizontal and the vertical divergence, ``hdiv`` and
  ``vdiv``, within ± ``MAX_DIVERGENCE``, in bins of ``DIVERGENCE_RESOLUTION``;
- ``sample_lambda_monitor``, the wavelength, over the band of ``lambda0``.

Both leave the neutrons unchanged. Their control parameters are those of :class:`.CSPEC`;
``focused`` is set by each run from the beam file.

:func:`plot_divergence` draws the divergence of both ends, each way, summed over the other, and
:func:`plot_wavelength` the wavelength spectrum of both on the 1 × 1 cm, with the gain of the
nose, the ratio of the two, in each bin.

The powder is reduced as in :mod:`.diagnostics.cspec.powder_diffraction`, per neutron of each
sub-pulse at ``mc_monitor``, before the guide exchanger: the same for both ends, so the
patterns of the two compare as they are. :func:`plot_patterns` draws the patterns of both,
summed over the sub-pulses, and the gain of the nose in the powder, the ratio of the intensity
past the direct beam, of every sub-pulse, beside the gain of the wavelength spectrum.

:func:`main` is :func:`simulate`, which runs McStas, then :func:`analyze`, which reduces and
draws. Run it to do both::

    pixi run python -c "from mcdgs.diagnostics.cspec.nose_comparison import main; main()"

Running the module only reduces the runs again, without McStas, with :func:`analyze`::

    pixi run python -m mcdgs.diagnostics.cspec.nose_comparison
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import scipp as sc
from matplotlib.axes import Axes
from matplotlib.figure import Figure

from mcdgs.core import bins_from_limits
from mcdgs.core.components import Arm, Monitor_nD
from mcdgs.diagnostics import cli
from mcdgs.diagnostics.cspec import sample_runs as runs
from mcdgs.diagnostics.cspec.powder_diffraction import CSPECWithAl2O3
from mcdgs.diagnostics.diffraction import DIRECT_BEAM_RADIUS
from mcdgs.diagnostics.elastic_resolution import two_theta
from mcdgs.diagnostics.powder_diffraction import powder_patterns
from mcdgs.instruments.cspec.detectors import detector_panels
from mcdgs.instruments.cspec.model import CSPEC, DEFAULT_PARAMS, Params
from mcdgs.instruments.cspec.monitors import SAMPLE_MONITOR_LAMBDA_RESOLUTION
from mcdgs.instruments.cspec.sources import wavelength_band
from mcdgs.mcstas import Run, Simulation, Workspace, read_mcstas_maps
from mcdgs.reduction.binning import bin_edges, bins_title, monitor_bins
from mcdgs.reduction.inelastic import DEFAULT_ENERGY_TRANSFER_RATIO, normalized_events

NAME = "cspec_nose_comparison"
TO_EXCHANGER = f"{NAME}_run_to_exchanger"  # the run folder, source -> arm_guide_exchanger
# each end of the guide exchanger: its value of focused, and the label of its figures
NOSES = {"unfocused": (0, "unfocused guide W03-10-01"), "focused": (1, "focusing nose")}
WINDOW_WIDTH = 0.01  # m, of the monitors at the sample position: 1 cm
WINDOW_HEIGHT = 0.01  # m, 1 cm
MAX_DIVERGENCE = 3.0  # deg, either way, of the divergence monitor
DIVERGENCE_RESOLUTION = 0.05  # deg, the width of a divergence bin
DIVERGENCE = "sample_divergence_monitor"
WAVELENGTH = "sample_lambda_monitor"


def from_exchanger(nose: str) -> str:
    """Return the run folder name of the run from the guide exchanger with one of ``NOSES``."""
    return f"{NAME}_run_from_exchanger_{nose}"


def sample_divergence_monitor() -> Monitor_nD:
    """Create the divergence monitor at the sample position, ``WINDOW_WIDTH`` by ``WINDOW_HEIGHT``.

    Returns
    -------
    :
        A new monitor at ``sample_pos``: one 2D map of ``hdiv`` against ``vdiv``, within
        ± ``MAX_DIVERGENCE`` in bins of ``DIVERGENCE_RESOLUTION``, that leaves the neutrons
        unchanged.
    """
    start, stop, n_bins = bins_from_limits((-MAX_DIVERGENCE, MAX_DIVERGENCE), DIVERGENCE_RESOLUTION)
    return Monitor_nD(
        xwidth=WINDOW_WIDTH,
        yheight=WINDOW_HEIGHT,
        restore_neutron=1,
        options=(  # horizontal then vertical divergence, in deg: one 2D map
            f"hdiv limits=[{start} {stop}] bins={n_bins} vdiv limits=[{start} {stop}] bins={n_bins}"
        ),
        filename=DIVERGENCE,
        relative="sample_pos",
    )


def sample_lambda_monitor(lambda_limits: tuple[float, float]) -> Monitor_nD:
    """Create the wavelength monitor at the sample position, ``WINDOW_WIDTH`` by ``WINDOW_HEIGHT``.

    Parameters
    ----------
    lambda_limits:
        The wavelengths to cover, in Å, in bins of ``SAMPLE_MONITOR_LAMBDA_RESOLUTION``.

    Returns
    -------
    :
        A new monitor at ``sample_pos`` that leaves the neutrons unchanged.
    """
    start, stop, n_bins = bins_from_limits(lambda_limits, SAMPLE_MONITOR_LAMBDA_RESOLUTION)
    return Monitor_nD(
        xwidth=WINDOW_WIDTH,
        yheight=WINDOW_HEIGHT,
        restore_neutron=1,
        options=f"lambda limits=[{start} {stop}] bins={n_bins}",
        filename=WAVELENGTH,
        relative="sample_pos",
    )


def sample_pos_after_exchanger(exchanger: Arm, sample: Arm) -> Arm:
    """Place ``sample_pos`` relative to ``arm_guide_exchanger``, where it is.

    In :class:`.CSPEC` both arms hang off ``arm_iscs``, turned the same way, along the trajectory
    of the last guide. A run cut at ``arm_guide_exchanger`` cannot see ``arm_iscs``, before it:
    McStasScript splits the instrument there. The arm returned is ``sample`` in the frame of
    ``exchanger``, at the same place and turned the same way.

    Parameters
    ----------
    exchanger, sample:
        ``arm_guide_exchanger`` and ``sample_pos``, relative to the same component.

    Returns
    -------
    :
        A new ``sample_pos``, relative to ``arm_guide_exchanger``, not rotated from it.

    Raises
    ------
    ValueError
        If the two arms are not relative to the same component, or not turned the same way.
    """
    if exchanger.relative != sample.relative or list(exchanger.rotated) != list(sample.rotated):
        raise ValueError("sample_pos is not turned as arm_guide_exchanger, in the same frame")
    x_angle, y_angle, z_angle = exchanger.rotated
    if x_angle or z_angle:
        raise ValueError("arm_guide_exchanger turns about more than y")
    offset = np.subtract(sample.at, exchanger.at)  # in the frame both hang off
    a = np.radians(y_angle)
    rotation = np.array([[np.cos(a), 0, np.sin(a)], [0, 1, 0], [-np.sin(a), 0, np.cos(a)]])
    return Arm(at=(rotation.T @ offset).tolist(), relative="arm_guide_exchanger")


# --8<-- [start:instrument]
class CSPECNoseComparison(CSPECWithAl2O3):
    """CSPEC with an Al2O3 powder, and a divergence and a wavelength monitor of 1 × 1 cm before it.

    ``sample_pos`` hangs off ``arm_guide_exchanger``, as :func:`sample_pos_after_exchanger`, so
    the beam can be cut there. The monitors are :func:`sample_divergence_monitor` and
    :func:`sample_lambda_monitor`, at ``sample_pos``, between the sample monitor and the powder.

    Parameters
    ----------
    params:
        Control parameters.
    source_masked:
        As in :class:`.CSPEC`. True by default, as :class:`.CSPECWithAl2O3`.
    """

    name = "cspec_nose_comparison"  # the McStas instrument name

    def __init__(self, params: Params = DEFAULT_PARAMS, source_masked: bool = True) -> None:
        super().__init__(params=params, source_masked=source_masked)
        # in the same place, but hanging off the guide exchanger, where the beam is cut
        self.sample_pos = sample_pos_after_exchanger(self.arm_guide_exchanger, self.sample_pos)
        # the monitors go before the powder: the powder and the panels are set again after them
        after = {name: getattr(self, name) for name in ("sample", *detector_panels())}
        for name in after:
            delattr(self, name)
        self.sample_divergence_monitor = sample_divergence_monitor()
        self.sample_lambda_monitor = sample_lambda_monitor(wavelength_band(self.params.lambda0))
        self.add_components(after)


def define_instrument() -> CSPECNoseComparison:
    """Return the instrument of this diagnostic: :class:`CSPECNoseComparison` at its defaults."""
    params = Params()  # the default control parameters; each run sets focused
    return CSPECNoseComparison(params=params)


# --8<-- [end:instrument]


def simulate(ncount: float = 1e9, seed: int = 1) -> tuple[Path, dict[str, Path]]:
    """Run :class:`CSPECNoseComparison` in McStas, split at ``arm_guide_exchanger``.

    The first part runs from the source to ``arm_guide_exchanger`` into ``TO_EXCHANGER``, with
    ``mc_monitor`` and the beam file; then, from that beam, each of ``NOSES`` runs through the
    powder to the detector panels, into :func:`from_exchanger`, all in the runs folder of
    :meth:`.Workspace.find`. Each replaces the folder of an earlier run.

    Parameters
    ----------
    ncount:
        Number of McStas rays of the first part, from the masked source. The others run every
        neutron of the beam file.
    seed:
        Seed of the random numbers of the first part; the others take ``seed + 1``.

    Returns
    -------
    :
        The folder of the first part, and that of the run of each of ``NOSES``.
    """
    instrument = define_instrument()
    sim = Simulation(instrument)
    arm = instrument.arm_guide_exchanger
    to_exchanger = sim.run_to_arm(arm, folder_name=TO_EXCHANGER, ncount=ncount, seed=seed)
    from_runs = {
        nose: sim.run_from_arm(
            arm, folder_name=from_exchanger(nose), seed=seed + 1, focused=focused
        ).folder
        for nose, (focused, _) in NOSES.items()
    }
    return to_exchanger.folder, from_runs


def read_monitors(run: Run, instrument: CSPECNoseComparison) -> dict[str, sc.DataArray]:
    """Read the divergence and the wavelength map of the 1 × 1 cm monitors of one run.

    Parameters
    ----------
    run:
        The run from the guide exchanger.
    instrument:
        The instrument of the run, with the monitors.

    Returns
    -------
    :
        ``DIVERGENCE``, along ``vdiv`` and ``hdiv`` in deg, and ``WAVELENGTH``, along
        ``wavelength`` in Å, in n/s per bin, with the squares of the errors of McStas as variances.
    """
    limits = instrument.sample_divergence_monitor.bin_limits
    divergence = {  # in the order of the axes of options, hdiv then vdiv
        axis: sc.linspace(axis, start, stop, n_bins + 1, unit="deg")
        for axis, (start, stop, n_bins) in limits.items()
    }
    wavelength = monitor_bins(instrument.sample_lambda_monitor.bin_limits)
    maps = read_mcstas_maps(run, {DIVERGENCE: divergence, WAVELENGTH: wavelength})
    maps[DIVERGENCE] = maps[DIVERGENCE].transpose(["vdiv", "hdiv"]).copy()
    return maps


def reduce_runs(
    to_exchanger: str | Path | None = None, from_runs: dict[str, Path] | None = None
) -> tuple[sc.DataArray, dict[str, dict[str, sc.DataArray]], dict[str, sc.DataArray]]:
    """Reduce the runs of :func:`simulate`, without running McStas.

    The sub-pulses are those of the run to the guide exchanger, at ``mc_monitor``: the same for
    both ends. The neutrons of each run are reduced to the powder patterns of
    :func:`.powder_patterns`, from every pixel, as :mod:`.diagnostics.cspec.powder_diffraction`.

    Parameters
    ----------
    to_exchanger, from_runs:
        The run to the guide exchanger and the run of each of ``NOSES``. If ``None``,
        ``TO_EXCHANGER`` and :func:`from_exchanger`, in the runs folder of
        :meth:`.Workspace.find`.

    Returns
    -------
    :
        The sub-pulses of :func:`.sample_runs.subpulse_timing`; the monitors of
        :func:`read_monitors` of each of ``NOSES``; and its patterns.
    """
    workspace = Workspace.find(instrument=CSPEC.name)
    instrument = define_instrument()
    to_exchanger = Path(to_exchanger or workspace.run_folder(TO_EXCHANGER))
    from_runs = from_runs or {nose: workspace.run_folder(from_exchanger(nose)) for nose in NOSES}
    pulses = runs.subpulse_timing_of_run(to_exchanger, instrument)
    monitors, patterns = {}, {}
    for nose, folder in from_runs.items():
        monitors[nose] = read_monitors(Run.load(Path(folder)), instrument)
        binned = runs.read_detector(folder)
        pixels, angles = runs.pixel_solid_angle(binned), two_theta(binned)
        binned.bins.coords["two_theta"] = sc.bins_like(binned, angles)  # each neutron, its pixel's
        events = normalized_events(binned, pulses, pixels)
        patterns[nose] = powder_patterns(events, pulses, angles, pixels)
    return pulses, monitors, patterns


def _errorbar(ax: Axes, x: np.ndarray, data: sc.DataArray, label: str) -> None:
    """Draw the bins of a 1D map as points with their errors, joined."""
    ax.errorbar(
        x,
        data.values,
        yerr=np.sqrt(data.variances),
        fmt="o-",
        ms=1.5,
        lw=0.8,
        elinewidth=0.5,
        capsize=0,
        label=label,
    )


def plot_divergence(monitors: dict[str, dict[str, sc.DataArray]], title: str) -> Figure:
    """Draw the horizontal and the vertical divergence of both ends at the sample position.

    Each profile is the divergence map summed over the other way, in n/s per bin, with the
    errors of McStas; its legend gives the total on the 1 × 1 cm and the root mean square of the
    divergence, which, unlike a width at half maximum, a spike of the profile does not set.

    Parameters
    ----------
    monitors:
        The monitors of :func:`reduce_runs`, of each of ``NOSES``.
    title:
        The title of the figure.

    Returns
    -------
    :
        The figure.
    """
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5), layout="constrained", sharey=True)
    edges = next(iter(monitors.values()))[DIVERGENCE].coords
    bins = bins_title({"hdiv": edges["hdiv"], "vdiv": edges["vdiv"]})
    fig.suptitle(f"{title}\n{bins}")
    for ax, axis, summed, label in (
        (axes[0], "hdiv", "vdiv", "Horizontal divergence [deg]"),
        (axes[1], "vdiv", "hdiv", "Vertical divergence [deg]"),
    ):
        for nose, maps in monitors.items():
            profile = maps[DIVERGENCE].sum(summed)
            centers = sc.midpoints(profile.coords[axis]).values
            total = profile.sum()
            rms = float(np.sqrt(np.average(centers**2, weights=profile.values)))
            _errorbar(
                ax,
                centers,
                profile,
                f"{NOSES[nose][1]}: {total.value:.3g} n/s, rms {rms:.2f}°",
            )
        ax.set(xlabel=label, xlim=(-MAX_DIVERGENCE, MAX_DIVERGENCE))
        ax.set_ylim(bottom=0)
        ax.grid(True, alpha=0.4)
        ax.legend()
    axes[0].set_ylabel("Intensity [n/s per bin]")
    return fig


def window_gain(monitors: dict[str, dict[str, sc.DataArray]], pulses: sc.DataArray) -> sc.DataArray:
    """Return the gain of the nose on the 1 × 1 cm: the ratio of the flux of each sub-pulse.

    The flux of a sub-pulse is the wavelength spectrum summed over its window: from halfway to
    the sub-pulse before to halfway to the one after, the first and the last as wide on their
    outer side as on their inner one.

    Parameters
    ----------
    monitors:
        The monitors of :func:`reduce_runs`, of each of ``NOSES``.
    pulses:
        The sub-pulses, with their ``incident_wavelength``.

    Returns
    -------
    :
        The focused over the unfocused flux, with its variances, along ``subpulse``, with the
        ``incident_wavelength`` of each.
    """
    wavelengths = pulses.coords["incident_wavelength"].to(unit="Å").values
    middles = (wavelengths[1:] + wavelengths[:-1]) / 2
    edges = np.concatenate(
        [[2 * wavelengths[0] - middles[0]], middles, [2 * wavelengths[-1] - middles[-1]]]
    )
    flux = {}
    for nose, maps in monitors.items():
        spectrum = maps[WAVELENGTH]
        windows = sc.array(dims=["wavelength"], values=edges, unit="Å")
        summed = spectrum.rebin(wavelength=windows).rename_dims(wavelength="subpulse")
        flux[nose] = sc.DataArray(
            summed.data, coords={"incident_wavelength": pulses.coords["incident_wavelength"]}
        )
    return flux["focused"] / flux["unfocused"]


def _draw_gain(ax: Axes, gain: sc.DataArray, label: str, color: str) -> None:
    """Draw a gain of each sub-pulse at its wavelength, as points with their errors."""
    ax.errorbar(
        gain.coords["incident_wavelength"].to(unit="Å").values,
        gain.values,
        yerr=np.sqrt(gain.variances),
        fmt="o",
        capsize=2,
        color=color,
        label=label,
    )


def plot_wavelength(
    monitors: dict[str, dict[str, sc.DataArray]], gain: sc.DataArray, title: str
) -> Figure:
    """Draw the wavelength spectrum of both ends on the 1 × 1 cm, and the gain of the nose.

    Parameters
    ----------
    monitors:
        The monitors of :func:`reduce_runs`, of each of ``NOSES``.
    gain:
        The gain of :func:`window_gain`.
    title:
        The title of the figure.

    Returns
    -------
    :
        The figure: the spectra on top, the gain of each sub-pulse below.
    """
    fig, (top, bottom) = plt.subplots(
        2, 1, figsize=(12, 8), layout="constrained", sharex=True, height_ratios=(2, 1)
    )
    spectra = {nose: maps[WAVELENGTH] for nose, maps in monitors.items()}
    edges = spectra["unfocused"].coords["wavelength"]
    fig.suptitle(f"{title}\n{bins_title({'λ': edges})}")
    centers = sc.midpoints(edges).values
    for nose, spectrum in spectra.items():
        _errorbar(top, centers, spectrum, f"{NOSES[nose][1]}: {spectrum.sum().value:.3g} n/s")
    top.set(ylabel="Intensity [n/s per bin]")
    top.set_ylim(bottom=0)
    top.grid(True, alpha=0.4)
    top.legend()
    _draw_gain(bottom, gain, "focusing nose / unfocused guide, each sub-pulse", "C3")
    bottom.axhline(1, color="gray", lw=0.8, ls="--")
    bottom.set(xlabel="Wavelength [Å]", ylabel="Gain")
    bottom.set_ylim(bottom=0)
    bottom.grid(True, alpha=0.4)
    bottom.legend()
    return fig


def powder_gain(patterns: dict[str, sc.DataArray]) -> sc.DataArray:
    """Return the gain of the nose in the powder: the ratio of the scattering of each sub-pulse.

    The scattering of a sub-pulse is its pattern integrated over the |Q| its pixels see, past
    the direct beam, ``|Q| > DIRECT_BEAM_RADIUS``.

    Parameters
    ----------
    patterns:
        The patterns of :func:`reduce_runs`, of each of ``NOSES``.

    Returns
    -------
    :
        The focused over the unfocused scattering, with its variances, along ``subpulse``, with
        the ``incident_wavelength`` of each.
    """
    scattering = {}
    for nose, pattern in patterns.items():
        past = pattern[pattern.dims[1], DIRECT_BEAM_RADIUS * sc.Unit("1/Å") :]
        values = np.nan_to_num(past.values)
        variances = np.nan_to_num(past.variances)
        scattering[nose] = sc.DataArray(
            sc.array(dims=["subpulse"], values=values.sum(1), variances=variances.sum(1)),
            coords={"incident_wavelength": pattern.coords["incident_wavelength"]},
        )
    return scattering["focused"] / scattering["unfocused"]


def plot_patterns(
    patterns: dict[str, sc.DataArray],
    gain: sc.DataArray,
    flux_gain: sc.DataArray,
    title: str,
) -> Figure:
    """Draw the powder patterns of both ends, summed over the sub-pulses, and the gain of the nose.

    On top, the patterns of :func:`reduce_runs`, each the sum of those of its sub-pulses, where
    some sub-pulse sees the bin, per neutron of its sub-pulse at ``mc_monitor``. Below, the
    gain of :func:`powder_gain` of each sub-pulse at its wavelength, beside that of the flux on
    the 1 × 1 cm, of :func:`window_gain`.

    Parameters
    ----------
    patterns:
        The patterns of :func:`reduce_runs`, of each of ``NOSES``.
    gain:
        The gain of :func:`powder_gain`.
    flux_gain:
        The gain of :func:`window_gain`.
    title:
        The title of the figure.

    Returns
    -------
    :
        The figure.
    """
    fig, (top, bottom) = plt.subplots(
        2, 1, figsize=(14, 10), layout="constrained", height_ratios=(2, 1)
    )
    edges = patterns["unfocused"].coords["Q"]
    window = bin_edges("E/Ei", *DEFAULT_ENERGY_TRANSFER_RATIO)
    fig.suptitle(f"{title}\n{bins_title({'|Q|': edges, 'E/Ei': window})}")
    q = sc.midpoints(edges).values
    highest = 0.0
    for nose, pattern in patterns.items():
        seen = np.isfinite(pattern.values).any(axis=0)  # where some sub-pulse sees the bin
        seen_q = sc.array(dims=["Q"], values=seen)
        summed = sc.DataArray(
            sc.array(
                dims=["Q"],
                values=np.nan_to_num(pattern.values).sum(0),
                variances=np.nan_to_num(pattern.variances).sum(0),
                unit=pattern.unit,
            )
        )
        _errorbar(top, q[seen], summed[seen_q], NOSES[nose][1])
        highest = max(highest, float(summed.values[seen & (q > DIRECT_BEAM_RADIUS)].max()))
    top.set(
        xlim=(0, q[-1]),
        ylim=(0, 1.05 * highest),
        xlabel="|Q| [1/Å]",
        ylabel=f"Intensity [{patterns['unfocused'].unit} per neutron at the mc_monitor]",
        title="Summed over the sub-pulses",
    )
    top.grid(True, alpha=0.3)
    top.legend()

    _draw_gain(bottom, flux_gain, "flux on the 1 × 1 cm", "C0")
    _draw_gain(bottom, gain, "Al2O3 powder, past the direct beam", "C3")
    bottom.axhline(1, color="gray", lw=0.8, ls="--")
    wavelengths = gain.coords["incident_wavelength"].to(unit="Å").values
    bottom.set(
        xlim=(wavelengths.min() - 0.2, wavelengths.max() + 0.2),
        xlabel="Wavelength [Å]",
        ylabel="Gain, focusing nose / unfocused guide",
        title="Each sub-pulse",
    )
    bottom.set_ylim(bottom=0)
    bottom.grid(True, alpha=0.4)
    bottom.legend()
    return fig


def analyze(
    out: Path | None = None,
    to_exchanger: str | Path | None = None,
    from_runs: dict[str, Path] | None = None,
) -> list[Path]:
    """Reduce the runs of :func:`simulate`, print the gains and save the figures.

    It runs no McStas, so it can run again on the same runs; :func:`main` runs them first. The
    figures are ``cspec_nose_comparison_divergence.png``, of :func:`plot_divergence`,
    ``cspec_nose_comparison_wavelength.png``, of :func:`plot_wavelength`, and
    ``cspec_nose_comparison_q.png``, of :func:`plot_patterns`.

    Parameters
    ----------
    out:
        Folder of the figures. If ``None``, ``cspec_nose_comparison`` in the results folder of
        :meth:`.Workspace.find`.
    to_exchanger, from_runs:
        As :func:`reduce_runs`.

    Returns
    -------
    :
        The paths of the divergence, the wavelength and the powder figure.
    """
    pulses, monitors, patterns = reduce_runs(to_exchanger, from_runs)
    gain = powder_gain(patterns)
    flux_gain = window_gain(monitors, pulses)
    totals = {nose: maps[WAVELENGTH].sum().value for nose, maps in monitors.items()}
    print(
        f"on 1 × 1 cm: unfocused {totals['unfocused']:.4g} n/s, focused {totals['focused']:.4g}"
        f" n/s, gain {totals['focused'] / totals['unfocused']:.3f}"
    )
    for wavelength, flux, flux_var, powder, powder_var in zip(
        pulses.coords["incident_wavelength"].to(unit="Å").values,
        flux_gain.values,
        flux_gain.variances,
        gain.values,
        gain.variances,
        strict=True,
    ):
        print(
            f"λi = {wavelength:.3f} Å: gain on 1 × 1 cm {flux:.3f} ± {np.sqrt(flux_var):.3f},"
            f" in the powder {powder:.3f} ± {np.sqrt(powder_var):.3f}"
        )

    conditions = define_instrument().running_conditions()
    folder = cli.output_folder(out, NAME, CSPEC.name)
    divergence = plot_divergence(
        monitors, f"CSPEC divergence at the sample position, 1 × 1 cm\n{conditions}"
    )
    wavelength = plot_wavelength(
        monitors,
        flux_gain,
        f"CSPEC wavelength spectrum at the sample position, 1 × 1 cm\n{conditions}",
    )
    n = pulses.sizes["subpulse"]
    powder = plot_patterns(
        patterns,
        gain,
        flux_gain,
        f"CSPEC, Al2O3 powder: I(|Q|) of {n} sub-pulses, unfocused guide and focusing nose\n"
        f"{conditions}",
    )
    return [
        cli.save_figure(divergence, folder / f"{NAME}_divergence.png"),
        cli.save_figure(wavelength, folder / f"{NAME}_wavelength.png"),
        cli.save_figure(powder, folder / f"{NAME}_q.png"),
    ]


def main(out: Path | None = None, ncount: float = 1e9, seed: int = 1) -> list[Path]:
    """Run McStas with :func:`simulate`, then reduce and draw it with :func:`analyze`.

    Parameters
    ----------
    out:
        Folder of the figures, as :func:`analyze`.
    ncount, seed:
        As :func:`simulate`.

    Returns
    -------
    :
        The paths of the figures, as :func:`analyze`.
    """
    to_exchanger, from_runs = simulate(ncount=ncount, seed=seed)
    return analyze(out, to_exchanger, from_runs)


if __name__ == "__main__":
    analyze(out=cli.parse_out(__doc__))  # McStas runs only with main
