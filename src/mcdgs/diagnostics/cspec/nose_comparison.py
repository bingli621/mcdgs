"""The unfocused guide and the focusing nose of CSPEC compared: the beam on the sample, and a powder.

The guide exchanger of CSPEC holds either the unfocused guide W03-10-01, with ``focused`` 0, or
the focusing nose, with ``focused`` 1. Everything before it is the same, so McStas runs in three
parts with :class:`.Simulation`: once from the source to ``arm_guide_exchanger``, at the start of
the guide exchanger, which dumps the beam there into a beam file, then from that beam to the
detector panels with each end: open, with the slit, and with the slit and a vanadium sample.

:class:`CSPECNoseComparison` is :class:`.CSPEC` with the Al2O3 powder of :func:`.al2o3` on
``sample_pos``, with two monitors of ``WINDOW_WIDTH`` by ``WINDOW_HEIGHT``, 1 × 1 cm, at the
sample position, before the powder:

- ``sample_divergence_monitor``, the horizontal and the vertical divergence, ``hdiv`` and
  ``vdiv``, within ± ``MAX_DIVERGENCE``, in bins of ``DIVERGENCE_RESOLUTION``;
- ``sample_lambda_monitor``, the wavelength, over the band of ``lambda0``;

and ``sample_xy_monitor``, of :func:`.sample_xy_monitor`, ``XY_WIDTH`` by ``XY_HEIGHT``, wider than
the beam of either end, which maps where the neutrons cross the sample position in x and y, in
bins of ``XY_RESOLUTION``. The four monitors of :func:`subpulse_monitors` map x, y, ``hdiv``
and ``vdiv`` against the wavelength, x and y on the same ``XY_WIDTH`` by ``XY_HEIGHT``, the
divergence on the 1 × 1 cm, so each sub-pulse can be told apart. All leave the neutrons
unchanged. Their control parameters are those of :class:`.CSPEC`; ``focused`` is set by each run
from the beam file.

With ``slit``, it has ``guide_exit_slit``, ``SLIT_WIDTH`` by ``SLIT_HEIGHT``, 10 × 10 mm, at the
end of the guide exchanger, ``NOSE_LENGTH`` after ``arm_guide_exchanger``, past the end of
either guide, and its powder is as wide as the slit and as high: 10 mm across and 10 mm high.
Without it, the powder is that of :mod:`.diagnostics.cspec.powder_diffraction`, 20 mm across.

The beam at the sample position is that of the runs without the slit:
:func:`plot_divergence` draws the divergence of both ends, each way, summed over the other, and
:func:`plot_wavelength` the wavelength spectrum of both on the 1 × 1 cm, with the gain of the
nose, the ratio of the two, of each sub-pulse; :func:`plot_xy` draws the x and y map of both,
on one color scale, and their profiles along x and along y. :func:`plot_subpulses` draws the
profiles in x, y and the divergence each way of every sub-pulse, of :func:`subpulse_profiles`, a
row for each, open and with the slit.

The powder is that of the runs with the slit, reduced as in
:mod:`.diagnostics.cspec.powder_diffraction`, per neutron of each sub-pulse at ``mc_monitor``, before the guide exchanger: the same for both ends, so the
patterns of the two compare as they are. :func:`plot_patterns` draws the patterns of both, one
panel for each sub-pulse, on a linear and on a log scale; :func:`plot_gains` the gain of the nose in the powder,
the ratio of the intensity past the direct beam, of every sub-pulse, beside that on the 1 × 1 cm
with the slit; and :func:`plot_xy` the beam at the sample position with the slit.

With the slit, the vanadium of :func:`.vanadium`, as large as the powder, in its place, gives the
elastic resolution of both ends, reduced as in
:mod:`.diagnostics.cspec.elastic_resolution_incoherent_short` by :func:`reduce_vanadium`:
:func:`plot_elastic_lines` draws the elastic line of both, one panel for each sub-pulse, and
:func:`plot_resolution` their FWHM and the gain of the nose against Ei.

All of this is at ``LAMBDA0``, 3 Å, the default of :class:`.Params`. To see whether the nose
still gains at longer wavelengths without widening the elastic line, :func:`simulate` also runs
at each of ``LONG_LAMBDA0S``, 5, 8 and 10 Å, into folders named with :func:`wavelength_suffix`,
and :func:`analyze_wavelengths` draws at each the beam at the sample position without and with
the slit, of :func:`plot_xy`, and the elastic lines, of :func:`plot_elastic_lines` and
:func:`plot_resolution`, binned in E as ``ELASTIC_BINNING`` gives, then
:func:`plot_wavelength_scan`, the gains and the widening of every sub-pulse of all four.

:func:`main` is :func:`simulate` at every wavelength, which runs McStas, then :func:`analyze`
and :func:`analyze_wavelengths`, which reduce and draw. Run it to do both::

    pixi run python -c "from mcdgs.diagnostics.cspec.nose_comparison import main; main()"

:func:`simulate_from_exchanger` runs only the two ends again, open or with the slit, from the
beam file of an earlier :func:`simulate`, such as after a change after the guide exchanger.

Running the module only reduces the runs again, without McStas, with :func:`analyze` and
:func:`analyze_wavelengths`::

    pixi run python -m mcdgs.diagnostics.cspec.nose_comparison

With ``--simulate``, it runs :func:`main` instead, McStas first.
"""

from dataclasses import replace
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import scipp as sc
from matplotlib.axes import Axes
from matplotlib.figure import Figure

from mcdgs.core import bins_from_limits
from mcdgs.core.components import Arm, Monitor_nD, PowderN, Slit
from mcdgs.diagnostics import cli
from mcdgs.diagnostics.cspec import sample_runs as runs
from mcdgs.diagnostics.diffraction import DIRECT_BEAM_RADIUS
from mcdgs.diagnostics.elastic_resolution import (
    ENERGY_STEP,
    energy_spectra,
    fit_elastic_lines,
    gaussian,
    lines_table,
    two_theta,
    with_error,
)
from mcdgs.diagnostics.neutrons_on_sample import (
    full_width_at_half_maximum,
    read_xy_map,
    sample_xy_monitor,
)
from mcdgs.diagnostics.powder_diffraction import powder_patterns
from mcdgs.instruments.cspec.detectors import detector_panels
from mcdgs.instruments.cspec.guides.exchanger import NOSE_LENGTH
from mcdgs.instruments.cspec.model import CSPEC, DEFAULT_PARAMS, Params
from mcdgs.instruments.cspec.monitors import SAMPLE_MONITOR_LAMBDA_RESOLUTION
from mcdgs.instruments.cspec.sources import wavelength_band
from mcdgs.mcstas import Run, Simulation, read_mcstas_maps
from mcdgs.reduction.binning import bin_edges, bins_title, monitor_bins
from mcdgs.reduction.inelastic import DEFAULT_ENERGY_TRANSFER_RATIO, normalized_events
from mcdgs.samples import al2o3
from mcdgs.samples import vanadium as vanadium_cylinder

NAME = "cspec_nose_comparison"
SAMPLE_SPLIT = 10  # McStas SPLIT on the powder: each neutron reaching it is repeated this often
LAMBDA0 = 3.0  # Å, the central wavelength of the whole comparison: that of Params
# Å, the longer central wavelengths, each compared on the beam at the sample position, open and
# with the slit, and on the elastic line of vanadium
LONG_LAMBDA0S = (5.0, 8.0, 10.0)
# by central wavelength, in meV: the bin width in E of the elastic lines, a few percent of their
# FWHM, and the |E| up to which the fit keeps the bins, or None for all of them. The lines narrow
# as Ei falls, as in elastic_resolution_incoherent_long; at long wavelengths the elastic neutrons
# of a sub-pulse too weak to be found fall in the window of the last one, away from E = 0
ELASTIC_BINNING: dict[float, tuple[float, float | None]] = {
    3.0: (ENERGY_STEP, None),
    5.0: (0.01, 1.2),
    8.0: (0.001, 0.5),
    10.0: (0.0005, 0.3),
}
# each end of the guide exchanger: its value of focused, and the label of its figures
NOSES = {"unfocused": (0, "unfocused guide W03-10-01"), "focused": (1, "focusing nose")}
WINDOW_WIDTH = 0.01  # m, of the monitors at the sample position: 1 cm
WINDOW_HEIGHT = 0.01  # m, 1 cm
MAX_DIVERGENCE = 3.0  # deg, either way, of the divergence monitor
DIVERGENCE_RESOLUTION = 0.05  # deg, the width of a divergence bin
DIVERGENCE = "sample_divergence_monitor"
WAVELENGTH = "sample_lambda_monitor"
XY_WIDTH = 0.08  # m, of the x and y monitor: wider than the beam of either end, 40 × 60 mm
XY_HEIGHT = 0.08  # m
XY_RESOLUTION = 0.001  # m, the width of a bin of x and of y, 1 mm
POSITION = "sample_xy_monitor"
# the monitors of each sub-pulse: by the variable of McStas each maps against the wavelength, the
# name of its component, and the label of its axis
SUBPULSE_MONITORS = {
    "x": ("sample_x_lambda_monitor", "x [mm], horizontal"),
    "y": ("sample_y_lambda_monitor", "y [mm], up"),
    "hdiv": ("sample_hdiv_lambda_monitor", "Horizontal divergence [deg]"),
    "vdiv": ("sample_vdiv_lambda_monitor", "Vertical divergence [deg]"),
}
SLIT_WIDTH = 0.01  # m, of the slit at the end of the guide, and the diameter of its powder
SLIT_HEIGHT = 0.01  # m, of the slit, and the height of its powder
LINE_HALF_RANGE = 4.0  # each elastic line is drawn this many of its widest FWHM either side of 0


def wavelength_suffix(lambda0: float = LAMBDA0) -> str:
    """Return what the names of the runs and the files of ``lambda0`` add: none for ``LAMBDA0``.

    Examples
    --------
    >>> wavelength_suffix(), wavelength_suffix(8.0)
    ('', '_8A')
    """
    return "" if lambda0 == LAMBDA0 else f"_{lambda0:g}A"


def to_exchanger(lambda0: float = LAMBDA0) -> str:
    """Return the run folder name of the run from the source to ``arm_guide_exchanger``.

    Examples
    --------
    >>> to_exchanger(), to_exchanger(8.0)
    ('cspec_nose_comparison_run_to_exchanger', 'cspec_nose_comparison_8A_run_to_exchanger')
    """
    return f"{NAME}{wavelength_suffix(lambda0)}_run_to_exchanger"


def from_exchanger(
    nose: str, slit: bool = False, vanadium: bool = False, lambda0: float = LAMBDA0
) -> str:
    """Return the run folder name of the run from the guide exchanger with one of ``NOSES``.

    With ``slit``, that of the run with the slit at the end of the guide; with ``vanadium``, that
    of the run with the vanadium in place of the powder; at ``lambda0``.

    Examples
    --------
    >>> from_exchanger("focused", slit=True, vanadium=True, lambda0=8.0)
    'cspec_nose_comparison_8A_run_from_exchanger_focused_slit_vanadium'
    """
    return (
        f"{NAME}{wavelength_suffix(lambda0)}_run_from_exchanger_{nose}"
        + ("_slit" if slit else "")
        + ("_vanadium" if vanadium else "")
    )


def guide_exit_slit() -> Slit:
    """Create the slit at the end of the guide exchanger, ``SLIT_WIDTH`` by ``SLIT_HEIGHT``.

    Returns
    -------
    :
        A new slit, ``NOSE_LENGTH`` after ``arm_guide_exchanger``, on its axis: past the end of
        the unfocused guide, 0.75 m long, and at that of the focusing nose.
    """
    return Slit(
        xwidth=SLIT_WIDTH,
        yheight=SLIT_HEIGHT,
        at=[0, 0, NOSE_LENGTH],
        relative="arm_guide_exchanger",
    )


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


def subpulse_monitors(lambda_limits: tuple[float, float]) -> dict[str, Monitor_nD]:
    """Create the monitors of each sub-pulse at the sample position: x, y and the divergence.

    Each maps one variable against the wavelength, in bins of
    ``SAMPLE_MONITOR_LAMBDA_RESOLUTION``, so that the sub-pulses, apart in wavelength, can be
    summed apart. x and y are mapped on ``XY_WIDTH`` by ``XY_HEIGHT``, in bins of
    ``XY_RESOLUTION``, as :func:`.sample_xy_monitor`; ``hdiv`` and ``vdiv`` on ``WINDOW_WIDTH`` by
    ``WINDOW_HEIGHT``, within ± ``MAX_DIVERGENCE`` in bins of ``DIVERGENCE_RESOLUTION``, as
    :func:`sample_divergence_monitor`.

    Parameters
    ----------
    lambda_limits:
        The wavelengths to cover, in Å.

    Returns
    -------
    :
        A new monitor at ``sample_pos`` for each of ``SUBPULSE_MONITORS``, by its name, that
        leaves the neutrons unchanged.
    """
    l_start, l_stop, l_bins = bins_from_limits(lambda_limits, SAMPLE_MONITOR_LAMBDA_RESOLUTION)
    x_bins = bins_from_limits((-XY_WIDTH / 2, XY_WIDTH / 2), XY_RESOLUTION)
    y_bins = bins_from_limits((-XY_HEIGHT / 2, XY_HEIGHT / 2), XY_RESOLUTION)
    divergence_bins = bins_from_limits((-MAX_DIVERGENCE, MAX_DIVERGENCE), DIVERGENCE_RESOLUTION)
    axes = {  # by variable: its bins, and the width and the height of the monitor
        "x": (x_bins, XY_WIDTH, XY_HEIGHT),
        "y": (y_bins, XY_WIDTH, XY_HEIGHT),
        "hdiv": (divergence_bins, WINDOW_WIDTH, WINDOW_HEIGHT),
        "vdiv": (divergence_bins, WINDOW_WIDTH, WINDOW_HEIGHT),
    }
    monitors = {}
    for variable, ((start, stop, n_bins), width, height) in axes.items():
        name = SUBPULSE_MONITORS[variable][0]
        monitors[name] = Monitor_nD(
            xwidth=width,
            yheight=height,
            restore_neutron=1,
            options=(  # the variable then the wavelength: one 2D map
                f"{variable} limits=[{start} {stop}] bins={n_bins} "
                f"lambda limits=[{l_start} {l_stop}] bins={l_bins}"
            ),
            filename=name,
            relative="sample_pos",
        )
    return monitors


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
    if (exchanger.at_relative, exchanger.rotated_relative) != (
        sample.at_relative,
        sample.rotated_relative,
    ) or list(exchanger.rotated) != list(sample.rotated):
        raise ValueError("sample_pos is not turned as arm_guide_exchanger, in the same frame")
    x_angle, y_angle, z_angle = exchanger.rotated
    if x_angle or z_angle:
        raise ValueError("arm_guide_exchanger turns about more than y")
    offset = np.subtract(sample.at, exchanger.at)  # in the frame both hang off
    a = np.radians(y_angle)
    rotation = np.array([[np.cos(a), 0, np.sin(a)], [0, 1, 0], [-np.sin(a), 0, np.cos(a)]])
    return Arm(at=(rotation.T @ offset).tolist(), relative="arm_guide_exchanger")


# --8<-- [start:instrument]
class CSPECNoseComparison(CSPEC):
    """CSPEC with an Al2O3 powder, and a divergence, a wavelength and x and y monitors before it.

    ``sample_pos`` hangs off ``arm_guide_exchanger``, as :func:`sample_pos_after_exchanger`, so
    the beam can be cut there. The monitors are :func:`sample_divergence_monitor` and
    :func:`sample_lambda_monitor`, of 1 × 1 cm, :func:`.sample_xy_monitor`, of ``XY_WIDTH``
    by ``XY_HEIGHT``, and those of :func:`subpulse_monitors`, at ``sample_pos``, between the
    sample monitor and the powder.

    With ``slit``, :func:`guide_exit_slit` is at the end of the guide, and the powder is as wide
    and as high as the slit. With ``vanadium``, the sample is the vanadium cylinder of
    :func:`.vanadium` in place of the powder, as wide and as high as the powder, scattering once
    into the window of :func:`.sample_runs.detector_window`, as for the elastic resolution.

    Parameters
    ----------
    params:
        Control parameters.
    slit:
        True puts the slit at the end of the guide, and makes the powder its size.
    vanadium:
        True puts the vanadium cylinder in place of the powder.
    """

    name = "cspec_nose_comparison"  # the McStas instrument name

    def __init__(
        self,
        params: Params = DEFAULT_PARAMS,
        slit: bool = False,
        vanadium: bool = False,
    ) -> None:
        super().__init__(
            sample=al2o3(
                name="sample", d_phi=runs.detector_window()["focus_ah"], split=SAMPLE_SPLIT
            ),
            params=params,
        )
        self.mc_monitor = runs.timing_monitor(params)  # in its place, with finer time bins
        # in the same place, but hanging off the guide exchanger, where the beam is cut
        self.sample_pos = sample_pos_after_exchanger(self.arm_guide_exchanger, self.sample_pos)
        # the monitors go before the powder: the powder and the panels are set again after them
        after = {name: getattr(self, name) for name in ("sample", *detector_panels())}
        for name in after:
            delattr(self, name)
        band = wavelength_band(self.params.lambda0)
        self.sample_divergence_monitor = sample_divergence_monitor()
        self.sample_lambda_monitor = sample_lambda_monitor(band)
        self.sample_xy_monitor = sample_xy_monitor(XY_WIDTH, XY_HEIGHT, XY_RESOLUTION)
        self.add_components(subpulse_monitors(band))
        self.add_components(after)
        if slit:
            powder = self.sample
            if not isinstance(powder, PowderN):
                raise TypeError("the sample is not a PowderN powder")
            self.sample = replace(powder, radius=SLIT_WIDTH / 2, yheight=SLIT_HEIGHT)
            # the slit goes after the guide: what follows it is set again after it
            names = list(self.components)
            downstream = names[names.index("nose_horizontal") + 1 :]
            after = {name: getattr(self, name) for name in downstream}
            for name in after:
                delattr(self, name)
            self.guide_exit_slit = guide_exit_slit()
            self.add_components(after)
        if vanadium:  # in the place of the powder, of its size
            powder = self.sample
            if not isinstance(powder, PowderN):
                raise TypeError("the sample is not a PowderN powder")
            self.sample = vanadium_cylinder(
                name="sample",
                relative="sample_pos",  # as CSPEC places the sample it is given
                order=1,
                radius=powder.radius,
                yheight=powder.yheight,
                **runs.detector_window(),
            )


def define_instrument(
    slit: bool = False, vanadium: bool = False, lambda0: float = LAMBDA0
) -> CSPECNoseComparison:
    """Return the instrument of this diagnostic: :class:`CSPECNoseComparison` at its defaults.

    Parameters
    ----------
    slit, vanadium:
        As :class:`CSPECNoseComparison`.
    lambda0:
        The central wavelength, in Å: the choppers are phased to it, and the source simulates
        its band.
    """
    params = Params(lambda0=lambda0, source_masked=True)  # each run sets focused
    return CSPECNoseComparison(params=params, slit=slit, vanadium=vanadium)


# --8<-- [end:instrument]


def simulate(
    ncount: float = 1e9, seed: int = 1, lambda0: float = LAMBDA0
) -> tuple[Path, dict[str, Path], dict[str, Path], dict[str, Path]]:
    """Run :class:`CSPECNoseComparison` in McStas, split at ``arm_guide_exchanger``.

    The first part runs from the source to ``arm_guide_exchanger`` into :func:`to_exchanger`, with
    ``mc_monitor`` and the beam file, only if that folder does not hold the same beam already
    (:meth:`.Simulation.same_beam`); then, from that beam, each of ``NOSES`` runs to the
    detector panels, open and with the slit, and with the slit and the vanadium, as
    :func:`simulate_from_exchanger`, all in the runs folder of :meth:`.Workspace.find`. Each of
    those replaces the folder of an earlier run.

    Parameters
    ----------
    ncount:
        Number of McStas rays of the first part, from the masked source. The others run every
        neutron of the beam file.
    seed:
        Seed of the random numbers of the first part; the others take ``seed + 1``.
    lambda0:
        The central wavelength, as :func:`define_instrument`.

    Returns
    -------
    :
        The folder of the first part, and those of the runs of ``NOSES``: open, with the slit, and
        with the slit and the vanadium.
    """
    instrument = define_instrument(lambda0=lambda0)
    sim = Simulation(instrument)
    arm = instrument.arm_guide_exchanger
    beam = sim.run_to_arm(
        arm, folder_name=to_exchanger(lambda0), ncount=ncount, seed=seed, reuse=True
    )
    open_runs = simulate_from_exchanger(seed=seed + 1, lambda0=lambda0)
    slit_runs = simulate_from_exchanger(seed=seed + 1, slit=True, lambda0=lambda0)
    vanadium_runs = simulate_from_exchanger(
        seed=seed + 1, slit=True, vanadium=True, lambda0=lambda0
    )
    return beam.folder, open_runs, slit_runs, vanadium_runs


def simulate_from_exchanger(
    seed: int = 2, slit: bool = False, vanadium: bool = False, lambda0: float = LAMBDA0
) -> dict[str, Path]:
    """Run :class:`CSPECNoseComparison` from the beam file of :func:`to_exchanger`, with each end.

    Each of ``NOSES`` runs from ``arm_guide_exchanger`` through the sample to the detector
    panels, into :func:`from_exchanger`, in the runs folder of :meth:`.Workspace.find`, replacing
    the folder of an earlier run. The run to the guide exchanger of :func:`simulate` must be
    there: the slit is after the cut, so both instruments share its beam.

    Parameters
    ----------
    seed:
        Seed of the random numbers of both runs: by default that :func:`simulate` gives them.
    slit:
        True runs the instrument with the slit at the end of the guide, and its powder.
    vanadium:
        True runs it with the vanadium in place of the powder.
    lambda0:
        The central wavelength, as :func:`define_instrument`.

    Returns
    -------
    :
        The folder of the run of each of ``NOSES``.
    """
    instrument = define_instrument(slit=slit, vanadium=vanadium, lambda0=lambda0)
    sim = Simulation(instrument)
    return {
        nose: sim.run_from_arm(
            instrument.arm_guide_exchanger,
            folder_name=from_exchanger(nose, slit=slit, vanadium=vanadium, lambda0=lambda0),
            beam_run=to_exchanger(lambda0),
            seed=seed,
            focused=focused,
        ).folder
        for nose, (focused, _) in NOSES.items()
    }


def read_monitors(run: Run, instrument: CSPECNoseComparison) -> dict[str, sc.DataArray]:
    """Read the divergence, the wavelength and the x and y map of the monitors of one run.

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
        ``wavelength`` in Å, of 1 × 1 cm, ``POSITION``, along ``y`` and ``x`` in m, as
        :func:`.read_xy_map`, and the maps of :func:`subpulse_monitors`, by the name of each,
        along ``wavelength`` and ``x`` or ``y`` in m, or ``hdiv`` or ``vdiv`` in deg, in n/s per
        bin, with the squares of the errors of McStas as variances.
    """
    limits = instrument.sample_divergence_monitor.bin_limits
    divergence = {  # in the order of the axes of options, hdiv then vdiv
        axis: sc.linspace(axis, start, stop, n_bins + 1, unit="deg")
        for axis, (start, stop, n_bins) in limits.items()
    }
    wavelength = monitor_bins(instrument.sample_lambda_monitor.bin_limits)
    bins = {DIVERGENCE: divergence, WAVELENGTH: wavelength}
    for variable, (name, _) in SUBPULSE_MONITORS.items():
        (start, stop, n_bins), lambdas = getattr(instrument, name).bin_limits.values()
        unit = "m" if variable in ("x", "y") else "deg"
        bins[name] = {  # in the order of the axes of options, the variable then lambda
            variable: sc.linspace(variable, start, stop, n_bins + 1, unit=unit),
            **monitor_bins({"lambda": lambdas}),
        }
    maps = read_mcstas_maps(run, bins)
    maps[DIVERGENCE] = maps[DIVERGENCE].transpose(["vdiv", "hdiv"]).copy()
    maps[POSITION] = read_xy_map(instrument.sample_xy_monitor, run)
    return maps


def run_folders(
    slit: bool = False, vanadium: bool = False, lambda0: float = LAMBDA0
) -> dict[str, Path]:
    """Return the folders of the runs of ``NOSES`` from the guide exchanger, as :func:`simulate`.

    Parameters
    ----------
    slit:
        True gives those with the slit at the end of the guide.
    vanadium:
        True gives those with the vanadium.
    lambda0:
        The central wavelength, as :func:`define_instrument`.

    Returns
    -------
    :
        The folder of the run of each of ``NOSES``, in the runs folder of :meth:`.Workspace.find`.

    Raises
    ------
    OutdatedRunError
        If a run simulated something else than its instrument is now.
    """
    sim = Simulation(define_instrument(slit=slit, vanadium=vanadium, lambda0=lambda0))
    return {
        nose: sim.current_run(
            from_exchanger(nose, slit=slit, vanadium=vanadium, lambda0=lambda0), focused=focused
        ).folder
        for nose, (focused, _) in NOSES.items()
    }


def subpulses(beam: str | Path | None = None, lambda0: float = LAMBDA0) -> sc.DataArray:
    """Find the sub-pulses of the run to the guide exchanger, at ``mc_monitor``.

    They are the same for every run from the guide exchanger, with either end, open or with the
    slit.

    Parameters
    ----------
    beam:
        The run to the guide exchanger. If ``None``, that of :func:`to_exchanger`, in the runs
        folder of :meth:`.Workspace.find`.
    lambda0:
        The central wavelength, as :func:`define_instrument`.

    Returns
    -------
    :
        The sub-pulses of :func:`.sample_runs.subpulse_timing`.
    """
    instrument = define_instrument(lambda0=lambda0)
    if beam is None:
        beam = Simulation(instrument).current_run(to_exchanger(lambda0)).folder
    return runs.subpulse_timing_of_run(beam, instrument)


def read_runs(
    from_runs: dict[str, Path], slit: bool = False, lambda0: float = LAMBDA0
) -> dict[str, dict[str, sc.DataArray]]:
    """Read the monitors of the runs of ``NOSES``, as :func:`read_monitors`, without McStas.

    Parameters
    ----------
    from_runs:
        The folder of the run of each of ``NOSES``.
    slit:
        Whether the runs had the slit at the end of the guide.
    lambda0:
        The central wavelength of the runs, as :func:`define_instrument`.

    Returns
    -------
    :
        The monitors of each of ``NOSES``.
    """
    instrument = define_instrument(slit=slit, lambda0=lambda0)
    return {
        nose: read_monitors(Run.load(Path(folder)), instrument)
        for nose, folder in from_runs.items()
    }


def reduce_powder(from_runs: dict[str, Path], pulses: sc.DataArray) -> dict[str, sc.DataArray]:
    """Reduce the neutrons of the runs of ``NOSES`` to their powder patterns, without McStas.

    The neutrons of each run are reduced to the patterns of :func:`.powder_patterns`, from every
    pixel, as :mod:`.diagnostics.cspec.powder_diffraction`, per neutron of each sub-pulse at
    ``mc_monitor``, before the guide exchanger.

    Parameters
    ----------
    from_runs:
        The folder of the run of each of ``NOSES``.
    pulses:
        The sub-pulses of :func:`subpulses`.

    Returns
    -------
    :
        The patterns of each of ``NOSES``.
    """
    patterns = {}
    for nose, folder in from_runs.items():
        binned = runs.read_detector(folder)
        pixels, angles = runs.pixel_solid_angle(binned), two_theta(binned)
        binned.bins.coords["two_theta"] = sc.bins_like(binned, angles)  # each neutron, its pixel's
        events = normalized_events(binned, pulses, pixels)
        patterns[nose] = powder_patterns(events, pulses, angles, pixels)
    return patterns


def reduce_vanadium(
    from_runs: dict[str, Path], pulses: sc.DataArray, lambda0: float = LAMBDA0
) -> tuple[dict[str, sc.DataArray], dict[str, sc.Dataset]]:
    """Reduce the neutrons of the vanadium runs of ``NOSES`` to their elastic lines, without McStas.

    As :mod:`.diagnostics.cspec.elastic_resolution_incoherent_short`: :func:`.normalized_events`,
    from every pixel, then :func:`.energy_spectra`, the intensity in the energy transfer of each
    sub-pulse per neutron at ``mc_monitor``, per steradian and per meV, and
    :func:`.fit_elastic_lines`, a Gaussian fit of the elastic line of each, against Ef. Both are
    binned in E, and the fit kept near E = 0, as ``ELASTIC_BINNING`` gives for ``lambda0``.

    Parameters
    ----------
    from_runs:
        The folder of the vanadium run of each of ``NOSES``.
    pulses:
        The sub-pulses of :func:`subpulses`.
    lambda0:
        The central wavelength of the runs, a key of ``ELASTIC_BINNING``.

    Returns
    -------
    :
        The spectra and the fits of each of ``NOSES``.
    """
    step, fit_range = ELASTIC_BINNING[lambda0]
    spectra, lines = {}, {}
    for nose, folder in from_runs.items():
        binned = runs.read_detector(folder)
        pixels = runs.pixel_solid_angle(binned)
        events = normalized_events(binned, pulses, pixels)
        spectra[nose] = energy_spectra(events, pulses, pixels.sum(), step=step)
        if fit_range is None:
            lines[nose] = fit_elastic_lines(spectra[nose])
        else:
            limit = sc.scalar(fit_range, unit="meV")
            lines[nose] = fit_elastic_lines(spectra[nose]["energy_transfer", -limit:limit])
    return spectra, lines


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
        The monitors of :func:`read_runs`, of each of ``NOSES``.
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


def plot_xy(monitors: dict[str, dict[str, sc.DataArray]], title: str) -> Figure:
    """Draw where the neutrons of both ends cross the sample position, in x and y.

    On top, the x and y map of each, in n/s per bin, on one color scale, with the 1 × 1 cm of the
    other monitors drawn on it; below, the profiles of both, the maps summed over y, against x,
    and over x, against y, with the errors of McStas, and in the legend the total and the full
    width at half maximum.

    Parameters
    ----------
    monitors:
        The monitors of :func:`read_runs`, of each of ``NOSES``.
    title:
        The title of the figure.

    Returns
    -------
    :
        The figure.
    """
    maps = {nose: m[POSITION] for nose, m in monitors.items()}
    fig = plt.figure(figsize=(14, 12), layout="constrained")
    first = next(iter(maps.values()))
    fig.suptitle(f"{title}\n{bins_title({'x': first.coords['x'], 'y': first.coords['y']})}")
    axes = fig.subplot_mosaic([list(NOSES), ["x", "y"]], height_ratios=(3, 2))
    highest = max(float(m.values.max()) for m in maps.values())
    half_width, half_height = WINDOW_WIDTH / 2 * 1e3, WINDOW_HEIGHT / 2 * 1e3  # mm
    for nose, xy_map in maps.items():
        ax = axes[nose]
        mesh = ax.pcolormesh(
            xy_map.coords["x"].to(unit="mm").values,
            xy_map.coords["y"].to(unit="mm").values,
            xy_map.values,
            cmap="turbo",
            vmin=0,
            vmax=highest,
        )
        ax.add_patch(
            plt.Rectangle(
                (-half_width, -half_height),
                2 * half_width,
                2 * half_height,
                fill=False,
                edgecolor="white",
                lw=1,
            )
        )
        ax.set(
            title=f"{NOSES[nose][1]}: {xy_map.sum().value:.3g} n/s",
            xlabel="x [mm], horizontal",
            ylabel="y [mm], up",
            aspect="equal",
        )
    fig.colorbar(mesh, ax=[axes[nose] for nose in NOSES], label="Intensity [n/s per bin]")
    for axis, summed in (("x", "y"), ("y", "x")):
        ax = axes[axis]
        for nose, xy_map in maps.items():
            profile = xy_map.sum(summed)
            centers = sc.midpoints(profile.coords[axis]).to(unit="mm").values
            fwhm = full_width_at_half_maximum(centers, profile.values)
            _errorbar(ax, centers, profile, f"{NOSES[nose][1]}: FWHM {fwhm:.1f} mm")
        ax.set(
            title=f"Summed over {summed}",
            xlabel=f"{axis} [mm]",
            ylabel="Intensity [n/s per bin]",
        )
        ax.set_ylim(bottom=0)
        ax.grid(True, alpha=0.4)
        ax.legend()
    return fig


def plot_subpulses(profiles: dict[str, dict[str, sc.DataArray]], title: str) -> Figure:
    """Draw the profiles of each sub-pulse of both ends at the sample position, a row for each.

    The columns are x and y, on ``XY_WIDTH`` by ``XY_HEIGHT``, and the horizontal and the
    vertical divergence, on the 1 × 1 cm, of :func:`subpulse_profiles`, each in n/s per bin, with
    the errors of McStas. Each panel goes from 0 to just above its highest bin; the panels of a
    column share their axis.

    Parameters
    ----------
    profiles:
        The profiles of :func:`subpulse_profiles`, of each of ``NOSES``.
    title:
        The title of the figure.

    Returns
    -------
    :
        The figure.
    """
    first = profiles["unfocused"]
    n = first["x"].sizes["subpulse"]
    columns = list(SUBPULSE_MONITORS)
    fig, axes = plt.subplots(
        n,
        len(columns),
        figsize=(5 * len(columns), 2.4 * n),
        layout="constrained",
        sharex="col",
        squeeze=False,
    )
    edges = {
        variable: first[variable].coords[variable].to(unit="mm")
        if variable in ("x", "y")
        else first[variable].coords[variable]
        for variable in columns
    }
    windows = (
        f"x and y on {XY_WIDTH * 1e3:g} × {XY_HEIGHT * 1e3:g} mm,"
        f" divergence on {WINDOW_WIDTH * 1e2:g} × {WINDOW_HEIGHT * 1e2:g} cm"
    )
    fig.suptitle(f"{title}\n{windows}\n{bins_title(edges)}")
    wavelengths = first["x"].coords["incident_wavelength"].to(unit="Å").values
    energies = first["x"].coords["incident_energy"].to(unit="meV").values
    for column, variable in enumerate(columns):
        centers = sc.midpoints(edges[variable]).values
        for s in range(n):
            ax = axes[s, column]
            highest = 0.0
            for nose, by_variable in profiles.items():
                profile = by_variable[variable]["subpulse", s]
                _errorbar(ax, centers, profile, NOSES[nose][1])
                highest = max(highest, float(profile.values.max()))
            ax.set_ylim(0, 1.05 * highest if highest > 0 else 1)
            ax.grid(True, alpha=0.3)
            if column == 0:
                ax.set_ylabel(
                    f"{s}: λi = {wavelengths[s]:.3f} Å\nEi = {energies[s]:.2f} meV\nI [n/s per bin]"
                )
        axes[0, column].set_title(SUBPULSE_MONITORS[variable][1])
        axes[-1, column].set_xlabel(SUBPULSE_MONITORS[variable][1])
        axes[-1, column].set_xlim(centers[0], centers[-1])
    axes[0, 0].legend(fontsize="small")
    return fig


def subpulse_windows(pulses: sc.DataArray) -> sc.Variable:
    """Return the edges of the wavelength window of each sub-pulse.

    The window of a sub-pulse runs from halfway to the sub-pulse before to halfway to the one
    after, the first and the last as wide on their outer side as on their inner one.

    Parameters
    ----------
    pulses:
        The sub-pulses, with their ``incident_wavelength``.

    Returns
    -------
    :
        One more edge than sub-pulses, along ``wavelength``, in Å.
    """
    wavelengths = pulses.coords["incident_wavelength"].to(unit="Å").values
    middles = (wavelengths[1:] + wavelengths[:-1]) / 2
    edges = np.concatenate(
        [[2 * wavelengths[0] - middles[0]], middles, [2 * wavelengths[-1] - middles[-1]]]
    )
    return sc.array(dims=["wavelength"], values=edges, unit="Å")


def subpulse_profiles(
    monitors: dict[str, dict[str, sc.DataArray]], pulses: sc.DataArray
) -> dict[str, dict[str, sc.DataArray]]:
    """Split the maps of :func:`subpulse_monitors` of both ends into their sub-pulses.

    Each map is summed over the wavelength window of each sub-pulse, of :func:`subpulse_windows`.

    Parameters
    ----------
    monitors:
        The monitors of :func:`read_runs`, of each of ``NOSES``.
    pulses:
        The sub-pulses, with their ``incident_wavelength`` and ``incident_energy``.

    Returns
    -------
    :
        Of each of ``NOSES``, by the variable of ``SUBPULSE_MONITORS``: the intensity in n/s per
        bin, along ``subpulse`` and the variable, with the ``incident_wavelength`` and the
        ``incident_energy`` of each sub-pulse.
    """
    windows = subpulse_windows(pulses)
    coords = {name: pulses.coords[name] for name in ("incident_wavelength", "incident_energy")}
    return {
        nose: {
            variable: maps[name]
            .rebin(wavelength=windows)
            .rename_dims(wavelength="subpulse")
            .drop_coords("wavelength")
            .assign_coords(coords)
            .transpose(["subpulse", variable])
            .copy()
            for variable, (name, _) in SUBPULSE_MONITORS.items()
        }
        for nose, maps in monitors.items()
    }


def window_gain(monitors: dict[str, dict[str, sc.DataArray]], pulses: sc.DataArray) -> sc.DataArray:
    """Return the gain of the nose on the 1 × 1 cm: the ratio of the flux of each sub-pulse.

    The flux of a sub-pulse is the wavelength spectrum summed over its window, of
    :func:`subpulse_windows`.

    Parameters
    ----------
    monitors:
        The monitors of :func:`read_runs`, of each of ``NOSES``.
    pulses:
        The sub-pulses, with their ``incident_wavelength``.

    Returns
    -------
    :
        The focused over the unfocused flux, with its variances, along ``subpulse``, with the
        ``incident_wavelength`` of each.
    """
    windows = subpulse_windows(pulses)
    flux = {}
    for nose, maps in monitors.items():
        spectrum = maps[WAVELENGTH]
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
        The monitors of :func:`read_runs`, of each of ``NOSES``.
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
        The patterns of :func:`reduce_powder`, of each of ``NOSES``.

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


def plot_patterns(patterns: dict[str, sc.DataArray], title: str, log: bool = False) -> Figure:
    """Draw the powder patterns of both ends, one panel for each sub-pulse.

    Each panel has the pattern of each end of :func:`reduce_powder` where the pixels of the
    sub-pulse see the bin, per neutron of the sub-pulse at ``mc_monitor``, with its errors, from
    the direct beam, ``|Q| > DIRECT_BEAM_RADIUS``, on. The panels share their |Q| axis. On a
    linear scale, each panel goes from 0 to just above its highest bin; on a log scale, the
    panels share the intensity axis, of the bins above 0 alone, from a third of the weakest
    percent of the bins of all panels.

    Parameters
    ----------
    patterns:
        The patterns of :func:`reduce_powder`, of each of ``NOSES``.
    title:
        The title of the figure.
    log:
        True draws the intensity on a log scale.

    Returns
    -------
    :
        The figure.
    """
    first = patterns["unfocused"]
    n = first.sizes["subpulse"]
    columns = 4
    rows = -(-n // columns)  # enough rows for every sub-pulse
    fig, axes = plt.subplots(
        rows,
        columns,
        figsize=(5 * columns, 3.6 * rows),
        layout="constrained",
        sharex=True,
        sharey=log,  # on a linear scale, each sub-pulse fills its own panel
        squeeze=False,
    )
    edges = first.coords["Q"]
    window = bin_edges("E/Ei", *DEFAULT_ENERGY_TRANSFER_RATIO)
    fig.suptitle(f"{title}\n{bins_title({'|Q|': edges, 'E/Ei': window})}")
    q = sc.midpoints(edges).values
    past_beam = q > DIRECT_BEAM_RADIUS
    wavelengths = first.coords["incident_wavelength"].to(unit="Å").values
    energies = first.coords["incident_energy"].to(unit="meV").values
    shown = np.concatenate(
        [p.values[:, past_beam][p.values[:, past_beam] > 0] for p in patterns.values()]
    )
    for s, ax in enumerate(axes.flat):
        if s >= n:
            ax.set_visible(False)
            continue
        for nose, pattern in patterns.items():
            values, variances = pattern.values[s], pattern.variances[s]
            drawn = past_beam & np.isfinite(values) & (values > 0 if log else True)
            ax.errorbar(
                q[drawn],
                values[drawn],
                yerr=np.sqrt(variances[drawn]),
                fmt="o-",
                ms=1,
                lw=0.6,
                elinewidth=0.4,
                capsize=0,
                label=NOSES[nose][1],
            )
        ax.set(
            yscale="log" if log else "linear",
            title=f"{s}: λi = {wavelengths[s]:.3f} Å, Ei = {energies[s]:.2f} meV",
        )
        if not log:
            highest = max(
                float(np.nanmax(pattern.values[s][past_beam])) for pattern in patterns.values()
            )
            ax.set_ylim(0, 1.05 * highest)
        ax.grid(True, alpha=0.3)
    if log:  # from the weakest percent of the bins, so that a nearly empty bin does not set it
        axes.flat[0].set_ylim(np.percentile(shown, 1) / 3, 2 * shown.max())
    axes.flat[0].set_xlim(DIRECT_BEAM_RADIUS, q[-1])
    axes.flat[0].legend(fontsize="small")
    for ax in axes[-1]:
        ax.set_xlabel("|Q| [1/Å]")
    for ax in axes[:, 0]:
        ax.set_ylabel(f"I [{first.unit} per neutron at mc_monitor]")
    for ax in axes.flat[n - columns : n]:  # the last of each column, above a hidden one
        ax.xaxis.set_tick_params(labelbottom=True)
        ax.set_xlabel("|Q| [1/Å]")
    return fig


def plot_gains(gain: sc.DataArray, flux_gain: sc.DataArray, title: str) -> Figure:
    """Draw the gain of the nose in the powder and on the 1 × 1 cm, of each sub-pulse.

    Parameters
    ----------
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
    fig, ax = plt.subplots(figsize=(12, 5), layout="constrained")
    fig.suptitle(title)
    _draw_gain(ax, flux_gain, "flux on the 1 × 1 cm", "C0")
    _draw_gain(ax, gain, "Al2O3 powder, past the direct beam", "C3")
    ax.axhline(1, color="gray", lw=0.8, ls="--")
    ax.set(xlabel="Wavelength [Å]", ylabel="Gain, focusing nose / unfocused guide")
    ax.set_ylim(bottom=0)
    ax.grid(True, alpha=0.4)
    ax.legend()
    return fig


def plot_elastic_lines(
    spectra: dict[str, sc.DataArray], lines: dict[str, sc.Dataset], title: str
) -> Figure:
    """Draw the elastic line of both ends from vanadium, one panel for each sub-pulse.

    Each panel has the spectrum of each end of :func:`reduce_vanadium`, against the energy
    transfer E, each bin as a point with its error, and its Gaussian of :func:`.fit_elastic_lines`
    as a dashed line, within ``LINE_HALF_RANGE`` of the widest FWHM of the two either side of 0,
    on a linear scale from 0 to just above its highest bin.

    Parameters
    ----------
    spectra, lines:
        The spectra and the fits of :func:`reduce_vanadium`, of each of ``NOSES``.
    title:
        The title of the figure.

    Returns
    -------
    :
        The figure.
    """
    first = spectra["unfocused"]
    n = first.sizes["subpulse"]
    columns = 4
    rows = -(-n // columns)  # enough rows for every sub-pulse
    fig, axes = plt.subplots(
        rows, columns, figsize=(5 * columns, 3.6 * rows), layout="constrained", squeeze=False
    )
    edges = first.coords["energy_transfer"].to(unit="meV")
    fig.suptitle(f"{title}\n{bins_title({'E': edges})}")
    transfer = sc.midpoints(edges).values
    energies = first.coords["incident_energy"].to(unit="meV").values
    wavelengths = first.coords["incident_wavelength"].to(unit="Å").values
    for s, ax in enumerate(axes.flat):
        if s >= n:
            ax.set_visible(False)
            continue
        widths = [float(lines[nose]["fwhm"].values[s]) for nose in NOSES]
        fitted = [width for width in widths if np.isfinite(width)]
        half = LINE_HALF_RANGE * max(fitted) if fitted else 1.0
        shown = np.abs(transfer) <= half
        highest = 0.0
        for color, (nose, spectrum) in zip(("C0", "C1"), spectra.items(), strict=True):
            values, variances = spectrum.values[s], spectrum.variances[s]
            fit = lines[nose]
            fwhm, error = fit["fwhm"].values[s], np.sqrt(fit["fwhm"].variances[s])
            ax.errorbar(
                transfer[shown],
                values[shown],
                yerr=np.sqrt(variances[shown]),
                fmt="o-",
                ms=1.5,
                lw=0.6,
                elinewidth=0.4,
                capsize=0,
                color=color,
                label=f"{NOSES[nose][1]}: FWHM {with_error(fwhm, error)}",
            )
            if np.isfinite(fwhm):
                e = np.linspace(-half, half, 400)
                params = (fit["height"].values[s], fit["center"].values[s], fit["sigma"].values[s])
                ax.plot(e, gaussian(energies[s] - e, *params), "--", color=color, lw=0.8)
            highest = max(highest, float(values[shown].max()))
        ax.set(
            xlim=(-half, half),
            ylim=(0, 1.05 * highest),
            xlabel="E [meV]",
            title=f"{s}: λi = {wavelengths[s]:.3f} Å, Ei = {energies[s]:.2f} meV",
        )
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize="x-small", loc="upper left")
    for ax in axes[:, 0]:
        ax.set_ylabel(f"I [{first.unit} per neutron at mc_monitor]")
    return fig


def plot_resolution(lines: dict[str, sc.Dataset], title: str) -> Figure:
    """Draw the FWHM of the elastic line of both ends, and the gain of the nose, against Ei.

    Three panels on one Ei axis: the FWHM of :func:`.fit_elastic_lines`, the FWHM as a fraction
    of Ei, both with the error of the fit, and the gain of the nose, the ratio of the
    ``intensity`` of the two, the spectrum summed over E, with its error.

    Parameters
    ----------
    lines:
        The fits of :func:`reduce_vanadium`, of each of ``NOSES``.
    title:
        The title of the figure.

    Returns
    -------
    :
        The figure.
    """
    fig, (absolute, relative, gain_panel) = plt.subplots(
        1, 3, figsize=(20, 5.5), sharex=True, layout="constrained"
    )
    fig.suptitle(title)
    for color, (nose, fit) in zip(("C0", "C1"), lines.items(), strict=True):
        ei = fit.coords["incident_energy"].to(unit="meV").values
        fwhm, error = fit["fwhm"].values, np.sqrt(fit["fwhm"].variances)
        style = {"fmt": "o", "ms": 6, "capsize": 3, "color": color, "label": NOSES[nose][1]}
        absolute.errorbar(ei, fwhm, yerr=error, **style)
        relative.errorbar(ei, 100 * fwhm / ei, yerr=100 * error / ei, **style)
    gain = lines["focused"]["intensity"] / lines["unfocused"]["intensity"]
    gain_panel.errorbar(
        lines["focused"].coords["incident_energy"].to(unit="meV").values,
        gain.values,
        yerr=np.sqrt(gain.variances),
        fmt="o",
        ms=6,
        capsize=3,
        color="C3",
        label="focusing nose / unfocused guide",
    )
    gain_panel.axhline(1, color="gray", lw=0.8, ls="--")
    absolute.set(ylabel="FWHM [meV]", title="The width of the elastic line")
    relative.set(ylabel="FWHM / Ei [%]", title="As a fraction of Ei")
    gain_panel.set(ylabel="Gain", title="The intensity of the elastic line")
    for ax in (absolute, relative, gain_panel):
        ax.set(xlabel="Ei [meV]")
        ax.set_ylim(bottom=0)
        ax.grid(True, alpha=0.3)
        ax.legend()
    return fig


def _print_gains(
    monitors: dict[str, dict[str, sc.DataArray]],
    pulses: sc.DataArray,
    flux_gain: sc.DataArray,
    gain: sc.DataArray | None,
    label: str,
) -> None:
    """Print the flux of both ends on the 1 × 1 cm, and the gains of each sub-pulse."""
    totals = {nose: maps[WAVELENGTH].sum().value for nose, maps in monitors.items()}
    print(
        f"{label}, on 1 × 1 cm: unfocused {totals['unfocused']:.4g} n/s, focused"
        f" {totals['focused']:.4g} n/s, gain {totals['focused'] / totals['unfocused']:.3f}"
    )
    wavelengths = pulses.coords["incident_wavelength"].to(unit="Å").values
    for s, wavelength in enumerate(wavelengths):
        line = (
            f"  λi = {wavelength:.3f} Å: gain on 1 × 1 cm {flux_gain.values[s]:.3f}"
            f" ± {np.sqrt(flux_gain.variances[s]):.3f}"
        )
        if gain is not None:
            line += f", in the powder {gain.values[s]:.3f} ± {np.sqrt(gain.variances[s]):.3f}"
        print(line)


def analyze(
    out: Path | None = None,
    beam: str | Path | None = None,
    open_runs: dict[str, Path] | None = None,
    slit_runs: dict[str, Path] | None = None,
    vanadium_runs: dict[str, Path] | None = None,
) -> list[Path]:
    """Reduce the runs of :func:`simulate`, print the gains and save the figures.

    It runs no McStas, so it can run again on the same runs; :func:`main` runs them first. From
    the runs without the slit: ``cspec_nose_comparison_divergence.png``, of
    :func:`plot_divergence`, ``cspec_nose_comparison_wavelength.png``, of
    :func:`plot_wavelength`, ``cspec_nose_comparison_xy.png``, of :func:`plot_xy`, and
    ``cspec_nose_comparison_subpulses.png``, of :func:`plot_subpulses`. From the runs with the
    slit: ``cspec_nose_comparison_q.png`` and ``cspec_nose_comparison_q_log.png``, of
    :func:`plot_patterns` on a linear and on a log scale, ``cspec_nose_comparison_gain.png``, of
    :func:`plot_gains`, ``cspec_nose_comparison_xy_slit.png``, of :func:`plot_xy`, and
    ``cspec_nose_comparison_subpulses_slit.png``, of :func:`plot_subpulses`. From the runs with the slit and
    the vanadium: ``cspec_nose_comparison_vanadium.png``, of :func:`plot_elastic_lines`,
    ``cspec_nose_comparison_resolution.png``, of :func:`plot_resolution`, and the tables of
    :func:`.lines_table` of both ends, ``cspec_nose_comparison_lines_unfocused.txt`` and
    ``cspec_nose_comparison_lines_focused.txt``.

    Parameters
    ----------
    out:
        Folder of the figures. If ``None``, ``cspec_nose_comparison`` in the results folder of
        :meth:`.Workspace.find`.
    beam:
        As :func:`subpulses`.
    open_runs, slit_runs, vanadium_runs:
        The folder of the run of each of ``NOSES``, without and with the slit, and with the slit
        and the vanadium. If ``None``, those of :func:`run_folders`.

    Returns
    -------
    :
        The paths of the divergence, the wavelength, the x and y, the sub-pulses, the powder on
        a linear and on a log scale, the gain, the x and y and the sub-pulses with the slit
        figure, then of the elastic lines, the resolution and the two tables of the lines.
    """
    pulses = subpulses(beam)
    open_monitors = read_runs(open_runs or run_folders())
    slit_runs = slit_runs or run_folders(slit=True)
    slit_monitors = read_runs(slit_runs, slit=True)
    patterns = reduce_powder(slit_runs, pulses)
    open_profiles = subpulse_profiles(open_monitors, pulses)
    slit_profiles = subpulse_profiles(slit_monitors, pulses)
    open_gain = window_gain(open_monitors, pulses)
    slit_gain = window_gain(slit_monitors, pulses)
    gain = powder_gain(patterns)
    spectra, lines = reduce_vanadium(vanadium_runs or run_folders(slit=True, vanadium=True), pulses)
    _print_gains(open_monitors, pulses, open_gain, None, "open")
    _print_gains(slit_monitors, pulses, slit_gain, gain, "with the 10 × 10 mm slit")

    conditions = define_instrument().running_conditions()
    slit = (
        f"{SLIT_WIDTH * 1e3:g} × {SLIT_HEIGHT * 1e3:g} mm slit at the end of the guide,"
        f" powder {SLIT_WIDTH * 1e3:g} mm across and {SLIT_HEIGHT * 1e3:g} mm high"
    )
    folder = cli.output_folder(out, NAME, CSPEC.name)
    divergence = plot_divergence(
        open_monitors, f"CSPEC divergence at the sample position, 1 × 1 cm\n{conditions}"
    )
    wavelength = plot_wavelength(
        open_monitors,
        open_gain,
        f"CSPEC wavelength spectrum at the sample position, 1 × 1 cm\n{conditions}",
    )
    position = plot_xy(open_monitors, f"CSPEC beam at the sample position\n{conditions}")
    n = pulses.sizes["subpulse"]
    subpulse_title = f"CSPEC beam at the sample position, each of {n} sub-pulses"
    by_subpulse = plot_subpulses(open_profiles, f"{subpulse_title}\n{conditions}")
    powder_title = (
        f"CSPEC, Al2O3 powder: I(|Q|) of each of {n} sub-pulses, unfocused guide and focusing"
        f" nose\n{slit}\n{conditions}"
    )
    powder = plot_patterns(patterns, powder_title)
    powder_log = plot_patterns(patterns, powder_title, log=True)
    gains = plot_gains(
        gain,
        slit_gain,
        f"CSPEC: gain of the focusing nose over the unfocused guide, each sub-pulse\n{slit}\n"
        f"{conditions}",
    )
    vanadium = (
        f"{SLIT_WIDTH * 1e3:g} × {SLIT_HEIGHT * 1e3:g} mm slit at the end of the guide,"
        f" vanadium {SLIT_WIDTH * 1e3:g} mm across and {SLIT_HEIGHT * 1e3:g} mm high"
    )
    vanadium_lines = plot_elastic_lines(
        spectra,
        lines,
        f"CSPEC, vanadium: the elastic line of each of {n} sub-pulses, unfocused guide and"
        f" focusing nose\n{vanadium}\n{conditions}",
    )
    resolution = plot_resolution(
        lines,
        f"CSPEC, vanadium: the elastic resolution of each sub-pulse, unfocused guide and focusing"
        f" nose\n{vanadium}\n{conditions}",
    )
    tables = []
    for nose, fit in lines.items():
        table = lines_table(fit)
        print(f"{NOSES[nose][1]}:\n{table}", end="")
        tables.append(cli.save_text(table, folder / f"{NAME}_lines_{nose}.txt"))
    position_slit = plot_xy(
        slit_monitors, f"CSPEC beam at the sample position\n{slit}\n{conditions}"
    )
    by_subpulse_slit = plot_subpulses(slit_profiles, f"{subpulse_title}\n{slit}\n{conditions}")
    return [
        cli.save_figure(divergence, folder / f"{NAME}_divergence.png"),
        cli.save_figure(wavelength, folder / f"{NAME}_wavelength.png"),
        cli.save_figure(position, folder / f"{NAME}_xy.png"),
        cli.save_figure(by_subpulse, folder / f"{NAME}_subpulses.png"),
        cli.save_figure(powder, folder / f"{NAME}_q.png"),
        cli.save_figure(powder_log, folder / f"{NAME}_q_log.png"),
        cli.save_figure(gains, folder / f"{NAME}_gain.png"),
        cli.save_figure(position_slit, folder / f"{NAME}_xy_slit.png"),
        cli.save_figure(by_subpulse_slit, folder / f"{NAME}_subpulses_slit.png"),
        cli.save_figure(vanadium_lines, folder / f"{NAME}_vanadium.png"),
        cli.save_figure(resolution, folder / f"{NAME}_resolution.png"),
        *tables,
    ]


def plot_wavelength_scan(
    gains: dict[float, sc.DataArray], lines: dict[float, dict[str, sc.Dataset]], title: str
) -> Figure:
    """Draw the gain of the nose and the width of its elastic line against λi, every ``lambda0``.

    Three panels on one λi axis, a color for each ``lambda0``, each sub-pulse at its wavelength:
    the gain on the central 1 × 1 cm with the slit, of :func:`window_gain`; the gain in the
    elastic line of vanadium, the ratio of its ``intensity`` with the two ends; and the FWHM of
    the nose over that of the unfocused guide, of :func:`.fit_elastic_lines`. Each has its error;
    a ratio of 1, no gain and no widening, is drawn dashed.

    Parameters
    ----------
    gains:
        By ``lambda0``, the gain of :func:`window_gain` of the runs with the slit.
    lines:
        By ``lambda0``, the fits of :func:`reduce_vanadium`, of each of ``NOSES``.
    title:
        The title of the figure.

    Returns
    -------
    :
        The figure.
    """
    fig, (flux, intensity, width) = plt.subplots(
        1, 3, figsize=(20, 5.5), sharex=True, layout="constrained"
    )
    fig.suptitle(title)
    for color, lambda0 in zip(("C0", "C1", "C2", "C3"), gains, strict=False):
        style = {"fmt": "o", "ms": 5, "capsize": 2, "color": color, "label": f"λ0 = {lambda0:g} Å"}
        gain = gains[lambda0]
        flux.errorbar(
            gain.coords["incident_wavelength"].to(unit="Å").values,
            gain.values,
            yerr=np.sqrt(gain.variances),
            **style,
        )
        focused, unfocused = lines[lambda0]["focused"], lines[lambda0]["unfocused"]
        wavelengths = focused.coords["incident_wavelength"].to(unit="Å").values
        for ax, ratio in (
            (intensity, focused["intensity"] / unfocused["intensity"]),
            (width, focused["fwhm"] / unfocused["fwhm"]),
        ):
            ax.errorbar(wavelengths, ratio.values, yerr=np.sqrt(ratio.variances), **style)
    flux.set(ylabel="Gain", title="The flux on 1 × 1 cm, with the slit")
    intensity.set(ylabel="Gain", title="The intensity of the elastic line")
    width.set(ylabel="FWHM, nose / unfocused", title="The width of the elastic line")
    for ax in (flux, intensity, width):
        ax.axhline(1, color="gray", lw=0.8, ls="--")
        ax.set(xlabel="λi [Å]")
        ax.grid(True, alpha=0.3)
        ax.legend()
    flux.set_ylim(bottom=0)
    intensity.set_ylim(bottom=0)
    return fig


def analyze_wavelengths(out: Path | None = None) -> list[Path]:
    """Reduce the runs at each of ``LONG_LAMBDA0S``, and compare the gains at every wavelength.

    It runs no McStas. For each of ``LONG_LAMBDA0S``, from the runs of :func:`simulate` at it,
    named with :func:`wavelength_suffix`, such as ``cspec_nose_comparison_8A``: ``_xy.png`` and
    ``_xy_slit.png``, of :func:`plot_xy`, without and with the slit, ``_vanadium.png``, of
    :func:`plot_elastic_lines`, ``_resolution.png``, of :func:`plot_resolution`, and the tables of
    :func:`.lines_table` of both ends. Then, with ``LAMBDA0`` too,
    ``cspec_nose_comparison_wavelengths.png``, of :func:`plot_wavelength_scan`.

    Parameters
    ----------
    out:
        Folder of the files, as :func:`analyze`.

    Returns
    -------
    :
        The paths of the files of each of ``LONG_LAMBDA0S``, in that order, then that of the
        comparison of the wavelengths.
    """
    folder = cli.output_folder(out, NAME, CSPEC.name)
    slit = f"{SLIT_WIDTH * 1e3:g} × {SLIT_HEIGHT * 1e3:g} mm slit at the end of the guide"
    vanadium = f"{slit}, vanadium {SLIT_WIDTH * 1e3:g} mm across and {SLIT_HEIGHT * 1e3:g} mm high"
    files, gains, all_lines = [], {}, {}
    for lambda0 in (LAMBDA0, *LONG_LAMBDA0S):
        pulses = subpulses(lambda0=lambda0)
        slit_monitors = read_runs(
            run_folders(slit=True, lambda0=lambda0), slit=True, lambda0=lambda0
        )
        gains[lambda0] = window_gain(slit_monitors, pulses)
        spectra, lines = reduce_vanadium(
            run_folders(slit=True, vanadium=True, lambda0=lambda0), pulses, lambda0
        )
        all_lines[lambda0] = lines
        if lambda0 == LAMBDA0:  # its figures are those of analyze
            continue
        open_monitors = read_runs(run_folders(lambda0=lambda0), lambda0=lambda0)
        _print_gains(slit_monitors, pulses, gains[lambda0], None, f"λ0 = {lambda0:g} Å, slit")
        conditions = define_instrument(lambda0=lambda0).running_conditions()
        n = pulses.sizes["subpulse"]
        name = f"{NAME}{wavelength_suffix(lambda0)}"
        figures = {
            "xy": plot_xy(open_monitors, f"CSPEC beam at the sample position\n{conditions}"),
            "xy_slit": plot_xy(
                slit_monitors, f"CSPEC beam at the sample position\n{slit}\n{conditions}"
            ),
            "vanadium": plot_elastic_lines(
                spectra,
                lines,
                f"CSPEC, vanadium: the elastic line of each of {n} sub-pulses, unfocused guide"
                f" and focusing nose\n{vanadium}\n{conditions}",
            ),
            "resolution": plot_resolution(
                lines,
                f"CSPEC, vanadium: the elastic resolution of each sub-pulse, unfocused guide and"
                f" focusing nose\n{vanadium}\n{conditions}",
            ),
        }
        files += [
            cli.save_figure(fig, folder / f"{name}_{key}.png") for key, fig in figures.items()
        ]
        for nose, fit in lines.items():
            table = lines_table(fit)
            print(f"λ0 = {lambda0:g} Å, {NOSES[nose][1]}:\n{table}", end="")
            files.append(cli.save_text(table, folder / f"{name}_lines_{nose}.txt"))
    scan = plot_wavelength_scan(
        gains,
        all_lines,
        "CSPEC: gain of the focusing nose over the unfocused guide, and the width of its elastic"
        f" line, at each wavelength\n{vanadium}",
    )
    files.append(cli.save_figure(scan, folder / f"{NAME}_wavelengths.png"))
    return files


def main(out: Path | None = None, ncount: float = 1e9, seed: int = 1) -> list[Path]:
    """Run McStas with :func:`simulate` at every wavelength, then reduce and draw.

    :func:`simulate` runs at ``LAMBDA0``, then at each of ``LONG_LAMBDA0S``; :func:`analyze`
    reduces the first, and :func:`analyze_wavelengths` the others, and compares them all.

    Parameters
    ----------
    out:
        Folder of the figures, as :func:`analyze`.
    ncount, seed:
        As :func:`simulate`, at every wavelength.

    Returns
    -------
    :
        The paths of the files, of :func:`analyze` then of :func:`analyze_wavelengths`.
    """
    beam, open_runs, slit_runs, vanadium_runs = simulate(ncount=ncount, seed=seed)
    for lambda0 in LONG_LAMBDA0S:
        simulate(ncount=ncount, seed=seed, lambda0=lambda0)
    return [
        *analyze(out, beam, open_runs, slit_runs, vanadium_runs),
        *analyze_wavelengths(out),
    ]


if __name__ == "__main__":
    args = cli.parse_args(__doc__)
    if args.simulate:
        main(out=args.out)  # McStas, then the reduction
    else:
        analyze(out=args.out)  # the reduction of the runs already there, without McStas
        analyze_wavelengths(out=args.out)
