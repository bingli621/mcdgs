"""The neutrons that reach the sample of LET, from McStas and from tof.

:class:`LETToSample` is :class:`.LET` up to the sample, without a sample, and without the
detector after it. Its control parameters are those of :class:`.LET`. It has two time and
wavelength monitors that LET does not: ``source_monitor``, at the entrance of the shutter, from
:func:`.source.shutter_monitor`, and ``sample_monitor``, at ``sample_pos`` after the monitors of
LET there (:func:`sample_monitor`). Where the neutrons cross the sample position is in
``sample_psd``, the position monitor of LET there: :func:`.read_xy_map` reads its map from the
McStas run and :func:`.plot_xy_map` draws it. tof has no x and y, so the map is that of McStas
alone.

tof has no guides: every neutron its choppers let through reaches the sample. As at the source,
its counts are scaled at ``source_monitor``, to the total of McStas there, where both see the
same beam. At ``sample_monitor``, a transmission on top of that scale stands for what the guides
take out of the beam. It is tuned so that both have the same total there. The transmission is
then that of the guides in McStas, and the shape in time and wavelength that of each model.

:func:`.plot_comparison` draws both models twice, with the points of the wavelength spectrum and
the time profile joined by lines: first all on linear scales, then all on log scales, the maps
``LOG_DECADES`` deep, so that the weak bins show too. :func:`.find_patches` finds the patches of
each model, the sub-pulses and any weak ones between them, and :func:`.plot_patches` draws the
center of mass of each in time and wavelength, with its width as error bars.

:func:`subpulse_windows` gives each sub-pulse of the tof run its arrival window at the banana
detector: its incident energy follows from its flight from the source, leaving it at
``pha_offset``, to ``sample_monitor``, at the sample, which also gives when it reaches the
sample. :func:`.arrival_window` gives when its neutrons reach the detector, and
:func:`.windows_table` lists them.

:func:`main` runs both models, reads the intensity of each on the bins of the monitors, scales
tof at the source monitor, tunes the transmission at the sample monitor and saves the figures.
Run the module to do it at the defaults, over the widest band, and over the band of
LET_vanad.instr, ``de`` = ``FILE_DE``, with one incident energy::

    pixi run python -m mcdgs.diagnostics.let.neutrons_on_sample
"""

from pathlib import Path
from typing import Any

import scipp as sc
import tof

from mcdgs.core.components import Monitor_nD
from mcdgs.core.components.monitors import monitor_time_limits, time_lambda_options
from mcdgs.diagnostics import cli, compare
from mcdgs.diagnostics.let.source import EMISSION_TIME, shutter_monitor
from mcdgs.diagnostics.neutrons_on_sample import (
    elastic_arrival,
    plot_patches,
    plot_xy_map,
    read_xy_map,
    windows_table,
)
from mcdgs.instruments.let.detectors import BANANA_RADIUS
from mcdgs.instruments.let.layout import L_SAMPLE
from mcdgs.instruments.let.model import DEFAULT_PARAMS, LET, TIME_PARAMS, Params
from mcdgs.instruments.let.sources import FILE_DE, wavelength_band
from mcdgs.mcstas import Simulation, read_mcstas_maps
from mcdgs.reduction.binning import monitor_bins
from mcdgs.reduction.incident_energy import incident_flight
from mcdgs.reduction.inelastic import DEFAULT_ENERGY_TRANSFER_RATIO, arrival_window
from mcdgs.reduction.patches import MIN_FRACTION, find_patches
from mcdgs.tof import build_tof, read_tof_maps

LOG_DECADES = 3  # the log color scale of the maps spans this many decades below the highest bin
MONITOR = "sample_monitor"  # gives the incident energy, and when the sub-pulses reach the sample
SAMPLE_MONITOR_SIZE = 0.1  # m, wide and high: wider than the beam, 20 mm by 40 mm at the snout
SAMPLE_TIME_RESOLUTION = 1e-5  # s, the width of a time bin, 10 µs
SAMPLE_LAMBDA_BINS = 400  # over the band of the source


def sample_monitor(ei: float, de: float | None) -> Monitor_nD:
    """Create the time and wavelength monitor at the sample position.

    Its wavelength axis is the band of the source in ``SAMPLE_LAMBDA_BINS`` bins; its time axis
    runs from the fastest neutron of the band, leaving at once, to the slowest, leaving
    ``EMISSION_TIME`` late, in bins of ``SAMPLE_TIME_RESOLUTION``.

    Parameters
    ----------
    ei:
        Incident energy, in meV.
    de:
        The source simulates ``ei / de`` to ``ei * de``, or with ``None`` the widest band.

    Returns
    -------
    :
        A new monitor, relative to ``sample_pos``, ``SAMPLE_MONITOR_SIZE`` wide and high.
    """
    band = wavelength_band(ei, de)
    time_limits = monitor_time_limits(L_SAMPLE, band, EMISSION_TIME)
    return Monitor_nD(
        xwidth=SAMPLE_MONITOR_SIZE,
        yheight=SAMPLE_MONITOR_SIZE,
        restore_neutron=1,
        options=time_lambda_options(
            L_SAMPLE,
            time_limits,
            band,
            (band[1] - band[0]) / SAMPLE_LAMBDA_BINS,
            SAMPLE_TIME_RESOLUTION,
        ),
        filename=MONITOR,
        relative="sample_pos",
    )


# --8<-- [start:instrument]
class LETToSample(LET):
    """LET from the source to the sample, without a sample, with two more monitors.

    The detector and the arm of LET_vanad.instr at the sample are left out. The time and
    wavelength monitors :func:`.source.shutter_monitor`, right after the source, and
    :func:`sample_monitor`, after the monitors of LET at ``sample_pos``, are added.

    Parameters
    ----------
    params:
        Control parameters.
    """

    name = "let_to_sample"  # the McStas instrument name

    source_monitor: Monitor_nD
    sample_monitor: Monitor_nD
    sample_psd: Monitor_nD  # of LET, set by name

    def __init__(self, params: Params = DEFAULT_PARAMS) -> None:
        super().__init__(params=params)
        # after the sample
        del self.detector_arm
        del self.banana_detector
        # the source monitor goes right after the source: set the rest again after it
        after_source = list(self.components.items())[2:]  # after origin and source
        for name, _ in after_source:
            delattr(self, name)
        self.source_monitor = shutter_monitor(self.params.ei, self.params.de)
        self.add_components(dict(after_source))
        self.sample_monitor = sample_monitor(self.params.ei, self.params.de)

    def update_params(self, **values: Any) -> None:
        """Change control parameters as :class:`.LET` does, and the two monitors with the band."""
        super().update_params(**values)
        if TIME_PARAMS & values.keys():
            self.source_monitor = shutter_monitor(self.params.ei, self.params.de)
            self.sample_monitor = sample_monitor(self.params.ei, self.params.de)


def define_instrument() -> LETToSample:
    """Return the instrument of this diagnostic: :class:`LETToSample` at its defaults."""
    params = Params()  # the default control parameters
    return LETToSample(params=params)


# --8<-- [end:instrument]


def subpulse_windows(
    instrument: LETToSample,
    tof_run: tof.Result,
    energy_transfer_ratio: tuple[float, float] = DEFAULT_ENERGY_TRANSFER_RATIO,
    min_fraction: float = MIN_FRACTION,
) -> sc.DataArray:
    """Give each sub-pulse of a tof run its arrival window at the banana detector.

    :func:`.find_patches` finds the sub-pulses at the sample monitor, the patches with at least
    ``min_fraction`` of the intensity of the strongest. :func:`.incident_flight` gives their
    incident energy from the flight from the source, every sub-pulse leaving it at
    ``pha_offset``, and :func:`.arrival_window` when their neutrons reach the detector,
    ``BANANA_RADIUS`` from the sample. The sample monitor is at the sample: the time of a
    sub-pulse there is when it reaches the sample.

    Parameters
    ----------
    instrument:
        The instrument of the run.
    tof_run:
        The tof run.
    energy_transfer_ratio:
        The smallest and the largest ``E / Ei`` of the windows, as :func:`.arrival_window`.
    min_fraction:
        The weakest patch that counts as a sub-pulse, as a fraction of the strongest.

    Returns
    -------
    :
        The sub-pulses along ``subpulse``, with the coordinates of :func:`.incident_flight`,
        ``Ltotal``, ``tof``, ``incident_wavelength`` and ``incident_energy``;
        ``time_at_sample``; and ``earliest_arrival``, ``elastic_arrival``, of a neutron that
        keeps its speed, and ``latest_arrival`` at the detector, in ms. The data are tof
        neutrons at the sample monitor, not n/s.
    """
    positions = instrument.positions()
    bins = {MONITOR: monitor_bins(instrument.sample_monitor.bin_limits)}
    tof_map = read_tof_maps(tof_run, bins)[MONITOR]
    subpulses = find_patches(tof_map.values, bins[MONITOR]).strongest(min_fraction)
    at_sample = sc.array(dims=["subpulse"], values=subpulses.time, unit="ms")
    flight = incident_flight(
        sc.vector(positions["source"], unit="m"),
        sc.scalar(instrument.params.pha_offset, unit="s").to(unit="ms"),
        sc.vector(positions["sample_pos"], unit="m"),
        at_sample,
    )
    pulses = sc.DataArray(
        sc.array(dims=["subpulse"], values=subpulses.intensity),  # tof neutrons, not n/s
        coords={"time_at_sample": at_sample, **flight},
    )
    L2 = sc.scalar(BANANA_RADIUS, unit="m")
    window = arrival_window(
        at_sample, L2, pulses.coords["incident_energy"], energy_transfer_ratio=energy_transfer_ratio
    )
    pulses.coords.update(window)
    # a neutron that flies through the sample without changing its speed
    pulses.coords["elastic_arrival"] = elastic_arrival(
        at_sample, pulses.coords["incident_wavelength"], L2
    )
    return pulses


def main(
    out: Path | None = None,
    ncount: float = 1e8,
    neutrons: int = 10_000_000,
    seed: int = 1,
    de: float | None = None,
    name: str = "let_neutrons_on_sample",
    draw_xy: bool = True,
) -> list[Path]:
    """Run both models of :class:`LETToSample`, print the transmission and save the figures.

    The figures are ``<name>.png``, on linear scales, and ``<name>_log.png``, on log scales, from
    :func:`.plot_comparison`; and ``<name>_patches.png``, the center of mass of each patch, from
    :func:`.plot_patches`. ``<name>_windows.txt`` is the table of the arrival windows of tof, from
    :func:`.windows_table`. ``<name>_xy.png`` is the x and y map of McStas at the sample
    position, from :func:`.plot_xy_map`.

    Parameters
    ----------
    out:
        Folder of the figures. If ``None``, ``let_neutrons_on_sample`` in the results folder of
        :meth:`.Workspace.find`.
    ncount:
        Number of McStas neutrons. Many: the guides and the choppers let through a small
        fraction of the beam.
    neutrons:
        Number of tof neutrons.
    seed:
        Seed of the random numbers of both models.
    de:
        The source simulates ``ei / de`` to ``ei * de``. If ``None``, the default of LET: the
        widest band.
    name:
        Name of the McStas run folder, and start of the file names.
    draw_xy:
        Draw the x and y map.

    Returns
    -------
    :
        The paths of the figures: linear, log, then the patches; of the table of the arrival
        windows; and of the x and y map, if drawn.
    """
    instrument = define_instrument()
    if de is not None:
        instrument.update_params(de=de)  # the choppers as they were

    # run McStas
    sim = Simulation(instrument)
    mcstas_run = sim.run(folder_name=name, ncount=ncount, seed=seed)

    # run tof, then read the monitors of both on the bins of the McStas maps: time, wavelength
    tof_model = build_tof(instrument, neutrons=neutrons, seed=seed)
    tof_run = tof_model.run()
    # tof's counts are scaled to the total of McStas at the source monitor, in n/s; at the
    # sample monitor, the same scale, and the transmission on top of it
    bins = {
        monitor: monitor_bins(getattr(instrument, monitor).bin_limits)
        for monitor in ("source_monitor", MONITOR)
    }
    mcstas_maps = read_mcstas_maps(mcstas_run, bins)
    tof_maps = read_tof_maps(tof_run, bins)
    mcstas_source, tof_source = mcstas_maps["source_monitor"], tof_maps["source_monitor"]
    scale = compare.rescale_tof_to_mcstas(tof_source, mcstas_source)
    at_source = compare.mcstas_vs_tof(
        "source_monitor", mcstas_source, tof_source, ncount, neutrons, scale
    )
    mcstas_sample, tof_sample = mcstas_maps[MONITOR], tof_maps[MONITOR]
    # the transmission that gives tof the total of McStas at the sample monitor
    transmission = compare.rescale_tof_to_mcstas(tof_sample, mcstas_sample) / scale
    comparison = compare.mcstas_vs_tof(
        MONITOR, mcstas_sample, tof_sample, ncount, neutrons, scale, transmission
    )

    # print the totals, and the scale and transmission of tof
    mcstas_total = comparison.first.values.sum()
    tof_counts = comparison.second.values.sum() / scale / transmission
    print(
        f"McStas total {mcstas_total:.4g} n/s, "
        f"{mcstas_total / at_source.first.values.sum():.4g} of that at the source; "
        f"tof {tof_counts:.0f} of {neutrons:,} neutrons, "
        f"{scale:.4g} n/s each, transmission {transmission:.4g}"
    )

    folder = cli.output_folder(out, "let_neutrons_on_sample")
    conditions = instrument.running_conditions()
    if de is not None:
        conditions = f"de = {de:g} · {conditions}"
    files = [
        cli.save_figure(
            compare.plot_comparison(
                comparison,
                f"LET flux at the sample monitor\n{conditions}",
                log_decades=log_decades,
                connect=True,
                log_y=log_y,
            ),
            folder / f"{name}{suffix}.png",
        )
        for suffix, log_decades, log_y in (("", None, False), ("_log", LOG_DECADES, True))
    ]

    windows = subpulse_windows(instrument, tof_run)
    fig = plot_patches(comparison, f"Center of mass of each patch\n{conditions}", windows=windows)
    files.append(cli.save_figure(fig, folder / f"{name}_patches.png"))

    table = windows_table(windows)
    print(table, end="")
    files.append(cli.save_text(table, folder / f"{name}_windows.txt"))

    if draw_xy:
        xy_map = read_xy_map(instrument.sample_psd, mcstas_run)
        fig = plot_xy_map(xy_map, f"LET beam at the sample position, McStas\n{conditions}")
        files.append(cli.save_figure(fig, folder / f"{name}_xy.png"))
    return files


if __name__ == "__main__":
    out_folder = cli.parse_out(__doc__)
    main(out=out_folder)
    # the band of LET_vanad.instr: one incident energy, ei
    main(out=out_folder, de=FILE_DE, name="let_neutrons_on_sample_de_1.1", draw_xy=False)
