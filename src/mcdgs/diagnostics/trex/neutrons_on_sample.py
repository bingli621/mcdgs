"""The neutrons that reach the sample of T-Rex, from McStas and from tof.

:class:`TRexToSample` is :class:`.TRex` up to its sample monitor, with a map of x against y in the
same place, from McStas alone: tof has no x and y. tof has no guides either: it is scaled to McStas
at the source monitor, and by a transmission on top at the sample monitor, by default tuned so that
both have the same total there.

The choppers cut the beam into sub-pulses, a bin or two wide and about 4 ms apart.
:func:`subpulse_windows` gives each its arrival window at the banana detector, from the pre-sample
and beamstop monitors, as :mod:`.diagnostics.trex.diffraction` does with McStas.

Run it::

    pixi run python -m mcdgs.diagnostics.trex.neutrons_on_sample
"""

from pathlib import Path

import scipp as sc
import tof

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.neutrons_on_sample import (
    elastic_arrival,
    run_models,
    sample_xy_monitor,
    save_figures,
)
from mcdgs.instruments.trex.detectors import BANANA_RADIUS
from mcdgs.instruments.trex.model import CtrlParams, TRex
from mcdgs.instruments.trex.monitors import SAMPLE_MONITOR_HEIGHT, SAMPLE_MONITOR_WIDTH
from mcdgs.reduction.binning import monitor_bins
from mcdgs.reduction.inelastic import DEFAULT_ENERGY_TRANSFER_RATIO, arrival_window, time_at_sample
from mcdgs.reduction.patches import find_patches, subpulse_flight
from mcdgs.tof import read_tof_maps

MONITORS = ("pre_sample_monitor", "beamstop_monitor")  # give the incident energy, in beam order


# --8<-- [start:instrument]
class TRexToSample(TRex):
    """T-Rex from the source to the sample monitor, without a sample.

    The beamstop and the banana detector, after the sample, are left out. In their place is
    :func:`.sample_xy_monitor`, at ``sample_pos`` as the sample monitor.
    """

    name = "trex_to_sample"  # the McStas instrument name

    def __init__(self, ctrl_params: CtrlParams) -> None:
        super().__init__(ctrl_params=ctrl_params)
        # after the sample monitor
        self.remove_components("beamstop", "banana_detector")
        self.sample_xy_monitor = sample_xy_monitor(SAMPLE_MONITOR_WIDTH, SAMPLE_MONITOR_HEIGHT)


def define_instrument() -> TRexToSample:
    """Return the instrument of this diagnostic: :class:`TRexToSample` at its defaults."""
    ctrl_params = CtrlParams()  # the default control parameters
    return TRexToSample(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def subpulse_windows(
    instrument: TRex,
    tof_run: tof.Result,
    energy_transfer_ratio: tuple[float, float] = DEFAULT_ENERGY_TRANSFER_RATIO,
) -> sc.DataArray:
    """Give each sub-pulse of a tof run its arrival window at the banana detector.

    As :mod:`.diagnostics.trex.diffraction` does with McStas, from the sub-pulses at the pre-sample and
    beamstop monitors, in the first pulse.

    Parameters
    ----------
    instrument:
        The instrument of the run, with the monitors of ``MONITORS``.
    energy_transfer_ratio:
        The smallest and the largest ``E / Ei`` of the windows, as :func:`.arrival_window`.

    Returns
    -------
    :
        The sub-pulses along ``subpulse``, in tof neutrons at the pre-sample monitor, not n/s, with the
        coordinates of :func:`.subpulse_flight`; ``time_at_sample``; and ``earliest_arrival``,
        ``elastic_arrival`` and ``latest_arrival`` at the detector, in ms.
    """
    positions = {name: sc.vector(xyz, unit="m") for name, xyz in instrument.get_positions().items()}
    bins = {name: monitor_bins(getattr(instrument, name).bin_limits) for name in MONITORS}
    tof_maps = read_tof_maps(tof_run, bins)
    start, end = (find_patches(tof_maps[name].values, bins[name]) for name in MONITORS)
    pulses = subpulse_flight(start, positions[MONITORS[0]], end, positions[MONITORS[1]])
    pulses.unit = None  # tof neutrons, not n/s
    pulses.coords["time_at_sample"] = time_at_sample(
        pulses.coords["time_at_start"],
        positions[MONITORS[0]],
        positions["sample_pos"],
        pulses.coords["incident_energy"],
    )
    window = arrival_window(
        pulses.coords["time_at_sample"],
        sc.scalar(BANANA_RADIUS, unit="m"),
        pulses.coords["incident_energy"],
        energy_transfer_ratio=energy_transfer_ratio,
    )
    pulses.coords.update(window)
    # a neutron that flies through the sample without changing its speed
    pulses.coords["elastic_arrival"] = elastic_arrival(
        pulses.coords["time_at_sample"],
        pulses.coords["incident_wavelength"],
        sc.scalar(BANANA_RADIUS, unit="m"),
    )
    return pulses


def main(
    out: Path | None = None,
    ncount: float = 1e8,
    neutrons: int = 10_000_000,
    seed: int = 1,
    transmission: float | None = None,
) -> list[Path]:
    """Run both models of :class:`TRexToSample`, print the transmission and save the figures.

    The figures are ``trex_neutrons_on_sample.png``, on linear scales, and
    ``trex_neutrons_on_sample_log.png``, on log scales, from :func:`.plot_comparison`; and
    ``trex_neutrons_on_sample_patches.png``, the center of mass of each patch, from
    :func:`.plot_patches`. ``trex_neutrons_on_sample_windows.txt`` is the table of the arrival
    windows of tof, from :func:`.windows_table`. ``trex_neutrons_on_sample_xy.png`` is the x and y
    map of McStas at the sample position, from :func:`.plot_xy_map`.

    Parameters
    ----------
    out:
        Folder of the files; by default ``trex_neutrons_on_sample`` in the results folder.
    ncount:
        Number of McStas neutrons. Many: the guides and the choppers let through a small
        fraction of the beam.
    transmission:
        The factor on tof at the sample monitor, on top of the scale of the source monitor: the
        fraction of the beam the guides let through, which tof does not model. If ``None``,
        tuned so that tof has the total of McStas at the sample monitor.
    """
    instrument = define_instrument()
    name = "trex_neutrons_on_sample"
    models = run_models(instrument, name, ncount, neutrons, seed, transmission)
    return save_figures(
        models,
        subpulse_windows(instrument, models.tof_run),
        instrument.sample_xy_monitor,
        cli.output_folder(out, name, TRex.name),
        name,
        "T-Rex",
        instrument.running_conditions(),
    )


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
