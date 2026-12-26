"""The neutrons that reach the sample of CSPEC, from McStas and from tof.

:class:`CSPECToSample` is :class:`.CSPEC` up to its sample monitor, with a map of x against y in the
same place, from McStas alone: tof has no x and y. tof has no guides either: it is scaled to McStas
at the source monitor, and by a transmission on top at the sample monitor, by default tuned so that
both have the same total there.

The choppers cut the beam into sub-pulses, a bin or two wide and about 4.5 ms apart.
:func:`subpulse_windows` gives each its arrival window at the detector panels, with the incident
energy found as in :mod:`.diagnostics.cspec.incident_energy`, but at the sample monitor.

Run it::

    pixi run python -m mcdgs.diagnostics.cspec.neutrons_on_sample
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
from mcdgs.instruments.cspec.detectors import PANEL_DISTANCE, detector_panels
from mcdgs.instruments.cspec.model import CSPEC, CtrlParams
from mcdgs.instruments.cspec.monitors import SAMPLE_MONITOR_HEIGHT, SAMPLE_MONITOR_WIDTH
from mcdgs.reduction.binning import monitor_bins
from mcdgs.reduction.incident_energy import incident_flight
from mcdgs.reduction.inelastic import DEFAULT_ENERGY_TRANSFER_RATIO, arrival_window
from mcdgs.reduction.patches import MIN_FRACTION, find_patches
from mcdgs.tof import read_tof_maps

MONITOR = "sample_monitor"  # gives the incident energy, and when the sub-pulses reach the sample


# --8<-- [start:instrument]
class CSPECToSample(CSPEC):
    """CSPEC from the source to the sample monitor, without a sample.

    The detector panels, after the sample, are left out. In their place is
    :func:`.sample_xy_monitor`, at ``sample_pos`` as the sample monitor.
    """

    name = "cspec_to_sample"  # the McStas instrument name

    def __init__(self, ctrl_params: CtrlParams) -> None:
        super().__init__(ctrl_params=ctrl_params)
        # after the sample monitor
        for name in detector_panels():
            delattr(self, name)
        self.sample_xy_monitor = sample_xy_monitor(SAMPLE_MONITOR_WIDTH, SAMPLE_MONITOR_HEIGHT)


def define_instrument() -> CSPECToSample:
    """Return the instrument of this diagnostic: :class:`CSPECToSample` at its defaults."""
    ctrl_params = CtrlParams()  # the default control parameters
    return CSPECToSample(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def subpulse_windows(
    instrument: CSPEC,
    tof_run: tof.Result,
    energy_transfer_ratio: tuple[float, float] = DEFAULT_ENERGY_TRANSFER_RATIO,
    min_fraction: float = MIN_FRACTION,
) -> sc.DataArray:
    """Give each sub-pulse of a tof run its arrival window at the detector panels.

    The sub-pulses are found at the sample monitor. Their incident energy comes from the flight from the
    source, leaving it at ``t0_offset``, and their time there is that at the sample.

    Parameters
    ----------
    instrument:
        The instrument of the run, with the sample monitor.
    energy_transfer_ratio:
        The smallest and the largest ``E / Ei`` of the windows, as :func:`.arrival_window`.
    min_fraction:
        The weakest patch that counts as a sub-pulse, as a fraction of the strongest.

    Returns
    -------
    :
        The sub-pulses along ``subpulse``, in tof neutrons, not n/s, with the coordinates of
        :func:`.incident_flight`; ``time_at_sample``; and ``earliest_arrival``, ``elastic_arrival``
        and ``latest_arrival`` at the panels, in ms.
    """
    positions = instrument.positions()
    bins = {MONITOR: monitor_bins(getattr(instrument, MONITOR).bin_limits)}
    tof_map = read_tof_maps(tof_run, bins)[MONITOR]
    subpulses = find_patches(tof_map.values, bins[MONITOR]).strongest(min_fraction)
    at_sample = sc.array(dims=["subpulse"], values=subpulses.time, unit="ms")
    flight = incident_flight(
        sc.vector(positions["source"], unit="m"),
        sc.scalar(instrument.ctrl_params.t0_offset, unit="s").to(unit="ms"),
        sc.vector(positions[MONITOR], unit="m"),
        at_sample,
    )
    pulses = sc.DataArray(
        sc.array(dims=["subpulse"], values=subpulses.intensity),  # tof neutrons, not n/s
        coords={"time_at_sample": at_sample, **flight},
    )
    L2 = sc.scalar(PANEL_DISTANCE, unit="m")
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
    transmission: float | None = None,
) -> list[Path]:
    """Run both models of :class:`CSPECToSample`, print the transmission and save the figures.

    The figures are ``cspec_neutrons_on_sample.png``, on linear scales, and
    ``cspec_neutrons_on_sample_log.png``, on log scales, from :func:`.plot_comparison`; and
    ``cspec_neutrons_on_sample_patches.png``, the center of mass of each patch, from
    :func:`.plot_patches`. ``cspec_neutrons_on_sample_windows.txt`` is the table of the arrival
    windows of tof, from :func:`.windows_table`. ``cspec_neutrons_on_sample_xy.png`` is the x and
    y map of McStas at the sample position, from :func:`.plot_xy_map`.

    Parameters
    ----------
    out:
        Folder of the files; by default ``cspec_neutrons_on_sample`` in the results folder.
    ncount:
        Number of McStas neutrons. Many: the guides and the choppers let through a small
        fraction of the beam.
    transmission:
        The factor on tof at the sample monitor, on top of the scale of the source monitor: the
        fraction of the beam the guides let through, which tof does not model. If ``None``,
        tuned so that tof has the total of McStas at the sample monitor.
    """
    instrument = define_instrument()
    name = "cspec_neutrons_on_sample"
    models = run_models(instrument, name, ncount, neutrons, seed, transmission)
    return save_figures(
        models,
        subpulse_windows(instrument, models.tof_run),
        instrument.sample_xy_monitor,
        cli.output_folder(out, name, CSPEC.name),
        name,
        "CSPEC",
        instrument.running_conditions(),
    )


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
