"""The neutrons that reach the sample of LET, from McStas and from tof.

:class:`LETToSample` is :class:`.LET` up to the sample, with ``source_monitor`` at the entrance of
the shutter, and the two monitors of LET at ``sample_pos``: the time and wavelength map, and the map
of x against y, from McStas alone: tof has no x and y. tof has no guides either: it is scaled to
McStas at ``source_monitor``, and by a transmission on top at ``sample_monitor``, tuned so that both
have the same total there.

:func:`subpulse_windows` gives each sub-pulse its arrival window at the banana detector, with its
incident energy from its flight from the source, leaving it at ``pha_offset``, to the sample.

It runs over the widest band, and over that of LET_vanad.instr, ``de`` = ``FILE_DE``, with one
incident energy::

    pixi run python -m mcdgs.diagnostics.let.neutrons_on_sample
"""

from pathlib import Path
from typing import Any

import scipp as sc
import tof

from mcdgs.core.components import Monitor_nD
from mcdgs.diagnostics import cli
from mcdgs.diagnostics.neutrons_on_sample import (
    elastic_arrival,
    run_models,
    save_figures,
)
from mcdgs.instruments.let.detectors import BANANA_RADIUS
from mcdgs.instruments.let.model import BAND_PARAMS, LET, CtrlParams
from mcdgs.instruments.let.monitors import shutter_monitor
from mcdgs.instruments.let.sources import FILE_DE
from mcdgs.reduction.binning import monitor_bins
from mcdgs.reduction.incident_energy import incident_flight
from mcdgs.reduction.inelastic import DEFAULT_ENERGY_TRANSFER_RATIO, arrival_window
from mcdgs.reduction.patches import MIN_FRACTION, find_patches
from mcdgs.tof import read_tof_maps

MONITOR = "sample_monitor"  # gives the incident energy, and when the sub-pulses reach the sample


# --8<-- [start:instrument]
class LETToSample(LET):
    """LET from the source to the sample, without a sample, with one more monitor.

    The detector and the arm of LET_vanad.instr at the sample are left out. The time and
    wavelength monitor :func:`.monitors.shutter_monitor` is added right after the source.
    """

    name = "let_to_sample"  # the McStas instrument name

    source_monitor: Monitor_nD
    sample_monitor: Monitor_nD  # of LET, set by name
    sample_psd: Monitor_nD  # of LET, set by name

    def __init__(self, ctrl_params: CtrlParams) -> None:
        super().__init__(ctrl_params=ctrl_params)
        # after the sample
        del self.detector_arm
        del self.banana_detector
        # the source monitor goes right after the source: set the rest again after it
        after_source = list(self.components.items())[2:]  # after origin and source
        for name, _ in after_source:
            delattr(self, name)
        self.source_monitor = shutter_monitor(self.ctrl_params.ei, self.ctrl_params.de)
        self.add_components(dict(after_source))

    def update_ctrl_params(self, **values: Any) -> None:
        """Change control parameters as :class:`.LET` does, and the source monitor with the band."""
        super().update_ctrl_params(**values)
        if BAND_PARAMS & values.keys():
            self.source_monitor = shutter_monitor(self.ctrl_params.ei, self.ctrl_params.de)


def define_instrument() -> LETToSample:
    """Return the instrument of this diagnostic: :class:`LETToSample` at its defaults."""
    ctrl_params = CtrlParams()  # the default control parameters
    return LETToSample(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def subpulse_windows(
    instrument: LETToSample,
    tof_run: tof.Result,
    energy_transfer_ratio: tuple[float, float] = DEFAULT_ENERGY_TRANSFER_RATIO,
    min_fraction: float = MIN_FRACTION,
) -> sc.DataArray:
    """Give each sub-pulse of a tof run its arrival window at the banana detector.

    The sub-pulses are found at the sample monitor. Their incident energy comes from the flight from the
    source, leaving it at ``pha_offset``, and their time there is that at the sample.

    Parameters
    ----------
    energy_transfer_ratio:
        The smallest and the largest ``E / Ei`` of the windows, as :func:`.arrival_window`.
    min_fraction:
        The weakest patch that counts as a sub-pulse, as a fraction of the strongest.

    Returns
    -------
    :
        The sub-pulses along ``subpulse``, in tof neutrons, not n/s, with the coordinates of
        :func:`.incident_flight`; ``time_at_sample``; and ``earliest_arrival``, ``elastic_arrival``
        and ``latest_arrival`` at the detector, in ms.
    """
    positions = instrument.positions()
    bins = {MONITOR: monitor_bins(instrument.sample_monitor.bin_limits)}
    tof_map = read_tof_maps(tof_run, bins)[MONITOR]
    subpulses = find_patches(tof_map.values, bins[MONITOR]).strongest(min_fraction)
    at_sample = sc.array(dims=["subpulse"], values=subpulses.time, unit="ms")
    flight = incident_flight(
        sc.vector(positions["source"], unit="m"),
        sc.scalar(instrument.ctrl_params.pha_offset, unit="s").to(unit="ms"),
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
        Folder of the files; by default ``let_neutrons_on_sample`` in the results folder.
    ncount:
        Number of McStas neutrons. Many: the guides and the choppers let through a small
        fraction of the beam.
    de:
        The source simulates ``ei / de`` to ``ei * de``. If ``None``, the default of LET: the
        widest band.
    name:
        Name of the McStas run folder, and start of the file names.
    draw_xy:
        Draw the x and y map.
    """
    instrument = define_instrument()
    if de is not None:
        instrument.update_ctrl_params(de=de)  # the choppers as they were
    models = run_models(instrument, name, ncount, neutrons, seed)
    conditions = instrument.running_conditions()
    if de is not None:
        conditions = f"de = {de:g} · {conditions}"
    return save_figures(
        models,
        subpulse_windows(instrument, models.tof_run),
        instrument.sample_psd if draw_xy else None,
        cli.output_folder(out, "let_neutrons_on_sample", LET.name),
        name,
        "LET",
        conditions,
    )


if __name__ == "__main__":
    out_folder = cli.parse_out(__doc__)
    main(out=out_folder)
    # the band of LET_vanad.instr: one incident energy, ei
    main(out=out_folder, de=FILE_DE, name="let_neutrons_on_sample_de_1.1", draw_xy=False)
