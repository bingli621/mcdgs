"""The beam at the beam monitor of T-Rex, after guide 4a, from McStas and from tof.

The instrument is the section of :class:`.TRex` up to its beam monitor, in the bunker gap after
guide 4, with the bender out, in the white beam, ``L_MIN`` to ``L_MAX``.

tof has no guides. Its counts are scaled to McStas at the source monitor, where both see the same
beam, and at the beam monitor by a transmission on top, by default tuned so that both have the same
total there. That is the transmission of the guides in McStas; what they do to the shape shows as a
difference between the two.

Run it::

    pixi run python -m mcdgs.diagnostics.trex.beam_monitor
"""

from dataclasses import dataclass
from pathlib import Path
from typing import Annotated

from mcdgs.core import CtrlParams, Section
from mcdgs.diagnostics import cli, compare
from mcdgs.diagnostics.beam_monitor import print_rates
from mcdgs.instruments.trex.model import TRex
from mcdgs.mcstas import Simulation, read_mcstas_maps
from mcdgs.reduction.binning import monitor_bins
from mcdgs.tof import build_tof, read_tof_maps


# --8<-- [start:instrument]
@dataclass(frozen=True)
class BeamMonitorCtrlParams(CtrlParams):
    """Control parameters of T-Rex up to its beam monitor."""

    lambda0: Annotated[float | None, "Å", "central wavelength"] = None
    rrm: Annotated[int, "", "repetition rate multiplication factor"] = 0
    bender_in: Annotated[bool, "", "bender in = 1, out = 0"] = False


def define_instrument() -> Section:
    """Return the instrument of this diagnostic: T-Rex up to its beam monitor, bender out.

    The white beam, 0.1 to 10 Å, needs ``rrm`` 0, also without a chopper in the section.
    """
    ctrl_params = BeamMonitorCtrlParams()  # the white beam, bender out
    return Section(
        TRex(), before="arm_start_of_curve", name="trex_beam_monitor", ctrl_params=ctrl_params
    )


# --8<-- [end:instrument]


def main(
    out: Path | None = None,
    ncount: float = 1e7,
    neutrons: int = 1_000_000,
    seed: int = 1,
    transmission: float | None = None,
) -> Path:
    """Run both models of :func:`define_instrument`, print their means and save the figure.

    The figure is ``trex_beam_monitor.png``.

    Parameters
    ----------
    out:
        Folder of the figure. If ``None``, ``trex_beam_monitor`` in the results folder of
        :meth:`.Workspace.find`.
    ncount:
        Number of McStas neutrons. More than at the source: the guides let through a fraction
        of the beam.
    transmission:
        The factor on tof at the beam monitor, on top of the scale of the source monitor: the
        fraction of the beam the guides let through, which tof does not model. If ``None``,
        tuned so that tof has the total of McStas at the beam monitor.
    """
    instrument = define_instrument()
    name = instrument.name

    # --8<-- [start:run_mcstas]
    # run McStas
    sim = Simulation(instrument)
    mcstas_run = sim.run(folder_name=name, ncount=ncount, seed=seed)
    # --8<-- [end:run_mcstas]

    # --8<-- [start:run_tof]
    # run tof, then read the monitors of both on the bins of the McStas maps: time, wavelength
    tof_model = build_tof(instrument, neutrons=neutrons, seed=seed)
    tof_run = tof_model.run()
    bins = {  # read from the monitors
        name: monitor_bins(getattr(instrument, name).bin_limits)
        for name in ("source_monitor", "beam_monitor")
    }
    mcstas_maps = read_mcstas_maps(mcstas_run, bins)
    tof_maps = read_tof_maps(tof_run, bins)
    # --8<-- [end:run_tof]

    # --8<-- [start:transmission]
    # tof's counts are scaled to the total of McStas at the source monitor, in n/s; at the beam
    # monitor, the same scale, and the transmission on top of it, tuned if it is None
    mcstas_source, tof_source = mcstas_maps["source_monitor"], tof_maps["source_monitor"]
    scale = compare.rescale_tof_to_mcstas(tof_source, mcstas_source)
    at_source = compare.mcstas_vs_tof(
        "source_monitor", mcstas_source, tof_source, ncount, neutrons, scale
    )
    mcstas_beam, tof_beam = mcstas_maps["beam_monitor"], tof_maps["beam_monitor"]
    if transmission is None:  # tuned: the transmission that gives tof the total of McStas
        transmission = compare.rescale_tof_to_mcstas(tof_beam, mcstas_beam) / scale
    comparison = compare.mcstas_vs_tof(
        "beam_monitor", mcstas_beam, tof_beam, ncount, neutrons, scale, transmission
    )
    # --8<-- [end:transmission]

    # print the mean time and wavelength of each model, and the scale and transmission of tof
    compare.print_means(comparison)
    mcstas_total = comparison.first.values.sum()
    print(
        f"McStas total {mcstas_total:.4g} n/s, "
        f"{mcstas_total / at_source.first.values.sum():.4g} of that at the source, "
        f"{scale:.4g} n/s per tof neutron, transmission {transmission:.4g}"
    )
    monitor = instrument.beam_monitor
    print_rates(
        comparison.first.values, bins["beam_monitor"], area=monitor.xwidth * monitor.yheight * 1e4
    )

    title = "T-Rex flux at the beam monitor after guide 4a"
    fig = compare.plot_comparison(comparison, f"{title}\n{instrument.running_conditions()}")
    return cli.save_figure(fig, cli.output_folder(out, name, TRex.name) / f"{name}.png")


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
