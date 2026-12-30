"""The beam at the entrance of the guide system of CSPEC, from McStas and from tof.

The instrument is the section of :class:`.CSPEC` up to its source monitor, at the entrance of
W03-01-011, 1.90424 m from the source and 16.3 mm off its axis. Nothing stands between the two, so
McStas and tof should see the same pulse there: only their models of the ESS moderator differ. tof
is scaled to the total of McStas, as at the source of T-Rex.

It runs at 1e6 and at 1e5 neutrons in both models, and with the band of ``lambda0`` = 3 Å::

    pixi run python -m mcdgs.diagnostics.cspec.source
"""

from dataclasses import dataclass
from pathlib import Path
from typing import Annotated

from mcdgs.core import CtrlParams, Section
from mcdgs.diagnostics import cli, compare
from mcdgs.instruments.cspec.model import CSPEC
from mcdgs.mcstas import Simulation, read_mcstas_maps
from mcdgs.reduction.binning import monitor_bins
from mcdgs.tof import build_tof, read_tof_maps


# --8<-- [start:instrument]
@dataclass(frozen=True)
class SourceCtrlParams(CtrlParams):
    """Control parameters of CSPEC up to its source monitor."""

    lambda0: Annotated[float | None, "Å", "central wavelength"] = None
    nu_mc: Annotated[float, "Hz", "frequency of the monochromatic choppers"] = 0.0


def define_instrument(lambda0: float | None = None) -> Section:
    """Return the instrument of this diagnostic: CSPEC up to its source monitor.

    ``nu_mc`` is 0, which the white beam needs, also without a chopper in the section.

    Parameters
    ----------
    lambda0:
        Central wavelength of the band of the source, in Å. If ``None``, the white beam, 0.1
        to 20 Å.
    """
    ctrl_params = SourceCtrlParams(lambda0=lambda0)
    return Section(CSPEC(), before="guide_01_011", name="cspec_source", ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def main(
    out: Path | None = None,
    ncount: float = 1e6,
    neutrons: int = 1_000_000,
    seed: int = 1,
    lambda0: float | None = None,
    folder_name: str = "cspec_source",
) -> Path:
    """Run both models of :func:`define_instrument`, print their means and save the figure.

    Parameters
    ----------
    out:
        Folder of the figure, ``<folder_name>.png``. If ``None``, ``cspec_source`` in the
        results folder of :meth:`.Workspace.find`.
    lambda0:
        Central wavelength of the band of the source, in Å. If ``None``, the widest band.
    folder_name:
        Name of the McStas run folder, and file name of the figure, without ``.png``.
    """
    instrument = define_instrument(lambda0)
    # --8<-- [start:run_mcstas]
    # run McStas
    sim = Simulation(instrument)
    mcstas_run = sim.run(folder_name=folder_name, ncount=ncount, seed=seed)
    # --8<-- [end:run_mcstas]
    # --8<-- [start:run_tof]
    # run tof, then read the monitor of both on the bins of the McStas map: time, wavelength
    tof_model = build_tof(instrument, neutrons=neutrons, seed=seed)
    tof_run = tof_model.run()
    # --8<-- [end:run_tof]

    # the bins of the map of the monitor, time and wavelength, read from the monitor
    bins = {"source_monitor": monitor_bins(instrument.source_monitor.bin_limits)}
    # the map of each model on those bins, a scipp data array with its errors as variances:
    # McStas in n/s, tof in neutrons, a bin of N neutrons with the Poisson error √N
    mcstas_map = read_mcstas_maps(mcstas_run, bins)["source_monitor"]
    tof_counts = read_tof_maps(tof_run, bins)["source_monitor"]

    # tof has no flux: each of its neutrons stands for the total of McStas over that of tof
    scale = compare.rescale_tof_to_mcstas(tof_counts, mcstas_map)  # n/s per tof neutron
    # both maps side by side in n/s: tof times the scale, its Poisson errors scaled along
    comparison = compare.mcstas_vs_tof(
        "source_monitor", mcstas_map, tof_counts, ncount, neutrons, scale
    )

    # the mean time and wavelength of each model, weighted by its intensity, and the scale
    compare.print_means(comparison)
    print(f"McStas total {mcstas_map.sum().value:.4g} n/s, {scale:.4g} n/s per tof neutron")

    # top row: the time and wavelength map of each model, on one color scale; bottom row: the
    # wavelength spectrum and the time profile of both, with their error bars
    title = "CSPEC flux at the entrance of the guide system"
    fig = compare.plot_comparison(comparison, f"{title}\n{instrument.running_conditions()}")

    return cli.save_figure(
        fig, cli.output_folder(out, "cspec_source", CSPEC.name) / f"{mcstas_run.name}.png"
    )


if __name__ == "__main__":
    out_folder = cli.parse_out(__doc__)
    main(out=out_folder, ncount=1e6, neutrons=1_000_000, folder_name="cspec_source_1e6")
    # a tenth of the neutrons in both models, for the scale with fewer tof neutrons
    main(out=out_folder, ncount=1e5, neutrons=100_000, folder_name="cspec_source_1e5")
    # the band of CSPEC at its default lambda0, 3 Å, in place of the widest band
    main(out=out_folder, lambda0=3.0, folder_name="cspec_source_lambda0_3A")
