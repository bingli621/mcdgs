"""The beam at the entrance of the shutter of LET, from McStas and from tof.

The instrument is the section of :class:`.LET` up to its source, with a time and wavelength monitor
added at the entrance of the shutter, 1.68 m from the moderator, as large as the focusing rectangle
of the source. Nothing stands between the two, so McStas and tof should see the same pulse there:
both draw it from the same McStas table of the moderator (:mod:`mcdgs.tof.isis`). tof is scaled to
the total of McStas, as at the source of T-Rex.

It runs over the widest band, 0.1 to 10 Å, and over that of ISIS_LET.instr, ``de`` = ``FILE_DE``
around the default ``ei``, 3.7 meV::

    pixi run python -m mcdgs.diagnostics.let.source
"""

from dataclasses import dataclass
from pathlib import Path
from typing import Annotated

from mcdgs.core import CtrlParams, Section
from mcdgs.core.components import Monitor_nD
from mcdgs.diagnostics import cli, compare
from mcdgs.instruments.let.model import LET
from mcdgs.instruments.let.monitors import shutter_monitor
from mcdgs.instruments.let.sources import FILE_DE, wavelength_band
from mcdgs.mcstas import Simulation, read_mcstas_maps
from mcdgs.reduction.binning import monitor_bins
from mcdgs.tof import build_tof, read_tof_maps


# --8<-- [start:instrument]
@dataclass(frozen=True)
class SourceCtrlParams(CtrlParams):
    """Control parameters of the source of LET."""

    ei: Annotated[float, "meV", "incident energy the choppers are phased to"] = 3.7
    de: Annotated[
        float | None,
        "",
        "the source simulates ei / de to ei * de, None the widest band, 0.1 to 10 Å",
    ] = None


def define_instrument(ei: float = 3.7, de: float | None = None) -> Section:
    """Return the instrument of this diagnostic: the source of LET and a monitor after it.

    The monitor is the entrance of the shutter, the focusing rectangle of the source. It spans
    the band of the source. It is not in ``LET``: this diagnostic adds it to the section.

    Parameters
    ----------
    ei:
        Incident energy, in meV.
    de:
        The source simulates ``ei / de`` to ``ei * de``. If ``None``, the widest band, 0.1 to
        10 Å.
    """
    ctrl_params = SourceCtrlParams(ei=ei, de=de)
    let = Section(LET(), before="shutter", name="let_source", ctrl_params=ctrl_params)
    let.source_monitor = shutter_monitor(ei, de)
    return let


# --8<-- [end:instrument]


def main(
    out: Path | None = None,
    ncount: float = 1e6,
    neutrons: int = 1_000_000,
    seed: int = 1,
    ei: float = 3.7,
    de: float | None = None,
    folder_name: str = "let_source",
) -> Path:
    """Run both models of :func:`define_instrument`, print their means and save the figure.

    Parameters
    ----------
    out:
        Folder of the figure, ``<folder_name>.png``. If ``None``, ``let_source`` in the
        results folder of :meth:`.Workspace.find`.
    ei:
        Incident energy, in meV.
    de:
        The source simulates ``ei / de`` to ``ei * de``. If ``None``, the widest band.
    folder_name:
        Name of the McStas run folder, and file name of the figure, without ``.png``.
    """
    instrument = define_instrument(ei, de)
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
    monitor = instrument.components["source_monitor"]
    assert isinstance(monitor, Monitor_nD)
    bins = {"source_monitor": monitor_bins(monitor.bin_limits)}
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
    l_min, l_max = wavelength_band(ei, de)
    title = f"LET flux at the entrance of the shutter, {l_min:.3g} to {l_max:.3g} Å"
    fig = compare.plot_comparison(comparison, f"{title}\n{instrument.running_conditions()}")

    return cli.save_figure(
        fig, cli.output_folder(out, "let_source", LET.name) / f"{mcstas_run.name}.png"
    )


if __name__ == "__main__":
    out_folder = cli.parse_out(__doc__)
    # the widest band, the default of LET
    main(out=out_folder, folder_name="let_source")
    # the band of ISIS_LET.instr around the default ei, 3.7 meV
    main(out=out_folder, de=FILE_DE, folder_name="let_source_de_1.1")
