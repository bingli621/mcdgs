"""SimpleDGS, of the how-to page Build an instrument, run at two central wavelengths.

The page shows drawings of :class:`.SimpleDGS` and of its chopper disk, its printout, and the
spectra at its sample position, before and after ``update_ctrl_params`` changes ``lambda0``.

Run it::

    pixi run python -m mcdgs.diagnostics.simple_dgs.build_an_instrument
"""

from pathlib import Path

import matplotlib.pyplot as plt

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.compare import plot_profile
from mcdgs.diagnostics.drawing import built_to_draw, draw_instrument, write_printout
from mcdgs.instruments.simple_dgs.model import CtrlParams, SimpleDGS
from mcdgs.mcstas import Simulation, read_mcstas_maps
from mcdgs.reduction.binning import bins_title, monitor_bins
from mcdgs.tof import get_choppers

WAVELENGTHS = (2.0, 4.0)  # Å, lambda0 of the runs


# --8<-- [start:instrument]
def define_instrument() -> SimpleDGS:
    """Return the instrument of this diagnostic: SimpleDGS, at its first wavelength."""
    ctrl_params = CtrlParams(lambda0=WAVELENGTHS[0])
    return SimpleDGS(ctrl_params)


# --8<-- [end:instrument]


def draw(instrument: SimpleDGS, folder: Path) -> list[Path]:
    """Draw the instrument from above, whole and around the sample, and the disk of a chopper.

    The files are ``simple_dgs_top.png``, ``simple_dgs_detector.png`` and ``chopper_ps.svg``: the
    disk of ``mc`` is the same.
    """
    disk = get_choppers(instrument)["ps"].make_svg(image_size=300)
    with built_to_draw(instrument) as mcstas_instr:
        return [
            cli.save_text(disk, folder / "chopper_ps.svg"),
            # x stretched, or the guide, 3 cm wide, would be a thin line
            draw_instrument(
                mcstas_instr,
                folder / "simple_dgs_top.png",
                equal_aspect=False,
                projection="zx",
                limits=[-3.0, 64.0, -2.0, 3.5],  # along, then across
                width=1400,
                height=450,
            ),
            draw_instrument(
                mcstas_instr,
                folder / "simple_dgs_detector.png",
                projection="zx",
                limits=[56.0, 64.0, -2.5, 3.5],
                width=900,
                height=700,
            ),
        ]


def main(out: Path | None = None, ncount: float = 1e8, seed: int = 1) -> list[Path]:
    """Run the instrument at each of ``WAVELENGTHS``, and save its files.

    The files are its printout, ``build_an_instrument.txt``, those of :func:`draw`, and the
    spectra, ``build_an_instrument.png``.

    Parameters
    ----------
    out:
        Folder of the files; by default ``build_an_instrument`` in the results folder.
    ncount:
        Number of McStas neutrons of each run. Many: the choppers let through few of them.
    """
    name = "build_an_instrument"
    folder = cli.output_folder(out, name, SimpleDGS.name)
    instrument = define_instrument()
    printout = write_printout(instrument, folder / f"{name}.txt")
    drawings = draw(instrument, folder)
    simulation = Simulation(instrument)
    fig, ax = plt.subplots(figsize=(7, 4), layout="constrained")
    for lambda0 in WAVELENGTHS:
        instrument.update_ctrl_params(lambda0=lambda0)
        run = simulation.run(f"{name}_{lambda0:g}A", ncount=ncount, seed=seed)
        bins = {"sample_monitor": monitor_bins(instrument.sample_monitor.bin_limits)}
        spectrum = read_mcstas_maps(run, bins)["sample_monitor"].sum("toa")
        spectrum_bins = bins_title({"wavelength": spectrum.coords["wavelength"]})
        label = f"lambda0 = {lambda0:g} Å\n{spectrum_bins}"
        plot_profile(ax, spectrum, label, connect=True)
        edges = spectrum.coords["wavelength"].values
        lit = spectrum.values > 0
        print(f"{label}: {spectrum.sum().value:.3g} n/s")
        print(f"  from {edges[:-1][lit].min():.2f} to {edges[1:][lit].max():.2f} Å")
    ax.legend(fontsize="small")
    ax.set_title(instrument.running_conditions("lambda0"))
    return [printout, *drawings, cli.save_figure(fig, folder / f"{name}.png")]


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
