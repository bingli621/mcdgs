"""SimpleDGS, of the how-to page Build an instrument, run at two central wavelengths.

The page shows drawings of :class:`.SimpleDGS` and of its chopper disk, its printout, and the
spectra at its sample position, before and after ``update_ctrl_params`` changes ``lambda0``.

Run it::

    pixi run python -m mcdgs.diagnostics.simple_dgs.build_an_instrument
"""

from pathlib import Path

import matplotlib.pyplot as plt

from mcdgs.core.components import Guide_gravity
from mcdgs.diagnostics import cli
from mcdgs.diagnostics.compare import plot_profile
from mcdgs.instruments.simple_dgs.model import SimpleDGS, SimpleDGSCtrlParams
from mcdgs.mcstas import (
    Simulation,
    built_to_draw,
    component_range,
    draw_instrument,
    read_mcstas_maps,
)
from mcdgs.reduction.binning import bins_title, monitor_bins
from mcdgs.tof import get_choppers

WAVELENGTHS = (2.0, 4.0)  # Å, lambda0 of the runs


# --8<-- [start:instrument]
def define_instrument() -> SimpleDGS:
    """Return the instrument of this diagnostic: SimpleDGS, at its first wavelength."""
    ctrl_params = SimpleDGSCtrlParams(lambda0=WAVELENGTHS[0])
    return SimpleDGS(ctrl_params)


# --8<-- [end:instrument]


def draw(instrument: SimpleDGS, folder: Path) -> list[Path]:
    """Draw the instrument from above and from the side, whole and around the sample, and two disks.

    The files are ``simple_dgs_top.png``, ``simple_dgs_side.png``, ``simple_dgs_sample_top.png``,
    ``simple_dgs_sample_side.png``, ``chopper_bw.svg`` and ``chopper_ps.svg``: the disk of ``mc`` is
    the same as that of ``ps``. The views name every component but the parts of the guide.
    """
    choppers = get_choppers(instrument)
    # seen from the side, the detector covers the end of the beamline
    _, detector = component_range(instrument, after="source", before="banana_detector")
    components = instrument.components
    labels = [name for name, c in components.items() if not isinstance(c, Guide_gravity)]
    with built_to_draw(instrument) as mcstas_instr:
        return [
            *(
                cli.save_text(
                    choppers[name].make_svg(image_size=300), folder / f"chopper_{name}.svg"
                )
                for name in ("bw", "ps")
            ),
            # from above: z along the beam, x across it. x stretched, or the guide, 3 cm wide, would
            # be a thin line. The limits leave room for the names, here and below
            cli.save_figure(
                draw_instrument(
                    mcstas_instr,
                    equal_aspect=False,
                    labels=labels,
                    opacity=0.5,
                    projection="zx",
                    limits=[-15.0, 190.0, -0.8, 0.8],  # along, then across
                    width=2000,
                    height=900,
                ),
                folder / "simple_dgs_top.png",
                dpi=200,
            ),
            # from the side: z along the beam, y up, likewise, without the detector
            cli.save_figure(
                draw_instrument(
                    mcstas_instr,
                    equal_aspect=False,
                    labels=labels,
                    opacity=0.5,
                    projection="zy",
                    index_max=detector,
                    limits=[-15.0, 190.0, -0.9, 0.5],  # along, then up
                    width=2000,
                    height=900,
                ),
                folder / "simple_dgs_side.png",
                dpi=200,
            ),
            # the last meters and the detector, at the same scale on both axes
            cli.save_figure(
                draw_instrument(
                    mcstas_instr,
                    labels=labels,
                    opacity=0.5,
                    projection="zx",
                    limits=[160.0, 169.0, -2.5, 4.0],  # along, then across
                    width=1500,
                    height=1100,
                ),
                folder / "simple_dgs_sample_top.png",
                dpi=150,
            ),
            cli.save_figure(
                draw_instrument(
                    mcstas_instr,
                    labels=labels,
                    opacity=0.3,  # through the detector
                    projection="zy",
                    limits=[160.0, 169.0, -2.0, 2.0],  # along, then up
                    width=1600,
                    height=1000,
                ),
                folder / "simple_dgs_sample_side.png",
                dpi=150,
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
    printout = cli.save_text(f"{instrument}\n", folder / f"{name}.txt")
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
