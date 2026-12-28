"""The whole of T-Rex as McStas sees it: its printout, its instrument file and its views.

:func:`main` writes them at the default control parameters, with the functions of
:mod:`.mcstas.drawing`. :func:`write_repository_instr` writes ``TREX_main.instr`` for the ESS
repository of the T-Rex model, https://git.esss.dk/dmsc-instrumentmodels/t-rex.

Run it::

    pixi run python -m mcdgs.diagnostics.trex.overview
"""

from pathlib import Path

from mcdgs.core.components import Arm, Guide_gravity
from mcdgs.diagnostics import cli
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
from mcdgs.mcstas import (
    built_to_draw,
    component_range,
    draw_diagram,
    draw_instrument,
    write_instr_file,
    write_tested_instr,
)


# --8<-- [start:instrument]
def define_instrument() -> TRex:
    """Return the instrument of this diagnostic: :class:`.TRex` at its default parameters."""
    ctrl_params = TRexCtrlParams()  # the default control parameters
    return TRex(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def main(out: Path | None = None) -> list[Path]:
    """Write the printout and the instrument file of T-Rex, and draw its diagram and its views.

    All views but the first name every component in view except the guide segments, and the view
    along the beam except the arms too.

    Parameters
    ----------
    out:
        Folder of the files; by default ``trex_overview`` in the results folder.
    """
    trex = define_instrument()
    folder = cli.output_folder(out, "trex_overview", TRex.name)
    # seen along the beam, the source and the banana detector are wide disks and arcs that
    # cover the guides and the choppers
    first, last = component_range(trex, after="source", before="banana_detector")
    components = trex.components
    labels = [name for name, c in components.items() if not isinstance(c, Guide_gravity)]
    with built_to_draw(trex) as mcstas_instr:
        legend, diagram = draw_diagram(mcstas_instr)
        return [
            cli.save_text(f"{trex}\n", folder / "trex_print.txt"),
            write_instr_file(mcstas_instr, folder),
            cli.save_figure(
                legend, folder / "trex_diagram_legend.png", dpi=100, bbox_inches="tight"
            ),
            cli.save_figure(diagram, folder / "trex_diagram.png", dpi=100, bbox_inches="tight"),
            # from above, from the source to the banana detector, at the same scale on both axes: the guide
            # segments keep their shape, but the guide is a thin line; 10 m before the source and from
            # -10 to 8 m across, for the whole of the drawing of the source
            cli.save_figure(
                draw_instrument(
                    mcstas_instr,
                    projection="zx",
                    limits=[-10.0, 170.0, -10.0, 8.0],  # along, then across
                    width=1600,
                    height=250,
                ),
                folder / "overview_top_equal.png",
                dpi=800,  # 12800 px wide: the guide is a thin line, to zoom in on
            ),
            # from above: z along the beam, x across it, 20 x 9 in, 4000 px wide, to zoom in on in
            # the documentation. x stretched, or the 0.83 m the curve takes the beam across would
            # not show; a stretch of x alone turns the tilted rectangles of the guide segments into
            # parallelograms. The limits leave room for the names, here and below
            cli.save_figure(
                draw_instrument(
                    mcstas_instr,
                    equal_aspect=False,
                    labels=labels,
                    opacity=0.5,
                    projection="zx",
                    limits=[-25.0, 190.0, -0.7, 1.4],  # along, then across
                    width=2000,
                    height=900,
                ),
                folder / "overview_top.png",
                dpi=200,
            ),
            # from the side: z along the beam, y up, likewise; without the detector, which would
            # cover the choppers before the sample
            cli.save_figure(
                draw_instrument(
                    mcstas_instr,
                    equal_aspect=False,
                    labels=labels,
                    opacity=0.5,
                    projection="zy",
                    index_max=last,
                    limits=[-25.0, 190.0, -1.1, 1.1],  # along, then up
                    width=2000,
                    height=900,
                ),
                folder / "overview_side.png",
                dpi=200,
            ),
            # from the detector to the source; limits in m: [min, max] across, then up. Nearly
            # transparent, as the components are drawn on top of each other
            cli.save_figure(
                draw_instrument(
                    mcstas_instr,
                    labels=[name for name in labels if not isinstance(components[name], Arm)],
                    opacity=0.1,
                    projection="xy",
                    index_min=first,
                    index_max=last,
                    limits=[-0.8, 1.7, -1.2, 1.2],
                    width=1000,
                    height=1000,
                ),
                folder / "overview_along_beam.png",
                dpi=150,
            ),
            # the end of the beamline and the detector, from above and from the side, at the same
            # scale on both axes: from 159 m, before the choppers, to 2 m past the detector
            cli.save_figure(
                draw_instrument(
                    mcstas_instr,
                    labels=labels,
                    opacity=0.5,
                    projection="zx",
                    limits=[159.0, 169.0, -2.0, 5.0],  # along, then across
                    width=1500,
                    height=1100,
                ),
                folder / "overview_sample_top.png",
                dpi=150,
            ),
            cli.save_figure(
                draw_instrument(
                    mcstas_instr,
                    labels=labels,
                    opacity=0.3,  # through the detector
                    projection="zy",
                    limits=[159.0, 169.0, -2.7, 2.1],  # along, then up
                    width=1600,
                    height=1000,
                ),
                folder / "overview_sample_side.png",
                dpi=150,
            ),
        ]


def write_repository_instr(folder: Path) -> Path:
    """Write ``TREX_main.instr`` for the ESS repository of T-Rex, with its test.

    The instrument is :class:`.TRex` at its default parameters, named ``TREX_main``, the main
    instrument of the repository, ``<PROJECT>_main``. The test is the total of
    ``sample_monitor`` with the source masked, from a run of 1e7 neutrons, as
    :func:`.write_tested_instr` writes it.

    Returns
    -------
    :
        The file, ``folder/TREX_main.instr``.
    """
    trex = define_instrument()
    trex.name = "TREX_main"  # the file of the repository, not that of mcdgs
    # the source masked by the choppers: at 1e6 neutrons, the default of mctest, the sample
    # monitor sees about 6600 neutrons, 1.7 % from seed to seed, against 45 and 25 % with the
    # plain source, more than the 20 % mctest allows; the expected total from 1e7, three times
    # more precise than the runs of mctest
    parameters = {"source_masked": 1}
    return write_tested_instr(trex, folder, "sample_monitor", 1e7, parameters=parameters)


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
