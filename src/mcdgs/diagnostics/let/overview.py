"""The whole of LET as McStas sees it: its printout, its instrument file and its views.

:func:`main` writes them at the default control parameters, with the functions of
:mod:`.mcstas.drawing`.

Run it::

    pixi run python -m mcdgs.diagnostics.let.overview
"""

from pathlib import Path

from mcdgs.core.components import Arm, Guide_channeled
from mcdgs.diagnostics import cli
from mcdgs.instruments.let.model import LET, LETCtrlParams
from mcdgs.mcstas import (
    built_to_draw,
    component_range,
    draw_diagram,
    draw_instrument,
    write_instr_file,
)


# --8<-- [start:instrument]
def define_instrument() -> LET:
    """Return the instrument of this diagnostic: :class:`.LET` at its default parameters."""
    ctrl_params = LETCtrlParams()  # the default control parameters
    return LET(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def main(out: Path | None = None) -> list[Path]:
    """Write the printout and the instrument file of LET, and draw its diagram and its views.

    All views but the first name every component in view except the guide segments, and the view
    along the beam except the arms too.

    Parameters
    ----------
    out:
        Folder of the files; by default ``let_overview`` in the results folder.
    """
    let = define_instrument()
    folder = cli.output_folder(out, "let_overview", LET.name)
    # seen along the beam, the source would cover the guides and the choppers
    first, last = component_range(let, after="source", before="sample_pos")
    # seen from the side, the detector, 4 m high, covers the end of the beamline
    _, detector = component_range(let, after="source", before="banana_detector")
    components = let.components
    labels = [name for name, c in components.items() if not isinstance(c, Guide_channeled)]
    with built_to_draw(let) as mcstas_instr:
        legend, diagram = draw_diagram(mcstas_instr)
        return [
            cli.save_text(f"{let}\n", folder / "let_print.txt"),
            write_instr_file(mcstas_instr, folder),
            cli.save_figure(
                legend, folder / "let_diagram_legend.png", dpi=100, bbox_inches="tight"
            ),
            cli.save_figure(diagram, folder / "let_diagram.png", dpi=100, bbox_inches="tight"),
            # from above, from the source to the detector, at the same scale on both axes: the guide
            # keeps its shape, but is a thin line
            cli.save_figure(
                draw_instrument(
                    mcstas_instr,
                    projection="zx",
                    limits=[-1.0, 30.0, -3.0, 4.0],  # along, then across
                    width=1600,
                    height=450,
                ),
                folder / "overview_top_equal.png",
                dpi=400,
            ),
            # from above: z along the beam, x across it, 20 x 9 in, 4000 px wide, to zoom in on in
            # the documentation. x stretched, or the guide, a few cm wide over 25 m, would be a
            # line. The limits leave room for the names, here and below
            cli.save_figure(
                draw_instrument(
                    mcstas_instr,
                    equal_aspect=False,
                    labels=labels,
                    opacity=0.5,
                    projection="zx",
                    limits=[-3.0, 31.0, -1.0, 1.0],  # along, then across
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
                    index_max=detector,
                    limits=[-3.0, 31.0, -1.4, 1.0],  # along, then up
                    width=2000,
                    height=900,
                ),
                folder / "overview_side.png",
                dpi=200,
            ),
            # from the sample to the source; limits in m: [min, max] across, then up. Nearly
            # transparent, as the components are drawn on top of each other
            cli.save_figure(
                draw_instrument(
                    mcstas_instr,
                    labels=[name for name in labels if not isinstance(components[name], Arm)],
                    opacity=0.1,
                    projection="xy",
                    index_min=first,
                    index_max=last,
                    limits=[-1.2, 1.2, -1.4, 1.0],
                    width=1000,
                    height=1000,
                ),
                folder / "overview_along_beam.png",
                dpi=150,
            ),
            # the end of the beamline and the detector, from above and from the side, at the same
            # scale on both axes: from 20 m, before the movable guide, to 2 m past the detector
            cli.save_figure(
                draw_instrument(
                    mcstas_instr,
                    labels=labels,
                    opacity=0.5,
                    projection="zx",
                    limits=[20.0, 30.5, -3.0, 4.5],  # along, then across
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
                    limits=[20.0, 30.5, -3.0, 3.0],  # along, then up
                    width=1600,
                    height=1000,
                ),
                folder / "overview_sample_side.png",
                dpi=150,
            ),
        ]


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
