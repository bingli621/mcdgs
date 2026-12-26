"""The whole of LET as McStas sees it: its printout, its instrument file and its views.

:func:`main` writes them at the default control parameters, with the functions of
:mod:`.diagnostics.drawing`.

Run it::

    pixi run python -m mcdgs.diagnostics.let.overview
"""

from pathlib import Path

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.drawing import (
    built_to_draw,
    component_range,
    draw_diagram,
    draw_instrument,
    write_instr_file,
    write_printout,
)
from mcdgs.instruments.let.model import LET, CtrlParams


# --8<-- [start:instrument]
def define_instrument() -> LET:
    """Return the instrument of this diagnostic: :class:`.LET` at its default parameters."""
    ctrl_params = CtrlParams()  # the default control parameters
    return LET(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def main(out: Path | None = None) -> list[Path]:
    """Write the printout and the instrument file of LET, and draw its diagram and its views.

    Parameters
    ----------
    out:
        Folder of the files; by default ``let_overview`` in the results folder.
    """
    let = define_instrument()
    folder = cli.output_folder(out, "let_overview", LET.name)
    # seen along the beam, the source would cover the guides and the choppers
    first, last = component_range(let, after="source", before="sample_pos")
    # the detector, 3.5 m around the sample and 4 m high, would cover the end of the beamline
    # stretched across it: it has a view of its own
    _, before_detector = component_range(let, after="origin", before="banana_detector")
    with built_to_draw(let) as mcstas_instr:
        return [
            write_printout(let, folder / "let_print.txt"),
            write_instr_file(mcstas_instr, folder),
            *draw_diagram(
                mcstas_instr, folder / "let_diagram_legend.png", folder / "let_diagram.png"
            ),
            # from above: z along the beam, x across it, 16 x 4 in. x stretched, or the guide, a few
            # cm wide over 25 m, would be a line
            draw_instrument(
                mcstas_instr,
                folder / "overview_top.png",
                dpi=400,
                equal_aspect=False,
                projection="zx",
                index_max=before_detector,
                limits=[-1.0, 26.0, -0.8, 0.8],  # along, then across
                width=1600,
                height=400,
            ),
            # from the side: z along the beam, y up, likewise
            draw_instrument(
                mcstas_instr,
                folder / "overview_side.png",
                dpi=400,
                equal_aspect=False,
                projection="zy",
                index_max=before_detector,
                limits=[-1.0, 26.0, -0.8, 0.8],  # along, then up
                width=1600,
                height=400,
            ),
            # the end of the beamline and the detector, from above, at the same scale on both axes:
            # from 20 m, before the movable guide, to 3.5 m past the sample
            draw_instrument(
                mcstas_instr,
                folder / "overview_sample_top.png",
                dpi=150,
                projection="zx",
                limits=[20.0, 29.0, -1.0, 4.0],  # along, then across
                width=900,
                height=500,
            ),
            # from the sample to the source; limits in m: [min, max] across, then up
            draw_instrument(
                mcstas_instr,
                folder / "overview_along_beam.png",
                dpi=150,
                projection="xy",
                index_min=first,
                index_max=last,
                limits=[-0.8, 0.8, -1.0, 1.0],
                width=600,
                height=600,
            ),
        ]


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
