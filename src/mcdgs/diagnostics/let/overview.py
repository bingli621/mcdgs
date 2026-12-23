"""The whole of LET as McStas sees it: its printout, its instrument file and its views.

:func:`main` writes ``print(let)``, the McStas instrument file of :class:`.LET` at the default
control parameters and McStasScript's diagram of how its components are placed, and draws it
with McStasScript's ``show_instrument``, which runs mcdisplay. Each is a function of
:mod:`.diagnostics.drawing`, for any instrument:

- ``let_print.txt``: ``print(let)``, the parameters and the position of every component;
- ``LET.instr``: the McStas instrument file;
- ``let_diagram_legend.png`` and ``let_diagram.png``: McStasScript's ``show_diagram()``, its
  legend and which component each one is placed and rotated relative to;
- ``overview_top.png``: the instrument seen from above, from the source to the sample, z along
  the beam and x across it, with x stretched, without the detector;
- ``overview_side.png``: seen from the side, z along the beam and y up, with y stretched, without
  the detector;
- ``overview_sample_top.png``: the end of the beamline and the detector around the sample, from
  above, at the same scale on both axes;
- ``overview_along_beam.png``: seen from the sample to the source, x across the beam and y up,
  with the components from after the source to ``sample_pos``, at the same scale on both axes.

Run the module for them::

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
from mcdgs.instruments.let.model import LET, Params


# --8<-- [start:instrument]
def define_instrument() -> LET:
    """Return the instrument of this diagnostic: :class:`.LET` at its default parameters."""
    params = Params()  # the default control parameters
    return LET(params=params)


# --8<-- [end:instrument]


def main(out: Path | None = None) -> list[Path]:
    """Write the printout and the instrument file of LET, and draw its diagram and its views.

    Parameters
    ----------
    out:
        Folder of the files. If ``None``, ``let_overview`` in the results folder of
        :meth:`.Workspace.find`.

    Returns
    -------
    :
        The paths of the printout, of the instrument file, of the legend and the diagram, and of
        the four views.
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
