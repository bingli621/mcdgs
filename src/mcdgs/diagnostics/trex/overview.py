"""The whole of T-Rex as McStas sees it: its printout, its instrument file and its views.

:func:`main` writes ``print(trex)``, the McStas instrument file of :class:`.TRex` at the default
control parameters and McStasScript's diagram of how its components are placed, and draws it
with McStasScript's ``show_instrument``, which runs mcdisplay. Each is a function of
:mod:`.diagnostics.drawing`, for any instrument:

- ``trex_print.txt``: ``print(trex)``, the parameters and the position of every component;
- ``TRex.instr``: the McStas instrument file;
- ``trex_diagram_legend.png`` and ``trex_diagram.png``: McStasScript's ``show_diagram()``, its
  legend and which component each one is placed and rotated relative to;
- ``overview_top_equal.png``: the instrument seen from above, from the source to the banana detector, z
  along the beam and x across it, with the same scale on both axes;
- ``overview_top.png``: likewise, z along the beam and x across it,
  with x stretched, so that the tilted guide segments look like parallelograms;
- ``overview_along_beam.png``: seen from the detector to the source, x across the beam and y up,
  with the components from after the source up to before the banana detector, which would
  hide the rest.

The first view from above and the view along the beam have the same scale on their two axes.
Run the module for them::

    pixi run python -m mcdgs.diagnostics.trex.overview

:func:`write_repository_instr` writes the instrument file for the ESS repository of the T-Rex
model, https://git.esss.dk/dmsc-instrumentmodels/t-rex, laid out as ``mcstas-ess-instr-citool``
checks it: ``TREX_main.instr``, with an ``%Example`` test that CI runs with ``mctest``: the total
of ``sample_monitor``, with the choppers turning at the defaults and the source masked,
``source_masked`` = 1. ``mctest`` checks it at its own default, 1e6 neutrons, so the repository
needs no ``ncount`` in a ``citool.toml``. The repository holds McStasScript code, in
``instrpy/``: ``mcstas-pygen`` translates the file to it. Write the file with::

    from pathlib import Path

    from mcdgs.diagnostics.trex.overview import write_repository_instr

    write_repository_instr(Path("<folder>"))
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
from mcdgs.instruments.trex.model import Params, TRex
from mcdgs.mcstas import write_tested_instr


# --8<-- [start:instrument]
def define_instrument() -> TRex:
    """Return the instrument of this diagnostic: :class:`.TRex` at its default parameters."""
    params = Params()  # the default control parameters
    return TRex(params=params)


# --8<-- [end:instrument]


def main(out: Path | None = None) -> list[Path]:
    """Write the printout and the instrument file of T-Rex, and draw its diagram and its views.

    Parameters
    ----------
    out:
        Folder of the files. If ``None``, ``trex_overview`` in the results folder of
        :meth:`.Workspace.find`.

    Returns
    -------
    :
        The paths of the printout, of the instrument file, of the legend and the diagram, and of
        the three views.
    """
    trex = define_instrument()
    folder = cli.output_folder(out, "trex_overview", TRex.name)
    # seen along the beam, the source and the banana detector are wide disks and arcs that
    # cover the guides and the choppers
    first, last = component_range(trex, after="source", before="banana_detector")
    with built_to_draw(trex) as mcstas_instr:
        return [
            write_printout(trex, folder / "trex_print.txt"),
            write_instr_file(mcstas_instr, folder),
            *draw_diagram(
                mcstas_instr, folder / "trex_diagram_legend.png", folder / "trex_diagram.png"
            ),
            # from above, from the source to the banana detector, at the same scale on both axes: the guide
            # segments keep their shape, but the guide is a thin line; 10 m before the source and from
            # -10 to 8 m across, for the whole of the drawing of the source
            draw_instrument(
                mcstas_instr,
                folder / "overview_top_equal.png",
                dpi=800,  # 12800 px wide: the guide is a thin line, to zoom in on
                projection="zx",
                limits=[-10.0, 170.0, -10.0, 8.0],  # along, then across
                width=1600,
                height=250,
            ),
            # from above: z along the beam, x across it, 16 x 4 in; 6400 px wide, to zoom in on in
            # the documentation. x stretched, or the 0.83 m the curve takes the beam across would
            # not show; a stretch of x alone turns the tilted rectangles of the guide segments into
            # parallelograms
            draw_instrument(
                mcstas_instr,
                folder / "overview_top.png",
                dpi=400,
                equal_aspect=False,
                projection="zx",
                limits=[-5.0, 170.0, -0.1, 0.9],  # along, then across
                width=1600,
                height=400,
            ),
            # from the detector to the source; limits in m: [min, max] across, then up
            draw_instrument(
                mcstas_instr,
                folder / "overview_along_beam.png",
                dpi=150,
                projection="xy",
                index_min=first,
                index_max=last,
                limits=[-0.5, 1.5, -1, 1],
                width=600,
                height=600,
            ),
        ]


def write_repository_instr(folder: Path) -> Path:
    """Write ``TREX_main.instr`` for the ESS repository of T-Rex, with its test.

    The instrument is :class:`.TRex` at its default parameters, named ``TREX_main``, the main
    instrument of the repository, ``<PROJECT>_main``. The test is the total of
    ``sample_monitor`` with the source masked, from a run of 1e7 neutrons, as
    :func:`.write_tested_instr` writes it.

    Parameters
    ----------
    folder:
        The folder of the file.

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
