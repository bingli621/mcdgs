"""The whole of CSPEC as McStas sees it: its printout, its instrument file and its views.

:func:`main` writes them at the default control parameters, with the functions of
:mod:`.mcstas.drawing`. :func:`write_repository_instr` writes ``CSPEC_main.instr`` for the ESS
repository of the CSPEC model, https://git.esss.dk/dmsc-instrumentmodels/cspec.

Run it::

    pixi run python -m mcdgs.diagnostics.cspec.overview
"""

from pathlib import Path

from mcdgs.core.components import Arm, Guide_gravity
from mcdgs.diagnostics import cli
from mcdgs.instruments.cspec.model import CSPEC, CSPECCtrlParams
from mcdgs.mcstas import (
    built_to_draw,
    component_range,
    draw_diagram,
    draw_instrument,
    write_instr_file,
    write_tested_instr,
)


# --8<-- [start:instrument]
def define_instrument() -> CSPEC:
    """Return the instrument of this diagnostic: :class:`.CSPEC` at its default parameters."""
    ctrl_params = CSPECCtrlParams()  # the default control parameters
    return CSPEC(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def main(out: Path | None = None) -> list[Path]:
    """Write the printout and the instrument file of CSPEC, and draw its diagram and its views.

    All views but the first name every component in view except the guide segments, and the view
    along the beam except the arms too.

    Parameters
    ----------
    out:
        Folder of the files; by default ``cspec_overview`` in the results folder.
    """
    cspec = define_instrument()
    folder = cli.output_folder(out, "cspec_overview", CSPEC.name)
    # seen along the beam, the source is a wide disk that covers the guides and the choppers
    first, last = component_range(cspec, after="source", before="sample_pos")
    # seen from the side, the detector covers the choppers before the sample
    _, detector = component_range(cspec, after="source", before="detector_panel_0")
    components = cspec.components
    labels = [name for name, c in components.items() if not isinstance(c, Guide_gravity)]
    with built_to_draw(cspec) as mcstas_instr:
        legend, diagram = draw_diagram(mcstas_instr)
        return [
            cli.save_text(f"{cspec}\n", folder / "cspec_print.txt"),
            write_instr_file(mcstas_instr, folder),
            cli.save_figure(
                legend, folder / "cspec_diagram_legend.png", dpi=100, bbox_inches="tight"
            ),
            cli.save_figure(diagram, folder / "cspec_diagram.png", dpi=100, bbox_inches="tight"),
            # from above, from the source to the sample, at the same scale on both axes: the guide
            # segments keep their shape, but the guide is a thin line; 10 m before the source and from
            # -10 to 8 m across, for the whole of the drawing of the source
            cli.save_figure(
                draw_instrument(
                    mcstas_instr,
                    projection="zx",
                    limits=[-10.0, 165.0, -10.0, 8.0],  # along, then across
                    width=1600,
                    height=250,
                ),
                folder / "overview_top_equal.png",
                dpi=800,  # 12800 px wide: the guide is a thin line, to zoom in on
            ),
            # from above: z along the beam, x across it, 20 x 9 in, 4000 px wide, to zoom in on in
            # the documentation. x stretched, or the 0.35 m the curve takes the beam across would
            # not show; a stretch of x alone turns the tilted rectangles of the guide segments into
            # parallelograms. The limits leave room for the names, here and below
            cli.save_figure(
                draw_instrument(
                    mcstas_instr,
                    equal_aspect=False,
                    labels=labels,
                    opacity=0.5,
                    projection="zx",
                    limits=[-25.0, 185.0, -0.9, 1.1],  # along, then across
                    width=2000,
                    height=900,
                ),
                folder / "overview_top.png",
                dpi=200,
            ),
            # from the side: z along the beam, y up, likewise; y stretched, or the drop of 0.42 m
            # over 160 m would not show; the guide segments of the S-bender look like parallelograms.
            # Without the detector, which would cover the choppers before the sample
            cli.save_figure(
                draw_instrument(
                    mcstas_instr,
                    equal_aspect=False,
                    labels=labels,
                    opacity=0.5,
                    projection="zy",
                    index_max=detector,
                    limits=[-25.0, 185.0, -1.4, 0.9],  # along, then up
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
                    limits=[-1.0, 1.3, -1.3, 0.8],
                    width=1000,
                    height=1000,
                ),
                folder / "overview_along_beam.png",
                dpi=150,
            ),
            # the end of the beamline and the detector, from above and from the side, at the same
            # scale on both axes: from 155 m, before the choppers, to 2.5 m past the detector
            cli.save_figure(
                draw_instrument(
                    mcstas_instr,
                    labels=labels,
                    opacity=0.5,
                    projection="zx",
                    limits=[155.0, 166.0, -2.6, 4.9],  # along, then across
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
                    opacity=0.3,  # through the panels of the detector
                    projection="zy",
                    limits=[155.0, 166.0, -3.1, 2.3],  # along, then up
                    width=1600,
                    height=1000,
                ),
                folder / "overview_sample_side.png",
                dpi=150,
            ),
        ]


def write_repository_instr(folder: Path) -> Path:
    """Write ``CSPEC_main.instr`` for the ESS repository of CSPEC, with its test.

    The instrument is :class:`.CSPEC` at its default parameters, named ``CSPEC_main``, the main
    instrument of the repository, ``<PROJECT>_main``. The test is the total of
    ``sample_monitor`` with the source masked, from a run of 1e7 neutrons, as
    :func:`.write_tested_instr` writes it.

    Returns
    -------
    :
        The file, ``folder/CSPEC_main.instr``.
    """
    cspec = define_instrument()
    cspec.name = "CSPEC_main"  # the file of the repository, not that of mcdgs
    # the source masked by the choppers: at 1e6 neutrons, the default of mctest, the sample
    # monitor sees about 7400 neutrons, 1.9 % from seed to seed, against 140 and 13 % with the
    # plain source, which puts 5 runs in 30 outside the 20 % mctest allows; the expected total
    # from 1e7, three times more precise than the runs of mctest
    parameters = {"source_masked": 1}
    return write_tested_instr(cspec, folder, "sample_monitor", 1e7, parameters=parameters)


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
