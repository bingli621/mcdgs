"""T-Rex up to guide 4, the thermal and the cold path, to study the extraction guides.

The instrument is the section of :class:`.TRex` up to its beam monitor after guide 4, at 5.9 m, in
the white beam, 0.1 to 10 Å.

:func:`main` compares McStas and tof at the beam monitor on each path: without the bender, through
guide 4a, and with it, through the bender and guide 4b. tof has no guides: it is scaled to McStas at
the source monitor, and by ``transmission`` on top, so the beam monitor shows what the guides let
through against that factor. McStas runs twice on each path: with McStasScript's diagnostics, which
list every ray, so with fewer neutrons, then for its diagram of the intensity before each component,
which also gives the monitors.

Run it::

    pixi run python -m mcdgs.diagnostics.trex.extraction
"""

from dataclasses import dataclass
from pathlib import Path
from typing import Annotated

from mcdgs.core import CtrlParams, Section
from mcdgs.diagnostics import cli, compare
from mcdgs.instruments.trex.guides.bispectral import BENDER_ROTATION
from mcdgs.instruments.trex.model import TRex
from mcdgs.mcstas import (
    McStasScriptDiagnostics,
    built_to_draw,
    draw_instrument,
    read_mcstas_maps,
)
from mcdgs.reduction.binning import monitor_bins
from mcdgs.tof import build_tof, read_tof_maps

# McStas neutrons of the run with McStasScript's diagnostics, which lists every ray at each of its
# three positions: about 180 MB at 1e6
DIAGNOSTICS_NCOUNT = 1e6

# n/s: the range of the intensity axis of McStasScript's diagram, from the source to the beam
# monitor on both paths, about 1e11 to 1e12 n/s at the defaults
DIAGRAM_INTENSITY_LIMITS = (5e10, 1.5e12)

# m: the view from above, z along the beam from the source to the entrance of guide 5 (cell
# B32), just after the beam monitor, then x across it, wide enough for the moderator
TOP_VIEW_LIMITS = (0.0, 5.916, -0.15, 0.15)


# --8<-- [start:instrument]
@dataclass(frozen=True)
class ExtractionCtrlParams(CtrlParams):
    """Control parameters of T-Rex up to its beam monitor."""

    lambda0: Annotated[float | None, "Å", "central wavelength"] = None
    rrm: Annotated[int, "", "repetition rate multiplication factor"] = 0
    bender_in: Annotated[bool, "", "bender in = 1, out = 0"] = False
    b_rot: Annotated[float, "deg", "rotation of the cold neutron bender"] = BENDER_ROTATION


def define_instrument(bender_in: bool = False) -> Section:
    """Return the instrument of this diagnostic: T-Rex up to its beam monitor.

    The bender is at its nominal rotation. The white beam, 0.1 to 10 Å, needs ``rrm`` 0, also
    without a chopper in the section.

    Parameters
    ----------
    bender_in:
        The path through guide 4: True for the bender and guide 4b, False for guide 4a.
    """
    ctrl_params = ExtractionCtrlParams(bender_in=bender_in)
    return Section(
        TRex(), before="arm_start_of_curve", name="trex_extraction", ctrl_params=ctrl_params
    )


# --8<-- [end:instrument]


def main(
    out: Path | None = None,
    ncount: float = 1e7,
    neutrons: int = 1_000_000,
    seed: int = 1,
    transmission: float = 0.2,
) -> list[Path]:
    """Draw the extraction from above, and run and compare both paths through guide 4.

    The view from above is ``trex_extraction_top.png``. The figures of a path are
    ``trex_extraction_bender_out.png``, the comparison of McStas and tof at the beam monitor, and
    with ``_diagnose`` and ``_intensity``, McStasScript's diagnostics and its diagram; or
    ``..._in``. The tof run is the same on both paths.

    Parameters
    ----------
    out:
        Folder of the files; by default ``trex_extraction`` in the results folder.
    ncount:
        Number of McStas neutrons of the run of the diagram and the monitors, on each path. The run
        with the diagnostics has ``DIAGNOSTICS_NCOUNT``.
    transmission:
        The factor on tof at the beam monitor, on top of the scale of the source monitor: 0.2 is an
        estimate, close to the 0.17 McStas has with the bender out at the defaults, and the 0.12
        with it in.
    """
    # from above: z along the beam, x across it, 16 x 4 in, within TOP_VIEW_LIMITS; mcdisplay
    # draws every component, whatever its WHEN
    above = define_instrument()
    figure_folder = cli.output_folder(out, above.name, TRex.name)
    with built_to_draw(above) as mcstas_instr:
        top = cli.save_figure(
            draw_instrument(
                mcstas_instr,
                equal_aspect=False,
                projection="zx",
                limits=list(TOP_VIEW_LIMITS),
                width=1600,
                height=400,
            ),
            figure_folder / "trex_extraction_top.png",
        )
    figures = [top]
    # --8<-- [start:paths]
    # each path through guide 4, with the same McStas and tof runs on its own instrument: first
    # through guide 4a, then through the bender and guide 4b
    for bender_in in (False, True):
        instrument = define_instrument(bender_in)
        path = "bender in, guide 4b" if bender_in else "bender out, guide 4a"
        run_name = f"{instrument.name}_bender_{'in' if bender_in else 'out'}"

        # --8<-- [start:diagnostics]
        # McStasScript's diagnostics: the beam after the source, guide 3 and guide 4b, its
        # profile, wavelength against x, and its spectrum
        diag = McStasScriptDiagnostics(instrument)
        for component in ("source", "guide_3", "guide_4b"):
            diag.add_point(after=component)  # every ray
        diag.add_view("x", "y", bins=100)  # in turbo
        diag.add_view("x", "l", bins=100)
        diag.add_view("l")
        diag.run(run_name, ncount=DIAGNOSTICS_NCOUNT, seed=seed)
        # --8<-- [end:diagnostics]
        figures += [
            cli.save_figure(diag.plot(), figure_folder / f"{run_name}_diagnose.png", dpi=100)
        ]

        # McStasScript's diagram of the components, with the intensity and the rays before
        # each: a McStas run of its own, in a folder of its own, which also holds the monitors
        # --8<-- [start:diagram]
        mcstas_run, fig = diag.run_analysis(
            f"{run_name}_intensity",
            ncount=ncount,
            seed=seed,
            intensity_limits=DIAGRAM_INTENSITY_LIMITS,
        )
        # --8<-- [end:diagram]
        figures += [cli.save_figure(fig, figure_folder / f"{run_name}_intensity.png", dpi=100)]

        # --8<-- [start:scale_tof]
        # at the source monitor, where both models see the same beam: the n/s each tof neutron
        # stands for, the total of McStas over that of tof

        tof_model = build_tof(instrument, neutrons=neutrons, seed=seed)
        tof_run = tof_model.run()

        bins = {
            name: monitor_bins(getattr(instrument, name).bin_limits)
            for name in ("source_monitor", "beam_monitor")
        }
        tof_maps = read_tof_maps(tof_run, bins)
        mcstas_maps = read_mcstas_maps(mcstas_run, bins)
        tof_source, mcstas_source = tof_maps["source_monitor"], mcstas_maps["source_monitor"]
        scale = compare.rescale_tof_to_mcstas(tof_source, mcstas_source)

        # at the beam monitor: tof with that scale, and the transmission of the guides on top
        tof_beam, mcstas_beam = tof_maps["beam_monitor"], mcstas_maps["beam_monitor"]

        comparison = compare.mcstas_vs_tof(
            "beam_monitor", mcstas_beam, tof_beam, ncount, neutrons, scale, transmission
        )
        # --8<-- [end:scale_tof]

        title = f"T-Rex flux at the beam monitor after guide 4, {path}"
        fig = compare.plot_comparison(comparison, f"{title}\n{instrument.running_conditions()}")
        figures += [cli.save_figure(fig, figure_folder / f"{run_name}.png")]

        mcstas_total = mcstas_beam.sum().value
        print(
            f"{path}: McStas total {mcstas_total:.4g} n/s, "
            f"{mcstas_total / mcstas_source.sum().value:.4g} of that at the source, "
            f"{scale:.4g} n/s per tof neutron"
        )
    # --8<-- [end:paths]
    return figures


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
