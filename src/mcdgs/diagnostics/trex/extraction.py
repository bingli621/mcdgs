"""T-Rex up to guide 4, the thermal and the cold path, to study the extraction guides.

:class:`Extraction` is the section from the source to the beam monitor after guide 4, at 5.9 m,
with the same components as :class:`.TRex`, but for the band: its source and its beam monitor
keep the widest band, 0.1 to 10 Å, where those of :class:`.TRex` follow ``lambda0``. It also has
the source monitor of :class:`.TRexSource`, at the entrance of guide 1.

:func:`main` compares McStas and tof at the beam monitor, on each path through guide 4. tof has
no guides: every neutron of its pulse reaches the monitor. tof is scaled to the total of McStas at the source monitor, where both see the same
beam, and by ``transmission`` on top of it, so the beam monitor shows what the guides let
through in McStas against that factor. McStas runs twice on each path: once with McStasScript's
diagnostics, the beam after the source, after guide 3 and at the exit of guide 4b, which list
every ray there, so with fewer neutrons; then for its diagram of the intensity before each
component, which also gives the monitors. :func:`main` draws the extraction from above and runs both
paths: without the bender, through guide 4a, and with it, through the bender and guide 4b. Run
the module for it::

    pixi run python -m mcdgs.diagnostics.trex.extraction
"""

from dataclasses import dataclass
from pathlib import Path

from mcdgs.core import InstrParam, Instrument, param
from mcdgs.core.components import (
    Arm,
    ESS_butterfly,
    Guide_gravity,
    Monitor_nD,
    Pol_bender,
    Progress_bar,
)
from mcdgs.diagnostics import cli, compare
from mcdgs.diagnostics.drawing import draw_instrument
from mcdgs.instruments.trex.guides.bispectral import (
    BENDER_ROTATION,
    arm_guide_4,
    bender,
    guide_4a,
    guide_4b,
)
from mcdgs.instruments.trex.guides.extraction import guides_extraction
from mcdgs.instruments.trex.model import TRex
from mcdgs.instruments.trex.monitors import beam_monitor, source_monitor
from mcdgs.instruments.trex.sources import source
from mcdgs.mcstas import (
    McStasScriptDiagnostics,
    Workspace,
    build_mcstas,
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
class ExtractionParams:
    """Control parameters of the extraction section.

    Frozen: change them with ``Extraction.update_params``. Each field's unit and comment are in
    its metadata.

    Parameters
    ----------
    bender_in:
        True uses the bender and the cold guide 4b, False uses the thermal guide 4a.
    b_rot:
        Rotation of the bender about +y, in deg.
    """

    bender_in: bool = param(False, "", "True = bender in, False = bender out")
    b_rot: float = param(BENDER_ROTATION, "deg", "rotation of the cold neutron bender")


DEFAULT_PARAMS = ExtractionParams()  # frozen, so one shared default is safe


class Extraction(Instrument):
    """T-Rex up to guide 4, the thermal and the cold path, and the beam monitor after it.

    Parameters
    ----------
    params:
        Control parameters.
    """

    params_class = ExtractionParams
    name = "trex_extraction"  # the McStas instrument name

    origin: Progress_bar
    source: ESS_butterfly
    source_monitor: Monitor_nD
    arm_nboa: Arm
    guide_1: Guide_gravity
    guide_2: Guide_gravity
    guide_3: Guide_gravity
    arm_guide_4: Arm
    guide_4a: Guide_gravity
    bender: Pol_bender
    guide_4b: Guide_gravity
    beam_monitor: Monitor_nD

    def __init__(self, params: ExtractionParams = DEFAULT_PARAMS) -> None:
        super().__init__(params)
        self.origin = Progress_bar(at=[0, 0, 0])
        self.source = source()  # the widest band, as the beam monitor's default limits
        self.source_monitor = source_monitor()
        self.add_components(guides_extraction())
        self.arm_guide_4 = arm_guide_4()
        self.guide_4a = guide_4a(when="bender_in==0")
        self.bender = bender(when="bender_in==1")
        self.guide_4b = guide_4b(when="bender_in==1")
        self.beam_monitor = beam_monitor()

    @property
    def instr_params(self) -> list[InstrParam]:
        """The McStas instrument parameters: ``bender_in`` as 0 or 1, and ``b_rot``."""
        return [
            InstrParam("bender_in", int(self.params.bender_in), "", "bender in = 1, out = 0"),
            InstrParam("b_rot", self.params.b_rot, "deg", "rotation of the cold neutron bender"),
        ]


def define_instrument(bender_in: bool = False) -> Extraction:
    """Return the instrument of this diagnostic.

    Parameters
    ----------
    bender_in:
        The path through guide 4: True for the bender and guide 4b, False for guide 4a.

    Returns
    -------
    :
        :class:`Extraction` on that path, at the nominal rotation of the bender.
    """
    params = ExtractionParams(bender_in=bender_in)
    return Extraction(params)


# --8<-- [end:instrument]


def main(
    out: Path | None = None,
    ncount: float = 1e7,
    neutrons: int = 1_000_000,
    seed: int = 1,
    transmission: float = 0.2,
) -> list[Path]:
    """Draw the extraction from above, and run and compare both paths through guide 4.

    The view from above is ``trex_extraction_top.png``. Each path, first with the bender out,
    through guide 4a, then with it in, through the bender and guide 4b, runs McStas twice,
    with McStasScript's diagnostics and for its diagram of the intensity, and tof once, and
    draws McStas and tof at the beam monitor. tof has no guides and
    no bender: every neutron of its pulse reaches the beam monitor, and its run is the same on
    both paths. It is scaled to the total of McStas at the source monitor, where both see the
    same beam, and by ``transmission`` on top of it at the beam monitor. The figures of a path
    are ``trex_extraction_bender_out_diagnose.png``, ``trex_extraction_bender_out_intensity.png``
    and ``trex_extraction_bender_out.png``, the comparison, or ``..._in``; its McStas runs go to
    the run folders ``trex_extraction_bender_out`` and ``trex_extraction_bender_out_intensity``.

    Parameters
    ----------
    out:
        Folder of the figures. If ``None``, ``trex_extraction`` in the results folder of
        :meth:`.Workspace.find`.
    ncount:
        Number of McStas neutrons of the run of the diagram and the monitors, on each path. The
        run with the diagnostics has ``DIAGNOSTICS_NCOUNT``.
    seed:
        Seed of the random numbers, of McStas and tof.
    neutrons:
        Number of tof neutrons.
    transmission:
        The factor on tof at the beam monitor, on top of the scale of the source monitor: the
        fraction of the beam the guides would let through, which tof does not model. 0.2 is
        an estimate, close to the 0.17 McStas has with the bender out at the defaults, and the
        0.12 with it in.

    Returns
    -------
    :
        The paths of the view from above, then of the diagnostics, the diagram and the
        comparison of the path with the bender out, then of those with it in.
    """
    figure_folder = cli.output_folder(out, Extraction.name, TRex.name)
    # from above: z along the beam, x across it, 16 x 4 in, within TOP_VIEW_LIMITS; mcdisplay
    # draws every component, whatever its WHEN
    above = define_instrument()
    # a part of T-Rex: built in the folder of T-Rex
    build = Workspace.find(instrument=TRex.name).build_folder(above.name)
    top = draw_instrument(
        build_mcstas(above, input_path=build),
        figure_folder / "trex_extraction_top.png",
        equal_aspect=False,
        projection="zx",
        limits=list(TOP_VIEW_LIMITS),
        width=1600,
        height=400,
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
        diag = McStasScriptDiagnostics(instrument, workfolder=TRex.name)  # a part of T-Rex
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

        fig = compare.plot_comparison(
            comparison, f"T-Rex flux at the beam monitor after guide 4, {path}"
        )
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
