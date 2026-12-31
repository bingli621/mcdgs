"""Diffraction from an Al2O3 powder on T-Rex: its Debye-Scherrer rings, in (Qx, Qz) and in |Q|.

:class:`TRexWithAl2O3` runs in two parts, split at ``sample_pos``, and is reduced as the crystal of
:mod:`.diagnostics.trex.diffraction`. ``slit_mc`` is closed to the size of the powder, so that the
pre-sample monitor counts the beam that reaches it; the beam is then not the one the other
diagnostics share, but one of its own, ``TO_SAMPLE``.

The powder scatters elastically only, so every neutron in the arrival window of its sub-pulse
counts. Each sub-pulse has its own ki: its Bragg neutrons lie where its circle of radius ki, through
the origin, crosses the rings of the powder, of radius 2π / d.
:mod:`.diagnostics.powder_diffraction` reduces the patterns in |Q| and the views of the detector,
and :mod:`.diagnostics.powder_intensities` sets the integrated Bragg lines beside those the
structure and the beam give.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.trex.powder_diffraction [--simulate]
"""

from pathlib import Path

import scipp as sc

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.diffraction import plot_plane, print_subpulse_table
from mcdgs.diagnostics.powder_diffraction import (
    plot_detector_views,
    plot_powder_patterns,
    reduce_powder,
)
from mcdgs.diagnostics.powder_intensities import (
    bragg_lines_of_run,
    plot_integrated_intensities,
    ratio_summary,
)
from mcdgs.diagnostics.sample_beams import run_beam, run_folders
from mcdgs.diagnostics.trex import sample_runs as runs
from mcdgs.diagnostics.trex.solid_angles import detector_window
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
from mcdgs.mcstas import Simulation
from mcdgs.samples import al2o3

NAME = "trex_powder_diffraction"
# the run folder of the first part, the beam through the closed slit: this diagnostic alone
TO_SAMPLE = f"{NAME}_beam"
FROM_SAMPLE = f"{NAME}_run_from_sample"  # that of the second part, sample_pos -> detector
SAMPLE_SPLIT = 10  # McStas SPLIT on the powder: each neutron reaching it is repeated this often
QY_HALF_WIDTH = 0.25  # 1/Å: the (Qx, Qz) plane keeps the neutrons with |Qy| below this
VIEW_HEADROOM = 5.0  # the top of the color scale of the detector views, over the highest bin


# --8<-- [start:instrument]
class TRexWithAl2O3(TRex):
    """T-Rex with an Al2O3 powder, from the source to the banana detector.

    The powder is that of :func:`.al2o3`, its Bragg cones within ``d_phi`` of the horizontal
    plane, the height of the window of :func:`.solid_angles.detector_window`, split
    ``SAMPLE_SPLIT`` times. ``slit_mc`` is closed to the size of the powder: as wide as the
    cylinder, ``2 * radius``, and as high, ``yheight``.
    """

    name = "trex_al2o3"  # the McStas instrument name

    def __init__(self, ctrl_params: TRexCtrlParams) -> None:
        sample = al2o3(name="sample", d_phi=detector_window()["focus_ah"], split=SAMPLE_SPLIT)
        super().__init__(sample=sample, ctrl_params=ctrl_params)
        # the slit, closed to the size of the powder
        self.slit_mc.xmin, self.slit_mc.xmax = -sample.radius, sample.radius
        self.slit_mc.ymin, self.slit_mc.ymax = -sample.yheight / 2, sample.yheight / 2


def define_instrument() -> TRexWithAl2O3:
    """Return the instrument of this diagnostic: :class:`TRexWithAl2O3` at its defaults."""
    ctrl_params = TRexCtrlParams(source_masked=True)  # the defaults, with the masked source
    return TRexWithAl2O3(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def simulate(seed: int = runs.SAMPLE_SEED) -> tuple[Path, Path]:
    """Run :class:`TRexWithAl2O3` in McStas, in two parts split at ``sample_pos``.

    The first part is the beam at ``sample_pos`` through the closed slit, with the monitors of
    the incident energy, into ``TO_SAMPLE``: :func:`.run_beam` of this instrument, with
    :data:`.sample_runs.BEAM_NCOUNT` rays, made only if it is not there yet. The second runs from
    that beam through the powder to the detector, into ``FROM_SAMPLE``, in the runs folder of
    :meth:`.Workspace.find`, and replaces an earlier run.

    Parameters
    ----------
    seed:
        Seed of the random numbers of the second part. The beam has its own,
        :data:`.sample_runs.BEAM_SEED`.

    Returns
    -------
    :
        The folders of the first and the second part.
    """
    instrument = define_instrument()
    beam = run_beam(  # made only if it is not there yet
        instrument, instrument.sample_pos, TO_SAMPLE, runs.BEAM_NCOUNT, runs.BEAM_SEED
    )
    # sample_pos -> detector, from the beam file, in the frame of sample_pos: the beam frame
    from_sample = Simulation(instrument).run_from_arm(
        instrument.sample_pos, folder_name=FROM_SAMPLE, beam_run=beam.name, seed=seed
    )
    return beam.folder, from_sample.folder


def reduce_runs(
    to_sample: str | Path | None = None, from_sample: str | Path | None = None
) -> tuple[sc.DataArray, sc.DataArray, sc.DataArray, sc.DataArray]:
    """Reduce the two parts of a McStas run of :func:`simulate`, without running McStas.

    Parameters
    ----------
    to_sample, from_sample:
        The folders of the first and the second part. If ``None``, ``TO_SAMPLE`` and
        ``FROM_SAMPLE`` in the runs folder of :meth:`.Workspace.find`, where :func:`simulate`
        writes.

    Returns
    -------
    :
        The sub-pulses of :func:`.sample_runs.subpulse_timing`, the neutrons of
        :func:`.normalized_events`, the patterns of :func:`.powder_patterns`, from every
        pixel, and the detector views of :func:`.detector_views`.
    """
    instrument = define_instrument()
    to_sample, from_sample = run_folders(
        instrument, instrument, FROM_SAMPLE, to_sample, from_sample
    )
    # the first part: the incident energy and the time at the sample of each sub-pulse
    pulses = runs.subpulse_timing_of_run(to_sample, instrument)  # as simulate runs it
    binned = runs.read_detector(from_sample)
    return pulses, *reduce_powder(binned, pulses, runs.pixel_solid_angle(binned))


def bragg_intensities(
    pulses: sc.DataArray, patterns: sc.DataArray, to_sample: str | Path | None = None
) -> sc.DataArray:
    """Integrate each Bragg line of the patterns, beside the intensity the powder should give.

    They are those of :func:`.bragg_lines`, for the powder of :func:`define_instrument` and the
    beam file of the first part of the run.

    Parameters
    ----------
    pulses, patterns:
        The sub-pulses and the patterns of :func:`reduce_runs`.
    to_sample:
        The first part of the run, with its beam file. If ``None``, ``TO_SAMPLE`` in the runs
        folder of :meth:`.Workspace.find`.

    Returns
    -------
    :
        The lines of :func:`.integrated_intensities`, with their expected intensity.
    """
    instrument = define_instrument()
    if to_sample is None:
        to_sample, _ = run_folders(instrument, instrument, FROM_SAMPLE)
    return bragg_lines_of_run(instrument.sample, to_sample, pulses, patterns)


def analyze(
    out: Path | None = None,
    to_sample: str | Path | None = None,
    from_sample: str | Path | None = None,
) -> list[Path]:
    """Reduce the two parts of a McStas run, print the sub-pulses and save their figures.

    It runs no McStas. The figures are ``trex_powder_diffraction.png``, the (Qx, Qz) plane, and with
    ``_q``, ``_detector`` and ``_intensities``, the patterns in |Q|, the detector views and the
    integrated Bragg lines against the expected ones.

    Parameters
    ----------
    out:
        Folder of the files; by default ``trex_powder_diffraction`` in the results folder.
    to_sample, from_sample:
        As :func:`reduce_runs`.
    """
    pulses, events, patterns, views = reduce_runs(to_sample, from_sample)
    print_subpulse_table(pulses, events)
    lines = bragg_intensities(pulses, patterns, to_sample)
    print(ratio_summary(lines))

    conditions = define_instrument().running_conditions()
    n = pulses.sizes["subpulse"]
    folder = cli.output_folder(out, NAME, TRex.name)
    plane = plot_plane(
        events,
        f"T-Rex, Al2O3 powder: (Qx, Qz) of {n} sub-pulses\n{conditions}",
        qy_half_width=QY_HALF_WIDTH,
    )
    pattern = plot_powder_patterns(
        patterns,
        f"T-Rex, Al2O3 powder: I(|Q|) of each of {n} sub-pulses\n{conditions}",
        monitor="pre-sample monitor",
    )
    detector = plot_detector_views(
        views,
        f"T-Rex, Al2O3 powder: detector view of each of {n} sub-pulses\n{conditions}",
        monitor="pre-sample monitor",
        headroom=VIEW_HEADROOM,
    )
    intensities = plot_integrated_intensities(
        lines,
        patterns,
        f"T-Rex, Al2O3 powder: integrated intensity of each Bragg line of {n} sub-pulses\n"
        f"{conditions}",
        monitor="pre-sample monitor",
    )
    return [
        cli.save_figure(plane, folder / f"{NAME}.png"),
        cli.save_figure(pattern, folder / f"{NAME}_q.png"),
        cli.save_figure(detector, folder / f"{NAME}_detector.png"),
        cli.save_figure(intensities, folder / f"{NAME}_intensities.png"),
    ]


def main(out: Path | None = None, seed: int = runs.SAMPLE_SEED) -> list[Path]:
    """Run McStas with :func:`simulate`, then reduce and draw it with :func:`analyze`.

    Parameters
    ----------
    out:
        Folder of the figures, as :func:`analyze`.
    """
    to_sample, from_sample = simulate(seed=seed)
    return analyze(out, to_sample, from_sample)


if __name__ == "__main__":
    cli.run_page(__doc__, analyze, main)
