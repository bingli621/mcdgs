"""Diffraction from an Al2O3 powder on CSPEC: its Debye-Scherrer rings, in (Qx, Qz) and in |Q|.

:class:`CSPECWithAl2O3` runs from the beam file of :mod:`.diagnostics.cspec.diffraction`, which does
not depend on the sample, and is reduced as the crystal there. The powder scatters elastically only,
so every neutron in the arrival window of its sub-pulse counts. Each sub-pulse has its own ki: its
Bragg neutrons lie where its circle of radius ki, through the origin, crosses the rings of the
powder, of radius 2π / d.

:mod:`.diagnostics.powder_diffraction` reduces the patterns in |Q| and the views of the detector,
and :mod:`.diagnostics.powder_intensities` sets the integrated Bragg lines beside those the
structure and the beam give.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.cspec.powder_diffraction [--simulate]
"""

from pathlib import Path

import scipp as sc

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.cspec import sample_runs as runs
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
from mcdgs.diagnostics.sample_beams import run_folders
from mcdgs.instruments.cspec.detectors import detector_window
from mcdgs.instruments.cspec.model import CSPEC, CSPECCtrlParams
from mcdgs.mcstas import Simulation
from mcdgs.samples import al2o3

NAME = "cspec_powder_diffraction"
FROM_SAMPLE = f"{NAME}_run_from_sample"  # the run folder, sample_pos -> detector
SAMPLE_SPLIT = 10  # McStas SPLIT on the powder: each neutron reaching it is repeated this often
# the color scale spans this many decades below the highest bin, two fewer than for T-Rex: the
# highest bin, where the arcs of all the sub-pulses meet near the origin, is only about two decades
# above the incoherent arcs, which a deeper scale would lift into cyan and green
LOG_DECADES = 2
QY_HALF_WIDTH = 0.25  # 1/Å: the (Qx, Qz) plane keeps the neutrons with |Qy| below this


# --8<-- [start:instrument]
class CSPECWithAl2O3(runs.CSPECWithTimingMonitor):
    """CSPEC with an Al2O3 powder, from the source to the detector panels.

    The powder is that of :func:`.al2o3`, its Bragg cones within ``d_phi`` of the horizontal
    plane, the height of the window of :func:`.cspec.detectors.detector_window`,
    split ``SAMPLE_SPLIT`` times. ``mc_monitor`` is :func:`.sample_runs.timing_monitor`, with
    finer time bins, to time each sub-pulse.
    """

    name = "cspec_al2o3"  # the McStas instrument name

    def __init__(self, ctrl_params: CSPECCtrlParams) -> None:
        sample = al2o3(name="sample", d_phi=detector_window()["focus_ah"], split=SAMPLE_SPLIT)
        super().__init__(sample=sample, ctrl_params=ctrl_params)


def define_instrument() -> CSPECWithAl2O3:
    """Return the instrument of this diagnostic: :class:`CSPECWithAl2O3` at its defaults."""
    ctrl_params = CSPECCtrlParams(source_masked=True)  # the defaults, with the masked source
    return CSPECWithAl2O3(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def simulate(seed: int = runs.SAMPLE_SEED) -> tuple[Path, Path]:
    """Run :class:`CSPECWithAl2O3` in McStas, from the shared beam at ``sample_pos``.

    The first part is the beam the diagnostics share, of :func:`.sample_runs.beam_run`, the one
    of :mod:`.diagnostics.cspec.diffraction`: made only if it is not there yet. The second runs
    every neutron of it through the powder to the panels, into ``FROM_SAMPLE`` in the runs
    folder of :meth:`.Workspace.find`, and replaces an earlier run.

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
    beam = runs.beam_run(instrument.ctrl_params)  # made only if it is not there yet
    # sample_pos -> detector, from the beam file, in the frame of sample_pos: the beam frame
    from_sample = Simulation(instrument).run_from_arm(
        instrument.sample_pos, folder_name=FROM_SAMPLE, beam_run=beam.name, seed=seed
    )
    return beam.folder, from_sample.folder


def reduce_runs(
    to_sample: str | Path | None = None, from_sample: str | Path | None = None
) -> tuple[sc.DataArray, sc.DataArray, sc.DataArray, sc.DataArray]:
    """Reduce the two parts of a McStas run of :func:`simulate`, without running McStas.

    Every pixel is kept: the direct beam passes between the two panels closest to it.

    Parameters
    ----------
    to_sample, from_sample:
        The run to the sample and the run of :func:`simulate`. If ``None``, the
        ``TO_SAMPLE`` of :mod:`.diagnostics.cspec.diffraction` and ``FROM_SAMPLE``, in the runs
        folder of :meth:`.Workspace.find`.

    Returns
    -------
    :
        The sub-pulses of :func:`.sample_runs.subpulse_timing`, the neutrons of
        :func:`.normalized_events`, the patterns of :func:`.powder_patterns`, from every
        pixel, and the detector views of :func:`.detector_views`.
    """
    instrument = define_instrument()
    to_sample, from_sample = run_folders(
        instrument,
        runs.beam_instrument(instrument.ctrl_params),
        FROM_SAMPLE,
        to_sample,
        from_sample,
    )
    # the first part: the incident energy and the time at the sample of each sub-pulse
    pulses = runs.subpulse_timing_of_run(to_sample, instrument)
    binned = runs.read_detector(from_sample)
    return pulses, *reduce_powder(binned, pulses, runs.pixel_solid_angle(binned))


def bragg_intensities(
    pulses: sc.DataArray, patterns: sc.DataArray, to_sample: str | Path | None = None
) -> sc.DataArray:
    """Integrate each Bragg line of the patterns, beside the intensity the powder should give.

    They are those of :func:`.bragg_lines`, for the powder of :func:`define_instrument` and the
    beam file of the run to the sample.

    Parameters
    ----------
    pulses, patterns:
        The sub-pulses and the patterns of :func:`reduce_runs`.
    to_sample:
        The run to the sample, with its beam file. If ``None``, the ``TO_SAMPLE`` of
        :mod:`.diagnostics.cspec.diffraction`, in the runs folder of :meth:`.Workspace.find`.

    Returns
    -------
    :
        The lines of :func:`.integrated_intensities`, with their expected intensity.
    """
    instrument = define_instrument()
    if to_sample is None:
        to_sample, _ = run_folders(
            instrument, runs.beam_instrument(instrument.ctrl_params), FROM_SAMPLE
        )
    return bragg_lines_of_run(instrument.sample, to_sample, pulses, patterns)


def analyze(
    out: Path | None = None,
    to_sample: str | Path | None = None,
    from_sample: str | Path | None = None,
) -> list[Path]:
    """Reduce the two parts of a McStas run, print the sub-pulses and save their figures.

    It runs no McStas. The figures are ``cspec_powder_diffraction.png``, the (Qx, Qz) plane, and
    with ``_q``, ``_detector`` and ``_intensities``, the patterns in |Q|, the detector views and the
    integrated Bragg lines against the expected ones.

    Parameters
    ----------
    out:
        Folder of the files; by default ``cspec_powder_diffraction`` in the results folder.
    to_sample, from_sample:
        As :func:`reduce_runs`.
    """
    pulses, events, patterns, views = reduce_runs(to_sample, from_sample)
    print_subpulse_table(pulses, events)
    lines = bragg_intensities(pulses, patterns, to_sample)
    print(ratio_summary(lines))

    conditions = define_instrument().running_conditions()
    n = pulses.sizes["subpulse"]
    folder = cli.output_folder(out, NAME, CSPEC.name)
    plane = plot_plane(
        events,
        f"CSPEC, Al2O3 powder: (Qx, Qz) of {n} sub-pulses\n{conditions}",
        qy_half_width=QY_HALF_WIDTH,
        log_decades=LOG_DECADES,
    )
    pattern = plot_powder_patterns(
        patterns,
        f"CSPEC, Al2O3 powder: I(|Q|) of each of {n} sub-pulses\n{conditions}",
        monitor="mc_monitor",
    )
    detector = plot_detector_views(
        views,
        f"CSPEC, Al2O3 powder: detector view of each of {n} sub-pulses\n{conditions}",
        monitor="mc_monitor",
    )
    intensities = plot_integrated_intensities(
        lines,
        patterns,
        f"CSPEC, Al2O3 powder: integrated intensity of each Bragg line of {n} sub-pulses\n"
        f"{conditions}",
        monitor="mc_monitor",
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
