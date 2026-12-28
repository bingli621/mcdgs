"""Diffraction from a La2Ni7 crystal on LET: the horizontal scattering plane, in (Qx, Qz).

:class:`LETWithLa2Ni7` runs in two parts, split at ``sample_pos``, and is reduced as
:mod:`.diagnostics.let.sample_runs` says. Every neutron in the arrival window of its sub-pulse
counts, whatever its energy transfer: the inelastic scattering is weak next to the Bragg peaks, so
the plane is a diffraction pattern.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.let.diffraction [--simulate]
"""

from pathlib import Path

import scipp as sc

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.diffraction import save_crystal_figures
from mcdgs.diagnostics.let import sample_runs as runs
from mcdgs.diagnostics.sample_beams import run_folders
from mcdgs.instruments.let.model import LET, LETCtrlParams
from mcdgs.mcstas import Simulation
from mcdgs.reduction.inelastic import normalized_events
from mcdgs.samples import la2ni7

NAME = "let_diffraction"
TO_SAMPLE = runs.beam_name(LETCtrlParams())  # the beam the diagnostics share: the first part
FROM_SAMPLE = f"{NAME}_run_from_sample"  # that of the second part, sample_pos -> detector
SAMPLE_SPLIT = 10  # McStas SPLIT on the crystal: each neutron reaching it is repeated this often
LOG_DECADES = 4  # the color scale of the plane spans this many decades below the highest bin


# --8<-- [start:instrument]
class LETWithLa2Ni7(LET):
    """LET with a La2Ni7 crystal, from the source to the banana detector.

    The crystal is that of :func:`.la2ni7`, split ``SAMPLE_SPLIT`` times, absorbing the
    neutrons it does not scatter.
    """

    name = "let_la2ni7"  # the McStas instrument name

    def __init__(self, ctrl_params: LETCtrlParams) -> None:
        sample = la2ni7(name="sample", split=SAMPLE_SPLIT, extend=runs.ABSORB_UNSCATTERED)
        super().__init__(sample=sample, ctrl_params=ctrl_params)


def define_instrument() -> LETWithLa2Ni7:
    """Return the instrument of this diagnostic: :class:`LETWithLa2Ni7` at its defaults."""
    ctrl_params = LETCtrlParams(source_masked=True)  # the defaults, with the masked source
    return LETWithLa2Ni7(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def simulate(seed: int = runs.SAMPLE_SEED) -> tuple[Path, Path]:
    """Run :class:`LETWithLa2Ni7` in McStas, in two parts split at ``sample_pos``.

    The first part is the beam at ``sample_pos`` the diagnostics share, ``TO_SAMPLE``, of
    :func:`.sample_runs.beam_run`: made only if it is not there yet. The second runs from that
    beam through ``sample_monitor`` and the crystal to the banana detector, into
    ``FROM_SAMPLE``, in the runs folder of :meth:`.Workspace.find`, and replaces an earlier run.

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


def reduce_runs(from_sample: str | Path | None = None) -> tuple[sc.DataArray, sc.DataArray]:
    """Reduce the second part of a McStas run of :func:`simulate`, without running McStas.

    The second part holds both what the reduction needs: ``sample_monitor``, before the crystal,
    and the banana detector. Every pixel is kept: the crystal absorbs the direct beam.

    Parameters
    ----------
    from_sample:
        The folder of the second part. If ``None``, ``FROM_SAMPLE`` in the runs folder of
        :meth:`.Workspace.find`, where :func:`simulate` writes.

    Returns
    -------
    :
        The sub-pulses of :func:`.sample_runs.subpulse_timing`, and the neutrons of
        :func:`.normalized_events`.
    """
    instrument = define_instrument()
    _, from_sample = run_folders(
        instrument, runs.beam_instrument(instrument.ctrl_params), FROM_SAMPLE, None, from_sample
    )
    pulses = runs.subpulse_timing_of_run(from_sample, instrument)  # as simulate runs it
    binned = runs.read_detector(from_sample)
    return pulses, normalized_events(binned, pulses, runs.pixel_solid_angle(binned))


def analyze(out: Path | None = None, from_sample: str | Path | None = None) -> list[Path]:
    """Reduce the second part of a McStas run, print the sub-pulses and save their Q maps.

    It runs no McStas. The figures are ``let_diffraction.png``, the (Qx, Qz) plane of
    :func:`.plot_plane`, and ``let_diffraction_qy_qz.png``, the (Qy, Qz) map of each sub-pulse of
    :func:`.plot_vertical_planes`.

    Parameters
    ----------
    out:
        Folder of the files; by default ``let_diffraction`` in the results folder.
    from_sample:
        The folder of the second part, as :func:`reduce_runs`.
    """
    pulses, events = reduce_runs(from_sample)
    return save_crystal_figures(
        pulses,
        events,
        cli.output_folder(out, NAME, LET.name),
        NAME,
        "LET",
        define_instrument().running_conditions(),
        LOG_DECADES,
    )


def main(out: Path | None = None, seed: int = runs.SAMPLE_SEED) -> list[Path]:
    """Run McStas with :func:`simulate`, then reduce and draw it with :func:`analyze`.

    Parameters
    ----------
    out:
        Folder of the figures, as :func:`analyze`.
    """
    _, from_sample = simulate(seed=seed)
    return analyze(out, from_sample)


if __name__ == "__main__":
    cli.run_page(__doc__, analyze, main)
