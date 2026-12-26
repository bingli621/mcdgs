"""Diffraction from a La2Ni7 crystal on CSPEC: the horizontal scattering plane, in (Qx, Qz).

:class:`CSPECWithLa2Ni7` runs in two parts, split at ``sample_pos``, and is reduced as
:mod:`.diagnostics.cspec.sample_runs` says. Every neutron in the arrival window of its sub-pulse
counts, whatever its energy transfer: the inelastic scattering is weak next to the Bragg peaks, so
the plane is a diffraction pattern.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.cspec.diffraction [--simulate]
"""

from pathlib import Path

import scipp as sc

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.cspec import sample_runs as runs
from mcdgs.diagnostics.diffraction import save_crystal_figures
from mcdgs.diagnostics.sample_beams import run_folders
from mcdgs.instruments.cspec.model import CSPEC, CtrlParams
from mcdgs.mcstas import Simulation
from mcdgs.reduction.inelastic import normalized_events
from mcdgs.samples import la2ni7

NAME = "cspec_diffraction"
TO_SAMPLE = runs.beam_name(CtrlParams())  # the beam the diagnostics share: the first part
FROM_SAMPLE = f"{NAME}_run_from_sample"  # that of the second part, sample_pos -> detector
SAMPLE_SPLIT = 10  # McStas SPLIT on the crystal: each neutron reaching it is repeated this often
# the color scale spans this many decades below the highest bin, two fewer than for T-Rex: the
# highest bin, where the arcs of all the sub-pulses meet near the origin, is only about two decades
# above the incoherent arcs, which a deeper scale would lift into cyan and green
LOG_DECADES = 2


# --8<-- [start:instrument]
class CSPECWithLa2Ni7(CSPEC):
    """CSPEC with a La2Ni7 crystal, from the source to the detector panels.

    The crystal is that of :func:`.la2ni7`, split ``SAMPLE_SPLIT`` times. ``mc_monitor`` is
    :func:`.sample_runs.timing_monitor`, with finer time bins, to time each sub-pulse.
    """

    name = "cspec_la2ni7"  # the McStas instrument name

    def __init__(self, ctrl_params: CtrlParams) -> None:
        sample = la2ni7(name="sample", split=SAMPLE_SPLIT)
        super().__init__(sample=sample, ctrl_params=ctrl_params)
        self.mc_monitor = runs.timing_monitor(ctrl_params)  # in its place, with finer time bins


def define_instrument() -> CSPECWithLa2Ni7:
    """Return the instrument of this diagnostic: :class:`CSPECWithLa2Ni7` at its defaults."""
    ctrl_params = CtrlParams(source_masked=True)  # the defaults, with the masked source
    return CSPECWithLa2Ni7(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def simulate(seed: int = runs.SAMPLE_SEED) -> tuple[Path, Path]:
    """Run :class:`CSPECWithLa2Ni7` in McStas, in two parts split at ``sample_pos``.

    The first part is the beam at ``sample_pos`` the diagnostics share, ``TO_SAMPLE``, of
    :func:`.sample_runs.beam_run`, with ``mc_monitor``: made only if it is not there yet. The
    second runs from that beam through the crystal to the detector panels, into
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


def reduce_runs(
    to_sample: str | Path | None = None, from_sample: str | Path | None = None
) -> tuple[sc.DataArray, sc.DataArray]:
    """Reduce the two parts of a McStas run of :func:`simulate`, without running McStas.

    Every pixel is kept: the direct beam passes between the two panels closest to it.

    Parameters
    ----------
    to_sample, from_sample:
        The folders of the first and the second part. If ``None``, ``TO_SAMPLE`` and
        ``FROM_SAMPLE`` in the runs folder of :meth:`.Workspace.find`, where :func:`simulate`
        writes.

    Returns
    -------
    :
        The sub-pulses of :func:`.sample_runs.subpulse_timing`, and the neutrons of
        :func:`.normalized_events`.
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
    pulses = runs.subpulse_timing_of_run(to_sample, instrument)  # as simulate runs it
    binned = runs.read_detector(from_sample)
    return pulses, normalized_events(binned, pulses, runs.pixel_solid_angle(binned))


def analyze(
    out: Path | None = None,
    to_sample: str | Path | None = None,
    from_sample: str | Path | None = None,
) -> list[Path]:
    """Reduce the two parts of a McStas run, print the sub-pulses and save their Q maps.

    It runs no McStas. The figures are ``cspec_diffraction.png``, the (Qx, Qz) plane of
    :func:`.plot_plane`, and ``cspec_diffraction_qy_qz.png``, the (Qy, Qz) map of each sub-pulse of
    :func:`.plot_vertical_planes`.

    Parameters
    ----------
    out:
        Folder of the files; by default ``cspec_diffraction`` in the results folder.
    to_sample, from_sample:
        The folders of the two parts, as :func:`reduce_runs`.
    """
    pulses, events = reduce_runs(to_sample, from_sample)
    return save_crystal_figures(
        pulses,
        events,
        cli.output_folder(out, NAME, CSPEC.name),
        NAME,
        "CSPEC",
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
    to_sample, from_sample = simulate(seed=seed)
    return analyze(out, to_sample, from_sample)


if __name__ == "__main__":
    cli.run_page(__doc__, analyze, main)
