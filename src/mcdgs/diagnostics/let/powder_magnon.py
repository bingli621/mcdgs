"""The S(Q, E) of a powder magnon in every sub-pulse of LET: the resolution across the train.

:class:`LETPowderMagnon` follows :mod:`.diagnostics.cspec.powder_magnon`, with a magnon in reach of
the sub-pulse of ``ei``, 3.7 meV, whose arrival window reaches an energy transfer of 3 meV:
:data:`.MAGNON_2P5_MEV`, whose line is narrower than the resolution of LET at the lowest Ei. The six
sub-pulses reach from 46 to 0.86 meV, so the maps span only ``ENERGY_LIMIT`` and ``Q_LIMIT``, around
the band.

The runs are split at ``sample_pos`` and reduced as :mod:`.diagnostics.let.sample_runs` says;
:mod:`.diagnostics.powder_magnon` draws the maps.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.let.powder_magnon [--simulate]
"""

from pathlib import Path

import matplotlib.pyplot as plt
import scipp as sc

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.let import sample_runs as runs
from mcdgs.diagnostics.magnon import INCOHERENT, MAGNON_2P5_MEV, magnon_sample
from mcdgs.diagnostics.powder_magnon import (
    plot_combined_magnon_map,
    plot_magnon_maps,
    plot_time_distance,
    reduce_magnon,
)
from mcdgs.diagnostics.sample_beams import run_folders
from mcdgs.instruments.let.model import LET, LETCtrlParams
from mcdgs.mcstas import Simulation

NAME = "let_powder_magnon"
MAGNON = MAGNON_2P5_MEV
ENERGY_LIMIT = 3.0  # meV: the maps run from -ENERGY_LIMIT to ENERGY_LIMIT, past the band
Q_LIMIT = 4.0  # 1/Å: and from 0 to Q_LIMIT, past what the sub-pulse of ei reaches
# the top of the color scale, as a percentile of the bins with neutrons, as for CSPEC
MAP_PERCENTILE = 98.0
MAP_COLUMNS = 3  # the six maps in two rows of three
# where the time-distance diagram starts: the monitor after the resolution choppers, the last
# before the sample
TIME_DISTANCE_MONITOR = "monitor6"


# --8<-- [start:instrument]
class LETPowderMagnon(LET):
    """LET with a powder of a magnon, from the source to the banana detector.

    The powder is that of :func:`.magnon_sample`, over the height of the banana. It absorbs the
    neutrons it does not scatter.

    Parameters
    ----------
    sqw_file:
        The S(|Q|, E) file of the powder.
    """

    name = "let_powder_magnon"  # the McStas instrument name

    def __init__(self, ctrl_params: LETCtrlParams, sqw_file: str | Path) -> None:
        sample = magnon_sample(
            sqw_file, d_phi=2 * runs.detector_half_height(), extend=runs.ABSORB_UNSCATTERED
        )
        super().__init__(sample=sample, ctrl_params=ctrl_params)


def define_instrument() -> LETPowderMagnon:
    """Return the instrument of this diagnostic: :class:`LETPowderMagnon` at its defaults."""
    ctrl_params = LETCtrlParams(source_masked=True)  # the defaults, with the masked source
    return LETPowderMagnon(ctrl_params, MAGNON.sqw_path(LET.name))


# --8<-- [end:instrument]


def run_names() -> tuple[str, str]:
    """Return the run folders: the beam at ``sample_pos``, and the part from it.

    The beam is the one the diagnostics share, :func:`.sample_runs.beam_name`.

    Examples
    --------
    >>> run_names()
    ('let_beam_3.7meV', 'let_powder_magnon_run_from_sample')
    """
    return runs.beam_name(define_instrument().ctrl_params), f"{NAME}_run_from_sample"


def simulate(seed: int = runs.SAMPLE_SEED) -> tuple[Path, Path]:
    """Write the S(|Q|, E) of the powder, then run :class:`LETPowderMagnon` in McStas.

    The file is that of ``MAGNON``: McStas reads it when the second part starts. The first part is
    the beam at ``sample_pos`` the diagnostics share, of :func:`.sample_runs.beam_run`, made only if
    it is not there yet; the second runs from that beam through the powder to the banana. Both are
    in the folders of :func:`run_names`; the second replaces the folder of an earlier run.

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
    MAGNON.write_sqw(MAGNON.sqw_path(LET.name))
    instrument = define_instrument()
    beam = runs.beam_run(instrument.ctrl_params)  # made only if it is not there yet
    # sample_pos -> detector, from the beam file, in the frame of sample_pos: the beam frame
    from_sample = Simulation(instrument).run_from_arm(
        instrument.sample_pos, folder_name=run_names()[1], beam_run=beam.name, seed=seed
    )
    return beam.folder, from_sample.folder


def reduce_runs(
    from_sample: str | Path | None = None,
) -> tuple[sc.DataArray, sc.DataArray, sc.DataArray]:
    """Reduce the second part of a McStas run of :func:`simulate` to S(Q, E), without McStas.

    The second part holds both what the reduction needs: ``sample_monitor``, before the powder,
    and the banana. The maps have the bins of ``MAGNON``, up to ``ENERGY_LIMIT``
    and ``Q_LIMIT``. Every pixel is kept: the powder absorbs the direct beam.

    Parameters
    ----------
    from_sample:
        The folder of the second part. If ``None``, that of :func:`run_names` in the runs folder
        of :meth:`.Workspace.find`, where :func:`simulate` writes.

    Returns
    -------
    :
        The sub-pulses of :func:`.sample_runs.subpulse_timing`, the maps of
        :func:`.q_e_maps`, and the map of all the sub-pulses together of
        :func:`.combined_q_e_map`.
    """
    instrument = define_instrument()
    _, from_sample = run_folders(
        instrument, runs.beam_instrument(instrument.ctrl_params), run_names()[1], None, from_sample
    )
    pulses = runs.subpulse_timing_of_run(from_sample, instrument)  # as simulate runs it
    binned = runs.read_detector(from_sample)
    maps, combined = reduce_magnon(
        binned,
        pulses,
        runs.pixel_solid_angle(binned),
        energy_step=MAGNON.energy_step,
        q_step=MAGNON.q_step,
        energy_limit=ENERGY_LIMIT,
        q_limit=Q_LIMIT,
    )
    return pulses, maps, combined


def analyze(out: Path | None = None, from_sample: str | Path | None = None) -> list[Path]:
    """Reduce the run and draw the S(Q, E) of all the sub-pulses, and the time-distance diagram.

    It runs no McStas. The figures are ``let_powder_magnon_sqe.png``, from
    :func:`.plot_magnon_maps`, ``let_powder_magnon_combined_sqe.png``, the sub-pulses together,
    from :func:`.plot_combined_magnon_map`, and ``let_powder_magnon_time_distance.png``, from
    :func:`.plot_time_distance`, which reads the S(|Q|, E) file.

    Parameters
    ----------
    out:
        Folder of the files; by default ``let_powder_magnon`` in the results folder.
    from_sample:
        The folder of the second part, as :func:`reduce_runs`.
    """
    pulses, maps, combined = reduce_runs(from_sample)
    fig = plot_magnon_maps(
        maps,
        f"LET, a powder magnon: S(Q, E) of each of the {pulses.sizes['subpulse']} "
        f"sub-pulses\n{define_instrument().running_conditions()}",
        js=MAGNON.js,
        gap=MAGNON.gap,
        percentile=MAP_PERCENTILE,
        columns=MAP_COLUMNS,
    )
    folder = cli.output_folder(out, NAME, LET.name)
    files = [cli.save_figure(fig, folder / f"{NAME}_sqe.png")]
    plt.close(fig)
    fig = plot_combined_magnon_map(
        combined,
        maps,
        f"LET, a powder magnon: S(Q, E) of all the {pulses.sizes['subpulse']} "
        f"sub-pulses together\n{define_instrument().running_conditions()}",
        js=MAGNON.js,
        gap=MAGNON.gap,
        percentile=MAP_PERCENTILE,
        rings=True,
        incoherent=INCOHERENT,
    )
    files.append(cli.save_figure(fig, folder / f"{NAME}_combined_sqe.png"))
    plt.close(fig)
    fig = plot_time_distance(
        define_instrument(),
        TIME_DISTANCE_MONITOR,
        f"LET, a powder magnon: from {TIME_DISTANCE_MONITOR} to the detector",
    )
    files.append(cli.save_figure(fig, folder / f"{NAME}_time_distance.png"))
    plt.close(fig)
    return files


def main(out: Path | None = None, seed: int = runs.SAMPLE_SEED) -> list[Path]:
    """Run McStas with :func:`simulate`, then reduce and draw with :func:`analyze`.

    Parameters
    ----------
    out:
        Folder of the figures, as :func:`analyze`.
    """
    _, from_sample = simulate(seed=seed)
    return analyze(out, from_sample)


if __name__ == "__main__":
    cli.run_page(__doc__, analyze, main)
