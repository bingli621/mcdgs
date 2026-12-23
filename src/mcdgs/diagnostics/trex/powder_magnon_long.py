"""The S(Q, E) of the powder magnon of CSPEC in every sub-pulse of T-Rex at 3 Å, bender in.

:mod:`.diagnostics.trex.powder_magnon_middle` at ``LAMBDA0`` instead of its 2 Å, with the bender
in, as :mod:`.diagnostics.trex.elastic_resolution_incoherent_long` has its vanadium: the same
instrument, :class:`.TRexPowderMagnon`, the same modes of ``MODES``, the same two runs split at
``sample_pos`` in each mode, and the same reduction and figures, into the folders and files of
``NAME``. Two parameters change: ``lambda0``, to which the choppers are phased and whose band the
source simulates, and ``bender_in``, so the beam goes through the bender and the cold guide 4b
instead of the thermal guide 4a.

The sub-pulses have about half the Ei of those at 2 Å, 15 to 6 meV, close to those of CSPEC, so
the powder is that of :mod:`.diagnostics.cspec.powder_magnon`, so that the two instruments can be
compared: the same cylinder, the same cell, and the same magnon, from its gap of
:data:`.cspec.powder_magnon.MAGNON_GAP` to :data:`.cspec.powder_magnon.MAGNON_TOP`, in the same
S(|Q|, E) table, written into the workspace of T-Rex, :func:`sqw_path`. Only the height it scatters into is that of
T-Rex, the window of :func:`.solid_angles.detector_window`. The maps are binned as those of CSPEC,
by ``ENERGY_STEP`` and ``Q_STEP``, and drawn on a color scale up to the ``MAP_PERCENTILE``
percentile of the bins.

:func:`main` is :func:`simulate`, which runs McStas, then :func:`analyze`, which reduces and
draws. Run it to do both::

    pixi run python -c "from mcdgs.diagnostics.trex.powder_magnon_long import main; main()"

Running the module only reduces the runs again, without McStas, with :func:`analyze`::

    pixi run python -m mcdgs.diagnostics.trex.powder_magnon_long

With ``--simulate``, it runs :func:`main` instead, McStas first.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import scipp as sc

from mcdgs.diagnostics import cli
from mcdgs.diagnostics import elastic_resolution as resolution
from mcdgs.diagnostics.cspec import powder_magnon as cspec
from mcdgs.diagnostics.powder_magnon import (
    plot_combined_magnon_map,
    plot_magnon_maps,
    plot_time_distance,
)
from mcdgs.diagnostics.sample_beams import run_folders
from mcdgs.diagnostics.trex import sample_runs as runs
from mcdgs.diagnostics.trex.powder_magnon_middle import (
    INCOHERENT,
    MODES,
    TIME_DISTANCE_MONITOR,
    TRexPowderMagnon,
)
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.model import Params, TRex
from mcdgs.mcstas import Simulation, Workspace
from mcdgs.reduction.inelastic import normalized_events

NAME = "trex_powder_magnon_long"
LAMBDA0 = 3.0  # Å, the central wavelength
BENDER_IN = True  # the bender and the cold guide 4b, not the thermal guide 4a
ENERGY_STEP = cspec.ENERGY_STEP  # meV, the bin width in E of the maps, as CSPEC
Q_STEP = cspec.Q_STEP  # 1/Å, the bin width in |Q| of the maps, as CSPEC
# the top of the color scale, as a percentile of the bins with neutrons: below the direct beam,
# at E = 0 and the smallest |Q|, and the rows that frame overlap fills at the edges of the windows
MAP_PERCENTILE = 98.0


def sqw_path() -> Path:
    """Return the S(|Q|, E) file of the powder: the table of CSPEC, in the inputs of T-Rex.

    It is :func:`.cspec.powder_magnon.sqw_path` in the workspace of T-Rex, so T-Rex writes and
    reads its own copy, never the one in the workspace of CSPEC.
    """
    return cspec.sqw_path(Workspace.find(instrument=TRex.name))


# --8<-- [start:instrument]
def define_instrument(mode: Mode = "FF") -> TRexPowderMagnon:
    """Return the instrument: :class:`.TRexPowderMagnon` at ``LAMBDA0``, with the powder of CSPEC.

    The bender is in, and the powder reads the S(|Q|, E) file of :func:`sqw_path`.

    Parameters
    ----------
    mode:
        The slits of the pulse-shaping and monochromatic choppers: ``"FF"``, the default, for
        high flux, ``"RR"`` for high resolution, or ``"RF"`` or ``"FR"`` between.

    Examples
    --------
    >>> define_instrument().params.lambda0
    3.0
    >>> define_instrument().params.bender_in
    True
    """
    # the defaults otherwise, in the mode
    params = Params(mode=mode, lambda0=LAMBDA0, bender_in=BENDER_IN, source_masked=True)
    return TRexPowderMagnon(params=params, sqw_file=sqw_path())


# --8<-- [end:instrument]


def run_names(mode: Mode) -> tuple[str, str]:
    """Return the run folders of a mode: the beam at ``sample_pos``, and the part from it.

    The beam is the one the diagnostics share, :func:`.sample_runs.beam_name`.

    Examples
    --------
    >>> run_names("FF")
    ('trex_beam_3A_ff_bender_in', 'trex_powder_magnon_long_ff_run_from_sample')
    """
    return runs.beam_name(define_instrument(mode).params), f"{NAME}_{mode.lower()}_run_from_sample"


def simulate(
    seed: int = runs.SAMPLE_SEED, modes: tuple[Mode, ...] = MODES
) -> dict[Mode, tuple[Path, Path]]:
    """Write the S(|Q|, E) of the powder of CSPEC, then run the instrument in each mode.

    As :func:`.trex.powder_magnon_middle.simulate`, with the file of
    :func:`.cspec.powder_magnon.write_sqw`, with the Bragg rings of the cell, at
    :func:`sqw_path`, into the
    folders of :func:`run_names`.

    Parameters
    ----------
    seed:
        Seed of the random numbers of the second part, in every mode. The beam has its own,
        :data:`.sample_runs.BEAM_SEED`.
    modes:
        The modes to run.

    Returns
    -------
    :
        The folders of the first and the second part, by mode.
    """
    cspec.write_sqw(sqw_path())
    folders = {}
    for mode in modes:
        instrument = define_instrument(mode)
        beam = runs.beam_run(instrument.params)  # made only if it is not there yet
        from_sample = Simulation(instrument).run_from_arm(
            instrument.sample_pos, folder_name=run_names(mode)[1], beam_run=beam.name, seed=seed
        )
        folders[mode] = (beam.folder, from_sample.folder)
    return folders


def reduce_runs(
    mode: Mode = "FF", to_sample: str | Path | None = None, from_sample: str | Path | None = None
) -> tuple[sc.DataArray, sc.DataArray, sc.DataArray]:
    """Reduce the two parts of a McStas run of :func:`simulate` to S(Q, E), without McStas.

    As :func:`.trex.powder_magnon_middle.reduce_runs`, with every pixel, binned by ``ENERGY_STEP``
    and ``Q_STEP``.

    Parameters
    ----------
    mode:
        The mode of the run.
    to_sample, from_sample:
        The folders of the first and the second part. If ``None``, those of :func:`run_names`
        in the runs folder of :meth:`.Workspace.find`, where :func:`simulate` writes.

    Returns
    -------
    :
        The sub-pulses of :func:`.sample_runs.subpulse_timing`, the maps of
        :func:`.q_e_maps`, and the map of all the sub-pulses together of
        :func:`.combined_q_e_map`, from every pixel.
    """
    instrument = define_instrument(mode)
    to_sample, from_sample = run_folders(
        instrument,
        runs.beam_instrument(instrument.params),
        run_names(mode)[1],
        to_sample,
        from_sample,
    )
    pulses = runs.subpulse_timing_of_run(to_sample, instrument)
    binned = runs.read_detector(from_sample)  # every pixel: the low |Q| is close to the beam
    pixels = runs.pixel_solid_angle(binned)
    events = normalized_events(binned, pulses, pixels)
    maps = resolution.q_e_maps(
        events,
        pulses,
        resolution.two_theta(binned),
        pixels,
        energy_step=ENERGY_STEP,
        q_step=Q_STEP,
    )
    combined = resolution.combined_q_e_map(
        events,
        pulses,
        resolution.two_theta(binned),
        pixels,
        energy_step=ENERGY_STEP,
        q_step=Q_STEP,
    )
    return pulses, maps, combined


def analyze(out: Path | None = None, modes: tuple[Mode, ...] = MODES) -> list[Path]:
    """Reduce the runs of each mode and draw the S(Q, E) of all its sub-pulses.

    As :func:`.trex.powder_magnon_middle.analyze`, with the band of the magnon of CSPEC over the
    maps, into the files of ``NAME``: ``trex_powder_magnon_long_m_sqe.png``,
    ``trex_powder_magnon_long_m_combined_sqe.png``, from :func:`.plot_combined_magnon_map`,
    the sub-pulses together, and ``trex_powder_magnon_long_m_time_distance.png``, ``m`` the
    mode in lower case.

    Parameters
    ----------
    out:
        Folder of the files. If ``None``, ``trex_powder_magnon_long`` in the results folder of
        :meth:`.Workspace.find`.
    modes:
        The modes to reduce, whose runs :func:`simulate` made.

    Returns
    -------
    :
        The paths of the files.
    """
    folder = cli.output_folder(out, NAME, TRex.name)
    files = []
    for mode in modes:
        instrument = define_instrument(mode)
        pulses, maps, combined = reduce_runs(mode)
        conditions = instrument.running_conditions()
        fig = plot_magnon_maps(
            maps,
            f"T-Rex, the powder magnon of CSPEC: S(Q, E) of each of the "
            f"{pulses.sizes['subpulse']} sub-pulses\n{conditions} · bender in",
            js=cspec.MAGNON_JS,
            gap=cspec.MAGNON_GAP,
            percentile=MAP_PERCENTILE,
        )
        files.append(cli.save_figure(fig, folder / f"{NAME}_{mode.lower()}_sqe.png"))
        plt.close(fig)
        fig = plot_combined_magnon_map(
            combined,
            maps,
            f"T-Rex, the powder magnon of CSPEC: S(Q, E) of all the "
            f"{pulses.sizes['subpulse']} sub-pulses together\n{conditions} · bender in",
            js=cspec.MAGNON_JS,
            gap=cspec.MAGNON_GAP,
            percentile=MAP_PERCENTILE,
            rings=True,
            incoherent=INCOHERENT,
        )
        files.append(cli.save_figure(fig, folder / f"{NAME}_{mode.lower()}_combined_sqe.png"))
        plt.close(fig)
        fig = plot_time_distance(
            instrument,
            TIME_DISTANCE_MONITOR,
            "T-Rex, the powder magnon of CSPEC: from pre_sample_monitor to the detector",
        )
        files.append(cli.save_figure(fig, folder / f"{NAME}_{mode.lower()}_time_distance.png"))
        plt.close(fig)
    return files


def main(out: Path | None = None, seed: int = runs.SAMPLE_SEED) -> list[Path]:
    """Run McStas in every mode with :func:`simulate`, then reduce and draw with :func:`analyze`.

    Parameters
    ----------
    out:
        Folder of the files, as :func:`analyze`.
    seed:
        As :func:`simulate`.

    Returns
    -------
    :
        The paths of the files.
    """
    simulate(seed=seed)
    return analyze(out)


if __name__ == "__main__":
    args = cli.parse_args(__doc__)
    if args.simulate:
        main(out=args.out)  # McStas, then the reduction
    else:
        analyze(out=args.out)  # the reduction of the runs already there, without McStas
