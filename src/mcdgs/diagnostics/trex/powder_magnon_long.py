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
from mcdgs.diagnostics.trex import sample_runs as runs
from mcdgs.diagnostics.trex.powder_magnon_middle import (
    INCOHERENT,
    MODES,
    NCOUNT,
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
    """Return the S(|Q|, E) file of the powder: the table of CSPEC, in the builds of T-Rex.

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
    params = Params(mode=mode, lambda0=LAMBDA0, bender_in=BENDER_IN)
    return TRexPowderMagnon(params=params, sqw_file=sqw_path())


# --8<-- [end:instrument]


def run_names(mode: Mode) -> tuple[str, str]:
    """Return the run folders of a mode: the part to ``sample_pos``, and the part from it.

    Examples
    --------
    >>> run_names("FF")[0]
    'trex_powder_magnon_long_ff_run_to_sample'
    """
    return f"{NAME}_{mode.lower()}_run_to_sample", f"{NAME}_{mode.lower()}_run_from_sample"


def simulate(
    ncount: float = NCOUNT,
    seed: int = 1,
    modes: tuple[Mode, ...] = MODES,
    beam: bool = True,
) -> dict[Mode, tuple[Path, Path]]:
    """Write the S(|Q|, E) of the powder of CSPEC, then run the instrument in each mode.

    As :func:`.trex.powder_magnon_middle.simulate`, with the file of
    :func:`.cspec.powder_magnon.write_sqw`, with the Bragg rings of the cell, at
    :func:`sqw_path`, into the
    folders of :func:`run_names`.

    Parameters
    ----------
    ncount:
        Number of McStas rays of the first part, from the masked source. The second part runs
        every neutron of the beam file.
    seed:
        Seed of the random numbers of the first part, in every mode; the second part takes
        ``seed + 1``.
    modes:
        The modes to run.
    beam:
        True runs the first part too. False runs only the second, from the beam file of an
        earlier first part in the folder of :func:`run_names`: the beam at ``sample_pos`` does
        not depend on the sample.

    Returns
    -------
    :
        The folders of the first and the second part, by mode.
    """
    cspec.write_sqw(sqw_path(), rings=True)
    folders = {}
    for mode in modes:
        to_name, from_name = run_names(mode)
        instrument = define_instrument(mode)
        sim = Simulation(instrument)
        if beam:
            to_folder = sim.run_to_arm(
                instrument.sample_pos, folder_name=to_name, ncount=ncount, seed=seed
            ).folder
        else:
            to_folder = Workspace.find(instrument=TRex.name).run_folder(to_name)
        from_sample = sim.run_from_arm(
            instrument.sample_pos, folder_name=from_name, beam_run=to_name, seed=seed + 1
        )
        folders[mode] = (Path(to_folder), from_sample.folder)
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
    workspace = Workspace.find(instrument=TRex.name)
    to_name, from_name = run_names(mode)
    to_sample = Path(to_sample or workspace.run_folder(to_name))
    from_sample = Path(from_sample or workspace.run_folder(from_name))
    pulses = runs.subpulse_timing_of_run(to_sample, define_instrument(mode))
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


def main(out: Path | None = None, ncount: float = NCOUNT, seed: int = 1) -> list[Path]:
    """Run McStas in every mode with :func:`simulate`, then reduce and draw with :func:`analyze`.

    Parameters
    ----------
    out:
        Folder of the files, as :func:`analyze`.
    ncount, seed:
        As :func:`simulate`.

    Returns
    -------
    :
        The paths of the files.
    """
    simulate(ncount=ncount, seed=seed)
    return analyze(out)


if __name__ == "__main__":
    analyze(out=cli.parse_out(__doc__))  # McStas runs only with main
