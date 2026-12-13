"""The S(Q, E) of a powder magnon in every sub-pulse of T-Rex at 1 Å, RR, bender out.

:mod:`.diagnostics.trex.powder_magnon_middle` at ``LAMBDA0`` instead of its 2 Å, as
:mod:`.diagnostics.trex.elastic_resolution_incoherent_short` has its vanadium: the same
instrument, :class:`.TRexPowderMagnon`, the same two runs split at ``sample_pos``, and the same
reduction and figures, into the folders and files of ``NAME``. It runs in the mode of ``MODES``,
``"RR"``, the narrow slits of the choppers, for high resolution, with the bender out
(``BENDER_IN``), so the beam goes through the thermal guide 4a.

The 12 sub-pulses at 1 Å have an Ei of 217 to 29 meV, about four times those at 2 Å, so the magnon
is one of its own, in reach of them: the same cell of :data:`.MAGNON_A`, so the same zone centers in
|Q|, with a gap of ``MAGNON_GAP`` and a top of ``MAGNON_TOP``, and a line of ``MAGNON_WIDTH``, far
narrower than the narrowest FWHM at 1 Å, 1.5 meV. Its S(|Q|, E) table runs to ``SQW_Q_MAX``,
past 2 ki at the highest Ei, in steps of ``SQW_Q_STEP`` and ``SQW_E_STEP``, in its own file,
:func:`sqw_path`. The maps are binned by ``ENERGY_STEP`` and ``Q_STEP``, and drawn on a color scale
up to the ``MAP_PERCENTILE`` percentile of the bins of the magnon, those of the map of all the
sub-pulses together up to the ``COMBINED_PERCENTILE`` one.

:func:`main` is :func:`simulate`, which runs McStas, then :func:`analyze`, which reduces and
draws. Run it to do both::

    pixi run python -c "from mcdgs.diagnostics.trex.powder_magnon_short import main; main()"

Running the module only reduces the runs again, without McStas, with :func:`analyze`::

    pixi run python -m mcdgs.diagnostics.trex.powder_magnon_short
"""

from pathlib import Path

import matplotlib.pyplot as plt
import scipp as sc

from mcdgs.diagnostics import cli
from mcdgs.diagnostics import elastic_resolution as resolution
from mcdgs.diagnostics.powder_magnon import (
    plot_combined_magnon_map,
    plot_magnon_maps,
    plot_time_distance,
)
from mcdgs.diagnostics.trex import sample_runs as runs
from mcdgs.diagnostics.trex.powder_magnon_middle import (
    INCOHERENT,
    TIME_DISTANCE_MONITOR,
    TRexPowderMagnon,
)
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.model import Params, TRex
from mcdgs.mcstas import Simulation, Workspace
from mcdgs.reduction.inelastic import normalized_events
from mcdgs.samples import write_magnon_sqw

NAME = "trex_powder_magnon_short"
SQW_NAME = "trex_powder_magnon_short.sqw"  # in the builds folder of the workspace
LAMBDA0 = 1.0  # Å, the central wavelength
MODES: tuple[Mode, ...] = ("RR",)  # high resolution
BENDER_IN = False  # the thermal guide 4a, not the bender and the cold guide 4b
# McStas rays of the first part, from the masked source: 4 times those at 2 and 3 Å, since the
# powder transmits most of the neutrons of the lower Ei, which reach little of its table
NCOUNT = 2e10
# the magnon: a gap of MAGNON_GAP at Q = 0, up to MAGNON_TOP at the corner of the zone
MAGNON_GAP = 5.0  # meV
MAGNON_TOP = 100.0  # meV
MAGNON_JS = (MAGNON_TOP - MAGNON_GAP) / 24  # meV: the band is 24 JS wide
MAGNON_WIDTH = 0.1  # meV, the σ of the line: far below the narrowest FWHM at 1 Å, 1.5 meV
SQW_Q_MAX = 24.0  # 1/Å, past the largest |Q| of the highest Ei, 217 meV, on the gain side
SQW_Q_STEP = 0.05  # 1/Å
SQW_E_STEP = 0.05  # meV, finer than the line
ENERGY_STEP = 1.0  # meV, the bin width in E of the maps
Q_STEP = 0.1  # 1/Å, the bin width in |Q| of the maps
# the top of the color scale, as a percentile of the bins with neutrons: below the direct beam,
# in the few bins at E = 0 and the smallest |Q|
MAP_PERCENTILE = 99.0
# that of the map of all the sub-pulses together: lower, below the noise where only the highest
# Ei reach, above about 15 1/Å, so that the band fills the scale; its model keeps MAP_PERCENTILE
COMBINED_PERCENTILE = 95.0
MAP_COLUMNS = 4  # the panels in each row: the 12 sub-pulses in 3 rows of 4


def sqw_path(workspace: Workspace | None = None) -> Path:
    """Return the S(|Q|, E) file of the powder: ``SQW_NAME`` in the builds folder.

    McStas reads it from the folder it runs in, so the path is absolute.

    Parameters
    ----------
    workspace:
        The workspace of the instrument. If ``None``, :meth:`.Workspace.find` of its workfolder.
    """
    workspace = Workspace.find(instrument=TRex.name) if workspace is None else workspace
    return (workspace.builds_folder / SQW_NAME).resolve()


def write_sqw(path: str | Path) -> Path:
    """Write the S(|Q|, E) of the magnon of this diagnostic with :func:`.write_magnon_sqw`.

    The magnon has ``MAGNON_JS``, ``MAGNON_GAP`` and ``MAGNON_WIDTH``; the table runs to
    ``SQW_Q_MAX`` in steps of ``SQW_Q_STEP`` and ``SQW_E_STEP``, with the Bragg rings of the
    cell.

    Parameters
    ----------
    path:
        The file to write; its folder is created.

    Returns
    -------
    :
        The path of the file.
    """
    return write_magnon_sqw(
        path,
        js=MAGNON_JS,
        gap=MAGNON_GAP,
        width=MAGNON_WIDTH,
        q_max=SQW_Q_MAX,
        q_step=SQW_Q_STEP,
        e_step=SQW_E_STEP,
        rings=True,
    )


# --8<-- [start:instrument]
def define_instrument(mode: Mode = "RR") -> TRexPowderMagnon:
    """Return the instrument: :class:`.TRexPowderMagnon` at ``LAMBDA0``, with the bender out.

    The powder reads the S(|Q|, E) file of :func:`sqw_path`.

    Parameters
    ----------
    mode:
        The slits of the pulse-shaping and monochromatic choppers: ``"RR"``, the default, for
        high resolution, ``"FF"`` for high flux, or ``"RF"`` or ``"FR"`` between.

    Examples
    --------
    >>> define_instrument().params.lambda0
    1.0
    >>> define_instrument().params.bender_in
    False
    """
    # the defaults otherwise, in the mode
    params = Params(mode=mode, lambda0=LAMBDA0, bender_in=BENDER_IN)
    return TRexPowderMagnon(params=params, sqw_file=sqw_path())


# --8<-- [end:instrument]


def run_names(mode: Mode) -> tuple[str, str]:
    """Return the run folders of a mode: the part to ``sample_pos``, and the part from it.

    Examples
    --------
    >>> run_names("RR")[0]
    'trex_powder_magnon_short_rr_run_to_sample'
    """
    return f"{NAME}_{mode.lower()}_run_to_sample", f"{NAME}_{mode.lower()}_run_from_sample"


def simulate(
    ncount: float = NCOUNT,
    seed: int = 1,
    modes: tuple[Mode, ...] = MODES,
    beam: bool = True,
) -> dict[Mode, tuple[Path, Path]]:
    """Write the S(|Q|, E) of the powder, then run the instrument in each mode.

    As :func:`.trex.powder_magnon_long.simulate`, with the file of :func:`write_sqw` at
    :func:`sqw_path`, into the folders of :func:`run_names`.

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
    write_sqw(sqw_path())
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
    mode: Mode = "RR", to_sample: str | Path | None = None, from_sample: str | Path | None = None
) -> tuple[sc.DataArray, sc.DataArray, sc.DataArray]:
    """Reduce the two parts of a McStas run of :func:`simulate` to S(Q, E), without McStas.

    As :func:`.trex.powder_magnon_middle.reduce_runs`, with every pixel, binned by ``ENERGY_STEP``
    and ``Q_STEP``; and, from the same neutrons, the S(Q, E) of all the sub-pulses together, of
    :func:`.combined_q_e_map`: their neutrons pooled, then normalized once by the flux times the
    coverage of every sub-pulse, not the maps of the sub-pulses added.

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
        :func:`.q_e_maps`, and the map of :func:`.combined_q_e_map`, from every pixel.
    """
    workspace = Workspace.find(instrument=TRex.name)
    to_name, from_name = run_names(mode)
    to_sample = Path(to_sample or workspace.run_folder(to_name))
    from_sample = Path(from_sample or workspace.run_folder(from_name))
    pulses = runs.subpulse_timing_of_run(to_sample, define_instrument(mode))
    binned = runs.read_detector(from_sample)  # every pixel: the low |Q| is close to the beam
    pixels = runs.pixel_solid_angle(binned)
    events = normalized_events(binned, pulses, pixels)
    two_theta = resolution.two_theta(binned)
    maps = resolution.q_e_maps(
        events, pulses, two_theta, pixels, energy_step=ENERGY_STEP, q_step=Q_STEP
    )
    combined = resolution.combined_q_e_map(
        events, pulses, two_theta, pixels, energy_step=ENERGY_STEP, q_step=Q_STEP
    )
    return pulses, maps, combined


def analyze(out: Path | None = None, modes: tuple[Mode, ...] = MODES) -> list[Path]:
    """Reduce the runs of each mode and draw the S(Q, E) of all its sub-pulses.

    As :func:`.trex.powder_magnon_middle.analyze`, with the band of the magnon of this
    diagnostic over the maps, into the files of ``NAME``: ``trex_powder_magnon_short_m_sqe.png``,
    ``trex_powder_magnon_short_m_combined_sqe.png``, from :func:`.plot_combined_magnon_map`, the
    sub-pulses together, and ``trex_powder_magnon_short_m_time_distance.png``, ``m`` the mode in
    lower case.

    Parameters
    ----------
    out:
        Folder of the files. If ``None``, ``trex_powder_magnon_short`` in the results folder of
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
            f"T-Rex, a powder magnon: S(Q, E) of each of the {pulses.sizes['subpulse']} "
            f"sub-pulses\n{conditions} · bender out",
            js=MAGNON_JS,
            gap=MAGNON_GAP,
            percentile=MAP_PERCENTILE,
            columns=MAP_COLUMNS,
        )
        files.append(cli.save_figure(fig, folder / f"{NAME}_{mode.lower()}_sqe.png"))
        plt.close(fig)
        fig = plot_combined_magnon_map(
            combined,
            maps,
            f"T-Rex, a powder magnon: S(Q, E) of all the {pulses.sizes['subpulse']} sub-pulses "
            f"together\n{conditions} · bender out",
            js=MAGNON_JS,
            gap=MAGNON_GAP,
            percentile=COMBINED_PERCENTILE,
            model_percentile=MAP_PERCENTILE,
            rings=True,
            incoherent=INCOHERENT,
        )
        files.append(cli.save_figure(fig, folder / f"{NAME}_{mode.lower()}_combined_sqe.png"))
        plt.close(fig)
        fig = plot_time_distance(
            instrument,
            TIME_DISTANCE_MONITOR,
            "T-Rex, a powder magnon: from pre_sample_monitor to the detector",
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
