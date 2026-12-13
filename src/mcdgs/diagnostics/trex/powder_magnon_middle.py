"""The S(Q, E) of a powder magnon in every sub-pulse of T-Rex: the resolution across the RRM.

:class:`TRexPowderMagnon` is :class:`.TRex` with the powder of :func:`.powder_magnon` on
``sample_pos``, with the beamstop and the banana detector, as
:mod:`.diagnostics.trex.elastic_resolution_incoherent_short` has its vanadium: the same
cylinder and the same choppers, but at the default ``lambda0`` of :class:`.Params`, 2 Å, so 15
sub-pulses, each with its own incident energy; :mod:`.diagnostics.trex.powder_magnon_long` runs
it at 3 Å. Where vanadium gives one line at E = 0, the
powder gives a dispersive magnon, from its gap of
:data:`.MAGNON_GAP` at small |Q| to the top of its band, :data:`.MAGNON_TOP`. The S(|Q|, E) of
the powder, from :func:`.write_magnon_sqw`, is a band at each |Q| between sharp edges, with a line
far narrower than the resolution: how much each sub-pulse blurs those edges is its resolution,
across E and |Q|. The powder scatters once, within ``d_phi`` of the horizontal plane: the height
of the window of :func:`.solid_angles.detector_window`, which covers the banana detector.

It runs in the mode of ``MODES``, ``"FF"``, the wide slits of the choppers, for high flux; a
caller may pass others. :func:`simulate` writes the S(|Q|, E) file of the powder into the builds
folder of the workspace, :func:`sqw_path`, then runs each mode in two parts, with
:class:`.Simulation`, as the vanadium does: from the source to ``sample_pos``, then from the beam
there through the powder to the detector, into the folders of :func:`run_names`.

The reduction is that of the vanadium (:func:`.elastic_resolution_incoherent_short.reduce_runs`),
but with every pixel, also those close to the beam, which hold the low |Q| of the magnon: the
sub-pulses, the neutrons of each sub-pulse normalized by the solid angle of their pixel and by its
flux, and :func:`.q_e_maps`, S(Q, E) normalized by the coverage of each bin.
:func:`.plot_magnon_maps` draws the 15 maps in one figure, over their whole arrival windows, energy
gain and energy loss, with the edges of the band of the model, :func:`.magnon_band`, over them. The
direct beam that passes the beamstop lands in a few bins at E = 0 and the smallest |Q|, far
brighter than the magnon, so the color scale stops at the ``MAP_PERCENTILE`` percentile of the
bins, below them. :func:`.combined_q_e_map` pools the neutrons of all the sub-pulses, then
normalizes them once by the flux times the coverage of each, and :func:`.plot_combined_magnon_map`
draws that one map. :func:`.plot_time_distance` draws the time-distance diagram of tof from
``TIME_DISTANCE_MONITOR``, ``pre_sample_monitor``, to the detector, where the powder spreads the
arrival times of each sub-pulse over the energy gain and the energy loss.

:func:`main` is :func:`simulate`, which runs McStas, then :func:`analyze`, which reduces and
draws. Run it to do both::

    pixi run python -c "from mcdgs.diagnostics.trex.powder_magnon_middle import main; main()"

Running the module only reduces the runs again, without McStas, with :func:`analyze`::

    pixi run python -m mcdgs.diagnostics.trex.powder_magnon_middle
"""

from pathlib import Path

import matplotlib.pyplot as plt
import scipp as sc

from mcdgs.core.components import Isotropic_Sqw
from mcdgs.diagnostics import cli
from mcdgs.diagnostics import elastic_resolution as resolution
from mcdgs.diagnostics.powder_magnon import (
    plot_combined_magnon_map,
    plot_magnon_maps,
    plot_time_distance,
)
from mcdgs.diagnostics.trex import sample_runs as runs
from mcdgs.diagnostics.trex.solid_angles import detector_window
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.model import DEFAULT_PARAMS, Params, TRex
from mcdgs.mcstas import Simulation, Workspace
from mcdgs.reduction.inelastic import normalized_events
from mcdgs.samples import powder_magnon, write_magnon_sqw
from mcdgs.samples.inelastic.powder import (
    MAGNON_GAP,
    MAGNON_JS,
    MAGNON_SIGMA_COH,
    MAGNON_SIGMA_INC,
)

NAME = "trex_powder_magnon"
SQW_NAME = "powder_magnon.sqw"  # in the builds folder of the workspace
MODES: tuple[Mode, ...] = ("FF",)  # high flux
P_INTERACT = 0.9  # the fraction of the neutrons made to scatter in the powder
SIGMA_INC = MAGNON_SIGMA_INC  # barns per cell: the incoherent line of the powder, elastic
INCOHERENT = SIGMA_INC / MAGNON_SIGMA_COH  # its weight against the coherent S, for the model
SAMPLE_SPLIT = 4  # each neutron of the beam goes through the powder this many times
NCOUNT = 5e9  # McStas rays of the first part, from the masked source
ENERGY_STEP = 0.25  # meV, the bin width in E of the maps
Q_STEP = 0.1  # 1/Å, the bin width in |Q| of the maps
# the top of the color scale, as a percentile of the bins with neutrons: below the direct beam,
# in the few bins at E = 0 and the smallest |Q|, over a million times the band
MAP_PERCENTILE = 99.0
TIME_DISTANCE_MONITOR = "pre_sample_monitor"  # where the time-distance diagram starts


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


# --8<-- [start:instrument]
def sample(sqw_file: str | Path | None = None) -> Isotropic_Sqw:
    """Return the powder of :func:`.powder_magnon`, scattering once towards the detector.

    Besides its table, the magnon and the Bragg rings of :func:`simulate`, it scatters
    incoherently, with ``SIGMA_INC``: elastic, the same in every direction, as vanadium. It
    scatters within ``d_phi`` of the horizontal plane, the height of the window of
    :func:`.solid_angles.detector_window`, and makes ``P_INTERACT`` of the neutrons scatter. Each
    neutron goes through it ``SAMPLE_SPLIT`` times (McStas SPLIT), to fill S(Q, E) more smoothly.

    Parameters
    ----------
    sqw_file:
        Its S(|Q|, E) file. If ``None``, that of :func:`sqw_path`.
    """
    return powder_magnon(
        sqw_path() if sqw_file is None else sqw_file,
        name="sample",
        order=1,
        d_phi=detector_window()["focus_ah"],
        p_interact=P_INTERACT,
        split=SAMPLE_SPLIT,
        sigma_inc=SIGMA_INC,
    )


class TRexPowderMagnon(TRex):
    """T-Rex with a powder of a magnon, from the source to the banana detector.

    The powder is that of :func:`sample`.

    Parameters
    ----------
    params:
        Control parameters.
    source_masked:
        As in :class:`.TRex`. True by default: the masked source of
        :func:`.sources.masked_source` spends the rays where the choppers let neutrons through.
    sqw_file:
        As :func:`sample`.
    """

    name = "trex_powder_magnon"  # the McStas instrument name

    def __init__(
        self,
        params: Params = DEFAULT_PARAMS,
        source_masked: bool = True,
        sqw_file: str | Path | None = None,
    ) -> None:
        super().__init__(sample=sample(sqw_file), params=params, source_masked=source_masked)


def define_instrument(mode: Mode = "FF") -> TRexPowderMagnon:
    """Return the instrument of this diagnostic: :class:`TRexPowderMagnon` at its defaults.

    Parameters
    ----------
    mode:
        The slits of the pulse-shaping and monochromatic choppers: ``"FF"``, the default, for
        high flux, ``"RR"`` for high resolution, or ``"RF"`` or ``"FR"`` between.
    """
    params = Params(mode=mode)  # the default control parameters, in the mode
    return TRexPowderMagnon(params=params)


# --8<-- [end:instrument]


def run_names(mode: Mode) -> tuple[str, str]:
    """Return the run folders of a mode: the part to ``sample_pos``, and the part from it.

    Examples
    --------
    >>> run_names("RR")[1]
    'trex_powder_magnon_rr_run_from_sample'
    """
    return f"{NAME}_{mode.lower()}_run_to_sample", f"{NAME}_{mode.lower()}_run_from_sample"


def simulate(
    ncount: float = NCOUNT,
    seed: int = 1,
    modes: tuple[Mode, ...] = MODES,
    beam: bool = True,
) -> dict[Mode, tuple[Path, Path]]:
    """Write the S(|Q|, E) of the powder, then run :class:`TRexPowderMagnon` in each mode.

    The file is that of :func:`.write_magnon_sqw` at its defaults, with the Bragg rings of the
    cell, at :func:`sqw_path`: McStas reads it when the instrument starts, in both parts. In each
    mode, the first part runs from the source to ``sample_pos``, the second from that beam
    through the powder to the detector, both into the folders of :func:`run_names`. Each replaces
    the folder of an earlier run.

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
    write_magnon_sqw(sqw_path(), rings=True)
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

    As :func:`.elastic_resolution_incoherent_short.reduce_runs`, with the bins ``ENERGY_STEP``
    and ``Q_STEP``, but with every pixel of the detector: none is left out near the beam, since
    those hold the low |Q| of the magnon.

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

    It runs no McStas, so it can run again on the same runs; :func:`main` runs them first. For
    each mode, ``m`` its name in lower case, the files are ``trex_powder_magnon_m_sqe.png``, from
    :func:`.plot_magnon_maps`, ``trex_powder_magnon_m_combined_sqe.png``, the sub-pulses
    together, from :func:`.plot_combined_magnon_map`, and
    ``trex_powder_magnon_m_time_distance.png``, from
    :func:`.plot_time_distance`, which reads the S(|Q|, E) file at :func:`sqw_path`.

    Parameters
    ----------
    out:
        Folder of the files. If ``None``, ``trex_powder_magnon`` in the results folder of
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
        pulses, maps, combined = reduce_runs(mode)
        conditions = define_instrument(mode).running_conditions()
        fig = plot_magnon_maps(
            maps,
            f"T-Rex, a powder magnon: S(Q, E) of each of the {pulses.sizes['subpulse']} "
            f"sub-pulses\n{conditions}",
            js=MAGNON_JS,
            gap=MAGNON_GAP,
            percentile=MAP_PERCENTILE,
        )
        files.append(cli.save_figure(fig, folder / f"{NAME}_{mode.lower()}_sqe.png"))
        plt.close(fig)
        fig = plot_combined_magnon_map(
            combined,
            maps,
            f"T-Rex, a powder magnon: S(Q, E) of all the {pulses.sizes['subpulse']} "
            f"sub-pulses together\n{conditions}",
            js=MAGNON_JS,
            gap=MAGNON_GAP,
            percentile=MAP_PERCENTILE,
            rings=True,
            incoherent=INCOHERENT,
        )
        files.append(cli.save_figure(fig, folder / f"{NAME}_{mode.lower()}_combined_sqe.png"))
        plt.close(fig)
        fig = plot_time_distance(
            define_instrument(mode),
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
