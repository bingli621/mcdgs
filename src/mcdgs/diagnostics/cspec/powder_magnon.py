"""The S(Q, E) of a powder magnon in every sub-pulse of CSPEC: the resolution across the train.

:class:`CSPECPowderMagnon` has the cylinder and the choppers of
:mod:`.diagnostics.cspec.elastic_resolution_incoherent_short`, so the same 14 sub-pulses. The magnon
is in their reach: they have about a third of the Ei of those of T-Rex. It has the cell of
:data:`.MAGNON_A`, a gap of ``MAGNON_GAP``, a top of ``MAGNON_TOP``, and a line of ``MAGNON_WIDTH``,
far narrower than the resolution. The powder also scatters elastically, on the Bragg rings of the
cell and incoherently with ``SIGMA_INC``.

The runs are split at ``sample_pos`` and reduced as those of vanadium;
:mod:`.diagnostics.powder_magnon` draws the maps. Their color scale is set by the bins of the
magnon, so the elastic line saturates.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.cspec.powder_magnon [--simulate]
"""

from pathlib import Path

import matplotlib.pyplot as plt
import scipp as sc

from mcdgs.core.components import Isotropic_Sqw
from mcdgs.diagnostics import cli
from mcdgs.diagnostics.cspec import sample_runs as runs
from mcdgs.diagnostics.cspec.magnon import (
    ENERGY_STEP,
    MAGNON_GAP,
    MAGNON_JS,
    Q_STEP,
    sqw_path,
    write_sqw,
)
from mcdgs.diagnostics.powder_magnon import (
    measure_magnon,
    measures_table,
    plot_combined_magnon_map,
    plot_magnon_maps,
    plot_time_distance,
    reduce_magnon,
)
from mcdgs.diagnostics.sample_beams import run_folders
from mcdgs.instruments.cspec.model import CSPEC, CtrlParams
from mcdgs.mcstas import Simulation
from mcdgs.samples import powder_magnon
from mcdgs.samples.inelastic.powder import MAGNON_SIGMA_COH, MAGNON_SIGMA_INC

NAME = "cspec_powder_magnon"
P_INTERACT = 0.9  # the fraction of the neutrons made to scatter in the powder
SIGMA_INC = MAGNON_SIGMA_INC  # barns per cell: the incoherent line of the powder, elastic
INCOHERENT = SIGMA_INC / MAGNON_SIGMA_COH  # its weight against the coherent S, for the model
SAMPLE_SPLIT = 4  # each neutron of the beam goes through the powder this many times
# the top of the color scale, as a percentile of the bins of the magnon: lower than for vanadium,
# so that the band shows in the upper colors, not only the hottest bins of the last sub-pulse
MAP_PERCENTILE = 98.0
# where the time-distance diagram starts: the monitor after the monochromatic choppers, the last
# before the sample, as CSPEC has no pre_sample_monitor
TIME_DISTANCE_MONITOR = "mc_monitor"


# --8<-- [start:instrument]
def sample(sqw_file: str | Path | None = None) -> Isotropic_Sqw:
    """Return the powder of :func:`.powder_magnon`, scattering once towards the detector.

    Besides its table, the magnon and the Bragg rings of :func:`write_sqw`, it scatters
    incoherently, with ``SIGMA_INC``: elastic, the same in every direction, as vanadium. It
    scatters within ``d_phi`` of the horizontal plane, the height of the window of
    :func:`.sample_runs.detector_window`, and makes ``P_INTERACT`` of the
    neutrons scatter. Each neutron goes through it ``SAMPLE_SPLIT`` times (McStas SPLIT), to
    fill S(Q, E) more smoothly.

    Parameters
    ----------
    sqw_file:
        Its S(|Q|, E) file, from :func:`write_sqw`. If ``None``, that of :func:`sqw_path`.
    """
    return powder_magnon(
        sqw_path() if sqw_file is None else sqw_file,
        name="sample",
        order=1,
        d_phi=runs.detector_window()["focus_ah"],
        p_interact=P_INTERACT,
        split=SAMPLE_SPLIT,
        sigma_inc=SIGMA_INC,
    )


class CSPECPowderMagnon(CSPEC):
    """CSPEC with a powder of a magnon, from the source to the detector panels.

    The powder is that of :func:`sample`. ``mc_monitor`` is :func:`.sample_runs.timing_monitor`,
    with finer time bins, to time each sub-pulse.

    Parameters
    ----------
    sqw_file:
        As :func:`sample`.
    """

    name = "cspec_powder_magnon"  # the McStas instrument name

    def __init__(
        self,
        ctrl_params: CtrlParams,
        sqw_file: str | Path | None = None,
    ) -> None:
        super().__init__(sample=sample(sqw_file), ctrl_params=ctrl_params)
        self.mc_monitor = runs.timing_monitor(ctrl_params)  # in its place, with finer time bins


def define_instrument() -> CSPECPowderMagnon:
    """Return the instrument of this diagnostic: :class:`CSPECPowderMagnon` at its defaults."""
    ctrl_params = CtrlParams(source_masked=True)  # the defaults, with the masked source
    return CSPECPowderMagnon(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def run_names() -> tuple[str, str]:
    """Return the run folders: the beam at ``sample_pos``, and the part from it.

    The beam is the one the diagnostics share, :func:`.sample_runs.beam_name`.

    Examples
    --------
    >>> run_names()
    ('cspec_beam_3A', 'cspec_powder_magnon_run_from_sample')
    """
    return runs.beam_name(define_instrument().ctrl_params), f"{NAME}_run_from_sample"


def simulate(seed: int = runs.SAMPLE_SEED) -> tuple[Path, Path]:
    """Write the S(|Q|, E) of the powder, then run :class:`CSPECPowderMagnon` in McStas.

    The file is that of :func:`write_sqw`, at :func:`sqw_path`: McStas reads it when the second
    part starts. The first part is the beam at ``sample_pos`` the diagnostics share, of
    :func:`.sample_runs.beam_run`, made only if it is not there yet; the second runs from that
    beam through the powder to the detector panels. Both are in the folders of :func:`run_names`;
    the second replaces the folder of an earlier run.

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
    write_sqw(sqw_path())
    instrument = define_instrument()
    beam = runs.beam_run(instrument.ctrl_params)  # made only if it is not there yet
    # sample_pos -> detector, from the beam file, in the frame of sample_pos: the beam frame
    from_sample = Simulation(instrument).run_from_arm(
        instrument.sample_pos, folder_name=run_names()[1], beam_run=beam.name, seed=seed
    )
    return beam.folder, from_sample.folder


def reduce_runs(
    to_sample: str | Path | None = None, from_sample: str | Path | None = None
) -> tuple[sc.DataArray, sc.DataArray, sc.DataArray]:
    """Reduce the two parts of a McStas run of :func:`simulate` to S(Q, E), without McStas.

    As :meth:`.ElasticResolutionPage.reduce_runs`, with the bins ``ENERGY_STEP`` and
    ``Q_STEP``. Every pixel is kept: the direct beam passes between the two panels closest to it.

    Parameters
    ----------
    to_sample, from_sample:
        The folders of the first and the second part. If ``None``, those of :func:`run_names`
        in the runs folder of :meth:`.Workspace.find`, where :func:`simulate` writes.

    Returns
    -------
    :
        The sub-pulses of :func:`.sample_runs.subpulse_timing`, the maps of
        :func:`.q_e_maps`, and the map of all the sub-pulses together of
        :func:`.combined_q_e_map`.
    """
    instrument = define_instrument()
    to_sample, from_sample = run_folders(
        instrument,
        runs.beam_instrument(instrument.ctrl_params),
        run_names()[1],
        to_sample,
        from_sample,
    )
    pulses = runs.subpulse_timing_of_run(to_sample, instrument)  # as simulate runs it
    binned = runs.read_detector(from_sample)
    maps, combined = reduce_magnon(
        binned,
        pulses,
        runs.pixel_solid_angle(binned),
        energy_step=ENERGY_STEP,
        q_step=Q_STEP,
    )
    return pulses, maps, combined


def analyze(
    out: Path | None = None,
    to_sample: str | Path | None = None,
    from_sample: str | Path | None = None,
) -> list[Path]:
    """Reduce the runs and draw the S(Q, E) of all the sub-pulses, and the time-distance diagram.

    It runs no McStas. The figures are ``cspec_powder_magnon_sqe.png``, from
    :func:`.plot_magnon_maps`, ``cspec_powder_magnon_combined_sqe.png``, the sub-pulses together,
    from :func:`.plot_combined_magnon_map`, and ``cspec_powder_magnon_time_distance.png``, from
    :func:`.plot_time_distance`, which reads the S(|Q|, E) file at :func:`sqw_path`. The table of
    :func:`.measure_magnon` is ``cspec_powder_magnon_measures.txt``.

    Parameters
    ----------
    out:
        Folder of the files; by default ``cspec_powder_magnon`` in the results folder.
    to_sample, from_sample:
        The folders of the two parts, as :func:`reduce_runs`.
    """
    pulses, maps, combined = reduce_runs(to_sample, from_sample)
    fig = plot_magnon_maps(
        maps,
        f"CSPEC, a powder magnon: S(Q, E) of each of the {pulses.sizes['subpulse']} "
        f"sub-pulses\n{define_instrument().running_conditions()}",
        js=MAGNON_JS,
        gap=MAGNON_GAP,
        percentile=MAP_PERCENTILE,
    )
    folder = cli.output_folder(out, NAME, CSPEC.name)
    files = [cli.save_figure(fig, folder / f"{NAME}_sqe.png")]
    plt.close(fig)
    fig = plot_combined_magnon_map(
        combined,
        maps,
        f"CSPEC, a powder magnon: S(Q, E) of all the {pulses.sizes['subpulse']} "
        f"sub-pulses together\n{define_instrument().running_conditions()}",
        js=MAGNON_JS,
        gap=MAGNON_GAP,
        percentile=MAP_PERCENTILE,
        rings=True,
        incoherent=INCOHERENT,
    )
    files.append(cli.save_figure(fig, folder / f"{NAME}_combined_sqe.png"))
    plt.close(fig)
    fig = plot_time_distance(
        define_instrument(),
        TIME_DISTANCE_MONITOR,
        "CSPEC, a powder magnon: from mc_monitor to the detector",
    )
    files.append(cli.save_figure(fig, folder / f"{NAME}_time_distance.png"))
    plt.close(fig)
    measures = measures_table(measure_magnon(maps, js=MAGNON_JS, gap=MAGNON_GAP))
    files.append(cli.save_text(measures, folder / f"{NAME}_measures.txt"))
    return files


def main(out: Path | None = None, seed: int = runs.SAMPLE_SEED) -> list[Path]:
    """Run McStas with :func:`simulate`, then reduce and draw with :func:`analyze`.

    Parameters
    ----------
    out:
        Folder of the figures, as :func:`analyze`.
    """
    to_sample, from_sample = simulate(seed=seed)
    return analyze(out, to_sample, from_sample)


if __name__ == "__main__":
    cli.run_page(__doc__, analyze, main)
