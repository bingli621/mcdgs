"""The S(Q, E) of a powder magnon on T-Rex: its instrument, its runs, their reduction and figures.

What the pages of the powder magnon share, :mod:`.diagnostics.trex.powder_magnon_short` at a
``lambda0`` of 1 Å, :mod:`.diagnostics.trex.powder_magnon_middle` at 2 Å and
:mod:`.diagnostics.trex.powder_magnon_long` at 3 Å: each is a :class:`PowderMagnonPage`, with its
own ``define_instrument``, magnon and bins.

:class:`TRexPowderMagnon` is :class:`.TRex` with the powder of :func:`.powder_magnon` on
``sample_pos``, with the beamstop and the banana detector, as :class:`.TRexElasticResolution` has
its vanadium. The powder scatters once, within ``d_phi`` of the horizontal plane: the height of
the window of :func:`.solid_angles.detector_window`, which covers the banana detector.

The reduction is that of the vanadium (:meth:`.ElasticResolutionPage.reduce_runs`), but with every
pixel, also those close to the beam, which hold the low |Q| of the magnon: the sub-pulses, the
neutrons of each sub-pulse normalized by the solid angle of their pixel and by its flux, and
:func:`.q_e_maps`, S(Q, E) normalized by the coverage of each bin. The direct beam that passes the
beamstop lands in a few bins at E = 0 and the smallest |Q|, far brighter than the magnon, so the
color scale stops at a percentile of the bins, below them. :func:`.combined_q_e_map` pools the
neutrons of all the sub-pulses, then normalizes them once by the flux times the coverage of each.
"""

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import scipp as sc

from mcdgs.core.components import Isotropic_Sqw
from mcdgs.diagnostics import cli
from mcdgs.diagnostics import elastic_resolution as resolution
from mcdgs.diagnostics.powder_magnon import (
    MAP_COLUMNS,
    plot_combined_magnon_map,
    plot_magnon_maps,
    plot_time_distance,
)
from mcdgs.diagnostics.sample_beams import run_folders
from mcdgs.diagnostics.trex import sample_runs as runs
from mcdgs.diagnostics.trex.solid_angles import detector_window
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.model import DEFAULT_PARAMS, Params, TRex
from mcdgs.mcstas import Simulation
from mcdgs.reduction.inelastic import normalized_events
from mcdgs.samples import powder_magnon
from mcdgs.samples.inelastic.powder import MAGNON_SIGMA_COH, MAGNON_SIGMA_INC

P_INTERACT = 0.9  # the fraction of the neutrons made to scatter in the powder
SIGMA_INC = MAGNON_SIGMA_INC  # barns per cell: the incoherent line of the powder, elastic
INCOHERENT = SIGMA_INC / MAGNON_SIGMA_COH  # its weight against the coherent S, for the model
SAMPLE_SPLIT = 4  # each neutron of the beam goes through the powder this many times
TIME_DISTANCE_MONITOR = "pre_sample_monitor"  # where the time-distance diagram starts


# --8<-- [start:instrument]
def sample(sqw_file: str | Path) -> Isotropic_Sqw:
    """Return the powder of :func:`.powder_magnon`, scattering once, onto the detector.

    It scatters within the height of the window of :func:`.solid_angles.detector_window`, and
    makes ``P_INTERACT`` of the neutrons scatter, each split ``SAMPLE_SPLIT`` times.

    Parameters
    ----------
    sqw_file:
        The S(|Q|, E) file of the powder.
    """
    return powder_magnon(
        sqw_file,
        name="sample",
        order=1,
        d_phi=detector_window()["focus_ah"],
        p_interact=P_INTERACT,
        split=SAMPLE_SPLIT,
        sigma_inc=SIGMA_INC,
    )


class TRexPowderMagnon(TRex):
    """T-Rex with the powder of :func:`sample` on ``sample_pos``, and the banana detector.

    Parameters
    ----------
    sqw_file:
        As :func:`sample`.
    params:
        Control parameters.
    """

    name = "trex_powder_magnon"  # the McStas instrument name

    def __init__(self, sqw_file: str | Path, params: Params = DEFAULT_PARAMS) -> None:
        super().__init__(sample=sample(sqw_file), params=params)


# --8<-- [end:instrument]


@dataclass(frozen=True)
class PowderMagnonPage:
    """The powder magnon at one ``lambda0``: McStas in each mode, its reduction, its figures.

    Parameters
    ----------
    name:
        The name of the page, which its files, its results folder and its run folders start with.
    define_instrument:
        Gives the instrument of the page in a mode.
    write_sqw:
        Writes the S(|Q|, E) file the instrument reads.
    modes:
        The modes the page runs.
    js, gap:
        The magnon of that file, in meV, as :func:`.write_magnon_sqw` takes it, to draw its band.
    energy_step, q_step:
        The bin widths of the maps, in meV and 1/Å.
    percentile:
        The top of the color scale, as a percentile of the bins with neutrons.
    combined_percentile:
        That of the map of all the sub-pulses together; its model keeps ``percentile``. If
        ``None``, ``percentile``.
    columns:
        The panels in each row of the maps, as :func:`.plot_magnon_maps`.
    magnon:
        What the titles call the sample.
    note:
        What the titles add to the running conditions.
    """

    name: str
    define_instrument: Callable[[Mode], TRexPowderMagnon]
    write_sqw: Callable[[], Path]
    modes: tuple[Mode, ...]
    js: float
    gap: float
    energy_step: float
    q_step: float
    percentile: float
    combined_percentile: float | None = None
    columns: int = MAP_COLUMNS
    magnon: str = "a powder magnon"
    note: str = ""

    def run_names(self, mode: Mode) -> tuple[str, str]:
        """Return the run folders of a mode: the beam at ``sample_pos``, and the part from it.

        The beam is the one the diagnostics share, :func:`.sample_runs.beam_name`.
        """
        beam = runs.beam_name(self.define_instrument(mode).params)
        return beam, f"{self.name}_{mode.lower()}_run_from_sample"

    def simulate(
        self, seed: int = runs.SAMPLE_SEED, modes: tuple[Mode, ...] | None = None
    ) -> dict[Mode, tuple[Path, Path]]:
        """Write the S(|Q|, E) file, then run McStas in each mode, in two parts.

        The first part is the beam at ``sample_pos`` the diagnostics share, of
        :func:`.sample_runs.beam_run`: made only if it is not there yet. The second part runs from
        that beam through the powder to the detector. Both are in the folders of
        :meth:`run_names`, in the runs folder of :meth:`.Workspace.find`; the second replaces the
        folder of an earlier run.

        Parameters
        ----------
        seed:
            Seed of the random numbers of the second part, in every mode. The beam has its own,
            :data:`.sample_runs.BEAM_SEED`.
        modes:
            The modes to run. If ``None``, those of the page.

        Returns
        -------
        :
            The folders of the first and the second part, by mode.
        """
        self.write_sqw()
        folders = {}
        for mode in self.modes if modes is None else modes:
            instrument = self.define_instrument(mode)
            beam = runs.beam_run(instrument.params)  # made only if it is not there yet
            from_sample = Simulation(instrument).run_from_arm(
                instrument.sample_pos,
                folder_name=self.run_names(mode)[1],
                beam_run=beam.name,
                seed=seed,
            )
            folders[mode] = (beam.folder, from_sample.folder)
        return folders

    def reduce_runs(
        self,
        mode: Mode,
        to_sample: str | Path | None = None,
        from_sample: str | Path | None = None,
    ) -> tuple[sc.DataArray, sc.DataArray, sc.DataArray]:
        """Reduce the two parts of a run of :meth:`simulate` to S(Q, E), without McStas.

        As :meth:`.ElasticResolutionPage.reduce_runs`, but with every pixel of the detector: none
        is left out near the beam, since those hold the low |Q| of the magnon.

        Parameters
        ----------
        mode:
            The mode of the runs.
        to_sample, from_sample:
            The run folders. If ``None``, those of :meth:`run_names`.

        Returns
        -------
        :
            The sub-pulses of :func:`.sample_runs.subpulse_timing`, the maps of
            :func:`.q_e_maps`, one per sub-pulse, and that of :func:`.combined_q_e_map`.
        """
        instrument = self.define_instrument(mode)
        to_sample, from_sample = run_folders(
            instrument,
            runs.beam_instrument(instrument.params),
            self.run_names(mode)[1],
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
            energy_step=self.energy_step,
            q_step=self.q_step,
        )
        combined = resolution.combined_q_e_map(
            events,
            pulses,
            resolution.two_theta(binned),
            pixels,
            energy_step=self.energy_step,
            q_step=self.q_step,
        )
        return pulses, maps, combined

    def analyze(self, out: Path | None = None, modes: tuple[Mode, ...] | None = None) -> list[Path]:
        """Reduce the runs of each mode and draw the S(Q, E) of its sub-pulses.

        It runs no McStas, so it can run again on the same runs; :meth:`main` runs them first. For
        each mode, ``m`` its name in lower case and ``NAME`` that of the page, the files are
        ``NAME_m_sqe.png``, from :func:`.plot_magnon_maps`, ``NAME_m_combined_sqe.png``, the
        sub-pulses together, from :func:`.plot_combined_magnon_map`, and
        ``NAME_m_time_distance.png``, from :func:`.plot_time_distance`.

        Parameters
        ----------
        out:
            Folder of the files. If ``None``, that of the name of the page in the results folder
            of :meth:`.Workspace.find`.
        modes:
            The modes to reduce, whose runs :meth:`simulate` made. If ``None``, those of the page.

        Returns
        -------
        :
            The paths of the files.
        """
        folder = cli.output_folder(out, self.name, TRex.name)
        combined_percentile = (
            self.percentile if self.combined_percentile is None else self.combined_percentile
        )
        files = []
        for mode in self.modes if modes is None else modes:
            instrument = self.define_instrument(mode)
            pulses, maps, combined = self.reduce_runs(mode)
            conditions = f"{instrument.running_conditions()}{self.note}"
            n = pulses.sizes["subpulse"]
            figures = {
                "sqe": plot_magnon_maps(
                    maps,
                    f"T-Rex, {self.magnon}: S(Q, E) of each of the {n} sub-pulses\n{conditions}",
                    js=self.js,
                    gap=self.gap,
                    percentile=self.percentile,
                    columns=self.columns,
                ),
                "combined_sqe": plot_combined_magnon_map(
                    combined,
                    maps,
                    f"T-Rex, {self.magnon}: S(Q, E) of all the {n} sub-pulses together\n"
                    f"{conditions}",
                    js=self.js,
                    gap=self.gap,
                    percentile=combined_percentile,
                    model_percentile=self.percentile,
                    rings=True,
                    incoherent=INCOHERENT,
                ),
                "time_distance": plot_time_distance(
                    instrument,
                    TIME_DISTANCE_MONITOR,
                    f"T-Rex, {self.magnon}: from {TIME_DISTANCE_MONITOR} to the detector",
                ),
            }
            for kind, fig in figures.items():
                files.append(
                    cli.save_figure(fig, folder / f"{self.name}_{mode.lower()}_{kind}.png")
                )
                plt.close(fig)
        return files

    def main(self, out: Path | None = None, seed: int = runs.SAMPLE_SEED) -> list[Path]:
        """Run McStas with :meth:`simulate`, then reduce and draw with :meth:`analyze`.

        Parameters
        ----------
        out:
            Folder of the files, as :meth:`analyze`.
        seed:
            As :meth:`simulate`.

        Returns
        -------
        :
            The paths of the files.
        """
        self.simulate(seed=seed)
        return self.analyze(out)
