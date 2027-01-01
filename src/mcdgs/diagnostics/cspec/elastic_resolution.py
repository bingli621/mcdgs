"""The elastic resolution of CSPEC from vanadium: its instrument, its runs and their reduction.

The pages at 3 Å (:mod:`.cspec.elastic_resolution_incoherent_short`) and at 8 Å
(:mod:`.cspec.elastic_resolution_incoherent_long`) are each an :class:`ElasticResolutionPage`, with
their own ``define_instrument`` and bins.

Vanadium scatters incoherently and elastically, so the width of its elastic line is the energy
resolution of the instrument. The runs are split at ``sample_pos`` and reduced as
:mod:`.diagnostics.cspec.sample_runs` says; :mod:`.diagnostics.elastic_resolution` has the spectra,
the fits and the figures.
"""

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import NamedTuple

import scipp as sc

from mcdgs.core.components import Incoherent
from mcdgs.diagnostics import cli
from mcdgs.diagnostics.cspec import sample_runs as runs
from mcdgs.diagnostics.elastic_resolution import (
    lines_table,
    plot_q_e_maps,
    plot_resolution,
    plot_spectra,
)
from mcdgs.diagnostics.sample_beams import run_folders
from mcdgs.instruments.cspec.detectors import detector_window
from mcdgs.instruments.cspec.model import CSPEC, CSPECCtrlParams
from mcdgs.mcstas import Simulation
from mcdgs.reduction.elastic_lines import ENERGY_STEP, energy_spectra, fit_elastic_lines
from mcdgs.reduction.inelastic import normalized_events
from mcdgs.reduction.pixels import two_theta
from mcdgs.reduction.q_e_maps import q_e_maps
from mcdgs.samples import vanadium


# --8<-- [start:instrument]
def sample() -> Incoherent:
    """Return the vanadium cylinder of :func:`.vanadium`, scattering once into the detector.

    It scatters into the window of :func:`.cspec.detectors.detector_window` only.
    """
    return vanadium(name="sample", order=1, **detector_window())


class CSPECElasticResolution(runs.CSPECWithTimingMonitor):
    """CSPEC with a vanadium cylinder, from the source to the detector panels.

    The cylinder is that of :func:`sample`. ``mc_monitor`` has time bins of
    ``MC_MONITOR_TIME_RESOLUTION``, finer than those of CSPEC, to time each sub-pulse.
    """

    name = "cspec_elastic_resolution"  # the McStas instrument name

    def __init__(self, ctrl_params: CSPECCtrlParams) -> None:
        super().__init__(sample=sample(), ctrl_params=ctrl_params)


# --8<-- [end:instrument]


class Reduction(NamedTuple):
    """The reduction of a run, from :meth:`.ElasticResolutionPage.reduce_runs`."""

    pulses: sc.DataArray  # the sub-pulses of :func:`.sample_runs.subpulse_timing`
    spectra: sc.DataArray  # of :func:`.energy_spectra`
    maps: sc.DataArray  # of :func:`.q_e_maps`


def _within(data: sc.DataArray, limit: float | None) -> sc.DataArray:
    """Return the bins of |E| up to ``limit``, in meV, or all of them if it is ``None``."""
    if limit is None:
        return data
    edge = sc.scalar(limit, unit="meV")
    return data["energy_transfer", -edge:edge]


@dataclass(frozen=True)
class ElasticResolutionPage:
    """The elastic resolution at one ``lambda0``: McStas, its reduction, its figures.

    Parameters
    ----------
    name:
        The name of the page, which its files, its results folder and its run folder start with.
    define_instrument:
        Gives the instrument of the page.
    energy_step:
        The bin width in E of the spectra and the maps, in meV.
    fit_range:
        The fits keep the bins of |E| up to this, in meV. If ``None``, all of them.
    map_range:
        The maps are drawn for |E| up to this, in meV. If ``None``, for every E.
    """

    name: str
    define_instrument: Callable[[], CSPECElasticResolution]
    energy_step: float = ENERGY_STEP
    fit_range: float | None = None
    map_range: float | None = None

    def run_names(self) -> tuple[str, str]:
        """Return the run folders: the beam at ``sample_pos``, and the part from it.

        The beam is the one the diagnostics share, :func:`.sample_runs.beam_name`.
        """
        beam = runs.beam_name(self.define_instrument().ctrl_params)
        return beam, f"{self.name}_run_from_sample"

    def simulate(self, seed: int = runs.SAMPLE_SEED) -> tuple[Path, Path]:
        """Run the instrument in McStas, in two parts split at ``sample_pos``.

        The first part is the beam at ``sample_pos`` the diagnostics share, of
        :func:`.sample_runs.beam_run`, with ``mc_monitor``: made only if it is not there yet. The
        second runs from that beam through the vanadium to the detector panels. Both are in the
        folders of :meth:`run_names`, in the runs folder of :meth:`.Workspace.find`; the second
        replaces the folder of an earlier run.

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
        instrument = self.define_instrument()
        beam = runs.beam_run(instrument.ctrl_params)  # made only if it is not there yet
        # sample_pos -> detector, from the beam file, in the frame of sample_pos: the beam frame
        from_sample = Simulation(instrument).run_from_arm(
            instrument.sample_pos, folder_name=self.run_names()[1], beam_run=beam.name, seed=seed
        )
        return beam.folder, from_sample.folder

    def reduce_runs(
        self, to_sample: str | Path | None = None, from_sample: str | Path | None = None
    ) -> Reduction:
        """Reduce the two parts of a McStas run of :meth:`simulate`, without running McStas.

        Every pixel is kept: the direct beam passes between the two panels closest to it.

        Parameters
        ----------
        to_sample, from_sample:
            The folders of the first and the second part. If ``None``, those of :meth:`run_names`
            in the runs folder of :meth:`.Workspace.find`, where :meth:`simulate` writes.

        Returns
        -------
        :
            The sub-pulses of :func:`.sample_runs.subpulse_timing`, the spectra of
            :func:`.energy_spectra` and the maps of :func:`.q_e_maps`.
        """
        instrument = self.define_instrument()
        to_sample, from_sample = run_folders(
            instrument,
            runs.beam_instrument(instrument.ctrl_params),
            self.run_names()[1],
            to_sample,
            from_sample,
        )
        pulses = runs.subpulse_timing_of_run(to_sample, instrument)  # as simulate runs it
        binned = runs.read_detector(from_sample)
        pixels = runs.pixel_solid_angle(binned)
        events = normalized_events(binned, pulses, pixels)
        return Reduction(
            pulses,
            energy_spectra(events, pulses, pixels.sum(), step=self.energy_step),
            q_e_maps(events, pulses, two_theta(binned), pixels, energy_step=self.energy_step),
        )

    def analyze(self, out: Path | None = None) -> list[Path]:
        """Reduce the runs, and save their spectra, their fits and their S(Q, E) maps.

        It runs no McStas. The files are ``NAME.png``, from :func:`.plot_spectra`,
        ``NAME_lines.txt``, the table of :func:`.lines_table`, ``NAME_sqe.png``, from
        :func:`.plot_q_e_maps`, and ``NAME_resolution.png``, from
        :func:`.elastic_resolution.plot_resolution`.

        Parameters
        ----------
        out:
            Folder of the files. If ``None``, that of the name of the page in the results folder
            of :meth:`.Workspace.find`.
        """
        folder = cli.output_folder(out, self.name, CSPEC.name)
        pulses, spectra, maps = self.reduce_runs()
        conditions = self.define_instrument().running_conditions()
        lines = fit_elastic_lines(_within(spectra, self.fit_range))
        table = lines_table(lines)
        print(table, end="")
        files = [cli.save_text(table, folder / f"{self.name}_lines.txt")]
        fig = plot_spectra(
            spectra,
            lines,
            f"CSPEC, vanadium: the energy transfer of {pulses.sizes['subpulse']} sub-pulses\n"
            f"{conditions}",
        )
        files.append(cli.save_figure(fig, folder / f"{self.name}.png"))
        fig = plot_q_e_maps(
            _within(maps, self.map_range),
            f"CSPEC, vanadium: S(Q, E) of each sub-pulse\n{conditions}",
        )
        files.append(cli.save_figure(fig, folder / f"{self.name}_sqe.png"))
        fig = plot_resolution(
            lines,
            pulses,
            f"CSPEC, vanadium: the resolution and the flux of each sub-pulse\n{conditions}",
            runs.MONITOR,
        )
        files.append(cli.save_figure(fig, folder / f"{self.name}_resolution.png"))
        return files

    def main(self, out: Path | None = None, seed: int = runs.SAMPLE_SEED) -> list[Path]:
        """Run McStas with :meth:`simulate`, then reduce and draw with :meth:`analyze`.

        Parameters
        ----------
        out:
            Folder of the files, as :meth:`analyze`.
        """
        self.simulate(seed=seed)
        return self.analyze(out)
