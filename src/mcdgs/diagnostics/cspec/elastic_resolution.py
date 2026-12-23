"""The elastic resolution of CSPEC from vanadium: its instrument, its runs and their reduction.

What the pages of the elastic resolution share, :mod:`.cspec.elastic_resolution_incoherent_short`
at a ``lambda0`` of 3 Å and :mod:`.cspec.elastic_resolution_incoherent_long` at 8 Å: each is an
:class:`ElasticResolutionPage`, with its own ``define_instrument`` and bins.

:class:`CSPECElasticResolution` is :class:`.CSPEC` with the vanadium cylinder of :func:`.vanadium`
on ``sample_pos``, and the detector panels. Its control parameters are those of :class:`.CSPEC`,
so the choppers turn and the beam on the sample is a train of sub-pulses, each with its own
incident energy. Vanadium scatters incoherently and elastically, in every direction, so every
neutron it scatters has an energy transfer of zero: the width of its elastic line is the energy
resolution of the instrument, and whatever lies away from it comes from the reduction or the
instrument, not the sample. The cylinder scatters only once, into the window of
:func:`.sample_runs.detector_window`, which covers the panels.

:meth:`ElasticResolutionPage.simulate` runs it in two parts, with :class:`.Simulation`, as
:mod:`.diagnostics.trex.elastic_resolution` does: from the source to
``sample_pos``, which dumps the beam there into a beam file, then from that beam through the
vanadium to the detector.

The reduction is that of T-Rex, with the sub-pulses of :mod:`.diagnostics.cspec.incident_energy`:

1. :func:`.sample_runs.subpulse_timing` finds the sub-pulses at ``mc_monitor``, the monitor
   after the monochromatic choppers, of the first part. CSPEC has no beamstop monitor, so their
   incident energy comes from their flight from the source to ``mc_monitor`` alone, every
   sub-pulse leaving the source at ``t0_offset``, and the time they reach the sample from the
   flight on from ``mc_monitor``.
2. :func:`.sample_runs.read_detector` reads the neutrons of the twelve detector panels of the
   second part, by pixel, and :func:`.sample_runs.pixel_solid_angle` gives the solid angle of
   each pixel of the flat panels.
3. :func:`.normalized_events` keeps the neutrons inside the arrival window of a sub-pulse, gives
   them their energy transfer, and divides each by the solid angle of its pixel and by the flux
   of its sub-pulse.
4. :func:`.energy_spectra` sums them into a histogram of the energy transfer of each sub-pulse,
   averaged over the solid angle of the pixels: per incident neutron, per steradian and per meV.

:func:`.fit_elastic_lines` fits a Gaussian to the elastic line of each sub-pulse, against the
final energy Ef, and gives its FWHM. :func:`.plot_spectra` draws the spectra with their errors and
their Gaussians, against E, and :func:`.plot_q_e_maps` the S(Q, E) map of each sub-pulse.
:func:`plot_resolution` draws the FWHM and the flux of each sub-pulse against Ei, as the first
three panels of :func:`.trex.elastic_resolution_modes.plot_resolutions`.
"""

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import NamedTuple

import matplotlib.pyplot as plt
import numpy as np
import scipp as sc
from matplotlib.figure import Figure

from mcdgs.core.components import Incoherent
from mcdgs.diagnostics import cli
from mcdgs.diagnostics.cspec import sample_runs as runs
from mcdgs.diagnostics.elastic_resolution import (
    ENERGY_STEP,
    FONT_SIZE,
    energy_spectra,
    fit_elastic_lines,
    lines_table,
    plot_q_e_maps,
    plot_spectra,
    q_e_maps,
    two_theta,
)
from mcdgs.diagnostics.sample_beams import run_folders
from mcdgs.instruments.cspec.model import CSPEC, DEFAULT_PARAMS, Params
from mcdgs.mcstas import Simulation
from mcdgs.reduction.inelastic import normalized_events
from mcdgs.samples import vanadium


# --8<-- [start:instrument]
def sample() -> Incoherent:
    """Return the vanadium cylinder of :func:`.vanadium`, scattering once into the detector.

    It scatters into the window of :func:`.sample_runs.detector_window` only.
    """
    return vanadium(name="sample", order=1, **runs.detector_window())


class CSPECElasticResolution(CSPEC):
    """CSPEC with a vanadium cylinder, from the source to the detector panels.

    The cylinder is that of :func:`sample`. ``mc_monitor`` has time bins of
    ``MC_MONITOR_TIME_RESOLUTION``, finer than those of CSPEC, to time each sub-pulse.

    Parameters
    ----------
    params:
        Control parameters.
    """

    name = "cspec_elastic_resolution"  # the McStas instrument name

    def __init__(self, params: Params = DEFAULT_PARAMS) -> None:
        super().__init__(sample=sample(), params=params)
        self.mc_monitor = runs.timing_monitor(params)  # in its place, with finer time bins


# --8<-- [end:instrument]


class Reduction(NamedTuple):
    """The reduction of a run, from :meth:`.ElasticResolutionPage.reduce_runs`."""

    pulses: sc.DataArray  # the sub-pulses of :func:`.sample_runs.subpulse_timing`
    spectra: sc.DataArray  # of :func:`.energy_spectra`
    maps: sc.DataArray  # of :func:`.q_e_maps`


def plot_resolution(lines: sc.Dataset, pulses: sc.DataArray, title: str) -> Figure:
    """Draw the FWHM of the elastic line and the flux of each sub-pulse against Ei.

    Three panels on one Ei axis, each with one linear y axis, as the first three of
    :func:`.trex.elastic_resolution_modes.plot_resolutions`: the FWHM, the FWHM as a
    fraction of Ei, and the flux at ``mc_monitor``. Each sub-pulse is a point, not joined. The
    FWHM has the error of the fit of :func:`.fit_elastic_lines`; the flux has none:
    :func:`.find_patches` sums the intensity of the monitor without its errors, which are small
    from 1e9 rays.

    Parameters
    ----------
    lines:
        The fits of :func:`.fit_elastic_lines`.
    pulses:
        The sub-pulses of :func:`.sample_runs.subpulse_timing`, with their flux.
    title:
        The title of the figure.

    Returns
    -------
    :
        The figure.
    """
    ei = lines.coords["incident_energy"].to(unit="meV").values
    fwhm = lines["fwhm"]
    error = np.sqrt(fwhm.variances)
    style = {"color": "C0", "fmt": "o", "ms": 7, "capsize": 3}
    with plt.rc_context({"font.size": FONT_SIZE}):
        fig, axes = plt.subplots(1, 3, figsize=(21, 6), sharex=True, layout="constrained")
        fig.suptitle(title)
        absolute, relative, flux_panel = axes
        absolute.errorbar(ei, fwhm.values, yerr=error, **style)
        relative.errorbar(ei, 100 * fwhm.values / ei, yerr=100 * error / ei, **style)
        flux_panel.plot(
            pulses.coords["incident_energy"].to(unit="meV").values,
            pulses.to(unit="1/s").values / 1e6,
            linestyle="none",
            marker="o",
            ms=7,
            color="C0",
        )
        absolute.set(ylabel="FWHM [meV]", title="The width of the elastic line")
        relative.set(ylabel="FWHM / Ei [%]", title="As a fraction of Ei")
        flux_panel.set(
            ylabel="Neutrons through the whole monitor [$10^6$ n/s]",
            title="The flux at mc_monitor",
        )
        for ax in axes:
            ax.set(xlabel="Ei [meV]")
            ax.grid(True, alpha=0.3)
            ax.set_ylim(bottom=0)
    return fig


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
        beam = runs.beam_name(self.define_instrument().params)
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
        beam = runs.beam_run(instrument.params)  # made only if it is not there yet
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
            runs.beam_instrument(instrument.params),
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

        It runs no McStas, so it can run again on the same runs; :meth:`main` runs them first. The
        files are ``NAME.png``, from :func:`.plot_spectra`,
        ``NAME_lines.txt``, the table of :func:`.lines_table`,
        ``NAME_sqe.png``, from :func:`.plot_q_e_maps`, and
        ``NAME_resolution.png``, from :func:`plot_resolution`.

        Parameters
        ----------
        out:
            Folder of the files. If ``None``, that of the name of the page in the results folder
            of :meth:`.Workspace.find`.

        Returns
        -------
        :
            The paths of the files.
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
        )
        files.append(cli.save_figure(fig, folder / f"{self.name}_resolution.png"))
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
