"""The elastic resolution of T-Rex from vanadium: its instrument, its runs and their reduction.

What the pages of the elastic resolution share, :mod:`.elastic_resolution_incoherent_short` at a
``lambda0`` of 1 Å, :mod:`.elastic_resolution_incoherent_middle` at 2 Å and
:mod:`.elastic_resolution_incoherent_long` at 3 Å: each is an :class:`ElasticResolutionPage`, with
its own ``define_instrument`` and bins.

:class:`TRexElasticResolution` is :class:`.TRex` with the vanadium cylinder of :func:`.vanadium`
on ``sample_pos``, with the beamstop and the banana detector. The choppers turn and the beam on
the sample is a train of sub-pulses, each with its own incident energy: unlike the white beam of
:mod:`.diagnostics.trex.solid_angles`.
Vanadium scatters incoherently and elastically, in every direction, so every neutron it scatters
has an energy transfer of zero: the width of its elastic line is the energy resolution of the
instrument, and whatever lies away from it comes from the reduction or the instrument, not the
sample. The cylinder scatters only once, into the window of
:func:`.solid_angles.detector_window`, which covers the banana detector.

It runs in each mode of ``MODES``: ``"FF"``, the wide slits of the pulse-shaping and
monochromatic choppers, for high flux, ``"RR"``, the narrow ones, for high resolution, and
between them ``"RF"``, the narrow slits of the pulse-shaping choppers with the wide ones of the
monochromatic choppers, and ``"FR"``, the other way around, all with the same ``lambda0`` and
``rrm``, so the same sub-pulses. :meth:`~ElasticResolutionPage.simulate` runs each mode in two
parts, with :class:`.Simulation`, as :mod:`.diagnostics.trex.diffraction` does: from the source
to ``sample_pos``, the beam the diagnostics share (:func:`.sample_runs.beam_run`), then from that
beam through the vanadium to the detector.

The reduction is that of :mod:`.diagnostics.trex.sample_runs`, as for diffraction:

1. :func:`.sample_runs.subpulse_timing` finds the sub-pulses at the pre-sample and beamstop
   monitors of the first part, with their incident energy and the time they reach the sample.
2. :func:`.sample_runs.read_detector` reads the neutrons of the banana detector of the second
   part, by pixel,
   and :func:`.scattered_pixels` leaves out the pixels within ``MIN_TWO_THETA`` of the beam: the
   direct beam that passes the beamstop.
3. :func:`.normalized_events` keeps the neutrons inside the arrival window of a
   sub-pulse, gives them their energy transfer, and divides each by the solid angle of its pixel
   and by the flux of its sub-pulse.
4. :func:`.energy_spectra` sums them into a histogram of the energy transfer of each sub-pulse,
   averaged over the solid angle of the pixels: per incident neutron, per steradian and per meV,
   in bins of ``energy_step``, that of the page.

:func:`.fit_elastic_lines` fits a Gaussian to the elastic line of each sub-pulse, against the
final energy Ef, and gives its FWHM, ``FWHM_PER_SIGMA`` times its standard deviation σ.
:func:`.plot_spectra` draws the spectra with their errors and their Gaussians, against E.
:func:`.q_e_maps` histograms the neutrons of each sub-pulse in |Q| and E as well, and
:func:`.plot_q_e_maps` draws the maps of all of them in one figure. The functions of
:mod:`.elastic_resolution_modes` compare the modes with each other and with the analytic model.
"""

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import NamedTuple

import scipp as sc

from mcdgs.core.components import Incoherent
from mcdgs.diagnostics import cli
from mcdgs.diagnostics.elastic_resolution import (
    energy_spectra,
    fit_elastic_lines,
    lines_table,
    plot_q_e_maps,
    plot_spectra,
    q_e_maps,
    scattered_pixels,
    two_theta,
)
from mcdgs.diagnostics.sample_beams import run_folders
from mcdgs.diagnostics.trex import elastic_resolution_model as model
from mcdgs.diagnostics.trex import sample_runs as runs
from mcdgs.diagnostics.trex.elastic_resolution_modes import (
    MODEL_POINTS,
    MODES,
    calculations,
    calculations_table,
    lechner_table,
    model_resolutions,
    model_table,
    model_terms,
    plot_calculations,
    plot_model_terms,
    plot_resolutions,
    resolution_table,
    terms_table,
)
from mcdgs.diagnostics.trex.solid_angles import detector_window
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.detectors import BANANA_RADIUS, BANANA_THETA_LIMITS
from mcdgs.instruments.trex.model import DEFAULT_PARAMS, Params, TRex
from mcdgs.mcstas import Simulation
from mcdgs.reduction.inelastic import normalized_events
from mcdgs.samples import vanadium

MIN_TWO_THETA = 5.0  # deg: the pixels closer to the beam see the direct beam past the beamstop


# --8<-- [start:instrument]
def sample() -> Incoherent:
    """Return the vanadium cylinder of :func:`.vanadium`, scattering once into the detector.

    It scatters into the window of :func:`.solid_angles.detector_window` only.
    """
    return vanadium(name="sample", order=1, **detector_window())


class TRexElasticResolution(TRex):
    """T-Rex with a vanadium cylinder, from the source to the banana detector.

    The cylinder is that of :func:`sample`.

    Parameters
    ----------
    params:
        Control parameters.
    """

    name = "trex_elastic_resolution"  # the McStas instrument name

    def __init__(self, params: Params = DEFAULT_PARAMS) -> None:
        super().__init__(sample=sample(), params=params)


# --8<-- [end:instrument]


class Reduction(NamedTuple):
    """The reduction of a run of :meth:`.ElasticResolutionPage.simulate`."""

    pulses: sc.DataArray  # the sub-pulses of :func:`.sample_runs.subpulse_timing`
    spectra: sc.DataArray  # of :func:`.energy_spectra`
    maps: sc.DataArray  # of :func:`.q_e_maps`


def model_geometry(instrument: TRexElasticResolution) -> model.ResolutionGeometry:
    """Return the geometry of the analytic model of :mod:`.elastic_resolution_model`.

    It is that of the instrument, with the banana detector at ``BANANA_RADIUS``, the cylinder of
    :func:`sample`, and the scattering angles of the banana that :func:`.scattered_pixels` keeps:
    past ``MIN_TWO_THETA`` on either side of the beam.

    Parameters
    ----------
    instrument:
        The instrument, in a mode.

    Returns
    -------
    :
        The geometry.
    """
    start, stop = BANANA_THETA_LIMITS
    two_theta_ranges = ((start, -MIN_TWO_THETA), (MIN_TWO_THETA, stop))
    return model.geometry_of(instrument, BANANA_RADIUS, float(sample().radius), two_theta_ranges)


@dataclass(frozen=True)
class ElasticResolutionPage:
    """The elastic resolution at one ``lambda0``: McStas in each mode, its reduction, its figures.

    Parameters
    ----------
    name:
        The name of the page, which its files, its results folder and its run folders start with.
    define_instrument:
        Gives the instrument of the page in a mode; ``"FF"`` without one.
    energy_step:
        The bin width in E of the spectra and the maps, in meV: a fraction of the width of the
        lines, but not so fine that the tails of the widest have empty bins, which the fit drops.
    """

    name: str
    define_instrument: Callable[..., TRexElasticResolution]
    energy_step: float

    def run_names(self, mode: Mode) -> tuple[str, str]:
        """Return the run folders of a mode: the beam at ``sample_pos``, and the part from it.

        The beam is the one the diagnostics share, :func:`.sample_runs.beam_name`.
        """
        beam = runs.beam_name(self.define_instrument(mode).params)
        return beam, f"{self.name}_{mode.lower()}_run_from_sample"

    def simulate(
        self, seed: int = runs.SAMPLE_SEED, modes: tuple[Mode, ...] = MODES
    ) -> dict[Mode, tuple[Path, Path]]:
        """Run the instrument in McStas in each mode, in two parts split at ``sample_pos``.

        In each mode, the first part is the beam at ``sample_pos`` the diagnostics share, of
        :func:`.sample_runs.beam_run`, with the monitors of the incident energy: made only if it
        is not there yet. The second part runs from that beam through the vanadium to the
        detector. Both are in the folders of :meth:`run_names`, in the runs folder of
        :meth:`.Workspace.find`; the second replaces the folder of an earlier run.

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
        folders = {}
        for mode in modes:
            instrument = self.define_instrument(mode)
            beam = runs.beam_run(instrument.params)  # made only if it is not there yet
            # sample_pos -> detector, from the beam file, in the frame of sample_pos: the beam frame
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
        mode: Mode = "FF",
        to_sample: str | Path | None = None,
        from_sample: str | Path | None = None,
    ) -> Reduction:
        """Reduce the two parts of a McStas run of :meth:`simulate`, without running McStas.

        Parameters
        ----------
        mode:
            The mode of the run.
        to_sample, from_sample:
            The folders of the first and the second part. If ``None``, those of :meth:`run_names`
            in the runs folder of :meth:`.Workspace.find`, where :meth:`simulate` writes.

        Returns
        -------
        :
            The sub-pulses of :func:`.sample_runs.subpulse_timing`, the spectra of
            :func:`.energy_spectra` and the maps of :func:`.q_e_maps`, from the pixels of
            :func:`.scattered_pixels`.
        """
        instrument = self.define_instrument(mode)
        to_sample, from_sample = run_folders(
            instrument,
            runs.beam_instrument(instrument.params),
            self.run_names(mode)[1],
            to_sample,
            from_sample,
        )
        # as simulate runs it
        pulses = runs.subpulse_timing_of_run(to_sample, instrument)
        binned = scattered_pixels(runs.read_detector(from_sample), MIN_TWO_THETA)
        pixels = runs.pixel_solid_angle(binned)
        events = normalized_events(binned, pulses, pixels)
        return Reduction(
            pulses,
            energy_spectra(events, pulses, pixels.sum(), step=self.energy_step),
            q_e_maps(events, pulses, two_theta(binned), pixels, energy_step=self.energy_step),
        )

    def analyze(self, out: Path | None = None, modes: tuple[Mode, ...] = MODES) -> list[Path]:
        """Reduce the runs of every mode, save their spectra and fits, and compare the modes.

        It runs no McStas, so it can run again on the same runs; :meth:`main` runs them first. For
        each mode, ``m`` its name in lower case and ``NAME`` that of the page, the files are
        ``NAME_m.png``, from :func:`.plot_spectra`, ``NAME_m_lines.txt``, the table of
        :func:`.lines_table`, and ``NAME_m_sqe.png``, from :func:`.plot_q_e_maps`. With more than
        one mode, ``NAME_modes`` compares them, from :func:`.plot_resolutions` and
        :func:`.resolution_table`; ``NAME_model.txt``, the table of :func:`.model_table`, sets
        them against the analytic model, ``NAME_calculations``, from :func:`.plot_calculations`
        and :func:`.calculations_table`, against the literature too, and ``NAME_lechner.txt`` is
        the table of :func:`.lechner_table`. ``NAME_terms``, from :func:`.plot_model_terms` and
        :func:`.terms_table`, holds the terms of the model, and ``NAME_literature_terms.txt``
        those of the formula of the literature.

        Parameters
        ----------
        out:
            Folder of the files. If ``None``, that of the name of the page in the results folder
            of :meth:`.Workspace.find`.
        modes:
            The modes to reduce, whose runs :meth:`simulate` made.

        Returns
        -------
        :
            The paths of the files.
        """
        folder = cli.output_folder(out, self.name, TRex.name)
        geometries = {mode: model_geometry(self.define_instrument(mode)) for mode in modes}
        files = []
        lines: dict[Mode, sc.Dataset] = {}
        fluxes: dict[Mode, sc.DataArray] = {}
        for mode in modes:
            pulses, spectra, maps = self.reduce_runs(mode)
            fluxes[mode] = pulses
            conditions = self.define_instrument(mode).running_conditions()
            stem = f"{self.name}_{mode.lower()}"
            lines[mode] = fit_elastic_lines(spectra)
            table = lines_table(lines[mode])
            print(f"{mode}:\n{table}", end="")
            files.append(cli.save_text(table, folder / f"{stem}_lines.txt"))
            fig = plot_spectra(
                spectra,
                lines[mode],
                f"T-Rex, vanadium: the energy transfer of {pulses.sizes['subpulse']} sub-pulses\n"
                f"{conditions}",
            )
            files.append(cli.save_figure(fig, folder / f"{stem}.png"))
            fig = plot_q_e_maps(maps, f"T-Rex, vanadium: S(Q, E) of each sub-pulse\n{conditions}")
            files.append(cli.save_figure(fig, folder / f"{stem}_sqe.png"))
        if len(lines) > 1:
            table = resolution_table(lines, fluxes)
            print(table, end="")
            files.append(cli.save_text(table, folder / f"{self.name}_modes.txt"))
            conditions = self.define_instrument().running_conditions().replace(f" · {modes[0]}", "")
            fig = plot_resolutions(
                lines,
                fluxes,
                f"T-Rex, vanadium: the elastic resolution in {', '.join(lines)}\n{conditions}",
                model_resolutions(lines, geometries),
            )
            files.append(cli.save_figure(fig, folder / f"{self.name}_modes.png"))
            table = model_table(lines, model_resolutions(lines, geometries, points=None))
            print(table, end="")
            files.append(cli.save_text(table, folder / f"{self.name}_model.txt"))
            at_subpulses = calculations(lines, geometries, points=None)
            fig = plot_calculations(
                lines,
                calculations(lines, geometries, MODEL_POINTS),
                at_subpulses,
                f"T-Rex, vanadium: the elastic resolution of Lechner (2000), of the model and of "
                f"McStas\n{conditions}",
            )
            files.append(cli.save_figure(fig, folder / f"{self.name}_calculations.png"))
            table = calculations_table(lines, at_subpulses)
            print(table, end="")
            files.append(cli.save_text(table, folder / f"{self.name}_calculations.txt"))
            table = lechner_table(fluxes, geometries)
            print(table, end="")
            files.append(cli.save_text(table, folder / f"{self.name}_lechner.txt"))
        ei, terms = model_terms(geometries)
        table = terms_table(ei, terms)
        print(table, end="")
        files.append(cli.save_text(table, folder / f"{self.name}_terms.txt"))
        _, terms = model_terms(geometries, "literature")
        table = terms_table(ei, terms)
        print(table, end="")
        files.append(cli.save_text(table, folder / f"{self.name}_literature_terms.txt"))
        conditions = self.define_instrument().running_conditions().replace(f" · {modes[0]}", "")
        fig = plot_model_terms(
            ei,
            geometries,
            f"T-Rex, the analytic elastic resolution at Ei = {ei:.2f} meV, that of λ0\n{conditions}",
        )
        files.append(cli.save_figure(fig, folder / f"{self.name}_terms.png"))
        return files

    def main(self, out: Path | None = None, seed: int = runs.SAMPLE_SEED) -> list[Path]:
        """Run McStas in every mode with :meth:`simulate`, then reduce and draw with :meth:`analyze`.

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
