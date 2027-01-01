"""The elastic resolution of T-Rex from vanadium: its instrument, its runs and their reduction.

The pages at 1 Å (:mod:`.elastic_resolution_incoherent_short`), 2 Å
(:mod:`.elastic_resolution_incoherent_middle`) and 3 Å (:mod:`.elastic_resolution_incoherent_long`)
are each an :class:`ElasticResolutionPage`, with their own ``define_instrument`` and bins.

Vanadium scatters incoherently and elastically, so the width of its elastic line is the energy
resolution of the instrument. Each page runs the modes of ``MODES``, with the same sub-pulses:
``"FF"``, the wide slits of the pulse-shaping and monochromatic choppers, for high flux; ``"RR"``,
the narrow ones, for high resolution; ``"RF"``, narrow pulse-shaping and wide monochromatic slits;
and ``"FR"``, the other way around.

Each mode runs and is reduced as a :class:`.TRexMeasurement`, in two parts split at ``sample_pos``,
without the pixels within ``MIN_TWO_THETA`` of the beam, which see the direct beam that passes the
beamstop. :mod:`.diagnostics.elastic_resolution` has the spectra, the fits and the maps, and
:mod:`.elastic_resolution_modes` compares the modes with each other and with the analytic model.
"""

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import NamedTuple

import scipp as sc

from mcdgs.core.components import Incoherent
from mcdgs.diagnostics import cli
from mcdgs.diagnostics.elastic_resolution import lines_table, plot_q_e_maps, plot_spectra
from mcdgs.diagnostics.trex import elastic_resolution_model as model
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
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.detectors import BANANA_RADIUS, BANANA_THETA_LIMITS, detector_window
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
from mcdgs.measurement import TRexMeasurement
from mcdgs.reduction.elastic_lines import energy_spectra, fit_elastic_lines
from mcdgs.reduction.pixels import two_theta
from mcdgs.reduction.q_e_maps import q_e_maps
from mcdgs.samples import vanadium

MIN_TWO_THETA = 5.0  # deg: the pixels closer to the beam see the direct beam past the beamstop


# --8<-- [start:instrument]
def sample() -> Incoherent:
    """Return the vanadium cylinder of :func:`.vanadium`, scattering once into the detector.

    It scatters into the window of :func:`.trex.detectors.detector_window` only.
    """
    return vanadium(name="sample", order=1, **detector_window())


class TRexElasticResolution(TRex):
    """T-Rex with a vanadium cylinder, from the source to the banana detector.

    The cylinder is that of :func:`sample`.
    """

    name = "trex_elastic_resolution"  # the McStas instrument name

    def __init__(self, ctrl_params: TRexCtrlParams) -> None:
        super().__init__(sample=sample(), ctrl_params=ctrl_params)


# --8<-- [end:instrument]


class Reduction(NamedTuple):
    """The reduction of the runs of a mode, from :meth:`.ElasticResolutionPage.reduce_runs`."""

    pulses: sc.DataArray  # the sub-pulses of :meth:`.TRexMeasurement.subpulses`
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

    def define_measurement(self, mode: Mode = "FF") -> TRexMeasurement:
        """Return the measurement of a mode, from the beam shared by those at its settings."""
        return TRexMeasurement(
            self.define_instrument(mode), f"{self.name}_{mode.lower()}_run_from_sample"
        )

    def reduce_runs(self, mode: Mode = "FF") -> Reduction:
        """Reduce the earlier runs of a mode, without McStas.

        Returns
        -------
        :
            The sub-pulses, the spectra of :func:`.energy_spectra` and the maps of
            :func:`.q_e_maps`, from the pixels past ``MIN_TWO_THETA``.
        """
        measurement = self.define_measurement(mode)
        pulses, events, binned, solid_angle = measurement.reduce(
            measurement.find_runs(), min_two_theta=MIN_TWO_THETA
        )
        return Reduction(
            pulses,
            energy_spectra(events, pulses, solid_angle.sum(), step=self.energy_step),
            q_e_maps(events, pulses, two_theta(binned), solid_angle, energy_step=self.energy_step),
        )

    def analyze(self, out: Path | None = None, modes: tuple[Mode, ...] = MODES) -> list[Path]:
        """Reduce the runs of every mode, save their spectra and fits, and compare the modes.

        It runs no McStas. The files start with the name of the page: for each mode, such as
        ``_ff``, its spectra, its S(Q, E) maps, ``_sqe``, and the table of its lines, ``_lines``;
        with more than one mode, ``_modes``, their comparison, ``_model``, ``_terms`` and
        ``_literature_terms``, the analytic model and its terms, ``_calculations``, the model and
        the literature against McStas, and ``_lechner``.

        Parameters
        ----------
        out:
            Folder of the files; by default that of the name of the page in the results folder.
        modes:
            The modes to reduce, whose runs are there.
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
            conditions = self.define_instrument().running_conditions("mode")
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
        conditions = self.define_instrument().running_conditions("mode")
        fig = plot_model_terms(
            ei,
            geometries,
            f"T-Rex, the analytic elastic resolution at Ei = {ei:.2f} meV, that of λ0\n{conditions}",
        )
        files.append(cli.save_figure(fig, folder / f"{self.name}_terms.png"))
        return files

    def main(self, out: Path | None = None) -> list[Path]:
        """Run McStas in every mode, then reduce and draw with :meth:`analyze`, into ``out``."""
        for mode in MODES:
            self.define_measurement(mode).simulate()
        return self.analyze(out)
