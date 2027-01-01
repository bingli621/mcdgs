"""The elastic resolution of CSPEC from vanadium: its instrument, its runs and their reduction.

The pages at 3 Å (:mod:`.cspec.elastic_resolution_incoherent_short`) and at 8 Å
(:mod:`.cspec.elastic_resolution_incoherent_long`) are each an :class:`ElasticResolutionPage`, with
their own ``define_instrument`` and bins.

Vanadium scatters incoherently and elastically, so the width of its elastic line is the energy
resolution of the instrument. It runs and is reduced as a :class:`.CSPECMeasurement`, in two parts
split at ``sample_pos``; :mod:`.diagnostics.elastic_resolution` has the figures.
"""

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import scipp as sc

from mcdgs.core.components import Incoherent
from mcdgs.diagnostics import cli
from mcdgs.diagnostics.elastic_resolution import (
    lines_table,
    plot_q_e_maps,
    plot_resolution,
    plot_spectra,
)
from mcdgs.instruments.cspec.detectors import detector_window
from mcdgs.instruments.cspec.model import CSPEC, CSPECCtrlParams
from mcdgs.measurement import CSPECMeasurement, CSPECWithTimingMonitor
from mcdgs.measurement.cspec import MONITOR
from mcdgs.reduction.elastic_lines import ENERGY_STEP, energy_spectra, fit_elastic_lines
from mcdgs.reduction.pixels import two_theta
from mcdgs.reduction.q_e_maps import q_e_maps
from mcdgs.samples import vanadium


# --8<-- [start:instrument]
def sample() -> Incoherent:
    """Return the vanadium cylinder of :func:`.vanadium`, scattering once into the detector.

    It scatters into the window of :func:`.cspec.detectors.detector_window` only.
    """
    return vanadium(name="sample", order=1, **detector_window())


class CSPECElasticResolution(CSPECWithTimingMonitor):
    """CSPEC with a vanadium cylinder, from the source to the detector panels.

    The cylinder is that of :func:`sample`. ``mc_monitor`` has time bins of
    ``MC_MONITOR_TIME_RESOLUTION``, finer than those of CSPEC, to time each sub-pulse.
    """

    name = "cspec_elastic_resolution"  # the McStas instrument name

    def __init__(self, ctrl_params: CSPECCtrlParams) -> None:
        super().__init__(sample=sample(), ctrl_params=ctrl_params)


# --8<-- [end:instrument]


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

    def define_measurement(self) -> CSPECMeasurement:
        """Return the measurement of the page, from the beam shared by those at its settings."""
        return CSPECMeasurement(self.define_instrument(), f"{self.name}_run_from_sample")

    def analyze(self, out: Path | None = None) -> list[Path]:
        """Reduce the earlier runs, and save their spectra, their fits and their S(Q, E) maps.

        It runs no McStas. Every pixel is kept: the direct beam passes between the two panels
        closest to it. The files are ``NAME.png``, from :func:`.plot_spectra`,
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
        measurement = self.define_measurement()
        pulses, events, binned, solid_angle = measurement.reduce(measurement.find_runs())
        spectra = energy_spectra(events, pulses, solid_angle.sum(), step=self.energy_step)
        maps = q_e_maps(
            events, pulses, two_theta(binned), solid_angle, energy_step=self.energy_step
        )
        conditions = measurement.instrument.running_conditions()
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
            MONITOR,
        )
        files.append(cli.save_figure(fig, folder / f"{self.name}_resolution.png"))
        return files

    def main(self, out: Path | None = None) -> list[Path]:
        """Run McStas, then reduce and draw the runs with :meth:`analyze`, into the folder ``out``."""
        self.define_measurement().simulate()
        return self.analyze(out)
