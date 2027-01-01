"""The S(Q, E) of a powder magnon on T-Rex: its instrument, its runs and their figures.

The pages at 1 Å (:mod:`.diagnostics.trex.powder_magnon_short`), 2 Å
(:mod:`.diagnostics.trex.powder_magnon_middle`) and 3 Å
(:mod:`.diagnostics.trex.powder_magnon_long`) are each a :class:`PowderMagnonPage`, with their own
``define_instrument`` and :class:`.Magnon`.

Each runs and is reduced as a :class:`.TRexMeasurement`, in two parts split at ``sample_pos``. Every
pixel is kept: those close to the beam hold the low |Q| of the magnon. The direct beam that passes
the beamstop lands in a few bins at E = 0 and the smallest |Q|, far brighter than the magnon,
so the color scale stops at a percentile of the bins, below them.
"""

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.magnon import Magnon, magnon_sample
from mcdgs.diagnostics.powder_magnon import MAP_COLUMNS, save_magnon_files
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.detectors import detector_window
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
from mcdgs.measurement import TRexMeasurement

TIME_DISTANCE_MONITOR = "pre_sample_monitor"  # where the time-distance diagram starts


# --8<-- [start:instrument]
class TRexPowderMagnon(TRex):
    """T-Rex with the powder of :func:`.magnon_sample` on ``sample_pos``, and the banana detector.

    It scatters into the height of the window of :func:`.trex.detectors.detector_window`.

    Parameters
    ----------
    ctrl_params:
        Control parameters.
    sqw_file:
        The S(|Q|, E) file of the powder.
    """

    name = "trex_powder_magnon"  # the McStas instrument name

    def __init__(self, ctrl_params: TRexCtrlParams, sqw_file: str | Path) -> None:
        sample = magnon_sample(sqw_file, d_phi=detector_window()["focus_ah"])
        super().__init__(sample=sample, ctrl_params=ctrl_params)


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
    magnon:
        The magnon of the powder: its table, which the instrument reads, its band, which the figures
        draw, and the bins of the maps.
    modes:
        The modes the page runs.
    percentile:
        The top of the color scale, as a percentile of the bins with neutrons.
    combined_percentile:
        That of the map of all the sub-pulses together; its model keeps ``percentile``. If
        ``None``, ``percentile``.
    columns:
        The panels in each row of the maps, as :func:`.plot_magnon_maps`.
    sample_label:
        What the titles call the sample.
    note:
        What the titles add to the running conditions.
    """

    name: str
    define_instrument: Callable[[Mode], TRexPowderMagnon]
    magnon: Magnon
    modes: tuple[Mode, ...]
    percentile: float
    combined_percentile: float | None = None
    columns: int = MAP_COLUMNS
    sample_label: str = "a powder magnon"
    note: str = ""

    def define_measurement(self, mode: Mode) -> TRexMeasurement:
        """Return the measurement of a mode, from the beam shared by those at its settings."""
        return TRexMeasurement(
            self.define_instrument(mode), f"{self.name}_{mode.lower()}_run_from_sample"
        )

    def analyze(self, out: Path | None = None, modes: tuple[Mode, ...] | None = None) -> list[Path]:
        """Reduce the earlier runs of each mode and draw the S(Q, E) of its sub-pulses.

        It runs no McStas. The files of each mode are those of :func:`.save_magnon_files`. Their
        names start with that of the page and the mode in lower case, such as
        ``trex_powder_magnon_middle_ff_sqe.png``.

        Parameters
        ----------
        out:
            Folder of the files. If ``None``, that of the name of the page in the results folder
            of :meth:`.Workspace.find`.
        modes:
            The modes to reduce, whose runs are there. If ``None``, those of the page.
        """
        folder = cli.output_folder(out, self.name, TRex.name)
        files = []
        for mode in self.modes if modes is None else modes:
            measurement = self.define_measurement(mode)
            files += save_magnon_files(
                measurement.instrument,
                self.magnon,
                measurement.reduce(measurement.find_runs()),
                folder,
                f"{self.name}_{mode.lower()}",
                instrument_label="T-Rex",
                monitor=TIME_DISTANCE_MONITOR,
                percentile=self.percentile,
                combined_percentile=self.combined_percentile,
                columns=self.columns,
                sample_label=self.sample_label,
                note=self.note,
            )
        return files

    def main(self, out: Path | None = None) -> list[Path]:
        """Run McStas in each mode, then reduce and draw with :meth:`analyze`, into ``out``.

        It writes the S(|Q|, E) file of the powder first, which McStas reads.
        """
        self.magnon.write_sqw(self.magnon.sqw_path(TRex.name))
        for mode in self.modes:
            self.define_measurement(mode).simulate()
        return self.analyze(out)
