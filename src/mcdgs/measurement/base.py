"""The measurement of a sample on an instrument: its two McStas runs, and their reduction.

A measurement is split at ``SAMPLE``, the arm of the sample. The first run, the :class:`.Beam`, goes
from the source to ``SAMPLE`` and dumps the neutrons there into a beam file; the second, from that
file through the sample to the detector, in the frame of ``SAMPLE``: the origin is the sample, z
along the beam, y up and x to the left of the beam.

The reduction, with :mod:`mcdgs.reduction`:

1. :meth:`Measurement.subpulses` finds the sub-pulses on the monitors, with their incident energy
   and the time they reach the sample.
2. :meth:`Measurement.read_detector` reads the neutrons of the detector, by pixel.
3. :func:`.normalized_events` keeps the neutrons in the arrival window of a sub-pulse, gives them
   their energy and momentum transfer, and divides them by the solid angle of their pixel
   (:meth:`Measurement.solid_angle`) and the flux of their sub-pulse.

The steps are the same for every instrument. A subclass says what its beam is, how it times the
sub-pulses, and how large its pixels are.
"""

from abc import ABC, abstractmethod
from collections.abc import Iterator
from typing import NamedTuple

import scipp as sc
from numpy.typing import ArrayLike

from mcdgs.core import Instrument
from mcdgs.mcstas import Run, Simulation, read_events
from mcdgs.reduction.inelastic import normalized_events
from mcdgs.reduction.pixels import BEAM_DIRECTION, scattered_pixels

from .beam import SAMPLE, Beam

SAMPLE_SEED = 2  # the random seed of the runs from the sample


class MeasurementRuns(NamedTuple):
    """The two McStas runs of a :class:`Measurement`."""

    to_sample: Run
    """The beam, from the source to the sample."""
    from_sample: Run
    """From that beam through the sample to the detector: one run, or a scan."""


class Reduced(NamedTuple):
    """The reduction of a run of a :class:`Measurement`, or of one value of its scan."""

    pulses: sc.DataArray
    """The sub-pulses of :meth:`Measurement.subpulses`, along ``subpulse``."""
    events: sc.DataArray
    """The neutrons of :func:`.normalized_events`, per incident neutron and per steradian."""
    binned: sc.DataArray
    """The neutrons as McStas counts them, by pixel, with the position of every pixel kept."""
    solid_angle: sc.Variable
    """The solid angle of each pixel of ``binned``, in sr."""


class Measurement[I: Instrument](ABC):
    """A sample measured on an instrument, in two McStas runs split at the sample.

    :meth:`simulate` runs McStas, and :meth:`find_runs` gives the runs it made earlier, without
    McStas; :meth:`reduce` takes either::

        measurement = TRexMeasurement(trex, "trex_diffraction_run_from_sample")
        reduced = measurement.reduce(measurement.simulate())

    :meth:`scan` and :meth:`reduce_scan` are the same for a scan of an instrument parameter.

    Parameters
    ----------
    instrument:
        The instrument, with its sample.
    name:
        The run folder of the run from the sample.
    beam:
        The beam it starts from. If ``None``, :meth:`shared_beam`.
    """

    detectors: tuple[str, ...] = ("banana_detector",)
    """The names of the detector components, whose pixels are read one after the other."""

    def __init__(self, instrument: I, name: str, beam: Beam | None = None) -> None:
        self.instrument = instrument
        self.name = name
        self.beam = beam or self.shared_beam()

    @abstractmethod
    def shared_beam(self) -> Beam:
        """Return the beam that every measurement at the settings of this one starts from."""

    @abstractmethod
    def subpulses(self, runs: MeasurementRuns) -> sc.DataArray:
        """Find the sub-pulses, with their incident energy and the time they reach the sample.

        Returns
        -------
        :
            The flux of each sub-pulse, in n/s, along ``subpulse``, with the coordinates of
            :func:`.incident_flight` and ``time_at_sample``.
        """

    @staticmethod
    @abstractmethod
    def solid_angle(binned: sc.DataArray) -> sc.Variable:
        """Return the solid angle of each pixel, in sr, along the pixel dimension.

        Parameters
        ----------
        binned:
            The neutrons by pixel, as :meth:`read_detector`.
        """

    def simulate(self, seed: int = SAMPLE_SEED) -> MeasurementRuns:
        """Run McStas, from the beam, which is made only if it is not there yet.

        The run from the sample replaces an earlier one.

        Parameters
        ----------
        seed:
            The random seed of the run from the sample.
        """
        beam = self.beam.run()
        run = Simulation(self.instrument).run_from_arm(
            self.instrument.sample_pos, folder_name=self.name, beam_run=beam.name, seed=seed
        )
        return MeasurementRuns(beam, run)

    def scan(self, variable: str, values: ArrayLike, seed: int = SAMPLE_SEED) -> MeasurementRuns:
        """Run McStas as :meth:`simulate`, once for every value of an instrument parameter.

        Every value starts from the same beam, so the parameter must act on the sample alone.

        Parameters
        ----------
        variable:
            The instrument parameter, such as ``"omega"``.
        values:
            Its values.
        seed:
            The random seed; value ``n`` takes ``seed + n * 1024``.
        """
        beam = self.beam.run()
        run = Simulation(self.instrument).scan_from_arm(
            self.instrument.sample_pos,
            variable,
            values,
            folder_name=self.name,
            beam_run=beam.name,
            seed=seed,
        )
        return MeasurementRuns(beam, run)

    def find_runs(self) -> MeasurementRuns:
        """Return the runs of an earlier :meth:`simulate` or :meth:`scan`, without McStas.

        Both must have simulated their instrument as it is now, as :meth:`.Simulation.current_run`
        decides.

        Raises
        ------
        FileNotFoundError
            If there is no such run.
        OutdatedRunError
            If either run simulated something else.
        """
        run = Simulation(self.instrument).current_run(self.name)
        if run.beam_run is None:
            raise ValueError(f"{self.name} is not a run from an arm: it has no beam")
        return MeasurementRuns(Simulation(self.beam.instrument).current_run(run.beam_run), run)

    def read_detector(self, run: Run, entry: int = 1) -> sc.DataArray:
        """Read the neutrons of ``detectors``, by pixel, as :func:`.read_events`.

        Parameters
        ----------
        run:
            The run from the sample. It has no source: the beam is along ``BEAM_DIRECTION``.
        entry:
            The entry to read, from 1: of a scan, the value.
        """
        parts = [
            read_events(
                run.folder, name, "source", SAMPLE, beam_direction=BEAM_DIRECTION, entry=entry
            )
            for name in self.detectors
        ]
        return parts[0] if len(parts) == 1 else sc.concat(parts, parts[0].dim)

    def reduce(
        self,
        runs: MeasurementRuns,
        entry: int = 1,
        pulses: sc.DataArray | None = None,
        min_two_theta: float = 0.0,
    ) -> Reduced:
        """Reduce the runs to neutrons with their energy and momentum transfer, without McStas.

        Parameters
        ----------
        runs:
            The runs, from :meth:`simulate` or :meth:`find_runs`.
        entry:
            The entry of a scan to reduce, from 1.
        pulses:
            The sub-pulses, if they are known. If ``None``, :meth:`subpulses` finds them.
        min_two_theta:
            The smallest scattering angle kept, in deg: the pixels closer to the beam may see the
            direct beam.
        """
        if pulses is None:
            pulses = self.subpulses(runs)
        binned = self.read_detector(runs.from_sample, entry)
        if min_two_theta > 0:
            binned = scattered_pixels(binned, min_two_theta)
        solid_angle = self.solid_angle(binned)
        return Reduced(pulses, normalized_events(binned, pulses, solid_angle), binned, solid_angle)

    def reduce_scan(
        self,
        runs: MeasurementRuns,
        pulses: sc.DataArray | None = None,
        min_two_theta: float = 0.0,
    ) -> Iterator[tuple[float, Reduced]]:
        """Reduce a scan value by value, so that it never needs all its neutrons in memory.

        Parameters are those of :meth:`reduce`; the sub-pulses are the same for every value.

        Yields
        ------
        :
            Each value of the scan, and its reduction.
        """
        values = runs.from_sample.values
        if values is None:
            raise ValueError(f"{runs.from_sample.name} is not a scan")
        if pulses is None:
            pulses = self.subpulses(runs)
        for entry, value in enumerate(values, start=1):
            yield value, self.reduce(runs, entry, pulses, min_two_theta)
