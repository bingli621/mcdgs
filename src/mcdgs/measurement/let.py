"""Measurements on LET: the sub-pulses at ``sample_monitor``, and the banana detector.

The samples absorb the neutrons they do not scatter, :data:`.ABSORB_UNSCATTERED`, as the vanadium
of LET_vanad.instr does: the banana runs through 0°, and LET has no beamstop, so the direct beam
would reach it.
"""

import scipp as sc

from mcdgs.instruments.let.detectors import (
    BANANA_HEIGHT,
    BANANA_RADIUS,
    BANANA_THETA_BINS,
    BANANA_THETA_LIMITS,
    BANANA_Y_BINS,
)
from mcdgs.instruments.let.model import LET
from mcdgs.mcstas import read_mcstas_maps
from mcdgs.reduction.binning import monitor_bins
from mcdgs.reduction.patches import find_patches, subpulse_flight_from_source
from mcdgs.reduction.solid_angle import banana_solid_angle

from .base import Measurement, MeasurementRuns
from .beam import SAMPLE, Beam, beam_params, name_suffix

MONITOR = "sample_monitor"  # times the sub-pulses, at the sample, before it


class LETMeasurement(Measurement[LET]):
    """A sample measured on LET.

    Examples
    --------
    The beam is named after its incident energy, then the other parameters away from their
    defaults; ``omega`` turns the sample alone:

    >>> from mcdgs.instruments.let.model import LETCtrlParams
    >>> LETMeasurement(LET(LETCtrlParams(omega=30.0)), "example").beam.name
    'let_beam_3.7meV'
    >>> LETMeasurement(LET(LETCtrlParams(ei=8.0, res="HR")), "example").beam.name
    'let_beam_8meV_res_HR'
    """

    def shared_beam(self) -> Beam:
        """Return the beam of LET without a sample."""
        ctrl_params = beam_params(self.instrument.ctrl_params)
        name = f"let_beam_{ctrl_params.ei:g}meV" + name_suffix(ctrl_params, ("ei",))
        return Beam(LET(ctrl_params), name)

    def subpulses(self, runs: MeasurementRuns) -> sc.DataArray:
        """Find the sub-pulses at ``sample_monitor``, and time them from the source.

        ``sample_monitor`` comes after the arm of the sample, so it is in the run from the sample,
        which must not be a scan. It is at the sample, so the time of a sub-pulse there is when it
        reaches the sample. The incident energy comes from the flight from the source, leaving it
        at ``pha_offset``.

        Returns
        -------
        :
            The flux of each sub-pulse at ``sample_monitor``, in n/s, along ``subpulse``, with the
            coordinates of :func:`.incident_flight` and ``time_at_sample``.
        """
        bins = {MONITOR: monitor_bins(self.instrument.sample_monitor.bin_limits)}
        intensity = read_mcstas_maps(runs.from_sample, bins)[MONITOR]
        positions = self.instrument.get_positions()
        pulses = subpulse_flight_from_source(
            find_patches(intensity.values, bins[MONITOR]),
            sc.vector(positions["source"], unit="m"),
            sc.scalar(self.instrument.ctrl_params.pha_offset, unit="s"),
            sc.vector(positions[SAMPLE], unit="m"),
        )
        del pulses.coords["wavelength_at_end"]
        pulses.coords["time_at_sample"] = pulses.coords.pop("time_at_end")
        return pulses

    @staticmethod
    def solid_angle(binned: sc.DataArray) -> sc.Variable:
        """Return the solid angle of each pixel of the banana, as :func:`.banana_solid_angle`."""
        return banana_solid_angle(
            binned,
            BANANA_RADIUS,
            BANANA_HEIGHT,
            BANANA_THETA_LIMITS,
            BANANA_THETA_BINS,
            BANANA_Y_BINS,
        )
