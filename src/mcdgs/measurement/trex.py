"""Measurements on T-Rex: the sub-pulses between two monitors, and the banana detector."""

import scipp as sc

from mcdgs.instruments.trex.detectors import (
    BANANA_HEIGHT,
    BANANA_RADIUS,
    BANANA_THETA_BINS,
    BANANA_THETA_LIMITS,
    BANANA_Y_BINS,
)
from mcdgs.instruments.trex.model import TRex
from mcdgs.mcstas import read_mcstas_maps
from mcdgs.reduction.binning import monitor_bins
from mcdgs.reduction.inelastic import time_at_sample
from mcdgs.reduction.patches import find_patches, subpulse_flight
from mcdgs.reduction.solid_angle import banana_solid_angle

from .base import Measurement, MeasurementRuns
from .beam import BEAM_NCOUNT, SAMPLE, Beam, beam_params, name_suffix

MONITORS = ("pre_sample_monitor", "beamstop_monitor")  # in beam order
# the beams with more rays, by name: those of the powder magnons, whose second runs need them.
# The other measurements at these settings start from the same beam.
BEAM_NCOUNTS = {
    # the powder transmits most of the neutrons of the high Ei at 1 Å, which reach little of its
    # table: 4 times the rays at 2 and 3 Å
    "trex_beam_1A_rr_bender_out": 2e10,
    "trex_beam_2A_ff_bender_out": 5e9,
    "trex_beam_3A_ff_bender_in": 5e9,
}


def pixel_solid_angle(binned: sc.DataArray) -> sc.Variable:
    """Return the solid angle of each pixel of the banana detector, seen from the sample.

    A pixel is ``BANANA_THETA_BINS`` of the arc of ``BANANA_THETA_LIMITS`` wide, at
    ``BANANA_RADIUS``, and ``BANANA_Y_BINS`` of ``BANANA_HEIGHT`` high, on a cylinder around the
    vertical through the sample, as :func:`.banana_solid_angle`.

    Parameters
    ----------
    binned:
        The neutrons by pixel, with the pixel ``position`` and the ``sample_position``.

    Returns
    -------
    :
        The solid angle of each pixel, in sr, along the pixel dimension.
    """
    return banana_solid_angle(
        binned,
        BANANA_RADIUS,
        BANANA_HEIGHT,
        BANANA_THETA_LIMITS,
        BANANA_THETA_BINS,
        BANANA_Y_BINS,
    )


class TRexMeasurement(Measurement[TRex]):
    """A sample measured on T-Rex.

    Examples
    --------
    The beam is named after its wavelength, mode and bender, then the other parameters away from
    their defaults; ``omega`` turns the sample alone:

    >>> from mcdgs.instruments.trex.model import TRexCtrlParams
    >>> ctrl_params = TRexCtrlParams(lambda0=1.0, mode="RR", omega=30.0)
    >>> beam = TRexMeasurement(TRex(ctrl_params), "example").beam
    >>> beam.name, beam.ncount
    ('trex_beam_1A_rr_bender_out', 20000000000.0)
    >>> ctrl_params = TRexCtrlParams(bender_in=True, b_rot=-0.5)
    >>> TRexMeasurement(TRex(ctrl_params), "example").beam.name
    'trex_beam_2A_ff_bender_in_b_rot_-0.5'
    """

    def shared_beam(self) -> Beam:
        """Return the beam of T-Rex without a sample, with the rays of ``BEAM_NCOUNTS``."""
        ctrl_params = beam_params(self.instrument.ctrl_params)
        bender = "in" if ctrl_params.bender_in else "out"
        name = f"trex_beam_{ctrl_params.lambda0:g}A_{ctrl_params.mode.lower()}_bender_{bender}"
        name += name_suffix(ctrl_params, ("lambda0", "mode", "bender_in"))
        return Beam(TRex(ctrl_params), name, BEAM_NCOUNTS.get(name, BEAM_NCOUNT))

    def subpulses(self, runs: MeasurementRuns) -> sc.DataArray:
        """Find the sub-pulses at both ``MONITORS`` of the beam, and time them between the two.

        The n-th sub-pulse at one monitor is the n-th at the other (:func:`.subpulse_flight`).

        Returns
        -------
        :
            The flux of each sub-pulse at the pre-sample monitor, in n/s, along ``subpulse``, with
            the coordinates of :func:`.incident_flight`, ``time_at_pre_sample_monitor`` and
            ``time_at_sample``.
        """
        bins = {n: monitor_bins(getattr(self.instrument, n).bin_limits) for n in MONITORS}
        maps = read_mcstas_maps(runs.to_sample, bins)
        patches = [find_patches(maps[name].values, bins[name]) for name in MONITORS]
        positions = self.instrument.get_positions()
        pre_sample, beamstop, sample = (
            sc.vector(positions[name], unit="m") for name in (*MONITORS, SAMPLE)
        )
        pulses = subpulse_flight(patches[0], pre_sample, patches[1], beamstop)
        for name in ("time_at_end", "wavelength_at_start"):
            del pulses.coords[name]
        pulses.coords["time_at_pre_sample_monitor"] = pulses.coords.pop("time_at_start")
        pulses.coords["time_at_sample"] = time_at_sample(
            pulses.coords["time_at_pre_sample_monitor"],
            pre_sample,
            sample,
            pulses.coords["incident_energy"],
        )
        return pulses

    def solid_angle(self, binned: sc.DataArray) -> sc.Variable:
        """Return the solid angle of each pixel, as :func:`pixel_solid_angle`."""
        return pixel_solid_angle(binned)
