"""Measurements on CSPEC: the sub-pulses at ``mc_monitor``, and the twelve detector panels."""

import numpy as np
import scipp as sc

from mcdgs.core.components import Component
from mcdgs.instruments.cspec.detectors import (
    PANEL_HEIGHT,
    PANEL_PIXELS,
    PANEL_WIDTH,
    PANEL_X_BINS,
    PANEL_Y_BINS,
    detector_panels,
    panel_angle,
)
from mcdgs.instruments.cspec.model import CSPEC, CSPECCtrlParams
from mcdgs.instruments.cspec.monitors import mc_monitor
from mcdgs.instruments.cspec.sources import wavelength_band
from mcdgs.mcstas import read_mcstas_maps
from mcdgs.reduction.binning import monitor_bins
from mcdgs.reduction.inelastic import time_at_sample
from mcdgs.reduction.patches import find_patches, subpulse_flight_from_source
from mcdgs.reduction.solid_angle import rectangle_solid_angle

from .base import Measurement, MeasurementRuns
from .beam import BEAM_NCOUNT, SAMPLE, Beam, beam_params, name_suffix

MONITOR = "mc_monitor"  # times the sub-pulses, before the sample
MC_MONITOR_TIME_RESOLUTION = 5e-6  # s, as the pre-sample monitor of T-Rex
# the beams with more rays, by name: that of the powder magnon, whose second run needs them.
# The other measurements at these settings start from the same beam.
BEAM_NCOUNTS = {"cspec_beam_3A": 5e9}


class CSPECWithTimingMonitor(CSPEC):
    """CSPEC with time bins of ``MC_MONITOR_TIME_RESOLUTION`` in ``mc_monitor``, for each sub-pulse.

    The instrument of a :class:`CSPECMeasurement`, and that of its beam: both have the same
    components up to the sample.
    """

    def create_components(
        self, ctrl_params: CSPECCtrlParams, sample: Component | None = None
    ) -> dict[str, Component]:
        """Create the components of CSPEC, with finer time bins in ``mc_monitor``."""
        band = wavelength_band(ctrl_params.lambda0)
        monitor = mc_monitor(band, time_step=MC_MONITOR_TIME_RESOLUTION)
        return super().create_components(ctrl_params, sample) | {"mc_monitor": monitor}


class CSPECMeasurement(Measurement[CSPECWithTimingMonitor]):
    """A sample measured on CSPEC.

    Examples
    --------
    The beam is named after its wavelength, then the other parameters away from their defaults;
    ``omega`` turns the sample alone:

    >>> ctrl_params = CSPECCtrlParams(omega=30.0)
    >>> beam = CSPECMeasurement(CSPECWithTimingMonitor(ctrl_params), "example").beam
    >>> beam.name, beam.ncount
    ('cspec_beam_3A', 5000000000.0)
    >>> ctrl_params = CSPECCtrlParams(lambda0=8.0, focused=True)
    >>> CSPECMeasurement(CSPECWithTimingMonitor(ctrl_params), "example").beam.name
    'cspec_beam_8A_focused_True'
    """

    detectors = tuple(detector_panels())

    def shared_beam(self) -> Beam:
        """Return the beam of CSPEC without a sample, with the rays of ``BEAM_NCOUNTS``."""
        ctrl_params = beam_params(self.instrument.ctrl_params)
        name = f"cspec_beam_{ctrl_params.lambda0:g}A" + name_suffix(ctrl_params, ("lambda0",))
        return Beam(CSPECWithTimingMonitor(ctrl_params), name, BEAM_NCOUNTS.get(name, BEAM_NCOUNT))

    def subpulses(self, runs: MeasurementRuns) -> sc.DataArray:
        """Find the sub-pulses at ``mc_monitor`` of the beam, and time them from the source.

        CSPEC has no beamstop monitor, so the incident energy comes from the flight from the
        source alone, leaving it at ``t0_offset``, and the time at the sample from the flight on.

        Returns
        -------
        :
            The flux of each sub-pulse at ``mc_monitor``, in n/s, along ``subpulse``, with the
            coordinates of :func:`.incident_flight`, ``time_at_mc_monitor`` and
            ``time_at_sample``.
        """
        bins = {MONITOR: monitor_bins(self.instrument.mc_monitor.bin_limits)}
        intensity = read_mcstas_maps(runs.to_sample, bins)[MONITOR]
        positions = self.instrument.get_positions()
        source, monitor, sample = (
            sc.vector(positions[name], unit="m") for name in ("source", MONITOR, SAMPLE)
        )
        pulses = subpulse_flight_from_source(
            find_patches(intensity.values, bins[MONITOR]),
            source,
            sc.scalar(self.instrument.ctrl_params.t0_offset, unit="s"),
            monitor,
        )
        del pulses.coords["wavelength_at_end"]
        pulses.coords["time_at_mc_monitor"] = pulses.coords.pop("time_at_end")
        pulses.coords["time_at_sample"] = time_at_sample(
            pulses.coords["time_at_mc_monitor"], monitor, sample, pulses.coords["incident_energy"]
        )
        return pulses

    @staticmethod
    def solid_angle(binned: sc.DataArray) -> sc.Variable:
        """Return the solid angle of each pixel of the detector panels, seen from the sample.

        A pixel is ``PANEL_X_BINS`` of ``PANEL_WIDTH`` wide and ``PANEL_Y_BINS`` of ``PANEL_HEIGHT``
        high, on a flat panel: its normal is that of its panel, at :func:`.panel_angle` from the beam,
        found from its number, ``PANEL_PIXELS`` per panel, as :func:`.rectangle_solid_angle`.

        Parameters
        ----------
        binned:
            The neutrons by pixel, with the pixel ``position``, ``pixel_id`` and the
            ``sample_position``.

        Returns
        -------
        :
            The solid angle of each pixel, in sr, along the pixel dimension.
        """
        panel = binned.coords["pixel_id"].values // PANEL_PIXELS
        angle = np.radians([panel_angle(int(i)) for i in panel])
        normal = sc.vectors(
            dims=binned.dims,
            values=np.stack([np.sin(angle), np.zeros_like(angle), np.cos(angle)], axis=1),
        )
        return rectangle_solid_angle(
            binned.coords["position"],
            binned.coords["sample_position"],
            sc.scalar(PANEL_WIDTH / PANEL_X_BINS, unit="m"),
            sc.scalar(PANEL_HEIGHT / PANEL_Y_BINS, unit="m"),
            normal=normal,
        )
