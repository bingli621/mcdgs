"""What the CSPEC diagnostics with a sample share: the two parts of a run split at the sample.

The first part runs from the source to ``SAMPLE`` and dumps the beam there into a beam file; the
second, from that beam through the sample to the detector panels, in the frame of ``SAMPLE``: the
origin is the sample, z along the beam, y up and x to the left of the beam. The beam does not depend
on the sample, so the diagnostics share it (:func:`beam_run`, :mod:`.diagnostics.sample_beams`).

The reduction, with :mod:`mcdgs.reduction`:

1. :func:`subpulse_timing` finds the sub-pulses at ``MONITOR``, ``mc_monitor``, of the first part.
   CSPEC has no beamstop monitor, so their incident energy comes from their flight from the source
   alone, leaving it at ``t0_offset``.
2. :func:`read_detector` reads the neutrons of the twelve detector panels, by pixel.
3. :func:`.normalized_events` keeps the neutrons in the arrival window of a sub-pulse, gives them
   their energy and momentum transfer, and divides them by the solid angle of their pixel
   (:func:`pixel_solid_angle`) and the flux of their sub-pulse.
"""

import math
from pathlib import Path

import numpy as np
import scipp as sc

from mcdgs.core.components import Monitor_nD
from mcdgs.diagnostics.elastic_resolution import BEAM_DIRECTION
from mcdgs.diagnostics.sample_beams import beam_params, name_suffix, run_beam, sample_free
from mcdgs.instruments.cspec.detectors import (
    PANEL_ARM_ANGLES,
    PANEL_DISTANCE,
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
from mcdgs.mcstas import Run, read_events, read_mcstas_maps
from mcdgs.reduction.binning import monitor_bins
from mcdgs.reduction.incident_energy import incident_flight
from mcdgs.reduction.inelastic import time_at_sample
from mcdgs.reduction.patches import MIN_FRACTION, find_patches
from mcdgs.reduction.solid_angle import rectangle_solid_angle

__all__ = [
    "BEAM_DIRECTION",
    "BEAM_SEED",
    "FOCUS_MARGIN",
    "MC_MONITOR_TIME_RESOLUTION",
    "MONITOR",
    "SAMPLE",
    "SAMPLE_SEED",
    "CSPECWithTimingMonitor",
    "beam_instrument",
    "beam_name",
    "beam_ncount",
    "beam_run",
    "detector_window",
    "pixel_solid_angle",
    "read_detector",
    "subpulse_timing",
    "subpulse_timing_of_run",
    "timing_monitor",
]

MONITOR = "mc_monitor"  # times the sub-pulses, before the sample
SAMPLE = "sample_pos"
MC_MONITOR_TIME_RESOLUTION = 5e-6  # s, as the pre-sample monitor of T-Rex
FOCUS_MARGIN = 1.0  # deg, the focusing window of the sample is this much wider than the detector
BEAM_SEED = 1  # the random seed of every beam
SAMPLE_SEED = 2  # that of the second parts, from the beam through the sample
BEAM_NCOUNT = 1e9  # McStas rays of a beam, from the masked source
# the beams with more rays, by name: that of the powder magnon, whose second part needs them.
# The other diagnostics at these settings read the same beam.
BEAM_NCOUNTS = {"cspec_beam_3A": 5e9}
# the control parameters that act on the sample alone: a beam has their defaults
SAMPLE_PARAMS = ("omega",)


def detector_window() -> dict[str, float]:
    """Return the focusing window that covers the twelve detector panels, seen from the sample.

    In the horizontal plane, the window runs from the outer edge of the panel at the smallest
    angle, on one side of the beam, to that of the panel at the largest, on the other. It is
    centered in the horizontal plane, which makes McStas span it exactly in height, and reaches
    the top and the bottom edges of the panels at their centers, where they are nearest and so
    the highest in angle. It is ``FOCUS_MARGIN`` wider on every side: the sample is not a point.

    Returns
    -------
    :
        ``target_x``, ``target_z``, ``focus_aw`` and ``focus_ah`` of the sample, in the frame
        of ``sample_pos``.

    Examples
    --------
    >>> window = detector_window()
    >>> round(window["focus_aw"], 2), round(window["focus_ah"], 2)
    (177.28, 55.13)
    """
    half_width = math.degrees(math.atan2(PANEL_WIDTH / 2, PANEL_DISTANCE))
    angles = [panel_angle(i) for i in range(len(PANEL_ARM_ANGLES))]
    start, stop = min(angles) - half_width, max(angles) + half_width
    elevation = math.degrees(math.atan2(PANEL_HEIGHT / 2, PANEL_DISTANCE))
    azimuth = math.radians((start + stop) / 2)
    return {
        "target_x": math.sin(azimuth),
        "target_z": math.cos(azimuth),
        "focus_aw": stop - start + 2 * FOCUS_MARGIN,
        "focus_ah": 2 * (elevation + FOCUS_MARGIN),
    }


def timing_monitor(ctrl_params: CSPECCtrlParams) -> Monitor_nD:
    """Create ``mc_monitor`` with time bins of ``MC_MONITOR_TIME_RESOLUTION``.

    Parameters
    ----------
    ctrl_params:
        The control parameters of the instrument: the monitor spans the band of ``lambda0``.

    Returns
    -------
    :
        A new monitor, in the place of ``mc_monitor``.
    """
    return mc_monitor(
        lambda_limits=wavelength_band(ctrl_params.lambda0),
        time_resolution=MC_MONITOR_TIME_RESOLUTION,
    )


class CSPECWithTimingMonitor(CSPEC):
    """CSPEC with :func:`timing_monitor` as its ``mc_monitor``, to time each sub-pulse.

    The instrument of the beams and those of the diagnostics with a sample extend it, so they all
    have the same components up to ``SAMPLE``.
    """

    def create_components(self) -> None:
        """Set the components of CSPEC, with finer time bins in ``mc_monitor``."""
        super().create_components()
        self.mc_monitor = timing_monitor(self.ctrl_params)


def beam_instrument(ctrl_params: CSPECCtrlParams) -> CSPEC:
    """Return the instrument the beams at ``SAMPLE`` are made with: CSPEC, masked, no sample.

    Its ``mc_monitor`` is :func:`timing_monitor`, as in every diagnostic with a sample, so they
    all have these components up to ``SAMPLE``, and their second parts can start from this beam.

    Parameters
    ----------
    ctrl_params:
        The control parameters; those of ``SAMPLE_PARAMS`` are left at their defaults, and
        ``source_masked`` is True, as :func:`.beam_params`.
    """
    ctrl_params = beam_params(ctrl_params, SAMPLE_PARAMS)
    return CSPECWithTimingMonitor(ctrl_params=ctrl_params)


def beam_name(ctrl_params: CSPECCtrlParams) -> str:
    """Return the run folder of the beam of ``ctrl_params``: its wavelength.

    The other parameters away from their defaults are added, as :func:`.name_suffix`; those of
    ``SAMPLE_PARAMS`` are not, since the beam does not depend on them.

    Examples
    --------
    >>> beam_name(CSPECCtrlParams(lambda0=8.0, omega=30.0))
    'cspec_beam_8A'
    >>> beam_name(CSPECCtrlParams(focused=True))
    'cspec_beam_3A_focused_True'
    """
    ctrl_params = sample_free(ctrl_params, SAMPLE_PARAMS)
    return f"cspec_beam_{ctrl_params.lambda0:g}A" + name_suffix(ctrl_params, ("lambda0",))


def beam_ncount(ctrl_params: CSPECCtrlParams) -> float:
    """Return the number of McStas rays of the beam of ``ctrl_params``.

    Examples
    --------
    >>> beam_ncount(CSPECCtrlParams()), beam_ncount(CSPECCtrlParams(lambda0=8.0))
    (5000000000.0, 1000000000.0)
    """
    return BEAM_NCOUNTS.get(beam_name(ctrl_params), BEAM_NCOUNT)


def beam_run(ctrl_params: CSPECCtrlParams, mpi: int | str | None = "auto") -> Run:
    """Return the beam at ``SAMPLE`` of ``ctrl_params``, and run McStas only if it is not there yet.

    The beam is that of :func:`beam_instrument`, with :func:`beam_ncount` rays and ``BEAM_SEED``,
    in the run folder of :func:`beam_name`, as :func:`.run_beam` gives it.

    Parameters
    ----------
    ctrl_params:
        The control parameters of the run that starts from the beam.
    mpi:
        Number of MPI processes, or ``"auto"``, if McStas runs.

    Returns
    -------
    :
        The run to ``SAMPLE``, with its beam file.
    """
    instrument = beam_instrument(ctrl_params)
    return run_beam(
        instrument,
        instrument.sample_pos,
        beam_name(ctrl_params),
        beam_ncount(ctrl_params),
        BEAM_SEED,
        mpi,
    )


def subpulse_timing(
    run: Run, instrument: CSPEC, min_fraction: float = MIN_FRACTION
) -> sc.DataArray:
    """Find the sub-pulses at ``mc_monitor``, and their incident energy and time at the sample.

    The incident energy comes from the flight from the source, leaving it at ``t0_offset``, and the time
    at the sample from the flight on.

    Parameters
    ----------
    run:
        The McStas run to the sample, with ``mc_monitor``.
    instrument:
        The instrument of the run, as it ran.
    min_fraction:
        The weakest patch that counts as a sub-pulse, as a fraction of the strongest.

    Returns
    -------
    :
        The intensity of each sub-pulse at ``mc_monitor``, in n/s, along ``subpulse``, with the
        coordinates of :func:`.incident_flight`, ``time_at_mc_monitor`` and ``time_at_sample``.
    """
    bins = {MONITOR: monitor_bins(getattr(instrument, MONITOR).bin_limits)}
    intensity = read_mcstas_maps(run, bins)[MONITOR]
    subpulses = find_patches(intensity.values, bins[MONITOR]).strongest(min_fraction)
    positions = instrument.get_positions()
    monitor_position = sc.vector(positions[MONITOR], unit="m")
    at_monitor = sc.array(dims=["subpulse"], values=subpulses.time, unit="ms")
    flight = incident_flight(
        sc.vector(positions["source"], unit="m"),
        sc.scalar(instrument.ctrl_params.t0_offset, unit="s").to(unit="ms"),
        monitor_position,
        at_monitor,
    )
    pulses = sc.DataArray(
        sc.array(dims=["subpulse"], values=subpulses.intensity, unit="1/s"),  # n/s
        coords={"time_at_mc_monitor": at_monitor, **flight},
    )
    pulses.coords["time_at_sample"] = time_at_sample(
        at_monitor,
        monitor_position,
        sc.vector(positions[SAMPLE], unit="m"),
        pulses.coords["incident_energy"],
    )
    return pulses


def subpulse_timing_of_run(to_sample: str | Path, instrument: CSPEC) -> sc.DataArray:
    """Find the sub-pulses of a run to the sample, without running McStas.

    Parameters
    ----------
    to_sample:
        The folder of the run to the sample.
    instrument:
        The instrument of the run, as it ran, as :func:`subpulse_timing`.

    Returns
    -------
    :
        The sub-pulses of :func:`subpulse_timing`.
    """
    return subpulse_timing(Run.load(Path(to_sample)), instrument)


def read_detector(from_sample: str | Path, entry: int = 1) -> sc.DataArray:
    """Read the neutrons of the twelve detector panels of a run from the sample, by pixel.

    The run has no source: the incident beam is given by its direction, ``BEAM_DIRECTION``.

    Parameters
    ----------
    from_sample:
        The folder of the run from the sample.
    entry:
        The entry to read, from 1: of a scan, the scan point.

    Returns
    -------
    :
        The neutrons of :func:`.read_events` of every panel, binned by pixel, in n/s, the panels
        one after the other along the pixel dimension.
    """
    panels = [
        read_events(from_sample, name, "source", SAMPLE, beam_direction=BEAM_DIRECTION, entry=entry)
        for name in detector_panels()
    ]
    (dim,) = panels[0].dims
    return sc.concat(panels, dim)


def pixel_solid_angle(binned: sc.DataArray) -> sc.Variable:
    """Return the solid angle of each pixel of the detector panels, seen from the sample.

    A pixel is ``PANEL_X_BINS`` of ``PANEL_WIDTH`` wide and ``PANEL_Y_BINS`` of ``PANEL_HEIGHT``
    high, on a flat panel: its normal is that of its panel, at :func:`.panel_angle` from the beam,
    found from its number, ``PANEL_PIXELS`` per panel, as :func:`.rectangle_solid_angle`.

    Parameters
    ----------
    binned:
        The neutrons by pixel, as :func:`read_detector`, with the pixel ``position``,
        ``pixel_id`` and the ``sample_position``.

    Returns
    -------
    :
        The solid angle of each pixel, in sr, along the pixel dimension.
    """
    panel = binned.coords["pixel_id"].values // PANEL_PIXELS
    angle = np.radians([panel_angle(int(i)) for i in panel])
    (dim,) = binned.dims
    normal = sc.vectors(
        dims=[dim], values=np.stack([np.sin(angle), np.zeros_like(angle), np.cos(angle)], axis=1)
    )
    return rectangle_solid_angle(
        binned.coords["position"],
        binned.coords["sample_position"],
        sc.scalar(PANEL_WIDTH / PANEL_X_BINS, unit="m"),
        sc.scalar(PANEL_HEIGHT / PANEL_Y_BINS, unit="m"),
        normal=normal,
    )
