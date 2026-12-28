"""What the T-Rex diagnostics with a sample share: the two parts of a run split at the sample.

The first part runs from the source to ``SAMPLE`` and dumps the beam there into a beam file; the
second, from that beam through the sample to ``DETECTOR``, in the frame of ``SAMPLE``: the origin is
the sample, z the axis of ``arm_mc``, straight along the beam from the pre-sample monitor to the
sample, y up and x to the left of the beam. The beam does not depend on the sample, so the
diagnostics share it (:func:`beam_run`, :mod:`.diagnostics.sample_beams`).

The reduction, with :mod:`mcdgs.reduction`:

1. :func:`subpulse_timing` finds the sub-pulses at the pre-sample and beamstop monitors of the first
   part: both come before ``SAMPLE`` in beam order. Their incident energy comes from their flight
   between the two.
2. :func:`read_detector` reads the neutrons of the banana detector, by pixel.
3. :func:`.normalized_events` keeps the neutrons in the arrival window of a sub-pulse, gives them
   their energy and momentum transfer, and divides them by the solid angle of their pixel
   (:func:`pixel_solid_angle`) and the flux of their sub-pulse.
"""

from pathlib import Path

import numpy as np
import scipp as sc

from mcdgs.diagnostics.sample_beams import beam_params, name_suffix, run_beam, sample_free
from mcdgs.instruments.trex.detectors import (
    BANANA_HEIGHT,
    BANANA_RADIUS,
    BANANA_THETA_BINS,
    BANANA_THETA_LIMITS,
    BANANA_Y_BINS,
)
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
from mcdgs.mcstas import Run, read_detector_pixels, read_events, read_mcstas_maps
from mcdgs.reduction.binning import monitor_bins
from mcdgs.reduction.inelastic import time_at_sample
from mcdgs.reduction.patches import MIN_FRACTION, find_patches, subpulse_flight
from mcdgs.reduction.solid_angle import rectangle_solid_angle

__all__ = [
    "BEAM_DIRECTION",
    "BEAM_SEED",
    "DETECTOR",
    "MONITORS",
    "SAMPLE",
    "SAMPLE_SEED",
    "beam_instrument",
    "beam_name",
    "beam_ncount",
    "beam_run",
    "pixel_solid_angle",
    "read_detector",
    "subpulse_timing",
    "subpulse_timing_of_run",
]

MONITORS = ("pre_sample_monitor", "beamstop_monitor")  # in beam order
DETECTOR = "banana_detector"
SAMPLE = "sample_pos"
BEAM_DIRECTION = (0.0, 0.0, 1.0)  # the incident beam in the frame of sample_pos: along arm_mc
BEAM_SEED = 1  # the random seed of every beam
SAMPLE_SEED = 2  # that of the second parts, from the beam through the sample
BEAM_NCOUNT = 1e9  # McStas rays of a beam, from the masked source
# the beams with more rays, by name: those of the powder magnons, whose second parts need them.
# The other diagnostics at these settings read the same beam.
BEAM_NCOUNTS = {
    # the powder transmits most of the neutrons of the high Ei at 1 Å, which reach little of its
    # table: 4 times the rays at 2 and 3 Å
    "trex_beam_1A_rr_bender_out": 2e10,
    "trex_beam_2A_ff_bender_out": 5e9,
    "trex_beam_3A_ff_bender_in": 5e9,
}
# the control parameters that act on the sample alone: a beam has their defaults
SAMPLE_PARAMS = ("omega",)


def beam_instrument(ctrl_params: TRexCtrlParams) -> TRex:
    """Return the instrument the beams at ``SAMPLE`` are made with: T-Rex, masked, no sample.

    Every diagnostic with a sample has these components up to ``SAMPLE``, so its second part can
    start from this beam.

    Parameters
    ----------
    ctrl_params:
        The control parameters; those of ``SAMPLE_PARAMS`` are left at their defaults, and
        ``source_masked`` is True, as :func:`.beam_params`.
    """
    return TRex(ctrl_params=beam_params(ctrl_params, SAMPLE_PARAMS))


def beam_name(ctrl_params: TRexCtrlParams) -> str:
    """Return the run folder of the beam of ``ctrl_params``: its wavelength, mode and bender.

    The other parameters away from their defaults are added, as :func:`.name_suffix`; those of
    ``SAMPLE_PARAMS`` are not, since the beam does not depend on them.

    Examples
    --------
    >>> beam_name(TRexCtrlParams(lambda0=1.0, mode="RR", omega=30.0))
    'trex_beam_1A_rr_bender_out'
    >>> beam_name(TRexCtrlParams(bender_in=True, b_rot=-0.5))
    'trex_beam_2A_ff_bender_in_b_rot_-0.5'
    """
    ctrl_params = sample_free(ctrl_params, SAMPLE_PARAMS)
    bender = "in" if ctrl_params.bender_in else "out"
    name = f"trex_beam_{ctrl_params.lambda0:g}A_{ctrl_params.mode.lower()}_bender_{bender}"
    return name + name_suffix(ctrl_params, ("lambda0", "mode", "bender_in"))


def beam_ncount(ctrl_params: TRexCtrlParams) -> float:
    """Return the number of McStas rays of the beam of ``ctrl_params``.

    Examples
    --------
    >>> beam_ncount(TRexCtrlParams(mode="FF")), beam_ncount(TRexCtrlParams(mode="RR"))
    (5000000000.0, 1000000000.0)
    """
    return BEAM_NCOUNTS.get(beam_name(ctrl_params), BEAM_NCOUNT)


def beam_run(ctrl_params: TRexCtrlParams, mpi: int | str | None = "auto") -> Run:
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
    run: Run,
    bins: dict[str, dict[str, sc.Variable]],
    positions: dict[str, list[float]],
    min_fraction: float = MIN_FRACTION,
) -> sc.DataArray:
    """Find the sub-pulses at both monitors, and their incident energy and time at the sample.

    The n-th sub-pulse at one monitor is the n-th at the other (:func:`.subpulse_flight`).

    Parameters
    ----------
    run:
        The McStas run to the sample, with the monitors of ``MONITORS``.
    bins:
        The bin edges of the map of each monitor, by name, as :func:`.monitor_bins`.
    positions:
        The position of every component, in m, by name, as :meth:`.Instrument.get_positions`.
    min_fraction:
        The weakest patch that counts as a sub-pulse, as a fraction of the strongest.

    Returns
    -------
    :
        The intensity of each sub-pulse at the pre-sample monitor, along ``subpulse``, with the
        coordinates of :func:`.incident_flight` between the monitors, ``time_at_pre_sample_monitor`` and
        ``time_at_sample``.

    Raises
    ------
    ValueError
        If the monitors do not have as many sub-pulses, or one arrives at the beamstop monitor first.
    """
    maps = read_mcstas_maps(run, {name: bins[name] for name in MONITORS})
    pre_sample, beamstop = (find_patches(maps[name].values, bins[name]) for name in MONITORS)
    pre_sample_position = sc.vector(positions["pre_sample_monitor"], unit="m")
    pulses = subpulse_flight(
        pre_sample,
        pre_sample_position,
        beamstop,
        sc.vector(positions["beamstop_monitor"], unit="m"),
        min_fraction=min_fraction,
    )
    for name in ("time_at_end", "wavelength_at_start"):
        del pulses.coords[name]
    pulses.coords["time_at_pre_sample_monitor"] = pulses.coords.pop("time_at_start")
    pulses.coords["time_at_sample"] = time_at_sample(
        pulses.coords["time_at_pre_sample_monitor"],
        pre_sample_position,
        sc.vector(positions[SAMPLE], unit="m"),
        pulses.coords["incident_energy"],
    )
    return pulses


def subpulse_timing_of_run(to_sample: str | Path, instrument: TRex) -> sc.DataArray:
    """Find the sub-pulses of a run to the sample, without running McStas.

    Parameters
    ----------
    to_sample:
        The folder of the run to the sample.
    instrument:
        The instrument of the run, as it ran: it gives the bins of the monitors of ``MONITORS``
        and the positions of the components.

    Returns
    -------
    :
        The sub-pulses of :func:`subpulse_timing`.
    """
    bins = {monitor: monitor_bins(getattr(instrument, monitor).bin_limits) for monitor in MONITORS}
    return subpulse_timing(Run.load(Path(to_sample)), bins, instrument.get_positions())


def read_detector(from_sample: str | Path, entry: int = 1) -> sc.DataArray:
    """Read the neutrons of the banana detector of a run from the sample, by pixel.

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
        The neutrons of :func:`.read_events`, binned by pixel, in n/s.
    """
    return read_events(
        from_sample, DETECTOR, "source", SAMPLE, beam_direction=BEAM_DIRECTION, entry=entry
    )


def detector_pixels(from_sample: str | Path) -> sc.DataArray:
    """Read where every pixel of the banana detector of a run from the sample is.

    These are the pixels of :func:`read_detector`, without their neutrons.

    Parameters
    ----------
    from_sample:
        The folder of the run from the sample.

    Returns
    -------
    :
        The pixels of :func:`.read_detector_pixels`, with their ``position`` and the
        ``sample_position``, as :func:`pixel_solid_angle` and :func:`.two_theta` take them.
    """
    return read_detector_pixels(from_sample, DETECTOR, SAMPLE)


def pixel_solid_angle(binned: sc.DataArray) -> sc.Variable:
    """Return the solid angle of each pixel of the banana detector, seen from the sample.

    A pixel is ``BANANA_THETA_BINS`` of the arc of ``BANANA_THETA_LIMITS`` wide, at
    ``BANANA_RADIUS``, and ``BANANA_Y_BINS`` of ``BANANA_HEIGHT`` high, on a cylinder around the
    vertical through the sample, as :func:`.rectangle_solid_angle`.

    Parameters
    ----------
    binned:
        The neutrons by pixel, as :func:`read_detector`, with the pixel ``position`` and the
        ``sample_position``.

    Returns
    -------
    :
        The solid angle of each pixel, in sr, along the pixel dimension.
    """
    theta_start, theta_stop = BANANA_THETA_LIMITS
    width = BANANA_RADIUS * np.radians(theta_stop - theta_start) / BANANA_THETA_BINS
    return rectangle_solid_angle(
        binned.coords["position"],
        binned.coords["sample_position"],
        sc.scalar(width, unit="m"),
        sc.scalar(BANANA_HEIGHT / BANANA_Y_BINS, unit="m"),
        shape="cylinder",
    )
