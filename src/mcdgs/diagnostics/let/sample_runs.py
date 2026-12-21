"""What the LET diagnostics with a sample share: the two parts of a run split at the sample.

A diagnostic with a sample, such as :mod:`.diagnostics.let.diffraction`, runs McStas in two parts
with :class:`.Simulation`: from the source to ``SAMPLE``, which dumps the beam there into a beam
file, then from that beam through the sample to ``DETECTOR``.

The beam at ``SAMPLE`` does not depend on the sample, so the diagnostics share it, as
:mod:`.diagnostics.sample_beams` says: :func:`beam_run` gives the beam of a set of control
parameters, made by :func:`beam_instrument`, LET without a sample, into the run folder of
:func:`beam_name`, with ``BEAM_NCOUNT`` rays and ``BEAM_SEED``. McStas runs only if that folder
does not hold that beam already. The second parts take ``SAMPLE_SEED``.

This module reduces both parts, with :mod:`mcdgs.reduction`:

1. :func:`subpulse_timing` finds the sub-pulses at ``MONITOR``, ``sample_monitor``, with
   :func:`.find_patches`, as :mod:`.diagnostics.let.neutrons_on_sample` does. ``sample_monitor``
   comes after ``SAMPLE`` in beam order, so it is in the second part, and before the sample: it
   records the beam that reaches the sample. It is at the sample, so the time of a sub-pulse
   there is when it reaches the sample; its incident energy comes from its flight from the
   source, every sub-pulse leaving it at ``pha_offset``, with :func:`.incident_flight`.
   :func:`subpulse_timing_of_run` does it for the folder of a run.
2. :func:`read_detector` reads the neutrons of the banana detector of the second part, by pixel.
   That part runs in the frame of ``SAMPLE``, which is the beam frame: the origin is the sample,
   z along the beam, ``BEAM_DIRECTION``, y up and x to the left of the beam.
3. :func:`pixel_solid_angle` gives the solid angle of each pixel, for
   :func:`.normalized_events`, which gives each neutron its energy and momentum transfer, per
   incident neutron and per steradian.

Each sample absorbs the neutrons it does not scatter, :data:`.ABSORB_UNSCATTERED`, as the
vanadium of LET_vanad.instr does: the banana runs through 0°, and LET has no beamstop, so the
direct beam would reach it.

It is not a diagnostic itself: it has no instrument of its own.
"""

from pathlib import Path

import numpy as np
import scipp as sc

from mcdgs.diagnostics.sample_beams import beam_params, name_suffix, run_beam, sample_free
from mcdgs.instruments.let.detectors import (
    BANANA_HEIGHT,
    BANANA_RADIUS,
    BANANA_THETA_BINS,
    BANANA_THETA_LIMITS,
    BANANA_Y_BINS,
)
from mcdgs.instruments.let.model import LET, Params
from mcdgs.instruments.let.samples import ABSORB_UNSCATTERED
from mcdgs.mcstas import Run, read_events, read_mcstas_maps
from mcdgs.reduction.binning import monitor_bins
from mcdgs.reduction.incident_energy import incident_flight
from mcdgs.reduction.patches import MIN_FRACTION, find_patches
from mcdgs.reduction.solid_angle import rectangle_solid_angle

__all__ = [
    "ABSORB_UNSCATTERED",
    "BEAM_DIRECTION",
    "BEAM_NCOUNT",
    "BEAM_SEED",
    "DETECTOR",
    "MONITOR",
    "SAMPLE",
    "SAMPLE_SEED",
    "beam_instrument",
    "beam_name",
    "beam_run",
    "detector_half_height",
    "pixel_solid_angle",
    "read_detector",
    "subpulse_timing",
    "subpulse_timing_of_run",
]

MONITOR = "sample_monitor"  # times the sub-pulses, at the sample, before it
DETECTOR = "banana_detector"
SAMPLE = "sample_pos"
BEAM_DIRECTION = (0.0, 0.0, 1.0)  # the incident beam in the frame of sample_pos
BEAM_SEED = 1  # the random seed of every beam
SAMPLE_SEED = 2  # that of the second parts, from the beam through the sample
BEAM_NCOUNT = 1e9  # McStas rays of every beam, from the masked source
# the control parameters that act on the sample alone: a beam has their defaults
SAMPLE_PARAMS = ("omega",)


def beam_instrument(params: Params) -> LET:
    """Return the instrument the beams at ``SAMPLE`` are made with: LET, masked, no sample.

    Every diagnostic with a sample has these components up to ``SAMPLE``, so its second part can
    start from this beam.

    Parameters
    ----------
    params:
        The control parameters; those of ``SAMPLE_PARAMS`` are left at their defaults, and
        ``source_masked`` is True, as :func:`.beam_params`.
    """
    return LET(params=beam_params(params, SAMPLE_PARAMS))


def beam_name(params: Params) -> str:
    """Return the run folder of the beam of ``params``: its incident energy.

    The other parameters away from their defaults are added, as :func:`.name_suffix`; those of
    ``SAMPLE_PARAMS`` are not, since the beam does not depend on them.

    Examples
    --------
    >>> beam_name(Params(omega=30.0))
    'let_beam_3.7meV'
    >>> beam_name(Params(ei=8.0, res="HR"))
    'let_beam_8meV_res_HR'
    """
    params = sample_free(params, SAMPLE_PARAMS)
    return f"let_beam_{params.ei:g}meV" + name_suffix(params, ("ei",))


def beam_run(params: Params, mpi: int | str | None = "auto") -> Run:
    """Return the beam at ``SAMPLE`` of ``params``, and run McStas only if it is not there yet.

    The beam is that of :func:`beam_instrument`, with ``BEAM_NCOUNT`` rays and ``BEAM_SEED``, in
    the run folder of :func:`beam_name`, as :func:`.run_beam` gives it.

    Parameters
    ----------
    params:
        The control parameters of the run that starts from the beam.
    mpi:
        Number of MPI processes, or ``"auto"``, if McStas runs.

    Returns
    -------
    :
        The run to ``SAMPLE``, with its beam file.
    """
    instrument = beam_instrument(params)
    return run_beam(
        instrument, instrument.sample_pos, beam_name(params), BEAM_NCOUNT, BEAM_SEED, mpi
    )


def detector_half_height() -> float:
    """Return how far the banana reaches above and below the horizontal plane, in deg.

    Examples
    --------
    >>> round(detector_half_height(), 2)
    29.74
    """
    return float(np.degrees(np.arctan2(BANANA_HEIGHT / 2, BANANA_RADIUS)))


def subpulse_timing(run: Run, instrument: LET, min_fraction: float = MIN_FRACTION) -> sc.DataArray:
    """Find the sub-pulses at ``sample_monitor``, and their incident energy and time at the sample.

    The sub-pulses are the patches of :func:`.find_patches` with at least ``min_fraction`` of the
    intensity of the strongest. ``sample_monitor`` is at the sample, so the time of a sub-pulse
    there is when it reaches the sample. The incident energy comes from the flight from the
    source to the sample, through :func:`.incident_flight`, every sub-pulse leaving the source at
    ``pha_offset``.

    Parameters
    ----------
    run:
        The McStas run from the sample, with ``sample_monitor``.
    instrument:
        The instrument of the run, as it ran: it gives the bins of ``sample_monitor``, the
        positions of the components and ``pha_offset``.
    min_fraction:
        The weakest patch that counts as a sub-pulse, as a fraction of the strongest.

    Returns
    -------
    :
        The intensity of each sub-pulse at ``sample_monitor``, in n/s, along ``subpulse``, with
        the coordinates of :func:`.incident_flight` from the source (``Ltotal``, ``tof``,
        ``incident_wavelength``, ``incident_energy``) and ``time_at_sample``.
    """
    bins = {MONITOR: monitor_bins(getattr(instrument, MONITOR).bin_limits)}
    intensity = read_mcstas_maps(run, bins)[MONITOR]
    subpulses = find_patches(intensity.values, bins[MONITOR]).strongest(min_fraction)
    positions = instrument.positions()
    at_sample = sc.array(dims=["subpulse"], values=subpulses.time, unit="ms")
    flight = incident_flight(
        sc.vector(positions["source"], unit="m"),
        sc.scalar(instrument.params.pha_offset, unit="s").to(unit="ms"),
        sc.vector(positions[SAMPLE], unit="m"),
        at_sample,
    )
    return sc.DataArray(
        sc.array(dims=["subpulse"], values=subpulses.intensity, unit="1/s"),  # n/s
        coords={"time_at_sample": at_sample, **flight},
    )


def subpulse_timing_of_run(from_sample: str | Path, instrument: LET) -> sc.DataArray:
    """Find the sub-pulses of a run from the sample, without running McStas.

    Parameters
    ----------
    from_sample:
        The folder of the run from the sample.
    instrument:
        The instrument of the run, as it ran, as :func:`subpulse_timing`.

    Returns
    -------
    :
        The sub-pulses of :func:`subpulse_timing`.
    """
    return subpulse_timing(Run.load(Path(from_sample)), instrument)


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
