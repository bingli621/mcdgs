"""The monitors of CSPEC.

Each monitor records one 2D map of time against wavelength, whose ranges and steps are its
arguments, and leaves the neutrons unchanged.
In the order of the beam, at the places of the monitors of drcspec:

- ``source_monitor``: the entrance of W03-01-011, where the guide system begins;
- ``beam_monitor``: the middle of the gap after the BBG, row 22, 5.9 m from the moderator;
- ``bwfa_monitor``: the middle of the gap after the BWFA, row 50, which the sheet keeps "for
  monitor etc.", 27.9 m;
- ``psc_monitor``: in the gap of the pulse-shaping choppers, halfway from ``ps2`` to its end,
  105.7 m;
- ``mc_monitor``: in the gap of the monochromatic choppers, halfway from ``mc2`` to its end,
  158.5 m;
- ``sample_monitor``: at ``sample_pos``, before the sample, 160.0 m.

CSPEC_nl-specs_1.E.xlsx has no monitors. Each monitor in a gap is as large as the entrance of
the guide after it, and the bins are those of the monitors of T-Rex.
"""

from mcdgs.core import time_range_from_band
from mcdgs.core.components import Monitor_nD
from mcdgs.core.components.sources.ess import ESS_SOURCE_LENGTH

from .guides.bender import (
    ARM_GAP_BBG_PATH,
    ARM_GAP_BWFA_PATH,
    GAP_BBG_LENGTH,
    GAP_BWFA_LENGTH,
    GUIDE_01_011_IN_HEIGHT,
    GUIDE_01_011_IN_WIDTH,
    GUIDE_START_Z,
    funnel,
)
from .guides.frame import MM_PER_M
from .guides.straight import MC2_GAP_BEFORE, MC2_PATH, PS2_GAP_BEFORE, PS2_PATH, SAMPLE_PATH
from .sources import L_MAX, L_MIN

# the monitors in the gaps: FIXME, not in CSPEC_nl-specs_1.E.xlsx
BEAM_MONITOR_Z = GAP_BBG_LENGTH / 2  # mm, from the start of the gap, its middle
BEAM_MONITOR_PATH = ARM_GAP_BBG_PATH + BEAM_MONITOR_Z / MM_PER_M  # m
BEAM_MONITOR_WIDTH = 70  # mm, FIXME cell X23, the entrance of W03-03-01
BEAM_MONITOR_HEIGHT = 55  # mm, FIXME cell Z23, the entrance of W03-03-01

BWFA_MONITOR_Z = GAP_BWFA_LENGTH / 2  # mm, from the start of the gap, its middle
BWFA_MONITOR_PATH = ARM_GAP_BWFA_PATH + BWFA_MONITOR_Z / MM_PER_M  # m
BWFA_MONITOR_WIDTH = 70  # mm, FIXME cell X51, the entrance of W03-06-011
BWFA_MONITOR_HEIGHT = 55  # mm, FIXME cell Z51, the entrance of W03-06-011

PSC_GAP_LENGTH = 107.31  # mm, cell T134
# halfway from ps2 to the end of the gap. FIXME, not in CSPEC_nl-specs_1.E.xlsx
PSC_MONITOR_Z = (PSC_GAP_LENGTH - PS2_GAP_BEFORE) / 2  # mm, from ps2
PSC_MONITOR_PATH = PS2_PATH + PSC_MONITOR_Z / MM_PER_M  # m
PSC_MONITOR_WIDTH = 114.66  # mm, FIXME cell X135, the entrance of W03-08-01
PSC_MONITOR_HEIGHT = 73.89  # mm, FIXME cell Z135, the entrance of W03-08-01

MC_GAP_LENGTH = 72.97  # mm, cell T188
# halfway from mc2 to the end of the gap. FIXME, not in CSPEC_nl-specs_1.E.xlsx
MC_MONITOR_Z = (MC_GAP_LENGTH - MC2_GAP_BEFORE) / 2  # mm, from mc2
MC_MONITOR_PATH = MC2_PATH + MC_MONITOR_Z / MM_PER_M  # m
MC_MONITOR_WIDTH = 22.58  # mm, FIXME cell X189, the entrance of W03-09-02
MC_MONITOR_HEIGHT = 49  # mm, FIXME cell Z189, the entrance of W03-09-02

SAMPLE_MONITOR_WIDTH = 0.1  # m, FIXME, not in CSPEC_nl-specs_1.E.xlsx: wider than the beam
SAMPLE_MONITOR_HEIGHT = 0.1  # m, FIXME, not in CSPEC_nl-specs_1.E.xlsx: wider than the beam


def source_monitor(
    lambda_range: tuple[float, float] = (L_MIN, L_MAX),
    lambda_step: float = 0.05,
    time_range: tuple[float, float] | None = None,
    time_step: float = 5e-5,
) -> Monitor_nD:
    """Create the time and wavelength monitor at the entrance of W03-01-011.

    It is the entrance of W03-01-011: its opening, at the place and with the rotation of that
    guide on ``arm_iscs``, so it counts what enters the guide system.

    Parameters
    ----------
    lambda_range:
        Start and stop of the wavelength axis, in Å. The default is the widest band the source
        simulates.
    lambda_step:
        Width of a wavelength bin, in Å.
    time_range:
        Start and stop of the time axis, in s. ``None`` covers the times at which the wavelengths
        reach the monitor, see :func:`.time_range_from_band`.
    time_step:
        Width of a time bin, in s.

    Returns
    -------
    :
        A new monitor, relative to ``arm_iscs``.
    """
    if time_range is None:
        time_range = time_range_from_band(GUIDE_START_Z, lambda_range, ESS_SOURCE_LENGTH)
    entrance = funnel()["guide_01_011"]
    monitor = Monitor_nD(
        xwidth=GUIDE_01_011_IN_WIDTH / MM_PER_M,
        yheight=GUIDE_01_011_IN_HEIGHT / MM_PER_M,
        restore_neutron=1,
        options=Monitor_nD.options_from_axes(
            {"time": (*time_range, time_step), "lambda": (*lambda_range, lambda_step)}
        ),
        filename="source_monitor",  # the name of the monitor, in both models
        at=list(entrance.at),
        rotated=list(entrance.rotated),
    )
    monitor.at_relative, monitor.rotated_relative = entrance.at_relative, entrance.rotated_relative
    return monitor


def beam_monitor(
    lambda_range: tuple[float, float],
    lambda_step: float = 0.02,
    time_range: tuple[float, float] | None = None,
    time_step: float = 5e-5,
) -> Monitor_nD:
    """Create the time and wavelength monitor in the middle of the gap after the BBG, row 22.

    Parameters
    ----------
    lambda_range:
        Start and stop of the wavelength axis, in Å, such as the band of the source.
    lambda_step:
        Width of a wavelength bin, in Å.
    time_range:
        Start and stop of the time axis, in s. ``None`` covers the times at which the wavelengths
        reach the monitor, see :func:`.time_range_from_band`.
    time_step:
        Width of a time bin, in s.

    Returns
    -------
    :
        A new monitor, relative to ``arm_gap_bbg``.
    """
    if time_range is None:
        time_range = time_range_from_band(BEAM_MONITOR_PATH, lambda_range, ESS_SOURCE_LENGTH)
    return Monitor_nD(
        xwidth=BEAM_MONITOR_WIDTH / MM_PER_M,
        yheight=BEAM_MONITOR_HEIGHT / MM_PER_M,
        restore_neutron=1,
        options=Monitor_nD.options_from_axes(
            {"time": (*time_range, time_step), "lambda": (*lambda_range, lambda_step)}
        ),
        filename="beam_monitor",
        at=[0, 0, BEAM_MONITOR_Z / MM_PER_M],
        relative="arm_gap_bbg",
    )


def bwfa_monitor(
    lambda_range: tuple[float, float],
    lambda_step: float = 0.02,
    time_range: tuple[float, float] | None = None,
    time_step: float = 5e-5,
) -> Monitor_nD:
    """Create the time and wavelength monitor in the middle of the gap after the BWFA, row 50.

    Parameters
    ----------
    lambda_range, lambda_step, time_range, time_step:
        As in :func:`beam_monitor`.

    Returns
    -------
    :
        A new monitor, relative to ``arm_gap_bwfa``.
    """
    if time_range is None:
        time_range = time_range_from_band(BWFA_MONITOR_PATH, lambda_range, ESS_SOURCE_LENGTH)
    return Monitor_nD(
        xwidth=BWFA_MONITOR_WIDTH / MM_PER_M,
        yheight=BWFA_MONITOR_HEIGHT / MM_PER_M,
        restore_neutron=1,
        options=Monitor_nD.options_from_axes(
            {"time": (*time_range, time_step), "lambda": (*lambda_range, lambda_step)}
        ),
        filename="bwfa_monitor",
        at=[0, 0, BWFA_MONITOR_Z / MM_PER_M],
        relative="arm_gap_bwfa",
    )


def psc_monitor(
    lambda_range: tuple[float, float],
    lambda_step: float = 0.02,
    time_range: tuple[float, float] | None = None,
    time_step: float = 5e-5,
) -> Monitor_nD:
    """Create the time and wavelength monitor after the pulse-shaping choppers.

    It is in their gap, halfway from ``ps2`` to the end of the gap.

    Parameters
    ----------
    lambda_range, lambda_step, time_range, time_step:
        As in :func:`beam_monitor`.

    Returns
    -------
    :
        A new monitor, relative to ``arm_ps2``.
    """
    if time_range is None:
        time_range = time_range_from_band(PSC_MONITOR_PATH, lambda_range, ESS_SOURCE_LENGTH)
    return Monitor_nD(
        xwidth=PSC_MONITOR_WIDTH / MM_PER_M,
        yheight=PSC_MONITOR_HEIGHT / MM_PER_M,
        restore_neutron=1,
        options=Monitor_nD.options_from_axes(
            {"time": (*time_range, time_step), "lambda": (*lambda_range, lambda_step)}
        ),
        filename="psc_monitor",
        at=[0, 0, PSC_MONITOR_Z / MM_PER_M],
        relative="arm_ps2",
    )


def mc_monitor(
    lambda_range: tuple[float, float],
    lambda_step: float = 0.02,
    time_range: tuple[float, float] | None = None,
    time_step: float = 5e-5,
) -> Monitor_nD:
    """Create the time and wavelength monitor after the monochromatic choppers.

    It is in their gap, halfway from ``mc2`` to the end of the gap.

    Parameters
    ----------
    lambda_range, lambda_step, time_range, time_step:
        As in :func:`beam_monitor`.

    Returns
    -------
    :
        A new monitor, relative to ``arm_mc2``.
    """
    if time_range is None:
        time_range = time_range_from_band(MC_MONITOR_PATH, lambda_range, ESS_SOURCE_LENGTH)
    return Monitor_nD(
        xwidth=MC_MONITOR_WIDTH / MM_PER_M,
        yheight=MC_MONITOR_HEIGHT / MM_PER_M,
        restore_neutron=1,
        options=Monitor_nD.options_from_axes(
            {"time": (*time_range, time_step), "lambda": (*lambda_range, lambda_step)}
        ),
        filename="mc_monitor",
        at=[0, 0, MC_MONITOR_Z / MM_PER_M],
        relative="arm_mc2",
    )


def sample_monitor(
    lambda_range: tuple[float, float],
    lambda_step: float = 0.02,
    time_range: tuple[float, float] | None = None,
    time_step: float = 5e-5,
) -> Monitor_nD:
    """Create the time and wavelength monitor at the sample position.

    It records the beam reaching the sample. It is at ``sample_pos``, before the sample.

    Parameters
    ----------
    lambda_range, lambda_step, time_range, time_step:
        As in :func:`beam_monitor`.
    """
    if time_range is None:
        time_range = time_range_from_band(SAMPLE_PATH, lambda_range, ESS_SOURCE_LENGTH)
    return Monitor_nD(
        xwidth=SAMPLE_MONITOR_WIDTH,
        yheight=SAMPLE_MONITOR_HEIGHT,
        restore_neutron=1,
        options=Monitor_nD.options_from_axes(
            {"time": (*time_range, time_step), "lambda": (*lambda_range, lambda_step)}
        ),
        filename="sample_monitor",
        relative="sample_pos",
    )
