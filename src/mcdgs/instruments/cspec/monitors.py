"""The monitors of CSPEC.

Each monitor leaves the neutrons unchanged, and records the axes it is given.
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

from mcdgs.core.components import Monitor_nD
from mcdgs.core.components.monitors import MonitorAxes, monitor_options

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

# the bins of the time and wavelength maps. FIXME, not in CSPEC_nl-specs_1.E.xlsx: as for T-Rex
MONITOR_LAMBDA_RESOLUTION = 0.02  # Å
MONITOR_TIME_RESOLUTION = 5e-5  # s, 0.05 ms
SOURCE_MONITOR_LAMBDA_RESOLUTION = 0.05  # Å, wider, over the wider band of the source monitor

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


def source_monitor(axes: MonitorAxes) -> Monitor_nD:
    """Create the monitor at the entrance of W03-01-011.

    It is the entrance of W03-01-011: its opening, at the place and with the rotation of that
    guide on ``arm_iscs``, so it counts what enters the guide system.

    Parameters
    ----------
    axes:
        What it records, as :func:`.monitor_options` takes it.

    Returns
    -------
    :
        A new monitor, relative to ``arm_iscs``.
    """
    entrance = funnel()["guide_01_011"]
    monitor = Monitor_nD(
        xwidth=GUIDE_01_011_IN_WIDTH / MM_PER_M,
        yheight=GUIDE_01_011_IN_HEIGHT / MM_PER_M,
        restore_neutron=1,
        options=monitor_options(axes, distance=GUIDE_START_Z),
        filename="source_monitor",  # the name of the monitor, in both models
        at=list(entrance.at),
        rotated=list(entrance.rotated),
    )
    monitor.at_relative, monitor.rotated_relative = entrance.at_relative, entrance.rotated_relative
    return monitor


def beam_monitor(axes: MonitorAxes) -> Monitor_nD:
    """Create the monitor in the middle of the gap after the BBG, row 22.

    Parameters
    ----------
    axes:
        What it records, as :func:`.monitor_options` takes it.

    Returns
    -------
    :
        A new monitor, relative to ``arm_gap_bbg``.
    """
    return Monitor_nD(
        xwidth=BEAM_MONITOR_WIDTH / MM_PER_M,
        yheight=BEAM_MONITOR_HEIGHT / MM_PER_M,
        restore_neutron=1,
        options=monitor_options(axes, distance=BEAM_MONITOR_PATH),
        filename="beam_monitor",
        at=[0, 0, BEAM_MONITOR_Z / MM_PER_M],
        relative="arm_gap_bbg",
    )


def bwfa_monitor(axes: MonitorAxes) -> Monitor_nD:
    """Create the monitor in the middle of the gap after the BWFA, row 50.

    Parameters
    ----------
    axes:
        What it records, as :func:`.monitor_options` takes it.

    Returns
    -------
    :
        A new monitor, relative to ``arm_gap_bwfa``.
    """
    return Monitor_nD(
        xwidth=BWFA_MONITOR_WIDTH / MM_PER_M,
        yheight=BWFA_MONITOR_HEIGHT / MM_PER_M,
        restore_neutron=1,
        options=monitor_options(axes, distance=BWFA_MONITOR_PATH),
        filename="bwfa_monitor",
        at=[0, 0, BWFA_MONITOR_Z / MM_PER_M],
        relative="arm_gap_bwfa",
    )


def psc_monitor(axes: MonitorAxes) -> Monitor_nD:
    """Create the monitor after the pulse-shaping choppers.

    It is in their gap, halfway from ``ps2`` to the end of the gap.

    Parameters
    ----------
    axes:
        What it records, as :func:`.monitor_options` takes it.

    Returns
    -------
    :
        A new monitor, relative to ``arm_ps2``.
    """
    return Monitor_nD(
        xwidth=PSC_MONITOR_WIDTH / MM_PER_M,
        yheight=PSC_MONITOR_HEIGHT / MM_PER_M,
        restore_neutron=1,
        options=monitor_options(axes, distance=PSC_MONITOR_PATH),
        filename="psc_monitor",
        at=[0, 0, PSC_MONITOR_Z / MM_PER_M],
        relative="arm_ps2",
    )


def mc_monitor(axes: MonitorAxes) -> Monitor_nD:
    """Create the monitor after the monochromatic choppers.

    It is in their gap, halfway from ``mc2`` to the end of the gap.

    Parameters
    ----------
    axes:
        What it records, as :func:`.monitor_options` takes it.

    Returns
    -------
    :
        A new monitor, relative to ``arm_mc2``.
    """
    return Monitor_nD(
        xwidth=MC_MONITOR_WIDTH / MM_PER_M,
        yheight=MC_MONITOR_HEIGHT / MM_PER_M,
        restore_neutron=1,
        options=monitor_options(axes, distance=MC_MONITOR_PATH),
        filename="mc_monitor",
        at=[0, 0, MC_MONITOR_Z / MM_PER_M],
        relative="arm_mc2",
    )


def sample_monitor(axes: MonitorAxes) -> Monitor_nD:
    """Create the monitor at the sample position.

    It records the beam reaching the sample. It is at ``sample_pos``, before the sample.

    Parameters
    ----------
    axes:
        What it records, as :func:`.monitor_options` takes it.
    """
    return Monitor_nD(
        xwidth=SAMPLE_MONITOR_WIDTH,
        yheight=SAMPLE_MONITOR_HEIGHT,
        restore_neutron=1,
        options=monitor_options(axes, distance=SAMPLE_PATH),
        filename="sample_monitor",
        relative="sample_pos",
    )
