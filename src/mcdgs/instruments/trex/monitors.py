"""The monitors of T-Rex.

Each monitor leaves the neutrons unchanged, and records the axes it is given. The source monitor is the entrance of guide 1;
the beam monitor in the middle of the bunker gap of row 29, after guide 4, on the arm of guide 4;
the pre-sample monitor between ``slit_mc`` and the sample; the beamstop monitor on the face of
the beamstop, but before the sample in beam order; the sample monitor at ``sample_pos``.

The beamstop is here too, behind its monitor: an absorbing plate on the beam axis just in front
of the banana detector of :mod:`.detectors`, which stops the direct beam there.
"""

from mcdgs.core.components import Beamstop, Monitor_nD
from mcdgs.core.components.monitors import MonitorAxes, monitor_options

from .detectors import BANANA_RADIUS
from .guides.bispectral import GUIDE_4_TILT, GUIDE_4A_IN_Z
from .guides.extraction import (
    GUIDE_1_IN_HEIGHT,
    GUIDE_1_IN_WIDTH,
    GUIDE_1_IN_Z,
    guides_extraction,
    z_along_arm,
)
from .guides.straight import ARM_MC_Z, SAMPLE_Z

# the bins of the time and wavelength maps; the source monitor has wider wavelength bins, over its
# wider band
MONITOR_LAMBDA_RESOLUTION = 0.02  # Å
MONITOR_TIME_RESOLUTION = 5e-5  # s, 0.05 ms
SOURCE_MONITOR_LAMBDA_RESOLUTION = 0.05  # Å
# 5 µs, of the pre-sample and the beamstop monitor, which give the incident energy: a sub-pulse
# spans a bin or two of 0.05 ms, so its mean time would move by up to half a bin, about 1 % of Ei
# over the 3.3 m between them
FINE_MONITOR_TIME_RESOLUTION = 5e-6  # s, FIXME, not in Table of Optics v3.2

SOURCE_MONITOR_Z = GUIDE_1_IN_Z  # m, the entrance of guide 1

BEAM_MONITOR_GAP_Z = 5.892  # m, cell B29
BEAM_MONITOR_GAP_LENGTH = 0.02  # m, cell D29
BEAM_MONITOR_Z = BEAM_MONITOR_GAP_Z + BEAM_MONITOR_GAP_LENGTH / 2  # m, mid-gap

PRE_SAMPLE_MONITOR_Z = 163.5  # m, FIXME, not in Table of Optics v3.2: between slit and sample
PRE_SAMPLE_MONITOR_WIDTH = 0.1  # m, FIXME, not in Table of Optics v3.2: wider than the beam
PRE_SAMPLE_MONITOR_HEIGHT = 0.1  # m, FIXME, not in Table of Optics v3.2: wider than the beam

SAMPLE_MONITOR_WIDTH = 0.1  # m, FIXME, not in Table of Optics v3.2: wider than the beam
SAMPLE_MONITOR_HEIGHT = 0.1  # m, FIXME, not in Table of Optics v3.2: wider than the beam

BEAMSTOP_GAP = 0.001  # m, FIXME, not in Table of Optics v3.2: in front of the banana detector
BEAMSTOP_DISTANCE = BANANA_RADIUS - BEAMSTOP_GAP  # m, from the sample
BEAMSTOP_WIDTH = 0.076  # m, FIXME, not in Table of Optics v3.2
BEAMSTOP_HEIGHT = 0.076  # m, FIXME, not in Table of Optics v3.2


def source_monitor(axes: MonitorAxes) -> Monitor_nD:
    """Create the monitor at the entrance of guide 1.

    It is the entrance of guide 1: its opening, at the place and with the rotation of
    ``arm_nboa``, 2.0 mm off the axis of the source and turned by the taper of the extraction
    guides, so it counts what enters guide 1.

    Parameters
    ----------
    axes:
        What it records, as :func:`.monitor_options` takes it.
    """
    entrance = guides_extraction()["arm_nboa"]  # the entrance of guide 1
    return Monitor_nD(
        xwidth=GUIDE_1_IN_WIDTH,
        yheight=GUIDE_1_IN_HEIGHT,
        restore_neutron=1,
        options=monitor_options(axes, distance=SOURCE_MONITOR_Z),
        filename="source_monitor",  # the name of the monitor, in both models
        at=list(entrance.at),  # the arm is placed absolute, as the source: the same frame
        rotated=list(entrance.rotated),
        relative="source",
    )


def beam_monitor(axes: MonitorAxes) -> Monitor_nD:
    """Create the monitor in the middle of the bunker gap of row 29.

    It records the intensity leaving guide 4.

    Parameters
    ----------
    axes:
        What it records, as :func:`.monitor_options` takes it.
    """
    return Monitor_nD(
        xwidth=0.06,  # FIXME cell E32, the entrance of guide 5
        yheight=0.046260695185495173,  # FIXME cell F32, the entrance of guide 5
        restore_neutron=1,
        options=monitor_options(axes, distance=BEAM_MONITOR_Z),
        filename="beam_monitor",
        at=[0, 0, z_along_arm(BEAM_MONITOR_Z, GUIDE_4A_IN_Z, GUIDE_4_TILT)],
        relative="arm_guide_4",
    )


def pre_sample_monitor(axes: MonitorAxes) -> Monitor_nD:
    """Create the monitor between ``slit_mc`` and the sample.

    It records the beam leaving the slit. It is ``PRE_SAMPLE_MONITOR_Z`` along the beam, on the arm
    of the monochromatic choppers.

    Parameters
    ----------
    axes:
        What it records, as :func:`.monitor_options` takes it.
    """
    return Monitor_nD(
        xwidth=PRE_SAMPLE_MONITOR_WIDTH,
        yheight=PRE_SAMPLE_MONITOR_HEIGHT,
        restore_neutron=1,
        options=monitor_options(axes, distance=PRE_SAMPLE_MONITOR_Z),
        filename="pre_sample_monitor",
        at=[0, 0, PRE_SAMPLE_MONITOR_Z - ARM_MC_Z],
        relative="arm_mc",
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
        options=monitor_options(axes, distance=SAMPLE_Z),
        filename="sample_monitor",
        relative="sample_pos",
    )


def beamstop_monitor(axes: MonitorAxes) -> Monitor_nD:
    """Create the monitor on the face of the beamstop.

    It has the size and the place of the beamstop, ``BEAMSTOP_DISTANCE`` after ``sample_pos`` on
    the beam axis, but comes before the sample in beam order, so it records the direct beam as if
    there were no sample: each neutron is taken to its plane, counted, and given back unchanged
    to the sample. ``sample_pos`` comes after it, so it hangs off ``arm_mc``, whose axis runs
    straight to the sample.

    Parameters
    ----------
    axes:
        What it records, as :func:`.monitor_options` takes it.
    """
    return Monitor_nD(
        xwidth=BEAMSTOP_WIDTH,
        yheight=BEAMSTOP_HEIGHT,
        restore_neutron=1,
        options=monitor_options(axes, distance=SAMPLE_Z + BEAMSTOP_DISTANCE),
        filename="beamstop_monitor",
        at=[0, 0, SAMPLE_Z + BEAMSTOP_DISTANCE - ARM_MC_Z],
        relative="arm_mc",
    )


def beamstop() -> Beamstop:
    """Create the beamstop, on the beam axis ``BEAMSTOP_DISTANCE`` after ``sample_pos``."""
    return Beamstop(
        xwidth=BEAMSTOP_WIDTH,
        yheight=BEAMSTOP_HEIGHT,
        at=[0, 0, BEAMSTOP_DISTANCE],
        relative="sample_pos",
    )
