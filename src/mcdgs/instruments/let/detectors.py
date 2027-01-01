"""The sample position and the detector of LET.

``sample_pos``, the arm at the sample, is 25 m from the moderator. LET_vanad.instr also has an
arm there turned 90° about +y, ``detector_arm``, which nothing is placed on.

The detector is a cylinder 3.5 m around the sample and 4 m high, as in LET_vanad.instr, which
reaches ±29.7° vertically. It spans −40° to 140° in the horizontal plane, 0° along the beam and
positive toward +x, as Bewley et al. (2011) give LET, where LET_vanad.instr has 5° to 140°: in
295 pixels, each 0.61° wide as those of LET_vanad.instr, by 136 in height, numbered from 0 as
Mantid does. It is one bank across the beam: the neutrons that go straight through the sample
reach it near 0°. It lists every neutron that reaches it, with its pixel and time.
"""

import math

from mcdgs.core.components import Arm, Monitor_nD

L_SAMPLE = 25.0  # m, the sample, from the moderator
BANANA_RADIUS = 3.5  # m
BANANA_HEIGHT = 4.0  # m
BANANA_THETA_LIMITS = (-40, 140)  # deg, from the beam, positive toward +x
BANANA_THETA_BINS = 295  # each 0.61 deg wide, as those of LET_vanad.instr
BANANA_Y_BINS = 136
BANANA_OPTIONS = (  # those of LET_vanad.instr, but over BANANA_THETA_LIMITS
    f"mantid banana theta bins={BANANA_THETA_BINS} "
    f"limits=[{BANANA_THETA_LIMITS[0]}, {BANANA_THETA_LIMITS[1]}] y bins={BANANA_Y_BINS}, "
    "neutron pixel min=0 t, list all neutrons"
)


def sample_pos() -> Arm:
    """Create the arm at the sample position, ``L_SAMPLE`` from the moderator."""
    return Arm(at=[0, 0, L_SAMPLE], relative="origin")


def detector_arm() -> Arm:
    """Create the arm of LET_vanad.instr at the sample, turned 90° about +y."""
    return Arm(at=[0, 0, 0], rotated=[0, 90, 0], relative="sample_pos")


def banana_detector() -> Monitor_nD:
    """Create the detector, a cylinder of ``BANANA_RADIUS`` around the sample.

    Returns
    -------
    :
        A new monitor, relative to ``sample_pos``.
    """
    return Monitor_nD(
        radius=BANANA_RADIUS,
        yheight=BANANA_HEIGHT,
        restore_neutron=1,
        options=BANANA_OPTIONS,
        filename="banana_detector",
        at=[0, 0, 0],
        relative="sample_pos",
    )


def detector_half_height() -> float:
    """Return how far the banana reaches above and below the horizontal plane, in deg.

    Examples
    --------
    >>> round(detector_half_height(), 2)
    29.74
    """
    return math.degrees(math.atan2(BANANA_HEIGHT / 2, BANANA_RADIUS))
