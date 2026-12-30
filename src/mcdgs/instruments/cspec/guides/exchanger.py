"""The guide exchanger of CSPEC, row 191: the unfocused guide W03-10-01 or the focusing nose.

CSPEC_nl-specs_1.E.xlsx leaves the guide exchanger to be defined, and gives only its start, 10 mm
after the exit of W03-09-02. Here it starts 31 mm after that exit, and holds one of two ends,
chosen by their ``when`` condition; none of either is from the sheet:

- W03-10-01, the unfocused guide, straight, 750 mm long, 22.6 mm wide and 49 mm high, m = 3.5;
- the focusing nose, 751 mm long, of two nested mirror optics (``FlatEllipse_finite_mirror``):
  450 mm focusing in y, then, 10 mm on, 291 mm focusing in x.

Both ends are placed relative to ``arm_guide_exchanger``, at the start of the guide exchanger,
along the trajectory. The beam flies free from their exit to the sample position.
"""

import math

from mcdgs.core.components import Arm, Component, FlatEllipse_finite_mirror, Guide_gravity

from .frame import arm
from .straight import (
    GUIDE_09_02_OUT_X,
    GUIDE_09_02_OUT_Y,
    GUIDE_09_02_OUT_Z,
    GUIDE_09_02_PHI,
    sample_pos,
)

# the start of the guide exchanger: the gap from the exit of W03-09-02, along the trajectory
GUIDE_10_01_GAP = 31  # mm, FIXME, not in CSPEC_nl-specs_1.E.xlsx
GUIDE_10_01_X = GUIDE_09_02_OUT_X + GUIDE_10_01_GAP * math.cos(math.radians(GUIDE_09_02_PHI))
GUIDE_10_01_Y = GUIDE_09_02_OUT_Y - GUIDE_10_01_GAP * math.sin(math.radians(GUIDE_09_02_PHI))

# the focusing nose, along the trajectory from the start of the guide exchanger
NOSE_LENGTH = 0.751  # m, FIXME, not in CSPEC_nl-specs_1.E.xlsx
NOSE_VERTICAL_LENGTH = 0.45  # m, FIXME, not in CSPEC_nl-specs_1.E.xlsx
NOSE_GAP = 0.01  # m, between its two optics, FIXME, not in CSPEC_nl-specs_1.E.xlsx
NOSE_HORIZONTAL_Z = NOSE_VERTICAL_LENGTH + NOSE_GAP
NOSE_HORIZONTAL_LENGTH = NOSE_LENGTH - NOSE_HORIZONTAL_Z  # 0.291 m


def guide_exchanger() -> dict[str, Component]:
    """Create the guide exchanger with both of its ends, and the sample position after it.

    Returns
    -------
    :
        Components by name, in beam order. The instrument parameter ``focused`` chooses the end:
        0 the unfocused guide, 1 the focusing nose.
    """
    return {
        "arm_guide_exchanger": arm_guide_exchanger(),
        "guide_10_01": guide_10_01(when="focused==0"),
        "nose_vertical": nose_vertical(when="focused==1"),
        "nose_horizontal": nose_horizontal(when="focused==1"),
        "sample_pos": sample_pos(),
    }


def arm_guide_exchanger() -> Arm:
    """Create the arm at the start of the guide exchanger, which the focusing nose hangs off.

    Returns
    -------
    :
        A new arm, relative to ``arm_iscs``, along the trajectory.
    """
    return arm(x=GUIDE_10_01_X, y=GUIDE_10_01_Y, z=GUIDE_09_02_OUT_Z, phi=GUIDE_09_02_PHI)


def guide_10_01(when: str | None = None) -> Guide_gravity:
    """Create W03-10-01, the unfocused guide in the guide exchanger.

    Parameters
    ----------
    when:
        McStas condition for the guide to act, such as ``"focused==0"``. None, the default,
        always.

    Returns
    -------
    :
        A new guide at ``arm_guide_exchanger``.
    """
    return Guide_gravity(  # row 191, all FIXME, not in CSPEC_nl-specs_1.E.xlsx
        w1=0.0226,  # m
        h1=0.049,  # m
        w2=0.0226,  # m
        h2=0.049,  # m
        l=0.75,  # m
        mleft=3.5,
        mright=3.5,
        mtop=3.5,
        mbottom=3.5,
        at=[0, 0, 0],
        relative="arm_guide_exchanger",
        when=when,
    )


def nose_vertical(when: str | None = None) -> FlatEllipse_finite_mirror:
    """Create the first optic of the focusing nose, which focuses in y.

    Parameters
    ----------
    when:
        McStas condition for the optic to act, such as ``"focused==1"``. None, the default,
        always.

    Returns
    -------
    :
        A new optic at ``arm_guide_exchanger``, rotated 90 deg about z, so it focuses in y.
    """
    return _nose_optic(
        focus_start=-4.0,  # m, FIXME, not in CSPEC_nl-specs_1.E.xlsx
        focus_end=1.1,  # m, FIXME, not in CSPEC_nl-specs_1.E.xlsx
        length=NOSE_VERTICAL_LENGTH,
        r_0=0.0255,  # m, FIXME, not in CSPEC_nl-specs_1.E.xlsx
        nummirror=4,  # FIXME, not in CSPEC_nl-specs_1.E.xlsx
        z=0,
        z_rotation=90,  # so it focuses in y
        when=when,
    )


def nose_horizontal(when: str | None = None) -> FlatEllipse_finite_mirror:
    """Create the second optic of the focusing nose, which focuses in x.

    Parameters
    ----------
    when:
        McStas condition for the optic to act, such as ``"focused==1"``. None, the default,
        always.

    Returns
    -------
    :
        A new optic, ``NOSE_GAP`` after the first, relative to ``arm_guide_exchanger``.
    """
    return _nose_optic(
        focus_start=-0.45,  # m, FIXME, not in CSPEC_nl-specs_1.E.xlsx
        focus_end=0.55,  # m, FIXME, not in CSPEC_nl-specs_1.E.xlsx
        length=NOSE_HORIZONTAL_LENGTH,
        r_0=0.0112,  # m, FIXME, not in CSPEC_nl-specs_1.E.xlsx
        nummirror=4,  # FIXME, not in CSPEC_nl-specs_1.E.xlsx
        z=NOSE_HORIZONTAL_Z,
        z_rotation=0,
        when=when,
    )


def _nose_optic(
    *,
    focus_start: float,
    focus_end: float,
    length: float,
    r_0: float,
    nummirror: int,
    z: float,
    z_rotation: float,
    when: str | None,
) -> FlatEllipse_finite_mirror:
    """Create an optic of the focusing nose, with the mirrors both optics share.

    Parameters
    ----------
    focus_start, focus_end:
        z of the left and the right focal point, in m, from the start of the optic. The spacing
        of the mirrors is computed for a source at the left one.
    length:
        Length of the mirrors, in m.
    r_0:
        Distance from the optical axis to the first mirror at its start, in m.
    nummirror:
        Number of mirrors.
    z:
        Start of the optic, in m, from ``arm_guide_exchanger``.
    z_rotation:
        Rotation about z, in deg: 0 focuses in x, 90 in y.
    when:
        McStas condition for the optic to act. None, always.

    Returns
    -------
    :
        A new optic, relative to ``arm_guide_exchanger``.
    """
    return FlatEllipse_finite_mirror(
        sourceDist=focus_start,
        LStart=focus_start,
        LEnd=focus_end,
        lStart=0,
        lEnd=length,
        r_0=r_0,
        nummirror=nummirror,
        # the mirrors, FIXME, not in CSPEC_nl-specs_1.E.xlsx
        mf=3.5,
        mb=3.5,
        R0=0.99,
        Qc=0.021,  # 1/Å
        W=0.003,  # 1/Å
        alpha=6.07,  # Å
        mirror_width=0.0003,  # m
        mirror_sidelength=0.1,  # m
        doubleReflections=1,  # the back of each mirror reflects too
        at=[0, 0, z],
        rotated=[0, 0, z_rotation],
        relative="arm_guide_exchanger",
        when=when,
    )
