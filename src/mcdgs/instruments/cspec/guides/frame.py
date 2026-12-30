"""The ISCS frame of CSPEC_nl-specs_1.E.xlsx, and the chain of guides placed from it.

CSPEC_nl-specs_1.E.xlsx, in ``reference/``, gives each element of the guide in ISCS, the frame of
the insert of beamport W3, in mm: x along the insert, y across it, z up. ``arm_iscs`` is that frame
in the McStas frame of the source, whose origin is the focal point of the sector and whose z is
along beamline W3. The insert is 0.5 deg off the beamline, toward -x.

Each element is given by its start (x, y, z) and two angles, chi and phi, in deg: the trajectory
of the guide turns down and back up by chi (the vertical S-bender) and sideways by phi (the
horizontal curve). The angles are those of the trajectory at the middle of the element, and the
sheet takes the element straight from its start at them. :func:`guide` and :func:`arm` place
it so, relative to ``arm_iscs``. :func:`chain` then places each one, where it is, relative to the
guide in front of it.

In ``arm_iscs``, McStas x is ISCS y, McStas y is ISCS z and McStas z is ISCS x, which keeps the
frame right-handed. The sheet's element runs along (cos phi cos chi, -sin phi, sin chi) in ISCS,
so McStas ROTATED (-chi, -phi, 0) is its direction, to a factor cos phi on the vertical.
"""

from typing import Any

import numpy as np

from mcdgs.core.components import Arm, Component, Guide_gravity
from mcdgs.core.geometry import angles_of, rotation

BEAMLINE_ANGLE = 138.0  # deg, cell K3 of Coords-Trans, beamline W3
ISCS_ANGLE = 137.5  # deg, cell T3 of Coords-Trans, the insert of beamport W3
ISCS_ORIGIN_X = 0.03271038285817347  # m, cell N10 of Coords-Trans
ISCS_ORIGIN_Z = 0.02437274816822491  # m, cell P10 of Coords-Trans

MM_PER_M = 1000  # the sheet's lengths are in mm


def arm_iscs() -> Arm:
    """Create the arm of the ISCS frame, in which the sheet gives every guide and gap.

    Returns
    -------
    :
        A new arm, at the ISCS origin, rotated from the beamline to the insert.
    """
    return Arm(
        at=[ISCS_ORIGIN_X, 0, ISCS_ORIGIN_Z],
        rotated=[0, ISCS_ANGLE - BEAMLINE_ANGLE, 0],
    )


def _placement(x: float, y: float, z: float, chi: float, phi: float) -> dict[str, Any]:
    """Return the McStas placement of a point and direction of the sheet, in ``arm_iscs``.

    Parameters
    ----------
    x, y, z:
        Position in ISCS, in mm.
    chi, phi:
        Vertical and horizontal angle of the trajectory, in deg.

    Returns
    -------
    :
        ``at``, ``rotated`` and ``relative`` of the component.
    """
    return {
        "at": [y / MM_PER_M, z / MM_PER_M, x / MM_PER_M],
        "rotated": [-chi, -phi, 0],
        "relative": "arm_iscs",
    }


def arm(
    x: float, y: float, z: float, chi: float = 0.0, phi: float = 0.0, distance: float = 0.0
) -> Arm:
    """Create an arm at a point of the sheet, or some way on, along the trajectory there.

    Parameters
    ----------
    x, y, z:
        Position in ISCS, in mm.
    chi, phi:
        Vertical and horizontal angle of the trajectory, in deg.
    distance:
        Distance from the point to the arm, along the trajectory, in mm.

    Returns
    -------
    :
        A new arm, relative to ``arm_iscs``.
    """
    placement = _placement(x, y, z, chi, phi)
    along = rotation(*placement["rotated"])[2]  # the direction of the trajectory
    placement["at"] = (placement["at"] + distance / MM_PER_M * along).tolist()
    return Arm(**placement)


def guide(
    *,
    x: float,
    y: float,
    z: float,
    chi: float,
    phi: float,
    length: float,
    width_in: float,
    width_out: float,
    height_in: float,
    height_out: float,
    mtop: float,
    mbottom: float,
    mleft: float,
    mright: float,
) -> Guide_gravity:
    """Create a guide element of the sheet, in mm and deg as the sheet gives it.

    Parameters
    ----------
    x, y, z:
        Start in ISCS, in mm.
    chi, phi:
        Vertical and horizontal angle of the trajectory at the middle of the element, in deg.
    length:
        Length in mm.
    width_in, width_out, height_in, height_out:
        Width and height at the entry and the exit, in mm.
    mtop, mbottom, mleft, mright:
        m-value of each mirror.

    Returns
    -------
    :
        A new guide, relative to ``arm_iscs``.
    """
    return Guide_gravity(
        w1=width_in / MM_PER_M,
        h1=height_in / MM_PER_M,
        w2=width_out / MM_PER_M,
        h2=height_out / MM_PER_M,
        l=length / MM_PER_M,
        mtop=mtop,
        mbottom=mbottom,
        mleft=mleft,
        mright=mright,
        **_placement(x, y, z, chi, phi),
    )


def chain(**sections: dict[str, Component]) -> list[dict[str, Component]]:
    """Place each guide relative to the one in front of it, where the sheet has it.

    A section of the guide starts with its own arm, ``arm_<section>``: at the entrance of its first
    guide, unless it has one already. The arm is relative to the last guide of the section
    before, that of the first section to ``arm_iscs``. The first guide is relative to the arm, and
    each other guide, and the arm of each gap, to the guide in front of it. So nothing in a
    section refers to a section before it but its arm.

    Parameters
    ----------
    **sections:
        The sections by name, in beam order, each its components by name, in beam order. Those
        relative to ``arm_iscs`` are placed, the others stay as they are.

    Returns
    -------
    :
        The sections, with their arms.
    """
    in_front = "arm_iscs"
    origin, axes = np.zeros(3), np.eye(3)  # of the component in front, in the ISCS frame
    chained = []
    for section, components in sections.items():
        arm_name = f"arm_{section}"
        if arm_name not in components:
            first = next(iter(components.values()))
            entrance = Arm(at=[*first.at], rotated=[*first.rotated], relative="arm_iscs")
            components = {arm_name: entrance, **components}
        for name, component in components.items():
            if component.relative != "arm_iscs":
                continue
            position = np.array(component.at, float)
            matrix = rotation(*map(float, component.rotated))
            # rounded, so that rotation noise reads 0.0; + 0.0: never -0.0
            component.at = ((axes @ (position - origin)).round(12) + 0.0).tolist()
            component.rotated = (angles_of(matrix @ axes.T).round(12) + 0.0).tolist()
            component.relative = in_front
            if name == arm_name or isinstance(component, Guide_gravity):
                in_front, origin, axes = name, position, matrix
        chained.append(components)
    return chained
