"""Positions and orientations of components in the lab frame, as McStas computes them.

A component sits at ``at`` (m) in the frame of the component named by its ``at_relative``
(``None`` means the lab frame). It is rotated by ``rotated`` (deg, about x, then y, then z)
relative to the frame of its ``rotated_relative``, as McStas AT and ROTATED with RELATIVE. Both
are ``relative`` unless set apart.

A value may be a McStas expression of instrument parameters such as ``"-chi"`` (see
:func:`.utils.evaluate`). A rotation is the matrix from the lab frame to the component's own
frame, as ``rot_set_rotation`` in McStas's mccode-r.c.
"""

from collections.abc import Mapping
from typing import TYPE_CHECKING

import numpy as np

from .utils import evaluate

if TYPE_CHECKING:
    from .components import Component


def rotation_from_angles(rx: float, ry: float, rz: float) -> np.ndarray:
    """Compute the McStas rotation matrix of ROTATED (rx, ry, rz).

    Parameters
    ----------
    rx, ry, rz:
        Rotation angles about x, y and z, in deg, applied in that order.

    Returns
    -------
    :
        (3, 3) matrix from the lab frame to the rotated frame.
    """
    cx, cy, cz = np.cos(np.radians([rx, ry, rz]))
    sx, sy, sz = np.sin(np.radians([rx, ry, rz]))
    return np.array(
        [
            [cy * cz, sx * sy * cz + cx * sz, sx * sz - cx * sy * cz],
            [-cy * sz, cx * cz - sx * sy * sz, sx * cz + cx * sy * sz],
            [sy, -sx * cy, cx * cy],
        ]
    )


def place_in_lab_frame(
    components: Mapping[str, "Component"], instr_param_dict: Mapping[str, float]
) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Place every component in the lab frame, as McStas ABSOLUTE.

    Each component's ``at``/``rotated`` chain is followed back to the lab frame: ``at`` in the
    frame of :attr:`~Component.at_relative`, ``rotated`` from that of
    :attr:`~Component.rotated_relative`.

    Parameters
    ----------
    components:
        Components by name, in beam order. A component placed ``relative`` to another must come
        after it.
    instr_param_dict:
        Instrument parameter values by McStas name. They resolve the expressions in ``at`` and
        ``rotated``, e.g. ``"omega"`` or ``"-chi"``.

    Returns
    -------
    :
        ``(position, rotation)`` by component name: the position in m, and the rotation matrix
        from the lab frame to the component's frame.
    """
    placed: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    lab = (np.zeros(3), np.eye(3))
    for name, c in components.items():
        origin, axes = placed[c.at_relative] if c.at_relative else lab
        _, reference = placed[c.rotated_relative] if c.rotated_relative else lab
        at = np.array([evaluate(v, instr_param_dict) for v in c.at], float)
        rx, ry, rz = (evaluate(v, instr_param_dict) for v in c.rotated)
        placed[name] = (origin + axes.T @ at, rotation_from_angles(rx, ry, rz) @ reference)
    return placed


def angles_from_rotation(rotation: np.ndarray) -> np.ndarray:
    """Compute the angles [rx, ry, rz], in deg, of a rotation matrix.

    The inverse of :func:`rotation_from_angles`.
    ``ry`` is from -90 to 90. At ±90, where ``rx`` and ``rz`` turn about the same axis, ``rz`` is 0.

    Examples
    --------
    >>> angles_from_rotation(rotation_from_angles(10, 20, 30)).round(6).tolist()
    [10.0, 20.0, 30.0]
    """
    cos_y = np.hypot(rotation[0, 0], rotation[1, 0])
    ry = np.arctan2(rotation[2, 0], cos_y)
    if cos_y > 1e-9:
        rx = np.arctan2(-rotation[2, 1], rotation[2, 2])
        rz = np.arctan2(-rotation[1, 0], rotation[0, 0])
    else:
        rx = np.arctan2(rotation[0, 1] * np.sign(rotation[2, 0]), rotation[1, 1])
        rz = 0.0
    return np.degrees([rx, ry, rz])
