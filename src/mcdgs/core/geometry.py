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


def rotation(rx: float, ry: float, rz: float) -> np.ndarray:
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


def place_absolute(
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
    at_rotated_absolute_dict: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for name, c in components.items():
        lab = (np.zeros(3), np.eye(3))
        at_pos, at_rot = at_rotated_absolute_dict[c.at_relative] if c.at_relative else lab
        _, rotated_rot = at_rotated_absolute_dict[c.rotated_relative] if c.rotated_relative else lab
        at = np.array([evaluate(v, instr_param_dict) for v in c.at], float)
        rx, ry, rz = (evaluate(v, instr_param_dict) for v in c.rotated)
        rot = rotation(rx, ry, rz) @ rotated_rot
        at_rotated_absolute_dict[name] = (at_pos + at_rot.T @ at, rot)
    return at_rotated_absolute_dict


def rotate_absolute(
    components: Mapping[str, "Component"], instr_param_dict: Mapping[str, float]
) -> dict[str, list[float]]:
    """Compute the angles of every component in the lab frame, as McStas ROTATED ABSOLUTE.

    Parameters
    ----------
    components:
        Components by name, in beam order, as :func:`place_absolute` takes them.
    instr_param_dict:
        Instrument parameter values by McStas name.

    Returns
    -------
    :
        ``[rx, ry, rz]`` in deg by component name: the ``rotated`` that gives the component its
        orientation when it is relative to nothing. ``ry`` is from -90 to 90.

    Examples
    --------
    >>> from mcdgs.core.components import Arm
    >>> arms = {"a": Arm(rotated=[0, 20, 0]), "b": Arm(rotated=[0, "omega", 0], relative="a")}
    >>> rotate_absolute(arms, {"omega": 10})
    {'a': [0.0, 20.0, 0.0], 'b': [0.0, 30.0, 0.0]}
    """
    placed = place_absolute(components, instr_param_dict)
    return {name: _angles_of(matrix) for name, (_, matrix) in placed.items()}


def place_relative(
    placed: tuple[np.ndarray, np.ndarray], reference: tuple[np.ndarray, np.ndarray]
) -> tuple[list[float], list[float]]:
    """Compute the ``at`` and ``rotated`` that put a component at a place in the lab frame.

    Parameters
    ----------
    placed:
        ``(position, rotation)`` of the component in the lab frame, as :func:`place_absolute`
        gives it.
    reference:
        The same of the component it is to be ``relative`` to.

    Returns
    -------
    :
        ``(at, rotated)``, in m and deg.
    """
    position, matrix = placed
    origin, axes = reference
    at = (axes @ (position - origin)).round(12) + 0.0  # + 0.0: never -0.0
    return at.tolist(), _angles_of(matrix @ axes.T)


def moves_with_params(name: str, components: Mapping[str, "Component"]) -> bool:
    """Tell whether the place of a component in the lab frame depends on an instrument parameter.

    Parameters
    ----------
    name:
        Name of the component.
    components:
        Components by name, with all that it is placed relative to.
    """
    chain = {name}  # the component and all that it is placed relative to
    to_follow = [name]
    while to_follow:
        component = components[to_follow.pop()]
        if any(isinstance(value, str) for value in (*component.at, *component.rotated)):
            return True
        references = {component.at_relative, component.rotated_relative}
        new = {r for r in references if r is not None} - chain
        chain |= new
        to_follow.extend(new)
    return False


def _angles_of(matrix: np.ndarray) -> list[float]:
    """Return the angles [rx, ry, rz], in deg, whose :func:`rotation` is a matrix.

    ``ry`` is from -90 to 90. At ±90, where ``rx`` and ``rz`` turn about the same axis, ``rz`` is 0.
    """
    cos_y = np.hypot(matrix[0, 0], matrix[1, 0])
    ry = np.arctan2(matrix[2, 0], cos_y)
    if cos_y > 1e-9:
        rx = np.arctan2(-matrix[2, 1], matrix[2, 2])
        rz = np.arctan2(-matrix[1, 0], matrix[0, 0])
    else:
        rx = np.arctan2(matrix[0, 1] * np.sign(matrix[2, 0]), matrix[1, 1])
        rz = 0.0
    return (np.degrees([rx, ry, rz]).round(10) + 0.0).tolist()  # + 0.0: never -0.0
