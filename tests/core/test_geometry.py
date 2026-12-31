import numpy as np
import pytest

from mcdgs.core import place_in_lab_frame, rotation_from_angles
from mcdgs.core.components import Arm


def test_a_rotation_takes_the_lab_frame_to_the_rotated_one():
    assert rotation_from_angles(0, 0, 0) == pytest.approx(np.eye(3))
    # rotated +90 deg about y: the frame's z is the lab's x, so lab x is z in the frame
    assert rotation_from_angles(0, 90, 0) @ [1, 0, 0] == pytest.approx([0, 0, 1])


def test_place_in_lab_frame_follows_at_rotated_and_relative():
    components = {
        "a": Arm(at=[0, 0, 1]),
        "b": Arm(at=[0, 0, 0], rotated=[0, "omega", 0], relative="a"),
        "c": Arm(at=[0, 0, 2], relative="b"),  # 2 m along b's z
        "d": Arm(at=[0, 0, 1], rotated=[0, "-omega", 0], relative="c"),
    }
    placed = place_in_lab_frame(components, {"omega": 90})
    assert placed["c"][0] == pytest.approx([2, 0, 1])  # b's z is the lab's x
    assert placed["d"][0] == pytest.approx([3, 0, 1])
    assert placed["d"][1] == pytest.approx(np.eye(3))  # turned back


def test_at_relative_and_rotated_relative_place_at_and_rotated_in_their_own_frames():
    components = {
        "a": Arm(at=[0, 0, 1]),
        "b": Arm(at=[0, 0, 0], rotated=[0, 90, 0], relative="a"),
        # 1 m along b's z, the lab's x, but turned from a, so not turned at all
        "c": Arm(at=[0, 0, 1], relative="b", _rotated_reference="a"),
        # 1 m along a's z, turned as b
        "d": Arm(at=[0, 0, 1], relative="b", _at_reference="a"),
    }
    placed = place_in_lab_frame(components, {})
    assert placed["c"][0] == pytest.approx([1, 0, 1])
    assert placed["c"][1] == pytest.approx(np.eye(3))
    assert placed["d"][0] == pytest.approx([0, 0, 2])
    assert placed["d"][1] == pytest.approx(rotation_from_angles(0, 90, 0))
