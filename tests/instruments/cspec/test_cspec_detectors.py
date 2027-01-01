import math

import pytest

from mcdgs.instruments.cspec.detectors import (
    FOCUS_MARGIN,
    PANEL_ARM_ANGLES,
    PANEL_DISTANCE,
    PANEL_HEIGHT,
    PANEL_WIDTH,
    detector_window,
    panel_angle,
)


def test_the_window_covers_every_panel_with_its_margin():
    window = detector_window()
    center = math.degrees(math.atan2(window["target_x"], window["target_z"]))
    half_width = math.degrees(math.atan2(PANEL_WIDTH / 2, PANEL_DISTANCE))
    for i in range(len(PANEL_ARM_ANGLES)):
        offset = abs(panel_angle(i) - center) + half_width + FOCUS_MARGIN
        assert offset <= window["focus_aw"] / 2 + 1e-9
    elevation = math.degrees(math.atan2(PANEL_HEIGHT / 2, PANEL_DISTANCE))
    assert window["focus_ah"] / 2 == pytest.approx(elevation + FOCUS_MARGIN)
