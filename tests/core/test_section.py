import pytest

from mcdgs.core import Section
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams


def test_a_section_after_a_component_is_where_it_is_in_the_instrument_and_moves_with_its_arm():
    trex = TRex(TRexCtrlParams())
    section = Section(trex, after="beam_monitor", before="ps1")  # over the curve
    first, *others = section.components
    assert others
    positions, angles = section.get_positions(), section.get_angles()
    for name in section.components:
        assert positions[name] == pytest.approx(trex.get_position_of(name)), name
        assert angles[name] == pytest.approx(trex.get_angle_of(name)), name
    section.components[first].at[2] += 1.0
    moved = section.get_positions()
    for name in section.components:
        assert moved[name] == pytest.approx([*positions[name][:2], positions[name][2] + 1.0]), name
