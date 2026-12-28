import pytest

from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
from mcdgs.mcstas import component_range


def test_the_components_between_two_leave_out_both():
    names = list(TRex(TRexCtrlParams()).components)
    first, stop = component_range(TRex(TRexCtrlParams()), after="source", before="banana_detector")
    assert names[first - 1] == "source"
    assert names[stop] == "banana_detector"
    assert names[first:stop][0] == "source_monitor"
    assert names[first:stop][-1] == "beamstop"


def test_a_component_range_of_an_unknown_component_raises():
    with pytest.raises(ValueError, match="detector"):
        component_range(TRex(TRexCtrlParams()), after="source", before="detector")
