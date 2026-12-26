import pytest

from mcdgs.diagnostics.drawing import component_range
from mcdgs.instruments.trex.model import Params, TRex


def test_the_components_between_two_leave_out_both():
    names = list(TRex(Params()).components)
    first, stop = component_range(TRex(Params()), after="source", before="banana_detector")
    assert names[first - 1] == "source"
    assert names[stop] == "banana_detector"
    assert names[first:stop][0] == "source_monitor"
    assert names[first:stop][-1] == "beamstop"


def test_a_component_range_of_an_unknown_component_raises():
    with pytest.raises(ValueError, match="detector"):
        component_range(TRex(Params()), after="source", before="detector")
