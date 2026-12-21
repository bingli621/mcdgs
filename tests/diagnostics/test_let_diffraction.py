from mcdgs.diagnostics.let.diffraction import SAMPLE_SPLIT, LETWithLa2Ni7, define_instrument
from mcdgs.diagnostics.let.sample_runs import ABSORB_UNSCATTERED, DETECTOR, MONITOR, SAMPLE


def test_the_instrument_has_the_crystal_after_the_sample_monitor_and_before_the_banana():
    let = define_instrument()
    names = list(let.components)
    assert names.index(SAMPLE) < names.index(MONITOR) < names.index("sample")
    assert names.index("sample") < names.index(DETECTOR)
    assert type(let.sample).__name__ == "Single_crystal"
    assert let.sample.split == SAMPLE_SPLIT
    assert let.sample.extend == ABSORB_UNSCATTERED  # LET has no beamstop
    assert type(let.source).__name__ == "Polygon_Commodus_I3"


def test_the_source_is_masked_unless_switched_off():
    assert define_instrument().params.source_masked
    assert not LETWithLa2Ni7().params.source_masked
