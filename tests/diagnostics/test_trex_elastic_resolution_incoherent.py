import pytest

from mcdgs.diagnostics.trex import elastic_resolution_incoherent_long as long
from mcdgs.diagnostics.trex import elastic_resolution_incoherent_middle as middle
from mcdgs.diagnostics.trex import elastic_resolution_incoherent_short as short


@pytest.mark.parametrize("diagnostic", [middle, long])
def test_each_wavelength_is_the_instrument_at_1_angstrom_in_the_same_mode(diagnostic):
    instrument = diagnostic.define_instrument("RR")
    assert instrument.params.mode == "RR"
    assert list(instrument.components) == list(short.define_instrument("RR").components)


def test_the_runs_of_the_three_wavelengths_do_not_overwrite_each_other():
    for mode in short.MODES:
        names = [
            name for diagnostic in (short, middle, long) for name in diagnostic.run_names(mode)
        ]
        assert len(set(names)) == len(names)
