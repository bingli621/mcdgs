from mcdgs.diagnostics.trex import powder_magnon_long as long
from mcdgs.diagnostics.trex import powder_magnon_middle as middle
from mcdgs.diagnostics.trex import powder_magnon_short as short
from mcdgs.mcstas import Workspace


def test_the_short_instrument_is_the_middle_one_at_1_angstrom_in_rr_with_its_own_table():
    instrument = short.define_instrument()
    assert instrument.params.lambda0 == short.LAMBDA0 == 1.0
    assert (instrument.params.mode, instrument.params.bender_in) == ("RR", False)
    assert list(instrument.components) == list(middle.define_instrument("RR").components)
    assert instrument.sample.Sqw_coh == str(short.sqw_path())


def test_the_short_table_is_its_own_and_reaches_past_the_band(tmp_path):
    path = short.sqw_path(Workspace(tmp_path / "ws"))
    assert path.is_absolute() and path.name == short.SQW_NAME
    assert path.name not in (middle.SQW_NAME, "cspec_powder_magnon.sqw")
    assert short.MAGNON_GAP + 24 * short.MAGNON_JS == short.MAGNON_TOP


def test_the_short_runs_do_not_overwrite_the_middle_or_long_ones():
    for mode in ("FF", "RR"):
        names = set(short.run_names(mode))
        assert names.isdisjoint(middle.run_names(mode))
        assert names.isdisjoint(long.run_names(mode))
