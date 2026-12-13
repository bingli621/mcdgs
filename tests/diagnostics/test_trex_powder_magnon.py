import pytest

from mcdgs.diagnostics.cspec import powder_magnon as cspec
from mcdgs.diagnostics.trex import powder_magnon_long as long
from mcdgs.diagnostics.trex import powder_magnon_middle as diagnostic
from mcdgs.diagnostics.trex.solid_angles import detector_window
from mcdgs.mcstas import Workspace


def test_the_powder_reads_the_table_of_the_workspace_and_scatters_once_towards_the_detector(
    tmp_path,
):
    path = diagnostic.sqw_path(Workspace(tmp_path / "ws"))
    assert path.is_absolute() and path == (tmp_path / "ws" / "builds" / "powder_magnon.sqw")
    sample = diagnostic.sample(path)
    assert sample.Sqw_coh == str(path)
    assert (sample.name, sample.order, sample.p_interact) == ("sample", 1, diagnostic.P_INTERACT)
    assert sample.d_phi == pytest.approx(detector_window()["focus_ah"])
    assert sample.split == diagnostic.SAMPLE_SPLIT
    assert sample.sigma_inc == diagnostic.SIGMA_INC > 0  # the incoherent line


def test_the_instrument_has_the_powder_on_the_sample_position(tmp_path):
    trex = diagnostic.TRexPowderMagnon(sqw_file=tmp_path / "m.sqw")
    assert trex.sample.component_name == "Isotropic_Sqw"
    assert trex.positions()["sample"] == trex.positions()["sample_pos"]
    assert diagnostic.define_instrument("RR").params.mode == "RR"


def test_the_long_instrument_is_the_middle_one_with_the_table_of_cspec():
    instrument = long.define_instrument("RR")
    assert instrument.params.mode == "RR"
    assert list(instrument.components) == list(diagnostic.define_instrument("RR").components)
    assert instrument.sample.Sqw_coh == str(long.sqw_path())
    assert long.sqw_path().name == cspec.sqw_path().name  # the table of CSPEC
    assert long.sqw_path().parent.parent.name == "TRex"  # in the workspace of T-Rex


def test_the_long_runs_do_not_overwrite_the_middle_ones():
    for mode in diagnostic.MODES:
        assert set(long.run_names(mode)).isdisjoint(diagnostic.run_names(mode))
