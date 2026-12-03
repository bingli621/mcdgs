from mcdgs.diagnostics.diffraction_scan import IN_PLANE
from mcdgs.diagnostics.let.diffraction_scan import SCAN_SPLIT, define_instrument
from mcdgs.diagnostics.let.sample_runs import ABSORB_UNSCATTERED, MONITOR, SAMPLE


def test_the_crystal_turns_by_omega_on_the_instrument_of_the_scan():
    let = define_instrument()
    assert type(let.sample).__name__ == "Single_crystal"
    assert let.sample.split == SCAN_SPLIT
    assert list(let.sample.rotated) == [0, "omega", 0]
    assert let.sample.extend == ABSORB_UNSCATTERED  # LET has no beamstop
    assert "omega" in {param.name for param in let.instr_params}
    assert IN_PLANE == [2, 1, 0]
    assert type(let.source).__name__ == "Polygon_Commodus_I3"


def test_a_histogram_monitor_follows_sample_pos_so_mcrun_counts_every_angle():
    names = list(define_instrument().components)
    after = names[names.index(SAMPLE) + 1 : names.index("sample")]
    assert MONITOR in after
