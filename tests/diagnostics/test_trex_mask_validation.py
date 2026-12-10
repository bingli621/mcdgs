import numpy as np
import pytest

from mcdgs.diagnostics.trex.mask_validation import (
    MC2_MONITOR,
    SOURCE_EXTEND,
    USER_VARS,
    WIDE_SPREAD,
    Neutrons,
    TRexMaskValidation,
    _share,
    define_instrument,
    excess_path,
    inside,
    loss_table,
)
from mcdgs.instruments.trex.sources import PATH_SPREAD_FRACTION
from mcdgs.mcstas.builder import build_mcstas


def neutrons(**columns):
    n = len(next(iter(columns.values())))
    values = {
        name: np.zeros(n) for name in ("p", "t", "wavelength", "t_emit", "inv_v_emit", "z_emit")
    }
    return Neutrons(**(values | {k: np.asarray(v, float) for k, v in columns.items()}))


def test_the_monitor_comes_right_after_mc2_and_the_rest_follows():
    instrument = define_instrument()
    names = list(instrument.components)
    assert names[names.index("mc2") + 1] == MC2_MONITOR
    assert names[-1] == "sample_monitor"
    monitor = instrument.components[MC2_MONITOR]
    assert (monitor.user1, monitor.user2, monitor.user3) == ("t_emit", "inv_v_emit", "z_emit")
    assert "list" in monitor.options


def test_each_mask_has_its_spread_and_a_build_of_its_own():
    wide, default = define_instrument(), define_instrument(PATH_SPREAD_FRACTION)
    assert isinstance(wide, TRexMaskValidation)
    assert wide.source.path_spread_fraction == WIDE_SPREAD
    assert default.source.path_spread_fraction == PATH_SPREAD_FRACTION
    assert wide.name != default.name
    assert wide.source.extend == SOURCE_EXTEND


def test_the_instrument_file_declares_the_user_variables(tmp_path):
    mcstas_instr = build_mcstas(define_instrument(), input_path=tmp_path)
    mcstas_instr.write_full_instrument()
    text = next(tmp_path.glob("*.instr")).read_text()
    assert "USERVARS" in text
    for c_type, name, _ in USER_VARS:
        assert f"{c_type} {name}" in text
    assert 'user1 = "t_emit"' in text


def test_a_point_is_inside_the_region_it_lies_in():
    square = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]])
    found = inside(neutrons(inv_v_emit=[0.5, 1.5], t_emit=[0.5, 0.5]), [square])
    assert found.tolist() == [True, False]


def test_the_excess_path_is_what_is_flown_beyond_the_path_from_the_emission_point():
    path = 100.0
    inv_v = 5e-4
    # emitted 0.04 m behind the origin, flown 1e-4 of path further than path + 0.04
    flown = path + 0.04 + 1e-4 * path
    n = neutrons(t=[0.001 + flown * inv_v], t_emit=[0.001], inv_v_emit=[inv_v], z_emit=[-0.04])
    assert excess_path(n, path)[0] == pytest.approx(1e-4, rel=1e-6)


def test_the_share_lost_is_of_the_weight():
    share, error = _share(np.array([1.0, 3.0]), np.array([True, False]))
    assert share == pytest.approx(0.25)
    assert error > 0
    assert _share(np.array([1.0]), np.array([False])) == (0.0, 0.0)


def test_the_loss_table_has_a_row_per_polygon_and_the_total():
    square = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]])
    n = neutrons(p=[1.0, 1.0], inv_v_emit=[0.5, 0.6], t_emit=[0.5, 0.5])
    table = loss_table(n, np.array([True, False]), [square])
    assert len(table.splitlines()) == 4  # header, rule, the polygon, the total
    assert table.splitlines()[-1].startswith("| All")
