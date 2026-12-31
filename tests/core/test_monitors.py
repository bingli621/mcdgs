import pytest

from mcdgs.core.components import Monitor_nD


@pytest.mark.parametrize(
    ("axis", "options"),
    [
        # exactly 20: 0.1 + 398 * 0.05 is 20.000000000000004 in floating point
        ((0.1, 20.0, 0.05), "energy limits=[0.1 20.0] bins=398"),
        ((1.0, 2.9, 0.25), "energy limits=[1.0 3.0] bins=8"),  # 7.6 bins: the stop moves up
    ],
)
def test_the_bins_of_an_axis_have_its_step_and_cover_its_range(axis, options):
    assert Monitor_nD.options_from_axes({"energy": axis}) == options


@pytest.mark.parametrize("axis", [(1.0, 2.0, 0.0), (1.0, 2.0, -0.1), (2.0, 1.0, 0.1)])
def test_an_axis_that_gives_no_bins_is_refused(axis):
    with pytest.raises(ValueError, match="^x: "):
        Monitor_nD.options_from_axes({"x": axis})
