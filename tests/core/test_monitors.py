import pytest

from mcdgs.core.components.monitors import monitor_options, time_range_from_band


@pytest.mark.parametrize(
    ("axis", "options"),
    [
        # exactly 20: 0.1 + 398 * 0.05 is 20.000000000000004 in floating point
        (((0.1, 20.0), 0.05), "energy limits=[0.1 20.0] bins=398"),
        (((1.0, 2.9), 0.25), "energy limits=[1.0 3.0] bins=8"),  # 7.6 bins: the stop moves up
    ],
)
def test_the_bins_of_an_axis_have_its_step_and_cover_its_range(axis, options):
    assert monitor_options({"energy": axis}) == options


@pytest.mark.parametrize("axis", [((1.0, 2.0), 0.0), ((1.0, 2.0), -0.1), ((2.0, 1.0), 0.1)])
def test_an_axis_that_gives_no_bins_is_refused(axis):
    with pytest.raises(ValueError, match="^x: "):
        monitor_options({"x": axis})


def test_the_time_window_runs_from_the_fastest_to_the_slowest_leaving_at_the_end():
    # 1 Å flies 3956.034 m/s and 2 Å half that, over 3956.034 m: 1 s and 2 s, plus 0.5 s
    assert time_range_from_band(3956.034006119441, (1.0, 2.0), 0.5) == pytest.approx((1.0, 2.5))
