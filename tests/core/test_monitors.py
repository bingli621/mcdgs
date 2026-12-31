import pytest

from mcdgs.core.components import Monitor_nD
from mcdgs.core.components.monitors import monitor_axis, monitor_time_limits


@pytest.mark.parametrize(
    ("limits", "size", "axis"),
    [
        # exactly 20: 0.1 + 398 * 0.05 is 20.000000000000004 in floating point
        ((0.1, 20.0), {"bin_width": 0.05}, "energy limits=[0.1 20.0] bins=398"),
        ((1.0, 2.9), {"bin_width": 0.25}, "energy limits=[1.0 3.0] bins=8"),  # 7.6 bins
        ((1.0, 2.9), {"bins": 8}, "energy limits=[1.0 2.9] bins=8"),
    ],
)
def test_an_axis_has_the_bin_width_or_the_number_of_bins(limits, size, axis):
    assert monitor_axis("energy", limits, **size) == axis


@pytest.mark.parametrize(
    ("limits", "size"),
    [
        ((1.0, 2.0), {}),
        ((1.0, 2.0), {"bin_width": 0.1, "bins": 10}),
        ((1.0, 2.0), {"bin_width": 0.0}),
        ((1.0, 2.0), {"bin_width": -0.1}),
        ((1.0, 2.0), {"bins": 0}),
        ((2.0, 1.0), {"bins": 10}),
    ],
)
def test_bins_or_limits_that_make_no_axis_are_refused(limits, size):
    with pytest.raises(ValueError, match="energy: "):
        monitor_axis("energy", limits, **size)


def test_the_time_window_runs_from_the_fastest_to_the_slowest_leaving_at_the_end():
    # 1 Å flies 3956.034 m/s and 2 Å half that, over 3956.034 m: 1 s and 2 s, plus 0.5 s
    assert monitor_time_limits(3956.034006119441, (1.0, 2.0), 0.5) == pytest.approx((1.0, 2.5))


@pytest.mark.parametrize(
    ("monitor", "radius"),
    [
        (Monitor_nD(xwidth=0.1, yheight=0.1, options="lambda limits=[1 2] bins=10"), None),
        (Monitor_nD(radius=3.0, yheight=2.0, options="banana, theta limits=[0 90] bins=9"), 3.0),
        (Monitor_nD(xwidth=6.0, yheight=2.0, options="banana, theta limits=[0 90] bins=9"), 3.0),
        (Monitor_nD(zdepth=4.0, options="sphere"), 2.0),
        (Monitor_nD(radius=1.5, yheight=1.0), 1.5),  # McStas makes it a banana
    ],
)
def test_the_curved_radius_is_that_mcstas_takes(monitor, radius):
    assert monitor.curved_radius == radius
