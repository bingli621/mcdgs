import pytest

from mcdgs.core.components import Monitor_nD
from mcdgs.core.components.monitors import monitor_options, monitor_time_limits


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


def test_a_time_axis_without_a_range_covers_the_arrival_of_the_wavelengths():
    axes = {"time": (None, 0.5), "lambda": ((1.0, 2.0), 0.1)}
    monitor = Monitor_nD(options=monitor_options(axes, distance=3956.034006119441, pulse_length=1))
    assert monitor.bin_limits == {
        "time": pytest.approx((1.0, 3.0, 4)),
        "lambda": pytest.approx((1.0, 2.0, 10)),
    }


@pytest.mark.parametrize(
    ("axes", "distance"),
    [
        ({"x": ((1.0, 2.0), 0.0)}, None),
        ({"x": ((1.0, 2.0), -0.1)}, None),
        ({"x": ((2.0, 1.0), 0.1)}, None),
        ({"x": (None, 0.1), "lambda": ((1.0, 2.0), 0.1)}, 10.0),  # only time can have none
        ({"time": (None, 0.1)}, 10.0),
        ({"time": (None, 0.1), "lambda": ((1.0, 2.0), 0.1)}, None),
    ],
)
def test_axes_that_give_no_bins_are_refused(axes, distance):
    with pytest.raises(ValueError, match="^(x|time): "):
        monitor_options(axes, distance)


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
