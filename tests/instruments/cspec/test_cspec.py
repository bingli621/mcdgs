import math
from itertools import pairwise

import pytest

from mcdgs.core import speed_from_wavelength
from mcdgs.core.components import Polygon_ESS_butterfly
from mcdgs.instruments import CSPEC
from mcdgs.instruments.cspec import detectors, monitors
from mcdgs.instruments.cspec.choppers import DISKS, chopper_timings
from mcdgs.instruments.cspec.model import Params
from mcdgs.instruments.cspec.sources import L_MAX, L_MIN, wavelength_band
from mcdgs.samples import aluminum
from mcdgs.tof import beamline


def _close(a, b):
    """`a` and `b` are the same nested dict, numbers equal to 1e-12 relative."""
    if isinstance(a, dict):
        return isinstance(b, dict) and list(a) == list(b) and all(_close(a[k], b[k]) for k in a)
    if isinstance(a, list):
        return isinstance(b, list) and len(a) == len(b) and all(map(_close, a, b))
    numbers = (int, float)
    if isinstance(a, numbers) and isinstance(b, numbers) and bool not in (type(a), type(b)):
        return math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-15)
    return a == b and type(a) is type(b)


def test_the_source_comes_first_then_the_frame_of_the_sheet_and_the_source_monitor():
    assert list(CSPEC().components)[:5] == [
        "origin",
        "source",
        "arm_iscs",
        "source_monitor",
        "guide_01_011",
    ]


MONITORS = [
    "source_monitor",
    "beam_monitor",
    "bwfa_monitor",
    "psc_monitor",
    "mc_monitor",
    "sample_monitor",
]
# each monitor in a gap, between the component before it and the guide after it
GAP_MONITORS = {
    "beam_monitor": ("arm_gap_bbg", "guide_03_01", monitors.BEAM_MONITOR_PATH),
    "bwfa_monitor": ("arm_gap_bwfa", "guide_06_011", monitors.BWFA_MONITOR_PATH),
    "psc_monitor": ("ps2", "guide_08_01", monitors.PSC_MONITOR_PATH),
    "mc_monitor": ("mc2", "guide_09_02", monitors.MC_MONITOR_PATH),
}


def test_the_monitors_are_in_beam_order():
    names = [n for n in CSPEC().components if n.endswith("_monitor")]
    assert names == MONITORS


@pytest.mark.parametrize("name", GAP_MONITORS)
def test_each_gap_monitor_is_between_its_neighbors_in_order_and_in_space(name):
    before, after, path = GAP_MONITORS[name]
    cspec = CSPEC()
    names = list(cspec.components)
    assert names.index(before) < names.index(name) < names.index(after)
    _, after_source = beamline(cspec)
    distance = {n: d for n, _, d in after_source}
    assert distance[before] < distance[name] < distance[after]
    # the straight line from the source is a few mm shorter than the path along the curved
    # trajectory, as for the choppers
    assert distance[name] == pytest.approx(path, abs=5e-3)


@pytest.mark.parametrize("name", GAP_MONITORS)
def test_each_gap_monitor_is_as_large_as_the_entrance_of_the_guide_after_it(name):
    cspec = CSPEC()
    guide = cspec.components[GAP_MONITORS[name][1]]
    monitor = cspec.components[name]
    assert (monitor.xwidth, monitor.yheight) == pytest.approx((guide.w1, guide.h1))


def test_the_choppers_are_in_beam_order_each_after_the_arm_of_its_gap():
    cspec = CSPEC()
    names = list(cspec.components)
    assert list(cspec.choppers) == ["bw1", "bw2", "bw3", "ps1", "ps2", "rrm", "mc1", "mc2"]
    for name, disk in DISKS.items():
        assert cspec.components[name].at_relative == disk.gap_arm
        assert names.index(disk.gap_arm) < names.index(name)


PANELS = [f"detector_panel_{i}" for i in range(12)]


def test_the_detector_panels_follow_the_sample_monitor_without_a_sample():
    cspec = CSPEC()
    assert list(cspec.components)[-14:] == ["sample_pos", "sample_monitor", *PANELS]
    assert cspec.sample is None


def test_a_sample_goes_after_the_sample_monitor_and_before_the_detector_panels():
    cspec = CSPEC(sample=aluminum())
    assert list(cspec.components)[-15:] == ["sample_pos", "sample_monitor", "sample", *PANELS]
    assert cspec.sample.at_relative == "sample_pos"


@pytest.mark.parametrize("index", range(12))
def test_each_detector_panel_faces_the_sample_at_its_angle_in_the_horizontal_plane(index):
    cspec = CSPEC()
    panel = cspec.components[f"detector_panel_{index}"]
    angle = detectors.PANEL_ARM_ANGLES[index] + 90  # the module is on +x of its arm
    phi = math.radians(angle)
    assert panel.at_relative == "sample_pos"
    assert panel.rotated == pytest.approx([0, angle, 0])  # its +z from the sample, outward
    assert panel.at == pytest.approx([3.5 * math.sin(phi), 0, 3.5 * math.cos(phi)])
    x, y, z = (
        a - b
        for a, b in zip(
            cspec.positions()[f"detector_panel_{index}"],
            cspec.positions()["sample_pos"],
            strict=True,
        )
    )
    assert math.hypot(x, y, z) == pytest.approx(3.5, abs=1e-9)
    assert (panel.xwidth, panel.yheight) == (0.823239966741101, 3.5)


def test_the_detector_panels_are_those_of_drcspec_and_leave_the_direct_beam_out():
    angles = [detectors.panel_angle(i) for i in range(12)]
    assert angles == sorted(angles, reverse=True)
    assert angles[0] == pytest.approx(137.1125, abs=1e-9)
    assert angles[-1] == pytest.approx(-24.7525, abs=1e-9)
    # one module seen from the sample, less than the spacing of the modules: gaps between them
    half_width = math.degrees(math.atan2(detectors.PANEL_WIDTH / 2, detectors.PANEL_DISTANCE))
    assert all(a - b > 2 * half_width for a, b in pairwise(angles))
    # the direct beam passes between panels 9 and 10, symmetric about it
    assert angles[9] == pytest.approx(-angles[10], abs=1e-9)
    assert angles[9] - half_width > 3


@pytest.mark.parametrize("index", range(12))
def test_each_detector_panel_lists_its_own_pixels(index):
    panel = CSPEC().components[f"detector_panel_{index}"]
    assert panel.filename == f"detector_panel_{index}"
    assert panel.restore_neutron == 1
    assert "mantid square" in panel.options
    assert "x bins=32, y bins=256" in panel.options
    assert f"pixel min={index * 8192} " in panel.options
    assert "list all neutrons" in panel.options


def _covers_the_band(monitor, lambda0):
    """The wavelength axis of ``monitor`` starts at the band of ``lambda0``, in whole bins."""
    start, stop, _ = monitor.bin_limits["lambda"]
    band_start, band_stop = wavelength_band(lambda0)
    return start == pytest.approx(band_start) and band_stop <= stop < band_stop + 0.02


@pytest.mark.parametrize("name", MONITORS[1:])
def test_the_monitors_span_the_band_of_lambda0_also_after_an_update(name):
    cspec = CSPEC()
    assert _covers_the_band(cspec.components[name], 3.0)
    order = list(cspec.components)
    cspec.update_params(lambda0=4.0)
    assert _covers_the_band(cspec.components[name], 4.0)
    assert list(cspec.components) == order


def test_the_source_monitor_spans_the_widest_band_whatever_lambda0():
    cspec = CSPEC()
    limits = cspec.source_monitor.bin_limits
    cspec.update_params(lambda0=4.0)
    assert cspec.source_monitor.bin_limits == limits
    assert limits["lambda"][0] == pytest.approx(L_MIN)


def test_each_chopper_window_is_as_wide_as_the_exit_of_the_guide_in_front():
    cspec = CSPEC()
    for name, guide in cspec.upstream_guides.items():
        assert cspec.components[name].xwidth == guide.w2


def test_the_frequencies_are_those_of_drcspec():
    params = Params(nu_mc=168.0, n=3)
    cspec = CSPEC(params=params)
    assert cspec.chopper_frequencies() == {
        "bw1": 14,
        "bw2": 14,
        "bw3": 14,
        "ps1": 84,
        "ps2": 84,
        "rrm": 56,
        "mc1": 168,
        "mc2": 168,
    }


@pytest.mark.parametrize("name", DISKS)
def test_the_first_slit_is_on_the_beam_when_the_central_wavelength_arrives(name):
    lambda0, t0_offset = 4.0, 0.002
    timing = chopper_timings(lambda0, 168.0, 3, 14, t0_offset)[name]
    arrival = t0_offset + DISKS[name].distance / speed_from_wavelength(lambda0)
    # the angle the disk has turned past its zero mark at the arrival, in the sense of nu
    turned = 360 * timing.nu * (arrival - timing.delay)
    assert turned % 360 == pytest.approx(DISKS[name].phase() % 360)


def test_disks_with_the_axle_above_the_beam_are_at_180_and_below_at_0():
    above = {n for n, d in DISKS.items() if d.beam_angle == 180}
    assert above == {"bw1", "bw2", "bw3", "ps1", "mc1"}


def test_the_pulse_shaping_disks_have_three_slits_120_deg_apart():
    for name in ("ps1", "ps2"):
        assert DISKS[name].slits == ((0, 24.23), (120, 24.23), (240, 24.23))


def test_the_rrm_chopper_is_halfway_from_the_start_of_its_gap_to_mc1():
    assert DISKS["rrm"].z == pytest.approx(DISKS["mc1"].z / 2)
    assert DISKS["rrm"].distance < DISKS["mc1"].distance < DISKS["mc2"].distance


def test_each_chopper_takes_its_timing_from_the_instrument_parameters():
    cspec = CSPEC()
    values = {p.name: p.value for p in cspec.instr_params}
    for name, timing in chopper_timings(3.0, 224.0, 1, 14, 0.0017).items():
        assert cspec.components[name].nu == f"nu_{name}"
        assert cspec.components[name].park_angle == f"park_{name}"
        assert values[f"nu_{name}"] == timing.nu
        assert values[f"delay_{name}"] == timing.delay
        assert values[f"park_{name}"] == timing.park_angle


def test_focused_selects_the_unfocused_guide_or_the_focusing_nose():
    cspec = CSPEC()
    assert cspec.params.focused is False
    assert cspec.guide_10_01.when == "focused==0"
    assert cspec.nose_vertical.when == cspec.nose_horizontal.when == "focused==1"
    assert {p.name: p.value for p in cspec.instr_params}["focused"] == 0
    values = {p.name: p.value for p in CSPEC(params=Params(focused=True)).instr_params}
    assert values["focused"] == 1


def test_every_when_names_an_instrument_parameter():
    cspec = CSPEC()
    names = {p.name for p in cspec.instr_params}
    whens = [c.when for c in cspec.components.values() if c.when is not None]
    assert whens
    assert all(when.split("==")[0] in names for when in whens)


def test_bw3_delay_delays_bw3_alone_by_as_much():
    timings = chopper_timings(3.0, 224.0, 1, 14, 0.0017)
    cspec = CSPEC(params=Params(bw3_delay=0.0025))
    values = {p.name: p.value for p in cspec.instr_params}
    for name, timing in timings.items():
        shift = 0.0025 if name == "bw3" else 0.0
        assert values[f"delay_{name}"] == pytest.approx(timing.delay + shift, rel=1e-12)


def test_without_lambda0_turning_choppers_have_no_timing():
    cspec = CSPEC(params=Params(lambda0=None))
    with pytest.raises(ValueError, match="lambda0"):
        _ = cspec.instr_params


def test_nu_mc_0_parks_every_chopper_on_its_first_slit():
    timings = chopper_timings(None, 0.0, 1, 14, 0.0017, bw3_delay=0.0025)
    for name, timing in timings.items():
        assert (timing.nu, timing.delay) == (0, 0), name
        # as NXdisk_chopper: parked, the disk angle on the beam is beam_angle minus park_angle
        on_beam = DISKS[name].beam_angle - timing.park_angle
        center, _ = DISKS[name].slits[0]
        assert (on_beam - center) % 360 == pytest.approx(0), name


def test_turning_choppers_have_no_park_angle():
    timings = chopper_timings(3.0, 224.0, 1, 14, 0.0017)
    assert {timing.park_angle for timing in timings.values()} == {0}


def test_a_negative_nu_mc_is_refused():
    with pytest.raises(ValueError, match="negative"):
        chopper_timings(3.0, -224.0, 1, 14, 0.0017)


def test_the_white_beam_with_the_choppers_parked_runs():
    cspec = CSPEC(params=Params(lambda0=None, nu_mc=0.0))
    values = {p.name: p.value for p in cspec.instr_params}
    assert {values[f"nu_{name}"] for name in DISKS} == {0}
    assert (cspec.source.Lmin, cspec.source.Lmax) == (L_MIN, L_MAX)
    assert cspec.running_conditions() == "CSPEC · white beam · choppers parked"


def test_the_masked_source_needs_the_choppers_turning():
    with pytest.raises(ValueError, match="masked source"):
        CSPEC(params=Params(nu_mc=0.0, source_masked=True))
    params = Params(source_masked=True)
    cspec = CSPEC(params=params)
    with pytest.raises(ValueError, match="masked source"):
        cspec.update_params(nu_mc=0.0)
    assert cspec.params.nu_mc == 224.0  # left as it was


def test_the_source_is_masked_by_the_eight_choppers():
    source = CSPEC().source
    assert isinstance(source, Polygon_ESS_butterfly)
    assert len(source.choppers) == 8


def test_the_running_conditions_name_the_frequencies():
    cspec = CSPEC(params=Params(nu_mc=168.0, n=3))
    assert cspec.running_conditions() == (
        "CSPEC · λ0 = 3 Å · PS 84/84 Hz · RRM 56 Hz · MC 168/168 Hz"
    )
