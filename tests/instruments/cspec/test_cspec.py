import math
from itertools import pairwise

import pytest

from mcdgs.core import speed_from_wavelength
from mcdgs.instruments import CSPEC
from mcdgs.instruments.cspec import detectors, monitors
from mcdgs.instruments.cspec.choppers import DISKS, chopper_timings
from mcdgs.instruments.cspec.model import CSPECCtrlParams
from mcdgs.instruments.cspec.sources import L_MAX, L_MIN, wavelength_band
from mcdgs.tof import distances_from_source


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


@pytest.mark.parametrize("name", GAP_MONITORS)
def test_each_gap_monitor_is_between_its_neighbors_in_order_and_in_space(name):
    before, after, path = GAP_MONITORS[name]
    cspec = CSPEC(CSPECCtrlParams())
    names = list(cspec.components)
    assert names.index(before) < names.index(name) < names.index(after)
    _, after_source = distances_from_source(cspec)
    distance = {n: d for n, _, d in after_source}
    assert distance[before] < distance[name] < distance[after]
    # the straight line from the source is a few mm shorter than the path along the curved
    # trajectory, as for the choppers
    assert distance[name] == pytest.approx(path, abs=5e-3)


@pytest.mark.parametrize("index", range(12))
def test_each_detector_panel_faces_the_sample_at_its_angle_in_the_horizontal_plane(index):
    cspec = CSPEC(CSPECCtrlParams())
    panel = cspec.components[f"detector_panel_{index}"]
    angle = detectors.PANEL_ARM_ANGLES[index] + 90  # the module is on +x of its arm
    phi = math.radians(angle)
    assert panel.at_relative == "sample_pos"
    assert panel.rotated == pytest.approx([0, angle, 0])  # its +z from the sample, outward
    assert panel.at == pytest.approx([3.5 * math.sin(phi), 0, 3.5 * math.cos(phi)])
    x, y, z = (
        a - b
        for a, b in zip(
            cspec.get_position_of(f"detector_panel_{index}"),
            cspec.get_position_of("sample_pos"),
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
    panel = CSPEC(CSPECCtrlParams()).components[f"detector_panel_{index}"]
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
    cspec = CSPEC(CSPECCtrlParams())
    assert _covers_the_band(cspec.components[name], 3.0)
    order = list(cspec.components)
    cspec.update_ctrl_params(lambda0=4.0)
    assert _covers_the_band(cspec.components[name], 4.0)
    assert list(cspec.components) == order


@pytest.mark.parametrize("name", DISKS)
def test_the_first_slit_is_on_the_beam_when_the_central_wavelength_arrives(name):
    lambda0, t0_offset = 4.0, 0.002
    timing = chopper_timings(lambda0, 168.0, 3, 14, t0_offset)[name]
    arrival = t0_offset + DISKS[name].distance / speed_from_wavelength(lambda0)
    # the angle the disk has turned past its zero mark at the arrival, in the sense of nu
    turned = 360 * timing.nu * (arrival - timing.delay)
    assert turned % 360 == pytest.approx(DISKS[name].phase() % 360)


def test_each_chopper_takes_its_timing_from_the_instrument_parameters():
    cspec = CSPEC(CSPECCtrlParams())
    values = {name: p.value for name, p in cspec.instr_params.items()}
    for name, timing in chopper_timings(3.0, 224.0, 1, 14, 0.0017).items():
        assert cspec.components[name].nu == f"nu_{name}"
        assert cspec.components[name].park_angle == f"park_{name}"
        assert values[f"nu_{name}"] == timing.nu
        assert values[f"delay_{name}"] == timing.delay
        assert values[f"park_{name}"] == timing.park_angle


def test_bw3_delay_delays_bw3_alone_by_as_much():
    timings = chopper_timings(3.0, 224.0, 1, 14, 0.0017)
    cspec = CSPEC(ctrl_params=CSPECCtrlParams(bw3_delay=0.0025))
    values = {name: p.value for name, p in cspec.instr_params.items()}
    for name, timing in timings.items():
        shift = 0.0025 if name == "bw3" else 0.0
        assert values[f"delay_{name}"] == pytest.approx(timing.delay + shift, rel=1e-12)


def test_without_lambda0_turning_choppers_have_no_timing():
    cspec = CSPEC(ctrl_params=CSPECCtrlParams(lambda0=None))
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


def test_a_negative_nu_mc_is_refused():
    with pytest.raises(ValueError, match="negative"):
        chopper_timings(3.0, -224.0, 1, 14, 0.0017)


@pytest.mark.parametrize(("nu_mc", "n"), [(210.0, 1), (224.0, 3)])
def test_choppers_that_the_next_pulse_would_find_elsewhere_are_refused(nu_mc, n):
    with pytest.raises(ValueError, match="multiple"):
        CSPECCtrlParams(nu_mc=nu_mc, n=n)


def test_the_white_beam_with_the_choppers_parked_runs():
    cspec = CSPEC(ctrl_params=CSPECCtrlParams(lambda0=None, nu_mc=0.0))
    values = {name: p.value for name, p in cspec.instr_params.items()}
    assert {values[f"nu_{name}"] for name in DISKS} == {0}
    assert (cspec.source.Lmin, cspec.source.Lmax) == (L_MIN, L_MAX)
