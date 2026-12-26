import math
from dataclasses import replace
from itertools import pairwise
from typing import get_args

import numpy as np
import pytest

from mcdgs.core import place_absolute
from mcdgs.core.components import (
    Arm,
)
from mcdgs.core.components.sources.chopper_train import aperture, chopper_train
from mcdgs.instruments.trex.choppers import (
    DISKS,
    Mode,
    chopper_timings,
)
from mcdgs.instruments.trex.guides.sections import split_after
from mcdgs.instruments.trex.model import CtrlParams, TRex
from mcdgs.instruments.trex.sources import (
    source,
    wavelength_band,
)
from mcdgs.samples import aluminum

# half the band: (h / m_n) (1 / 14 Hz + 3.5 ms) / 163.8 m, over 2
HALF_BAND = 0.5 * 3956.034006 * (1 / 14 + 3.5e-3) / 163.8  # Å


def test_the_source_focuses_on_the_whole_entrance_of_guide_1():
    trex = TRex(CtrlParams())
    source, guide_1, arm = trex.source, trex.guide_1, trex.components["arm_nboa"]
    x, _, z = arm.at
    assert source.dist == z  # the plane of the entrance
    assert source.focus_yh == guide_1.h1
    # centered on the axis, the rectangle reaches both walls of the entrance, off the axis
    half_width = guide_1.w1 * math.cos(math.radians(arm.rotated[1])) / 2
    walls = (x - half_width, x + half_width)
    assert walls == pytest.approx((-0.047, 0.042954), abs=1e-6)
    assert source.focus_xw / 2 == pytest.approx(max(abs(wall) for wall in walls))


def test_the_chopper_train_is_the_choppers_of_trex():
    trex = TRex(CtrlParams())
    train = trex.source.choppers
    assert [disk["path"] for disk in train] == [disk.distance for disk in DISKS.values()]
    for disk, name in zip(train, DISKS, strict=True):
        chopper = getattr(trex, name)
        assert (disk["speed"], disk["delay"]) == (f"nu_{name}", f"delay_{name}")
        assert (disk["speed"], disk["delay"]) == (chopper.nu, chopper.delay)
        assert (disk["beam"], disk["edges"]) == (chopper.beam_angle, chopper.slit_edges)
        assert disk["aperture"] == aperture(chopper)


def test_masking_the_source_changes_only_the_instrument_parameter():
    ctrl_params = CtrlParams(source_masked=True)
    plain, masked = TRex(CtrlParams()), TRex(ctrl_params=ctrl_params)
    train = chopper_train([(getattr(plain, name), disk.distance) for name, disk in DISKS.items()])
    mask = source(*wavelength_band(2.0), choppers=train, mask="source_masked")
    assert masked.source == plain.source == mask
    assert masked.components == plain.components
    plain_values, masked_values = plain.numeric_instr_params(), masked.numeric_instr_params()
    assert (plain_values.pop("source_masked"), masked_values.pop("source_masked")) == (0, 1)
    assert masked_values == plain_values


def test_a_new_lambda0_moves_the_band_of_the_source_and_the_time_and_wavelength_monitors():
    trex = TRex(CtrlParams())
    names = list(trex.components)
    trex.update_ctrl_params(lambda0=4.0)
    assert (trex.source.Lmin, trex.source.Lmax) == pytest.approx((4.0 - HALF_BAND, 4.0 + HALF_BAND))
    fresh = TRex(ctrl_params=trex.ctrl_params)
    for name in ("beam_monitor", "pre_sample_monitor", "sample_monitor", "beamstop_monitor"):
        assert getattr(trex, name) == getattr(fresh, name)
        assert getattr(trex, name).bin_limits["lambda"][0] == pytest.approx(4.0 - HALF_BAND)
    assert list(trex.components) == names  # in their place


def test_the_choppers_are_the_instruments_own_in_beam_order():
    trex = TRex(CtrlParams())
    assert list(trex.choppers) == ["bw1", "bw2", "ps1", "ps2", "mc1", "mc2"]
    assert all(c is getattr(trex, name) for name, c in trex.choppers.items())
    trex.mc1 = replace(trex.mc1, nu=0)
    assert trex.choppers["mc1"].nu == 0


@pytest.mark.parametrize("mode", get_args(Mode))
def test_the_slit_of_the_mode_is_centered_on_the_beam_when_the_central_wavelength_arrives(mode):
    timings = chopper_timings(lambda0=2.4, rrm=4, source_frequency=14, mode=mode, t0_offset=0.0017)
    for name, timing in timings.items():
        arrival = 0.0017 + DISKS[name].distance * 2.4 / 3956.034
        # as NXdisk_chopper: the disk angle on the beam is beam_angle minus the turn of the mark
        mark = 360 * timing.nu * (arrival - timing.delay)
        on_beam = DISKS[name].beam_angle - mark
        center, _ = DISKS[name].slits[DISKS[name].mode_slit[mode]]
        off_center = (on_beam - center + 180) % 360 - 180  # in [-180, 180): 359.9... is -0.0...
        assert off_center == pytest.approx(0, abs=1e-3), name


def test_the_mode_selects_the_wide_slit_for_flux_and_the_narrow_one_for_resolution():
    for name in ("ps1", "ps2", "mc1", "mc2"):
        _, wide = DISKS[name].slits[DISKS[name].mode_slit["FF"]]
        _, narrow = DISKS[name].slits[DISKS[name].mode_slit["RR"]]
        assert wide > narrow, name


@pytest.mark.parametrize("mode", get_args(Mode))
def test_the_letters_of_the_mode_choose_the_slits_of_each_pair(mode):
    # F the wide slit of FF, R the narrow one of RR: the pulse-shaping pair first, then the
    # monochromatic pair, the disks of a pair on the same slit
    for letter, pair in zip(mode, (("ps1", "ps2"), ("mc1", "mc2"))):
        for name in pair:
            assert DISKS[name].mode_slit[mode] == DISKS[name].mode_slit[letter * 2], name


@pytest.mark.parametrize("mode", get_args(Mode))
def test_rrm_0_parks_every_chopper_on_the_slit_of_the_mode(mode):
    timings = chopper_timings(lambda0=None, rrm=0, source_frequency=14, mode=mode, t0_offset=0.0017)
    for name, timing in timings.items():
        assert (timing.nu, timing.delay) == (0, 0), name
        # as NXdisk_chopper: parked, the disk angle on the beam is beam_angle minus park_angle
        on_beam = DISKS[name].beam_angle - timing.park_angle
        center, _ = DISKS[name].slits[DISKS[name].mode_slit[mode]]
        assert (on_beam - center) % 360 == pytest.approx(0), name


def test_a_negative_rrm_raises():
    with pytest.raises(ValueError, match="rrm -1 is negative"):
        chopper_timings(lambda0=2.4, rrm=-1, source_frequency=14, mode="FF", t0_offset=0.0017)


def test_turning_choppers_without_a_central_wavelength_raise():
    with pytest.raises(ValueError, match="lambda0 is None"):
        chopper_timings(lambda0=None, rrm=4, source_frequency=14, mode="FF", t0_offset=0.0017)


def test_an_unknown_mode_raises():
    with pytest.raises(ValueError, match="mode 'HF' is not one of FF, RF, FR, RR"):
        chopper_timings(lambda0=2.4, rrm=4, source_frequency=14, mode="HF", t0_offset=0.0017)


def test_each_chopper_takes_its_timing_from_the_instrument_parameters():
    trex = TRex(CtrlParams())
    instr_param_dict = {p.name: p.value for p in trex.instr_params}
    timings = chopper_timings(
        trex.ctrl_params.lambda0,
        trex.ctrl_params.rrm,
        trex.source.frequency,
        trex.ctrl_params.mode,
        trex.ctrl_params.t0_offset,
    )
    for name, timing in timings.items():
        chopper = getattr(trex, name)
        assert (chopper.nu, chopper.delay, chopper.park_angle) == (
            f"nu_{name}",
            f"delay_{name}",
            f"park_{name}",
        )
        values = (chopper.nu, chopper.delay, chopper.park_angle)
        assert tuple(instr_param_dict[value] for value in values) == timing


def test_the_white_beam_parks_every_chopper_with_rrm_0():
    ctrl_params = CtrlParams(lambda0=None, rrm=0)
    trex = TRex(ctrl_params=ctrl_params)
    instr_param_dict = {p.name: p.value for p in trex.instr_params}
    for name, disk in DISKS.items():
        assert (instr_param_dict[f"nu_{name}"], instr_param_dict[f"delay_{name}"]) == (0, 0)
        assert instr_param_dict[f"park_{name}"] == disk.phase_from_mode("FF")


def test_the_default_mode_is_ff_and_rr_moves_only_the_pulse_shaping_and_monochromatic_choppers():
    trex = TRex(CtrlParams())
    assert trex.ctrl_params.mode == "FF"
    ff = {p.name: p.value for p in trex.instr_params}
    trex.update_ctrl_params(mode="RR")
    rr = {p.name: p.value for p in trex.instr_params}
    changed = {name for name in ff if ff[name] != rr[name]}
    assert changed == {"delay_ps1", "delay_ps2", "delay_mc1", "delay_mc2"}


def test_a_cut_keeps_every_component_in_order():
    components = {name: Arm() for name in ("a", "b", "c", "d")}
    pieces = split_after(components, "a", "c")
    assert [list(piece) for piece in pieces] == [["a"], ["b", "c"], ["d"]]


def test_the_guides_start_at_the_lab_z_of_the_sheet():
    positions = TRex(CtrlParams()).get_positions()
    assert positions["guide_1"][2] == pytest.approx(1.895927, abs=1e-9)
    assert positions["guide_2"][2] == pytest.approx(2.896327, abs=1e-9)
    assert positions["guide_3"][2] == pytest.approx(3.896727, abs=1e-9)
    assert positions["guide_4a"][2] == pytest.approx(5.40065, abs=1e-9)
    assert positions["bender"][2] == pytest.approx(5.40065, abs=1e-9)
    assert positions["guide_4b"][2] == pytest.approx(5.45065, abs=1e-9)


def test_the_center_line_tilts_toward_minus_x():
    trex = TRex(CtrlParams())
    instr_param_dict = {p.name: p.value for p in trex.instr_params}
    (position, rot) = place_absolute(trex.components, instr_param_dict)["guide_1"]
    axis = rot[2]  # the guide's z axis in the lab frame
    at_exit = position + axis / axis[2] * (5.375927 - 1.895927)
    assert at_exit[0] == pytest.approx(-0.047 + 0.063838 / 2, abs=1e-6)
    assert at_exit[1] == pytest.approx(0)


@pytest.mark.parametrize("name", ["guide_4a", "guide_4b"])
def test_the_minus_x_wall_of_guide_4_is_the_fixed_wall(name):
    trex = TRex(CtrlParams())
    instr_param_dict = {p.name: p.value for p in trex.instr_params}
    (position, rot) = place_absolute(trex.components, instr_param_dict)[name]
    guide = getattr(trex, name)
    # the rows of rot are the guide's axes in the lab frame
    at_entrance = position - rot[0] * guide.w1 / 2
    at_exit = position - rot[0] * guide.w2 / 2 + rot[2] * guide.l
    assert at_entrance[0] == pytest.approx(-0.047, abs=1e-8)
    assert at_exit[0] == pytest.approx(-0.047, abs=1e-8)


def test_guides_4a_and_4b_share_their_exit():
    trex = TRex(CtrlParams())
    assert (trex.guide_4a.w2, trex.guide_4a.h2) == (trex.guide_4b.w2, trex.guide_4b.h2)
    guide_4a_exit = trex.get_position_of("guide_4a")[2] + trex.guide_4a.l
    guide_4b_exit = trex.get_position_of("guide_4b")[2] + trex.guide_4b.l
    assert guide_4a_exit == pytest.approx(guide_4b_exit, abs=1e-9)


def lab_placement(trex: TRex) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    instr_param_dict = {p.name: p.value for p in trex.instr_params}
    return place_absolute(trex.components, instr_param_dict)


def bearing(rot: np.ndarray) -> float:
    """Angle of a component's z axis to the lab z axis, in deg. The rows of rot are its axes."""
    return math.degrees(math.atan2(rot[2][0], rot[2][2]))


def test_the_length_along_the_axis_is_that_of_the_sheet():
    trex = TRex(CtrlParams())
    positions = lab_placement(trex)
    names = [n for n in trex.components if n != "beamstop_monitor"]  # 3 m past the sample
    path = sum(
        float(np.linalg.norm(positions[name][0] - positions[previous][0]))
        for previous, name in pairwise(
            names[names.index("guide_5") : names.index("sample_pos") + 1]
        )
    )
    assert path == pytest.approx(163.8 - 5.916, abs=1e-9)


def test_the_axis_leaves_the_curve_on_its_tangent():
    trex = TRex(CtrlParams())
    placement = lab_placement(trex)
    end_of_curve = 95.99955 - 5.916  # cell C106 minus cell B32
    assert bearing(placement["arm_end_of_curve"][1]) == pytest.approx(
        math.degrees(end_of_curve / 12000), abs=1e-9
    )
    assert trex.guide_30.at_relative == "arm_end_of_curve"
    assert trex.guide_30.at == pytest.approx([0, 0, 0.003], abs=1e-9)  # cell D107
    assert trex.guide_30.rotated == [0, 0, 0]
    assert bearing(placement["sample_pos"][1]) == pytest.approx(
        bearing(placement["guide_30"][1]), abs=1e-9
    )


def test_each_guide_on_the_curve_lies_at_the_angle_of_the_arc_at_its_midpoint():
    trex = TRex(CtrlParams())
    placement = lab_placement(trex)
    midpoint = 37.94924 + 1.9908 / 2  # guide 15a, row 72
    assert bearing(placement["guide_15a"][1]) == pytest.approx(
        math.degrees((midpoint - 5.916) / 12000), abs=1e-9
    )


def test_the_sample_position_agrees_with_the_design_model():
    # the estimate from trex_guide_anyshape.ipynb of mctrex, its z is lab z and not on the axis
    position, rot = lab_placement(TRex(CtrlParams()))["sample_pos"]
    offset = rot @ (np.array([0.8301227276790154, 0, 163.8]) - position)
    assert offset[0] == pytest.approx(0, abs=1e-4)
    assert bearing(rot) == pytest.approx(0.430122381481144, abs=1e-5)


def test_the_banana_detector_is_around_the_sample_and_lists_its_pixels():
    trex = TRex(CtrlParams(), sample=aluminum())
    banana = trex.banana_detector
    positions = trex.get_positions()
    x, y, z = np.subtract(positions["banana_detector"], positions["sample"])
    assert (x, z) == pytest.approx((0, 0), abs=1e-9)  # its axis is through the sample
    # lowered: seen from the sample, 25 deg below the beam to 15 deg above
    bottom, top = y - banana.yheight / 2, y + banana.yheight / 2
    assert math.degrees(math.atan2(bottom, 3.0)) == pytest.approx(-25, abs=0.1)
    assert math.degrees(math.atan2(top, 3.0)) == pytest.approx(15, abs=0.1)
    assert banana.curved_radius == 3.0
    assert banana.bin_limits["theta"] == (-36.0, 144.0, 288)
    assert "mantid banana" in banana.options
    assert "list all neutrons" in banana.options


def test_two_instruments_share_no_component():
    first, second = TRex(CtrlParams()), TRex(CtrlParams())
    assert first == second
    assert first.guide_1 is not second.guide_1
    assert first.bw1 is not second.bw1
    first.guide_1.w1 = 0.1
    assert second.guide_1.w1 == pytest.approx(0.089955)


def test_running_conditions_give_the_settings_and_the_chopper_frequencies():
    trex = TRex(CtrlParams())
    assert trex.running_conditions() == (
        "TRex · FF · λ0 = 2 Å · RRM = 18 · PS 189/-189 Hz · MC 252/252 Hz"
    )
    trex.update_ctrl_params(mode="RR", lambda0=4.0, rrm=12)
    assert trex.running_conditions() == (
        "TRex · RR · λ0 = 4 Å · RRM = 12 · PS 126/-126 Hz · MC 168/168 Hz"
    )


def test_running_conditions_say_the_choppers_are_parked_with_rrm_0():
    ctrl_params = CtrlParams(lambda0=None, rrm=0)
    trex = TRex(ctrl_params=ctrl_params)
    assert trex.running_conditions() == "TRex · FF · white beam · choppers parked"
    trex.update_ctrl_params(lambda0=2.0)
    assert trex.running_conditions() == "TRex · FF · λ0 = 2 Å · choppers parked"
