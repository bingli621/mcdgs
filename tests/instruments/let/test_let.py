"""LET against LET_vanad.instr: its components, their values and the timing of its choppers.

Where LET departs from the file, after Bewley et al. (2011): the double funnel and the two slits
of the resolution choppers, and the detector over -40 to 140 deg.
"""

import math
from dataclasses import replace

import pytest

from mcdgs.core import SE2V, speed_from_wavelength
from mcdgs.core.components import (
    Arm,
    Commodus_I3,
    Guide_channeled,
    Guide_gravity,
    Incoherent,
    Monitor_nD,
    NXdisk_chopper,
    Polygon_Commodus_I3,
)
from mcdgs.core.components.masked_source import aperture
from mcdgs.instruments import LET
from mcdgs.instruments.let.choppers import (
    BEAM_WIDTHS,
    channel_angle,
    disks,
    masked_chopper_train,
    slit_angle,
)
from mcdgs.instruments.let.samples import vanadium_tube
from mcdgs.instruments.let.sources import PATH_SPREAD_FRACTION, masked_source
from mcdgs.io import from_dict, to_dict
from mcdgs.tof import build_tof, get_choppers

# the components of LET_vanad.instr, in its order, by their names here, with where each is
# from the moderator: the AT of the file. The funnel and the tank section of the file are here
# each two channels, of the double funnel
FILE_ORDER = {
    "origin": 0.0,
    "source": 0.0,
    "shutter": 1.680,
    "insert": 3.740,
    "after_insert": 6.300,
    "monitor1": 7.827,
    "ps1": 7.828,
    "ps2": 7.838,
    "monitor2": 7.839,
    "between_ps_and_fo": 7.852,
    "fo": 8.200,
    "monitor3": 8.201,
    "between_fo_and_pr": 8.236,
    "pr": 11.749,
    "monitor4": 11.750,
    "between_pr_and_cr": 11.765,
    "cr": 15.664,
    "monitor5": 15.665,
    "between_cr_and_movable": 15.681,
    "movable_front_psd": 21.485,
    "movable_front_divergence": 21.485,
    "movable_guide": 21.489,
    "movable_back_psd": 22.372,
    "movable_back_divergence": 22.372,
    "funnel_left": 22.373,
    "funnel_right": 22.373,
    "res1": 23.494,
    "res2": 23.504,
    "monitor6": 23.505,
    "tank_section_left": 23.52,
    "tank_section_right": 23.52,
    "snout": 24.622,
    "sample_pos": 25.0,
    "sample_psd": 25.0,
    "sample_monitor": 25.0,
    "sample": 25.0,
    "detector_arm": 25.0,
    "banana_detector": 25.0,
}

CHANNELS_X = {  # m, where the channels of the double funnel are across the beam
    "funnel_left": 0.01,
    "funnel_right": -0.01,
    "tank_section_left": 0.01,
    "tank_section_right": -0.01,
}

# each section of guide of the file: w1, h1, w2, h2, l, m, mx, my. The movable guide stays 40 mm
# wide, and the snout is 40 mm wide, for the double funnel
GUIDES = {
    "shutter": (0.04, 0.09, 0, 0, 1.980, 0, 2, 3),
    "insert": (0.04, 0.09, 0, 0, 2.500, 0, 2, 3),
    "after_insert": (0.04, 0.09, 0, 0, 1.514, 0, 2, 3),
    "between_ps_and_fo": (0.04, 0.09, 0, 0, 0.312, 0, 2, 3),
    "between_fo_and_pr": (0.04, 0.09, 0, 0, 3.499, 0, 2, 3),
    "between_pr_and_cr": (0.04, 0.09, 0, 0, 3.886, 0, 2, 3),
    "between_cr_and_movable": (0.04, 0.09, 0, 0.0639, 5.800, 0, 2, 3),
    "movable_guide": (0.04, 0.0639, 0, 0.05718, 0.8813, 4, 1, 1),
    "snout": (0.04, 0.04, 0, 0, 0.0, 4, 1, 1),
}

# each channel of the double funnel: w1, h1, w2, h2, l; the heights those of the file
DOUBLE_FUNNEL = {
    "funnel": (0.02, 0.05711, 0.01, 0.04868, 1.107),
    "tank_section": (0.01, 0.0484, 0.02, 0.04, 1.1),
}

# each DiskChopper of the file: nslit, radius, yheight, xwidth, and whether it is turned 180°
# about the beam, the second disk of a pair. The resolution choppers have two slits each here,
# each half as wide as the one of the file
DISK_CHOPPERS = {
    "ps1": (6, 0.350, 0.095, 0.056, False),
    "ps2": (6, 0.350, 0.095, 0.056, True),
    "fo": (1, 0.600, 0.107, 0.79, False),
    "pr": (2, 0.340, 0.090, 0.045, False),
    "cr": (6, 0.338, 0.090, 0.045, False),
    "res1": (1, 0.350, 0.06, 0.028, False),
    "res2": (1, 0.350, 0.06, 0.028, True),
}
FILE_DISKS = ["ps1", "ps2", "fo", "pr", "cr"]  # as the file has them
RESOLUTION_DISKS = ["res1", "res2"]


def _instr_params(instrument):
    return {p.name: p.value for p in instrument.instr_params}


def _file_delay(name, ei=3.7, pha_offset=8e-5):
    """The delay LET_vanad.instr gives a DiskChopper: its slit on the beam, then."""
    if name == "fo":
        return (95000 + 14500) / 1e6
    return FILE_ORDER[name] / (SE2V * math.sqrt(ei)) + pha_offset


def test_the_components_are_those_of_the_file_in_its_order_and_places():
    let = LET(sample=vanadium_tube())
    assert list(let.components) == list(FILE_ORDER)
    positions = let.positions()
    for name, z in FILE_ORDER.items():
        assert positions[name] == pytest.approx([CHANNELS_X.get(name, 0), 0, z], abs=1e-12), name


def _file_let():
    """LET with the de of LET_vanad.instr, 1.1: its band, around ei."""
    return LET(params=LET.params_class(de=1.1))


def _energy(wavelength):
    """The energy McStas gives a neutron of a wavelength in Å, in meV."""
    return (speed_from_wavelength(wavelength) / SE2V) ** 2


def test_by_default_the_source_simulates_the_widest_band():
    source = LET().source
    assert LET().params.de is None
    assert (source.E0, source.E1) == (pytest.approx(_energy(10.0)), pytest.approx(_energy(0.1)))


def test_the_source_is_the_moderator_of_let_over_the_band_of_ei():
    source = _file_let().source
    assert isinstance(source, Commodus_I3)
    assert source.Face == "Let_TS2_HydroMod_Upgrade2021_8cmThick.mcstas"
    assert (source.E0, source.E1) == (pytest.approx(3.7 / 1.1), pytest.approx(3.7 * 1.1))
    values = (source.dist, source.modXsize, source.modZsize, source.xw, source.yh)
    assert values == (1.68, 0.12, 0.12, 0.04, 0.09)
    assert source.frequency == 10.0


@pytest.mark.parametrize("name", GUIDES)
def test_each_guide_is_that_of_the_file(name):
    guide = LET().components[name]
    assert isinstance(guide, Guide_channeled)
    w1, h1, w2, h2, l, m, mx, my = GUIDES[name]
    assert (guide.w1, guide.h1, guide.w2, guide.h2, guide.l) == (w1, h1, w2, h2, l)
    assert (guide.m, guide.mx, guide.my) == (m, mx, my)
    mirrors = (guide.R0, guide.Qc, guide.alpha, guide.nslit, guide.d, guide.Qcx, guide.Qcy)
    assert mirrors == (0.995, 0, 4.38, 1, 0.0005, 0.0218, 0.0218)
    assert (guide.alphax, guide.alphay, guide.W, guide.nu, guide.phase) == (4.38, 4.38, 3e-3, 0, 0)


@pytest.mark.parametrize("section", DOUBLE_FUNNEL)
def test_the_double_funnel_has_two_channels_in_a_group(section):
    let = LET()
    for side in ("left", "right"):
        guide = let.components[f"{section}_{side}"]
        assert isinstance(guide, Guide_gravity)
        assert (guide.w1, guide.h1, guide.w2, guide.h2, guide.l) == DOUBLE_FUNNEL[section]
        assert (guide.m, guide.R0, guide.Qc, guide.alpha, guide.W, guide.G) == (
            3.8,
            0.995,
            0.0218,
            4.38,
            3e-3,
            0,
        )
        assert (guide.mleft, guide.mright, guide.mtop, guide.mbottom) == (-1, -1, -1, -1)
        assert guide.group == section


def test_the_funnel_splits_40_mm_into_two_channels_10_mm_apart_and_back():
    let = LET()
    left, right = let.funnel_left, let.funnel_right
    # the entrance: 40 mm together, no wall between them
    assert (right.at[0] - right.w1 / 2, left.at[0] - left.w1 / 2) == (-0.02, 0.0)
    assert left.at[0] + left.w1 / 2 == 0.02
    # the exit, at the resolution choppers: 10 mm each, 10 mm apart
    assert left.at[0] - left.w2 / 2 - (right.at[0] + right.w2 / 2) == pytest.approx(0.01)
    # back to 40 mm at the snout
    tank = let.tank_section_left
    assert tank.at[0] + tank.w2 / 2 == pytest.approx(0.02)
    assert let.snout.w1 == 0.04


def test_the_snout_in_is_0_23_m_long():
    assert LET(params=LET.params_class(snout="in")).snout.l == 0.23


@pytest.mark.parametrize("name", FILE_DISKS)
def test_each_disk_is_the_disk_chopper_of_the_file(name):
    disk = LET().components[name]
    assert isinstance(disk, NXdisk_chopper)
    nslit, radius, yheight, xwidth, turned = DISK_CHOPPERS[name]
    theta_0 = 2 * math.degrees(math.asin(xwidth / 2 / (radius - yheight / 2)))
    # nslit slits theta_0 wide, evenly spaced, the first centered on the zero mark
    expected = [
        edge
        for k in range(nslit)
        for edge in (k * 360 / nslit - theta_0 / 2, k * 360 / nslit + theta_0 / 2)
    ]
    assert disk.slit_edges == pytest.approx(expected)
    assert (disk.radius, disk.yheight, disk.xwidth) == (radius, yheight, 0.0)  # no window
    assert disk.beam_angle == (180 if turned else 0)  # the axle above the beam if turned
    assert (disk.jitter, disk.abs_out, disk.zero_angle) == (7e-7, 1, 0)
    assert (disk.nu, disk.delay) == (f"nu_{name}", f"delay_{name}")


@pytest.mark.parametrize("name", RESOLUTION_DISKS)
def test_each_resolution_disk_is_that_of_the_file_with_a_slit_for_each_channel(name):
    disk = LET().components[name]
    _, radius, yheight, xwidth, turned = DISK_CHOPPERS[name]
    width = slit_angle(xwidth / 2, radius, yheight)  # half as wide as the file's slit
    offset = channel_angle(radius, yheight)
    expected = [-offset - width / 2, -offset + width / 2, offset - width / 2, offset + width / 2]
    assert disk.slit_edges == pytest.approx(expected)
    assert (disk.radius, disk.yheight, disk.xwidth) == (radius, yheight, 0.0)
    assert disk.beam_angle == (180 if turned else 0)
    assert (disk.jitter, disk.abs_out, disk.zero_angle) == (7e-7, 1, 0)


def _beam_offset(disk, x):
    """How far round the disk from the beam crossing the ray ``x`` across the beam crosses it,
    as McStas NXdisk_chopper measures it: about the axle, below the beam with ``beam_angle``
    0, above it with 180, and ``radius - yheight / 2`` from the beam crossing."""
    spindle = disk.radius - disk.yheight / 2
    sign = 1 if disk.beam_angle == 0 else -1
    return sign * math.degrees(math.atan2(x, spindle))


def _angles_on_rays(disk, nu, delay, t, rays):
    """The disk's own angle under each ray ``x`` across the beam, at ``t``, as McStas has it."""
    turned = 360 * nu * (t - delay)
    return [(disk.beam_angle + _beam_offset(disk, x) - turned) % 360 for x in rays]


def _on_a_slit(angle, disk):
    centers = [(a + b) / 2 for a, b in zip(disk.slit_edges[::2], disk.slit_edges[1::2])]
    return min(abs((angle - c + 180) % 360 - 180) for c in centers)


@pytest.mark.parametrize("name", DISK_CHOPPERS)
def test_each_disk_opens_its_beam_when_the_file_has_its_slit_on_the_beam(name):
    values = _instr_params(LET())
    nu, delay = values[f"nu_{name}"], values[f"delay_{name}"]
    disk = LET().components[name]
    # the beam axis, or the middle of each channel of the double funnel
    rays = [0.01, -0.01] if name in RESOLUTION_DISKS else [0.0]
    for angle in _angles_on_rays(disk, nu, delay, _file_delay(name), rays):
        assert _on_a_slit(angle, disk) == pytest.approx(0, abs=1e-9)


def test_tof_takes_each_resolution_disk_as_one_slit_as_wide_as_its_two():
    let = LET()
    choppers = get_choppers(let)
    for name in RESOLUTION_DISKS:
        width = 2 * slit_angle(0.014, 0.35, 0.06)  # HF: the file's one slit of 28 mm
        assert choppers[name].slit_begin.values.tolist() == pytest.approx([-width / 2])
        assert choppers[name].slit_end.values.tolist() == pytest.approx([width / 2])
        assert choppers[name].beam_position.value == let.components[name].beam_angle
        # as built, to draw it, with its two slits
        built = get_choppers(let, as_built=True)[name]
        assert built.slit_begin.values.tolist() == pytest.approx(
            let.components[name].slit_edges[::2]
        )
    # every other disk with its own slits
    assert choppers["ps1"].slit_begin.values.tolist() == pytest.approx(let.ps1.slit_edges[::2])


@pytest.mark.parametrize(
    ("res", "ps_speed", "res_slit"),
    [("HR", 100.0, 0.0075), ("I", 50.0, 0.01), ("HF", 50.0, 0.014)],
)
def test_the_resolution_sets_the_pulse_shaping_frequency_and_the_resolution_slits(
    res, ps_speed, res_slit
):
    let = LET(params=LET.params_class(res=res))
    values = _instr_params(let)
    assert values["nu_ps1"] == values["nu_ps2"] == ps_speed
    width = slit_angle(res_slit, 0.35, 0.06)
    for name in RESOLUTION_DISKS:
        edges = let.components[name].slit_edges
        assert [b - a for a, b in zip(edges[::2], edges[1::2])] == pytest.approx([width, width])


def test_the_frequencies_are_those_of_the_file():
    values = _instr_params(LET())
    frequencies = {name: values[f"nu_{name}"] for name in DISK_CHOPPERS}
    assert frequencies == {
        "ps1": 50.0,
        "ps2": 50.0,
        "fo": 10.0,
        "pr": 100.0,
        "cr": 100.0,
        "res1": 200.0,
        "res2": 200.0,
    }


def test_the_running_conditions_name_ei_the_resolution_and_the_frequencies():
    assert LET().running_conditions() == (
        "LET · Ei = 3.7 meV · HF · PS 50/50 Hz · FO 10 Hz · PR 100 Hz · CR 100 Hz · RES 200/200 Hz"
    )


@pytest.mark.parametrize("number", range(1, 7))
def test_each_time_monitor_spans_the_arrivals_of_the_band_as_in_the_file(number):
    monitor = _file_let().components[f"monitor{number}"]
    z = FILE_ORDER[f"monitor{number}"]
    start, stop, bins = monitor.bin_limits["time"]
    assert start == pytest.approx(z / SE2V / math.sqrt(3.7 * 1.1) + 8e-5, rel=1e-12)
    assert stop == pytest.approx(z / SE2V / math.sqrt(3.7 / 1.1) + 8e-5, rel=1e-12)
    assert bins == 100
    assert monitor.when == "monitors_on == 1"
    assert monitor.xwidth == 0.06


@pytest.mark.parametrize("number", range(1, 7))
def test_by_default_each_time_monitor_spans_the_arrivals_of_the_widest_band(number):
    start, stop, _ = LET().components[f"monitor{number}"].bin_limits["time"]
    z = FILE_ORDER[f"monitor{number}"]
    assert start == pytest.approx(z / speed_from_wavelength(0.1) + 8e-5, rel=1e-9)
    assert stop == pytest.approx(z / speed_from_wavelength(10.0) + 8e-5, rel=1e-9)


def test_the_monitors_at_the_movable_guide_record_only_when_asked():
    let = LET()
    names = [n for n in let.components if n.startswith("movable_") and n != "movable_guide"]
    assert len(names) == 4
    assert all(let.components[n].when == "movable_monitors == 1" for n in names)
    assert _instr_params(let)["movable_monitors"] == 0


def test_at_the_sample_are_only_the_position_and_a_time_and_wavelength_map():
    let = LET()
    at_sample = [n for n, c in let.components.items() if isinstance(c, Monitor_nD)]
    at_sample = [n for n in at_sample if let.components[n].relative == "sample_pos"]
    assert at_sample == ["sample_psd", "sample_monitor", "banana_detector"]
    assert let.sample_psd.when is None and let.sample_monitor.when is None  # always record


@pytest.mark.parametrize("name", ["sample_psd", "sample_monitor"])
def test_each_monitor_at_the_sample_is_80_by_100_mm_wider_than_the_beam(name):
    monitor = LET().components[name]
    assert (monitor.xwidth, monitor.yheight) == (0.08, 0.1)


def test_the_position_monitor_at_the_sample_maps_all_of_it():
    limits = LET().sample_psd.bin_limits
    assert limits["x"] == pytest.approx((-0.04, 0.04, 100))
    assert limits["y"] == pytest.approx((-0.05, 0.05, 100))


@pytest.mark.parametrize(("de", "band"), [(None, (0.1, 10.0)), (1.1, (4.4832, 4.9315))])
def test_the_time_and_wavelength_map_spans_the_band_and_its_arrivals(de, band):
    limits = LET(params=LET.params_class(de=de)).sample_monitor.bin_limits
    assert limits["lambda"][:2] == pytest.approx(band, abs=1e-4)
    assert limits["lambda"][2] == 400
    # from the fastest neutron leaving at once to the slowest leaving 3.2 ms late, in bins of
    # 10 µs: the last bin ends at or after it
    start, stop, bins = limits["time"]
    assert start == pytest.approx(25 / speed_from_wavelength(band[0]), rel=1e-4)
    slowest = 25 / speed_from_wavelength(band[1]) + 3.2e-3
    assert slowest - 1e-9 <= stop < slowest + 1e-5
    assert (stop - start) / bins == pytest.approx(1e-5)


def test_the_sample_of_the_file_is_a_thin_vanadium_tube_that_absorbs_what_it_does_not_scatter():
    sample = LET(sample=vanadium_tube()).sample
    assert isinstance(sample, Incoherent)
    shape = (sample.radius, sample.yheight, sample.thickness, sample.p_interact)
    assert shape == (0.012, 0.004, 0.00025, 0.2)
    assert sample.extend == "if (!SCATTERED) ABSORB;"
    assert sample.relative == "sample_pos"


def test_the_detector_is_the_banana_of_the_file_over_minus_40_to_140_degrees():
    let = LET()
    banana = let.banana_detector
    assert isinstance(banana, Monitor_nD)
    assert (banana.radius, banana.yheight, banana.relative) == (3.5, 4.0, "sample_pos")
    assert banana.options == (
        "mantid banana theta bins=295 limits=[-40, 140] y bins=136, neutron pixel min=0 t, "
        "list all neutrons"
    )
    # pixels as wide as those of the file, 135 deg in 221
    assert 180 / 295 == pytest.approx(135 / 221, rel=2e-3)
    assert isinstance(let.detector_arm, Arm) and let.detector_arm.rotated == [0, 90, 0]


def test_a_new_ei_gives_the_source_and_the_monitors_their_band_and_keeps_the_rest():
    let = LET()
    let.monitor1.restore_neutron = 0  # a change of the user's, to a monitor of the band
    let.shutter.R0 = 0.99  # and to a component the band does not touch
    let.update_params(ei=5.0, de=1.1)
    fresh = LET(params=let.params)
    assert let.source == fresh.source
    assert all(
        let.components[f"monitor{n}"] == fresh.components[f"monitor{n}"] for n in range(1, 7)
    )
    assert let.sample_monitor == fresh.sample_monitor != LET().sample_monitor
    assert let.shutter.R0 == 0.99


def test_a_new_resolution_gives_the_resolution_choppers_their_slits_and_a_new_snout_its_length():
    let = LET()
    let.update_params(res="HR", snout="in")
    fresh = LET(params=let.params)
    assert let.res1 == fresh.res1
    assert let.res2 == fresh.res2
    assert let.snout.l == 0.23


def test_by_default_the_source_is_not_masked():
    assert type(LET().source) is Commodus_I3


def test_a_masked_source_is_masked_by_the_seven_disks_and_the_rest_is_the_same():
    plain, masked = LET(), LET(source_masked=True)
    train = masked_chopper_train(plain.choppers)
    assert masked.source == masked_source(train, plain.source.E0, plain.source.E1)
    assert isinstance(masked.source, Polygon_Commodus_I3)
    parameters = masked.source.mcstas_parameters()
    assert {k: parameters[k] for k in plain.source.mcstas_parameters()} == (
        plain.source.mcstas_parameters()
    )
    assert masked.source.path_spread_fraction == PATH_SPREAD_FRACTION
    assert list(masked.components) == list(plain.components)
    assert {n: c for n, c in masked.components.items() if n != "source"} == {
        n: c for n, c in plain.components.items() if n != "source"
    }
    assert masked.instr_params == plain.instr_params


def test_the_chopper_train_is_the_disks_of_let_with_the_width_of_the_beam():
    let = LET(source_masked=True)
    train = let.source.choppers
    assert [disk["path"] for disk in train] == [disk.z for disk in disks("HF").values()]
    for disk, (name, chopper) in zip(train, let.choppers.items(), strict=True):
        assert (disk["speed"], disk["delay"]) == (f"nu_{name}", f"delay_{name}")
        assert (disk["beam"], disk["edges"]) == (chopper.beam_angle, chopper.slit_edges)
        assert disk["aperture"] == aperture(replace(chopper, xwidth=BEAM_WIDTHS[name]))
        assert disk["aperture"] > 0  # the disks have no window: the beam has a width


@pytest.mark.parametrize("values", [{"ei": 5.0, "de": 1.1}, {"res": "HR"}])
@pytest.mark.parametrize("masked", [False, True])
def test_a_new_band_or_resolution_keeps_the_source_masked_or_not(values, masked):
    let = LET(source_masked=masked)
    let.update_params(**values)
    assert isinstance(let.source, Polygon_Commodus_I3) == masked
    assert let.source == LET(params=let.params, source_masked=masked).source


def test_a_masked_source_stays_masked_in_an_instrument_a_parameters_file_made():
    let = from_dict(to_dict(LET(source_masked=True)))
    assert let.source == LET(source_masked=True).source
    let.update_params(res="HR")
    assert let.source == LET(params=let.params, source_masked=True).source


@pytest.mark.parametrize(
    ("values", "match"),
    [
        ({"res": "XX"}, "res 'XX'"),
        ({"snout": "half"}, "snout 'half'"),
        ({"ei": 0.0}, "is not positive"),
        ({"de": 1.0}, "no band"),
    ],
)
def test_a_value_the_file_cannot_take_is_refused_and_the_params_stay(values, match):
    with pytest.raises(ValueError, match=match):
        LET(params=LET.params_class(**values))
    let = LET()
    with pytest.raises(ValueError, match=match):
        let.update_params(**values)
    assert let.params == LET.params_class()


def test_the_sample_must_be_at_the_sample_position():
    with pytest.raises(ValueError, match="'sample_pos'"):
        LET(sample=vanadium_tube(relative="source"))


def test_tof_takes_the_moderator_the_disks_and_the_banana():
    model = build_tof(LET(sample=vanadium_tube()), neutrons=10_000, seed=1)
    assert model.source.frequency.to(unit="Hz").value == 10.0
    assert list(model.choppers) == list(DISK_CHOPPERS)
    assert "detector" in model.detectors  # the banana, which lists its neutrons
    assert "detector" in model.run().detectors
