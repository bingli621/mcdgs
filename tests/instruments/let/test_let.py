"""LET against LET_vanad.instr: its components, their values and the timing of its choppers."""

import math

import pytest

from mcdgs.core import SE2V, speed_from_wavelength
from mcdgs.core.components import (
    Arm,
    Commodus_I3,
    Guide_channeled,
    Incoherent,
    Monitor_nD,
    NXdisk_chopper,
)
from mcdgs.instruments import LET
from mcdgs.instruments.let.choppers import slit_angle
from mcdgs.instruments.let.samples import vanadium_tube
from mcdgs.tof import build_tof

# the components of LET_vanad.instr, in its order, by their names here, with where each is
# from the moderator: the AT of the file
FILE_ORDER = {
    "origin": 0.0,
    "source": 0.0,
    "shutter": 1.680,
    "insert": 3.740,
    "after_insert": 6.300,
    "monitor1": 7.827,
    "chopper1_disk1": 7.828,
    "chopper1_disk2": 7.838,
    "monitor2": 7.839,
    "between_chop1_and_chop2": 7.852,
    "chopper2": 8.200,
    "monitor3": 8.201,
    "between_chop2_and_chop3": 8.236,
    "chopper3": 11.749,
    "monitor4": 11.750,
    "between_chop3_and_chop4": 11.765,
    "chopper4": 15.664,
    "monitor5": 15.665,
    "between_chop4_and_movable": 15.681,
    "movable_front_psd": 21.485,
    "movable_front_divergence": 21.485,
    "movable_guide": 21.489,
    "movable_back_psd": 22.372,
    "movable_back_divergence": 22.372,
    "funnel": 22.373,
    "chopper5_disk1": 23.494,
    "chopper5_disk2": 23.504,
    "monitor6": 23.505,
    "tank_section": 23.52,
    "snout": 24.622,
    "sample_pos": 25.0,
    "sample_psd": 25.0,
    "sample_divergence": 25.0,
    "sample_tof": 25.0,
    "sample_energy": 25.0,
    "sample": 25.0,
    "detector_arm": 25.0,
    "banana_detector": 25.0,
}

# each section of guide: w1, h1, w2, h2, l, m, mx, my
GUIDES = {
    "shutter": (0.04, 0.09, 0, 0, 1.980, 0, 2, 3),
    "insert": (0.04, 0.09, 0, 0, 2.500, 0, 2, 3),
    "after_insert": (0.04, 0.09, 0, 0, 1.514, 0, 2, 3),
    "between_chop1_and_chop2": (0.04, 0.09, 0, 0, 0.312, 0, 2, 3),
    "between_chop2_and_chop3": (0.04, 0.09, 0, 0, 3.499, 0, 2, 3),
    "between_chop3_and_chop4": (0.04, 0.09, 0, 0, 3.886, 0, 2, 3),
    "between_chop4_and_movable": (0.04, 0.09, 0, 0.0639, 5.800, 0, 2, 3),
    "movable_guide": (0.04, 0.0639, 0.0311, 0.05718, 0.8813, 4, 1, 1),
    "funnel": (0.031, 0.05711, 0.02, 0.04868, 1.107, 4, 1, 1),
    "tank_section": (0.02, 0.0484, 0.020, 0.04, 1.1, 4, 1, 1),
    "snout": (0.02, 0.04, 0, 0, 0.0, 4, 1, 1),
}

# each DiskChopper of the file: nslit, radius, yheight, xwidth, and whether it is turned 180°
# about the beam, the second disk of a pair
DISK_CHOPPERS = {
    "chopper1_disk1": (6, 0.350, 0.095, 0.056, False),
    "chopper1_disk2": (6, 0.350, 0.095, 0.056, True),
    "chopper2": (1, 0.600, 0.107, 0.79, False),
    "chopper3": (2, 0.340, 0.090, 0.045, False),
    "chopper4": (6, 0.338, 0.090, 0.045, False),
    "chopper5_disk1": (1, 0.350, 0.06, 0.028, False),
    "chopper5_disk2": (1, 0.350, 0.06, 0.028, True),
}


def _instr_params(instrument):
    return {p.name: p.value for p in instrument.instr_params}


def _file_delay(name, ei=3.7, pha_offset=8e-5):
    """The delay LET_vanad.instr gives a DiskChopper: its slit on the beam, then."""
    if name == "chopper2":
        return (95000 + 14500) / 1e6
    return FILE_ORDER[name] / (SE2V * math.sqrt(ei)) + pha_offset


def test_the_components_are_those_of_the_file_in_its_order_and_places():
    let = LET(sample=vanadium_tube())
    assert list(let.components) == list(FILE_ORDER)
    positions = let.positions()
    for name, z in FILE_ORDER.items():
        assert positions[name] == pytest.approx([0, 0, z], abs=1e-12), name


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


def test_the_snout_in_is_0_23_m_long():
    assert LET(params=LET.params_class(snout="in")).snout.l == 0.23


@pytest.mark.parametrize("name", DISK_CHOPPERS)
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


@pytest.mark.parametrize("name", DISK_CHOPPERS)
def test_each_disk_has_a_slit_on_the_beam_when_the_file_has_it(name):
    values = _instr_params(LET())
    nu, delay = values[f"nu_{name}"], values[f"delay_{name}"]
    disk = LET().components[name]
    # where the zero mark is when the file's disk has its slit centered on the beam
    turned = 360 * nu * (_file_delay(name) - delay)
    on_beam = (disk.beam_angle - turned) % 360  # the disk's own angle on the beam
    centers = [(a + b) / 2 for a, b in zip(disk.slit_edges[::2], disk.slit_edges[1::2])]
    assert min(abs((on_beam - c + 180) % 360 - 180) for c in centers) == pytest.approx(0, abs=1e-9)


@pytest.mark.parametrize(
    ("res", "ch1_speed", "ch5_slit"), [("HR", 100.0, 0.015), ("I", 50.0, 0.02), ("HF", 50.0, 0.028)]
)
def test_the_resolution_sets_chopper1_and_the_slit_of_chopper5(res, ch1_speed, ch5_slit):
    let = LET(params=LET.params_class(res=res))
    values = _instr_params(let)
    assert values["nu_chopper1_disk1"] == values["nu_chopper1_disk2"] == ch1_speed
    width = slit_angle(ch5_slit, 0.35, 0.06)
    for name in ("chopper5_disk1", "chopper5_disk2"):
        low, high = let.components[name].slit_edges
        assert high - low == pytest.approx(width)


def test_the_frequencies_are_those_of_the_file():
    values = _instr_params(LET())
    frequencies = {name: values[f"nu_{name}"] for name in DISK_CHOPPERS}
    assert frequencies == {
        "chopper1_disk1": 50.0,
        "chopper1_disk2": 50.0,
        "chopper2": 10.0,
        "chopper3": 100.0,
        "chopper4": 100.0,
        "chopper5_disk1": 200.0,
        "chopper5_disk2": 200.0,
    }


def test_the_running_conditions_name_ei_the_resolution_and_the_frequencies():
    assert LET().running_conditions() == (
        "LET · Ei = 3.7 meV · HF · Choppers 1–5 at 50/50, 10, 100, 100, 200/200 Hz"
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


def test_the_sample_monitors_span_ei_as_in_the_file():
    let = _file_let()
    arrival = 25 / SE2V / math.sqrt(3.7) + 8e-5
    start, stop, _ = let.sample_tof.bin_limits["time"]
    assert (start, stop) == (pytest.approx(arrival * 0.99), pytest.approx(arrival * 1.01))
    band = 3.7 * 1.1 - 3.7 / 1.1
    start, stop, _ = let.sample_energy.bin_limits["energy"]
    assert (start, stop) == (pytest.approx(3.7 - band / 12), pytest.approx(3.7 + band / 6))
    assert all(
        let.components[n].when is None
        for n in FILE_ORDER
        if n.startswith("sample_") and n != "sample_pos"
    )


def test_by_default_the_energy_monitor_spans_the_widest_band():
    start, stop, _ = LET().sample_energy.bin_limits["energy"]
    assert (start, stop) == (pytest.approx(_energy(10.0)), pytest.approx(_energy(0.1)))


def test_the_sample_of_the_file_is_a_thin_vanadium_tube_that_absorbs_what_it_does_not_scatter():
    sample = LET(sample=vanadium_tube()).sample
    assert isinstance(sample, Incoherent)
    shape = (sample.radius, sample.yheight, sample.thickness, sample.p_interact)
    assert shape == (0.012, 0.004, 0.00025, 0.2)
    assert sample.extend == "if (!SCATTERED) ABSORB;"
    assert sample.relative == "sample_pos"


def test_the_detector_is_the_banana_of_the_file():
    let = LET()
    banana = let.banana_detector
    assert isinstance(banana, Monitor_nD)
    assert (banana.radius, banana.yheight, banana.relative) == (3.5, 4.0, "sample_pos")
    assert banana.options == (
        "mantid banana theta bins=221 limits=[5, 140] y bins=136, neutron pixel min=0 t, "
        "list all neutrons"
    )
    assert isinstance(let.detector_arm, Arm) and let.detector_arm.rotated == [0, 90, 0]


def test_a_new_ei_gives_the_source_and_the_monitors_their_band_and_keeps_the_rest():
    let = LET()
    let.monitor1.restore_neutron = 0  # a change of the user's, to a monitor of the band
    let.shutter.R0 = 0.99  # and to a component the band does not touch
    let.update_params(ei=5.0)
    fresh = LET(params=let.params)
    assert let.source == fresh.source
    assert all(
        let.components[f"monitor{n}"] == fresh.components[f"monitor{n}"] for n in range(1, 7)
    )
    assert (let.sample_tof, let.sample_energy) == (fresh.sample_tof, fresh.sample_energy)
    assert let.shutter.R0 == 0.99


def test_a_new_resolution_gives_chopper5_its_slit_and_a_new_snout_its_length():
    let = LET()
    let.update_params(res="HR", snout="in")
    fresh = LET(params=let.params)
    assert let.chopper5_disk1 == fresh.chopper5_disk1
    assert let.chopper5_disk2 == fresh.chopper5_disk2
    assert let.snout.l == 0.23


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
