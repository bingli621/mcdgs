"""LET against ISIS_LET.instr: its components, their values and the timing of its choppers.

The sample and the detector are those of LET_vanad.instr, with the detector over -40 to 140 deg.
"""

from dataclasses import replace

import pytest

from mcdgs.core import speed_from_energy, speed_from_wavelength
from mcdgs.core.components.sources.chopper_train import aperture
from mcdgs.instruments import LET
from mcdgs.instruments.let.choppers import (
    BEAM_WIDTHS,
    disks,
    masked_chopper_train,
    slit_angle,
)
from mcdgs.instruments.let.model import LETCtrlParams
from mcdgs.instruments.let.samples import vanadium_tube
from mcdgs.instruments.let.sources import PATH_SPREAD_FRACTION, source
from mcdgs.tof import build_tof, get_choppers

# the components of ISIS_LET.instr, in its order, by their names here, with where each is
# from the moderator: the AT of the file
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
    "funnel": 22.373,
    "res1": 23.494,
    "res2": 23.504,
    "monitor6": 23.505,
    "tank_section": 23.52,
    "snout": 24.622,
    "sample_pos": 25.0,
    "sample_psd": 25.0,
    "sample_monitor": 25.0,
    "sample": 25.0,
    "detector_arm": 25.0,
    "banana_detector": 25.0,
}

DISK_CHOPPERS = ["ps1", "ps2", "fo", "pr", "cr", "res1", "res2"]  # those of the file
RESOLUTION_DISKS = ["res1", "res2"]


def _instr_params(instrument):
    return {name: p.value for name, p in instrument.instr_params.items()}


def _file_delay(name, ei=3.7, pha_offset=8e-5):
    """The delay ISIS_LET.instr gives a DiskChopper: its slit on the beam, then."""
    if name == "fo":
        return (95000 + 14500) / 1e6
    return FILE_ORDER[name] / speed_from_energy(ei) + pha_offset


def test_the_components_are_those_of_the_file_in_its_order_and_places():
    let = LET(LETCtrlParams(), sample=vanadium_tube())
    assert list(let.components) == list(FILE_ORDER)
    positions = let.get_positions()
    for name, z in FILE_ORDER.items():
        assert positions[name] == pytest.approx([0, 0, z], abs=1e-12), name


def _file_let():
    """LET with the de of ISIS_LET.instr, 1.1: its band, around ei."""
    return LET(ctrl_params=LETCtrlParams(de=1.1))


def test_the_guide_narrows_to_20_mm_at_the_resolution_choppers_and_stays_so():
    let = LET(LETCtrlParams())
    # the width in and out of each section, those of the file; 0 is as wide out as in
    widths = {
        name: (guide.w1, guide.w2)
        for name in ("between_cr_and_movable", "movable_guide", "funnel", "tank_section", "snout")
        for guide in [let.components[name]]
    }
    assert widths == {
        "between_cr_and_movable": (0.04, 0),
        "movable_guide": (0.04, 0.0311),
        "funnel": (0.031, 0.02),
        "tank_section": (0.02, 0.02),
        "snout": (0.02, 0),
    }


def _on_a_slit(angle, disk):
    centers = [(a + b) / 2 for a, b in zip(disk.slit_edges[::2], disk.slit_edges[1::2])]
    return min(abs((angle - c + 180) % 360 - 180) for c in centers)


@pytest.mark.parametrize("name", DISK_CHOPPERS)
def test_each_disk_opens_its_beam_when_the_file_has_its_slit_on_the_beam(name):
    values = _instr_params(LET(LETCtrlParams()))
    nu, delay = values[f"nu_{name}"], values[f"delay_{name}"]
    disk = LET(LETCtrlParams()).components[name]
    # the disk's own angle under the beam axis, then, as McStas has it
    angle = (disk.beam_angle - 360 * nu * (_file_delay(name) - delay)) % 360
    assert _on_a_slit(angle, disk) == pytest.approx(0, abs=1e-9)


def test_tof_takes_every_disk_with_its_own_slits():
    let = LET(LETCtrlParams())
    for name, chopper in get_choppers(let).items():
        edges = let.components[name].slit_edges
        assert chopper.slit_begin.values.tolist() == pytest.approx(edges[::2])
        assert chopper.slit_end.values.tolist() == pytest.approx(edges[1::2])
        assert chopper.beam_position.value == let.components[name].beam_angle


@pytest.mark.parametrize(
    ("res", "ps_speed", "res_slit"),
    [("HR", 100.0, 0.015), ("I", 50.0, 0.02), ("HF", 50.0, 0.028)],
)
def test_the_resolution_sets_the_pulse_shaping_frequency_and_the_resolution_slits(
    res, ps_speed, res_slit
):
    let = LET(ctrl_params=LETCtrlParams(res=res))
    values = _instr_params(let)
    assert values["nu_ps1"] == values["nu_ps2"] == ps_speed
    width = slit_angle(res_slit, 0.35, 0.06)
    for name in RESOLUTION_DISKS:
        edges = let.components[name].slit_edges
        assert [b - a for a, b in zip(edges[::2], edges[1::2])] == pytest.approx([width])


@pytest.mark.parametrize("number", range(1, 7))
def test_each_time_monitor_spans_the_arrivals_of_the_band_as_in_the_file(number):
    monitor = _file_let().components[f"monitor{number}"]
    z = FILE_ORDER[f"monitor{number}"]
    start, stop, bins = monitor.bin_limits["time"]
    assert start == pytest.approx(z / speed_from_energy(3.7 * 1.1) + 8e-5, rel=1e-12)
    assert stop == pytest.approx(z / speed_from_energy(3.7 / 1.1) + 8e-5, rel=1e-12)
    assert bins == 100
    assert monitor.when == "monitors_on == 1"
    assert monitor.xwidth == 0.06


@pytest.mark.parametrize(("de", "band"), [(None, (0.1, 10.0)), (1.1, (4.4832, 4.9315))])
def test_the_time_and_wavelength_map_spans_the_band_and_its_arrivals(de, band):
    limits = LET(ctrl_params=LETCtrlParams(de=de)).sample_monitor.bin_limits
    assert limits["lambda"][:2] == pytest.approx(band, abs=1e-4)
    assert limits["lambda"][2] == 400
    # from the fastest neutron leaving at once to the slowest leaving 3.2 ms late, in bins of
    # 10 µs: the last bin ends at or after it
    start, stop, bins = limits["time"]
    assert start == pytest.approx(25 / speed_from_wavelength(band[0]), rel=1e-4)
    slowest = 25 / speed_from_wavelength(band[1]) + 3.2e-3
    assert slowest - 1e-9 <= stop < slowest + 1e-5
    assert (stop - start) / bins == pytest.approx(1e-5)


def test_a_new_ei_gives_the_source_and_the_monitors_their_band_and_keeps_the_rest():
    let = LET(LETCtrlParams())
    let.monitor1.restore_neutron = 0  # a change of the user's, to a monitor of the band
    let.shutter.R0 = 0.99  # and to a component the band does not touch
    let.update_ctrl_params(ei=5.0, de=1.1)
    fresh = LET(ctrl_params=let.ctrl_params)
    assert let.source == fresh.source
    assert let.monitor1 == replace(fresh.monitor1, restore_neutron=0)  # its limits only
    assert all(
        let.components[f"monitor{n}"] == fresh.components[f"monitor{n}"] for n in range(2, 7)
    )
    assert let.sample_monitor == fresh.sample_monitor != LET(LETCtrlParams()).sample_monitor
    assert let.shutter.R0 == 0.99


def test_a_new_resolution_gives_the_resolution_choppers_their_slits_and_a_new_snout_its_length():
    let = LET(LETCtrlParams())
    let.update_ctrl_params(res="HR", snout="in")
    fresh = LET(ctrl_params=let.ctrl_params)
    assert let.res1 == fresh.res1
    assert let.res2 == fresh.res2
    assert let.snout.l == 0.23


def test_masking_the_source_changes_only_the_instrument_parameter():
    ctrl_params = LETCtrlParams(source_masked=True)
    plain, masked = LET(LETCtrlParams()), LET(ctrl_params=ctrl_params)
    train = masked_chopper_train(plain.get_components(type="NXdisk_chopper"))
    mask = source(plain.source.E0, plain.source.E1, choppers=train, mask="source_masked")
    assert masked.source == plain.source == mask
    assert mask.path_spread_fraction == PATH_SPREAD_FRACTION
    assert masked.components == plain.components
    plain_values, masked_values = plain.instr_params.numbers(), masked.instr_params.numbers()
    assert (plain_values.pop("source_masked"), masked_values.pop("source_masked")) == (0, 1)
    assert masked_values == plain_values


def test_the_chopper_train_is_the_disks_of_let_with_the_width_of_the_beam():
    let = LET(LETCtrlParams())
    train = let.source.choppers
    assert [disk["path"] for disk in train] == [disk.z for disk in disks("HF").values()]
    choppers = let.get_components(type="NXdisk_chopper")
    for disk, (name, chopper) in zip(train, choppers.items(), strict=True):
        assert (disk["speed"], disk["delay"]) == (f"nu_{name}", f"delay_{name}")
        assert (disk["beam"], disk["edges"]) == (chopper.beam_angle, chopper.slit_edges)
        assert disk["aperture"] == aperture(replace(chopper, xwidth=BEAM_WIDTHS[name]))
        assert disk["aperture"] > 0  # the disks have no window: the beam has a width


@pytest.mark.parametrize("values", [{"ei": 5.0, "de": 1.1}, {"res": "HR"}])
@pytest.mark.parametrize("masked", [False, True])
def test_a_new_band_or_resolution_keeps_the_source_masked_or_not(values, masked):
    ctrl_params = LETCtrlParams(source_masked=masked)
    let = LET(ctrl_params=ctrl_params)
    let.update_ctrl_params(**values)
    assert let.ctrl_params.source_masked == masked
    assert let.source == LET(ctrl_params=let.ctrl_params).source


@pytest.mark.parametrize(
    ("values", "match"),
    [
        ({"res": "XX"}, "res 'XX'"),
        ({"snout": "half"}, "snout 'half'"),
        ({"ei": 0.0}, "is not positive"),
        ({"de": 1.0}, "no band"),
        ({"res_speed": 0.0}, "res_speed is 0"),
    ],
)
def test_a_value_the_file_cannot_take_is_refused_and_the_params_stay(values, match):
    with pytest.raises(ValueError, match=match):
        LETCtrlParams(**values)
    let = LET(LETCtrlParams())
    with pytest.raises(ValueError, match=match):
        let.update_ctrl_params(**values)
    assert let.ctrl_params == LETCtrlParams()


def test_tof_takes_the_moderator_the_disks_and_the_banana():
    model = build_tof(LET(LETCtrlParams(), sample=vanadium_tube()), neutrons=10_000, seed=1)
    assert model.source.frequency.to(unit="Hz").value == 10.0
    assert list(model.choppers) == list(DISK_CHOPPERS)
    assert "detector" in model.detectors  # the banana, which lists its neutrons
    assert "detector" in model.run().detectors
