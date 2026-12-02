import shutil
from dataclasses import dataclass
from itertools import pairwise

import numpy as np
import pytest
import scipp as sc

from mcdgs.core import SE2V, Instrument, speed_from_wavelength
from mcdgs.core.components import Arm, Commodus_I3, Monitor_nD, Progress_bar
from mcdgs.diagnostics.time_distance import parameters_table
from mcdgs.tof import beamline, build_tof, wavelength_band
from mcdgs.tof.acceptance import chopper_cascade
from mcdgs.tof.isis import (
    band_energies,
    isis_pulse,
    read_moderator_table,
    table_path,
)

LET_TABLE = "Let_TS2_HydroMod_Upgrade2021_8cmThick.mcstas"
needs_mcstas = pytest.mark.skipif(shutil.which("mcrun") is None, reason="McStas is not on the PATH")


def _write_table(path, energies, times, intensities):
    """Write a moderator table as McStas ships them: energies in MeV, times in shakes."""
    lines = ["1tally 5 nps 1e+06", "c TimeOffset 158.5", " surface 9999"]
    for (low, high), block in zip(pairwise(energies), intensities, strict=True):
        lines += ["user bin total", f"energy bin: {low * 1e-9:e} to {high * 1e-9:e}", " time "]
        lines += [f"{t:e} {d:e} ({0.1 * d:e}) " for t, d in zip(times, block, strict=True)]
        lines += [f"  total      {sum(block):e} (0.0)"]
    path.write_text("\n".join([*lines, "1end", ""]))
    return path


TIMES = [1.0, 100.0, 200.0, 400.0]  # shakes: 0.01, 1, 2 and 4 µs
# per energy bin, the intensity of each row; the first row only starts the first time bin
INTENSITIES = [[0.0, 1.0, 3.0, 0.0], [0.0, 2.0, 2.0, 4.0], [0.0, 0.0, 1.0, 1.0]]


@pytest.fixture
def table(tmp_path):
    path = _write_table(tmp_path / "TS2_test.mcstas", [1.0, 2.0, 4.0, 8.0], TIMES, INTENSITIES)
    return read_moderator_table(path)


def test_the_table_is_read_in_mev_and_us_without_the_row_that_starts_the_time_bins(table):
    assert table.dims == ("energy", "time")
    assert table.coords["energy"].values.tolist() == pytest.approx([1.0, 2.0, 4.0, 8.0])
    assert table.coords["energy"].unit == "meV"
    assert table.coords["time"].values.tolist() == pytest.approx([0.01, 1.0, 2.0, 4.0])
    assert table.coords["time"].unit == "us"
    assert table.values.tolist() == [row[1:] for row in INTENSITIES]


def test_a_table_whose_energy_bins_do_not_follow_each_other_raises(tmp_path):
    path = _write_table(tmp_path / "TS2.mcstas", [1.0, 2.0, 4.0, 8.0], TIMES, INTENSITIES)
    path.write_text(path.read_text().replace("4.000000e-09 to 8", "5.000000e-09 to 8"))
    with pytest.raises(ValueError, match="do not follow each other"):
        read_moderator_table(path)


def test_a_table_whose_energy_bins_have_other_times_raises(tmp_path):
    first = _write_table(tmp_path / "a.mcstas", [1.0, 2.0], TIMES, INTENSITIES[:1]).read_text()
    other_times = [1.0, 150.0, 200.0, 400.0]
    second = _write_table(tmp_path / "b.mcstas", [2.0, 4.0], other_times, INTENSITIES[1:2])
    (path := tmp_path / "TS2.mcstas").write_text(first + second.read_text())
    with pytest.raises(ValueError, match="same times"):
        read_moderator_table(path)


def test_a_file_without_energy_bins_raises(tmp_path):
    (path := tmp_path / "TS2.mcstas").write_text("1tally 5\n1end\n")
    with pytest.raises(ValueError, match="no energy bin"):
        read_moderator_table(path)


def test_the_band_is_ordered_and_a_negative_value_is_a_wavelength():
    assert band_energies(4.0, 2.0) == (2.0, 4.0)
    low, high = band_energies(-9.0446, 3.0)  # 9.0446 Å is 1 meV, as convertEnergy has it
    assert (low, high) == (pytest.approx(81.793936 / 9.0446**2), 3.0)


def _marginal(pulse, dim):
    other = next(d for d in pulse.dims if d != dim)
    return pulse.sum(other).values


def test_the_pulse_sums_to_one_with_wavelength_first_as_tof_masks_it(table):
    pulse = isis_pulse(table, 1.0, 8.0)
    assert pulse.dims == ("wavelength", "birth_time")
    assert pulse.coords.is_edges("wavelength") and pulse.coords.is_edges("birth_time")
    assert pulse.sum().value == pytest.approx(1.0)
    assert pulse.coords["birth_time"].unit == "us"
    assert pulse.coords["wavelength"].unit == "angstrom"


def test_each_energy_bin_weighs_its_intensity_and_the_part_of_it_in_the_band(table):
    # the band holds half of the first bin, all of the second and a quarter of the third
    pulse = isis_pulse(table, 1.5, 5.0)
    expected = (
        0.5 * np.array([1.0, 3.0, 0.0])
        + np.array([2.0, 2.0, 4.0])
        + 0.25 * np.array([0.0, 1.0, 1.0])
    )
    assert _marginal(pulse, "birth_time") == pytest.approx(expected / expected.sum())


def test_one_energy_bin_gives_its_time_profile_and_energies_uniform_across_it(table):
    pulse = isis_pulse(table, 2.0, 4.0)  # the second bin: a line through its two edges
    assert _marginal(pulse, "birth_time") == pytest.approx([0.25, 0.25, 0.5])
    edges = pulse.coords["wavelength"].values
    # uniform in energy: the part of the bin between the energies of two wavelength edges
    energies = (speed_from_wavelength(1.0) / (SE2V * edges)) ** 2
    expected = -np.diff(energies) / 2.0
    assert _marginal(pulse, "wavelength") == pytest.approx(
        expected, rel=1e-5
    )  # the straight segments


def test_the_wavelengths_are_those_of_the_speed_mcstas_gives_the_energies(table):
    edges = isis_pulse(table, 2.0, 4.0).coords["wavelength"].values
    speeds = SE2V * np.sqrt([4.0, 2.0])  # m/s
    assert [edges[0], edges[-1]] == pytest.approx(
        [speed_from_wavelength(1.0) / s for s in speeds], rel=1e-3
    )


@pytest.mark.parametrize(
    ("e_min", "e_max", "match"),
    [(3.0, 3.0, "is empty"), (9.0, 10.0, "outside the table"), (1.0, 2.0, "no intensity")],
)
def test_a_band_mcstas_cannot_draw_from_raises(tmp_path, e_min, e_max, match):
    intensities = [[0.0, 0.0, 0.0, 0.0], *INTENSITIES[1:]]  # the first bin is empty
    path = _write_table(tmp_path / "TS2.mcstas", [1.0, 2.0, 4.0, 8.0], TIMES, intensities)
    with pytest.raises(ValueError, match=match):
        isis_pulse(read_moderator_table(path), e_min, e_max)


@pytest.mark.parametrize(
    ("face", "station", "frequency"),
    [
        (LET_TABLE, "TS2", 10.0),
        ("TS1_S04_Merlin.mcstas", "TS1", 40.0),
        ("TS1Mark8_May2017_South04_Merlin.mcstas", "TS1", 40.0),
        ("/some/folder/TS2.e5", "TS2", 10.0),
    ],
)
def test_the_frequency_is_that_of_the_target_station_of_the_table(face, station, frequency):
    source = Commodus_I3(Face=face, E0=1, E1=2)
    assert (source.target_station, source.frequency) == (station, frequency)


@pytest.mark.parametrize("face", ["moderator.mcstas", "TS1_TS2.mcstas", "TS12.mcstas"])
def test_a_table_that_names_no_one_target_station_raises(face):
    with pytest.raises(ValueError, match="no one target station"):
        _ = Commodus_I3(name="source", Face=face, E0=1, E1=2).frequency


def test_a_table_is_a_file_of_that_path(tmp_path):
    path = _write_table(tmp_path / "TS2.mcstas", [1.0, 2.0], TIMES, INTENSITIES[:1])
    assert table_path(str(path)) == path


@needs_mcstas
def test_a_table_is_else_one_of_mcstas():
    path = table_path(LET_TABLE)
    assert path.parent.name == "ISIS_tables" and path.is_file()


@needs_mcstas
def test_a_table_that_is_nowhere_raises():
    with pytest.raises(FileNotFoundError, match="nor among the ISIS tables"):
        table_path("TS2_nowhere.mcstas")


@dataclass(frozen=True)
class _NoParams:
    pass


class _Isis(Instrument):
    """An ISIS moderator, of the table ``face``, and a monitor 1 m from it."""

    params_class = _NoParams
    name = "isis"

    def __init__(self, face, params=None):
        super().__init__(params)
        self.origin = Progress_bar()
        self.source = Commodus_I3(Face=face, E0=2.0, E1=4.0, dist=1.0, xw=0.04, yh=0.09)
        self.sample_pos = Arm(at=[0, 0, 1])
        self.monitor = Monitor_nD(xwidth=0.1, yheight=0.1, at=[0, 0, 1])


@pytest.fixture
def isis(tmp_path):
    return _Isis(
        str(_write_table(tmp_path / "TS2.mcstas", [1.0, 2.0, 4.0, 8.0], TIMES, INTENSITIES))
    )


def test_tof_takes_the_isis_moderator_as_its_source(isis):
    source, after_source = beamline(isis)
    assert source is isis.source
    assert [name for name, _, _ in after_source] == ["sample_pos", "monitor"]


def test_the_tof_source_of_an_isis_moderator_is_its_pulse_at_its_frequency(isis):
    source = build_tof(isis, neutrons=10_000, seed=1, n_pulses=2).source
    assert source.frequency.to(unit="Hz").value == 10.0
    assert source.distance.value == 0.0  # where McStas emits the neutrons
    assert (source.pulses, source.neutrons) == (2, 10_000)
    # the times of the band: the intensity of the second energy bin, tof spread across the
    # widths it computes from the bin centers, which only the even steps of a real table keep
    times = source.data["pulse", 0].coords["birth_time"].to(unit="us").values
    assert 0.0 <= times.min() and times.max() <= 4.5
    wavelengths = source.data.coords["wavelength"].values
    speeds = SE2V * np.sqrt([4.0, 2.0])
    assert wavelengths.min() >= speed_from_wavelength(1.0) / speeds[0] * (1 - 1e-3)
    assert wavelengths.max() <= speed_from_wavelength(1.0) / speeds[1] * (1 + 1e-3)


def test_the_same_seed_gives_the_same_isis_source(isis):
    first, second = (build_tof(isis, neutrons=1000, seed=3).source for _ in range(2))
    assert sc.identical(first.data, second.data)


def test_the_band_of_an_isis_moderator_is_that_of_the_speeds_mcstas_gives_its_energies(isis):
    source, _ = beamline(isis)
    l_min, l_max = wavelength_band(source, isis.numeric_instr_params())
    h_over_m_n = speed_from_wavelength(1.0)
    assert l_min == pytest.approx(h_over_m_n / (SE2V * np.sqrt(4.0)), rel=1e-12)
    assert l_max == pytest.approx(h_over_m_n / (SE2V * np.sqrt(2.0)), rel=1e-12)


def test_the_acceptance_diagram_of_an_isis_moderator_needs_the_end_of_its_pulse(isis):
    with pytest.raises(ValueError, match="Commodus_I3 has no pulse length, give time_max"):
        chopper_cascade(isis)
    frames, names = chopper_cascade(isis, time_max=0.001)
    assert names == ["source"]  # no choppers
    band = frames.frames[0].subframes[0].wavelength.to(unit="angstrom").values
    assert [band.min(), band.max()] == pytest.approx(
        list(wavelength_band(isis.source, isis.numeric_instr_params()))
    )


def test_the_table_of_a_time_distance_diagram_names_the_isis_pulse_and_its_band(isis):
    table = parameters_table(
        isis, [], neutrons=1000, seed=1, n_pulses=1, visible_rays=10, blocked_rays=10
    )
    assert "ISIS pulse of target station 2, from `TS2.mcstas`, at 10 Hz" in table
    assert "4.522 to 6.395 Å" in table  # 4 and 2 meV
