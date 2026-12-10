from pathlib import Path

import numpy as np
import pytest
import scipp as sc

from mcdgs.diagnostics.powder_intensities import (
    Reflections,
    SampleBeam,
    attenuation,
    cylinder_crossing,
    expected_line_intensities,
    integrated_intensities,
    line_groups,
    read_reflections,
)

RADIUS, HEIGHT = 0.01, 0.01  # m


def reflections(f2: float = 1.0, sigma_abs: float = 0.0, sigma_inc: float = 0.0) -> Reflections:
    return Reflections(
        hkl=np.array([[1, 0, 0], [1, 1, 0]]),
        multiplicity=np.array([6.0, 12.0]),
        d=np.array([3.0, 2.0]),
        f2=np.array([f2, f2]),
        cell_volume=100.0,
        sigma_abs=sigma_abs,
        sigma_inc=sigma_inc,
    )


def pulses(intensity: float, wavelength: float) -> sc.DataArray:
    return sc.DataArray(
        sc.array(dims=["subpulse"], values=[intensity], unit="1/s"),
        coords={
            "incident_wavelength": sc.array(dims=["subpulse"], values=[wavelength], unit="Å"),
            "incident_energy": sc.array(dims=["subpulse"], values=[1.0], unit="meV"),
        },
    )


def test_a_line_through_the_axis_crosses_the_diameter():
    start = np.array([[0.0, 0.0, -1.0]])
    enter, leave = cylinder_crossing(start, np.array([[0.0, 0.0, 1.0]]), RADIUS, HEIGHT)
    assert leave - enter == pytest.approx([2 * RADIUS])
    assert enter == pytest.approx([1.0 - RADIUS])


def test_a_line_above_the_cylinder_misses_it():
    start = np.array([[0.0, HEIGHT, -1.0]])
    enter, leave = cylinder_crossing(start, np.array([[0.0, 0.0, 1.0]]), RADIUS, HEIGHT)
    assert leave < enter


def test_a_line_from_the_center_upward_leaves_through_the_top():
    _, leave = cylinder_crossing(np.zeros((1, 3)), np.array([[0.0, 1.0, 0.0]]), RADIUS, HEIGHT)
    assert leave == pytest.approx([HEIGHT / 2])


def test_reflections_closer_than_two_windows_are_one_line():
    groups = line_groups(np.array([2.0, 1.0, 1.1, 3.0]), half_width=0.08)
    assert [list(g) for g in groups] == [[1, 2], [0], [3]]


def test_the_attenuation_of_absorption_goes_as_the_wavelength():
    powder = reflections(f2=0.0, sigma_abs=1.0)
    mu = attenuation(powder, np.array([1.0, 2.0]))
    assert mu[1] == pytest.approx(2 * mu[0])


def test_without_attenuation_a_line_is_its_strength_times_the_path():
    powder = reflections(f2=1e-9)  # too weak to attenuate
    n = 1000
    beam = SampleBeam(
        entry=np.column_stack([np.zeros(n), np.zeros(n), np.full(n, -RADIUS)]),
        direction=np.tile([0.0, 0.0, 1.0], (n, 1)),
        path=np.full(n, 2 * RADIUS),
        weight=np.full(n, 2.0),
        wavelength=np.full(n, 3.0),
        subpulse=np.zeros(n, dtype=int),
    )
    expected = expected_line_intensities(
        powder, beam, pulses(intensity=4.0 * n, wavelength=3.0), RADIUS, HEIGHT, d_phi=30
    )
    # half of the neutrons cross the sample, each along 2 R, Å from m
    path = 0.5 * 2 * RADIUS * 1e10
    q = powder.q
    line = 2 * np.pi**2 * powder.multiplicity * powder.f2 * 1e-8 / (100.0**2 * q**2) * path
    assert expected.values[0] == pytest.approx(line, rel=1e-6)
    assert expected.unit == sc.Unit("1/(Å*sr)")


def test_a_line_on_a_flat_background_integrates_to_its_area():
    powder = reflections()
    edges = np.arange(0.0, 4.0 + 1e-9, 0.01)
    centers = 0.5 * (edges[1:] + edges[:-1])
    area, width, background = 1e-3, 0.015, 1e-5
    peaks = sum(
        area / (width * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((centers - q) / width) ** 2)
        for q in powder.q
    )
    values = (background + peaks)[np.newaxis, :]
    patterns = sc.DataArray(
        sc.array(dims=["subpulse", "Q"], values=values, variances=values * 1e-6, unit="1/sr"),
        coords={"Q": sc.array(dims=["Q"], values=edges, unit="1/Å")},
    )
    for name, coord in pulses(1.0, 3.0).coords.items():
        patterns.coords[name] = coord
    expected = sc.DataArray(
        sc.array(dims=["subpulse", "reflection"], values=[[area, area]], unit="1/(Å*sr)")
    )
    lines = integrated_intensities(patterns, powder, expected)
    assert lines.values[0] == pytest.approx([area, area], rel=1e-3)
    assert list(lines.coords["hkl"].values) == ["(1 0 0)", "(1 1 0)"]


def test_a_laz_file_gives_its_reflections_and_cross_sections(tmp_path: Path):
    laz = tmp_path / "powder.laz"
    laz.write_text(
        "# Vc              254.52423 volume of unit cell in [A^3]\n"
        "# sigma_abs         2.77542 absorption\n"
        "# sigma_inc         0.11323 incoherent\n"
        "# H   K   L     Mult    dspc                   |Fc|^2\n"
        "   0    1    2     6       3.47871      0.50414677E+01\n"
        "   1    0    4     6       2.55010      0.57669010E+01\n"
    )
    powder = read_reflections(laz)
    assert powder.cell_volume == pytest.approx(254.52423)
    assert powder.sigma_abs == pytest.approx(2.77542)
    assert powder.sigma_inc == pytest.approx(0.11323)
    assert powder.hkl.tolist() == [[0, 1, 2], [1, 0, 4]]
    assert powder.f2 == pytest.approx([5.0414677, 5.7669010])
