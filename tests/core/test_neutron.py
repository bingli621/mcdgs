import numpy as np
import pytest
from scipy.constants import electron_volt, m_n

from mcdgs.core import (
    energy_from_wavelength,
    speed_from_energy,
    speed_from_wavelength,
    time_range_from_band,
    wavelength_from_energy,
)


def test_a_neutron_of_1_angstrom_flies_at_3956_m_per_s_with_81_8_mev():
    assert speed_from_wavelength(1.0) == pytest.approx(3956.034, abs=1e-3)
    assert energy_from_wavelength(1.0) == pytest.approx(81.8042, abs=1e-4)


def test_speed_energy_and_wavelength_are_those_of_one_neutron():
    wavelengths = np.array([0.1, 2.0, 20.0])
    energies = energy_from_wavelength(wavelengths)
    speeds = speed_from_wavelength(wavelengths)
    assert energies == pytest.approx(m_n * speeds**2 / 2 / electron_volt * 1e3, rel=1e-12)
    assert speed_from_energy(energies) == pytest.approx(speeds, rel=1e-12)
    assert wavelength_from_energy(energies) == pytest.approx(wavelengths, rel=1e-12)


def test_the_time_range_of_a_band_runs_from_the_fastest_to_the_slowest_leaving_at_the_end():
    # 1 Å flies 3956.034 m/s and 2 Å half that, over 3956.034 m: 1 s and 2 s, plus 0.5 s
    assert time_range_from_band(3956.034006119441, (1.0, 2.0), 0.5) == pytest.approx((1.0, 2.5))
