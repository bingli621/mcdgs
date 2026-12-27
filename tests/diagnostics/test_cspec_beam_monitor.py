import numpy as np
import pytest
import scipp as sc

from mcdgs.diagnostics.cspec.beam_monitor import intensity_near


def _map() -> sc.DataArray:
    """Two time bins and four wavelength bins, 0.1 Å wide, from 2.8 Å."""
    return sc.DataArray(
        sc.array(dims=["toa", "wavelength"], values=np.arange(8.0).reshape(2, 4), unit="1/s"),
        coords={"wavelength": sc.linspace("wavelength", 2.8, 3.2, 5, unit="Å")},
    )


def test_intensity_near_sums_the_bins_whose_centers_are_near():
    # centers 2.85, 2.95, 3.05, 3.15: within 0.05 Å of 3 Å are the second and the third
    assert intensity_near(_map(), 3.0) == pytest.approx(1 + 2 + 5 + 6)


def test_intensity_near_raises_outside_the_map():
    with pytest.raises(ValueError, match="no wavelength bin"):
        intensity_near(_map(), 5.0)
