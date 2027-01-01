import numpy as np
import pytest
import scipp as sc

from mcdgs.reduction.elastic_lines import FWHM_PER_SIGMA, fit_elastic_lines, gaussian


def _gaussian_spectra(step: float, fwhm: float = 0.2) -> sc.DataArray:
    """One sub-pulse at Ei = 10 meV with a Gaussian elastic line of ``fwhm``, on bins of ``step``."""
    edges = np.arange(-2.0, 2.0 + step / 2, step)
    centers = (edges[:-1] + edges[1:]) / 2
    values = gaussian(centers, 1.0, 0.0, fwhm / FWHM_PER_SIGMA)[np.newaxis, :]
    return sc.DataArray(
        sc.array(
            dims=["subpulse", "energy_transfer"],
            values=values,
            variances=(0.01 * values + 1e-6) ** 2,
            unit="1/(sr*meV)",
        ),
        coords={
            "energy_transfer": sc.array(dims=["energy_transfer"], values=edges, unit="meV"),
            "incident_energy": sc.array(dims=["subpulse"], values=[10.0], unit="meV"),
            "incident_wavelength": sc.array(dims=["subpulse"], values=[2.86], unit="Å"),
        },
    )


def test_a_line_on_fine_bins_is_fitted_to_its_width():
    lines = fit_elastic_lines(_gaussian_spectra(step=0.01))
    assert lines["fwhm"].values[0] == pytest.approx(0.2, rel=0.01)
    assert lines["center"].values[0] == pytest.approx(10.0, abs=0.001)  # Ef = Ei at E = 0


def test_a_line_too_noisy_for_a_gaussian_is_not_fitted_but_named():
    # sub-pulse 0 of CSPEC at 15 Å from 1e8 rays: six bins of scatter, no peak
    spectra = _gaussian_spectra(step=0.0005)
    transfer = sc.midpoints(spectra.coords["energy_transfer"]).values
    values = np.zeros(transfer.size)
    errors = np.zeros(transfer.size)
    noise = transfer.size // 2 - 4 + np.arange(6)
    values[noise] = [9.205, 13.065, 4.708, 13.748, 3.877, 5.166]
    errors[noise] = [3.384, 3.779, 1.978, 3.798, 1.863, 2.461]
    spectra.values = values[np.newaxis, :]
    spectra.variances = errors[np.newaxis, :] ** 2
    spectra.coords["incident_energy"].values = [0.405]
    with pytest.warns(UserWarning, match="sub-pulse 0, at Ei = 0.405 meV, is too noisy"):
        lines = fit_elastic_lines(spectra)
    assert np.isnan(lines["fwhm"].values[0]) and np.isnan(lines["reduced_chi2"].values[0])


def test_a_line_within_one_bin_says_to_bin_finer():
    with pytest.raises(ValueError, match="bin the energy transfer finer than 0.5 meV"):
        fit_elastic_lines(_gaussian_spectra(step=0.5))
