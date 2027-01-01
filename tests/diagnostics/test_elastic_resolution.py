import numpy as np
import scipp as sc

from mcdgs.diagnostics.elastic_resolution import lines_table


def test_a_line_that_is_not_fitted_is_named_in_the_table():
    line = sc.array(dims=["subpulse"], values=[np.nan], variances=[np.nan])
    lines = sc.Dataset(
        dict.fromkeys(("center", "sigma", "fwhm", "reduced_chi2", "intensity"), line),
        coords={
            "incident_energy": sc.array(dims=["subpulse"], values=[0.405], unit="meV"),
            "incident_wavelength": sc.array(dims=["subpulse"], values=[14.2], unit="Å"),
        },
    )
    assert "not fitted" in lines_table(lines)
