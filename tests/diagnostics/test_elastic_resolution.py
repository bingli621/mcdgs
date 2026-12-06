import numpy as np
import pytest
import scipp as sc

from mcdgs.diagnostics.elastic_resolution import (
    FWHM_PER_SIGMA,
    combined_q_e_map,
    fit_elastic_lines,
    gaussian,
    lines_table,
    q_e_maps,
    scattered_fractions,
)


def test_each_neutron_is_its_fraction_of_the_beam_divided_by_kf_over_ki():
    events = sc.DataArray(
        sc.array(dims=["event"], values=[2.0, 2.0, 2.0], unit="1/sr"),
        coords={
            "subpulse": sc.array(dims=["event"], values=[0, 1, 1]),
            "energy_transfer": sc.array(dims=["event"], values=[0.0, 7.5, -30.0], unit="meV"),
            "solid_angle": sc.array(dims=["event"], values=[0.5, 0.5, 0.5], unit="sr"),
        },
    )
    pulses = sc.DataArray(
        sc.ones(dims=["subpulse"], shape=[2]),
        coords={"incident_energy": sc.array(dims=["subpulse"], values=[5.0, 10.0], unit="meV")},
    )
    fractions = scattered_fractions(events, pulses)
    assert fractions.unit == sc.units.one
    # elastic: as it is; kf/ki = 1/2 on the loss side, 2 on the gain side, with the Ei of 10 meV
    assert fractions.values == pytest.approx(np.array([1.0, 2.0, 0.5]))


def _one_pixel_run() -> tuple[sc.DataArray, sc.DataArray, sc.Variable, sc.Variable]:
    events = sc.DataArray(
        sc.array(dims=["event"], values=[1.0], unit="1/sr"),
        coords={
            "subpulse": sc.array(dims=["event"], values=[0]),
            "energy_transfer": sc.array(dims=["event"], values=[0.0], unit="meV"),
            "Q": sc.array(dims=["event"], values=[1.0], unit="1/Å"),
            "solid_angle": sc.array(dims=["event"], values=[0.1], unit="sr"),
        },
    )
    pulses = sc.DataArray(
        sc.ones(dims=["subpulse"], shape=[1]),
        coords={
            "incident_energy": sc.array(dims=["subpulse"], values=[20.0], unit="meV"),
            "incident_wavelength": sc.array(dims=["subpulse"], values=[2.02], unit="Å"),
        },
    )
    two_theta = sc.array(dims=["pixel"], values=[90.0], unit="deg")
    solid_angle = sc.array(dims=["pixel"], values=[0.1], unit="sr")
    return events, pulses, two_theta, solid_angle


def test_the_maps_span_the_limits_when_given_and_the_reach_of_the_highest_ei_when_not():
    events, pulses, two_theta, solid_angle = _one_pixel_run()
    reach = q_e_maps(events, pulses, two_theta, solid_angle, energy_step=0.5, q_step=0.5)
    assert reach.coords["energy_transfer"].values[-1] > 3.0
    assert reach.coords["Q"].values[-1] > 3.0
    limited = q_e_maps(
        events,
        pulses,
        two_theta,
        solid_angle,
        energy_step=0.5,
        q_step=0.5,
        energy_limit=3.0,
        q_limit=2.0,
    )
    energy, q = limited.coords["energy_transfer"].values, limited.coords["Q"].values
    assert (energy[0], energy[-1]) == pytest.approx((-3.0, 3.0))
    assert (q[0], q[-1]) == pytest.approx((0.0, 2.0))
    assert limited.sizes == {"subpulse": 1, "energy_transfer": 12, "Q": 4}


def _two_pulses_of_one_ei(
    fluxes: tuple[float, float], values: tuple[float, float]
) -> tuple[sc.DataArray, sc.DataArray, sc.Variable, sc.Variable]:
    """Two sub-pulses of the same Ei, each with one neutron in the same bin, per its own flux."""
    events, _, two_theta, solid_angle = _one_pixel_run()
    events = sc.concat([events, events], "event")
    events.coords["subpulse"] = sc.array(dims=["event"], values=[0, 1])
    events.data = sc.array(dims=["event"], values=list(values), unit="1/sr")
    pulses = sc.DataArray(
        sc.array(dims=["subpulse"], values=list(fluxes)),
        coords={
            "incident_energy": sc.array(dims=["subpulse"], values=[20.0, 20.0], unit="meV"),
            "incident_wavelength": sc.array(dims=["subpulse"], values=[2.02, 2.02], unit="Å"),
        },
    )
    return events, pulses, two_theta, solid_angle


def test_the_combined_map_of_one_subpulse_is_its_map():
    events, pulses, two_theta, solid_angle = _one_pixel_run()
    pulses.values = np.array([3.0])  # its flux cancels
    bins = {"energy_step": 0.5, "q_step": 0.5}
    single = q_e_maps(events, pulses, two_theta, solid_angle, **bins)["subpulse", 0]
    combined = combined_q_e_map(events, pulses, two_theta, solid_angle, **bins)
    assert combined.unit == single.unit
    assert sc.identical(combined.coords["Q"], single.coords["Q"])
    assert np.array_equal(np.isnan(combined.values), np.isnan(single.values))
    assert combined.values == pytest.approx(single.values, nan_ok=True)


def test_the_combined_map_pools_the_neutrons_and_does_not_add_the_maps():
    # in a bin both reach as fully, the maps hold 1 and 2; pooled, each weighs by its flux, 1 and 3
    events, pulses, two_theta, solid_angle = _two_pulses_of_one_ei((1.0, 3.0), (1.0, 2.0))
    bins = {"energy_step": 0.5, "q_step": 0.5}
    maps = q_e_maps(events, pulses, two_theta, solid_angle, **bins)
    combined = combined_q_e_map(events, pulses, two_theta, solid_angle, **bins)
    first = maps["subpulse", 0].values
    hit = np.nanargmax(first)  # the bin of the neutrons
    assert maps["subpulse", 1].values.flat[hit] == pytest.approx(2 * first.flat[hit])
    assert combined.values.flat[hit] == pytest.approx((1 * 1 + 3 * 2) / (1 + 3) * first.flat[hit])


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
    assert "not fitted" in lines_table(lines)


def test_a_line_within_one_bin_says_to_bin_finer():
    with pytest.raises(ValueError, match="bin the energy transfer finer than 0.5 meV"):
        fit_elastic_lines(_gaussian_spectra(step=0.5))
