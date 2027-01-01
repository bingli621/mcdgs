import numpy as np
import pytest
import scipp as sc

from mcdgs.reduction.q_e_maps import combined_q_e_map, q_e_maps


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
