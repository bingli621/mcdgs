import numpy as np
import pytest
import scipp as sc

from mcdgs.core import rotation
from mcdgs.diagnostics.trex import powder_magnon_middle
from mcdgs.diagnostics.trex import single_crystal_magnon as diagnostic
from mcdgs.diagnostics.trex.solid_angles import detector_window
from mcdgs.reduction.binning import bin_edges
from mcdgs.samples import crystal_magnon


def test_the_crystal_turns_by_omega_on_the_instrument_of_the_scan():
    trex = diagnostic.define_instrument()
    assert trex.sample.component_name == "SpinWave_BCO"
    assert trex.sample.split == diagnostic.SAMPLE_SPLIT
    assert list(trex.sample.rotated) == [0, "omega", 0]
    assert "omega" in {param.name for param in trex.instr_params}
    assert trex.params.lambda0 == 2.0


def test_the_scan_starts_from_the_beam_of_the_same_instrument_settings():
    assert diagnostic.BEAM_RUN == powder_magnon_middle.run_names("FF")[0]
    beam = powder_magnon_middle.define_instrument(diagnostic.BEAM_MODE)
    assert diagnostic.define_instrument().params == beam.params


def test_the_scan_runs_from_30_to_90_degrees():
    assert (diagnostic.OMEGAS[0], diagnostic.OMEGAS[-1]) == (30.0, 90.0)


@pytest.mark.parametrize("omega", [30.0, 60.0, 90.0])
def test_the_window_covers_the_detector_at_every_angle_of_the_scan(omega):
    window = diagnostic.scan_window()
    lab = detector_window()
    # the window's direction in the lab, with the crystal at omega
    target = rotation(0.0, omega, 0.0).T @ [window["target_x"], 0.0, window["target_z"]]
    off = np.degrees(
        np.arctan2(target[0], target[2]) - np.arctan2(lab["target_x"], lab["target_z"])
    )
    assert window["focus_aw"] / 2 >= lab["focus_aw"] / 2 + abs(off) - 1e-9
    assert window["focus_ah"] == lab["focus_ah"]


def test_the_plane_sums_whole_steps_of_its_coverage():
    low, high = diagnostic.PLANE_ENERGY
    steps = (high - low) / diagnostic.PLANE_ENERGY_STEP
    assert steps == pytest.approx(round(steps)) and steps >= 1


def test_the_pooled_sub_pulses_weigh_each_by_its_flux_times_its_coverage():
    counts = np.array([[2.0, 1.0, 0.0], [6.0, 0.0, 0.0]])
    coverage = np.array([[1.0, 1.0, 0.0], [2.0, 0.0, 0.0]])
    each, pooled = diagnostic._normalize(counts, coverage, np.array([1.0, 3.0]))
    assert np.allclose(each[:, :2], [[2.0, 1.0], [3.0, np.nan]], equal_nan=True)
    assert np.isnan(each[:, 2]).all()  # no coverage: NaN, not 0
    # (1·2 + 3·6) / (1·1 + 3·2), then a bin only the first reaches, then none
    assert np.allclose(pooled, [20 / 7, 1.0, np.nan], equal_nan=True)


def test_the_model_cut_holds_the_weight_of_the_magnon_once_in_each_bin_of_qx():
    sample = crystal_magnon()
    energy = bin_edges("energy_transfer", 0.0, 20.0, 0.25, unit="meV")
    qx = bin_edges("Qx", -2.0, -1.0, 0.05, unit="1/Å")
    cut = diagnostic.model_cut(sample, energy, qx, points=(4, 3))
    # summed over E, times the width of a bin, each bin of Qx holds the mean weight of its points
    held = (cut.values * 0.25).sum(axis=0)
    xs = diagnostic._points(qx.values, 4).reshape(-1, 4)
    slab = diagnostic._points(np.array([-0.1, 0.1]), 3)
    means = []
    for row in xs:
        gx, gy, gz = np.meshgrid(row, slab, slab, indexing="ij")
        means.append(sample.intensity(np.stack([gx, gy, gz], axis=-1)).mean())
    assert held == pytest.approx(means)
    centers = sc.midpoints(qx).values
    assert np.argmax(held) == np.argmin(np.abs(centers + np.pi / 2))  # (-1 0 0)


def test_the_model_plane_is_the_band_of_energies_of_the_magnon():
    sample = crystal_magnon()
    edges = bin_edges("Q", -2.0, 2.0, 0.1, unit="1/Å")
    plane = diagnostic.model_plane(
        sample,
        sc.array(dims=["energy_transfer"], values=[9.0, 11.0], unit="meV"),
        edges.rename_dims(Q="Qz").copy(),
        edges.rename_dims(Q="Qx").copy(),
        points=(2, 2),
    )
    centers = sc.midpoints(edges).values
    gx, gz = np.meshgrid(centers, centers)
    energies = sample.dispersion(np.stack([gx, 0 * gx, gz], axis=-1))
    lit = plane.values > 0
    # every bin the model lights is near the band, and the bins far from it are dark
    assert lit.any()
    assert np.all(np.abs(energies[lit] - 10.0) < 3.0)
    assert not lit[np.abs(energies - 10.0) > 5.0].any()


def test_the_model_is_scaled_to_the_data_over_the_bins_the_data_covers():
    data = sc.DataArray(sc.array(dims=["Qx"], values=[2.0, 4.0, np.nan]))
    model = sc.DataArray(sc.array(dims=["Qx"], values=[1.0, 2.0, 100.0]))
    scaled, factor = diagnostic._scaled_to(model, data)
    assert factor == pytest.approx(2.0)
    assert np.allclose(scaled, [2.0, 4.0, np.nan], equal_nan=True)
