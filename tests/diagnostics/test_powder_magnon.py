import matplotlib

matplotlib.use("Agg")

import numpy as np
import pytest
import scipp as sc

from mcdgs.diagnostics import powder_magnon as magnon
from mcdgs.diagnostics.cspec import powder_magnon as cspec
from mcdgs.diagnostics.trex import powder_magnon as trex
from mcdgs.samples import write_magnon_sqw
from mcdgs.samples.inelastic.powder import magnon_band
from mcdgs.tof import distances_from_source


def test_the_figure_has_a_panel_per_sub_pulse_with_the_band_over_it():
    n = 15
    edges = sc.linspace("energy_transfer", -10.0, 30.0, 401, unit="meV")
    q = sc.linspace("Q", 0.0, 6.0, 61, unit="1/Å")
    maps = sc.DataArray(
        sc.array(
            dims=["subpulse", "energy_transfer", "Q"],
            values=np.random.default_rng(1).random((n, 400, 60)),
        ),
        coords={
            "energy_transfer": edges,
            "Q": q,
            "incident_energy": sc.linspace("subpulse", 47.0, 11.0, n, unit="meV"),
        },
    )
    fig = magnon.plot_magnon_maps(maps, "test", js=15 / 24, gap=5.0)
    panels = [ax for ax in fig.axes if ax.get_title().split(":")[0].isdigit()]
    assert len(panels) == n
    assert all(len(ax.lines) == 4 for ax in panels)  # the two edges of the band, on both sides


def test_the_combined_map_is_drawn_beside_the_model_where_the_sub_pulses_reach():
    values = np.random.default_rng(1).random((80, 60))
    values[:, :10] = np.nan  # no sub-pulse reaches the smallest |Q|
    combined = sc.DataArray(
        sc.array(dims=["energy_transfer", "Q"], values=values, unit="1/sr/meV"),
        coords={
            "energy_transfer": sc.linspace("energy_transfer", -20.0, 20.0, 81, unit="meV"),
            "Q": sc.linspace("Q", 0.0, 6.0, 61, unit="1/Å"),
        },
    )
    reach = np.ones((2, *values.shape))
    reach[0, :, :30] = np.nan  # one sub-pulse reaches |Q| above 3 1/Å, the other above 1 1/Å
    reach[1, :, :10] = np.nan
    maps = sc.DataArray(
        sc.array(dims=["subpulse", "energy_transfer", "Q"], values=reach),
        coords={key: combined.coords[key] for key in ("energy_transfer", "Q")},
    )
    fig = magnon.plot_combined_magnon_map(
        combined, maps, "test", js=15 / 24, gap=5.0, directions=1000
    )
    measured, model = [ax for ax in fig.axes if ax.get_title()]
    assert model.get_title().startswith("Model")
    for ax in (measured, model):
        assert len(ax.lines) == 4  # the edges of the band, on both sides
        assert len(ax.collections) == 3  # the map, and the outline of each sub-pulse
    drawn = model.collections[0].get_array()
    assert drawn.mask.reshape(values.shape)[:, :10].all()  # white where the map is
    assert not drawn.mask.reshape(values.shape)[:, 10:].any()
    assert drawn.max() > 0  # the band, from 5 to 20 meV, is in it


def test_the_time_distance_diagram_runs_from_the_monitor_before_the_sample_to_the_detector(
    tmp_path,
):
    sqw = write_magnon_sqw(tmp_path / "m.sqw", q_max=2.0, q_step=0.5, directions=1000)
    for diagnostic, instrument in (
        (trex, trex.TRexPowderMagnon(trex.TRexCtrlParams(), sqw_file=sqw)),
        (cspec, cspec.CSPECPowderMagnon(cspec.CSPECCtrlParams(), sqw_file=sqw)),
    ):
        fig = magnon.plot_time_distance(
            instrument, diagnostic.TIME_DISTANCE_MONITOR, "test", neutrons=100_000
        )
        distances = {name: d for name, _, d in distances_from_source(instrument)[1]}
        low, high = fig.axes[0].get_ylim()
        assert fig.axes[0].get_title().startswith("test\n")
        assert low < distances[diagnostic.TIME_DISTANCE_MONITOR] < distances["sample_pos"] < high
        assert distances[diagnostic.TIME_DISTANCE_MONITOR] - low < 0.1 * (high - low)


def test_the_combined_map_and_the_maps_of_each_sub_pulse_must_share_their_bins():
    energy = sc.linspace("energy_transfer", -20.0, 20.0, 41, unit="meV")
    combined = sc.DataArray(
        sc.ones(dims=["energy_transfer", "Q"], shape=[40, 30]),
        coords={"energy_transfer": energy, "Q": sc.linspace("Q", 0.0, 6.0, 31, unit="1/Å")},
    )
    maps = sc.DataArray(
        sc.ones(dims=["subpulse", "energy_transfer", "Q"], shape=[1, 40, 30]),
        coords={"energy_transfer": energy, "Q": sc.linspace("Q", 0.0, 3.0, 31, unit="1/Å")},
    )
    with pytest.raises(ValueError, match="bins of Q"):
        magnon.plot_combined_magnon_map(combined, maps, "test", js=15 / 24, gap=5.0)


def test_the_maps_can_be_log_and_the_model_holds_the_elastic_part():
    values = np.random.default_rng(1).random((80, 60))
    values[:5] = 0.0  # empty bins: white on a log scale
    combined = sc.DataArray(
        sc.array(dims=["energy_transfer", "Q"], values=values, unit="1/sr/meV"),
        coords={
            "energy_transfer": sc.linspace("energy_transfer", -20.0, 20.0, 81, unit="meV"),
            "Q": sc.linspace("Q", 0.0, 6.0, 61, unit="1/Å"),
        },
    )
    maps = sc.DataArray(
        sc.array(dims=["subpulse", "energy_transfer", "Q"], values=values[None]),
        coords={
            **{key: combined.coords[key] for key in ("energy_transfer", "Q")},
            "incident_energy": sc.array(dims=["subpulse"], values=[30.0], unit="meV"),
        },
    )
    fig = magnon.plot_magnon_maps(maps, "test", js=15 / 24, gap=5.0, log=True)
    (panel,) = [ax for ax in fig.axes if ax.get_title().startswith("0:")]
    assert panel.collections[0].norm.__class__.__name__ == "LogNorm"
    assert panel.collections[0].get_array().mask[:5].all()  # the empty bins
    fig = magnon.plot_combined_magnon_map(
        combined, maps, "test", js=15 / 24, gap=5.0, directions=1000, rings=True, incoherent=0.2
    )
    _, model = [ax for ax in fig.axes if ax.get_title()]
    assert model.collections[0].norm.__class__.__name__ == "Normalize"  # linear by default
    drawn = model.collections[0].get_array().reshape(values.shape)
    at_zero = drawn[39:41].filled(0).mean()  # the two bins either side of E = 0
    assert at_zero > 10 * drawn[45:60].filled(0).mean()  # the elastic part, above the magnon


def test_the_measures_find_the_frame_overlap_put_into_a_map():
    energy = sc.linspace("energy_transfer", -13.0, 13.0, 261, unit="meV")
    q = sc.linspace("Q", 0.0, 4.0, 81, unit="1/Å")
    e = sc.midpoints(energy).values[:, None]
    low, high = magnon_band(sc.midpoints(q).values, js=7 / 24, gap=1.0)
    clean = np.where((np.abs(e) >= low) & (np.abs(e) <= high), 1.0, 0.0)
    clean[np.abs(e[:, 0]) < 0.2] = 50.0  # the elastic line, which no measure sees
    clean[e[:, 0] > 5.0] = np.nan  # the top of the window, inside the band
    overlap = clean + 0.02
    overlap[(e[:, 0] > 4.8) & (e[:, 0] < 5.0)] *= 10.0
    maps = sc.DataArray(
        sc.array(dims=["subpulse", "energy_transfer", "Q"], values=np.stack([clean, overlap])),
        coords={
            "energy_transfer": energy,
            "Q": q,
            "incident_energy": sc.array(dims=["subpulse"], values=[6.0, 6.0], unit="meV"),
        },
    )
    measures = magnon.measure_magnon(maps, js=7 / 24, gap=1.0)
    assert measures["gain_over_loss"].values == pytest.approx([1.0, 1.0])  # without the stripe
    assert measures["between"].values[0] == 0.0
    assert measures["between"].values[1] == pytest.approx(0.02, rel=0.1)
    assert measures["stripe"].values[0] == pytest.approx(1.0, rel=0.1)
    assert measures["stripe"].values[1] == pytest.approx(10.0, rel=0.1)
    rows = magnon.measures_table(measures).splitlines()
    assert len(rows) == 4  # the header, its rule and the two sub-pulses
    assert "< 0.1 %" in rows[2]
