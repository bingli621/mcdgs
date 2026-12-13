import numpy as np
import pytest

from mcdgs.diagnostics.let import powder_magnon as diagnostic
from mcdgs.diagnostics.let.sample_runs import (
    ABSORB_UNSCATTERED,
    DETECTOR,
    MONITOR,
    SAMPLE,
    detector_half_height,
)
from mcdgs.mcstas import Workspace
from mcdgs.samples.inelastic.powder import bragg_rings, magnon_band


def test_the_powder_reads_its_own_table_and_scatters_once_towards_the_banana(tmp_path):
    path = diagnostic.sqw_path(Workspace(tmp_path / "ws"))
    assert path.is_absolute() and path == (tmp_path / "ws" / "builds" / "let_powder_magnon.sqw")
    sample = diagnostic.sample(path)
    assert sample.Sqw_coh == str(path)
    assert (sample.name, sample.order, sample.p_interact) == ("sample", 1, diagnostic.P_INTERACT)
    assert sample.d_phi == pytest.approx(2 * detector_half_height())
    assert sample.split == diagnostic.SAMPLE_SPLIT
    assert sample.extend == ABSORB_UNSCATTERED  # LET has no beamstop
    assert sample.sigma_inc == diagnostic.SIGMA_INC > 0  # the incoherent line


def test_the_instrument_has_the_powder_after_the_sample_monitor_and_before_the_banana(tmp_path):
    let = diagnostic.LETPowderMagnon(sqw_file=tmp_path / "m.sqw")
    names = list(let.components)
    assert names.index(SAMPLE) < names.index(MONITOR) < names.index("sample")
    assert names.index("sample") < names.index(DETECTOR)
    assert let.sample.component_name == "Isotropic_Sqw"
    assert type(let.source).__name__ == "Polygon_Commodus_I3"


def test_the_magnon_runs_from_its_gap_to_its_top():
    low, high = magnon_band(
        np.array([0.0, np.sqrt(3) * np.pi / 4.0]),
        js=diagnostic.MAGNON_JS,
        gap=diagnostic.MAGNON_GAP,
    )
    assert low[0] == pytest.approx(diagnostic.MAGNON_GAP)
    assert high[0] == pytest.approx(diagnostic.MAGNON_GAP)
    assert high[1] == pytest.approx(diagnostic.MAGNON_TOP, abs=0.02)  # the corner of the zone


def test_the_maps_stop_past_the_band():
    assert diagnostic.ENERGY_LIMIT > diagnostic.MAGNON_TOP


def test_the_table_is_a_density_in_energy_on_both_sides_past_the_top(tmp_path):
    path = diagnostic.write_sqw(tmp_path / "m.sqw")
    lines = [line for line in path.read_text().splitlines() if not line.startswith("#")]
    q, energy = (np.array(lines[i].split(), dtype=float) for i in (0, 1))
    table = np.loadtxt(lines[2:])
    assert q[-1] == pytest.approx(diagnostic.SQW_Q_MAX)
    assert energy[1] - energy[0] == pytest.approx(diagnostic.SQW_E_STEP)
    assert energy[-1] > diagnostic.MAGNON_TOP and energy[0] == pytest.approx(-energy[-1])
    assert table.shape == (q.size, energy.size)
    loss = table[:, energy > 0]  # one magnon on the loss side, and the same on the gain side
    assert loss.sum(axis=1) * diagnostic.SQW_E_STEP == pytest.approx(1, abs=2e-3)
    elastic = table[:, energy == 0][:, 0]  # the Bragg rings, at E = 0
    assert elastic.max() > 100 * loss.max()
    tau, _ = bragg_rings(diagnostic.SQW_Q_MAX)
    near = np.abs(q[elastic > 0][:, None] - tau[None]).min(axis=1)
    assert np.all(near < q[1] - q[0])  # only at the rings, each split between its two values of |Q|
