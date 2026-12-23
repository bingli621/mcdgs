import numpy as np
import pytest

from mcdgs.core.components import (
    SpinWave_BCO,
)
from mcdgs.core.components.samples.crystal import CIF_DIR
from mcdgs.samples import (
    al2o3,
    aluminum,
    crystal_magnon,
    la2ni7,
    lead,
    powder_magnon,
    vanadium,
    write_magnon_sqw,
)
from mcdgs.samples.inelastic.powder import (
    MAGNON_JS,
    bragg_rings,
    magnon_band,
    magnon_energies,
    powder_elastic_map,
    sphere_directions,
)
from mcdgs.tof.sample import read_blocks

MAGNON_FM = {  # a ferromagnet of couplings along a, as SpinWave_BCO requires
    "radius": 0.005, "yheight": 0.01, "a1": 4.0, "a2": 4.0, "a3": 4.0, "j": 0.0,
    "ja": -0.5, "jb": 0.0, "jc": 0.0, "S": 1.0, "D": 0.0, "B": 0.0, "FM": 1, "T": 10.0,
    "e_steps_low": 50, "e_steps_high": 50,
}  # fmt: skip


def test_la2ni7_orientation():
    s = la2ni7()
    a, b, c = (np.array(v) for v in (s.astar, s.bstar, s.cstar))
    # (001) along +z, the beam
    assert c[:2] == pytest.approx(0, abs=1e-9) and c[2] > 0
    # (1.357, 1, 0) in the horizontal plane (y = 0), toward +x
    q = 1.357 * a + b
    assert q[1] == pytest.approx(0, abs=1e-9) and q[0] > 0
    # right-handed lattice
    assert np.dot(np.cross(a, b), c) > 0


def test_the_mcstas_parameters_give_the_cif_as_a_full_path():
    assert la2ni7().mcstas_parameters()["reflections"] == str(CIF_DIR / "elastic/La2Ni7.cif")
    assert aluminum().mcstas_parameters()["reflections"] == "Al.lau"  # McStas's own


def test_the_mcstas_parameters_give_the_reciprocal_vectors_in_the_lab_frame():
    crystal = aluminum()
    parameters = crystal.mcstas_parameters()
    assert parameters["recip_cell"] == 1
    for axis, vector in zip("abc", (crystal.astar, crystal.bstar, crystal.cstar)):
        assert [parameters[f"{axis}{x}"] for x in "xyz"] == vector
    assert parameters["cz"] == pytest.approx(2 * np.pi / 4.0495)


def test_the_reciprocal_vectors_follow_a_change_of_the_crystal():
    crystal = aluminum()
    before = crystal.astar
    crystal.along_beam, crystal.in_plane = [1, 0, 0], [0, 1, 0]
    assert crystal.astar != before
    assert crystal.astar == pytest.approx([0, 0, 2 * np.pi / 4.0495])  # a* now along the beam


def test_the_magnon_crystal_is_an_antiferromagnet_gapped_at_its_zone_centers():
    sample = crystal_magnon()
    assert sample.FM == 0
    a = sample.a1
    q = np.array([[0, 0, 0], [np.pi / a, 0, 0], [2 * np.pi / a, 0, 0], [np.pi / a, np.pi / a, 0]])
    gap, top, center, other = sample.dispersion(q)
    assert gap == center == pytest.approx(2.4576, abs=1e-4)  # sqrt(15.2² - 15²)
    assert top == pytest.approx(15.2)  # 8 j S - 2 D (S - 1/2)
    assert other == pytest.approx(top)  # J(q) = 0 on the whole face of the zone


def test_the_magnon_has_its_gap_at_the_zone_center_and_its_top_at_the_corner():
    assert MAGNON_JS == pytest.approx(15 / 24)
    assert magnon_energies(np.zeros(3)) == pytest.approx(5.0)
    assert magnon_energies(np.full(3, np.pi / 4.0)) == pytest.approx(20.0)
    # along [100], the zone boundary is at 2 J S * 4 above the gap
    assert magnon_energies(np.array([np.pi / 4.0, 0, 0])) == pytest.approx(5 + 8 * MAGNON_JS)
    # at a zone center away from the origin, the gap again
    assert magnon_energies(np.array([2 * np.pi / 4.0, 0, 0])) == pytest.approx(5.0)


def test_the_band_of_the_powder_lies_between_the_gap_and_the_top():
    q = np.linspace(0, 6, 61)
    low, high = magnon_band(q, directions=sphere_directions(2000))
    assert np.all((5.0 - 1e-9 <= low) & (low <= high) & (high <= 20.0 + 1e-9))
    assert low[0] == high[0] == pytest.approx(5.0)  # one wavevector at Q = 0
    # small |Q|: nearly isotropic, a narrow band, c |Q|² on the gap
    assert high[1] - low[1] < 0.05
    assert low[1] == pytest.approx(5 + 2 * MAGNON_JS * (0.1 * 4.0) ** 2, rel=0.01)


def test_the_magnon_table_is_a_density_in_energy_at_each_q(tmp_path):
    path = write_magnon_sqw(tmp_path / "sub" / "m.sqw", q_max=2.0, q_step=0.5, directions=4000)
    lines = path.read_text().splitlines()
    assert lines[0].startswith("#") and "# classical 0" in lines
    blocks, block = [], []
    for line in lines:
        if line.startswith("#"):
            if block:
                blocks.append(block)
            block = []
        else:
            block.append(np.array(line.split(), dtype=float))
    blocks.append(block)
    (q,), (energy,), table = blocks
    table = np.array(table)
    assert q.tolist() == [0.0, 0.5, 1.0, 1.5, 2.0]
    assert np.allclose(np.diff(energy), 0.02, atol=1e-4)  # evenly spaced
    assert energy[-1] > 20.0  # past the top of the band
    assert energy[0] == pytest.approx(-energy[-1]) and 0.0 in energy  # as far below 0 as above
    assert np.array_equal(table, table[:, ::-1])  # created and annihilated alike: no Bose factor
    assert table.shape == (q.size, energy.size)
    assert table[:, energy >= 0].sum(axis=1) * 0.02 == pytest.approx(1, abs=2e-3)  # one magnon
    assert abs(energy[np.argmax(table[0])]) == pytest.approx(5.0, abs=0.02)  # the gap at Q = 0


def test_the_antiferromagnet_scatters_most_at_its_magnetic_zone_centers():
    sample = crystal_magnon()
    a = sample.a1
    magnetic, nuclear = sample.intensity([[2 * np.pi / a, 0, 0], [4 * np.pi / a, 0, 0]])
    assert magnetic > 100 * nuclear  # the coherence factor: (J(0) - J(q)) / energy
    # the spins along z: a Q along them halves nothing, across them it doubles the weight
    along_x, along_z = sample.intensity([[np.pi / a, 0, 0], [0, 0, np.pi / a]])
    assert along_z == pytest.approx(2 * along_x)


def test_the_ferromagnet_weighs_every_q_alike_but_the_polarization_and_the_bose_factor():
    sample = SpinWave_BCO(**MAGNON_FM)
    q = np.array([[0.3, 0.0, 0.0], [0.6, 0.0, 0.0]])
    energies = sample.dispersion(q)
    bose = 1 + 1 / np.expm1(energies / (sample.T / 11.605))
    assert sample.intensity(q) == pytest.approx(2 * sample.S * bose)


def test_the_bragg_rings_are_the_lengths_of_the_cubic_lattice_with_their_multiplicities():
    tau, weight = bragg_rings(6.0)
    n = (tau * 4.0 / (2 * np.pi)) ** 2
    assert n.round(9).tolist() == [1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 12, 13, 14]  # never 7
    multiplicity = weight * 2 * 4.0 * n  # weight = m / (2 a n)
    assert multiplicity[:5].round(9).tolist() == [6, 12, 8, 6, 24]
    # spread over |Q|, the rings average to S = 1, as one atom scatters: here from 20 to 40 1/Å
    tau, weight = bragg_rings(40.0)
    assert weight[tau > 20.0].sum() / 20.0 == pytest.approx(1.0, rel=0.01)


def test_the_rings_in_the_table_are_elastic_and_keep_their_weight_and_their_q(tmp_path):
    plain = write_magnon_sqw(tmp_path / "plain.sqw", q_max=4.0, directions=1000)
    ringed = write_magnon_sqw(tmp_path / "rings.sqw", q_max=4.0, directions=1000, rings=True)
    q, energy, table = read_blocks(ringed)
    table = table.reshape(q.size, energy.size)
    elastic = table - read_blocks(plain)[2].reshape(q.size, energy.size)
    zero = energy == 0.0
    assert np.all(elastic[:, ~zero] == 0)  # only at E = 0: the magnon is unchanged
    in_q = elastic[:, zero][:, 0] * 0.02  # integrated over E
    tau, weight = bragg_rings(4.0)
    assert in_q.sum() * 0.02 == pytest.approx(weight.sum(), rel=1e-4)
    first = q < 1.9  # the (100) ring alone
    assert (q[first] * in_q[first]).sum() / in_q[first].sum() == pytest.approx(tau[0], abs=1e-4)
    assert "Bragg rings" in ringed.read_text().splitlines()[0]


def test_the_elastic_model_puts_the_rings_and_the_line_at_e_zero():
    q_edges = np.arange(0.0, 3.05, 0.1)
    energy_edges = np.arange(-2.0, 2.25, 0.25)  # 0 is an edge: half on each side
    model = powder_elastic_map(q_edges, energy_edges, incoherent=0.2)
    assert np.all(model[energy_edges[:-1] < -0.25] == 0)
    assert np.all(model[energy_edges[:-1] > 0.0] == 0)
    below, above = model[energy_edges[:-1] == -0.25][0], model[energy_edges[:-1] == 0.0][0]
    assert np.array_equal(below, above)
    total = (below + above) * 0.25  # over E
    _, weight = bragg_rings(3.0)
    assert (total - 0.2).sum() * 0.1 == pytest.approx(weight.sum())
    assert total[0] == pytest.approx(0.2)  # the line alone, below the first ring
    # a bin of E around 0 holds all of it
    centered = powder_elastic_map(q_edges, np.array([-0.5, 0.5]), rings=False, incoherent=1.0)
    assert centered == pytest.approx(np.ones((1, 30)))


@pytest.mark.parametrize("make", [aluminum, la2ni7, lead, vanadium, al2o3, crystal_magnon])
def test_a_ready_made_sample_is_placed_like_any_component_and_takes_other_values(make):
    sample = make(name="sample", at=[0, 0, 0.1], rotated=[0, "omega", 0], relative="arm")
    assert sample.name == "sample"
    assert (sample.at, sample.rotated, sample.at_relative) == ([0, 0, 0.1], [0, "omega", 0], "arm")
    assert (make().at, make().at_relative) == ([0, 0, 0], None)
    assert make(yheight=0.123).yheight == 0.123


def test_the_powder_magnon_takes_its_table_as_it_is():
    sample = powder_magnon("/data/m.sqw", d_phi=50)
    assert (sample.Sqw_coh, sample.d_phi) == ("/data/m.sqw", 50)
    assert (sample.T, sample.classical, sample.norm) == (-1, 0, 1)  # no balance, no scaling
