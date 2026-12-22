from dataclasses import fields
from pathlib import Path

import numpy as np
import pytest

from mcdgs.core.components import (
    Incoherent,
    Isotropic_Sqw,
    Phonon_simple,
    PowderN,
    Single_crystal,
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

ALUMINUM = {  # the parameters of aluminum()
    "xwidth": 0.005, "yheight": 0.005, "zdepth": 0.005, "order": 1, "mosaic": 5.0,
    "reflections": "Al.lau", "lattice_params": [4.0495] * 3 + [90.0] * 3,
    "along_beam": [0, 0, 1], "in_plane": [1, 0, 0],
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


def test_the_samples_are_crystals_placed_like_any_component():
    for make in (aluminum, la2ni7):
        crystal = make(name="sample", at=[0, 0, 0.1], rotated=[0, 5, 0], relative="arm")
        assert type(crystal) is Single_crystal
        assert crystal.name == "sample"
        assert (crystal.at, crystal.rotated, crystal.at_relative) == ([0, 0, 0.1], [0, 5, 0], "arm")
        assert (make().at, make().at_relative) == ([0, 0, 0], None)
    assert la2ni7(mosaic=60).mosaic == 60


def test_the_cif_of_a_crystal_is_a_path_inside_the_package():
    assert not Path(la2ni7().reflections).is_absolute()
    assert (CIF_DIR / la2ni7().reflections).is_file()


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


def test_the_crystal_keeps_its_lattice_params():
    crystal = la2ni7()
    assert crystal.lattice_params == [5.0556, 5.0556, 24.598, 90.0, 90.0, 120.0]
    B = crystal.reciprocal_basis()  # columns a*, b*, c* in the crystal frame
    assert np.linalg.norm(B[:, 2]) == pytest.approx(np.linalg.norm(crystal.cstar))


def test_the_reciprocal_vectors_are_not_parameters():
    crystal = Single_crystal(**ALUMINUM)
    assert crystal == aluminum()
    assert "astar" not in [f.name for f in fields(crystal)]  # derived, so never in a file


def test_the_reciprocal_vectors_follow_a_change_of_the_crystal():
    crystal = aluminum()
    before = crystal.astar
    crystal.along_beam, crystal.in_plane = [1, 0, 0], [0, 1, 0]
    assert crystal.astar != before
    assert crystal.astar == pytest.approx([0, 0, 2 * np.pi / 4.0495])  # a* now along the beam


def test_size_mosaic_and_order_default_to_mcstas():
    crystal = Single_crystal(
        reflections="Al.lau", lattice_params=[4.0495] * 3 + [90.0] * 3,
        along_beam=[0, 0, 1], in_plane=[1, 0, 0],
    )  # fmt: skip
    assert (crystal.xwidth, crystal.yheight, crystal.zdepth, crystal.mosaic, crystal.order) == (
        0, 0, 0, -1, 0,
    )  # fmt: skip


def test_lead_is_a_phonon_sample_placed_like_any_component():
    sample = lead(name="sample", at=[0, 0, 0.1], rotated=[0, 5, 0], relative="arm")
    assert type(sample) is Phonon_simple
    assert sample.name == "sample"
    assert (sample.at, sample.rotated, sample.at_relative) == ([0, 0, 0.1], [0, 5, 0], "arm")
    assert (lead().at, lead().at_relative) == ([0, 0, 0], None)


def test_the_magnon_crystal_is_a_spin_wave_sample_placed_like_any_component():
    sample = crystal_magnon(name="sample", at=[0, 0, 0.1], rotated=[0, "omega", 0], relative="arm")
    assert type(sample) is SpinWave_BCO
    assert (sample.at, sample.rotated, sample.at_relative) == ([0, 0, 0.1], [0, "omega", 0], "arm")
    assert (crystal_magnon().at, crystal_magnon().at_relative) == ([0, 0, 0], None)
    assert crystal_magnon(T=300).T == 300


def test_the_magnon_crystal_is_an_antiferromagnet_gapped_at_its_zone_centers():
    sample = crystal_magnon()
    assert sample.FM == 0
    a = sample.a1
    q = np.array([[0, 0, 0], [np.pi / a, 0, 0], [2 * np.pi / a, 0, 0], [np.pi / a, np.pi / a, 0]])
    gap, top, center, other = sample.dispersion(q)
    assert gap == center == pytest.approx(2.4576, abs=1e-4)  # sqrt(15.2² - 15²)
    assert top == pytest.approx(15.2)  # 8 j S - 2 D (S - 1/2)
    assert other == pytest.approx(top)  # J(q) = 0 on the whole face of the zone


def test_lead_has_the_lattice_the_atom_and_the_longitudinal_sound_velocity_of_lead():
    sample = lead()
    assert (sample.a, sample.b, sample.M) == (4.9508, 9.405, 207.2)
    assert (sample.sigma_abs, sample.sigma_inc) == (0.171, 0.0030)
    assert sample.c == pytest.approx(13.75, abs=0.005)  # 2089 m/s, in meV Å
    assert sample.branch_maximum == pytest.approx(11.11, abs=0.005)  # meV


def test_the_focusing_window_of_lead_is_given_by_the_caller():
    assert (lead().focus_r, lead().focus_aw, lead().focus_ah, lead().target_index) == (0, 0, 0, 0)
    sample = lead(target_index=2, focus_aw=60, focus_ah=10, c=7.54, T=100)
    assert (sample.target_index, sample.focus_aw, sample.focus_ah) == (2, 60, 10)
    assert (sample.c, sample.T) == (7.54, 100)


def test_vanadium_is_an_incoherent_sample_placed_like_any_component():
    sample = vanadium(name="sample", at=[0, 0, 0.1], rotated=[0, 5, 0], relative="arm")
    assert type(sample) is Incoherent
    assert sample.name == "sample"
    assert (sample.at, sample.rotated, sample.at_relative) == ([0, 0, 0.1], [0, 5, 0], "arm")
    assert (vanadium().at, vanadium().at_relative) == ([0, 0, 0], None)


def test_vanadium_is_a_solid_cylinder_with_the_cross_sections_of_vanadium():
    sample = vanadium()
    assert (sample.radius, sample.yheight, sample.thickness, sample.pack) == (0.01, 0.01, 0, 1)
    assert (sample.sigma_abs, sample.sigma_inc, sample.Vc) == (5.08, 5.08, 13.827)
    assert sample.Vc == pytest.approx(3.024**3 / 2, abs=5e-4)  # two atoms per bcc cell
    assert sample.scattering_length == pytest.approx(0.0272, abs=5e-5)  # m
    assert (sample.f_QE, sample.deltaE) == (0, 0)  # elastic


def test_the_focusing_window_of_vanadium_is_given_by_the_caller():
    sample = vanadium()
    assert (sample.focus_r, sample.focus_aw, sample.focus_ah, sample.target_index) == (0, 0, 0, 0)
    sample = vanadium(target_index=2, focus_aw=60, focus_ah=10, order=1, pack=0.6)
    assert (sample.target_index, sample.focus_aw, sample.focus_ah) == (2, 60, 10)
    assert (sample.order, sample.pack) == (1, 0.6)


def test_al2o3_is_a_powder_sample_placed_like_any_component():
    sample = al2o3(name="sample", at=[0, 0, 0.1], rotated=[0, 5, 0], relative="arm")
    assert type(sample) is PowderN
    assert sample.name == "sample"
    assert (sample.at, sample.rotated, sample.at_relative) == ([0, 0, 0.1], [0, 5, 0], "arm")
    assert (al2o3().at, al2o3().at_relative) == ([0, 0, 0], None)


def test_al2o3_is_the_vanadium_cylinder_with_the_cif_of_corundum():
    sample = al2o3()
    assert (sample.radius, sample.yheight) == (vanadium().radius, vanadium().yheight)
    assert sample.mcstas_parameters()["reflections"] == str(CIF_DIR / "elastic/Al2O3.cif")
    # the cell and the cross-sections are left to those cif2hkl computes from the structure
    assert (sample.Vc, sample.sigma_abs, sample.sigma_inc, sample.nb_atoms) == (0, 0, 0, 1)
    assert (sample.delta_d_d, sample.DW) == (0, 0)


def test_the_focusing_of_al2o3_is_given_by_the_caller():
    assert al2o3().d_phi == 0
    sample = al2o3(d_phi=30, pack=0.6)
    assert (sample.d_phi, sample.pack) == (30, 0.6)


def test_the_powder_magnon_reads_its_file_and_is_placed_like_any_component():
    sample = powder_magnon("/data/m.sqw", name="sample", at=[0, 0, 0.1], relative="arm")
    assert type(sample) is Isotropic_Sqw
    assert (sample.name, sample.Sqw_coh, sample.Sqw_inc) == ("sample", "/data/m.sqw", None)
    assert (sample.at, sample.at_relative) == ([0, 0, 0.1], "arm")
    assert (powder_magnon(Path("m.sqw")).at, powder_magnon("m.sqw").at_relative) == (
        [0, 0, 0],
        None,
    )


def test_the_powder_magnon_is_the_vanadium_cylinder_taking_its_table_as_it_is():
    sample = powder_magnon("m.sqw")
    assert (sample.radius, sample.yheight) == (vanadium().radius, vanadium().yheight)
    assert (sample.T, sample.classical, sample.norm) == (-1, 0, 1)  # no balance, no scaling
    assert (sample.sigma_inc, sample.sigma_abs) == (-1, 0)  # only the magnon
    assert sample.rho == pytest.approx(1 / 4.0**3)
    assert (sample.order, sample.d_phi) == (0, 0)  # focusing is up to the caller
    assert powder_magnon("m.sqw", order=1, d_phi=50).d_phi == 50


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
