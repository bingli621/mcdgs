import numpy as np
import pytest
import scipp as sc

from mcdgs.reduction.mdnorm import (
    HBAR2_OVER_2M,
    cut_coverage,
    momentum_transfer,
    plane_coverage,
    q_e_coverage,
)


def _coverage(
    two_theta: list[float], solid_angle: list[float], window: tuple[float, float]
) -> sc.Variable:
    """The coverage of pixels at 20 meV, on 0.5 meV bins of E and 0.05 1/Å bins of |Q|."""
    return q_e_coverage(
        sc.array(dims=["pixel"], values=two_theta, unit="deg"),
        sc.array(dims=["pixel"], values=solid_angle, unit="sr"),
        sc.scalar(20.0, unit="meV"),
        sc.linspace("energy_transfer", -20.0, 20.0, 81, unit="meV"),
        sc.linspace("Q", 0.0, 12.0, 241, unit="1/Å"),
        window,
    )


def test_hbar2_over_2m_is_that_of_the_neutron():
    assert HBAR2_OVER_2M == pytest.approx(2.0721, rel=1e-4)


def test_momentum_transfer_broadcasts_energy_against_angle():
    q = momentum_transfer(20.0, np.array([[0.0], [5.0]]), np.array([30.0, 60.0, 90.0]))
    assert q.shape == (2, 3)
    k = np.sqrt(20.0 / HBAR2_OVER_2M)
    assert q[0] == pytest.approx(2 * k * np.sin(np.radians([15.0, 30.0, 45.0])))


def test_each_bin_of_e_gets_the_solid_angle_times_its_length_in_the_window():
    coverage = _coverage([30.0, 120.0], [0.5, 0.25], window=(-0.8, 0.8))
    per_e = coverage.sum("Q").values  # sr meV in each bin of E
    inside = np.abs(sc.midpoints(sc.linspace("e", -20.0, 20.0, 81)).values) < 16.0
    assert per_e[inside] == pytest.approx(0.75 * 0.5)  # both pixels, the whole bin
    assert per_e[~inside] == pytest.approx(0.0)  # beyond ±0.8 Ei = ±16 meV
    assert coverage.sum().value == pytest.approx(0.75 * 32.0)


def test_the_elastic_bin_is_covered_at_the_q_of_its_angle():
    coverage = _coverage([90.0], [1.0], window=(-0.8, 0.8))
    elastic = coverage["energy_transfer", 40].values  # the bin from 0 to 0.5 meV
    k = np.sqrt(20.0 / HBAR2_OVER_2M)
    expected = momentum_transfer(20.0, 0.25, 90.0)  # at the middle of the bin
    assert np.flatnonzero(elastic)[0] <= int(expected / 0.05) <= np.flatnonzero(elastic)[-1]
    assert 2 * k * np.sin(np.radians(45.0)) == pytest.approx(momentum_transfer(20.0, 0.0, 90.0))


def test_uneven_bins_of_q_raise():
    with pytest.raises(ValueError, match="evenly spaced"):
        q_e_coverage(
            sc.array(dims=["pixel"], values=[90.0], unit="deg"),
            sc.array(dims=["pixel"], values=[1.0], unit="sr"),
            sc.scalar(20.0, unit="meV"),
            sc.array(dims=["energy_transfer"], values=[-1.0, 1.0], unit="meV"),
            sc.array(dims=["Q"], values=[0.0, 1.0, 3.0], unit="1/Å"),
            window=(-0.8, 0.8),
        )


def _elastic_cut(omegas, q_half_width=0.1):
    return cut_coverage(
        np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),  # one in the plane, one straight up
        sc.array(dims=["pixel"], values=[1.0, 1.0], unit="sr"),
        sc.scalar(20.0, unit="meV"),
        omegas,
        sc.array(dims=["energy_transfer"], values=[-0.5, 0.5], unit="meV"),
        sc.linspace("Qx", -5.0, 5.0, 101, unit="1/Å"),
        q_half_width=q_half_width,
        window=(-0.005, 0.005),
    )


def test_the_coverage_of_a_cut_adds_up_over_the_angles_of_the_scan():
    once = _elastic_cut([45.0])
    assert float(once.sum().value) == pytest.approx(0.2)  # the window, 0.2 meV, times 1 sr
    assert _elastic_cut([45.0, 45.0]).values == pytest.approx(2 * once.values)


def test_a_pixel_off_the_horizontal_plane_or_a_q_off_the_cut_covers_nothing():
    # the pixel straight up has |Qy| = kf, far out of the cut, at every angle; the one in the
    # plane has Q at 45° to the crystal's axes at 0° and 90°, and 15° off its -x at 30°
    assert float(_elastic_cut([0.0, 90.0, 30.0]).sum().value) == 0.0


def test_the_coverage_of_a_cut_needs_even_bins_in_qx():
    with pytest.raises(ValueError, match="evenly spaced"):
        cut_coverage(
            np.array([[1.0, 0.0, 0.0]]),
            sc.array(dims=["pixel"], values=[1.0], unit="sr"),
            sc.scalar(20.0, unit="meV"),
            [45.0],
            sc.array(dims=["energy_transfer"], values=[-0.5, 0.5], unit="meV"),
            sc.array(dims=["Qx"], values=[0.0, 1.0, 3.0], unit="1/Å"),
            q_half_width=0.1,
            window=(-0.005, 0.005),
        )


def test_the_plane_holds_the_cut_and_the_q_off_the_axis_too():
    edges = {
        "energy_edges": sc.array(dims=["energy_transfer"], values=[-0.5, 0.5], unit="meV"),
        "qz_edges": sc.linspace("Qz", -5.05, 4.95, 101, unit="1/Å"),
        "qx_edges": sc.linspace("Qx", -5.0, 5.0, 101, unit="1/Å"),
    }
    plane = plane_coverage(
        np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
        sc.array(dims=["pixel"], values=[1.0, 1.0], unit="sr"),
        sc.scalar(20.0, unit="meV"),
        [0.0, 30.0, 45.0],  # Q at 45° to the axes, 15° off -x, along -x
        qy_half_width=0.1,
        window=(-0.005, 0.005),
        **edges,
    )
    # every angle puts the pixel in the plane in it, the one straight up never
    assert float(plane.sum().value) == pytest.approx(3 * 0.2)
    assert int((plane.values > 0).sum()) == 3
    # the plane's row at Qz = 0 is the cut along Qx
    cut = _elastic_cut([0.0, 30.0, 45.0])
    row = plane["Qz", 50].values  # the bin from -0.05 to 0.05
    assert row.sum() == pytest.approx(float(cut.sum().value))
