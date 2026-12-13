"""Powders that scatter inelastically: a ferromagnet, from one magnon branch.

:func:`powder_magnon` returns an :class:`.Isotropic_Sqw` that reads the S(|Q|, E) of a file, which
:func:`write_magnon_sqw` writes: the magnon of a simple-cubic ferromagnet, averaged over the
directions of Q, as a powder has it, and, if asked, the Bragg rings of its cell,
:func:`bragg_rings`, at E = 0. :func:`powder_elastic_map` is the elastic part of the model: those
rings, and the incoherent line of a ``sigma_inc``, in the bins of a map.
"""

from pathlib import Path
from typing import Any

import numpy as np
from scipy.ndimage import gaussian_filter1d

from mcdgs.core.components import Isotropic_Sqw

__all__ = [
    "bragg_rings",
    "magnon_band",
    "magnon_energies",
    "magnon_powder_map",
    "powder_elastic_map",
    "powder_magnon",
    "sphere_directions",
    "write_magnon_sqw",
]

# the default magnon: a gap of MAGNON_GAP at Q = 0, up to MAGNON_TOP at the corner of the zone
MAGNON_A = 4.0  # Å, the lattice constant of the simple-cubic cell
MAGNON_GAP = 5.0  # meV
MAGNON_TOP = 20.0  # meV
MAGNON_JS = (MAGNON_TOP - MAGNON_GAP) / 24  # meV: the band is 24 JS wide
MAGNON_WIDTH = 0.03  # meV, the σ of the line: far below the energy resolution of T-Rex
# the S(|Q|, E) table: its axes, evenly spaced, and the directions it averages over
SQW_Q_MAX = 10.0  # 1/Å, past the largest |Q| of T-Rex for E of MAGNON_GAP or more
SQW_Q_STEP = 0.02  # 1/Å
SQW_E_STEP = 0.02  # meV
SQW_DIRECTIONS = 20_000
MAGNON_SIGMA_COH = 5.0  # barns per cell: only the scale of the intensity
# barns per cell, for a powder that also scatters incoherently: a fifth of MAGNON_SIGMA_COH, so
# that the elastic part, the rings and the incoherent line, is about as strong as the magnon
MAGNON_SIGMA_INC = 1.0


def sphere_directions(n: int = SQW_DIRECTIONS) -> np.ndarray:
    """Return ``n`` unit vectors spread evenly over the sphere, on a Fibonacci lattice.

    Unlike random directions, they are the same at every call, so the table is too.

    Examples
    --------
    >>> directions = sphere_directions(1000)
    >>> directions.shape, bool(np.allclose(np.linalg.norm(directions, axis=1), 1))
    ((1000, 3), True)
    >>> bool(np.allclose(directions.mean(axis=0), 0, atol=1e-3))  # no direction is favored
    True
    """
    k = np.arange(n) + 0.5
    z = 1 - 2 * k / n
    phi = np.pi * (1 + np.sqrt(5)) * k  # the golden angle, times k
    r = np.sqrt(1 - z**2)
    return np.column_stack([r * np.cos(phi), r * np.sin(phi), z])


def magnon_energies(
    q: np.ndarray,
    a: float = MAGNON_A,
    js: float = MAGNON_JS,
    gap: float = MAGNON_GAP,
) -> np.ndarray:
    """Return the energy of the magnon of a simple-cubic ferromagnet at each wavevector.

    With an exchange J between nearest neighbors, spins S and an anisotropy gap, it is
    ``gap + 4 J S (3 - cos(qx a) - cos(qy a) - cos(qz a))``: ``gap`` at the center of the zone,
    ``gap + 24 J S`` at its corner, (π/a)(1, 1, 1).

    Parameters
    ----------
    q:
        Wavevectors, in 1/Å, along a last axis of three.
    a:
        Lattice constant, in Å.
    js:
        Exchange times spin, J S, in meV.
    gap:
        Energy at the center of the zone, in meV.

    Returns
    -------
    :
        The energies, in meV, with the shape of ``q`` without its last axis.

    Examples
    --------
    >>> corner = np.full(3, np.pi / MAGNON_A)
    >>> float(magnon_energies(np.zeros(3))), round(float(magnon_energies(corner)), 9)
    (5.0, 20.0)
    """
    return gap + 4 * js * (3 - np.cos(np.asarray(q) * a).sum(axis=-1))


def bragg_rings(q_max: float, a: float = MAGNON_A) -> tuple[np.ndarray, np.ndarray]:
    """Return the Bragg rings of a powder of the simple-cubic cell, up to ``q_max``.

    Each ring is a reciprocal-lattice length, ``τ = (2π / a) √(h² + k² + l²)``, with its
    multiplicity ``m``, the number of (h, k, l) of that length. The cell holds one atom, so every
    reflection has the same structure factor, and the Debye-Waller factor is 1. The elastic
    coherent S(|Q|) of the powder is then ``m (2π)³ / (a³ 4π τ²)`` times δ(|Q| − τ) at each ring:
    the points of the reciprocal lattice spread over the sphere of radius τ. Averaged over |Q|,
    the rings give S(|Q|) = 1, the scattering of one atom, as each side of the magnon of
    :func:`write_magnon_sqw` is one magnon.

    Parameters
    ----------
    q_max:
        The largest |Q|, in 1/Å.
    a:
        Lattice constant, in Å.

    Returns
    -------
    :
        The |Q| of each ring, τ, in 1/Å, increasing, and its weight, the integral of S(|Q|)
        over it, in 1/Å.

    Examples
    --------
    The rings of (100), (110) and (111), whose weights are ``m / (2 a n)``, with
    ``n = h² + k² + l²``:

    >>> tau, weight = bragg_rings(3.0)
    >>> tau.round(4).tolist(), weight.round(4).tolist()
    ([1.5708, 2.2214, 2.7207], [0.75, 0.75, 0.3333])
    """
    largest = int(np.floor(q_max * a / (2 * np.pi)))  # the largest |h|, |k| or |l|
    h = np.arange(-largest, largest + 1)
    hkl = np.stack(np.meshgrid(h, h, h, indexing="ij"), axis=-1).reshape(-1, 3)
    n = (hkl**2).sum(axis=1)
    n = n[(n > 0) & (2 * np.pi / a * np.sqrt(n) <= q_max)]
    values, multiplicity = np.unique(n, return_counts=True)
    tau = 2 * np.pi / a * np.sqrt(values)
    weight = multiplicity * (2 * np.pi) ** 3 / (a**3 * 4 * np.pi * tau**2)
    return tau, weight


def magnon_band(
    q: np.ndarray,
    a: float = MAGNON_A,
    js: float = MAGNON_JS,
    gap: float = MAGNON_GAP,
    directions: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Return the lowest and the highest energy of the magnon at each |Q|, over its directions.

    A powder scatters at a |Q| from every wavevector of that length, so at a |Q| the magnon of a
    powder spans this band. Its edges, sharp in the model, are where the resolution shows.

    Parameters
    ----------
    q:
        The values of |Q|, in 1/Å.
    a, js, gap:
        As :func:`magnon_energies`.
    directions:
        Unit vectors to average over. If ``None``, those of :func:`sphere_directions`.

    Returns
    -------
    :
        The lowest and the highest energy at each |Q|, in meV.

    Examples
    --------
    >>> low, high = magnon_band(np.array([0.0]))
    >>> float(low[0]), float(high[0])
    (5.0, 5.0)
    """
    directions = sphere_directions() if directions is None else directions
    low, high = np.empty(len(q)), np.empty(len(q))
    for i, length in enumerate(q):
        energies = magnon_energies(length * directions, a, js, gap)
        low[i], high[i] = energies.min(), energies.max()
    return low, high


def magnon_powder_map(
    q: np.ndarray,
    energy_edges: np.ndarray,
    a: float = MAGNON_A,
    js: float = MAGNON_JS,
    gap: float = MAGNON_GAP,
    directions: np.ndarray | None = None,
) -> np.ndarray:
    """Return the S(|Q|, E) of the magnon of a powder in bins of E, at each |Q|: the model.

    As :func:`write_magnon_sqw` makes its table, without the line: at each |Q| the energies of
    :func:`magnon_energies` over the ``directions`` are histogrammed into the bins of E, at positive
    E, where the neutron creates the magnon, and mirrored at negative E, where it annihilates it,
    a Bose factor of 1. Each side is a density in E whose sum times the bin width is 1, one magnon.
    The line of the table is left out: far narrower than the bins it is drawn in.

    Parameters
    ----------
    q:
        The values of |Q|, in 1/Å, such as the centers of the bins of a map.
    energy_edges:
        The bin edges of E, in meV, increasing.
    a, js, gap:
        As :func:`magnon_energies`.
    directions:
        Unit vectors to average over. If ``None``, those of :func:`sphere_directions`.

    Returns
    -------
    :
        S(|Q|, E) in 1/meV, along the bins of E, then ``q``.

    Examples
    --------
    At |Q| = 0 every direction gives the gap, so all the magnon is in the bin of 5 meV, and in
    that of −5 meV:

    >>> edges = np.arange(-10.0, 10.5, 0.5)
    >>> model = magnon_powder_map(np.array([0.0]), edges)
    >>> float(model[:, 0].sum() * 0.5), float(model[edges[:-1] == 5.0, 0][0])
    (2.0, 2.0)
    """
    directions = sphere_directions() if directions is None else directions
    widths = np.diff(energy_edges)
    model = np.empty((widths.size, len(q)))
    for j, length in enumerate(q):
        energies = magnon_energies(length * directions, a, js, gap)
        created = np.histogram(energies, bins=energy_edges)[0]
        annihilated = np.histogram(-energies, bins=energy_edges)[0]
        model[:, j] = (created + annihilated) / (len(directions) * widths)
    return model


def powder_elastic_map(
    q_edges: np.ndarray,
    energy_edges: np.ndarray,
    rings: bool = True,
    incoherent: float = 0.0,
    a: float = MAGNON_A,
) -> np.ndarray:
    """Return the elastic S(|Q|, E) of the powder in bins of |Q| and E: the rest of the model.

    The elastic part is a δ at E = 0: in the bin of E that holds 0, or half in each of the two
    bins whose common edge it is. In |Q|, each ring of :func:`bragg_rings`, if ``rings``, is in
    the bin that holds it, its weight divided by the width of the bin; the incoherent line is the
    same at every |Q|, ``incoherent``, the ratio of ``sigma_inc`` to ``sigma_coh``: the
    incoherent S is 1, weighted against the coherent S by the cross-sections, as
    :class:`.Isotropic_Sqw` weights them. Add it to :func:`magnon_powder_map`.

    Parameters
    ----------
    q_edges:
        The bin edges of |Q|, in 1/Å, increasing.
    energy_edges:
        The bin edges of E, in meV, increasing.
    rings:
        True to have the Bragg rings.
    incoherent:
        The ratio of ``sigma_inc`` to ``sigma_coh``; 0 for none.
    a:
        Lattice constant, in Å.

    Returns
    -------
    :
        S(|Q|, E) in 1/meV, along the bins of E, then those of |Q|.

    Examples
    --------
    The (100) ring, 0.75 over 1/Å, in a bin of 0.5 1/Å, and the line of 0.2, split over the two
    bins of 1 meV either side of 0:

    >>> model = powder_elastic_map(np.array([1.5, 2.0]), np.array([-1.0, 0.0, 1.0]), incoherent=0.2)
    >>> model[:, 0].round(4).tolist()
    [0.85, 0.85]
    """
    widths = np.diff(energy_edges)
    q_widths = np.diff(q_edges)
    in_q = np.full(q_widths.size, float(incoherent))
    if rings:
        tau, weight = bragg_rings(float(q_edges[-1]), a)
        inside = tau >= q_edges[0]
        bins = np.searchsorted(q_edges, tau[inside], side="right") - 1
        bins = np.minimum(bins, q_widths.size - 1)  # a ring on the last edge, in the last bin
        np.add.at(in_q, bins, weight[inside] / q_widths[bins])
    in_e = np.zeros(widths.size)
    on_edge = np.isclose(energy_edges, 0.0, atol=1e-9 * float(np.max(np.abs(energy_edges))))
    if on_edge[1:-1].any():  # 0 is the edge of two bins: half in each
        edge = int(np.flatnonzero(on_edge)[0])
        in_e[[edge - 1, edge]] = 0.5
    elif energy_edges[0] < 0 < energy_edges[-1]:
        in_e[np.searchsorted(energy_edges, 0.0) - 1] = 1.0
    return np.outer(in_e / widths, in_q)


def write_magnon_sqw(
    path: str | Path,
    a: float = MAGNON_A,
    js: float = MAGNON_JS,
    gap: float = MAGNON_GAP,
    width: float = MAGNON_WIDTH,
    q_max: float = SQW_Q_MAX,
    q_step: float = SQW_Q_STEP,
    e_step: float = SQW_E_STEP,
    directions: int = SQW_DIRECTIONS,
    rings: bool = False,
) -> Path:
    """Write the S(|Q|, E) of the magnon of a powder, for :class:`.Isotropic_Sqw`.

    At each |Q| of the table, the magnon of :func:`magnon_energies` is averaged over the
    ``directions`` of :func:`sphere_directions`: the energies they give are histogrammed and
    smoothed by a Gaussian of σ ``width``, the line of the magnon. Each row is a density in E:
    the sum of each side times ``e_step`` is 1, one magnon, the same at every |Q|. The magnetic
    form factor and the polarization factor are left out, so the intensity does not fall with |Q|.

    E is the energy the neutron loses. The magnon is created at positive E and annihilated at
    negative E, as often: the table is symmetric in E, from a little below the bottom of the band
    on the gain side to a little above its top on the loss side, a Bose factor of 1, the limit of
    a high temperature. It holds both sides itself, rather than leaving :class:`.Isotropic_Sqw` to
    mirror one, and ``classical`` 0 in its header: with ``T=-1``, no detailed balance, the powder
    scatters it as it is.

    With ``rings``, the table holds the Bragg rings of the cell too, :func:`bragg_rings`, elastic:
    at E = 0, each split between the two values of |Q| about it, so that its weight and its mean
    |Q| are kept, and spread over the one value of E, so that its integral over E is its weight.
    They are as narrow as the table: ``q_step`` and ``e_step``.

    Parameters
    ----------
    path:
        The file to write; its folder is created.
    a, js, gap:
        As :func:`magnon_energies`.
    width:
        σ of the line, in meV.
    q_max, q_step:
        The values of |Q|, from 0 to ``q_max``, in 1/Å.
    e_step:
        The spacing of E, in meV.
    directions:
        The number of directions averaged over.
    rings:
        True to add the Bragg rings, at E = 0.

    Returns
    -------
    :
        The path of the file.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    q = np.arange(0.0, q_max + q_step / 2, q_step)
    e_max = gap + 24 * js + 6 * width
    loss = np.arange(0.0, e_max + e_step / 2, e_step)  # E from 0 up: the magnon created
    edges = np.append(loss - e_step / 2, loss[-1] + e_step / 2)
    unit = sphere_directions(directions)
    created = np.empty((q.size, loss.size))
    for i, length in enumerate(q):
        created[i] = np.histogram(magnon_energies(length * unit, a, js, gap), bins=edges)[0]
    created = gaussian_filter1d(created / (directions * e_step), width / e_step, axis=1)
    # the gain side, the magnon annihilated: the loss side mirrored, a Bose factor of 1
    energy = np.concatenate([-loss[:0:-1], loss])
    table = np.concatenate([created[:, :0:-1], created], axis=1)
    if rings:
        tau, weight = bragg_rings(float(q[-1]), a)
        below = np.minimum((tau / q_step).astype(int), q.size - 2)  # the value of |Q| below
        above = tau / q_step - below  # the share of the value above
        elastic = np.zeros(q.size)
        np.add.at(elastic, below, weight * (1 - above) / q_step)
        np.add.at(elastic, below + 1, weight * above / q_step)
        table[:, loss.size - 1] += elastic / e_step  # E = 0
    with path.open("w") as f:
        f.write(
            "# S(|Q|, E) of the magnon of a simple-cubic ferromagnet, averaged over the "
            "directions of Q"
            + (", and the Bragg rings of its cell at E = 0" if rings else "")
            + "\n"
            f"# a = {a} Å, J S = {js} meV, gap = {gap} meV, line σ = {width} meV, "
            f"{directions} directions\n"
            "# classical 0\n"
            "# q axis values [1/Å]\n"
        )
        np.savetxt(f, q[None], fmt="%.4f")
        f.write("# w axis values [meV], the energy the neutron loses, negative when it gains\n")
        np.savetxt(f, energy[None], fmt="%.4f")
        f.write("# sqw values [1/meV], one row per q value\n")
        np.savetxt(f, table, fmt="%.4e")
    return path


def powder_magnon(sqw_file: str | Path, **params: Any) -> Isotropic_Sqw:
    """Create a powder that scatters from the magnon of the S(|Q|, E) of ``sqw_file``.

    A solid cylinder 20 mm across and 10 mm high, the size of :func:`.vanadium`, so the sample
    adds the same to the resolution. One simple-cubic cell of :data:`MAGNON_A` is the
    scattering unit, with a coherent cross-section of :data:`MAGNON_SIGMA_COH`, which sets only
    the scale of the intensity; it neither absorbs nor scatters incoherently: give ``sigma_inc``,
    such as :data:`MAGNON_SIGMA_INC`, for an incoherent line, elastic and the same in every
    direction, as from vanadium. S(|Q|, E) is taken
    as it is: no detailed balance (``T=-1``, ``classical=0``) and no scaling (``norm=1``).

    No focusing is set: it depends on the instrument. Give the height of the detector seen from
    the sample with ``d_phi`` and ``order=1``.

    Parameters
    ----------
    sqw_file:
        The S(|Q|, E), such as :func:`write_magnon_sqw` writes. A relative path is one from the
        folder McStas runs in, so give an absolute one.
    **params:
        Further ``Isotropic_Sqw`` parameters, or changes to the defaults (e.g. ``name``,
        ``at``, ``relative``, ``order``, ``d_phi``, ``p_interact``, ``sigma_inc``).

    Returns
    -------
    :
        The sample.
    """
    return Isotropic_Sqw(
        **{
            "Sqw_coh": str(sqw_file),
            "radius": 0.01,
            "yheight": 0.01,
            "rho": 1 / MAGNON_A**3,  # 1/Å³, cells
            "sigma_coh": MAGNON_SIGMA_COH,  # barns
            "sigma_inc": -1,  # none: an empty Sqw_inc would scatter like vanadium
            "sigma_abs": 0,
            "T": -1,
            "classical": 0,
            "norm": 1,
            **params,
        }
    )
