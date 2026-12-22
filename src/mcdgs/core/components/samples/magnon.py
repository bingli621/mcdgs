"""Magnon samples: SpinWave_BCO, the spin waves of a body-centered orthorhombic crystal.

``SpinWave_BCO`` is a McStas contrib component.
"""

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

from ..base import Component

ZEEMAN = 0.11590188615547234  # meV/T, g mu_B of the electron, as SpinWave_BCO's B2E
BOLTZMANN = 1 / 11.605  # meV/K, as SpinWave_BCO's T2E


@dataclass(kw_only=True, repr=False)  # repr: Component's
class SpinWave_BCO(Component):
    """Spin waves of a body-centered orthorhombic crystal, as McStas ``SpinWave_BCO``.

    A cylinder of a crystal with one spin ``S`` on each site of a body-centered orthorhombic
    lattice, ``a1`` × ``a2`` × ``a3``, in linear spin-wave theory (Marshall and Lovesey, ch. 9).
    Its spins are along the c axis, ``a3``: ferromagnetic if ``FM`` is 1, or antiferromagnetic,
    the corner and the body-center spins opposite, if 0. With

    - ``J(q) = 8 j cos(q_x a1 / 2) cos(q_y a2 / 2) cos(q_z a3 / 2)``, the coupling to the eight
      spins at the body centers, of the other sublattice, and
    - ``J1(q) = 2 (ja cos(q_x a1) + jb cos(q_y a2) + jc cos(q_z a3)) + 2 (j_110 + j_110_prime)
      cos(q_x a1) cos(q_y a2)``, the couplings within a sublattice,

    a ferromagnet has one branch, ``S (J1(q) + J(q) - J1(0) - J(0)) - D (S - 1/2) + g mu_B B``,
    and an antiferromagnet two, split by the field: ``sqrt(A(q)**2 - S**2 J(q)**2) +/- (g mu_B B
    + 2 S (j_110 - j_110_prime) sin(q_x a1) sin(q_y a2))``, with ``A(q) = S (J(0) - J1(0) +
    J1(q)) - 2 D (S - 1/2)``, the upper sign for ``mode_input`` 0 and the lower for 1, or either
    at random for 2. A ferromagnet therefore needs negative couplings, an antiferromagnet a positive
    ``j``; McStas stops if the energy of a branch comes out negative.

    It scatters every neutron once, into the focusing window, and weights it by the one-magnon
    cross-section, with the form factor ``Fq``, the polarization factor ``1 + kappa_z**2 /
    kappa**2`` and the Bose factor of ``T``. The axes of the crystal are the axes of the
    component, ``a1`` along x and ``a3`` along z: ``rotated`` orients it.

    It leaves out Bragg and incoherent scattering, so there is no elastic line, and multiple
    scattering. ``sigma_abs`` and ``sigma_inc`` only attenuate the beam.

    Name and instance keywords (``name``, ``at``, ...) are as in :class:`.Component`.

    Parameters
    ----------
    radius:
        Radius of the cylinder, in m.
    yheight:
        Height of the cylinder, in m.
    sigma_abs:
        Absorption cross-section per atom at 2200 m/s, in barns.
    sigma_inc:
        Incoherent scattering cross-section per atom, in barns.
    a1, a2, a3:
        Lattice constants of the body-centered orthorhombic cell, along x, y and z, in Å.
    j:
        Coupling to the eight spins at the body centers, in meV.
    ja, jb, jc:
        Couplings to the nearest spins along ``a1``, ``a2`` and ``a3``, in meV.
    j_110, j_110_prime:
        Couplings to the spins along +a1 +a2 and along +a1 -a2, in meV.
    S:
        Spin of a magnetic ion.
    D:
        Single-ion anisotropy, in meV, the easy axis along c: 0 or negative.
    B:
        Magnetic field along z, in T. McStas sets it to 0, with a message, if it would flop the
        spins of an antiferromagnet, and stops if it is negative for a ferromagnet.
    FM:
        1 for a ferromagnet, 0 for an antiferromagnet.
    Fq:
        Magnetic form factor, the same for every ``q``.
    mode_input:
        Branch of an antiferromagnet: 0, 1, or 2 for either at random. A ferromagnet has one.
    DW:
        Debye-Waller factor, the same for every ``q``.
    T:
        Temperature, in K.
    e_steps_low, e_steps_high:
        Number of steps of the search for the final energies on the branch, below and above
        the elastic line.
    target_x, target_y, target_z:
        Position of the target to scatter towards, in m, in the frame of the component.
    target_index:
        Relative index of the component to scatter towards instead: 1 is the next one. McStas
        takes 1 if neither it nor a position is given.
    focus_r:
        Radius of the focusing window, a disk at the target, in m.
    focus_xw, focus_yh:
        Width and height of a rectangular focusing window at the target instead, in m.
    focus_aw, focus_ah:
        Width and height of a rectangular focusing window instead, as angles seen from the
        sample, in deg.
    verbose:
        Printing from McStas: 0 for none; 1, 2 and 3 for the weights, the dispersion and the
        coherence factor of each neutron.

    Notes
    -----
    The size, ``a1``, ``a2``, ``a3``, the couplings but ``j_110`` and ``j_110_prime``, ``S``,
    ``D``, ``B``, ``T`` and the steps of the search are required, as in McStas. Without a
    focusing window the neutrons are scattered in every direction, so few reach a detector: set
    one that covers it. Every default is McStas's.

    Examples
    --------
    >>> sample = SpinWave_BCO(  # an antiferromagnet of the bcc lattice
    ...     name="sample",
    ...     radius=0.005,
    ...     yheight=0.01,
    ...     a1=4.0,
    ...     a2=4.0,
    ...     a3=4.0,
    ...     j=1.0,
    ...     ja=0,
    ...     jb=0,
    ...     jc=0,
    ...     S=2.5,
    ...     D=0,
    ...     B=0,
    ...     T=10,
    ...     e_steps_low=50,
    ...     e_steps_high=50,
    ...     focus_aw=10,
    ...     focus_ah=10,
    ... )
    >>> sample.mcstas_parameters()["FM"]
    0
    >>> sample.dispersion([[0, 0, 0], [np.pi / 4, 0, 0]]).round(6)  # 0 at the center, then 20 meV
    array([ 0., 20.])
    """

    radius: float
    yheight: float
    sigma_abs: float = 1
    sigma_inc: float = 0
    a1: float
    a2: float
    a3: float
    j: float
    ja: float
    jb: float
    jc: float
    j_110: float = 0
    j_110_prime: float = 0
    S: float
    D: float
    B: float
    FM: int = 0
    Fq: float = 1
    mode_input: int = 2
    DW: float = 1
    T: float
    e_steps_low: int
    e_steps_high: int
    target_x: float = 0
    target_y: float = 0
    target_z: float = 0
    target_index: int = 0
    focus_r: float = 0
    focus_xw: float = 0
    focus_yh: float = 0
    focus_aw: float = 0
    focus_ah: float = 0
    verbose: int = 0

    def _couplings(self, q: ArrayLike) -> tuple[NDArray[np.float64], ...]:
        """Return ``J(q)``, ``J(0)``, ``J1(q)``, ``J1(0)``, and the field and diagonal split."""
        qx, qy, qz = np.moveaxis(np.asarray(q, dtype=float), -1, 0)
        a1, a2, a3 = self.a1, self.a2, self.a3
        jq = 8 * self.j * np.cos(qx * a1 / 2) * np.cos(qy * a2 / 2) * np.cos(qz * a3 / 2)
        j0 = np.full_like(jq, 8 * self.j)
        diagonal = 2 * (self.j_110 + self.j_110_prime)
        j1q = 2 * (
            self.ja * np.cos(qx * a1) + self.jb * np.cos(qy * a2) + self.jc * np.cos(qz * a3)
        ) + diagonal * np.cos(qx * a1) * np.cos(qy * a2)
        j10 = np.full_like(jq, 2 * (self.ja + self.jb + self.jc) + diagonal)
        split = ZEEMAN * self.B + 2 * self.S * (self.j_110 - self.j_110_prime) * np.sin(
            qx * a1
        ) * np.sin(qy * a2)
        return jq, j0, j1q, j10, split

    def dispersion(self, q: ArrayLike, mode: int = 0) -> NDArray[np.float64]:
        """Return the energy of a branch at each wavevector, as McStas computes it.

        The formulas are those above, of ``disp_SBCO_omega_q`` in ``SpinWave_BCO.comp``.

        Parameters
        ----------
        q:
            Wavevectors, in 1/Å, in the frame of the crystal, along a last axis of three.
        mode:
            The branch of an antiferromagnet, 0 or 1, as ``mode_input``. A ferromagnet has one.

        Returns
        -------
        :
            The energies, in meV, with the shape of ``q`` but its last axis. A wavevector at
            which McStas would stop, with a negative energy or a negative square, is NaN.
        """
        jq, j0, j1q, j10, split = self._couplings(q)
        s = self.S
        if self.FM:
            energy = s * (j1q + jq - j10 - j0) - self.D * (s - 0.5) + ZEEMAN * abs(self.B)
            return np.where(energy >= 0, energy, np.nan)
        a = s * (j0 - j10 + j1q) - 2 * self.D * (s - 0.5)
        square = a**2 - s**2 * jq**2
        energy = np.sqrt(np.where(square >= 0, square, np.nan)) - (2 * mode - 1) * split
        return np.where(energy >= 0, energy, np.nan)

    def intensity(self, q: ArrayLike, mode: int = 0) -> NDArray[np.float64]:
        """Return the weight of the scattering from a branch, as McStas gives it, but its scale.

        It is the part of the one-magnon cross-section of ``SpinWave_BCO.comp`` that changes with
        Q: the coherence factor, ``2 S`` for a ferromagnet, and ``2 S (S (J(0) - J(q)) - S (J1(0)
        - J1(q)) - 2 D (S - 1/2)) / (energy -/+ split)`` for an antiferromagnet; the
        polarization factor, ``1 + q_z**2 / q**2``, the spins along z; ``Fq**2``; ``DW``; and the
        Bose factor of ``T`` for creating the magnon, ``n + 1``. Its constants, the volume of the
        cell, kf / ki and the Jacobian of the delta function in E are left out: S(Q, E) is this
        times the delta function at the energy of :meth:`dispersion`, up to one factor.

        Parameters
        ----------
        q, mode:
            As :meth:`dispersion`.

        Returns
        -------
        :
            The weights, with the shape of ``q`` but its last axis; NaN where the energy is.
        """
        q = np.asarray(q, dtype=float)
        energy = self.dispersion(q, mode)
        if self.FM:
            coherence = np.full_like(energy, 2 * self.S)
        else:
            jq, j0, j1q, j10, split = self._couplings(q)
            s = self.S
            numerator = s * (j0 - jq) - s * (j10 - j1q) - 2 * self.D * (s - 0.5)
            coherence = 2 * s * numerator / (energy + (2 * mode - 1) * split)
        squared = np.sum(q**2, axis=-1)
        with np.errstate(invalid="ignore", divide="ignore"):
            polarization = 1 + np.where(squared > 0, q[..., 2] ** 2 / squared, 0.0)
            bose = 1 + 1 / np.expm1(energy / (self.T * BOLTZMANN))
        return coherence * polarization * self.Fq**2 * self.DW * bose
