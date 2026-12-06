"""Single crystals that scatter inelastically: lead, from a phonon, and an antiferromagnet."""

from typing import Any

from mcdgs.core.components import Phonon_simple, SpinWave_BCO

__all__ = ["crystal_magnon", "lead"]

# lead: the velocity of sound along a cubic axis, from the elastic constants and the density
LEAD_DENSITY = 11340.0  # kg/m³
LEAD_C11 = 49.5e9  # Pa, longitudinal along [1 0 0]
LEAD_C44 = 14.9e9  # Pa, transverse along [1 0 0]
MEV_ANGSTROM = 151.93  # m/s, 1 meV Å / hbar: a velocity of sound of 1 meV Å

# the antiferromagnet of crystal_magnon: a bcc cell, the corner and body-center spins opposite
CRYSTAL_MAGNON_A = 4.0  # Å, the cubic lattice constant
CRYSTAL_MAGNON_S = 2.5  # the spin
CRYSTAL_MAGNON_J = 0.75  # meV, the coupling to the eight spins at the body centers
CRYSTAL_MAGNON_D = -0.05  # meV, the easy-axis anisotropy, along z: it opens the gap


def lead(**params: Any) -> Phonon_simple:
    """Create an fcc lead crystal that scatters from one phonon branch.

    A cylinder 10 mm across and 10 mm high, at 300 K, with the cubic axes along the lab axes.
    The branch is the longitudinal one along a cubic axis: its velocity of sound is
    ``sqrt(C11 / density)`` = 2089 m/s, or 13.75 meV Å, so it reaches 11.1 meV. For the
    transverse branch, ``sqrt(C44 / density)`` = 1146 m/s, give ``c=7.54``.

    The model has forces between nearest neighbors only, so it follows lead at small ``q`` and
    is too high towards the zone boundary, where lead's longitudinal branch stays below about
    9 meV.

    No focusing window is set: it depends on the instrument. Give the direction of the
    detector from the sample and a window that covers it, e.g.
    ``lead(target_z=1, focus_aw=60, focus_ah=10)`` for one straight ahead.

    Parameters
    ----------
    **params:
        Further ``Phonon_simple`` parameters, or changes to the defaults (e.g. ``name``,
        ``at``, ``relative``, ``T``, ``c``, the focusing window).

    Returns
    -------
    :
        The sample.
    """
    return Phonon_simple(
        **{
            "radius": 0.005,
            "yheight": 0.01,
            "sigma_abs": 0.171,  # barns, at 2200 m/s
            "sigma_inc": 0.0030,  # barns
            "a": 4.9508,  # Å, at room temperature
            "b": 9.405,  # fm
            "M": 207.2,  # amu
            "c": (LEAD_C11 / LEAD_DENSITY) ** 0.5 / MEV_ANGSTROM,  # 13.75 meV Å
            "DW": 1.0,
            "T": 300.0,
            **params,
        }
    )


def crystal_magnon(**params: Any) -> SpinWave_BCO:
    """Create a bcc antiferromagnet that scatters from its magnons.

    A cylinder 10 mm across and 10 mm high, at 5 K, of a cubic crystal, ``a`` =
    ``CRYSTAL_MAGNON_A``, with spins ``S`` = ``CRYSTAL_MAGNON_S`` on the corners and the body
    centers, opposite, coupled by ``j`` = ``CRYSTAL_MAGNON_J`` only, and an easy axis along z,
    ``D`` = ``CRYSTAL_MAGNON_D``. Its cubic axes are along the axes of the component. Along
    (h 0 0), the magnon is ``sqrt(A**2 - (8 j S cos(Qx a / 2))**2)``, with ``A = 8 j S - 2 D
    (S - 1/2)`` = 15.2 meV: a gap of 2.46 meV at Qx = 0 and at the antiferromagnetic zone
    centers, Qx = 2π n / a, and 15.2 meV halfway between. With no field, the two branches are
    one.

    It is a model, not a material: its band sits in that of the incident energies of T-Rex at
    2 Å, as the powder magnon's does.

    No focusing window is set: it depends on the instrument. Give the direction of the
    detector from the sample and a window that covers it, e.g.
    ``crystal_magnon(target_z=1, focus_aw=60, focus_ah=10)`` for one straight ahead.

    Parameters
    ----------
    **params:
        Further ``SpinWave_BCO`` parameters, or changes to the defaults (e.g. ``name``,
        ``at``, ``rotated``, ``relative``, ``T``, the focusing window).

    Returns
    -------
    :
        The sample.

    Examples
    --------
    >>> import numpy as np
    >>> sample = crystal_magnon()
    >>> q = [[0, 0, 0], [np.pi / 4, 0, 0], [np.pi / 2, 0, 0]]  # 0, π/a, 2π/a along Qx
    >>> sample.dispersion(q).round(2)  # meV
    array([ 2.46, 15.2 ,  2.46])
    """
    return SpinWave_BCO(
        **{
            "radius": 0.005,
            "yheight": 0.01,
            "a1": CRYSTAL_MAGNON_A,
            "a2": CRYSTAL_MAGNON_A,
            "a3": CRYSTAL_MAGNON_A,
            "j": CRYSTAL_MAGNON_J,
            "ja": 0.0,
            "jb": 0.0,
            "jc": 0.0,
            "S": CRYSTAL_MAGNON_S,
            "D": CRYSTAL_MAGNON_D,
            "B": 0.0,
            "FM": 0,
            "T": 5.0,
            "e_steps_low": 50,
            "e_steps_high": 50,
            **params,
        }
    )
