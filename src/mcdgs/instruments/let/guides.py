"""The guides of LET: straight and tapered sections of ``Guide_channeled``, as LET_vanad.instr.

Each section starts at its distance from the moderator, on the beam axis, relative to
``origin``. Up to the movable guide the sections are 40 mm wide, with m = 2 on the sides and
m = 3 on the top and bottom (``m`` 0 leaves ``mx`` and ``my``); the last one tapers in height.
From the movable guide on, they focus onto the sample, with m = 4 on every side. The snout is
0.23 m long when it is in; out, it is 0 m long, and its entrance still limits the beam.

The sections, in beam order, with the components between them in :class:`.LET`: the shutter,
the insert and the section after it, before the pulse-shaping choppers; one section between
each two choppers up to the contaminant-removal chopper; the section to the movable guide and
the movable guide itself; the funnel, before the resolution choppers; then the tank section and
the snout, before the sample.
"""

from typing import NamedTuple

from mcdgs.core.components import Guide_channeled

SNOUT_LENGTHS = {"out": 0.0, "in": 0.23}  # m, by ``snout``


class Coating(NamedTuple):
    """The m-values of a section: ``m``, unless 0, replaces ``mx`` and ``my``."""

    m: float
    mx: float
    my: float


UPSTREAM = Coating(m=0, mx=2, my=3)  # before the movable guide
FOCUSING = Coating(m=4, mx=1, my=1)  # from the movable guide on: m 4 replaces mx and my


def _section(
    z: float, w1: float, h1: float, w2: float, h2: float, l: float, coating: Coating
) -> Guide_channeled:
    """Create one section, its entrance ``z`` from the moderator, with the mirrors of all."""
    return Guide_channeled(
        w1=w1,
        h1=h1,
        w2=w2,
        h2=h2,
        l=l,
        R0=0.995,
        Qc=0,
        alpha=4.38,
        m=coating.m,
        nslit=1,
        d=0.0005,
        Qcx=0.0218,
        Qcy=0.0218,
        alphax=4.38,
        alphay=4.38,
        W=3e-3,
        mx=coating.mx,
        my=coating.my,
        nu=0,
        phase=0,
        at=[0, 0, z],
        relative="origin",
    )


def guides_to_ps() -> dict[str, Guide_channeled]:
    """Create the sections before the pulse-shaping choppers: the shutter, the insert, and after."""
    return {
        "shutter": _section(1.680, 0.04, 0.09, 0, 0, 1.980, UPSTREAM),
        "insert": _section(3.740, 0.04, 0.09, 0, 0, 2.500, UPSTREAM),
        "after_insert": _section(6.300, 0.04, 0.09, 0, 0, 1.514, UPSTREAM),
    }


def guide_ps_to_fo() -> Guide_channeled:
    """Create the section from the pulse-shaping choppers to the frame-overlap chopper."""
    return _section(7.852, 0.04, 0.09, 0, 0, 0.312, UPSTREAM)


def guide_fo_to_pr() -> Guide_channeled:
    """Create the section from the frame-overlap chopper to the pulse-removal chopper."""
    return _section(8.236, 0.04, 0.09, 0, 0, 3.499, UPSTREAM)


def guide_pr_to_cr() -> Guide_channeled:
    """Create the section from the pulse-removal to the contaminant-removal chopper."""
    return _section(11.765, 0.04, 0.09, 0, 0, 3.886, UPSTREAM)


def guide_cr_to_movable() -> Guide_channeled:
    """Create the section from the contaminant-removal chopper to the movable guide, tapering."""
    return _section(15.681, 0.04, 0.09, 0, 0.0639, 5.800, UPSTREAM)


def movable_guide() -> Guide_channeled:
    """Create the movable guide."""
    return _section(21.489, 0.04, 0.0639, 0.0311, 0.05718, 0.8813, FOCUSING)


def funnel() -> Guide_channeled:
    """Create the funnel, from the movable guide to the resolution choppers."""
    return _section(22.373, 0.031, 0.05711, 0.02, 0.04868, 1.107, FOCUSING)


def tank_section() -> Guide_channeled:
    """Create the tank section, after the resolution choppers."""
    return _section(23.52, 0.02, 0.0484, 0.020, 0.04, 1.1, FOCUSING)


def snout(position: str) -> Guide_channeled:
    """Create the snout, before the sample.

    Parameters
    ----------
    position:
        ``"in"`` or ``"out"``: a key of :data:`SNOUT_LENGTHS`.

    Returns
    -------
    :
        A new section, as long as the snout is.

    Raises
    ------
    ValueError
        If ``position`` is neither ``"in"`` nor ``"out"``.
    """
    if position not in SNOUT_LENGTHS:
        raise ValueError(f"snout {position!r}: 'in' or 'out'")
    return _section(24.622, 0.02, 0.04, 0, 0, SNOUT_LENGTHS[position], FOCUSING)
