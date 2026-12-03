"""The guides of LET: straight and tapered sections, as LET_vanad.instr, and the double funnel.

Each section starts at its distance from the moderator, relative to ``origin``. Up to the
movable guide the sections are ``Guide_channeled``, 40 mm wide, with m = 2 on the sides and m = 3
on the top and bottom (``m`` 0 leaves ``mx`` and ``my``); the last one tapers in height. The
movable guide and the snout have m = 4 on every side, as in LET_vanad.instr. The snout is 0.23 m
long when it is in; out, it is 0 m long, and its entrance still limits the beam.

Around the resolution choppers the beam runs in two channels, as Bewley et al. (2011) and Klenø
et al. (2014) describe LET, where LET_vanad.instr has one funnel to 20 mm: the double funnel.
The funnel splits the 40 mm of the movable guide into two channels that narrow from 20 to 10 mm,
10 mm apart at the resolution choppers; the tank section widens them back to 20 mm each, 40 mm
together at the snout. Each channel is a ``Guide_gravity`` without gravity, ``CHANNEL_X`` to
the left (+x) or the right (-x) of the beam axis, with m = 3.8 on every side, as Bewley et al.
(2011) give it; the two of a section are a McStas GROUP, so each neutron goes through the one it
enters, and those that enter neither are absorbed. The heights are those of LET_vanad.instr.

The sections, in beam order, with the components between them in :class:`.LET`: the shutter,
the insert and the section after it, before the pulse-shaping choppers; one section between
each two choppers up to the contaminant-removal chopper; the section to the movable guide and
the movable guide itself; the funnel, before the resolution choppers; then the tank section and
the snout, before the sample.
"""

from typing import NamedTuple

from mcdgs.core.components import Guide_channeled, Guide_gravity

from .layout import CHANNEL_X

SNOUT_LENGTHS = {"out": 0.0, "in": 0.23}  # m, by ``snout``
CHANNELS = {"left": CHANNEL_X, "right": -CHANNEL_X}  # m, x of each channel of the double funnel
DOUBLE_FUNNEL_M = 3.8  # m-value of every mirror of the double funnel, Bewley et al. (2011)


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
    """Create the movable guide, 40 mm wide, up to the double funnel."""
    return _section(21.489, 0.04, 0.0639, 0, 0.05718, 0.8813, FOCUSING)


def _channels(
    group: str, z: float, w1: float, h1: float, w2: float, h2: float, l: float
) -> dict[str, Guide_gravity]:
    """Create the two channels of a section of the double funnel, by name, as one GROUP."""
    return {
        f"{group}_{side}": Guide_gravity(
            w1=w1,
            h1=h1,
            w2=w2,
            h2=h2,
            l=l,
            R0=0.995,
            Qc=0.0218,
            alpha=4.38,
            m=DOUBLE_FUNNEL_M,
            W=3e-3,
            G=0,
            at=[x, 0, z],
            relative="origin",
            group=group,
        )
        for side, x in CHANNELS.items()
    }


def funnel() -> dict[str, Guide_gravity]:
    """Create the funnel, from the movable guide to the resolution choppers.

    Returns
    -------
    :
        ``funnel_left`` and ``funnel_right``, each narrowing from 20 to 10 mm: together 40 mm
        wide at the entrance, two channels 10 mm apart at the exit.
    """
    return _channels("funnel", 22.373, 0.02, 0.05711, 0.01, 0.04868, 1.107)


def tank_section() -> dict[str, Guide_gravity]:
    """Create the tank section, from the resolution choppers to the snout.

    Returns
    -------
    :
        ``tank_section_left`` and ``tank_section_right``, each widening from 10 to 20 mm: two
        channels 10 mm apart at the entrance, together 40 mm wide at the exit.
    """
    return _channels("tank_section", 23.52, 0.01, 0.0484, 0.02, 0.04, 1.1)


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
    return _section(24.622, 0.04, 0.04, 0, 0, SNOUT_LENGTHS[position], FOCUSING)
