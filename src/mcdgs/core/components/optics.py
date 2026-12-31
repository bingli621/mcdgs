"""Neutron optics: guides, benders, slits and beamstops."""

from dataclasses import dataclass, field

from .base import Component


@dataclass(kw_only=True, repr=False)  # repr: Component's
class Guide_gravity(Component):
    """A straight or tapered rectangular guide, as McStas ``Guide_gravity``.

    Name and instance keywords (``name``, ``at``, ...) are as in :class:`.Component`. The
    McStas parameters left out here (channels ``nslit``, ``d``, ``nhslit``; chamfers
    ``chamfers``, ``chamfers_z``, ``chamfers_lr``, ``chamfers_tb``; sections ``nelements``;
    rotation ``nu``, ``phase``; reflectivity file ``reflect``) keep McStas's defaults.

    Parameters
    ----------
    w1, h1:
        Width and height at the entrance in m.
    w2, h2:
        Width and height at the exit in m. 0 is the same as at the entrance.
    l:
        Length in m.
    mleft, mright, mtop, mbottom:
        m-value of the left, right, top and bottom mirror. -1 uses ``m``.
    R0:
        Low-angle reflectivity.
    Qc:
        Critical scattering vector in 1/Å.
    alpha:
        Slope of the reflectivity in Å, of every mirror whose own is -1.
    m:
        m-value of every mirror whose own is -1. 0 is completely absorbing.
    W:
        Width of the supermirror cut-off in 1/Å.
    G:
        Gravitational acceleration in m/s². 0 is no gravity.
    aleft, aright, atop, abottom:
        Slope of the reflectivity of the left, right, top and bottom mirror. -1 uses ``alpha``.
    wavy:
        Waviness of the mirrors in deg.
    wavy_z, wavy_tb, wavy_lr:
        Waviness in deg along the guide, and across the top/bottom and the left/right mirrors.

    Notes
    -----
    ``w1``, ``h1`` and ``l`` are required, as in McStas. Every default is McStas's.

    Examples
    --------
    >>> guide_1 = Guide_gravity(
    ...     name="guide_1",
    ...     w1=0.089955,
    ...     h1=0.029992,
    ...     w2=0.082455,
    ...     h2=0.034937,
    ...     l=0.9994,
    ...     mleft=1.5,
    ...     mright=1.5,
    ...     mtop=4,
    ...     mbottom=4,
    ... )
    >>> guide_1.mcstas_parameters()["m"]
    1.0
    """

    w1: float
    h1: float
    w2: float = 0
    h2: float = 0
    l: float
    mleft: float = -1
    mright: float = -1
    mtop: float = -1
    mbottom: float = -1
    R0: float = 0.995
    Qc: float = 0.0218
    alpha: float = 4.38
    m: float = 1.0
    W: float = 0.003
    G: float = 0
    aleft: float = -1
    aright: float = -1
    atop: float = -1
    abottom: float = -1
    wavy: float = 0
    wavy_z: float = 0
    wavy_tb: float = 0
    wavy_lr: float = 0


@dataclass(kw_only=True, repr=False)  # repr: Component's
class Guide_channeled(Component):
    """A straight or tapered guide of one or more channels, as McStas ``Guide_channeled``.

    Name and instance keywords (``name``, ``at``, ...) are as in :class:`.Component`.

    Parameters
    ----------
    w1, h1:
        Width and height at the entrance in m.
    w2, h2:
        Width and height at the exit in m. 0 is the same as at the entrance.
    l:
        Length in m.
    R0:
        Low-angle reflectivity.
    Qc, alpha, m:
        Critical scattering vector in 1/Å, slope of the reflectivity in Å and m-value of every
        mirror. Each, unless 0, replaces its own per pair of mirrors: ``Qcx`` and ``Qcy``,
        ``alphax`` and ``alphay``, ``mx`` and ``my``. ``m`` 0 keeps ``mx`` and ``my``, so it is
        not an absorbing guide.
    nslit:
        Number of channels, at least 1.
    d:
        Thickness of the absorbing walls between the channels in m.
    Qcx, Qcy:
        Critical scattering vector in 1/Å of the left and right, and of the top and bottom
        mirrors.
    alphax, alphay:
        Slope of the reflectivity in Å of the left and right, and of the top and bottom mirrors.
    W:
        Width of the supermirror cut-off in 1/Å, of every mirror.
    mx, my:
        m-value of the left and right, and of the top and bottom mirrors. 0 is completely
        absorbing.
    nu:
        Rotation frequency in Hz, of a straight guide turning as a Fermi chopper. 0 is static.
    phase:
        Phase of that rotation in deg.

    Notes
    -----
    ``w1``, ``h1`` and ``l`` are required, as in McStas. Every default is McStas's: unlike
    ``Guide_gravity``, ``Qc``, ``alpha`` and ``m`` are 0, so ``Qcx``, ``Qcy``, ``alphax``,
    ``alphay``, ``mx`` and ``my`` apply. McStas warns that it is wrong with gravity.

    Examples
    --------
    >>> funnel = Guide_channeled(
    ...     name="funnel", w1=0.031, h1=0.05711, w2=0.02, h2=0.04868, l=1.107, alpha=4.38, m=4
    ... )
    >>> parameters = funnel.mcstas_parameters()
    >>> parameters["m"], parameters["mx"], parameters["nslit"]
    (4, 1, 1)
    """

    w1: float
    h1: float
    w2: float = 0
    h2: float = 0
    l: float
    R0: float = 0.995
    Qc: float = 0
    alpha: float = 0
    m: float = 0
    nslit: int = 1
    d: float = 0.0005
    Qcx: float = 0.0218
    Qcy: float = 0.0218
    alphax: float = 4.38
    alphay: float = 4.38
    W: float = 0.003
    mx: float = 1
    my: float = 1
    nu: float = 0
    phase: float = 0


@dataclass(kw_only=True, repr=False)  # repr: Component's
class FlatEllipse_finite_mirror(Component):
    """A nested mirror optic, as McStas ``FlatEllipse_finite_mirror`` (Herb et al., TUM).

    Name and instance keywords (``name``, ``at``, ...) are as in :class:`.Component`. A stack of
    flat mirrors, each curved along z into an ellipse with the same two focal points, focuses
    the beam in x only; rotated 90 deg about z, it focuses in y. All lengths along z are in the
    frame of the component.

    Parameters
    ----------
    sourceDist:
        z of the source in m, for which the spacing of the mirrors is computed. 0 uses
        ``LStart``.
    LStart, LEnd:
        z of the left and the right focal point in m.
    lStart, lEnd:
        z of the start and the end of the mirrors in m.
    r_0:
        Distance in m from the optical axis to the first mirror, at ``lStart``.
    nummirror:
        Number of mirrors.
    mf, mb:
        m-value of the inner and the outer side of the coating. Above 10, the mirror reflects
        perfectly.
    R0:
        Low-angle reflectivity.
    Qc:
        Critical scattering vector in 1/Å.
    W:
        Width of the supermirror cut-off in 1/Å.
    alpha:
        Slope of the reflectivity in Å.
    mirror_width:
        Thickness of each mirror in m.
    mirror_sidelength:
        Height of each mirror, across the focusing plane, in m.
    doubleReflections:
        1 if the back of each mirror reflects too, 0 if not.
    rfront_inner_file:
        File of the distances of the mirrors to the optical axis, which then replace
        ``nummirror`` and ``r_0``. ``None`` is no file.

    Notes
    -----
    Every default is McStas's, and ``None`` is McStas's unset string, ``"NULL"``: the component
    needs no parameter. Neutrons are propagated to the end of the mirrors, ``lEnd``. Its
    INITIALIZE prints the distance of each mirror to the axis.

    Examples
    --------
    >>> horizontal = FlatEllipse_finite_mirror(
    ...     name="horizontal", LStart=-0.45, LEnd=0.55, lEnd=0.291, r_0=0.0112, nummirror=4
    ... )
    >>> horizontal.mcstas_parameters()["sourceDist"]  # 0: the spacing is for LStart
    0
    """

    sourceDist: float = 0
    LStart: float = 0.6
    LEnd: float = 0.6
    lStart: float = 0.0
    lEnd: float = 0.0
    r_0: float = 0.02076
    nummirror: int = 9
    mf: float = 4
    mb: float = 0
    R0: float = 0.99
    Qc: float = 0.021
    W: float = 0.003
    alpha: float = 6.07
    mirror_width: float = 0.003
    mirror_sidelength: float = 1
    doubleReflections: float = 0
    rfront_inner_file: str | None = None


def _default_mirror() -> list[float]:
    """Return McStas's default mirror parameters of ``Pol_bender``: R0, Qc, alpha, m, W."""
    return [0.99, 0.0219, 6.07, 2.0, 0.003]


@dataclass(kw_only=True, repr=False)  # repr: Component's
class Pol_bender(Component):
    """A curved multi-channel guide that can polarize, as McStas ``Pol_bender``.

    Name and instance keywords (``name``, ``at``, ...) are as in :class:`.Component`. The
    McStas parameters left out here (reflectivity files ``rTopUpData`` ... ``rRightDownData``;
    ``debug``) keep McStas's defaults.

    Parameters
    ----------
    xwidth, yheight:
        Width and height at the entrance in m.
    length:
        Length along the center in m.
    radius:
        Radius of curvature in m. Positive curves left, negative curves right.
    G:
        Gravitational acceleration in m/s². 0 is no gravity.
    nslit:
        Number of slits.
    d:
        Width of the spacers between the slits in m.
    endFlat:
        If positive, the entrance and exit planes are parallel.
    rTopUpPar, rTopDownPar, rBotUpPar, rBotDownPar:
        Reflectivity of the top and bottom mirrors for spin up and down, as
        ``[R0, Qc, alpha, m, W]``.
    rLeftUpPar, rLeftDownPar, rRightUpPar, rRightDownPar:
        Reflectivity of the left and right mirrors for spin up and down, as
        ``[R0, Qc, alpha, m, W]``.
    drawOption:
        Drawing detail: 1 is fine, 2 normal, 3 rough.

    Notes
    -----
    ``xwidth``, ``yheight``, ``length`` and ``radius`` are required, as in McStas. Every default
    is McStas's. Identical up and down values make the bender spin-independent.

    Examples
    --------
    >>> bender = Pol_bender(name="bender", xwidth=0.06, yheight=0.04, length=0.05, radius=7.2)
    >>> bender.mcstas_parameters()["rTopUpPar"]
    [0.99, 0.0219, 6.07, 2.0, 0.003]
    """

    xwidth: float
    yheight: float
    length: float
    radius: float
    G: float = 9.8
    nslit: int = 1
    d: float = 0.0
    endFlat: int = 0
    rTopUpPar: list[float] = field(default_factory=_default_mirror)
    rTopDownPar: list[float] = field(default_factory=_default_mirror)
    rBotUpPar: list[float] = field(default_factory=_default_mirror)
    rBotDownPar: list[float] = field(default_factory=_default_mirror)
    rLeftUpPar: list[float] = field(default_factory=_default_mirror)
    rLeftDownPar: list[float] = field(default_factory=_default_mirror)
    rRightUpPar: list[float] = field(default_factory=_default_mirror)
    rRightDownPar: list[float] = field(default_factory=_default_mirror)
    drawOption: int = 1


@dataclass(kw_only=True, repr=False)  # repr: Component's
class Slit(Component):
    """A rectangular opening in an absorbing plane, as McStas ``Slit``.

    Name and instance keywords (``name``, ``at``, ...) are as in :class:`.Component`. The
    McStas parameters left out here (``xwidth`` and ``yheight`` of a centered opening; a circular
    opening's ``radius``) keep McStas's defaults.

    Each blade is set on its own, by the position of its edge from the center of the slit. Left
    and right are as seen along the beam: +x is to the left.

    Parameters
    ----------
    xmin, xmax:
        Edge of the right and of the left blade in m.
    ymin, ymax:
        Edge of the bottom and of the top blade in m.

    Examples
    --------
    >>> slit = Slit(name="slit", xmin=-0.01, xmax=0.005, ymin=-0.015, ymax=0.015)
    >>> slit.mcstas_parameters()
    {'xmin': -0.01, 'xmax': 0.005, 'ymin': -0.015, 'ymax': 0.015}
    """

    xmin: float
    xmax: float
    ymin: float
    ymax: float


@dataclass(kw_only=True, repr=False)  # repr: Component's
class Beamstop(Component):
    """A rectangular plate that absorbs every neutron hitting it, as McStas ``Beamstop``.

    It is infinitely thin and absorbs fully; a neutron that misses it, or would reach its plane
    only going backward, is left unchanged. Name and instance keywords (``name``, ``at``, ...)
    are as in :class:`.Component`. The McStas parameters left out here (edges ``xmin``,
    ``xmax``, ``ymin``, ``ymax``; a circular plate's ``radius``) keep McStas's defaults.

    Parameters
    ----------
    xwidth, yheight:
        Width and height of the plate in m.

    Examples
    --------
    >>> beamstop = Beamstop(name="beamstop", xwidth=0.1, yheight=0.1)
    >>> beamstop.mcstas_parameters()
    {'xwidth': 0.1, 'yheight': 0.1}
    """

    xwidth: float
    yheight: float
