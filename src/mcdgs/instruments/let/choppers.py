"""The choppers of LET and their timing, as LET_vanad.instr has them.

Five choppers, named by their role as Bewley et al. (2011) name them: the pulse-shaping choppers
``ps1`` and ``ps2`` and the resolution choppers ``res1`` and ``res2``, two pairs of
counter-rotating disks, and the frame-overlap chopper ``fo``, the pulse-removal chopper ``pr``
and the contaminant-removal chopper ``cr``, single disks. LET_vanad.instr calls them Chopper 1 to
5. It models each disk as a ``DiskChopper``; here it is the ``NXdisk_chopper`` that does the
same:

- ``nslit`` slits evenly spaced, each ``theta_0`` wide, which ``DiskChopper`` computes from its
  ``xwidth``: the angle that chord subtends where the beam crosses, ``radius - yheight / 2``
  from the axle (:func:`slit_angle`). ``DiskChopper`` has no beam window: ``xwidth`` 0;
- the axle of the first disk of a pair, and of a single disk, below the beam, as in
  ``DiskChopper``: ``beam_angle`` 0. The second disk of a pair LET_vanad.instr turns by 180°
  about the beam, which puts its axle above it: ``beam_angle`` 180, turning the same way, so
  the two cross the beam in opposite directions;
- the timing of ``DiskChopper``: a slit centered on the beam at ``delay``. A disk with its axle
  above the beam has its first slit there half a turn after its zero mark, so its delay is half
  a turn earlier than LET_vanad.instr's (:meth:`LETDisk.phase`).

The resolution choppers differ from LET_vanad.instr, which gives each disk one slit: each has two,
one for each channel of the double funnel, ``CHANNEL_X`` to either side of the beam axis, as
Bewley et al. (2011) and Klenø et al. (2014) describe LET. The two slits are centered on either
side of the zero mark, at the angle each channel crosses the disk, so that both open both
channels at once, on both disks (:func:`_double_slit_disk`). tof, which follows the beam axis,
takes each as having one slit as wide as the two (:func:`one_opening`).

The timing, from the incident energy ``ei`` (:func:`chopper_timings`): every chopper but the
frame-overlap chopper opens as the neutrons of ``ei`` that leave the moderator at ``pha_offset``
reach it. The resolution choppers turn at ``res_speed``, the contaminant-removal chopper at half
of it, and the pulse-shaping choppers at a half or a quarter of it, by the resolution ``res``,
which also sets the slits of the resolution choppers (:data:`RESOLUTIONS`). The pulse-removal
chopper turns at ``pr_speed``. The frame-overlap chopper turns at 10 Hz, with the source, and
takes its delay from ``fo_phase``.

The masked source takes the disks as chopper-lib's chopper train (:func:`masked_chopper_train`),
each with the angle the beam spans on it: as wide as the guide there (:data:`BEAM_WIDTHS`), since
the disks have no beam window.
"""

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from typing import NamedTuple

from mcdgs.core import speed_from_energy
from mcdgs.core.components import NXdisk_chopper
from mcdgs.core.components.choppers import Disk
from mcdgs.core.components.sources.chopper_train import ChopperTrainParameters, chopper_train

from .layout import CHANNEL_X, L_CR, L_FO, L_PR, L_PS, L_RES, PAIR_HALFGAP, distance

JITTER = 7e-7  # s, of every disk
RESOLUTION_CHOPPERS = ("res1", "res2")  # two slits each, one for each channel
FO_SPEED = 10.0  # Hz, the frame-overlap chopper
FO_OFFSET = 14500.0  # µs, added to fo_phase for the delay of the frame-overlap chopper
US_PER_S = 1e6  # µs in a second
# m, the width of the beam at each disk, for the masked source: the guide there, 40 mm, and at the
# resolution choppers the two channels of the double funnel, 10 mm wide each, CHANNEL_X to either
# side of the beam axis
UPSTREAM_BEAM_WIDTH = 0.04
BEAM_WIDTHS = {
    "ps1": UPSTREAM_BEAM_WIDTH,
    "ps2": UPSTREAM_BEAM_WIDTH,
    "fo": UPSTREAM_BEAM_WIDTH,
    "pr": UPSTREAM_BEAM_WIDTH,
    "cr": UPSTREAM_BEAM_WIDTH,
    "res1": 2 * CHANNEL_X + 0.01,
    "res2": 2 * CHANNEL_X + 0.01,
}


class Resolution(NamedTuple):
    """What a resolution setting of LET sets.

    Attributes
    ----------
    res_slit:
        Chord width of each of the two slits of the resolution choppers, in m: half the width
        of the one slit of LET_vanad.instr, so that the two pass as wide a beam.
    ps_divisor:
        The pulse-shaping choppers turn at ``res_speed / ps_divisor``.
    """

    res_slit: float
    ps_divisor: int


# by ``res``: high resolution, intermediate and high flux
RESOLUTIONS = {
    "HR": Resolution(res_slit=0.0075, ps_divisor=2),
    "I": Resolution(res_slit=0.01, ps_divisor=4),
    "HF": Resolution(res_slit=0.014, ps_divisor=4),
}


@dataclass(frozen=True, kw_only=True)
class LETDisk(Disk):
    """The design of one chopper disk of LET: a :class:`.Disk` phased on its opening.

    Every disk is placed from ``origin``: ``gap_z`` is 0 and ``z`` its distance.

    Attributes
    ----------
    opening:
        Angle from the zero mark of the middle of the opening phased on the beam, in deg: the
        first slit, or the two slits of a resolution chopper together.
    """

    opening: float = 0.0

    def phase(self) -> float:
        """Compute the angle the disk turns past its zero mark to put its opening on the beam.

        Returns
        -------
        :
            Angle from ``opening`` to ``beam_angle``, in [0, 360) deg.
        """
        return float((self.beam_angle - self.opening) % 360)


def slit_angle(xwidth: float, radius: float, yheight: float) -> float:
    """Return the angle of a slit of ``DiskChopper``, ``theta_0``, from its ``xwidth``.

    Parameters
    ----------
    xwidth:
        Chord width of the slit where the beam crosses, in m.
    radius:
        Outer radius of the disk, in m.
    yheight:
        Radial height of the slit, in m.

    Returns
    -------
    :
        ``2 asin(xwidth / 2 / (radius - yheight / 2))``, in deg.

    Examples
    --------
    >>> round(slit_angle(0.028, 0.35, 0.06), 4)
    5.015
    """
    return 2 * math.degrees(math.asin(xwidth / 2 / (radius - yheight / 2)))


def _disk(
    nslit: int, xwidth: float, radius: float, yheight: float, beam_angle: float, z: float
) -> LETDisk:
    """Create the design of a disk of ``nslit`` slits evenly spaced, the first on its zero mark."""
    width = slit_angle(xwidth, radius, yheight)
    return LETDisk(
        slits=tuple((k * 360 / nslit, width) for k in range(nslit)),
        radius=radius,
        beam_angle=beam_angle,
        zero_angle=0,
        slit_height=yheight,
        gap_arm="origin",
        gap_z=0.0,
        z=z,
    )


def channel_angle(radius: float, yheight: float) -> float:
    """Return the angle from the beam crossing to where a channel of the double funnel crosses.

    Parameters
    ----------
    radius:
        Outer radius of the disk, in m.
    yheight:
        Radial height of the slits, in m.

    Returns
    -------
    :
        ``atan(CHANNEL_X / (radius - yheight / 2))``, in deg: the beam axis crosses the disk
        ``radius - yheight / 2`` from the axle.

    Examples
    --------
    >>> round(channel_angle(0.35, 0.06), 4)
    1.7899
    """
    return math.degrees(math.atan2(CHANNEL_X, radius - yheight / 2))


def _double_slit_disk(
    xwidth: float, radius: float, yheight: float, beam_angle: float, z: float
) -> LETDisk:
    """Create the design of a resolution chopper: two slits, one for each channel.

    The slits are ``channel_angle`` either side of the zero mark, so that they open the two
    channels together when the zero mark is on the beam.
    """
    width = slit_angle(xwidth, radius, yheight)
    offset = channel_angle(radius, yheight)
    return LETDisk(
        slits=((-offset, width), (offset, width)),
        radius=radius,
        beam_angle=beam_angle,
        zero_angle=0,
        slit_height=yheight,
        gap_arm="origin",
        gap_z=0.0,
        z=z,
    )


def one_opening(slit_edges: Sequence[float]) -> tuple[float, float]:
    """Return the one opening tof takes for the two slits of a resolution chopper.

    tof follows the beam axis, where the wall between the two channels of the double funnel is
    and neither slit passes. It takes the disk as having one slit, centered between the two, as
    wide as both together: the one slit of LET_vanad.instr. On one ray, it opens about twice as
    long as a slit does on the middle of its channel.

    Parameters
    ----------
    slit_edges:
        Opening and closing edge of each slit, in deg.

    Returns
    -------
    :
        The opening and closing edge of the one opening, in deg.

    Examples
    --------
    >>> one_opening([-3.0, -1.0, 1.0, 3.0])
    (-2.0, 2.0)
    """
    opening, closing = slit_edges[0::2], slit_edges[1::2]
    width = sum(b - a for a, b in zip(opening, closing, strict=True))
    center = sum(a + b for a, b in zip(opening, closing, strict=True)) / 2 / len(opening)
    return (center - width / 2, center + width / 2)


def disks(res: str) -> dict[str, LETDisk]:
    """Return the design of the seven disks, by name, in beam order.

    Parameters
    ----------
    res:
        Resolution, a key of :data:`RESOLUTIONS`: it sets the slits of the resolution choppers.

    Returns
    -------
    :
        The disks.

    Raises
    ------
    ValueError
        If ``res`` is not a key of :data:`RESOLUTIONS`.
    """
    if res not in RESOLUTIONS:
        raise ValueError(f"res {res!r}: one of {', '.join(RESOLUTIONS)}")
    res_slit = RESOLUTIONS[res].res_slit
    return {
        "ps1": _disk(6, 0.056, 0.350, 0.095, 0, distance(L_PS, -PAIR_HALFGAP)),
        "ps2": _disk(6, 0.056, 0.350, 0.095, 180, distance(L_PS, PAIR_HALFGAP)),
        "fo": _disk(1, 0.79, 0.600, 0.107, 0, L_FO),
        "pr": _disk(2, 0.045, 0.340, 0.090, 0, L_PR),
        "cr": _disk(6, 0.045, 0.338, 0.090, 0, L_CR),
        "res1": _double_slit_disk(res_slit, 0.350, 0.06, 0, distance(L_RES, -PAIR_HALFGAP)),
        "res2": _double_slit_disk(res_slit, 0.350, 0.06, 180, distance(L_RES, PAIR_HALFGAP)),
    }


class ChopperTiming(NamedTuple):
    """The timing of one chopper, as the instrument parameters of its ``NXdisk_chopper``.

    Attributes
    ----------
    nu:
        Rotation frequency, in Hz.
    delay:
        Time at which the disk's zero mark is on the beam, in s.
    """

    nu: float
    delay: float


def chopper_timings(
    ei: float, res: str, pr_speed: float, res_speed: float, fo_phase: float, pha_offset: float
) -> dict[str, ChopperTiming]:
    """Compute the timing of every disk, as LET_vanad.instr does.

    Parameters
    ----------
    ei:
        Incident energy, in meV, the choppers are phased to.
    res:
        Resolution, a key of :data:`RESOLUTIONS`: the pulse-shaping choppers turn at
        ``res_speed`` over its ``ps_divisor``.
    pr_speed:
        Frequency of the pulse-removal chopper, in Hz.
    res_speed:
        Frequency of the resolution choppers, in Hz; the contaminant-removal chopper turns at
        half of it.
    fo_phase:
        Phase of the frame-overlap chopper, in µs: its delay is ``fo_phase + FO_OFFSET``.
    pha_offset:
        Time at which the neutrons of ``ei`` leave the moderator, in s, for every chopper
        but the frame-overlap chopper.

    Returns
    -------
    :
        The timing of each disk by name, in beam order.

    Raises
    ------
    ValueError
        If ``ei`` is not positive, or ``res`` is not a key of :data:`RESOLUTIONS`.

    Examples
    --------
    >>> timings = chopper_timings(3.7, "HF", 100.0, 200.0, 95000.0, 8e-5)
    >>> timings["ps1"].nu, round(timings["fo"].delay, 6)
    (50.0, 0.1095)
    """
    if ei <= 0:
        raise ValueError(f"ei {ei} meV is not positive")
    designs = disks(res)  # also checks res
    v_foc = speed_from_energy(ei)  # m/s, of the neutrons of ei
    ps_speed = res_speed / RESOLUTIONS[res].ps_divisor
    speeds = {
        "ps1": ps_speed,
        "ps2": ps_speed,
        "fo": FO_SPEED,
        "pr": pr_speed,
        "cr": res_speed / 2,
        "res1": res_speed,
        "res2": res_speed,
    }
    timings = {}
    for name, disk in designs.items():
        if name == "fo":  # its own phase, in µs
            on_beam = (fo_phase + FO_OFFSET) / US_PER_S
        else:  # when the neutrons of ei reach the disk
            on_beam = disk.distance / v_foc + pha_offset
        # the zero mark passes the beam earlier, for the disk to have turned to its first slit
        delay = on_beam - disk.phase() / (360 * speeds[name])
        timings[name] = ChopperTiming(nu=speeds[name], delay=delay)
    return timings


def chopper(name: str, res: str) -> NXdisk_chopper:
    """Create a disk, as LET_vanad.instr's ``DiskChopper`` of that name.

    Parameters
    ----------
    name:
        Disk name, such as ``"res1"``: a key of :func:`disks`.
    res:
        Resolution, a key of :data:`RESOLUTIONS`.

    Returns
    -------
    :
        A new disk on the beam axis, relative to ``origin``, with its frequency and delay given
        by the instrument parameters ``nu_<name>`` and ``delay_<name>``, without a beam window,
        and absorbing what passes outside it.
    """
    disk = disks(res)[name]
    return NXdisk_chopper(
        slit_edges=list(disk.slit_edges),
        radius=disk.radius,
        yheight=disk.slit_height,
        xwidth=0.0,
        nu=f"nu_{name}",
        delay=f"delay_{name}",
        beam_angle=disk.beam_angle,
        zero_angle=disk.zero_angle,
        jitter=JITTER,
        abs_out=1,
        verbose=0,
        at=[0, 0, disk.z],
        relative=disk.gap_arm,
    )


def masked_chopper_train(choppers: Mapping[str, NXdisk_chopper]) -> list[ChopperTrainParameters]:
    """Describe the disks to chopper-lib, as the masked source takes them.

    Each disk is :func:`.chopper_train`'s, with its flight path from the moderator face, its
    distance from ``origin``, and the angle the beam spans on it: that of a beam window as wide
    as :data:`BEAM_WIDTHS` and as high as its slits (:func:`.aperture`). The disks themselves
    have no window, and pass a neutron by where it crosses them. A resolution chopper keeps its
    two slits, the beam spanning both channels: a neutron is in the region if some part of that
    beam could pass it.

    Parameters
    ----------
    choppers:
        The disks of :func:`disks`, by name, each placed from ``origin``.

    Returns
    -------
    :
        One entry per disk, in the order of ``choppers``.

    Raises
    ------
    ValueError
        If a disk is not placed from ``origin``, or is not one of :data:`BEAM_WIDTHS`.
    TypeError
        If a disk's distance, or its ``beam_angle``, is an instrument parameter.
    """
    train = []
    for name, disk in choppers.items():
        if disk.at_relative != "origin" or name not in BEAM_WIDTHS:
            raise ValueError(f"{name}: not a disk of LET placed from 'origin'")
        path = disk.at[2]
        if isinstance(path, str):
            raise TypeError(f"{name}: its distance {path!r} is not a number")
        train.append((replace(disk, xwidth=BEAM_WIDTHS[name]), path))
    return chopper_train(train)
