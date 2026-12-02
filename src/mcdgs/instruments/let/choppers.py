"""The choppers of LET and their timing, as LET_vanad.instr has them.

Five choppers, by ISIS's names: Chopper 1 and Chopper 5 are pairs of counter-rotating disks,
Chopper 2, 3 and 4 single disks. LET_vanad.instr models each disk as a ``DiskChopper``; here it
is the ``NXdisk_chopper`` that does the same:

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

The timing, from the incident energy ``ei`` (:func:`chopper_timings`): Chopper 1, 3, 4 and 5
open as the neutrons of ``ei`` that leave the moderator at ``pha_offset`` reach them. Chopper 5
turns at ``ch5_speed``, Chopper 4 at half of it, and Chopper 1 at a half or a quarter of it,
by the resolution ``res``, which also sets the slit of Chopper 5 (:data:`RESOLUTIONS`). Chopper
3 turns at ``ch3_speed``. Chopper 2 turns at 10 Hz, with the source, and takes its delay from
``ch2_phase``.
"""

import math
from dataclasses import dataclass
from typing import NamedTuple

from mcdgs.core import speed_from_energy
from mcdgs.core.components import NXdisk_chopper
from mcdgs.core.components.choppers import Disk

from .layout import CH1_5_HALFGAP, L_CH1, L_CH2, L_CH3, L_CH4, L_CH5, distance

JITTER = 7e-7  # s, of every disk
CH2_SPEED = 10.0  # Hz, Chopper 2
CH2_OFFSET = 14500.0  # µs, added to ch2_phase for the delay of Chopper 2
US_PER_S = 1e6  # µs in a second


class Resolution(NamedTuple):
    """What a resolution setting of LET sets.

    Attributes
    ----------
    ch5_slit:
        Chord width of the slit of Chopper 5 where the beam crosses, in m.
    ch1_divisor:
        Chopper 1 turns at ``ch5_speed / ch1_divisor``.
    """

    ch5_slit: float
    ch1_divisor: int


# by ``res``: high resolution, intermediate and high flux
RESOLUTIONS = {
    "HR": Resolution(ch5_slit=0.015, ch1_divisor=2),
    "I": Resolution(ch5_slit=0.02, ch1_divisor=4),
    "HF": Resolution(ch5_slit=0.028, ch1_divisor=4),
}


@dataclass(frozen=True, kw_only=True)
class LETDisk(Disk):
    """The design of one chopper disk of LET: a :class:`.Disk` phased on its first slit.

    Every disk is placed from ``origin``: ``gap_z`` is 0 and ``z`` its distance.
    """

    def phase(self) -> float:
        """Compute the angle the disk turns past its zero mark to put its first slit on the beam.

        Returns
        -------
        :
            Angle from the center of the first slit to ``beam_angle``, in [0, 360) deg.
        """
        center, _ = self.slits[0]
        return float((self.beam_angle - center) % 360)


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


def disks(res: str) -> dict[str, LETDisk]:
    """Return the design of the seven disks, by name, in beam order.

    Parameters
    ----------
    res:
        Resolution, a key of :data:`RESOLUTIONS`: it sets the slit of Chopper 5.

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
    ch5_slit = RESOLUTIONS[res].ch5_slit
    return {
        "chopper1_disk1": _disk(6, 0.056, 0.350, 0.095, 0, distance(L_CH1, -CH1_5_HALFGAP)),
        "chopper1_disk2": _disk(6, 0.056, 0.350, 0.095, 180, distance(L_CH1, CH1_5_HALFGAP)),
        "chopper2": _disk(1, 0.79, 0.600, 0.107, 0, L_CH2),
        "chopper3": _disk(2, 0.045, 0.340, 0.090, 0, L_CH3),
        "chopper4": _disk(6, 0.045, 0.338, 0.090, 0, L_CH4),
        "chopper5_disk1": _disk(1, ch5_slit, 0.350, 0.06, 0, distance(L_CH5, -CH1_5_HALFGAP)),
        "chopper5_disk2": _disk(1, ch5_slit, 0.350, 0.06, 180, distance(L_CH5, CH1_5_HALFGAP)),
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
    ei: float, res: str, ch3_speed: float, ch5_speed: float, ch2_phase: float, pha_offset: float
) -> dict[str, ChopperTiming]:
    """Compute the timing of every disk, as LET_vanad.instr does.

    Parameters
    ----------
    ei:
        Incident energy, in meV, the choppers are phased to.
    res:
        Resolution, a key of :data:`RESOLUTIONS`: Chopper 1 turns at ``ch5_speed`` over its
        ``ch1_divisor``.
    ch3_speed:
        Frequency of Chopper 3, in Hz.
    ch5_speed:
        Frequency of Chopper 5, in Hz; Chopper 4 turns at half of it.
    ch2_phase:
        Phase of Chopper 2, in µs: its delay is ``ch2_phase + CH2_OFFSET``.
    pha_offset:
        Time at which the neutrons of ``ei`` leave the moderator, in s, for Chopper 1, 3, 4
        and 5.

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
    >>> timings["chopper1_disk1"].nu, round(timings["chopper2"].delay, 6)
    (50.0, 0.1095)
    """
    if ei <= 0:
        raise ValueError(f"ei {ei} meV is not positive")
    designs = disks(res)  # also checks res
    v_foc = speed_from_energy(ei)  # m/s, of the neutrons of ei
    ch1_speed = ch5_speed / RESOLUTIONS[res].ch1_divisor
    speeds = {
        "chopper1_disk1": ch1_speed,
        "chopper1_disk2": ch1_speed,
        "chopper2": CH2_SPEED,
        "chopper3": ch3_speed,
        "chopper4": ch5_speed / 2,
        "chopper5_disk1": ch5_speed,
        "chopper5_disk2": ch5_speed,
    }
    timings = {}
    for name, disk in designs.items():
        if name == "chopper2":  # its own phase, in µs
            on_beam = (ch2_phase + CH2_OFFSET) / US_PER_S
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
        Disk name, such as ``"chopper5_disk1"``: a key of :func:`disks`.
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
