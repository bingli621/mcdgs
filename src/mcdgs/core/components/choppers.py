"""Choppers: NXdisk_chopper, and the design and the timing of a disk it is built from.

:class:`Disk` is not a component: it holds what a disk is and where it sits, its slits, its size
and the gap it turns in. An instrument describes its disks with it and builds an
:class:`NXdisk_chopper` from each. :class:`ChopperTiming` holds how fast a disk turns and when,
or where it is parked.
"""

from dataclasses import dataclass, field
from typing import Any, NamedTuple, Self

from .base import Component


@dataclass(kw_only=True, repr=False)  # repr: Component's
class NXdisk_chopper(Component):
    """A disk chopper with arbitrary openings, as McStas ``NXdisk_chopper``.

    Name and instance keywords (``name``, ``at``, ...) are as in :class:`.Component`.

    Parameters
    ----------
    slit_edges:
        Opening and closing edge of each slit from the disk's zero mark, in pairs, increasing,
        in deg. McStas's ``n_edges`` is computed from it. Empty by default: a disk without
        slits.
    radius:
        Outer radius of the disk in m.
    yheight:
        Radial clearance of the openings across the whole window in m. 0 reaches the spindle.
    xwidth:
        Chord width of the beam window in m. 0 leaves the opening unrestricted.
    nu:
        Signed rotation frequency in Hz. 0 parks the disk at ``park_angle``.
    delay:
        Time at which the disk's zero mark is on the beam, in s.
    park_angle:
        Where the zero mark stands while parked, in deg. Only read when ``nu`` is 0.
    beam_angle:
        Where the beam crosses the disk from the zero mark, in the sense of ``slit_edges``, in
        deg. 0 puts the beam at the top of the disk, 180 hangs the disk above the beam.
    zero_angle:
        Angle from the component's +y axis to the top-dead-center pickup, in deg.
    jitter:
        Timing jitter applied to each ray, in s.
    abs_out:
        If positive, rays that miss the disk entirely are absorbed.
    verbose:
        Output level: -1 silent, 0 errors, 1 warnings, 2 info, 3 details.

    Notes
    -----
    ``slit_edges`` is required, as in McStas. Every default is McStas's.

    Examples
    --------
    >>> chopper = NXdisk_chopper(name="chopper", slit_edges=[-10, 10], nu="f", delay=0.1)
    >>> parameters = chopper.mcstas_parameters()
    >>> parameters["slit_edges"], parameters["n_edges"], parameters["nu"]
    ([-10, 10], 2, 'f')
    """

    slit_edges: list[float] = field(default_factory=list)
    radius: float = 0.35
    yheight: float = 0
    xwidth: float = 0
    nu: float | str = 0
    delay: float | str = 0
    park_angle: float | str = 0
    beam_angle: float | str = 0
    zero_angle: float = 0
    jitter: float = 0
    abs_out: int = 0
    verbose: int = 0

    def mcstas_parameters(self) -> dict[str, Any]:
        """Return the McStas parameters, with the number of edges.

        Returns
        -------
        :
            The fields, plus ``n_edges``.
        """
        return super().mcstas_parameters() | {"n_edges": len(self.slit_edges)}


@dataclass(frozen=True, kw_only=True)
class Disk:
    """The design of one chopper disk, placed in a gap at an arm.

    Attributes
    ----------
    slits:
        Center and width of each slit, in deg: the center from the disk's zero mark.
    radius:
        Outer radius of the disk, in m.
    beam_angle:
        Where the beam crosses the disk from its zero mark, in deg: 0 puts the axle below the
        guide, 180 above it.
    zero_angle:
        Angle from the +y axis of the disk to its top-dead-center pickup, in deg.
    slit_height:
        Radial height of the slits, in m.
    gap_arm:
        The arm that places the disk: at the entrance of its gap, or at the disk itself.
    gap_z:
        Distance of that arm from the moderator along the beam axis, in m.
    z:
        Distance of the disk from that arm, in m.
    """

    slits: tuple[tuple[float, float], ...]
    radius: float
    beam_angle: float
    zero_angle: float
    slit_height: float
    gap_arm: str
    gap_z: float
    z: float

    @property
    def slit_edges(self) -> tuple[float, ...]:
        """Opening and closing edge of each slit from the disk's zero mark, in deg."""
        return tuple(edge for c, w in self.slits for edge in (c - w / 2, c + w / 2))

    @property
    def distance(self) -> float:
        """Distance of the disk from the moderator along the beam axis, in m: its flight path."""
        return self.gap_z + self.z

    def phase(self, slit: int = 0) -> float:
        """Compute the angle the disk turns past its zero mark to put a slit on the beam.

        Parameters
        ----------
        slit:
            Index of the slit in ``slits``; the first by default.

        Returns
        -------
        :
            Angle from the center of the slit to ``beam_angle``, in [0, 360) deg.

        Examples
        --------
        >>> disk = Disk(
        ...     slits=((0, 20), (125, 35)), radius=0.35, beam_angle=180, zero_angle=0,
        ...     slit_height=0.1, gap_arm="arm_psc", gap_z=107.9, z=0.05,
        ... )
        >>> disk.phase(), disk.phase(1)
        (180.0, 55.0)
        """
        center, _ = self.slits[slit]
        return float((self.beam_angle - center) % 360)


class ChopperTiming(NamedTuple):
    """The timing of one chopper, as the instrument parameters of its ``NXdisk_chopper``.

    Attributes
    ----------
    nu:
        Signed rotation frequency, in Hz. 0 parks the disk.
    delay:
        Time at which the disk's zero mark is on the beam, in s. 0 while parked.
    park_angle:
        Where the zero mark stands while parked, in deg. 0 while turning, where
        ``NXdisk_chopper`` does not read it.
    """

    nu: float
    delay: float
    park_angle: float = 0.0

    @classmethod
    def turning(cls, nu: float, on_beam: float, phase: float) -> Self:
        """Time a turning disk to have a slit centered on the beam at a given time.

        Parameters
        ----------
        nu:
            Signed rotation frequency, in Hz, not 0.
        on_beam:
            Time at which the slit is centered on the beam, in s.
        phase:
            The angle from the zero mark to the slit, as :meth:`Disk.phase` gives it, in deg. The
            zero mark passes the beam earlier, by the time the disk takes to turn by it.

        Examples
        --------
        >>> ChopperTiming.turning(nu=10.0, on_beam=0.1, phase=180.0)
        ChopperTiming(nu=10.0, delay=0.05, park_angle=0.0)
        """
        return cls(nu=nu, delay=on_beam - phase / (360 * nu))

    @classmethod
    def parked(cls, phase: float) -> Self:
        """Park a disk with a slit on the beam.

        Parameters
        ----------
        phase:
            The angle from the zero mark to the slit, as :meth:`Disk.phase` gives it, in deg.
        """
        return cls(nu=0.0, delay=0.0, park_angle=phase)
