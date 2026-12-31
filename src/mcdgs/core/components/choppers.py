"""Choppers: NXdisk_chopper, and the design and the timing of a disk it is built from.

:class:`Disk` is not a component: it holds what a disk is and where it sits, its slits, its size
and the gap it turns in. An instrument describes its disks with it and builds an
:class:`NXdisk_chopper` from each. :meth:`Disk.timing` gives its :class:`ChopperTiming`: how fast
the disk turns and when, or where it is parked. :func:`choppers_from_disks` creates the choppers of
an instrument from its disks, and :func:`chopper_instr_params` the instrument parameters that turn or
park them.
"""

from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any, NamedTuple

from ..params import Param, ParamDict
from .base import Component
from .optics import Guide_gravity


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
        Time at which the disk's zero mark is at the pickup, in s: the disk angle ``beam_angle`` is
        then on the beam.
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


class ChopperTiming(NamedTuple):
    """The timing of one chopper, as the instrument parameters of its ``NXdisk_chopper``.

    Attributes
    ----------
    nu:
        Signed rotation frequency, in Hz. 0 parks the disk.
    delay:
        Time at which the disk's zero mark is at the pickup, in s: the disk angle ``beam_angle`` is
        then on the beam. 0 while parked.
    park_angle:
        Where the zero mark stands while parked, in deg. 0 while turning, where
        ``NXdisk_chopper`` does not read it.
    """

    nu: float
    delay: float
    park_angle: float = 0.0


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

    def timing(
        self, nu: float, neutron_arrival_time: float = 0.0, slit_in_use: int = 0
    ) -> ChopperTiming:
        """Time the disk to have a slit centered on the beam as neutrons arrive, or park it there.

        ``NXdisk_chopper`` has the disk angle ``beam_angle`` minus the turn of the disk on the beam,
        so the slit is there once the disk has turned by the angle from the center of the slit to
        ``beam_angle``.

        Parameters
        ----------
        nu:
            Signed rotation frequency, in Hz. 0 parks the disk with the slit on the beam.
        neutron_arrival_time:
            Time at which the neutrons arrive at the disk, in s: the slit is then centered on the
            beam. Not used with ``nu`` 0.
        slit_in_use:
            Index of the slit in ``slits``; the first by default.

        Returns
        -------
        :
            The timing, with that angle, in [0, 360) deg, as the ``park_angle`` of a parked disk.

        Examples
        --------
        >>> disk = Disk(
        ...     slits=((0, 20), (125, 35)), radius=0.35, beam_angle=180, zero_angle=0,
        ...     slit_height=0.1, gap_arm="arm_psc", gap_z=107.9, z=0.05,
        ... )
        >>> disk.timing(nu=10.0, neutron_arrival_time=0.1)
        ChopperTiming(nu=10.0, delay=0.05, park_angle=0.0)
        >>> disk.timing(nu=0, slit_in_use=1)
        ChopperTiming(nu=0.0, delay=0.0, park_angle=55.0)
        """
        center, _ = self.slits[slit_in_use]
        turn = float((self.beam_angle - center) % 360)  # deg
        if nu == 0:
            return ChopperTiming(nu=0.0, delay=0.0, park_angle=turn)
        return ChopperTiming(nu=nu, delay=neutron_arrival_time - turn / (360 * nu))


def choppers_from_disks(
    disks: Mapping[str, Disk], guides: Mapping[str, Component]
) -> dict[str, NXdisk_chopper]:
    """Create the choppers of an instrument, each in its gap.

    Each has a beam window, passes the neutrons outside the disk, and takes its timing, with a park
    angle, from instrument parameters. An instrument whose choppers differ, such as LET, creates its
    own.

    Parameters
    ----------
    disks:
        The design of each disk, by name, such as ``"ps1"``.
    guides:
        The guides and the arms of the gaps, in beam order. The beam window of a disk is as wide as
        the exit of the last guide in front of its arm.

    Returns
    -------
    :
        New choppers, by name, each relative to the arm of its gap. The frequency, delay and park
        angle are the instrument parameters ``nu_<name>``, ``delay_<name>`` and ``park_<name>``.
    """
    names = list(guides)
    choppers = {}
    for name, disk in disks.items():
        upstream = [guides[n] for n in names[: names.index(disk.gap_arm)]]
        exit_widths = [float(c.w2) for c in upstream if isinstance(c, Guide_gravity)]
        choppers[name] = NXdisk_chopper(
            slit_edges=list(disk.slit_edges),
            radius=disk.radius,
            yheight=disk.slit_height,
            xwidth=exit_widths[-1],
            nu=f"nu_{name}",
            delay=f"delay_{name}",
            park_angle=f"park_{name}",
            beam_angle=disk.beam_angle,
            zero_angle=disk.zero_angle,
            abs_out=0,
            verbose=1,
            at=[0, 0, disk.z],
            relative=disk.gap_arm,
        )
    return choppers


def chopper_instr_params(timings: Mapping[str, ChopperTiming]) -> ParamDict:
    """Return the instrument parameters of the choppers of :func:`choppers_from_disks`.

    Parameters
    ----------
    timings:
        The timing of each chopper, by name.

    Returns
    -------
    :
        ``nu_<name>``, ``delay_<name>`` and ``park_<name>`` of each chopper, in the order of
        ``timings``.
    """
    params = ParamDict()
    for name, timing in timings.items():
        params[f"nu_{name}"] = Param(timing.nu, "Hz", f"rotation frequency of chopper {name}")
        params[f"delay_{name}"] = Param(timing.delay, "s", f"delay of chopper {name}")
        params[f"park_{name}"] = Param(timing.park_angle, "deg", f"park angle of chopper {name}")
    return params
