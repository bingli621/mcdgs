"""The choppers of the ESS instruments: what T-Rex and CSPEC share.

Each instrument has the design of its disks, a :class:`.Disk` each, and computes their timing, a
:class:`.ChopperTiming` each. Here they become McStas: :func:`choppers_from_disks` creates the
``NXdisk_chopper`` of each disk, and :func:`chopper_instr_params` the instrument parameters that
turn or park it.
"""

from collections.abc import Mapping

from mcdgs.core import Param, ParamDict
from mcdgs.core.components import Component, Guide_gravity, NXdisk_chopper
from mcdgs.core.components.choppers import ChopperTiming, Disk


def choppers_from_disks(
    disks: Mapping[str, Disk], guides: Mapping[str, Component]
) -> dict[str, NXdisk_chopper]:
    """Create the choppers of an instrument, each in its gap.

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
