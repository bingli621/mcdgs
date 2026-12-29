"""The choppers of the ESS instruments: what T-Rex and CSPEC share.

Each instrument has the design of its disks, a :class:`.Disk` each, and computes their timing, a
:class:`.ChopperTiming` each. Here they become McStas: :func:`chopper_from_disk` creates the
``NXdisk_chopper`` of a disk, and :func:`chopper_instr_params` the instrument parameters that turn
or park it.
"""

from collections.abc import Mapping

from mcdgs.core import Param, ParamDict
from mcdgs.core.components import Component, Guide_gravity, NXdisk_chopper
from mcdgs.core.components.choppers import ChopperTiming, Disk


def chopper_from_disk(name: str, disk: Disk, upstream: Mapping[str, Component]) -> NXdisk_chopper:
    """Create the chopper of a disk, in its gap.

    Parameters
    ----------
    name:
        Chopper name, such as ``"ps1"``.
    disk:
        The design of the disk.
    upstream:
        The components in front of the disk, on the source side, in beam order: the beam window is
        as wide as the exit of the last guide of them. Without a guide, it is unrestricted.

    Returns
    -------
    :
        A new chopper, relative to the arm of its gap. Its frequency, delay and park angle are the
        instrument parameters ``nu_<name>``, ``delay_<name>`` and ``park_<name>``, and its beam
        window, ``xwidth``, is 0 if unrestricted.
    """
    exit_widths = [float(c.w2) for c in upstream.values() if isinstance(c, Guide_gravity)]
    return NXdisk_chopper(
        slit_edges=list(disk.slit_edges),
        radius=disk.radius,
        yheight=disk.slit_height,
        xwidth=exit_widths[-1] if exit_widths else 0.0,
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


def chopper_instr_params(timings: Mapping[str, ChopperTiming]) -> ParamDict:
    """Return the instrument parameters of the choppers of :func:`chopper_from_disk`.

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
