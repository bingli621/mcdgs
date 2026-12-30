"""The choppers of CSPEC and their timing.

:func:`chopper` creates one disk by name. The disks take their frequency ``nu``, their delay and
their ``park_angle`` from the instrument parameters ``nu_<name>``, ``delay_<name>`` and
``park_<name>``, which :func:`chopper_timings` computes from the central wavelength and the
frequencies of the monochromatic and the RRM choppers. A frequency of 0 of the monochromatic
choppers parks every disk on its first slit.

Each disk turns at its own arm, ``arm_<name>``, which :mod:`.guides.bender` and
:mod:`.guides.straight` place in the gaps of the guide, with its flight path from the moderator.
CSPEC_nl-specs_1.E.xlsx does not describe the disks themselves. What is marked "Instrument paper" is
from P. P. Deen et al., Rev. Sci. Instrum. 92, 105104 (2021), https://doi.org/10.1063/5.0059907.

Each disk's slits are centered on angles from its zero mark. A disk whose axle is above the beam
has it at ``beam_angle`` 180, one whose axle is below at 0. :meth:`.Disk.phase` is the
angle the disk turns past its zero mark to put the center of its first slit on the beam.

Each disk has a beam window as wide as the exit of the guide in front of it, on the source
side, which the instrument gives :func:`chopper`.

:data:`DISKS` describes the design of each disk as a :class:`.Disk`, with its flight path.
"""

from collections.abc import Mapping

from mcdgs.core import speed_from_wavelength
from mcdgs.core.components import Component, NXdisk_chopper
from mcdgs.core.components.choppers import ChopperTiming, Disk
from mcdgs.core.components.sources.chopper_train import ChopperTrainParameters, chopper_train
from mcdgs.instruments.disk_chopper import chopper_from_disk

from .guides.bender import BW1_PATH, BW2_PATH
from .guides.straight import BW3_PATH, MC1_PATH, MC2_PATH, PS1_PATH, PS2_PATH, RRM_PATH

DISK_RADIUS = 0.35  # m, Instrument paper
SLIT_HEIGHT = 0.1  # FIXME, not in CSPEC_nl-specs_1.E.xlsx, in m

# the frequency of the pulse-shaping choppers over that of the monochromatic ones, see
# chopper_timings. Instrument paper
PSC_FREQUENCY_RATIO = 0.5


# the eight disks, in beam order
DISKS: dict[str, Disk] = {
    "bw1": Disk(
        slits=((0, 40.7),),  # Instrument paper
        radius=DISK_RADIUS,
        beam_angle=180,  # FIXME, not in CSPEC_nl-specs_1.E.xlsx
        zero_angle=0,
        slit_height=SLIT_HEIGHT,
        gap_arm="arm_bw1",
        gap_z=BW1_PATH,  # distance 14.93342
        z=0,
    ),
    "bw2": Disk(
        slits=((0, 41.9),),  # Instrument paper
        radius=DISK_RADIUS,
        beam_angle=180,  # FIXME, not in CSPEC_nl-specs_1.E.xlsx
        zero_angle=0,
        slit_height=SLIT_HEIGHT,
        gap_arm="arm_bw2",
        gap_z=BW2_PATH,  # distance 20.45545
        z=0,
    ),
    "bw3": Disk(
        slits=((0, 193),),  # Instrument paper
        radius=DISK_RADIUS,
        beam_angle=180,  # FIXME, not in CSPEC_nl-specs_1.E.xlsx
        zero_angle=0,
        slit_height=SLIT_HEIGHT,
        gap_arm="arm_bw3",
        gap_z=BW3_PATH,  # distance 104.61213
        z=0,
    ),
    "ps1": Disk(
        # three slits: Instrument paper. Their width: FIXME, not in CSPEC_nl-specs_1.E.xlsx
        slits=((0, 24.23), (120, 24.23), (240, 24.23)),
        radius=DISK_RADIUS,
        beam_angle=180,  # FIXME, not in CSPEC_nl-specs_1.E.xlsx
        zero_angle=0,
        slit_height=SLIT_HEIGHT,
        gap_arm="arm_ps1",
        gap_z=PS1_PATH,  # distance 105.66872
        z=0,
    ),
    "ps2": Disk(
        # three slits: Instrument paper. Their width: FIXME, not in CSPEC_nl-specs_1.E.xlsx
        slits=((0, 24.23), (120, 24.23), (240, 24.23)),
        radius=DISK_RADIUS,
        beam_angle=0,  # FIXME, not in CSPEC_nl-specs_1.E.xlsx
        zero_angle=0,
        slit_height=SLIT_HEIGHT,
        gap_arm="arm_ps2",
        gap_z=PS2_PATH,  # distance 105.67872
        z=0,
    ),
    "rrm": Disk(
        # one slit: Instrument paper. Its width: FIXME, not in CSPEC_nl-specs_1.E.xlsx
        slits=((0, 4.45),),
        radius=DISK_RADIUS,
        beam_angle=0,  # FIXME, not in CSPEC_nl-specs_1.E.xlsx
        zero_angle=0,
        slit_height=SLIT_HEIGHT,
        gap_arm="arm_rrm",
        gap_z=RRM_PATH,  # distance 158.47993
        z=0,
    ),
    "mc1": Disk(
        # one slit: Instrument paper. Its width: FIXME, not in CSPEC_nl-specs_1.E.xlsx
        slits=((0, 4.45),),
        radius=DISK_RADIUS,
        beam_angle=180,  # FIXME, not in CSPEC_nl-specs_1.E.xlsx
        zero_angle=0,
        slit_height=SLIT_HEIGHT,
        gap_arm="arm_mc1",
        gap_z=MC1_PATH,  # distance 158.50404
        z=0,
    ),
    "mc2": Disk(
        # one slit: Instrument paper. Its width: FIXME, not in CSPEC_nl-specs_1.E.xlsx
        slits=((0, 4.45),),
        radius=DISK_RADIUS,
        beam_angle=0,  # FIXME, not in CSPEC_nl-specs_1.E.xlsx
        zero_angle=0,
        slit_height=SLIT_HEIGHT,
        gap_arm="arm_mc2",
        gap_z=MC2_PATH,  # distance 158.51404
        z=0,
    ),
}


def chopper_timings(
    lambda0: float | None,
    nu_mc: float,
    n: int,
    source_frequency: float,
    t0_offset: float,
    bw3_delay: float = 0.0,
) -> dict[str, ChopperTiming]:
    """Compute the timing of every chopper.

    The bandwidth choppers turn at the source frequency, the monochromatic choppers at ``nu_mc``,
    the pulse-shaping choppers at ``PSC_FREQUENCY_RATIO`` of it and the RRM chopper at
    ``nu_mc / n``. Both pairs are counter-rotating, their slit edges crossing the beam in opposite
    directions: ``ps2`` and ``mc2`` turn the same way as ``ps1`` and ``mc1``, from the other side of
    the beam, their axles below it where those of ``ps1`` and ``mc1`` are above. Each
    disk has its first slit centered on the beam when a neutron of wavelength ``lambda0``,
    leaving at ``t0_offset``, reaches it. ``bw3`` turns ``bw3_delay`` later still.

    ``nu_mc`` 0 parks every disk, the bandwidth choppers too: each stands still with its first
    slit on the beam, its zero mark turned by :meth:`.Disk.phase`. Nothing is then phased to
    a wavelength, so ``lambda0`` may be ``None``, and ``bw3_delay`` is not used.

    Parameters
    ----------
    lambda0:
        Central wavelength, in Å. ``None`` only with ``nu_mc`` 0.
    nu_mc:
        Frequency of the monochromatic choppers, in Hz. 0 parks every chopper.
    n:
        The RRM chopper turns at ``nu_mc / n``.
    source_frequency:
        Pulse frequency of the source, in Hz.
    t0_offset:
        Time from the start of the pulse at which the neutrons the choppers are phased to leave
        the moderator, in s.
    bw3_delay:
        Delay added to that of ``bw3``, in s.

    Returns
    -------
    :
        The timing of each chopper by name, in beam order.

    Raises
    ------
    ValueError
        If ``nu_mc`` is negative, or if ``lambda0`` is ``None`` while ``nu_mc`` is not 0.

    Examples
    --------
    >>> chopper_timings(None, 0.0, 1, 14, 0.0017)["bw1"]
    ChopperTiming(nu=0.0, delay=0.0, park_angle=180.0)
    """
    if nu_mc < 0:
        raise ValueError(f"nu_mc {nu_mc} is negative")
    if nu_mc == 0:
        return {name: ChopperTiming.parked(disk.phase()) for name, disk in DISKS.items()}
    if lambda0 is None:
        raise ValueError("lambda0 is None: the choppers have no wavelength to be phased to")
    nu_psc = PSC_FREQUENCY_RATIO * nu_mc
    nu = {
        "bw1": source_frequency,
        "bw2": source_frequency,
        "bw3": source_frequency,
        "ps1": nu_psc,
        "ps2": nu_psc,  # the same way, from below the beam: counter-rotating with ps1
        "rrm": nu_mc / n,
        "mc1": nu_mc,
        "mc2": nu_mc,  # the same way, from below the beam: counter-rotating with mc1
    }
    speed = speed_from_wavelength(lambda0)
    timings = {
        name: ChopperTiming.turning(
            nu[name], on_beam=t0_offset + disk.distance / speed, phase=disk.phase()
        )
        for name, disk in DISKS.items()
    }
    timings["bw3"] = timings["bw3"]._replace(delay=timings["bw3"].delay + bw3_delay)
    return timings


def chopper(name: str, upstream: Mapping[str, Component]) -> NXdisk_chopper:
    """Create a chopper.

    Parameters
    ----------
    name:
        Chopper name, such as ``"ps1"``: a key of :data:`DISKS`.
    upstream:
        The components in front of the disk, on the source side, in beam order: the beam window is
        as wide as the exit of the last guide of them. Without a guide, it is unrestricted.

    Returns
    -------
    :
        A new chopper, relative to its own arm, as :func:`.chopper_from_disk` creates it.
    """
    return chopper_from_disk(name, DISKS[name], upstream)


def masked_chopper_train(choppers: Mapping[str, NXdisk_chopper]) -> list[ChopperTrainParameters]:
    """Describe the disks to chopper-lib, as the masked source takes them.

    Parameters
    ----------
    choppers:
        The turning disks, by name, in beam order: the train does not say where a parked one
        stands. Their flight paths are those of :data:`DISKS`.

    Returns
    -------
    :
        One entry per disk, from :func:`.chopper_train`.
    """
    return chopper_train([(disk, DISKS[name].distance) for name, disk in choppers.items()])
