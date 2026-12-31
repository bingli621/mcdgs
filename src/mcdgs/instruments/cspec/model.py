"""The CSPEC instrument and its control parameters."""

from dataclasses import dataclass
from typing import Annotated

from mcdgs.core import CtrlParams, Instrument, ParamDict
from mcdgs.core.components import (
    Arm,
    Component,
    FlatEllipse_finite_mirror,
    Guide_gravity,
    Monitor_nD,
    NXdisk_chopper,
    Polygon_ESS_butterfly,
    Progress_bar,
)
from mcdgs.core.components.choppers import chopper_instr_params, choppers_from_disks
from mcdgs.core.components.sources.chopper_train import chopper_train
from mcdgs.core.components.sources.ess import ESS_SOURCE_FREQUENCY

from .choppers import DISKS, chopper_timings
from .detectors import detector_panels
from .guides.bender import funnel, s_bender
from .guides.exchanger import guide_exchanger
from .guides.frame import arm_iscs, chain
from .guides.straight import focusing_ellipse, opening_ellipse, straight, vertical_ellipse
from .monitors import (
    beam_monitor,
    bwfa_monitor,
    mc_monitor,
    psc_monitor,
    sample_monitor,
    source_monitor,
)
from .sources import source, wavelength_band


@dataclass(frozen=True)
class CSPECCtrlParams(CtrlParams):
    """Control parameters of CSPEC.

    Frozen: change them with ``CSPEC.update_ctrl_params``. Each field is annotated with its unit
    and comment.

    Parameters
    ----------
    t0_offset:
        Time from the start of the pulse at which the neutrons the choppers are phased to leave
        the moderator, in s.
    lambda0:
        Central wavelength, in Å. ``None`` is the white beam: the source simulates the whole
        of ``L_MIN`` to ``L_MAX``. The choppers then have no wavelength to be phased to, so
        ``nu_mc`` must be 0, which parks them.
    nu_mc:
        Frequency of the monochromatic choppers, in Hz. The pulse-shaping choppers turn at half
        of it, so it is a multiple of 28 Hz: each chopper then turns a whole number of times per
        source period, and every pulse finds it in the same place. 0 parks every chopper, the
        bandwidth choppers too, on its first slit.
    n:
        The RRM chopper turns at ``nu_mc / n``, a multiple of 14 Hz for the same reason.
    bw3_delay:
        Delay added to that of the bandwidth chopper ``bw3``, in s.
    omega:
        Goniometer rotation about +y, in deg.
    focused:
        True uses the focusing nose in the guide exchanger, False the unfocused guide W03-10-01.
    source_masked:
        True masks the source, :func:`.sources.source`, by the eight choppers, for many
        more neutrons through them per ray; False emits every ray of ``ESS_butterfly``. Not with
        ``nu_mc`` 0: the mask needs the choppers turning.

    Raises
    ------
    ValueError
        If ``nu_mc`` is not a multiple of 28 Hz, if ``n`` is not positive or ``nu_mc / n`` not a
        multiple of 14 Hz, or if ``source_masked`` is True while ``nu_mc`` is 0.
    """

    t0_offset: Annotated[
        float, "s", "time added to choppers shifting to middle of the long pulse"
    ] = 1.7e-3

    lambda0: Annotated[float | None, "Å", "central wavelength"] = 3.0
    nu_mc: Annotated[float, "Hz", "frequency of the monochromatic choppers"] = 224.0
    n: Annotated[int, "", "the RRM chopper turns at nu_mc / n"] = 1
    bw3_delay: Annotated[float, "s", "delay added to that of chopper bw3"] = 0.0

    omega: Annotated[float, "deg", "rotation of the goniometer about +Y"] = 0.0
    focused: Annotated[bool, "", "focusing nose = 1, unfocused guide = 0"] = False

    source_masked: Annotated[bool, "", "source masked = 1, not = 0"] = False

    def __post_init__(self) -> None:
        # whole turns per source period, or the next pulse finds the choppers in another place
        mc_turns = self.nu_mc / ESS_SOURCE_FREQUENCY
        if mc_turns % 2 != 0:  # the pulse-shaping choppers turn half as often
            raise ValueError(
                f"nu_mc is {self.nu_mc} Hz: it must be a multiple of {2 * ESS_SOURCE_FREQUENCY} Hz"
            )
        if self.n <= 0 or mc_turns % self.n != 0:
            raise ValueError(
                f"n is {self.n}: it must be positive, and nu_mc / n a multiple of "
                f"{ESS_SOURCE_FREQUENCY} Hz"
            )
        # the masked source emits where the choppers open as they turn: parked, they do not
        if self.source_masked and self.nu_mc == 0:
            raise ValueError("nu_mc 0 parks the choppers, and the masked source needs them turning")


class CSPEC(Instrument):
    """The CSPEC instrument.

    Parameters
    ----------
    ctrl_params:
        Control parameters, :class:`CSPECCtrlParams`.
    sample:
        The sample, if any, as :class:`.Instrument` takes it. It goes after the monitors at
        ``sample_pos``.

    Notes
    -----
    The source is :func:`.sources.source`, ``Polygon_ESS_butterfly``, masked by the eight
    choppers. The instrument parameter ``source_masked`` switches its mask on or off, so a run
    can switch it without building the instrument again; off, every ray is that of
    ``ESS_butterfly``. McStas cannot hold both components in one instrument: they define the
    same functions.
    """

    name = "CSPEC"  # the McStas instrument name
    summary = "the cold chopper spectrometer at ESS"
    default_ctrl_params = CSPECCtrlParams()

    # the classes of the main components, for mypy and the editor
    origin: Progress_bar
    source: Polygon_ESS_butterfly
    arm_iscs: Arm
    source_monitor: Monitor_nD
    beam_monitor: Monitor_nD
    bw1: NXdisk_chopper
    bw2: NXdisk_chopper
    bwfa_monitor: Monitor_nD
    bw3: NXdisk_chopper
    ps1: NXdisk_chopper
    ps2: NXdisk_chopper
    psc_monitor: Monitor_nD
    rrm: NXdisk_chopper
    mc1: NXdisk_chopper
    mc2: NXdisk_chopper
    mc_monitor: Monitor_nD
    arm_guide_exchanger: Arm
    guide_10_01: Guide_gravity
    nose_vertical: FlatEllipse_finite_mirror
    nose_horizontal: FlatEllipse_finite_mirror
    sample_monitor: Monitor_nD

    def create_components(
        self, ctrl_params: CSPECCtrlParams, sample: Component | None = None
    ) -> dict[str, Component]:
        """Create the components of CSPEC, in beam order.

        ``lambda0`` gives the source and the time and wavelength monitors, all but the source
        monitor, their band, :func:`.sources.wavelength_band`. The source has the chopper train
        that masks it, of the disks that turn: their frequencies ``nu_<name>`` are not 0.
        """
        band = wavelength_band(ctrl_params.lambda0)
        # the guide, in sections, up to the sample position: each section starts with its own arm
        sections = chain(
            funnel=funnel(),
            s_bender=s_bender(),
            opening_ellipse=opening_ellipse(),
            straight=straight(),
            vertical_ellipse=vertical_ellipse(),
            focusing_ellipse=focusing_ellipse(),
            guide_exchanger=guide_exchanger(),
        )
        guide = {name: component for section in sections for name, component in section.items()}
        # each disk has a beam window as wide as the exit of the guide in front of it
        choppers = choppers_from_disks(DISKS, guide)
        nu = self.create_instr_params(ctrl_params).numbers()
        train = chopper_train(
            [
                (chopper, DISKS[name].distance)
                for name, chopper in choppers.items()
                if nu[f"nu_{name}"] != 0  # a parked disk does not mask the source
            ]
        )
        # what stands in each gap of the guide, after its arm: a chopper, a monitor or both
        in_gaps: dict[str, dict[str, Component]] = {
            "arm_gap_bbg": {"beam_monitor": beam_monitor(band)},
            "arm_gap_bwfa": {"bwfa_monitor": bwfa_monitor(band)},
            **{f"arm_{name}": {name: chopper} for name, chopper in choppers.items()},
        }
        in_gaps["arm_ps2"]["psc_monitor"] = psc_monitor(band)
        in_gaps["arm_mc2"]["mc_monitor"] = mc_monitor(band)
        beam: dict[str, Component] = {}
        for name, component in guide.items():
            beam |= {name: component, **in_gaps.get(name, {})}
        return {
            "origin": Progress_bar(at=[0, 0, 0]),
            "source": source(*band, choppers=train, mask="source_masked"),
            # the frame of the sheet, in which it gives every guide and gap
            "arm_iscs": arm_iscs(),
            "source_monitor": source_monitor(),  # the entrance of W03-01-011, the widest band
            **beam,
            # the beam reaching the sample position
            "sample_monitor": sample_monitor(band),
            **self.place_sample(sample),
            # detectors: the direct beam passes between the two panels closest to it
            **detector_panels(),
        }

    def create_instr_params(self, ctrl_params: CSPECCtrlParams) -> ParamDict:
        """Create the McStas instrument parameters.

        Whether the source is masked, the choice of guide exchanger, the rotation of the
        goniometer, and the frequency, delay and park angle of each chopper, computed from
        ``lambda0``, ``nu_mc``, ``n``, ``t0_offset`` and ``bw3_delay`` with
        :func:`.chopper_timings`.

        Raises
        ------
        ValueError
            If ``lambda0`` is ``None`` while ``nu_mc`` is not 0: turning choppers have no
            wavelength to be phased to.
        """
        p = ctrl_params
        timings = chopper_timings(
            p.lambda0, p.nu_mc, p.n, ESS_SOURCE_FREQUENCY, p.t0_offset, p.bw3_delay
        )
        return ParamDict(
            **p.to_instr_params("source_masked", "focused", "omega"),
            **chopper_instr_params(timings),
        )
