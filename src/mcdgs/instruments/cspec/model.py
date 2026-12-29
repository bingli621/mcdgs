"""The CSPEC instrument and its control parameters."""

from dataclasses import dataclass, replace
from typing import Annotated

from mcdgs.core import Beamline, CtrlParams, Instrument, ParamDict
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
from mcdgs.core.components.sources.ess import ESS_SOURCE_FREQUENCY
from mcdgs.instruments.disk_chopper import chopper_instr_params

from .choppers import chopper, chopper_timings, masked_chopper_train
from .detectors import detector_panels
from .guides.bender import guides_bender
from .guides.exchanger import arm_guide_exchanger, guide_10_01, nose_horizontal, nose_vertical
from .guides.frame import arm_iscs
from .guides.straight import guides_straight, sample_pos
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
    ) -> Beamline:
        """Create the components of CSPEC, in beam order.

        ``lambda0`` gives the source and the time and wavelength monitors, all but the source
        monitor, their band, :func:`.sources.wavelength_band`. The source has the chopper train
        that masks it, unless ``nu_mc`` is 0, which parks the choppers.
        """
        to_gap_bbg, to_bwc1, to_bwc2, to_gap_bwfa, to_end_of_bender = guides_bender()
        to_bwc3, to_psc, to_mc, to_guide_exchanger = guides_straight()
        # the source simulates the band of lambda0, and the time and wavelength monitors span it
        band = wavelength_band(ctrl_params.lambda0)

        beamline = Beamline()
        # in beam order: get_upstream_guide_of(None) is the last guide set so far, the one in front
        # of the chopper
        beamline.origin = Progress_bar(at=[0, 0, 0])
        # the choppers that mask it are given at the end, once they are set
        beamline.source = source(*band, choppers=[], mask="source_masked")
        # the frame of the sheet, which every guide and gap hangs off
        beamline.arm_iscs = arm_iscs()
        beamline.source_monitor = source_monitor()  # the entrance of W03-01-011, the widest band
        # the S-bender
        beamline.append_components(to_gap_bbg)
        beamline.beam_monitor = beam_monitor(lambda_limits=band)
        beamline.append_components(to_bwc1)
        beamline.bw1 = chopper("bw1", beamline.get_upstream_guide_of(None))
        beamline.append_components(to_bwc2)
        beamline.bw2 = chopper("bw2", beamline.get_upstream_guide_of(None))
        beamline.append_components(to_gap_bwfa)
        beamline.bwfa_monitor = bwfa_monitor(lambda_limits=band)
        beamline.append_components(to_end_of_bender)
        # the straight guides
        beamline.append_components(to_bwc3)
        beamline.bw3 = chopper("bw3", beamline.get_upstream_guide_of(None))
        beamline.append_components(to_psc)
        beamline.ps1 = chopper("ps1", beamline.get_upstream_guide_of(None))
        beamline.ps2 = chopper("ps2", beamline.get_upstream_guide_of(None))
        beamline.psc_monitor = psc_monitor(lambda_limits=band)
        beamline.append_components(to_mc)
        beamline.rrm = chopper("rrm", beamline.get_upstream_guide_of(None))
        beamline.mc1 = chopper("mc1", beamline.get_upstream_guide_of(None))
        beamline.mc2 = chopper("mc2", beamline.get_upstream_guide_of(None))
        beamline.mc_monitor = mc_monitor(lambda_limits=band)
        beamline.append_components(to_guide_exchanger)
        # the guide exchanger: the unfocused guide or the focusing nose
        beamline.arm_guide_exchanger = arm_guide_exchanger()
        beamline.guide_10_01 = guide_10_01(when="focused==0")
        beamline.nose_vertical = nose_vertical(when="focused==1")
        beamline.nose_horizontal = nose_horizontal(when="focused==1")
        # sample position, and the beam reaching it
        beamline.sample_pos = sample_pos()
        beamline.sample_monitor = sample_monitor(lambda_limits=band)
        beamline.place_sample(sample)
        # detectors: the direct beam passes between the two panels closest to it
        beamline.append_components(detector_panels())

        if ctrl_params.nu_mc != 0:  # parked choppers do not mask the source
            beamline.source = replace(
                beamline.source, choppers=masked_chopper_train(beamline.choppers)
            )
        return beamline

    @property
    def _all_instr_params(self) -> ParamDict:
        """McStas instrument parameters.

        Whether the source is masked, the choice of guide exchanger, the rotation of the
        goniometer, and the frequency and delay of each chopper, from
        :meth:`_chopper_instr_params`.
        """
        return ParamDict(
            **self.ctrl_params.to_instr_params("source_masked", "focused", "omega"),
            **self._chopper_instr_params(),
        )

    def _chopper_instr_params(self) -> ParamDict:
        """Return the McStas instrument parameters of the choppers.

        The frequency, delay and park angle of each chopper, computed from ``lambda0``,
        ``nu_mc``, ``n``, ``t0_offset`` and ``bw3_delay`` with :func:`.chopper_timings`.

        Returns
        -------
        :
            ``nu_<name>``, ``delay_<name>`` and ``park_<name>`` of each chopper, in beam order.

        Raises
        ------
        ValueError
            If ``lambda0`` is ``None`` while ``nu_mc`` is not 0: turning choppers have no
            wavelength to be phased to.
        """
        p = self.ctrl_params
        timings = chopper_timings(
            p.lambda0, p.nu_mc, p.n, ESS_SOURCE_FREQUENCY, p.t0_offset, p.bw3_delay
        )
        return chopper_instr_params(timings)
