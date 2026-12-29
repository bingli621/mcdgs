"""The T-Rex instrument and its control parameters."""

from dataclasses import dataclass, replace
from typing import Annotated

from mcdgs.core import Beamline, CtrlParams, Instrument, ParamDict
from mcdgs.core.components import (
    Arm,
    Beamstop,
    Component,
    Guide_gravity,
    Monitor_nD,
    NXdisk_chopper,
    Pol_bender,
    Polygon_ESS_butterfly,
    Progress_bar,
    Slit,
)
from mcdgs.core.components.sources.ess import ESS_SOURCE_FREQUENCY
from mcdgs.instruments.disk_chopper import chopper_instr_params

from .choppers import Mode, chopper, chopper_timings, masked_chopper_train
from .detectors import banana_detector
from .guides.bispectral import BENDER_ROTATION, arm_guide_4, bender, guide_4a, guide_4b
from .guides.curve import guides_curve
from .guides.extraction import guides_extraction
from .guides.straight import guides_straight, sample_pos, slit_mc
from .monitors import (
    beam_monitor,
    beamstop,
    beamstop_monitor,
    pre_sample_monitor,
    sample_monitor,
    source_monitor,
)
from .sources import source, wavelength_band


@dataclass(frozen=True)
class TRexCtrlParams(CtrlParams):
    """Control parameters of T-Rex.

    Frozen: change them with ``TRex.update_ctrl_params``. Each field is annotated with its unit
    and comment.

    Parameters
    ----------
    t0_offset:
        Time from the start of the pulse at which the neutrons the choppers are phased to leave
        the moderator, in s.
    lambda0:
        Central wavelength, in Å. ``None`` is the white beam: the source simulates the whole
        of ``L_MIN`` to ``L_MAX``. The choppers then have no wavelength to be phased to, so
        ``rrm`` must be 0, which parks them.
    rrm:
        Repetition rate multiplication factor, even: the pulse-shaping choppers open 3/2 ``rrm``
        times per source period, a whole number, so every pulse finds them open at the same times.
        0 parks every chopper, the bandwidth choppers too, with the slit of ``mode`` on the beam.
    mode:
        ``"FF"`` puts the wide slits of the pulse-shaping and monochromatic choppers on the beam,
        for high flux; ``"RR"`` the narrow ones, for high resolution; ``"RF"`` the narrow slits
        of the pulse-shaping choppers and the wide ones of the monochromatic choppers, and
        ``"FR"`` the other way around.
    omega:
        Goniometer rotation about +y, in deg.
    bender_in:
        True uses the bender and the cold guide 4b, False uses the thermal guide 4a.
    b_rot:
        Rotation of the bender about +y, in deg.
    source_masked:
        True masks the source, :func:`.sources.source`, by the six choppers, for many more
        neutrons through them per ray; False emits every ray of ``ESS_butterfly``. Not with
        ``rrm`` 0: the mask needs the choppers turning.

    Raises
    ------
    ValueError
        If ``rrm`` is odd, or if ``source_masked`` is True while ``rrm`` is 0.
    """

    t0_offset: Annotated[
        float, "s", "time added to choppers shifting to middle of the long pulse"
    ] = 0.0017

    lambda0: Annotated[float | None, "Å", "central wavelength"] = 2.0
    rrm: Annotated[int, "", "repetition rate multiplication factor"] = 18
    mode: Annotated[
        Mode, "", "slits of PS then MC: F = wide, high flux, R = narrow, high resolution"
    ] = "FF"

    omega: Annotated[float, "deg", "rotation of the goniometer about +Y"] = 0.0
    bender_in: Annotated[bool, "", "bender in = 1, out = 0"] = False
    b_rot: Annotated[float, "deg", "rotation of the cold neutron bender"] = BENDER_ROTATION

    source_masked: Annotated[bool, "", "source masked = 1, not = 0"] = False

    def __post_init__(self) -> None:
        # the pulse-shaping choppers open 3/2 rrm times per source period: a whole number, or the
        # next pulse finds them open at other times
        if self.rrm % 2 != 0:
            raise ValueError(f"rrm is {self.rrm}: it must be even")
        # the masked source emits where the choppers open as they turn: parked, they do not
        if self.source_masked and self.rrm == 0:
            raise ValueError("rrm 0 parks the choppers, and the masked source needs them turning")


class TRex(Instrument):
    """The T-Rex instrument.

    Parameters
    ----------
    ctrl_params:
        Control parameters, :class:`TRexCtrlParams`.
    sample:
        The sample, if any, as :class:`.Instrument` takes it. It goes after the monitors at
        ``sample_pos``.

    Notes
    -----
    The source is :func:`.sources.source`, ``Polygon_ESS_butterfly``, masked by the six
    choppers. The instrument parameter ``source_masked`` switches its mask on or off, so a run
    can switch it without building the instrument again; off, every ray is that of
    ``ESS_butterfly``. McStas cannot hold both components in one instrument: they define the
    same functions.
    """

    name = "TRex"  # the McStas instrument name
    summary = "the bispectral chopper spectrometer at ESS"

    # the classes of the main components, for mypy and the editor
    origin: Progress_bar
    source: Polygon_ESS_butterfly
    source_monitor: Monitor_nD
    arm_guide_4: Arm
    guide_4a: Guide_gravity
    bender: Pol_bender
    guide_4b: Guide_gravity
    beam_monitor: Monitor_nD
    bw1: NXdisk_chopper
    bw2: NXdisk_chopper
    ps1: NXdisk_chopper
    ps2: NXdisk_chopper
    mc1: NXdisk_chopper
    mc2: NXdisk_chopper
    slit_mc: Slit
    pre_sample_monitor: Monitor_nD
    beamstop_monitor: Monitor_nD
    sample_monitor: Monitor_nD
    beamstop: Beamstop
    banana_detector: Monitor_nD

    def create_components(
        self, ctrl_params: TRexCtrlParams, sample: Component | None = None
    ) -> Beamline:
        """Create the components of T-Rex, in beam order.

        ``lambda0`` gives the source and the time and wavelength monitors their band,
        :func:`.sources.wavelength_band`. The source has the chopper train that masks it, unless
        ``rrm`` is 0, which parks the choppers.
        """
        to_bwc1, to_bwc2, to_end_of_curve = guides_curve()
        to_psc, to_mc, to_slit = guides_straight()
        # the source simulates the band of lambda0, and the time and wavelength monitors span it
        band = wavelength_band(ctrl_params.lambda0)

        beamline = Beamline()
        # in beam order: get_upstream_guide_of(None) is the last guide set so far, the one in front
        # of the chopper
        beamline.origin = Progress_bar(at=[0, 0, 0])
        # the choppers that mask it are given at the end, once they are set
        beamline.source = source(*band, choppers=[], mask="source_masked")
        beamline.source_monitor = source_monitor()  # the entrance of guide 1, the widest band
        beamline.append_components(guides_extraction())
        # bispectral switch: guide 4a (thermal) or bender and guide 4b (cold)
        beamline.arm_guide_4 = arm_guide_4()
        beamline.guide_4a = guide_4a(when="bender_in==0")
        beamline.bender = bender(when="bender_in==1")
        beamline.guide_4b = guide_4b(when="bender_in==1")
        beamline.beam_monitor = beam_monitor(lambda_limits=band)
        # curved guides
        beamline.append_components(to_bwc1)
        beamline.bw1 = chopper("bw1", beamline.get_upstream_guide_of(None))
        beamline.append_components(to_bwc2)
        beamline.bw2 = chopper("bw2", beamline.get_upstream_guide_of(None))
        beamline.append_components(to_end_of_curve)
        # straight guides
        beamline.append_components(to_psc)
        beamline.ps1 = chopper("ps1", beamline.get_upstream_guide_of(None))
        beamline.ps2 = chopper("ps2", beamline.get_upstream_guide_of(None))
        beamline.append_components(to_mc)
        beamline.mc1 = chopper("mc1", beamline.get_upstream_guide_of(None))
        beamline.mc2 = chopper("mc2", beamline.get_upstream_guide_of(None))
        beamline.append_components(to_slit)
        beamline.slit_mc = slit_mc()
        beamline.pre_sample_monitor = pre_sample_monitor(lambda_limits=band)
        # before the sample in order, 3 m after it in space: it counts the beam as if there were
        # no sample, and gives the sample each neutron back unchanged
        beamline.beamstop_monitor = beamstop_monitor(lambda_limits=band)
        # sample position
        beamline.sample_pos = sample_pos()
        beamline.sample_monitor = sample_monitor(lambda_limits=band)
        beamline.place_sample(sample)
        # detectors: the beamstop stops the direct beam through the sample
        beamline.beamstop = beamstop()
        beamline.banana_detector = banana_detector()

        if ctrl_params.rrm != 0:  # parked choppers do not mask the source
            beamline.source = replace(
                beamline.source, choppers=masked_chopper_train(beamline.choppers)
            )
        return beamline

    @property
    def _all_instr_params(self) -> ParamDict:
        """McStas instrument parameters.

        Whether the source is masked, the choice of guide 4, the rotation of the bender and of
        the goniometer, and the frequency and delay of each chopper, from
        :meth:`_chopper_instr_params`.
        """
        return ParamDict(
            **self.ctrl_params.to_instr_params("source_masked", "bender_in", "b_rot", "omega"),
            **self._chopper_instr_params(),
        )

    def _chopper_instr_params(self) -> ParamDict:
        """Return the McStas instrument parameters of the choppers.

        The frequency, delay and park angle of each chopper, computed from ``lambda0``,
        ``rrm``, ``mode`` and ``t0_offset`` with :func:`.chopper_timings`.

        Returns
        -------
        :
            ``nu_<name>``, ``delay_<name>`` and ``park_<name>`` of each chopper, in beam order.

        Raises
        ------
        ValueError
            If ``lambda0`` is ``None`` while ``rrm`` is not 0: turning choppers have no
            wavelength to be phased to.
        """
        p = self.ctrl_params
        timings = chopper_timings(p.lambda0, p.rrm, ESS_SOURCE_FREQUENCY, p.mode, p.t0_offset)
        return chopper_instr_params(timings)
