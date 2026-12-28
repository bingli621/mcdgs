"""The LET instrument of ISIS and its control parameters, as ISIS_LET.instr has them."""

from dataclasses import dataclass, replace
from typing import Annotated

from mcdgs.core import Beamline, CtrlParams, Instrument, Param, ParamDict
from mcdgs.core.components import (
    Arm,
    Component,
    Guide_channeled,
    Monitor_nD,
    NXdisk_chopper,
    Polygon_Commodus_I3,
    Progress_bar,
)

from .choppers import RESOLUTIONS, chopper, chopper_timings, masked_chopper_train
from .detectors import banana_detector, detector_arm, sample_pos
from .guides import (
    SNOUT_LENGTHS,
    funnel,
    guide_cr_to_movable,
    guide_fo_to_pr,
    guide_pr_to_cr,
    guide_ps_to_fo,
    guides_to_ps,
    movable_guide,
    snout,
    tank_section,
)
from .monitors import movable_monitors, sample_monitors, time_monitor
from .sources import energy_band, source


@dataclass(frozen=True)
class LETCtrlParams(CtrlParams):
    """Control parameters of LET, the instrument parameters of ISIS_LET.instr.

    Frozen: change them with ``LET.update_ctrl_params``. Each field is annotated with its unit
    and comment.

    Parameters
    ----------
    ei:
        Incident energy the choppers are phased to, in meV.
    de:
        The source simulates ``ei / de`` to ``ei * de``, as ISIS_LET.instr. ``None``, the
        default, is the widest band, 0.1 to 10 Å, as for T-Rex and CSPEC: ISIS_LET.instr has
        1.1, the one incident energy of ``ei``.
    pr_speed:
        Frequency of the pulse-removal chopper, in Hz.
    res_speed:
        Frequency of the resolution choppers, in Hz. The contaminant-removal chopper turns at
        half of it, the pulse-shaping choppers at a half or a quarter, by ``res``.
    fo_phase:
        Phase of the frame-overlap chopper, in µs.
    pha_offset:
        Time at which the neutrons of ``ei`` leave the moderator, in s, for every chopper but
        the frame-overlap chopper, and for the time monitors.
    res:
        Resolution: ``"HR"``, ``"I"`` or ``"HF"``, which set the slit of the resolution choppers
        and the frequency of the pulse-shaping choppers.
    snout:
        ``"in"`` or ``"out"``.
    monitors_on:
        1 records ``monitor1`` to ``monitor6``.
    movable_monitors:
        1 records the monitors at the movable guide.
    omega:
        Goniometer rotation about +y, in deg.
    source_masked:
        True masks the source, :func:`.sources.source`, by the seven disks
        (:func:`.masked_chopper_train`), for many more neutrons through them per ray; False emits
        every ray of ``Commodus_I3``.

    Raises
    ------
    ValueError
        If a parameter has no value LET can take: ``ei`` not positive, ``de`` neither ``None`` nor
        above 1, or ``res`` or ``snout`` not one of those of ISIS_LET.instr.
    """

    ei: Annotated[float, "meV", "incident energy the choppers are phased to"] = 3.7
    de: Annotated[
        float | None,
        "",
        "the source simulates ei / de to ei * de, None the widest band, 0.1 to 10 Å",
    ] = None
    pr_speed: Annotated[float, "Hz", "frequency of the pulse-removal chopper"] = 100.0
    res_speed: Annotated[float, "Hz", "frequency of the resolution choppers"] = 200.0
    fo_phase: Annotated[float, "µs", "phase of the frame-overlap chopper"] = 95000.0
    pha_offset: Annotated[float, "s", "time the neutrons of ei leave the moderator"] = 8e-05
    res: Annotated[str, "", "resolution: HR, I or HF"] = "HF"
    snout: Annotated[str, "", "the snout in or out"] = "out"
    monitors_on: Annotated[int, "", "1 records monitor1 to monitor6"] = 1
    movable_monitors: Annotated[int, "", "1 records the monitors at the movable guide"] = 0

    omega: Annotated[float, "deg", "rotation of the goniometer about +Y"] = 0.0

    source_masked: Annotated[bool, "", "source masked = 1, not = 0"] = False

    def __post_init__(self) -> None:
        energy_band(self.ei, self.de)  # raises if they give no band
        if self.res not in RESOLUTIONS:
            raise ValueError(f"res {self.res!r}: one of {', '.join(RESOLUTIONS)}")
        if self.snout not in SNOUT_LENGTHS:
            raise ValueError(f"snout {self.snout!r}: one of {', '.join(SNOUT_LENGTHS)}")


class LET(Instrument):
    """The LET instrument of ISIS, as ISIS_LET.instr has it.

    Parameters
    ----------
    ctrl_params:
        Control parameters, :class:`LETCtrlParams`.
    sample:
        The sample, if any, as :class:`.Instrument` takes it. It goes after the monitors at
        ``sample_pos``.

    Notes
    -----
    The source is :func:`.sources.source`, ``Polygon_Commodus_I3``, masked by the seven
    disks. The instrument parameter ``source_masked`` switches its mask on or off, so a run can
    switch it without building the instrument again; off, every ray is that of ``Commodus_I3``.
    McStas cannot hold both components in one instrument: they define the same functions.
    """

    name = "LET"  # the McStas instrument name
    summary = "the cold multi-chopper spectrometer at ISIS"
    facility = "ISIS"

    # the classes of the main components, for mypy and the editor
    origin: Progress_bar
    source: Polygon_Commodus_I3
    monitor1: Monitor_nD
    ps1: NXdisk_chopper
    ps2: NXdisk_chopper
    monitor2: Monitor_nD
    between_ps_and_fo: Guide_channeled
    fo: NXdisk_chopper
    monitor3: Monitor_nD
    between_fo_and_pr: Guide_channeled
    pr: NXdisk_chopper
    monitor4: Monitor_nD
    between_pr_and_cr: Guide_channeled
    cr: NXdisk_chopper
    monitor5: Monitor_nD
    between_cr_and_movable: Guide_channeled
    movable_guide: Guide_channeled
    funnel: Guide_channeled
    res1: NXdisk_chopper
    res2: NXdisk_chopper
    monitor6: Monitor_nD
    tank_section: Guide_channeled
    snout: Guide_channeled
    sample_psd: Monitor_nD
    sample_monitor: Monitor_nD
    detector_arm: Arm
    banana_detector: Monitor_nD

    def create_components(
        self, ctrl_params: LETCtrlParams, sample: Component | None = None
    ) -> Beamline:
        """Create the components of LET, in beam order.

        ``ei`` and ``de`` give the source its band and ``sample_monitor`` its axes; with
        ``pha_offset``, they give ``monitor1`` to ``monitor6`` their limits. ``res`` gives the
        resolution choppers their slit, and the source the chopper train with them. ``snout``
        gives the snout its length.
        """
        p = ctrl_params
        e_min, e_max = energy_band(p.ei, p.de)
        time_limits = (e_min, e_max, p.pha_offset)  # of monitor1 to monitor6
        movable = movable_monitors()

        beamline = Beamline()
        beamline.origin = Progress_bar(at=[0, 0, 0])
        # the choppers that mask it are given at the end, once they are set
        beamline.source = source(e_min, e_max, choppers=[], mask="source_masked")
        # the pulse-shaping choppers
        beamline.append_components(guides_to_ps())
        beamline.monitor1 = time_monitor("monitor1", *time_limits)
        beamline.ps1 = chopper("ps1", p.res)
        beamline.ps2 = chopper("ps2", p.res)
        beamline.monitor2 = time_monitor("monitor2", *time_limits)
        # the frame-overlap, pulse-removal and contaminant-removal choppers
        beamline.between_ps_and_fo = guide_ps_to_fo()
        beamline.fo = chopper("fo", p.res)
        beamline.monitor3 = time_monitor("monitor3", *time_limits)
        beamline.between_fo_and_pr = guide_fo_to_pr()
        beamline.pr = chopper("pr", p.res)
        beamline.monitor4 = time_monitor("monitor4", *time_limits)
        beamline.between_pr_and_cr = guide_pr_to_cr()
        beamline.cr = chopper("cr", p.res)
        beamline.monitor5 = time_monitor("monitor5", *time_limits)
        beamline.between_cr_and_movable = guide_cr_to_movable()
        # the movable guide, between its monitors
        beamline.append_components(movable["front"])
        beamline.movable_guide = movable_guide()
        beamline.append_components(movable["back"])
        # the resolution choppers
        beamline.funnel = funnel()
        beamline.res1 = chopper("res1", p.res)
        beamline.res2 = chopper("res2", p.res)
        beamline.monitor6 = time_monitor("monitor6", *time_limits)
        # the end of the guide
        beamline.tank_section = tank_section()
        beamline.snout = snout(p.snout)
        # sample position, and the beam reaching it
        beamline.sample_pos = sample_pos()
        beamline.append_components(sample_monitors(p.ei, p.de))
        beamline.place_sample(sample)
        # the detector
        beamline.detector_arm = detector_arm()
        beamline.banana_detector = banana_detector()

        beamline.source = replace(beamline.source, choppers=masked_chopper_train(beamline.choppers))
        return beamline

    @property
    def _all_instr_params(self) -> ParamDict:
        """McStas instrument parameters.

        Whether the source is masked, the rotation of the goniometer, the frequency and delay of
        each disk, from :func:`.chopper_timings`, and whether the monitors record,
        ``monitors_on`` and ``movable_monitors``.
        """
        p = self.ctrl_params
        params = p.to_instr_params("source_masked", "omega")
        timings = chopper_timings(p.ei, p.res, p.pr_speed, p.res_speed, p.fo_phase, p.pha_offset)
        for name, timing in timings.items():
            params[f"nu_{name}"] = Param(timing.nu, "Hz", f"rotation frequency of {name}")
            params[f"delay_{name}"] = Param(timing.delay, "s", f"delay of {name}")
        return ParamDict(**params, **p.to_instr_params("monitors_on", "movable_monitors"))
