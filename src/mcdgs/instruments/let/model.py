"""The LET instrument of ISIS and its control parameters, as LET_vanad.instr has them."""

from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Any

from mcdgs.core import InstrParam, Instrument, param
from mcdgs.core.components import (
    Arm,
    Component,
    Guide_channeled,
    Guide_gravity,
    Monitor_nD,
    NXdisk_chopper,
    Polygon_Commodus_I3,
    Progress_bar,
)

from .choppers import (
    RESOLUTION_CHOPPERS,
    RESOLUTIONS,
    chopper,
    chopper_timings,
    disks,
    masked_chopper_train,
    one_opening,
)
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
from .monitors import TIME_MONITORS, movable_monitors, sample_monitors, time_monitor
from .sources import energy_band, source


@dataclass(frozen=True)
class CtrlParams:
    """Control parameters of LET, the instrument parameters of LET_vanad.instr.

    Frozen: change them with ``LET.update_ctrl_params``. Each field's unit and comment are in its
    metadata.

    Parameters
    ----------
    ei:
        Incident energy the choppers are phased to, in meV.
    de:
        The source simulates ``ei / de`` to ``ei * de``, as LET_vanad.instr. ``None``, the
        default, is the widest band, 0.1 to 10 Å, as for T-Rex and CSPEC: LET_vanad.instr has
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
        Resolution: ``"HR"``, ``"I"`` or ``"HF"``, which set the slits of the resolution
        choppers and the frequency of the pulse-shaping choppers.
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
        above 1, or ``res`` or ``snout`` not one of those of LET_vanad.instr.
    """

    ei: float = param(3.7, "meV", "incident energy the choppers are phased to")
    de: float | None = param(
        None, "", "the source simulates ei / de to ei * de, None the widest band, 0.1 to 10 Å"
    )
    pr_speed: float = param(100.0, "Hz", "frequency of the pulse-removal chopper")
    res_speed: float = param(200.0, "Hz", "frequency of the resolution choppers")
    fo_phase: float = param(95000.0, "µs", "phase of the frame-overlap chopper")
    pha_offset: float = param(8e-05, "s", "time the neutrons of ei leave the moderator")
    res: str = param("HF", "", "resolution: HR, I or HF")
    snout: str = param("out", "", "the snout in or out")
    monitors_on: int = param(1, "", "1 records monitor1 to monitor6")
    movable_monitors: int = param(0, "", "1 records the monitors at the movable guide")

    omega: float = param(0.0, "deg", "goniometer rotation about +Y")

    source_masked: bool = param(False, "", "True = source masked by the choppers, False = not")

    def __post_init__(self) -> None:
        energy_band(self.ei, self.de)  # raises if they give no band
        if self.res not in RESOLUTIONS:
            raise ValueError(f"res {self.res!r}: one of {', '.join(RESOLUTIONS)}")
        if self.snout not in SNOUT_LENGTHS:
            raise ValueError(f"snout {self.snout!r}: one of {', '.join(SNOUT_LENGTHS)}")


BAND_PARAMS = {"ei", "de"}  # change the band of the source and the axes of sample_monitor
TIME_PARAMS = {"ei", "de", "pha_offset"}  # change the limits of monitor1 to monitor6
CHOPPER_GROUPS = ("ps", "fo", "pr", "cr", "res")  # the start of the disk names, in beam order


class LET(Instrument):
    """The LET instrument of ISIS, as LET_vanad.instr, with the double funnel of LET.

    Around the resolution choppers the beam runs in the two channels of the double funnel, and
    the disks have a slit for each (:mod:`.guides`, :mod:`.choppers`). tof, on the beam axis,
    takes each as having one slit as wide as the two (:meth:`tof_slit_edges`).

    Parameters
    ----------
    ctrl_params:
        Control parameters.
    sample:
        The sample, if any: any component, such as :func:`.samples.vanadium_tube`, relative to
        ``sample_pos`` or to nothing (``relative`` ``None``). A copy goes in the instrument,
        relative to ``sample_pos``, after the monitors there; ``sample`` itself is not changed.

    Notes
    -----
    The source is :func:`.sources.source`, ``Polygon_Commodus_I3``, masked by the seven
    disks. The instrument parameter ``source_masked`` switches its mask on or off, so a run can
    switch it without building the instrument again; off, every ray is that of ``Commodus_I3``.
    McStas cannot hold both components in one instrument: they define the same functions.

    Raises
    ------
    ValueError
        If ``sample`` is relative to a component other than ``sample_pos``.
    """

    name = "LET"  # the McStas instrument name
    summary = "the cold multi-chopper spectrometer at ISIS"
    facility = "ISIS"

    if TYPE_CHECKING:  # the guides and the monitors are set by name: see append_components

        def __getattr__(self, name: str) -> Guide_channeled | Guide_gravity | Monitor_nD:
            """Type the attributes that ``__init__`` sets by name."""
            ...

    def __init__(self, ctrl_params: CtrlParams, sample: Component | None = None) -> None:
        for frame in () if sample is None else (sample.at_relative, sample.rotated_relative):
            if frame not in (None, "sample_pos"):
                raise ValueError(f"the sample is relative to {frame!r}, not to 'sample_pos'")
        super().__init__(ctrl_params)
        p = self.ctrl_params
        e_min, e_max = energy_band(p.ei, p.de)
        movable = movable_monitors()

        self.origin = Progress_bar(at=[0, 0, 0])
        # the masked source, its mask switched by source_masked; without its chopper train yet,
        # which it gets at the end, from the disks
        self.source: Polygon_Commodus_I3 = source(e_min, e_max, choppers=[], mask="source_masked")
        self.append_components(guides_to_ps())
        self.monitor1 = time_monitor("monitor1", e_min, e_max, p.pha_offset)
        self.ps1 = chopper("ps1", p.res)
        self.ps2 = chopper("ps2", p.res)
        self.monitor2 = time_monitor("monitor2", e_min, e_max, p.pha_offset)
        self.between_ps_and_fo = guide_ps_to_fo()
        self.fo = chopper("fo", p.res)
        self.monitor3 = time_monitor("monitor3", e_min, e_max, p.pha_offset)
        self.between_fo_and_pr = guide_fo_to_pr()
        self.pr = chopper("pr", p.res)
        self.monitor4 = time_monitor("monitor4", e_min, e_max, p.pha_offset)
        self.between_pr_and_cr = guide_pr_to_cr()
        self.cr = chopper("cr", p.res)
        self.monitor5 = time_monitor("monitor5", e_min, e_max, p.pha_offset)
        self.between_cr_and_movable = guide_cr_to_movable()
        self.append_components(movable["front"])
        self.movable_guide = movable_guide()
        self.append_components(movable["back"])
        self.append_components(funnel())
        self.res1 = chopper("res1", p.res)
        self.res2 = chopper("res2", p.res)
        self.monitor6 = time_monitor("monitor6", e_min, e_max, p.pha_offset)
        self.append_components(tank_section())
        self.snout = snout(p.snout)
        # the sample position, the beam reaching it, the sample and the detector
        self.sample_pos: Arm = sample_pos()
        self.append_components(sample_monitors(p.ei, p.de))
        self.sample = (
            None
            if sample is None
            else replace(sample, relative="sample_pos", _at_reference=None, _rotated_reference=None)
        )
        self.detector_arm = detector_arm()
        self.banana_detector = banana_detector()
        assert list(disks(p.res)) == list(self.choppers)  # every disk, in beam order
        self.source = replace(self.source, choppers=masked_chopper_train(self.choppers))

    def update_ctrl_params(self, **values: Any) -> None:
        """Change control parameters, and what they set.

        A new ``ei`` or ``de`` gives the source its band, and creates ``sample_monitor`` again
        with its axes; a new ``ei``, ``de`` or ``pha_offset`` creates ``monitor1`` to
        ``monitor6`` again with their limits; a new ``res`` gives the resolution choppers their
        slits, and the source its chopper train with them; a new ``snout`` gives the snout its
        length. Each keeps its other values.

        Parameters
        ----------
        **values:
            New values by parameter name, e.g. ``update_ctrl_params(ei=5.0)``.

        Raises
        ------
        TypeError
            If a name is not a field of :class:`CtrlParams`.
        ValueError
            If a value is one :class:`CtrlParams` refuses; the parameters are then left as they
            were.
        """
        super().update_ctrl_params(**values)
        p = self.ctrl_params
        e_min, e_max = energy_band(p.ei, p.de)
        if BAND_PARAMS & values.keys():
            self.source = replace(self.source, E0=e_min, E1=e_max)
            self.sample_monitor = sample_monitors(p.ei, p.de)["sample_monitor"]
        if TIME_PARAMS & values.keys():
            for name in TIME_MONITORS:
                setattr(self, name, time_monitor(name, e_min, e_max, p.pha_offset))
        if "res" in values:
            designs = disks(p.res)
            for name in RESOLUTION_CHOPPERS:
                disk: NXdisk_chopper = getattr(self, name)
                setattr(self, name, replace(disk, slit_edges=list(designs[name].slit_edges)))
            self.source = replace(self.source, choppers=masked_chopper_train(self.choppers))
        if "snout" in values:
            self.snout = replace(self.snout, l=SNOUT_LENGTHS[p.snout])

    def tof_slit_edges(self, name: str, chopper: NXdisk_chopper) -> list[float]:
        """Return the slit edges tof takes for a disk: for a resolution chopper, one opening.

        tof follows the beam axis, which the two slits of a resolution chopper are on either side
        of. It takes the disk as having one slit, as wide as the two together and centered
        between them (:func:`.one_opening`); every other disk with its own slits.

        Parameters
        ----------
        name:
            The name of the disk.
        chopper:
            The disk.

        Returns
        -------
        :
            Opening and closing edge of each slit from the disk's zero mark, in deg.
        """
        if name in RESOLUTION_CHOPPERS:
            return list(one_opening(chopper.slit_edges))
        return super().tof_slit_edges(name, chopper)

    def running_conditions(self) -> str:
        """Describe the settings of LET in one line, such as the title of a figure.

        The name, ``ei``, ``res``, and the frequencies of the choppers in beam order: the
        pulse-shaping (PS), frame-overlap (FO), pulse-removal (PR), contaminant-removal (CR) and
        resolution (RES) choppers, those of the two disks of a pair joined by a slash.

        Returns
        -------
        :
            Such as ``"LET · Ei = 3.7 meV · HF · PS 50/50 Hz · FO 10 Hz · PR 100 Hz · CR 100 Hz
            · RES 200/200 Hz"``.
        """
        parts = [self.name, f"Ei = {self.ctrl_params.ei:g} meV", self.ctrl_params.res]
        for group in CHOPPER_GROUPS:
            frequencies = "/".join(f"{nu:g}" for nu in self.chopper_frequencies(group).values())
            parts.append(f"{group.upper()} {frequencies} Hz")
        return " · ".join(parts)

    @property
    def instr_params(self) -> list[InstrParam]:
        """McStas instrument parameters.

        Whether the source is masked, the rotation of the goniometer, the frequency and delay of
        each disk, from :func:`.chopper_timings`, and whether the monitors record,
        ``monitors_on`` and ``movable_monitors``.
        """
        p = self.ctrl_params
        sources = [
            InstrParam("source_masked", int(p.source_masked), "", "source masked = 1, not = 0")
        ]
        gonio = [InstrParam("omega", p.omega, "deg", "rotation of the goniometer about +Y")]
        timings = chopper_timings(p.ei, p.res, p.pr_speed, p.res_speed, p.fo_phase, p.pha_offset)
        choppers = [
            instr_param
            for name, timing in timings.items()
            for instr_param in (
                InstrParam(f"nu_{name}", timing.nu, "Hz", f"rotation frequency of {name}"),
                InstrParam(f"delay_{name}", timing.delay, "s", f"delay of {name}"),
            )
        ]
        monitors = [
            InstrParam("monitors_on", p.monitors_on, "", "1 records monitor1 to monitor6"),
            InstrParam(
                "movable_monitors",
                p.movable_monitors,
                "",
                "1 records the monitors at the movable guide",
            ),
        ]
        return sources + gonio + choppers + monitors
