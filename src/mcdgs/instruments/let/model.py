"""The LET instrument of ISIS and its control parameters, as LET_vanad.instr has them."""

from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Any

from mcdgs.core import InstrParam, Instrument, param
from mcdgs.core.components import (
    Arm,
    Commodus_I3,
    Component,
    Guide_channeled,
    Monitor_nD,
    NXdisk_chopper,
    Progress_bar,
)

from .choppers import chopper, chopper_timings, disks
from .detectors import banana_detector, detector_arm, sample_pos
from .guides import (
    funnel,
    guide_chopper1_to_chopper2,
    guide_chopper2_to_chopper3,
    guide_chopper3_to_chopper4,
    guide_chopper4_to_movable,
    guides_to_chopper1,
    movable_guide,
    snout,
    tank_section,
)
from .layout import L_SAMPLE
from .monitors import TIME_MONITORS, movable_monitors, sample_monitors, time_monitor
from .sources import energy_band, source


@dataclass(frozen=True)
class Params:
    """Control parameters of LET, the instrument parameters of LET_vanad.instr.

    Frozen: change them with ``LET.update_params``. Each field's unit and comment are in its
    metadata.

    Parameters
    ----------
    ei:
        Incident energy the choppers are phased to, in meV.
    de:
        The source simulates ``ei / de`` to ``ei * de``, as LET_vanad.instr. ``None``, the
        default, is the widest band, 0.1 to 10 Å, as for T-Rex and CSPEC: LET_vanad.instr has
        1.1, the one incident energy of ``ei``.
    ch3_speed:
        Frequency of Chopper 3, in Hz.
    ch5_speed:
        Frequency of Chopper 5, in Hz. Chopper 4 turns at half of it, Chopper 1 at a half or a
        quarter, by ``res``.
    ch2_phase:
        Phase of Chopper 2, in µs.
    pha_offset:
        Time at which the neutrons of ``ei`` leave the moderator, in s, for Chopper 1, 3, 4 and
        5 and the time monitors.
    res:
        Resolution: ``"HR"``, ``"I"`` or ``"HF"``, which set the slit of Chopper 5 and the
        frequency of Chopper 1.
    snout:
        ``"in"`` or ``"out"``.
    monitors_on:
        1 records ``monitor1`` to ``monitor6``.
    movable_monitors:
        1 records the monitors at the movable guide.
    """

    ei: float = param(3.7, "meV", "incident energy the choppers are phased to")
    de: float | None = param(
        None, "", "the source simulates ei / de to ei * de, None the widest band, 0.1 to 10 Å"
    )
    ch3_speed: float = param(100.0, "Hz", "frequency of chopper 3")
    ch5_speed: float = param(200.0, "Hz", "frequency of chopper 5")
    ch2_phase: float = param(95000.0, "µs", "phase of chopper 2")
    pha_offset: float = param(8e-05, "s", "time the neutrons of ei leave the moderator")
    res: str = param("HF", "", "resolution: HR, I or HF")
    snout: str = param("out", "", "the snout in or out")
    monitors_on: int = param(1, "", "1 records monitor1 to monitor6")
    movable_monitors: int = param(0, "", "1 records the monitors at the movable guide")


DEFAULT_PARAMS = Params()  # frozen, so one shared default is safe

BAND_PARAMS = {"ei", "de"}  # change the band of the source
TIME_PARAMS = {"ei", "de", "pha_offset"}  # change the limits of the time and energy monitors


class LET(Instrument):
    """The LET instrument of ISIS, as LET_vanad.instr.

    Parameters
    ----------
    sample:
        The sample, if any: any component, such as :func:`.samples.vanadium_tube`, relative to
        ``sample_pos`` or to nothing (``relative`` ``None``). A copy goes in the instrument,
        relative to ``sample_pos``, after the monitors there; ``sample`` itself is not changed.
    params:
        Control parameters.

    Raises
    ------
    ValueError
        If ``sample`` is relative to a component other than ``sample_pos``, or a parameter has
        no value LET can take: ``ei`` not positive, ``de`` neither ``None`` nor above 1, or
        ``res`` or ``snout`` not one of those of LET_vanad.instr.
    """

    params_class = Params
    name = "LET"  # the McStas instrument name

    if TYPE_CHECKING:  # the guides and the monitors are set by name: see add_components

        def __getattr__(self, name: str) -> Guide_channeled | Monitor_nD:
            """Type the attributes that ``__init__`` sets by name."""
            ...

    def __init__(self, sample: Component | None = None, params: Params = DEFAULT_PARAMS) -> None:
        if sample is not None and sample.relative not in (None, "sample_pos"):
            raise ValueError(f"the sample is relative to {sample.relative!r}, not to 'sample_pos'")
        super().__init__(params)
        p = self.params
        e_min, e_max = energy_band(p.ei, p.de)
        designs = disks(p.res)  # checks res
        movable = movable_monitors()

        self.origin = Progress_bar(at=[0, 0, 0])
        self.source: Commodus_I3 = source(e_min, e_max)
        self.add_components(guides_to_chopper1())
        self.monitor1 = time_monitor("monitor1", e_min, e_max, p.pha_offset)
        self.chopper1_disk1 = chopper("chopper1_disk1", p.res)
        self.chopper1_disk2 = chopper("chopper1_disk2", p.res)
        self.monitor2 = time_monitor("monitor2", e_min, e_max, p.pha_offset)
        self.between_chop1_and_chop2 = guide_chopper1_to_chopper2()
        self.chopper2 = chopper("chopper2", p.res)
        self.monitor3 = time_monitor("monitor3", e_min, e_max, p.pha_offset)
        self.between_chop2_and_chop3 = guide_chopper2_to_chopper3()
        self.chopper3 = chopper("chopper3", p.res)
        self.monitor4 = time_monitor("monitor4", e_min, e_max, p.pha_offset)
        self.between_chop3_and_chop4 = guide_chopper3_to_chopper4()
        self.chopper4 = chopper("chopper4", p.res)
        self.monitor5 = time_monitor("monitor5", e_min, e_max, p.pha_offset)
        self.between_chop4_and_movable = guide_chopper4_to_movable()
        self.add_components(movable["front"])
        self.movable_guide = movable_guide()
        self.add_components(movable["back"])
        self.funnel = funnel()
        self.chopper5_disk1 = chopper("chopper5_disk1", p.res)
        self.chopper5_disk2 = chopper("chopper5_disk2", p.res)
        self.monitor6 = time_monitor("monitor6", e_min, e_max, p.pha_offset)
        self.tank_section = tank_section()
        self.snout = snout(p.snout)
        # the sample position, the beam reaching it, the sample and the detector
        self.sample_pos: Arm = sample_pos()
        self.add_components(sample_monitors(p.ei, p.de, p.pha_offset, L_SAMPLE))
        self.sample = None if sample is None else replace(sample, relative="sample_pos")
        self.detector_arm = detector_arm()
        self.banana_detector = banana_detector()
        assert list(designs) == list(self.choppers)  # every disk, in beam order

    def update_params(self, **values: Any) -> None:
        """Change control parameters, and what they set.

        A new ``ei`` or ``de`` gives the source its band; a new ``ei``, ``de`` or
        ``pha_offset`` creates the time monitors, and the time and energy monitors at the
        sample, again with their limits; a new ``res`` gives Chopper 5 its slit; a new
        ``snout`` gives the snout its length. Each keeps its other values.

        Parameters
        ----------
        **values:
            New values by parameter name, e.g. ``update_params(ei=5.0)``.

        Raises
        ------
        TypeError
            If a name is not a field of :class:`Params`.
        ValueError
            If a value is one :class:`LET` refuses; the parameters are then left as they were.
        """
        new = replace(self.params, **values)
        e_min, e_max = energy_band(new.ei, new.de)
        designs = disks(new.res)
        new_snout = snout(new.snout)
        super().update_params(**values)
        if BAND_PARAMS & values.keys():
            self.source = replace(self.source, E0=e_min, E1=e_max)
        if TIME_PARAMS & values.keys():
            for name in TIME_MONITORS:
                setattr(self, name, time_monitor(name, e_min, e_max, new.pha_offset))
            at_sample = sample_monitors(new.ei, new.de, new.pha_offset, L_SAMPLE)
            self.sample_tof = at_sample["sample_tof"]
            self.sample_energy = at_sample["sample_energy"]
        if "res" in values:
            for name in ("chopper5_disk1", "chopper5_disk2"):
                disk: NXdisk_chopper = getattr(self, name)
                setattr(self, name, replace(disk, slit_edges=list(designs[name].slit_edges)))
        if "snout" in values:
            self.snout = replace(self.snout, l=new_snout.l)

    def running_conditions(self) -> str:
        """Describe the settings of LET in one line, such as the title of a figure.

        The name, ``ei``, ``res``, and the frequencies of Chopper 1 to 5, in beam order, those of
        the two disks of a pair joined by a slash.

        Returns
        -------
        :
            Such as ``"LET · Ei = 3.7 meV · HF · Choppers 1–5 at 50/50, 10, 100, 100, 200/200
            Hz"``.
        """
        frequencies = [
            "/".join(f"{nu:g}" for nu in self.chopper_frequencies(f"chopper{number}").values())
            for number in range(1, 6)
        ]
        return " · ".join(
            [
                self.name,
                f"Ei = {self.params.ei:g} meV",
                self.params.res,
                f"Choppers 1–5 at {', '.join(frequencies)} Hz",
            ]
        )

    @property
    def instr_params(self) -> list[InstrParam]:
        """McStas instrument parameters.

        The frequency and delay of each disk, from :func:`.chopper_timings`, and whether the
        monitors record, ``monitors_on`` and ``movable_monitors``.
        """
        p = self.params
        timings = chopper_timings(p.ei, p.res, p.ch3_speed, p.ch5_speed, p.ch2_phase, p.pha_offset)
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
        return choppers + monitors
