"""The SimpleDGS instrument and its control parameters.

A chopper spectrometer reduced to its principle: a straight guide, a bandwidth, a pulse-shaping and
a monochromatic chopper, a monitor before the sample and one at the beamstop, and a banana detector
around the sample position. It is about as long as T-Rex, and as there the choppers let several
wavelengths of each source pulse through: repetition rate multiplication. It is no real instrument:
the how-to page Build an instrument writes it step by step, so its dimensions are round numbers.
"""

# --8<-- [start:imports]
from dataclasses import dataclass
from typing import Annotated, Any

from mcdgs.core import CtrlParams, Instrument, Param, ParamDict, speed_from_wavelength
from mcdgs.core.components import (
    Arm,
    Component,
    ESS_butterfly,
    Guide_gravity,
    Monitor_nD,
    NXdisk_chopper,
    Progress_bar,
)
from mcdgs.core.components.monitors import time_lambda_options
from mcdgs.core.components.sources.ess import ESS_SOURCE_FREQUENCY, ess_wavelength_band

GUIDE_IN_Z = 2.0  # m, all distances from the moderator
BW_Z = 20.0  # m, the bandwidth chopper
PS_Z = 108.0  # m, the pulse-shaping chopper
MC_Z = 162.0  # m, the monochromatic chopper, 3/2 as far as ps, as on T-Rex
PRE_SAMPLE_MONITOR_Z = 162.5  # m, after the guide and the monochromatic chopper
SAMPLE_Z = 164.0  # m
BEAMSTOP_MONITOR_Z = 166.5  # m, after the sample and before the detector
CHOPPER_GAP = 0.02  # m, the gap in the guide, with the disk in the middle
BW_SLIT = 30.6  # deg, open for a band of 1.2 Å at 14 Hz and BW_Z
SLIT = 10.0  # deg, of the pulse-shaping and the monochromatic chopper
GUIDE_SIZE = 0.03  # m, the width and the height of the guide
DETECTOR_RADIUS = 3.0  # m, from the sample
DETECTOR_HEIGHT = 2.0  # m, centered on the beam: 18.4 deg up and down
# --8<-- [end:imports]


# --8<-- [start:ctrl_params]
@dataclass(frozen=True)
class SimpleDGSCtrlParams(CtrlParams):
    """Control parameters of SimpleDGS."""

    t0_offset: Annotated[float, "s", "emission time the choppers are phased to"] = 0.0017
    lambda0: Annotated[float, "Å", "central wavelength"] = 2.0
    rrm: Annotated[int, "", "repetition rate multiplication factor"] = 4

    def __post_init__(self) -> None:
        if self.lambda0 <= 0:
            raise ValueError(f"lambda0 is {self.lambda0} Å: it must be positive")
        if self.rrm <= 0 or self.rrm % 2 != 0:  # ps turns 3/2 rrm times per source period
            raise ValueError(f"rrm is {self.rrm}: it must be positive and even")


# --8<-- [end:ctrl_params]


# --8<-- [start:fixed]
def guide(z_in: float, z_out: float) -> Guide_gravity:
    """Create a straight guide between two distances from the moderator."""
    return Guide_gravity(
        w1=GUIDE_SIZE,
        h1=GUIDE_SIZE,
        w2=GUIDE_SIZE,
        h2=GUIDE_SIZE,
        l=z_out - z_in,
        m=3,
        at=[0, 0, z_in],
    )


def chopper(name: str, z: float, slit: float) -> NXdisk_chopper:
    """Create a disk with one slit, in deg; its frequency and delay are instrument parameters."""
    return NXdisk_chopper(
        slit_edges=[-slit / 2, slit / 2],  # deg, from the zero mark of the disk
        radius=0.35,
        yheight=0.05,
        xwidth=GUIDE_SIZE,
        nu=f"nu_{name}",
        delay=f"delay_{name}",
        at=[0, 0, z],
    )


def banana_detector() -> Monitor_nD:
    """Create the detector, part of a vertical cylinder around the sample, in pixels.

    It spans -30 to 120 deg in the horizontal plane, 0 along the beam and positive toward +x, in
    300 pixels of 0.5 deg, by 128 pixels of 15.6 mm in height.
    """
    return Monitor_nD(
        radius=DETECTOR_RADIUS,
        yheight=DETECTOR_HEIGHT,
        restore_neutron=1,
        options=(  # the pixels, numbered from 0 as Mantid does, then what each event lists
            "mantid banana, theta limits=[-30 120] bins=300, y bins=128, "
            "neutron pixel min=0 t lambda, list all neutrons"
        ),
        filename="banana_detector",
        relative="sample_pos",
    )


# --8<-- [end:fixed]


# --8<-- [start:band]
def source(lambda0: float) -> ESS_butterfly:
    """Create the source, focused on the guide, with the band around ``lambda0``."""
    l_min, l_max = ess_wavelength_band(lambda0, SAMPLE_Z)
    return ESS_butterfly(
        Lmin=l_min,
        Lmax=l_max,
        dist=GUIDE_IN_Z,
        focus_xw=GUIDE_SIZE,
        focus_yh=GUIDE_SIZE,
    )


def monitor(name: str, z: float, lambda0: float) -> Monitor_nD:
    """Create a time and wavelength monitor at a distance from the moderator, with the same band.

    It gives each neutron back unchanged, so it can stand anywhere in the beam.
    """
    band = ess_wavelength_band(lambda0, SAMPLE_Z)
    return Monitor_nD(
        xwidth=0.1,
        yheight=0.1,
        restore_neutron=1,
        options=time_lambda_options(z, None, band, 0.01, 5e-6),  # bins of 0.01 Å, 5 µs
        filename=name,
        at=[0, 0, z],
    )


# --8<-- [end:band]


# --8<-- [start:components]
class SimpleDGS(Instrument):
    """A source, a straight guide, three disk choppers, three monitors and a detector."""

    name = "SimpleDGS"  # the name of the instrument
    summary = "a simple direct geometry spectrometer, to show how an instrument is built"
    default_ctrl_params = SimpleDGSCtrlParams()

    # the class of each component, for mypy and the editor
    origin: Progress_bar
    source: ESS_butterfly
    guide_1: Guide_gravity
    bw: NXdisk_chopper
    guide_2: Guide_gravity
    ps: NXdisk_chopper
    guide_3: Guide_gravity
    mc: NXdisk_chopper
    pre_sample_monitor: Monitor_nD
    beamstop_monitor: Monitor_nD
    sample_monitor: Monitor_nD
    banana_detector: Monitor_nD

    def create_components(self, sample: Component | None = None) -> None:
        """Create the components, in beam order."""
        from_ctrl_params: dict[str, Any] = self.components_from_ctrl_params(self.ctrl_params)
        self.origin = Progress_bar(at=[0, 0, 0])
        self.source = from_ctrl_params["source"]
        self.guide_1 = guide(GUIDE_IN_Z, BW_Z - CHOPPER_GAP / 2)
        self.bw = chopper("bw", BW_Z, BW_SLIT)
        self.guide_2 = guide(BW_Z + CHOPPER_GAP / 2, PS_Z - CHOPPER_GAP / 2)
        self.ps = chopper("ps", PS_Z, SLIT)
        self.guide_3 = guide(PS_Z + CHOPPER_GAP / 2, MC_Z - CHOPPER_GAP / 2)
        self.mc = chopper("mc", MC_Z, SLIT)
        self.pre_sample_monitor = from_ctrl_params["pre_sample_monitor"]
        # after the sample in space, but before it here: it counts the direct beam
        self.beamstop_monitor = from_ctrl_params["beamstop_monitor"]
        self.sample_pos = Arm(at=[0, 0, SAMPLE_Z])
        self.sample_monitor = from_ctrl_params["sample_monitor"]
        self.place_sample(sample)
        self.banana_detector = banana_detector()

    # --8<-- [end:components]

    # --8<-- [start:components_from_ctrl_params]
    def components_from_ctrl_params(self, ctrl_params: SimpleDGSCtrlParams) -> dict[str, Component]:
        """Create only the components that depend on ``lambda0``: the source and the monitors."""
        lambda0 = ctrl_params.lambda0
        return {
            "source": source(lambda0),
            "pre_sample_monitor": monitor("pre_sample_monitor", PRE_SAMPLE_MONITOR_Z, lambda0),
            "beamstop_monitor": monitor("beamstop_monitor", BEAMSTOP_MONITOR_Z, lambda0),
            "sample_monitor": monitor("sample_monitor", SAMPLE_Z, lambda0),
        }

    # --8<-- [end:components_from_ctrl_params]

    # --8<-- [start:instr_params]
    def create_instr_params(self, ctrl_params: SimpleDGSCtrlParams) -> ParamDict:
        """Create the frequency and the delay of each chopper, from the control parameters."""
        nu_mc = ctrl_params.rrm * ESS_SOURCE_FREQUENCY
        nu_ps = MC_Z / PS_Z * nu_mc  # 3/2: ps opens once for each wavelength of mc
        speed = speed_from_wavelength(ctrl_params.lambda0)
        params = ParamDict()
        choppers = (("bw", BW_Z, ESS_SOURCE_FREQUENCY), ("ps", PS_Z, nu_ps), ("mc", MC_Z, nu_mc))
        for name, z, nu in choppers:
            delay = ctrl_params.t0_offset + z / speed
            params[f"nu_{name}"] = Param(nu, "Hz", f"frequency of chopper {name}")
            params[f"delay_{name}"] = Param(delay, "s", f"delay of chopper {name}")
        return params

    # --8<-- [end:instr_params]
