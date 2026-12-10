"""Building blocks of an instrument: one dataclass per McStas component.

Components know nothing about files and import no McStas code. Each provides its McStas
parameters through ``mcstas_parameters`` (its fields plus anything it computes).

A value that follows from a component's own values is a property computed when used. A value that
depends on other components, such as the positions, is left to the instrument.

``COMPONENTS`` maps every component class's name, which is also its McStas component, to the
class. A parameters file names a component's class by it.
"""

from .base import Component
from .choppers import NXdisk_chopper
from .crystal import Single_crystal
from .incoherent import Incoherent
from .magnon import SpinWave_BCO
from .masked_source import Polygon_Commodus_I3, Polygon_ESS_butterfly
from .misc import Arm, Progress_bar
from .monitors import Monitor_nD
from .optics import (
    Beamstop,
    FlatEllipse_finite_mirror,
    Guide_channeled,
    Guide_gravity,
    Pol_bender,
    Slit,
)
from .phonon import Phonon_simple
from .powder import PowderN
from .source import Commodus_I3, ESS_butterfly
from .sqw import Isotropic_Sqw

__all__ = [
    "COMPONENTS",
    "Arm",
    "Beamstop",
    "Commodus_I3",
    "Component",
    "ESS_butterfly",
    "FlatEllipse_finite_mirror",
    "Guide_channeled",
    "Guide_gravity",
    "Incoherent",
    "Isotropic_Sqw",
    "Monitor_nD",
    "NXdisk_chopper",
    "Phonon_simple",
    "Pol_bender",
    "Polygon_Commodus_I3",
    "Polygon_ESS_butterfly",
    "PowderN",
    "Progress_bar",
    "Single_crystal",
    "Slit",
    "SpinWave_BCO",
]

COMPONENTS: dict[str, type[Component]] = {  # every class exported here but the base
    name: globals()[name] for name in __all__ if name not in ("COMPONENTS", "Component")
}
