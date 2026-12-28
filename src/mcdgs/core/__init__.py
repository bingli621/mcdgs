"""Entities shared by all instruments.

An instrument is a set of components. This package holds no files and no McStas code, and it
imports nothing else from mcdgs. The package layout is described in README.md.

The names below are imported from here, ``from mcdgs.core import Instrument``; the components
from :mod:`.components`.
"""

from .base import Instrument
from .components.beamline import Beamline
from .geometry import place_absolute, rotation
from .params import CtrlParams, Param, ParamDict
from .utils import (
    SE2V,
    bins_from_limits,
    evaluate,
    format_value,
    speed_from_energy,
    speed_from_wavelength,
)

__all__ = [
    "SE2V",
    "Beamline",
    "CtrlParams",
    "Instrument",
    "Param",
    "ParamDict",
    "bins_from_limits",
    "evaluate",
    "format_value",
    "place_absolute",
    "rotation",
    "speed_from_energy",
    "speed_from_wavelength",
]
