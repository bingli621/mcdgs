"""Entities shared by all instruments.

An instrument is a set of components. This package holds no files and no McStas code, and it
imports nothing else from mcdgs. The package layout is described in README.md.

The names below are imported from here, ``from mcdgs.core import Instrument``; the components
from :mod:`.components`.
"""

from .base import Instrument
from .geometry import place_in_lab_frame, rotation_from_angles
from .params import CtrlParams, Param, ParamDict
from .section import Section
from .utils import (
    SE2V,
    bins_from_limits,
    evaluate,
    format_value,
    rounded,
    speed_from_energy,
    speed_from_wavelength,
)

__all__ = [
    "SE2V",
    "CtrlParams",
    "Instrument",
    "Param",
    "ParamDict",
    "Section",
    "bins_from_limits",
    "evaluate",
    "format_value",
    "place_in_lab_frame",
    "rotation_from_angles",
    "rounded",
    "speed_from_energy",
    "speed_from_wavelength",
]
