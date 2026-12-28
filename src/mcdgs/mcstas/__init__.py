"""Everything that talks to McStas: building the instrument, drawing it and running simulations.

The names below are imported from here, ``from mcdgs.mcstas import Simulation``.
"""

from .builder import build_mcstas, model_name
from .drawing import built_to_draw, component_range, draw_diagram, draw_instrument, write_instr_file
from .mcrun import random_seed
from .mcstasscript_diagnostics import McStasScriptDiagnostics
from .reader import (
    numeric_parameters,
    read_detector_pixels,
    read_events,
    read_mcstas_maps,
    read_monitor_total,
    read_pixels,
)
from .runs import OutdatedRunError, Run, RunType, monitor_file, recorded_instr_params
from .simulation import Simulation
from .tested_instr import write_tested_instr
from .workspace import Workspace

__all__ = [
    "McStasScriptDiagnostics",
    "OutdatedRunError",
    "Run",
    "RunType",
    "Simulation",
    "Workspace",
    "build_mcstas",
    "built_to_draw",
    "component_range",
    "draw_diagram",
    "draw_instrument",
    "model_name",
    "monitor_file",
    "numeric_parameters",
    "random_seed",
    "read_detector_pixels",
    "read_events",
    "read_mcstas_maps",
    "read_monitor_total",
    "read_pixels",
    "recorded_instr_params",
    "write_instr_file",
    "write_tested_instr",
]
