import importlib
import inspect
import pkgutil
import re
import tomllib
from pathlib import Path

import pytest

import mcdgs.diagnostics.cspec as cspec_diagnostics
import mcdgs.diagnostics.trex as trex_diagnostics
from mcdgs.core import Instrument

SHARED = {  # used by the diagnostics, not one itself
    "mcdgs.diagnostics.trex.sample_runs",
    "mcdgs.diagnostics.trex.elastic_resolution_model",
    "mcdgs.diagnostics.trex.solid_angles",
    "mcdgs.diagnostics.cspec.sample_runs",
}
# diagnostics that reduce the runs of others, with no instrument of their own
ANALYSES = {"mcdgs.diagnostics.trex.elastic_resolution_wavelengths"}
MODULES = sorted(
    name
    for package in (trex_diagnostics, cspec_diagnostics)
    for info in pkgutil.iter_modules(package.__path__)
    if not info.ispkg and (name := f"{package.__name__}.{info.name}") not in SHARED
)
PYPROJECT = Path(__file__).parents[2] / "pyproject.toml"


def test_docs_diagnostics_runs_every_diagnostic_and_nothing_else():
    tasks = tomllib.loads(PYPROJECT.read_text())["tool"]["pixi"]["feature"]["mcstas"]["tasks"]
    run = re.findall(r"python -m ([\w.]+)", tasks["docs-diagnostics"]["cmd"])
    assert sorted(run) == MODULES


@pytest.mark.parametrize("name", sorted(set(MODULES) - ANALYSES))
def test_each_diagnostic_defines_its_instrument_in_one_function(name):
    module = importlib.import_module(name)
    define_instrument = module.define_instrument
    assert define_instrument.__module__ == module.__name__  # its own, not imported
    instrument = define_instrument()  # every argument has a default
    assert isinstance(instrument, Instrument)
    source = inspect.getsource(module)
    assert source.count("# --8<-- [start:instrument]") == 1
    assert source.count("# --8<-- [end:instrument]") == 1
    start = source.index("# --8<-- [start:instrument]")
    assert (
        start < source.index("def define_instrument(") < source.index("# --8<-- [end:instrument]")
    )
