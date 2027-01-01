import importlib
import inspect
import pkgutil
from itertools import takewhile

import pytest

import mcdgs.diagnostics.cspec as cspec_diagnostics
import mcdgs.diagnostics.let as let_diagnostics
import mcdgs.diagnostics.trex as trex_diagnostics
from mcdgs.diagnostics.trex.elastic_resolution_modes import MODES
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
from mcdgs.measurement import TRexMeasurement


def _measurements(module):
    """The measurements of a diagnostic: one per mode, if it has modes, and none without a sample."""
    define_measurement = getattr(getattr(module, "page", module), "define_measurement", None)
    if define_measurement is None:
        return []
    if "mode" in inspect.signature(define_measurement).parameters:
        return [define_measurement(mode) for mode in getattr(module, "MODES", MODES)]
    return [define_measurement()]


MEASUREMENTS = {
    f"{package.__name__.rpartition('.')[2]}.{info.name}": measurements
    for package in (trex_diagnostics, cspec_diagnostics, let_diagnostics)
    for info in pkgutil.iter_modules(package.__path__)
    if (measurements := _measurements(importlib.import_module(f"{package.__name__}.{info.name}")))
}


def _up_to_sample(instrument):
    names = list(takewhile(lambda name: name != "sample_pos", instrument.components))
    return [(name, instrument.components[name]) for name in [*names, "sample_pos"]]


def test_the_diagnostics_with_a_sample_are_found():
    assert len(MEASUREMENTS) == 20


@pytest.mark.parametrize("name", MEASUREMENTS)
def test_a_diagnostic_has_the_components_of_its_beam_up_to_the_sample(name):
    for measurement in MEASUREMENTS[name]:
        beam = measurement.beam.instrument
        assert _up_to_sample(measurement.instrument) == _up_to_sample(beam)


def test_the_runs_from_the_sample_never_share_a_folder():
    names = [measurement.name for each in MEASUREMENTS.values() for measurement in each]
    assert len(names) == len(set(names))


@pytest.mark.parametrize(
    ("one", "other"),
    [
        ("trex.elastic_resolution_incoherent_middle", "trex.diffraction"),
        ("cspec.elastic_resolution_incoherent_short", "cspec.diffraction"),
        ("let.elastic_resolution", "let.diffraction"),
    ],
)
def test_the_diagnostics_at_the_same_settings_read_the_same_beam(one, other):
    beam, same = MEASUREMENTS[one][0].beam, MEASUREMENTS[other][0].beam
    assert (beam.name, beam.ncount) == (same.name, same.ncount)


def test_the_powder_of_trex_has_a_beam_of_its_own_through_the_closed_slit():
    (powder,) = MEASUREMENTS["trex.powder_diffraction"]
    shared = powder.shared_beam()
    assert powder.beam.instrument.slit_mc != shared.instrument.slit_mc
    assert powder.beam.name != shared.name


def test_the_shared_beam_has_no_sample_and_is_that_of_the_unturned_one():
    (still,) = MEASUREMENTS["trex.diffraction"]
    assert "sample" not in still.beam.instrument.components
    turned = TRexMeasurement(TRex(TRexCtrlParams(omega=45.0)), "turned").beam
    assert turned.instrument.ctrl_params == still.beam.instrument.ctrl_params
