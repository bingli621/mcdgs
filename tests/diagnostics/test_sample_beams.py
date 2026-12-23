import importlib
import inspect
import pkgutil
from itertools import takewhile

import pytest

import mcdgs.diagnostics.cspec as cspec_diagnostics
import mcdgs.diagnostics.let as let_diagnostics
import mcdgs.diagnostics.trex as trex_diagnostics
from mcdgs.diagnostics.cspec import diffraction as cspec_diffraction
from mcdgs.diagnostics.cspec import powder_magnon as cspec_powder_magnon
from mcdgs.diagnostics.let import elastic_resolution as let_elastic_resolution
from mcdgs.diagnostics.let import powder_magnon as let_powder_magnon
from mcdgs.diagnostics.trex import elastic_resolution_incoherent_short as trex_elastic_short
from mcdgs.diagnostics.trex import elastic_resolution_modes as trex_elastic_modes
from mcdgs.diagnostics.trex import powder_diffraction as trex_powder_diffraction
from mcdgs.diagnostics.trex import powder_magnon_short as trex_powder_magnon_short
from mcdgs.diagnostics.trex import sample_runs as trex_runs


def _shares_a_beam(module):
    """Whether a module is a diagnostic that starts from a beam the diagnostics share."""
    source = inspect.getsource(module)
    makes_one = "runs.beam_run(" in source or "ElasticResolutionPage(" in source
    return makes_one and hasattr(module, "define_instrument")


SHARING = sorted(
    name
    for package in (trex_diagnostics, cspec_diagnostics, let_diagnostics)
    for info in pkgutil.iter_modules(package.__path__)
    if _shares_a_beam(importlib.import_module(name := f"{package.__name__}.{info.name}"))
)


def _modes(module):
    """The modes a diagnostic runs: its own, or those of the elastic resolution of T-Rex."""
    return trex_elastic_modes.MODES if hasattr(module, "page") else module.MODES


def _sample_runs(name):
    """The ``sample_runs`` of the instrument of a diagnostic."""
    return importlib.import_module(f"{name.rpartition('.')[0]}.sample_runs")


def _instruments(module):
    """The instruments a diagnostic runs: one per mode of its MODES, if it has them."""
    if "mode" in inspect.signature(module.define_instrument).parameters:
        return [module.define_instrument(mode) for mode in _modes(module)]
    return [module.define_instrument()]


def _up_to_sample(instrument):
    names = list(takewhile(lambda name: name != "sample_pos", instrument.components))
    return [(name, instrument.components[name]) for name in [*names, "sample_pos"]]


def test_the_sharing_diagnostics_are_found():
    assert len(SHARING) == 19


@pytest.mark.parametrize("name", SHARING)
def test_a_diagnostic_has_the_components_of_its_beam_up_to_the_sample(name):
    module = importlib.import_module(name)
    for instrument in _instruments(module):
        beam = _sample_runs(name).beam_instrument(instrument.params)
        assert _up_to_sample(instrument) == _up_to_sample(beam)
        assert beam.sample is None


def test_the_second_parts_never_share_a_folder():
    second = []
    for name in SHARING:
        module = importlib.import_module(name)
        run_names = getattr(getattr(module, "page", module), "run_names", None)
        if run_names is not None:
            takes_mode = "mode" in inspect.signature(run_names).parameters
            names = [run_names(mode) for mode in _modes(module)] if takes_mode else [run_names()]
            second += [from_name for _, from_name in names]
    assert len(second) == len(set(second))


def test_the_diagnostics_at_the_same_settings_read_the_same_beam():
    assert trex_elastic_short.page.run_names("RR")[0] == trex_powder_magnon_short.run_names("RR")[0]
    assert cspec_powder_magnon.run_names()[0] == cspec_diffraction.TO_SAMPLE
    assert let_elastic_resolution.run_names()[0] == let_powder_magnon.run_names()[0]


def test_the_powder_of_trex_has_a_beam_of_its_own_through_the_closed_slit():
    powder = trex_powder_diffraction.define_instrument()
    shared = trex_runs.beam_instrument(powder.params)
    assert (powder.slit_mc.xwidth, powder.slit_mc.yheight) != (
        shared.slit_mc.xwidth,
        shared.slit_mc.yheight,
    )
    assert trex_powder_diffraction.TO_SAMPLE != trex_runs.beam_name(powder.params)


def test_a_turned_sample_reads_the_beam_of_the_unturned_one():
    params = trex_elastic_short.define_instrument().params
    turned = trex_runs.beam_instrument(params.__class__(omega=45.0))
    assert turned.params == trex_runs.beam_instrument(params.__class__()).params
