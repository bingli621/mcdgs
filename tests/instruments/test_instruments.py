"""What every instrument does the same way: its name, its parameters file, its committed
instrument file, its sample and its source."""

import math
from dataclasses import fields, replace
from pathlib import Path

import pytest
import yaml

from mcdgs.core.components import Polygon_ESS_butterfly
from mcdgs.instruments import CSPEC, LET, TRex, cspec, let, trex
from mcdgs.instruments.cspec.model import CtrlParams as CSPECCtrlParams
from mcdgs.instruments.let.model import CtrlParams as LETCtrlParams
from mcdgs.instruments.trex.model import CtrlParams as TRexCtrlParams
from mcdgs.io.dict_io import to_dict
from mcdgs.mcstas import build_mcstas
from mcdgs.samples import aluminum

DOCS = Path(__file__).resolve().parents[2] / "docs" / "instruments"

# each instrument with its default parameters, its parameters file and the folder of its pages
CASES = [
    pytest.param(TRex, TRexCtrlParams(), trex.PARAMS_FILE, "trex", id="TRex"),
    pytest.param(CSPEC, CSPECCtrlParams(), cspec.PARAMS_FILE, "cspec", id="CSPEC"),
    pytest.param(LET, LETCtrlParams(), let.PARAMS_FILE, "let", id="LET"),
]
INSTRUMENT_CLASSES = [
    pytest.param(TRex, TRexCtrlParams(), id="TRex"),
    pytest.param(CSPEC, CSPECCtrlParams(), id="CSPEC"),
    pytest.param(LET, LETCtrlParams(), id="LET"),
]
# the instruments of ESS: a source that the choppers can mask, a central wavelength lambda0, and
# pairs of disks ps1 and ps2, and mc1 and mc2
ESS_INSTRUMENT_CLASSES = [
    pytest.param(TRex, TRexCtrlParams(), id="TRex"),
    pytest.param(CSPEC, CSPECCtrlParams(), id="CSPEC"),
]


def _close(a, b):
    """`a` and `b` are the same nested dict, numbers but bools equal to 1e-12 relative: the math
    library of another platform may round atan or sin in the last bit."""
    if isinstance(a, dict):
        return isinstance(b, dict) and list(a) == list(b) and all(_close(a[k], b[k]) for k in a)
    if isinstance(a, list):
        return isinstance(b, list) and len(a) == len(b) and all(map(_close, a, b))
    numbers = (int, float)
    if isinstance(a, numbers) and isinstance(b, numbers) and bool not in (type(a), type(b)):
        return math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-15)
    return a == b and type(a) is type(b)


def _without_date(text: str) -> list[str]:
    """The lines of an .instr file, less the date McStasScript writes in its header."""
    return [line for line in text.splitlines() if not line.startswith("* Date:")]


@pytest.mark.parametrize(("cls", "defaults", "params_file", "_"), CASES)
def test_params_yaml_is_the_default_instrument_saved(cls, defaults, params_file, _):
    # if this fails after a change to the model: save(cls(defaults), params_file) and review the diff
    assert _close(yaml.safe_load(params_file.read_text(encoding="utf-8")), to_dict(cls(defaults)))


@pytest.mark.parametrize(("cls", "defaults", "_", "folder"), CASES)
def test_the_instr_file_of_the_docs_matches_the_default_model(cls, defaults, _, folder, tmp_path):
    # the files of the documentation are committed: if this fails, run
    # `pixi run docs-diagnostics` and commit what it changes
    instrument = cls(defaults)
    build_mcstas(instrument, input_path=tmp_path).write_full_instrument()
    fresh = (tmp_path / f"{instrument.name}.instr").read_text()
    committed = (DOCS / folder / "figures" / "overview" / f"{instrument.name}.instr").read_text()
    assert _without_date(fresh) == _without_date(committed), "run `pixi run docs-diagnostics`"


@pytest.mark.parametrize(("cls", "defaults"), INSTRUMENT_CLASSES)
def test_the_params_must_be_given(cls, defaults):
    assert cls(defaults).ctrl_params is defaults
    with pytest.raises(TypeError, match="ctrl_params"):
        cls()


@pytest.mark.parametrize(("cls", "defaults"), INSTRUMENT_CLASSES)
def test_a_sample_is_at_the_sample_position(cls, defaults):
    instrument = cls(defaults, sample=aluminum())
    assert instrument.sample.at_relative == "sample_pos"
    assert instrument.get_position_of("sample") == instrument.get_position_of("sample_pos")


@pytest.mark.parametrize(("cls", "defaults"), INSTRUMENT_CLASSES)
def test_a_sample_relative_to_another_component_is_refused(cls, defaults):
    with pytest.raises(ValueError, match="'source', not to 'sample_pos'"):
        cls(defaults, sample=aluminum(relative="source"))
    with pytest.raises(ValueError, match="'source', not to 'sample_pos'"):
        cls(defaults, sample=aluminum(_rotated_reference="source"))


@pytest.mark.parametrize(("cls", "defaults"), INSTRUMENT_CLASSES)
def test_a_sample_placed_or_turned_from_the_sample_position_is_relative_to_it(cls, defaults):
    sample = cls(defaults, sample=aluminum(_at_reference="sample_pos")).sample
    assert (sample.at_relative, sample._at_reference, sample._rotated_reference) == (
        "sample_pos",
        None,
        None,
    )


@pytest.mark.parametrize(("cls", "defaults"), INSTRUMENT_CLASSES)
def test_the_given_sample_is_not_changed(cls, defaults):
    crystal = aluminum()
    instrument = cls(defaults, sample=crystal)
    assert instrument.sample is not crystal
    assert (crystal.name, crystal.at_relative) == (None, None)


@pytest.mark.parametrize(("cls", "defaults"), ESS_INSTRUMENT_CLASSES)
def test_the_source_is_masked_by_the_instrument_parameter_off_by_default(cls, defaults):
    instrument = cls(defaults)
    assert type(instrument.source) is Polygon_ESS_butterfly
    assert instrument.source.use_region == instrument.source.resample == "source_masked"
    assert not instrument.ctrl_params.source_masked
    assert instrument.numeric_instr_params()["source_masked"] == 0
    ctrl_params = replace(instrument.ctrl_params, source_masked=True)
    assert cls(ctrl_params=ctrl_params).numeric_instr_params()["source_masked"] == 1


@pytest.mark.parametrize("masked", [False, True])
@pytest.mark.parametrize(("cls", "defaults"), ESS_INSTRUMENT_CLASSES)
def test_a_new_lambda0_keeps_the_source_masked_or_not(cls, defaults, masked):
    ctrl_params = replace(defaults, source_masked=masked)
    instrument = cls(ctrl_params=ctrl_params)
    instrument.update_ctrl_params(lambda0=4.0)
    assert instrument.ctrl_params.source_masked == masked
    assert instrument.source == cls(ctrl_params=instrument.ctrl_params).source


@pytest.mark.parametrize(("cls", "defaults"), ESS_INSTRUMENT_CLASSES)
@pytest.mark.parametrize("pair", [("ps1", "ps2"), ("mc1", "mc2")])
def test_the_disks_of_a_pair_cross_the_beam_in_opposite_directions(cls, defaults, pair):
    # NXdisk_chopper turns every disk in one sense about its spindle, so where the beam crosses
    # it a slit moves across the beam as sign(nu) cos(beam_angle): to +x with the axle below
    # (0 deg) and nu positive, to -x with the axle above (180 deg)
    instrument = cls(defaults)
    values = {p.name: p.value for p in instrument.instr_params}
    directions = [
        math.copysign(1, values[f"nu_{name}"])
        * round(math.cos(math.radians(instrument.components[name].beam_angle)))
        for name in pair
    ]
    assert directions[0] == -directions[1]


@pytest.mark.parametrize(("cls", "defaults"), INSTRUMENT_CLASSES)
def test_every_when_names_an_instrument_parameter(cls, defaults):
    instrument = cls(defaults)
    names = {p.name for p in instrument.instr_params}
    whens = [c.when for c in instrument.components.values() if c.when is not None]
    assert whens
    assert all(when.split("==")[0].strip() in names for when in whens)


@pytest.mark.parametrize(("cls", "defaults"), ESS_INSTRUMENT_CLASSES)
def test_each_chopper_window_is_as_wide_as_the_exit_of_the_guide_in_front(cls, defaults):
    instrument = cls(defaults)
    for name, disk in instrument.choppers.items():
        assert disk.xwidth == instrument.get_upstream_guide_of(name).w2


@pytest.mark.parametrize(
    ("cls", "defaults", "parked"),
    [
        pytest.param(TRex, TRexCtrlParams(), {"rrm": 0}, id="TRex"),
        pytest.param(CSPEC, CSPECCtrlParams(), {"nu_mc": 0.0}, id="CSPEC"),
    ],
)
def test_the_masked_source_needs_the_choppers_turning(cls, defaults, parked):
    with pytest.raises(ValueError, match="masked source"):
        type(defaults)(source_masked=True, **parked)
    # nor by an update, which leaves the parameters as they were
    for start, update in (({"source_masked": True}, parked), (parked, {"source_masked": True})):
        ctrl_params = replace(defaults, **start)
        instrument = cls(ctrl_params=ctrl_params)
        with pytest.raises(ValueError, match="masked source"):
            instrument.update_ctrl_params(**update)
        assert instrument.ctrl_params == ctrl_params


@pytest.mark.parametrize(("cls", "ctrl_params"), INSTRUMENT_CLASSES)
def test_running_conditions_give_every_ctrl_param_in_lines_that_fit_a_figure(cls, ctrl_params):
    lines = cls(ctrl_params=ctrl_params).running_conditions().splitlines()
    assert max(map(len, lines)) <= 80
    parts = " ".join(lines).split(" · ")[1:]
    assert [part.split(" = ")[0] for part in parts] == [f.name for f in fields(ctrl_params)]
