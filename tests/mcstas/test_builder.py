import shutil
import subprocess
from dataclasses import MISSING, dataclass, fields
from pathlib import Path

import pytest

from mcdgs.core import InstrParam, Instrument
from mcdgs.core.components import (
    Arm,
    Commodus_I3,
    Component,
    ESS_butterfly,
    FlatEllipse_finite_mirror,
    Guide_channeled,
    Monitor_nD,
    Polygon_ESS_butterfly,
    Progress_bar,
)
from mcdgs.instruments.trex.model import TRex
from mcdgs.mcstas import build_mcstas
from mcdgs.samples import aluminum, la2ni7, lead, vanadium


@dataclass(frozen=True)
class _NoParams:
    pass


class _Beamline(Instrument):
    """Another instrument: the builder takes it unchanged."""

    params_class = _NoParams
    name = "beamline"

    def __init__(self, params=None):
        super().__init__(params)
        self.origin = Progress_bar(at=[0, 0, 0])
        self.axis = Arm(at=[0, 0, 1], rotated=[0, "2.0*omega", 0], relative="origin")
        self.monitor = Monitor_nD(xwidth=0.1, yheight=0.1, at=[0, 0, 0.5], relative="axis")

    @property
    def instr_params(self):
        return [InstrParam("omega", 30.0, "deg", "sample rotation")]


def test_components_are_added_in_order_with_their_mcstas_names(tmp_path):
    trex = TRex(sample=aluminum())
    inst = build_mcstas(trex, input_path=tmp_path)
    assert [c.name for c in inst.component_list] == list(trex.components)
    assert [c.component_name for c in inst.component_list][:13] == [
        "Progress_bar", "Polygon_ESS_butterfly", "Monitor_nD", "Arm", "Guide_gravity", "Guide_gravity", "Guide_gravity",
        "Arm", "Guide_gravity", "Pol_bender", "Guide_gravity", "Monitor_nD", "Arm",
    ]  # fmt: skip
    assert [c.component_name for c in inst.component_list][-8:] == [
        "Slit", "Monitor_nD", "Monitor_nD", "Arm", "Monitor_nD", "Single_crystal",
        "Beamstop", "Monitor_nD",
    ]  # fmt: skip


def test_the_input_folder_is_created(tmp_path):
    folder = tmp_path / "new" / "in"
    inst = build_mcstas(_Beamline(), input_path=folder)
    assert folder.is_dir() and Path(inst.input_path) == folder


def test_by_default_the_input_folder_is_the_build_folder_of_the_workspace(tmp_path, monkeypatch):
    monkeypatch.setenv("MCDGS_WORKSPACE", str(tmp_path))
    inst = build_mcstas(_Beamline())
    assert Path(inst.input_path) == tmp_path / "beamline" / "builds" / "beamline"


def test_the_instrument_parameters_follow_the_params(tmp_path):
    trex = TRex()
    trex.update_params(bender_in=True, omega=30.0)
    params = {p.name: p.value for p in build_mcstas(trex, input_path=tmp_path).parameters}
    assert params == {p.name: p.value for p in trex.instr_params}
    assert (params["bender_in"], params["omega"]) == (1, 30.0)


def test_a_string_instrument_parameter_is_declared_as_a_string(tmp_path, monkeypatch):
    monkeypatch.setattr(
        _Beamline, "instr_params", [InstrParam("mode", "HF", "", "resolution setting")]
    )
    inst = build_mcstas(_Beamline(), input_path=tmp_path)
    assert (inst.parameters["mode"].type, inst.parameters["mode"].value) == ("string", '"HF"')


def test_the_placement_is_as_given(tmp_path):
    beamline = _Beamline()
    inst = build_mcstas(beamline, input_path=tmp_path)
    origin, axis = inst.get_component("origin"), inst.get_component("axis")
    assert origin.AT_reference is None and origin.ROTATED_reference is None  # ABSOLUTE
    assert axis.AT_data == [0, 0, 1] and axis.AT_reference == "origin"
    assert axis.ROTATED_data == [0, "2.0*omega", 0] and axis.ROTATED_reference == "origin"
    assert beamline.axis.rotated == [0, "2.0*omega", 0]  # the component itself is not changed


def test_at_relative_and_rotated_relative_override_relative(tmp_path):
    beamline = _Beamline()
    beamline.monitor.rotated_relative = "origin"  # at stays relative to the axis
    monitor = build_mcstas(beamline, input_path=tmp_path).get_component("monitor")
    assert monitor.AT_reference == "axis" and monitor.ROTATED_reference == "origin"
    beamline.monitor.at_relative = "origin"
    beamline.monitor.rotated_relative = None  # rotated is back to relative, the axis
    monitor = build_mcstas(beamline, input_path=tmp_path).get_component("monitor")
    assert monitor.AT_reference == "origin" and monitor.ROTATED_reference == "axis"


def test_the_instance_keywords_are_passed_on(tmp_path):
    beamline = _Beamline()
    beamline.axis.when = "omega>0"
    beamline.axis.group = "axes"
    beamline.axis.jump = "axis ITERATE 5"
    beamline.axis.split = "omega*2"
    beamline.axis.extend = "double seen = 1;"
    axis = build_mcstas(beamline, input_path=tmp_path).get_component("axis")
    assert axis.WHEN == "WHEN (omega>0)"
    assert axis.GROUP == "axes"
    assert axis.JUMP == "axis ITERATE 5"
    assert axis.SPLIT == "omega*2"
    assert "double seen = 1;" in axis.EXTEND


def test_a_string_parameter_is_quoted(tmp_path):
    source = build_mcstas(TRex(), input_path=tmp_path).get_component("source")
    assert source.sector == '"W"'
    assert source.beamline == 7  # a number is not quoted


def test_an_unset_string_parameter_is_mcstas_null(tmp_path):
    monitor = build_mcstas(_Beamline(), input_path=tmp_path).get_component("monitor")
    assert monitor.options == '"NULL"' and monitor.filename == '"NULL"'


def test_an_expression_is_not_quoted(tmp_path):
    beamline = _Beamline()
    beamline.monitor.xwidth = "2.0*omega"  # McStasScript takes an expression
    monitor = build_mcstas(beamline, input_path=tmp_path).get_component("monitor")
    assert monitor.xwidth == "2.0*omega"


def _written_instr(instrument, tmp_path):
    inst = build_mcstas(instrument, input_path=tmp_path)
    inst.write_full_instrument()
    return (tmp_path / f"{instrument.name}.instr").read_text()


def test_a_vector_parameter_is_declared_and_passed_by_name(tmp_path):
    text = _written_instr(TRex(), tmp_path)
    assert "double bender_rTopUpPar[5] = {0.99,0.0219,3.02,4.0,0.003};" in text
    assert "rTopUpPar = bender_rTopUpPar" in text


def test_each_chopper_has_an_array_of_its_own_size(tmp_path):
    # McStas 3.10.2 sizes a vector written in place by its first instance: bw1's 2 edges
    text = _written_instr(TRex(), tmp_path)
    for name, n_edges in [("bw1", 2), ("ps1", 8), ("mc1", 4)]:
        assert f"double {name}_slit_edges[{n_edges}] = {{" in text
        assert f"slit_edges = {name}_slit_edges, n_edges = {n_edges}" in text
    assert "slit_edges = {" not in text


def _masked(choppers):
    """_Beamline with a Polygon_ESS_butterfly of ``choppers`` as its source."""
    beamline = _Beamline()
    beamline.source = Polygon_ESS_butterfly(Lmin=1, Lmax=3, choppers=choppers)
    return beamline


TRAIN = [
    {"speed": "omega", "delay": 0.01, "beam": 180, "edges": [-10, 10], "path": 5.0, "aperture": 2.5},
    {"speed": 14, "delay": "omega*1e-3", "beam": 0, "edges": [-1, 1, 90, 100], "path": 30.0, "aperture": 0},
]  # fmt: skip


def test_the_chopper_train_is_declared_and_filled_in_initialize(tmp_path):
    text = _written_instr(_masked(TRAIN), tmp_path)
    declare = text[text.index("DECLARE") : text.index("INITIALIZE")]
    assert (
        "#ifdef CHOPPER_LIB_VERSION\n"
        "chopper_parameters source_choppers[2];\n"
        "double source_choppers_edges_0[2] = {-10, 10};\n"
        "double source_choppers_edges_1[4] = {-1, 1, 90, 100};\n"
        "double * source_choppers_pointer;\n"
        "#endif"
    ) in declare
    initialize = text[text.index("INITIALIZE") : text.index("TRACE")]
    assert initialize.count("#ifdef CHOPPER_LIB_VERSION") == initialize.count("#endif") == 1
    assert (
        "source_choppers[0] = (chopper_parameters){.speed = omega, .delay = 0.01, .beam = 180, "
        ".edge_count = 2, .edges = source_choppers_edges_0, .path = 5.0, .aperture = 2.5};"
    ) in initialize
    assert (
        "source_choppers[1] = (chopper_parameters){.speed = 14, .delay = omega*1e-3, .beam = 0, "
        ".edge_count = 4, .edges = source_choppers_edges_1, .path = 30.0, .aperture = 0};"
    ) in initialize
    assert "source_choppers_pointer = (double *) source_choppers;" in initialize
    assert "choppers = source_choppers_pointer, chopper_count = 2" in text


def test_without_a_disk_the_chopper_train_is_the_null_pointer(tmp_path):
    text = _written_instr(_masked([]), tmp_path)
    assert "source_choppers" not in text
    assert "choppers = 0, chopper_count = 0" in text


def test_the_region_file_is_named_after_the_source(tmp_path):
    source = build_mcstas(_masked(TRAIN), input_path=tmp_path).get_component("source")
    assert source.filename == '"source"'


def test_a_cif_file_reaches_mcstas_as_its_full_path(tmp_path):
    crystal = build_mcstas(TRex(sample=la2ni7()), input_path=tmp_path).get_component("sample")
    assert crystal.reflections.endswith('La2Ni7.cif"')
    assert Path(crystal.reflections.strip('"')).is_absolute()


def test_a_field_mcstas_does_not_know_is_left_out(tmp_path):
    crystal = build_mcstas(TRex(sample=aluminum()), input_path=tmp_path).get_component("sample")
    assert "lattice_params" not in crystal.parameter_names  # the crystal computes from it
    assert crystal.recip_cell == 1 and crystal.cz == pytest.approx(1.5516, abs=1e-4)


def test_a_computed_value_mcstas_does_not_know_raises(tmp_path, monkeypatch):
    monkeypatch.setattr(Monitor_nD, "mcstas_parameters", lambda _: {"bogus": 1})
    with pytest.raises(
        ValueError, match=r"monitor \(Monitor_nD\): no McStas parameter \['bogus'\]"
    ):
        build_mcstas(_Beamline(), input_path=tmp_path)


@pytest.mark.parametrize("source_class", [ESS_butterfly, Polygon_ESS_butterfly])
def test_a_wrong_sector_stops_the_build(tmp_path, source_class):
    trex = TRex()
    trex.source = source_class(Lmin=0.1, Lmax=10, sector="Q")
    with pytest.raises(ValueError, match="source: sector 'Q'"):
        build_mcstas(trex, input_path=tmp_path)


def test_every_field_of_the_phonon_sample_is_a_mcstas_parameter(tmp_path):
    beamline = _Beamline()
    beamline.sample = lead(at=[0, 0, 1], relative="axis", target_index=-1, focus_aw=10, focus_ah=10)
    sample = build_mcstas(beamline, input_path=tmp_path).get_component("sample")
    own = {f.name for f in fields(lead())} - {f.name for f in fields(Component)}
    assert own <= set(sample.parameter_names)
    assert (sample.a, sample.b, sample.M) == (4.9508, 9.405, 207.2)


def test_every_field_of_the_incoherent_sample_is_a_mcstas_parameter(tmp_path):
    beamline = _Beamline()
    beamline.sample = vanadium(at=[0, 0, 1], relative="axis", target_index=-1, focus_aw=10)
    sample = build_mcstas(beamline, input_path=tmp_path).get_component("sample")
    own = {f.name for f in fields(vanadium())} - {f.name for f in fields(Component)}
    assert own == set(sample.parameter_names)
    assert (sample.sigma_abs, sample.sigma_inc, sample.Vc) == (5.08, 5.08, 13.827)
    assert sample.geometry == '"NULL"'  # no shape file


@pytest.mark.parametrize(
    "component",
    [
        Commodus_I3(E0=3.36, E1=4.07),
        Guide_channeled(w1=0.04, h1=0.09, l=1.98),
        FlatEllipse_finite_mirror(),
    ],
    ids=lambda c: c.component_name,
)
def test_the_fields_and_defaults_are_those_of_the_mcstas_component(tmp_path, component):
    beamline = _Beamline()
    beamline.part = component
    built = build_mcstas(beamline, input_path=tmp_path).get_component("part")
    own = {f.name: f for f in fields(component) if f.name not in Component.KEYWORDS}
    assert list(own) == built.parameter_names  # every McStas parameter, in McStas's order
    for name, f in own.items():
        default = built.parameter_defaults[name]  # None where McStas requires the parameter
        if built.parameter_types[name] == "string":
            default = default.strip('"')
            default = None if default == "NULL" else default  # McStas's unset string
        assert f.default == default or (f.default is MISSING and default is None), name


def test_the_table_of_the_isis_moderator_is_quoted_and_its_band_is_not(tmp_path):
    beamline = _Beamline()
    beamline.source = Commodus_I3(
        Face="Let_TS2_HydroMod_Upgrade2021_8cmThick.mcstas", E0="omega", E1=4.07
    )
    source = build_mcstas(beamline, input_path=tmp_path).get_component("source")
    assert source.Face == '"Let_TS2_HydroMod_Upgrade2021_8cmThick.mcstas"'
    assert (source.E0, source.E1) == ("omega", 4.07)


@pytest.mark.skipif(shutil.which("mcrun") is None, reason="McStas is not on the PATH")
def test_mcstas_compiles_the_written_instrument(tmp_path):
    inst = build_mcstas(TRex(sample=aluminum()), input_path=tmp_path)
    inst.write_full_instrument()
    result = subprocess.run(  # compiled, not only translated: McStas lets a bad vector through
        ["mcrun", "-c", "-n", "0", "--no-output-files", "TRex.instr"],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
