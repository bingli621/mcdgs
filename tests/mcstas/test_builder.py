import shutil
import subprocess
from dataclasses import MISSING, dataclass, fields
from pathlib import Path

import pytest

from mcdgs.core import Beamline, CtrlParams, Instrument, Param, ParamDict
from mcdgs.core.components import (
    Arm,
    Commodus_I3,
    Component,
    ESS_butterfly,
    FlatEllipse_finite_mirror,
    Guide_channeled,
    Guide_gravity,
    Incoherent,
    Isotropic_Sqw,
    Monitor_nD,
    Phonon_simple,
    Polygon_ESS_butterfly,
    PowderN,
    Progress_bar,
    SpinWave_BCO,
)
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
from mcdgs.mcstas import build_mcstas
from mcdgs.samples import aluminum


@dataclass(frozen=True)
class _NoCtrlParams(CtrlParams):
    pass


class _Beamline(Instrument):
    """Another instrument: the builder takes it unchanged."""

    name = "beamline"

    def create_components(self, ctrl_params, sample=None):
        beamline = Beamline()
        beamline.origin = Progress_bar(at=[0, 0, 0])
        beamline.axis = Arm(at=[0, 0, 1], rotated=[0, "2.0*omega", 0], relative="origin")
        beamline.monitor = Monitor_nD(xwidth=0.1, yheight=0.1, at=[0, 0, 0.5], relative="axis")
        return beamline

    @property
    def instr_params(self):
        return ParamDict(omega=Param(30.0, "deg", "sample rotation"))


def test_components_are_added_in_order_with_their_mcstas_names(tmp_path):
    trex = TRex(TRexCtrlParams(), sample=aluminum())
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


def test_by_default_the_input_folder_is_the_build_folder_of_the_workspace(tmp_path, monkeypatch):
    monkeypatch.setenv("MCDGS_WORKSPACE", str(tmp_path))
    inst = build_mcstas(_Beamline(_NoCtrlParams()))
    assert Path(inst.input_path) == tmp_path / "beamline" / "builds" / "beamline"


def test_the_instrument_parameters_follow_the_params(tmp_path):
    trex = TRex(TRexCtrlParams())
    trex.update_ctrl_params(bender_in=True, omega=30.0)
    params = {p.name: p.value for p in build_mcstas(trex, input_path=tmp_path).parameters}
    assert params == {name: p.value for name, p in trex.instr_params.items()}
    assert (params["bender_in"], params["omega"]) == (1, 30.0)


def test_a_string_instrument_parameter_is_declared_as_a_string(tmp_path, monkeypatch):
    monkeypatch.setattr(
        _Beamline, "instr_params", ParamDict(mode=Param("HF", "", "resolution setting"))
    )
    inst = build_mcstas(_Beamline(_NoCtrlParams()), input_path=tmp_path)
    assert (inst.parameters["mode"].type, inst.parameters["mode"].value) == ("string", '"HF"')


def test_the_placement_is_as_given(tmp_path):
    beamline = _Beamline(_NoCtrlParams())
    inst = build_mcstas(beamline, input_path=tmp_path)
    origin, axis = inst.get_component("origin"), inst.get_component("axis")
    assert origin.AT_reference is None and origin.ROTATED_reference is None  # ABSOLUTE
    assert axis.AT_data == [0, 0, 1] and axis.AT_reference == "origin"
    assert axis.ROTATED_data == [0, "2.0*omega", 0] and axis.ROTATED_reference == "origin"
    assert beamline.axis.rotated == [0, "2.0*omega", 0]  # the component itself is not changed


def test_at_relative_and_rotated_relative_override_relative(tmp_path):
    beamline = _Beamline(_NoCtrlParams())
    beamline.monitor.rotated_relative = "origin"  # at stays relative to the axis
    monitor = build_mcstas(beamline, input_path=tmp_path).get_component("monitor")
    assert monitor.AT_reference == "axis" and monitor.ROTATED_reference == "origin"
    beamline.monitor.at_relative = "origin"
    beamline.monitor.rotated_relative = None  # rotated is back to relative, the axis
    monitor = build_mcstas(beamline, input_path=tmp_path).get_component("monitor")
    assert monitor.AT_reference == "origin" and monitor.ROTATED_reference == "axis"


def test_the_instance_keywords_are_passed_on(tmp_path):
    beamline = _Beamline(_NoCtrlParams())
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


def _written_instr(instrument, tmp_path):
    inst = build_mcstas(instrument, input_path=tmp_path)
    inst.write_full_instrument()
    return (tmp_path / f"{instrument.name}.instr").read_text()


def test_a_vector_parameter_is_declared_and_passed_by_name(tmp_path):
    text = _written_instr(TRex(TRexCtrlParams()), tmp_path)
    assert "double bender_rTopUpPar[5] = {0.99,0.0219,3.02,4.0,0.003};" in text
    assert "rTopUpPar = bender_rTopUpPar" in text


def test_each_chopper_has_an_array_of_its_own_size(tmp_path):
    # McStas 3.10.2 sizes a vector written in place by its first instance: bw1's 2 edges
    text = _written_instr(TRex(TRexCtrlParams()), tmp_path)
    for name, n_edges in [("bw1", 2), ("ps1", 8), ("mc1", 4)]:
        assert f"double {name}_slit_edges[{n_edges}] = {{" in text
        assert f"slit_edges = {name}_slit_edges, n_edges = {n_edges}" in text
    assert "slit_edges = {" not in text


def _masked(choppers):
    """_Beamline with a Polygon_ESS_butterfly of ``choppers`` as its source."""
    beamline = _Beamline(_NoCtrlParams())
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


def test_a_field_mcstas_does_not_know_is_left_out(tmp_path):
    crystal = build_mcstas(
        TRex(TRexCtrlParams(), sample=aluminum()), input_path=tmp_path
    ).get_component("sample")
    assert "lattice_params" not in crystal.parameter_names  # the crystal computes from it
    assert crystal.recip_cell == 1 and crystal.cz == pytest.approx(1.5516, abs=1e-4)


def test_a_computed_value_mcstas_does_not_know_raises(tmp_path, monkeypatch):
    monkeypatch.setattr(Monitor_nD, "mcstas_parameters", lambda _: {"bogus": 1})
    with pytest.raises(
        ValueError, match=r"monitor \(Monitor_nD\): no McStas parameter \['bogus'\]"
    ):
        build_mcstas(_Beamline(_NoCtrlParams()), input_path=tmp_path)


@pytest.mark.skipif(shutil.which("mcrun") is None, reason="McStas is not on the PATH")
def test_mcstas_compiles_the_written_instrument(tmp_path):
    inst = build_mcstas(TRex(TRexCtrlParams(), sample=aluminum()), input_path=tmp_path)
    inst.write_full_instrument()
    result = subprocess.run(  # compiled, not only translated: McStas lets a bad vector through
        ["mcrun", "-c", "-n", "0", "--no-output-files", "TRex.instr"],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr


@pytest.mark.parametrize(
    "component_class",
    [
        Commodus_I3,
        FlatEllipse_finite_mirror,
        Guide_channeled,
        Guide_gravity,
        Incoherent,
        Isotropic_Sqw,
        Monitor_nD,
        Phonon_simple,
        PowderN,
        SpinWave_BCO,
    ],
)
def test_the_fields_and_defaults_are_those_of_the_mcstas_component(tmp_path, component_class):
    inst = build_mcstas(_Beamline(_NoCtrlParams()), input_path=tmp_path)
    built = inst.add_component("part", component_class.__name__)
    own = {f.name: f for f in fields(component_class) if f.name not in Component.KEYWORDS}
    assert set(own) <= set(built.parameter_names)
    for name, default in built.parameter_defaults.items():
        required = default is None
        if name not in own:
            assert not required, name  # what the class leaves out, McStas has a default for
            continue
        if isinstance(default, str):
            default = default.strip('"')
            default = None if default in ("NULL", "", "0") else default  # McStas's unset string
        assert own[name].default == default or (own[name].default is MISSING and required), name


def test_strings_are_quoted_and_expressions_are_not(tmp_path):
    beamline = _Beamline(_NoCtrlParams())
    beamline.monitor.xwidth = "2.0*omega"
    beamline.source = ESS_butterfly(Lmin=0.1, Lmax="omega", sector="W")
    inst = build_mcstas(beamline, input_path=tmp_path)
    monitor, source = inst.get_component("monitor"), inst.get_component("source")
    assert (source.sector, source.Lmax) == ('"W"', "omega")
    assert monitor.xwidth == "2.0*omega"
    assert monitor.options == '"NULL"'  # unset
