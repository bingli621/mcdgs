from pathlib import Path

import pytest

from mcdgs.core import Instrument
from mcdgs.core.components import Arm
from mcdgs.instruments import CSPEC, LET
from mcdgs.instruments.trex.model import TRex
from mcdgs.mcstas import RunType, Simulation, Workspace, model_name
from mcdgs.mcstas.simulation import _with_contents


def test_a_scan_has_a_point_per_value_of_its_variable():
    points = Simulation(TRex()).get_scan_points("b_rot", range(3), {"bender_in": 1})
    assert points == [
        {"bender_in": 1, "b_rot": 0.0},
        {"bender_in": 1, "b_rot": 1.0},
        {"bender_in": 1, "b_rot": 2.0},
    ]


@pytest.mark.parametrize(("variable", "instr_params"), [("b_rto", {}), ("b_rot", {"bender": 1})])
def test_a_scan_of_an_unknown_parameter_raises(variable, instr_params):
    with pytest.raises(KeyError):
        Simulation(TRex()).get_scan_points(variable, [1, 2], instr_params)


def _split_runs(arm):
    """The three split runs, at `arm`, each from a beam run named "beam"."""
    return [
        lambda sim: sim.run_to_arm(arm),
        lambda sim: sim.run_from_arm(arm, beam_run="beam"),
        lambda sim: sim.scan_from_arm(arm, "b_rot", [1], beam_run="beam"),
    ]


@pytest.mark.parametrize("split", range(3))
def test_a_split_run_at_an_arm_not_of_the_instrument_raises_before_anything(tmp_path, split):
    trex = TRex()
    arm = trex.sample_pos
    del trex.sample_pos
    sim = Simulation(trex, Workspace(tmp_path))
    with pytest.raises(ValueError, match="TRex has no arm 'sample_pos'"):
        _split_runs(arm)[split](sim)
    with pytest.raises(ValueError, match="TRex has no arm 'sample_pos'"):
        _split_runs(Arm(name="sample_pos"))[split](Simulation(TRex(), Workspace(tmp_path)))
    assert not any(tmp_path.iterdir())  # no run folder


@pytest.mark.parametrize("split", range(3))
def test_a_split_run_at_a_component_not_an_arm_raises_before_anything(tmp_path, split):
    trex = TRex()
    sim = Simulation(trex, Workspace(tmp_path))
    with pytest.raises(TypeError, match="cuts the beam at an Arm, not at a Progress_bar"):
        _split_runs(trex.origin)[split](sim)
    assert not any(tmp_path.iterdir())  # no run folder


def test_a_run_from_an_arm_without_a_run_to_the_arm_raises_before_anything(tmp_path):
    trex = TRex()
    sim = Simulation(trex, Workspace(tmp_path))
    with pytest.raises(FileNotFoundError, match="run_to_arm first"):
        sim.run_from_arm(trex.sample_pos)
    with pytest.raises(FileNotFoundError, match="no finished run 'missing'"):
        sim.scan_from_arm(trex.sample_pos, "b_rot", [1], beam_run="missing")
    assert not any(tmp_path.iterdir())  # no run folder


@pytest.mark.parametrize("given", [{"seed": 1}, {"folder_name": "beam"}])
def test_reusing_a_beam_needs_its_folder_and_seed_before_anything(tmp_path, given):
    trex = TRex()
    sim = Simulation(trex, Workspace(tmp_path))
    with pytest.raises(ValueError, match="reuse needs a folder_name and a seed"):
        sim.run_to_arm(trex.sample_pos, reuse=True, **given)
    assert not any(tmp_path.iterdir())  # no run folder


def test_a_run_from_an_arm_starts_at_the_arm_its_beam_was_cut_at(tmp_path, finished_run):
    finished_run(tmp_path / "TRex" / "runs" / "beam", 1, RunType.RUN_TO_ARM, arm="arm_mc")
    trex = TRex()
    sim = Simulation(trex, Workspace(tmp_path))
    with pytest.raises(ValueError, match="'beam' cut the beam at 'arm_mc', not at 'sample_pos'"):
        sim.run_from_arm(trex.sample_pos, beam_run="beam")
    with pytest.raises(ValueError, match="'beam' cut the beam at 'arm_mc', not at 'sample_pos'"):
        sim.scan_from_arm(trex.sample_pos, "b_rot", [1], beam_run="beam")
    assert [p.name for p in (tmp_path / "TRex" / "runs").iterdir()] == ["beam"]  # no run folder


def test_the_beam_of_an_earlier_session_is_named_not_guessed(tmp_path, finished_run):
    beam = finished_run(tmp_path / "TRex" / "runs" / "beam", 1, RunType.RUN_TO_ARM)
    finished_run(
        tmp_path / "TRex" / "runs" / "newer_beam", 2, RunType.RUN_TO_ARM, instrument="other"
    )
    sim = Simulation(TRex(), Workspace(tmp_path))
    assert sim.beam_run is None
    with pytest.raises(FileNotFoundError):
        sim.find_beam_run()  # none given, none of this simulation
    assert sim.find_beam_run("beam") == beam
    sim.beam_run = "beam"  # as run_to_arm leaves it
    assert sim.find_beam_run() == beam
    assert sim.find_beam_run("newer_beam").name == "newer_beam"  # the one given comes first


def test_only_a_run_to_an_arm_is_a_beam_run_and_it_is_not_replaced(tmp_path, finished_run):
    finished_run(tmp_path / "TRex" / "runs" / "beam", 1, RunType.RUN_TO_ARM, arm="sample_pos")
    finished_run(tmp_path / "TRex" / "runs" / "scan", 2, RunType.SCAN)
    trex = TRex()
    sim = Simulation(trex, Workspace(tmp_path))
    with pytest.raises(ValueError, match="'scan' is a scan run, not a run_to_arm"):
        sim.run_from_arm(trex.sample_pos, beam_run="scan")
    with pytest.raises(ValueError, match="folder_name 'beam'"):
        sim.run_from_arm(trex.sample_pos, "beam", beam_run="beam")
    assert (tmp_path / "TRex" / "runs" / "beam" / "run.json").is_file()  # still there


def test_the_folders_are_those_of_the_workspace(tmp_path, monkeypatch):
    monkeypatch.setenv("MCDGS_WORKSPACE", str(tmp_path / "found"))
    sim = Simulation(TRex())
    assert sim.workspace == Workspace(tmp_path / "found" / "TRex")
    monkeypatch.delenv("MCDGS_WORKSPACE")  # fixed when the simulation was created
    assert sim.workspace.root == tmp_path / "found" / "TRex"
    assert Simulation(TRex(), Workspace(tmp_path / "w")).workspace.root == tmp_path / "w" / "TRex"


@pytest.mark.parametrize("cls", [TRex, CSPEC, LET])
def test_every_variant_of_an_instrument_works_in_the_folder_of_its_model(tmp_path, cls):
    class Variant(cls):
        name = "variant"

    variant = Variant()
    variant.name = "renamed"  # an instance may change its own name
    assert model_name(cls()) == model_name(variant) == cls.name
    assert Simulation(variant, Workspace(tmp_path)).workfolder == cls.name


def test_an_instrument_of_its_own_works_in_the_folder_of_its_name(tmp_path):
    class Own(Instrument):
        params_class = TRex.params_class
        name = "own"

    assert model_name(Own()) == "own"
    assert Simulation(Own(), Workspace(tmp_path)).workspace.root == tmp_path / "own"


def test_a_simulation_works_in_the_folder_it_is_given(tmp_path):
    from mcdgs.diagnostics.trex.source import TRexSource

    sim = Simulation(TRexSource(), Workspace(tmp_path), workfolder=TRex.name)
    assert (sim.workfolder, sim.workspace.root) == ("TRex", tmp_path / "TRex")
    run, inst = sim._prepare("source")
    assert run.folder == tmp_path / "TRex" / "runs" / "_unfinished_source"
    assert Path(inst.input_path) == tmp_path / "TRex" / "builds" / "trex_source"


def test_a_variant_runs_in_the_workspace_of_its_model(tmp_path):
    class Variant(TRex):
        name = "trex_variant"

    sim = Simulation(Variant(), Workspace(tmp_path))
    run, inst = sim._prepare("mine")
    assert run.folder == tmp_path / "TRex" / "runs" / "_unfinished_mine"
    assert Path(inst.input_path) == tmp_path / "TRex" / "builds" / "trex_variant"


def test_the_record_of_a_run_has_every_instrument_parameter_it_used(tmp_path):
    sim = Simulation(TRex(), Workspace(tmp_path))
    run, _ = sim._prepare("mine", RunType.RUN, {"bender_in": 1, "omega": 30}, ncount=1e4, seed=3)
    defaults = {p.name: p.value for p in TRex().instr_params}
    assert run.instr_params.keys() == defaults.keys()
    assert (run.instr_params["bender_in"], run.instr_params["omega"]) == (1.0, 30.0)  # as given
    assert run.instr_params["b_rot"] == defaults["b_rot"]  # not given: as the instrument has it
    assert (run.instrument, run.ncount, run.seed) == ("TRex", 1e4, 3)
    assert (
        run.folder == tmp_path / "TRex" / "runs" / "_unfinished_mine" and not run.folder.exists()
    )  # not saved yet


def test_the_record_of_a_scan_has_its_variable_apart_from_the_other_parameters(tmp_path):
    sim = Simulation(TRex(), Workspace(tmp_path))
    run, _ = sim._prepare(
        None, RunType.SCAN_FROM_ARM, {"bender_in": 1}, variable="omega", values=[0.0, 1.0]
    )
    assert run.folder.name.endswith("_scan_omega_from_arm")
    assert (run.variable, run.values) == ("omega", [0.0, 1.0])
    assert run.variable_unit == "deg"  # as the instrument parameter has it
    assert "omega" not in run.instr_params and run.instr_params["bender_in"] == 1.0
    assert run.started.tzinfo is not None


def test_the_record_of_a_run_from_an_arm_names_its_beam_run_and_arm(tmp_path):
    sim = Simulation(TRex(), Workspace(tmp_path))
    run, _ = sim._prepare("a", RunType.RUN_FROM_ARM, {}, beam_run="to_sample", arm="sample_pos")
    assert (run.beam_run, run.arm, run.ncount) == ("to_sample", "sample_pos", None)


def test_a_run_mcstasscript_starts_itself_gets_its_settings_without_nexus(tmp_path):
    sim = Simulation(TRex(), Workspace(tmp_path))
    run, inst = sim._prepare("diagnose", ncount=1e4, seed=3)
    Simulation._set_mcstasscript_settings(inst, run, nexus=False, mpi="auto")
    assert (
        run.run_type is RunType.RUN
        and run.folder == tmp_path / "TRex" / "runs" / "_unfinished_diagnose"
    )
    assert run.instr_params == {p.name: float(p.value) for p in TRex().instr_params}
    assert inst._run_settings["NeXus"] is False  # McStasScript keeps them private
    assert inst._run_settings["output_path"] == str(run.folder)
    assert (inst._run_settings["ncount"], inst._run_settings["seed"]) == (1e4, 3)


def test_a_file_the_instr_reads_is_told_by_its_contents_not_its_path(tmp_path):
    texts = []
    for folder, contents in (("a", "same"), ("b", "same"), ("c", "other")):
        path = tmp_path / folder / "table.sqw"
        path.parent.mkdir()
        path.write_text(contents)
        texts.append(_with_contents(f'Sqw_coh = "{path}", geometry = "/no/such/file"'))
    assert texts[0] == texts[1] != texts[2]
    assert '"/no/such/file"' in texts[0]
