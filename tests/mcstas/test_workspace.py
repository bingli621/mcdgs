import re
import threading
from pathlib import Path

import pytest

from mcdgs.mcstas import RunType, Workspace, workspace

TO_ARM, FROM_ARM = RunType.RUN_TO_ARM, RunType.SCAN_FROM_ARM


def test_the_root_is_the_one_given(tmp_path, monkeypatch):
    monkeypatch.setenv("MCDGS_WORKSPACE", str(tmp_path / "variable"))
    assert Workspace.find(tmp_path / "given").root == tmp_path / "given"
    assert Workspace.find("~/given").root == Path.home() / "given"


def test_without_a_root_it_is_the_one_of_the_environment_variable(tmp_path, monkeypatch):
    monkeypatch.setenv("MCDGS_WORKSPACE", str(tmp_path / "variable"))
    assert Workspace.find().root == tmp_path / "variable"


def test_without_the_variable_the_root_is_next_to_the_repo(tmp_path, monkeypatch):
    monkeypatch.delenv("MCDGS_WORKSPACE", raising=False)
    monkeypatch.chdir(tmp_path)  # the current folder does not matter
    repo = tmp_path / "GitHub" / "mcdgs"
    (repo / "src" / "mcdgs").mkdir(parents=True)
    (repo / "pyproject.toml").touch()
    assert workspace._repo(repo / "src" / "mcdgs") == repo
    monkeypatch.setattr(workspace, "_repo", lambda: repo)
    assert Workspace.find().root == tmp_path / "GitHub" / "mcdgs_workspace"
    (repo / "mcdgs_workspace").mkdir()  # where the root was before
    with pytest.warns(UserWarning, match="is not used"):
        assert Workspace.find().root == tmp_path / "GitHub" / "mcdgs_workspace"


def test_without_the_repo_the_root_is_in_the_current_folder(tmp_path, monkeypatch):
    monkeypatch.delenv("MCDGS_WORKSPACE", raising=False)
    assert workspace._repo(tmp_path / "lib" / "site-packages" / "mcdgs") is None
    monkeypatch.setattr(workspace, "_repo", lambda: None)
    monkeypatch.chdir(tmp_path)
    found = Workspace.find()
    assert found.root == tmp_path / "mcdgs_workspace"
    monkeypatch.chdir(tmp_path.parent)
    assert found.root == tmp_path / "mcdgs_workspace"  # fixed when it was found


def test_each_kind_of_file_has_its_folder_in_the_root(tmp_path):
    workspace = Workspace(tmp_path)
    assert workspace.builds_folder == tmp_path / "builds"
    assert workspace.inputs_folder == tmp_path / "inputs"
    assert workspace.runs_folder == tmp_path / "runs"
    assert workspace.results_folder == tmp_path / "results"
    assert workspace.build_folder("TRex") == tmp_path / "builds" / "TRex"
    assert workspace.run_folder("scan") == tmp_path / "runs" / "scan"
    assert workspace.result_folder("choppers") == tmp_path / "results" / "choppers"
    assert not any(tmp_path.iterdir())  # only paths: nothing is created


def test_cleaning_the_builds_removes_every_build_folder_and_nothing_else(tmp_path):
    workspace = Workspace(tmp_path)
    assert workspace.clean_builds() == []  # no builds folder yet
    builds = [workspace.build_folder(name) for name in ("TRex", "trex_extraction")]
    for build in builds:
        (build / "TRex_mcdisplay_0").mkdir(parents=True)
    run = workspace.run_folder("scan")
    run.mkdir(parents=True)
    assert workspace.clean_builds() == builds
    assert workspace.builds_folder.is_dir() and not any(workspace.builds_folder.iterdir())
    assert run.is_dir()


@pytest.mark.parametrize(
    "folder_name", ["", ".", "..", "../data", "a/b", "/tmp", ".hidden", "a b", 3]
)
def test_a_folder_name_is_one_safe_folder_name(tmp_path, folder_name):
    with pytest.raises(ValueError, match="folder_name"):
        Workspace(tmp_path).new_run_folder(folder_name, "run")
    assert not any(tmp_path.iterdir())


def test_runs_without_a_name_get_new_folders_by_time_and_label(tmp_path):
    workspace = Workspace(tmp_path)
    first = workspace.new_run_folder(None, "scan_omega")
    assert first.parent == workspace.runs_folder
    assert workspace.runs_folder.is_dir() and not first.exists()  # mcrun creates the run folder
    assert re.fullmatch(r"_unfinished_\d{8}-\d{6}_scan_omega", first.name)
    first.mkdir()  # as the run fills it
    second = workspace.new_run_folder(None, "scan_omega")
    assert second != first
    assert first.exists()  # a new run never cleans an earlier one


def test_a_named_run_replaces_an_earlier_one_only_once_it_has_finished(tmp_path, finished_run):
    workspace = Workspace(tmp_path)
    earlier = finished_run(workspace.run_folder("mine"), 1)
    folder = workspace.new_run_folder("mine", "run")
    run = finished_run(folder, 2)  # as McStas fills it, then a failure
    assert workspace.list_runs() == [earlier]
    assert workspace.new_run_folder("mine", "run") == folder and not folder.exists()  # again
    folder.mkdir()
    finished = run.finish()
    assert finished.folder == workspace.run_folder("mine")
    assert workspace.list_runs() == [finished]
    assert [path.name for path in workspace.runs_folder.iterdir()] == ["mine"]


def test_the_finished_runs_are_listed_newest_first_by_their_start(tmp_path, finished_run):
    workspace = Workspace(tmp_path)
    old = finished_run(workspace.run_folder("z_named_last"), 1, RunType.SCAN)
    new = finished_run(workspace.run_folder("a_named_first"), 2, RunType.SCAN)
    unfinished = workspace.run_folder("unfinished")  # no record
    unfinished.mkdir()
    (unfinished / "mccode.h5").touch()
    assert workspace.list_runs() == [new, old]


def test_the_latest_run_is_the_newest_of_its_type_and_instrument(tmp_path, finished_run):
    workspace = Workspace(tmp_path)
    finished_run(workspace.run_folder("a"), 1, RunType.SCAN)
    scan = finished_run(workspace.run_folder("b"), 2, RunType.SCAN)
    other = finished_run(workspace.run_folder("c"), 3, RunType.SCAN, instrument="trex_extraction")
    beam = finished_run(workspace.run_folder("d"), 4, TO_ARM)
    assert workspace.latest_run() == beam
    assert workspace.latest_run(RunType.SCAN) == other
    assert workspace.latest_run(RunType.SCAN, "TRex") == scan
    assert workspace.latest_run(instrument="trex_extraction") == other
    with pytest.raises(FileNotFoundError, match="type scan_from_arm and instrument TRex"):
        workspace.latest_run(FROM_ARM, "TRex")
    with pytest.raises(FileNotFoundError, match="no finished run in"):
        Workspace(tmp_path / "missing").latest_run()


def test_clean_keeps_the_newest_runs_the_beam_and_unfinished_folders(tmp_path, finished_run):
    workspace = Workspace(tmp_path)
    beam = finished_run(workspace.run_folder("a_beam"), 1, TO_ARM)
    runs = [finished_run(workspace.run_folder(f"run{n}"), 10 + n).folder for n in range(4)]
    unfinished = workspace.run_folder("unfinished")
    unfinished.mkdir()
    (unfinished / "mccode.h5").touch()

    assert workspace.clean_runs(keep=0) == []  # they were given their names
    assert workspace.clean_runs(keep=2, named=True) == runs[1::-1]
    assert sorted(workspace.runs_folder.iterdir()) == [beam.folder, *runs[2:], unfinished]


def test_clean_without_a_type_never_removes_a_run_to_an_arm(tmp_path, finished_run):
    workspace = Workspace(tmp_path)
    beams = [
        finished_run(workspace.run_folder(f"20261022-12000{n}_run_to_arm"), n, TO_ARM).folder
        for n in range(3)
    ]
    scans = [
        finished_run(workspace.run_folder(f"20261022-13000{n}_scan"), 10 + n, RunType.SCAN).folder
        for n in range(2)
    ]
    assert workspace.clean_runs(keep=0) == scans[::-1]
    assert sorted(workspace.runs_folder.iterdir()) == beams


def test_clean_of_a_type_removes_only_the_older_runs_of_that_type(tmp_path, finished_run):
    workspace = Workspace(tmp_path)
    beams = [
        finished_run(workspace.run_folder(f"20261022-12000{n}_run_to_arm"), n, TO_ARM).folder
        for n in range(3)
    ]
    scans = [
        finished_run(workspace.run_folder(f"20261022-13000{n}_scan"), 10 + n, RunType.SCAN).folder
        for n in range(3)
    ]
    assert workspace.clean_runs(keep=1, run_type=TO_ARM) == beams[1::-1]
    assert sorted(workspace.runs_folder.iterdir()) == [beams[2], *scans]
    assert workspace.clean_runs(keep=2, run_type=RunType.SCAN) == scans[:1]
    assert workspace.clean_runs(keep=5, run_type=RunType.RUN) == []
    assert sorted(workspace.runs_folder.iterdir()) == [beams[2], *scans[1:]]


def test_each_instrument_has_a_workspace_of_its_own(tmp_path, monkeypatch):
    workspace = Workspace(tmp_path)
    trex = workspace.for_instrument("TRex")
    assert trex == Workspace(tmp_path / "TRex")
    assert trex.run_folder("a") == tmp_path / "TRex" / "runs" / "a"
    assert trex.build_folder("trex_la2ni7") == tmp_path / "TRex" / "builds" / "trex_la2ni7"
    monkeypatch.setenv("MCDGS_WORKSPACE", str(tmp_path))
    assert Workspace.find(instrument="CSPEC") == Workspace(tmp_path / "CSPEC")
    assert Workspace.find(tmp_path / "w", instrument="LET").root == tmp_path / "w" / "LET"


@pytest.mark.parametrize("workfolder", ["..", "a/b", "/home", ""])
def test_the_workspace_of_an_instrument_is_a_folder_of_the_workspace(tmp_path, workfolder):
    with pytest.raises(ValueError, match="one folder name"):
        Workspace(tmp_path).for_instrument(workfolder)


def test_one_program_at_a_time_holds_a_workspace(tmp_path, capsys):
    workspace = Workspace(tmp_path / "TRex")
    order = []

    def hold():
        with workspace.lock():
            order.append("second")

    with workspace.lock():
        with pytest.raises(BlockingIOError), workspace.lock(wait=False):
            pass
        with Workspace(tmp_path / "LET").lock(wait=False):  # another instrument is free
            pass
        second = threading.Thread(target=hold)
        second.start()
        second.join(0.2)
        order.append("first")
    second.join(5)
    assert order == ["first", "second"]
    assert "Waiting for another run" in capsys.readouterr().out


def test_an_earlier_run_is_left_over_only_once_the_new_one_is_in_its_place(tmp_path):
    workspace = Workspace(tmp_path)
    assert workspace.leftover_folders() == []
    for name in ("_replaced_a", "a", "_replaced_only_copy", "_unfinished_b", "c"):
        workspace.run_folder(name).mkdir(parents=True)
    assert [path.name for path in workspace.leftover_folders()] == ["_replaced_a", "_unfinished_b"]
