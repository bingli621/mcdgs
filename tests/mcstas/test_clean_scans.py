import pytest

from mcdgs.mcstas import RunType, Workspace
from mcdgs.mcstas.clean_scans import delete, find_scans, main


@pytest.fixture
def workspace(tmp_path, finished_run):
    """The workspace of T-Rex with a beam, a scan from it, a run and a stopped run."""
    workspace = Workspace(tmp_path / "TRex")
    finished_run(workspace.run_folder("beam"), 1, RunType.RUN_TO_ARM)
    scanned = {"variable": "omega", "values": [1.0]}
    finished_run(workspace.run_folder("omega"), 2, RunType.SCAN_FROM_ARM, **scanned)
    finished_run(workspace.run_folder("run"), 3)
    workspace.run_folder("_unfinished_stopped").mkdir()
    return workspace


def _names(workspace):
    return sorted(path.name for path in workspace.runs_folder.iterdir())


ALL = ["_unfinished_stopped", "beam", "omega", "run"]


@pytest.mark.parametrize("answer", ["", "n", "maybe"])
def test_nothing_is_deleted_unless_the_answer_is_yes(workspace, monkeypatch, capsys, answer):
    monkeypatch.setattr("builtins.input", lambda question: answer)
    main([], root=workspace.root.parent)
    assert _names(workspace) == ALL
    out = capsys.readouterr().out
    assert str(workspace.run_folder("omega")) in out and "Nothing deleted" in out
    assert str(workspace.run_folder("beam")) not in out


def test_yes_deletes_the_scans_and_leftovers_of_the_instruments_named(
    workspace, finished_run, monkeypatch
):
    other = Workspace(workspace.root.parent / "LET")
    finished_run(other.run_folder("omega"), 1, RunType.SCAN, variable="omega", values=[1.0])
    monkeypatch.setattr("builtins.input", lambda question: "y")
    main(["trex"], root=workspace.root.parent)
    assert _names(workspace) == ["beam", "run"]
    assert _names(other) == ["omega"]
    with pytest.raises(SystemExit):
        main(["trx"], root=workspace.root.parent)


def test_a_workspace_where_mcstas_runs_is_skipped(workspace, monkeypatch, capsys):
    monkeypatch.setattr("builtins.input", lambda question: "y")
    with workspace.lock():
        main([], root=workspace.root.parent)
        with pytest.raises(BlockingIOError):
            delete(workspace, find_scans(workspace), [])
    assert _names(workspace) == ALL
    assert "McStas is running there" in capsys.readouterr().out


def test_a_scan_simulated_again_after_the_question_is_kept(workspace, finished_run):
    scans = find_scans(workspace)
    again = workspace.run_folder("omega")
    (again / "run.json").unlink()
    again.rmdir()
    finished_run(again, 9, RunType.SCAN_FROM_ARM, variable="omega", values=[1.0])
    assert delete(workspace, scans, []) == []
    assert _names(workspace) == ALL
