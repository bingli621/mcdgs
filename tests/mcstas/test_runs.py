import json
from dataclasses import replace
from datetime import datetime, timedelta, timezone

import numpy as np
import pytest

from mcdgs.mcstas import Run, RunType, monitor_file, recorded_instr_params
from mcdgs.mcstas.runs import upgrade_record

TO_ARM, FROM_ARM = RunType.RUN_TO_ARM, RunType.SCAN_FROM_ARM

STARTED = datetime(2026, 11, 14, 10, 15, tzinfo=timezone(timedelta(hours=1)))


def _scan(folder):
    return Run(
        folder=folder,
        instrument="trex_la2ni7_scan",
        run_type=RunType.SCAN_FROM_ARM,
        started=STARTED,
        instr_params={"lambda0": 2.5, "bender_in": 1, "beam": "beam.mcpl"},
        finished=STARTED + timedelta(minutes=90),
        seed=1,
        variable="omega",
        values=[0.0, 1.0, 2.0],
        beam_run="trex_to_sample",
        arm="sample_pos",
    )


def test_a_run_type_is_the_name_of_the_method_that_made_the_run():
    assert [run_type.value for run_type in RunType] == [
        "run",
        "diagnose",
        "analysis",
        "scan",
        "run_to_arm",
        "run_from_arm",
        "scan_from_arm",
    ]


def test_a_saved_run_is_read_back_as_it_was(tmp_path):
    scan = _scan(tmp_path)
    assert scan.save() == tmp_path / "run.json"
    assert Run.load(tmp_path) == scan
    assert Run.load(str(tmp_path)) == scan


def test_a_scan_recorded_before_its_unit_was_has_none(tmp_path):
    _scan(tmp_path).save()
    record = json.loads((tmp_path / "run.json").read_text())
    del record["variable_unit"]
    (tmp_path / "run.json").write_text(json.dumps(record))
    assert Run.load(tmp_path).variable_unit is None


def test_a_run_without_the_optional_values_is_read_back_as_it_was(tmp_path):
    run = Run(tmp_path, "TRex", RunType.RUN, STARTED, {"omega": 5.0}, ncount=1e7)
    run.save()
    assert Run.load(tmp_path) == run


def test_the_duration_is_from_the_start_to_the_finish(tmp_path):
    assert _scan(tmp_path).duration == timedelta(minutes=90)
    assert Run(tmp_path, "TRex", RunType.RUN, STARTED, {}).duration is None  # not finished


def test_finish_saves_the_run_with_the_time_now_and_leaves_the_run_as_it_was(tmp_path):
    run = Run(tmp_path, "TRex", RunType.RUN, datetime.now().astimezone(), {"omega": 5.0})
    finished = run.finish()
    assert run.finished is None and not run.duration
    assert finished.finished.tzinfo is not None and finished.duration >= timedelta(0)
    assert Run.load(tmp_path) == finished


def test_a_record_from_before_the_finish_was_recorded_is_read_without_it(tmp_path):
    _scan(tmp_path).save()
    record = json.loads((tmp_path / "run.json").read_text())
    del record["finished"]
    (tmp_path / "run.json").write_text(json.dumps(record))
    old = Run.load(tmp_path)
    assert old.finished is None and old.duration is None
    assert old.started == STARTED


def test_the_folder_is_not_in_the_record_so_a_run_can_be_moved(tmp_path):
    old = tmp_path / "old"
    old.mkdir()
    _scan(old).save()
    assert "folder" not in json.loads((old / "run.json").read_text())
    new = old.rename(tmp_path / "new")
    moved = Run.load(new)
    assert moved.folder == new and moved.name == "new"
    assert moved.data_file == new / "mccode.h5"


def test_only_a_run_to_an_arm_has_a_beam_file(tmp_path):
    to_sample = Run(tmp_path, "TRex", RunType.RUN_TO_ARM, STARTED, {}, ncount=1e8)
    assert to_sample.beam_file == tmp_path / "beam.mcpl.gz"
    assert _scan(tmp_path).beam_file is None


def test_a_folder_without_a_record_is_not_a_run(tmp_path):
    with pytest.raises(FileNotFoundError):
        Run.load(tmp_path)


def test_a_run_from_an_arm_is_normalized_by_the_run_its_beam_is_from(tmp_path, finished_run):
    beam = finished_run(tmp_path / "beam", 1, TO_ARM)
    finished_run(tmp_path / "newer_beam", 2, TO_ARM)  # not the one it started from
    scan = finished_run(tmp_path / "scan", 3, FROM_ARM, beam_run="beam")
    assert monitor_file(scan) == beam.folder / "mccode.h5"
    assert monitor_file(beam) == beam.folder / "mccode.h5"  # its own monitor


def test_a_run_from_an_arm_without_its_beam_run_raises(tmp_path, finished_run):
    with pytest.raises(FileNotFoundError, match="no record of the run to the arm"):
        monitor_file(finished_run(tmp_path / "unknown", 1, FROM_ARM))
    with pytest.raises(FileNotFoundError):
        monitor_file(finished_run(tmp_path / "removed", 2, FROM_ARM, beam_run="gone"))


def test_a_numpy_number_is_recorded_as_a_float():
    recorded = recorded_instr_params([], {"omega": np.float64(2.5), "n": np.int64(3)})
    assert recorded == {"omega": 2.5, "n": 3.0}
    assert all(type(value) is float for value in recorded.values())  # JSON takes them


def _legacy(folder, run_type, **fields):
    """A record as a split run saved it before it could be cut at any arm: no arm."""
    run = Run(folder, "TRex", RunType.RUN, STARTED, {"omega": 5.0}, **fields)
    run.save()
    record = json.loads((folder / "run.json").read_text())
    del record["arm"]
    record["run_type"] = run_type
    (folder / "run.json").write_text(json.dumps(record, indent=2) + "\n")
    return run


def test_a_legacy_record_cannot_be_read_and_says_how_to_upgrade_it(tmp_path):
    _legacy(tmp_path, "run_to_sample", ncount=1e9)
    with pytest.raises(ValueError, match="legacy run_to_sample record; upgrade it"):
        Run.load(tmp_path)


@pytest.mark.parametrize(
    ("legacy", "run_type"),
    [
        ("run_to_sample", RunType.RUN_TO_ARM),
        ("run_from_sample", RunType.RUN_FROM_ARM),
        ("scan_from_sample", RunType.SCAN_FROM_ARM),
    ],
)
def test_a_legacy_record_becomes_a_split_run_at_sample_pos(tmp_path, legacy, run_type):
    run = _legacy(tmp_path, legacy, beam_run="beam", seed=3)
    assert upgrade_record(tmp_path)
    assert Run.load(tmp_path) == replace(run, run_type=run_type, arm="sample_pos")
    assert not upgrade_record(tmp_path)  # once only


def test_a_dry_run_leaves_a_legacy_record_as_it_is(tmp_path):
    _legacy(tmp_path, "run_to_sample", ncount=1e9)
    before = (tmp_path / "run.json").read_text()
    assert upgrade_record(tmp_path, dry_run=True)
    assert (tmp_path / "run.json").read_text() == before


def test_a_record_of_another_run_is_not_upgraded(tmp_path):
    Run(tmp_path, "TRex", RunType.SCAN, STARTED, {}).save()
    before = (tmp_path / "run.json").read_text()
    assert not upgrade_record(tmp_path)
    assert (tmp_path / "run.json").read_text() == before
