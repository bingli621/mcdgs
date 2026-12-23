from pathlib import Path

import matplotlib.pyplot as plt

from mcdgs.diagnostics.cli import (
    markdown_table,
    output_folder,
    parse_args,
    parse_out,
    run_page,
    save_figure,
    save_text,
)


def test_simulate_is_read_from_the_command_line_and_off_without_it():
    assert parse_args(None, ["--simulate", "--out", "a"]) == (Path("a"), True)
    assert parse_args(None, []) == (None, False)
    assert parse_out(None, ["--simulate"]) is None  # every module takes it


def test_a_page_runs_mcstas_only_with_simulate():
    def analyze(out):
        return ["analyze", out]

    def main(out):
        return ["main", out]

    assert run_page(None, analyze, main, []) == ["analyze", None]
    assert run_page(None, analyze, main, ["--simulate", "--out", "a"]) == ["main", Path("a")]


def test_without_out_the_folder_is_in_the_results_of_the_instrument(tmp_path, monkeypatch):
    monkeypatch.setenv("MCDGS_WORKSPACE", str(tmp_path))
    folder = output_folder(None, "trex_choppers", "TRex")
    assert folder == tmp_path / "TRex" / "results" / "trex_choppers"
    assert folder.is_dir()  # created with its parents


def test_out_is_created_with_its_parents(tmp_path, monkeypatch):
    monkeypatch.setenv("MCDGS_WORKSPACE", str(tmp_path / "workspace"))
    out = tmp_path / "a" / "b"
    assert output_folder(out, "trex_choppers", "TRex") == out
    assert out.is_dir()
    assert not (tmp_path / "workspace").exists()  # the workspace is left alone


def test_a_saved_figure_is_closed_and_its_path_printed(tmp_path, capsys):
    fig, _ = plt.subplots()
    path = save_figure(fig, tmp_path / "figure.png", dpi=50)
    assert path.is_file()
    assert not plt.fignum_exists(fig.number)
    assert capsys.readouterr().out == f"Saved {path}\n"


def test_a_saved_text_has_its_path_printed(tmp_path, capsys):
    path = save_text("a table\n", tmp_path / "table.txt")
    assert path.read_text() == "a table\n"
    assert capsys.readouterr().out == f"Saved {path}\n"


def test_a_markdown_table_has_minus_signs_and_empty_cells():
    table = markdown_table(["Name", "Gap"], [["a", "-1.5 ms"], ["b", ""]])
    assert table.splitlines() == [
        "| Name | Gap |",
        "| ---- | --- |",
        "| a | \u22121.5 ms |",
        "| b | |",
    ]
