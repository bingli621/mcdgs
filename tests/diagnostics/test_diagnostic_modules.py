import ast
import importlib
import inspect
import pkgutil
from pathlib import Path

import pytest

import mcdgs.diagnostics.cspec as cspec_diagnostics
import mcdgs.diagnostics.let as let_diagnostics
import mcdgs.diagnostics.trex as trex_diagnostics
from mcdgs.core import Instrument
from mcdgs.diagnostics import docs

SHARED = {  # used by the diagnostics, not one itself
    "mcdgs.diagnostics.trex.sample_runs",
    "mcdgs.diagnostics.trex.elastic_resolution",
    "mcdgs.diagnostics.trex.elastic_resolution_model",
    "mcdgs.diagnostics.trex.elastic_resolution_modes",
    "mcdgs.diagnostics.trex.powder_magnon",
    "mcdgs.diagnostics.trex.solid_angles",
    "mcdgs.diagnostics.trex.source_region",
    "mcdgs.diagnostics.trex.to_sample_monitor",
    "mcdgs.diagnostics.cspec.elastic_resolution",
    "mcdgs.diagnostics.cspec.magnon",
    "mcdgs.diagnostics.cspec.sample_runs",
    "mcdgs.diagnostics.let.sample_runs",
}
# diagnostics that reduce the runs of others, with no instrument of their own
ANALYSES = {"mcdgs.diagnostics.trex.elastic_resolution_wavelengths"}
MODULES = sorted(
    name
    for package in (trex_diagnostics, cspec_diagnostics, let_diagnostics)
    for info in pkgutil.iter_modules(package.__path__)
    if not info.ispkg and (name := f"{package.__name__}.{info.name}") not in SHARED
)
# the only imports of a page: those that reduce the runs another page made
READS_THE_RUNS_OF = {
    ("mcdgs.diagnostics.let.diffraction_scan", "mcdgs.diagnostics.let.diffraction"),
    *(
        (
            "mcdgs.diagnostics.trex.elastic_resolution_wavelengths",
            f"mcdgs.diagnostics.trex.elastic_resolution_incoherent_{wavelength}",
        )
        for wavelength in ("short", "middle", "long")
    ),
}
ROOT = Path(__file__).parents[2]  # docs.DOCS is relative to it


def test_the_pages_run_every_diagnostic_and_nothing_else():
    run = [command[2] for command in docs.commands(list(docs.INSTRUMENTS))]
    assert len(run) == len(set(run))  # each once
    assert sorted(run) == MODULES


def test_no_module_imports_a_page_but_to_read_its_runs():
    """What two pages share is in a module of its own."""
    imported = set()
    for path in (ROOT / "src/mcdgs").rglob("*.py"):
        name = ".".join(path.relative_to(ROOT / "src").with_suffix("").parts)
        for node in ast.walk(ast.parse(path.read_text())):
            if isinstance(node, ast.ImportFrom) and node.module:
                targets = {node.module, *(f"{node.module}.{alias.name}" for alias in node.names)}
                imported |= {(name, target) for target in targets if target in MODULES}
    assert imported == READS_THE_RUNS_OF


@pytest.mark.parametrize("instrument", list(docs.INSTRUMENTS))
def test_each_page_has_a_folder_of_its_own_in_the_docs(instrument):
    folders = [folder for _, folder in docs.INSTRUMENTS[instrument].PAGES]
    assert len(folders) == len(set(folders))
    for folder in folders:
        assert (ROOT / docs.DOCS / instrument / "figures" / folder).is_dir()


def test_every_file_of_the_figures_is_shown_on_a_page():
    pages = docs.pages_text(ROOT / "docs")
    files = [file for file in (ROOT / docs.DOCS).glob("*/figures/*/*") if file.name != ".DS_Store"]
    assert files
    assert [f for f in files if not docs.is_shown(f.name, f.parent.name, pages)] == []


def test_docs_copies_only_the_files_a_page_shows(tmp_path):
    files = [tmp_path / name for name in ("shown.png", "other.png")]
    for file in files:
        file.write_text(file.name)
    target = tmp_path / "figures" / "source"
    copies = docs.copy_shown(files, target, "![The source](figures/source/shown.png)")
    assert copies == [target / "shown.png"] == list(target.iterdir())


def test_docs_runs_the_pages_of_the_instruments_named_in_their_order(monkeypatch):
    run = []
    monkeypatch.setattr(
        docs.subprocess,
        "run",
        lambda command, check: run.append(command) or docs.subprocess.CompletedProcess(command, 0),
    )
    assert docs.main(["cspec"]) == 0
    assert [command[2] for command in run] == [
        f"mcdgs.diagnostics.cspec.{module}" for module, _ in cspec_diagnostics.PAGES
    ]
    assert run[0][1:] == [
        "-m",
        "mcdgs.diagnostics.cspec.overview",
        "--out",
        str(docs.results_folder("cspec", "overview")),
    ]


@pytest.mark.parametrize("name", MODULES)
def test_every_page_takes_simulate(name):
    """With --simulate, the pages that only reduce run their main, McStas included."""
    source = inspect.getsource(importlib.import_module(name))
    main_block = source[source.index('if __name__ == "__main__":') :]
    calls = ("parse_out(__doc__)", "parse_args(__doc__)", "run_page(__doc__, ")
    assert any(call in main_block for call in calls)
    if "analyze(out=" in main_block and name not in ANALYSES:  # it reduces the runs there
        assert "args.simulate" in main_block and "main(out=args.out)" in main_block


def test_docs_stops_at_the_first_page_that_fails(monkeypatch):
    run = []

    def fail_the_second(command, check):
        run.append(command)
        return docs.subprocess.CompletedProcess(command, 3 if len(run) == 2 else 0)

    monkeypatch.setattr(docs.subprocess, "run", fail_the_second)
    assert docs.main(["trex"]) == 3
    assert len(run) == 2


@pytest.mark.parametrize("name", sorted(set(MODULES) - ANALYSES))
def test_each_diagnostic_defines_its_instrument_in_one_function(name):
    module = importlib.import_module(name)
    define_instrument = module.define_instrument
    assert define_instrument.__module__ == module.__name__  # its own, not imported
    instrument = define_instrument()  # every argument has a default
    assert isinstance(instrument, Instrument)
    source = inspect.getsource(module)
    assert source.count("# --8<-- [start:instrument]") == 1
    assert source.count("# --8<-- [end:instrument]") == 1
    start = source.index("# --8<-- [start:instrument]")
    assert (
        start < source.index("def define_instrument(") < source.index("# --8<-- [end:instrument]")
    )
