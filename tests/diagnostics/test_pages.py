"""What the same page of every instrument has in common, tested once for all of them."""

import importlib

import matplotlib

matplotlib.use("Agg")

import pytest

from mcdgs.diagnostics import docs
from mcdgs.instruments import CSPEC, LET, TRex
from mcdgs.instruments.cspec.model import CtrlParams as CSPECCtrlParams
from mcdgs.instruments.let.model import CtrlParams as LETCtrlParams
from mcdgs.instruments.trex.model import CtrlParams as TRexCtrlParams

# each instrument with its default parameters
INSTRUMENTS = {
    "trex": (TRex, TRexCtrlParams()),
    "cspec": (CSPEC, CSPECCtrlParams()),
    "let": (LET, LETCtrlParams()),
}
SAMPLE_PAGES = [  # the pages with a sample of their own
    (name, module)
    for name, package in docs.INSTRUMENTS.items()
    for module, _ in package.PAGES
    if module.startswith(("diffraction", "elastic_resolution_incoherent", "powder", "single"))
    or (name, module) == ("let", "elastic_resolution")
]


def _default(name):
    cls, defaults = INSTRUMENTS[name]
    return cls(defaults)


def _page(name, module):
    return importlib.import_module(f"mcdgs.diagnostics.{name}.{module}")


@pytest.mark.parametrize("name", INSTRUMENTS)
def test_the_choppers_page_draws_every_disk_and_the_acceptance_diagram(name, tmp_path):
    paths = _page(name, "choppers").main(out=tmp_path / "figures")
    disks = [f"chopper_{chopper}.svg" for chopper in _default(name).choppers]
    names = [p.name for p in paths]
    assert names[: len(disks) + 1] == [*disks, f"{name}_acceptance.png"]
    assert all(p.parent == tmp_path / "figures" and p.stat().st_size > 0 for p in paths)


@pytest.mark.parametrize("name", INSTRUMENTS)
def test_the_time_distance_page_draws_the_diagram_and_lists_its_parameters(name, tmp_path):
    paths = _page(name, "time_distance").main(out=tmp_path / "figures", neutrons=10_000)
    assert [p.name for p in paths[:2]] == [
        f"{name}_time_distance.png",
        f"{name}_time_distance_params.txt",
    ]
    assert all(p.parent == tmp_path / "figures" and p.stat().st_size > 0 for p in paths)
    table = paths[1].read_text()
    assert "| `neutrons`, per pulse | 10,000 |" in table
    assert all(f"| `{chopper}` | " in table for chopper in _default(name).choppers)


@pytest.mark.parametrize("name", INSTRUMENTS)
def test_the_masked_source_page_ends_at_the_sample_monitor_with_a_build_for_each_source(name):
    define_instrument = _page(name, "masked_source").define_instrument
    plain, masked = define_instrument(), define_instrument(source_masked=True)
    names = list(_default(name).components)
    expected = names[: names.index("sample_monitor") + 1]
    assert list(plain.components) == list(masked.components) == expected
    assert plain.name != masked.name
    # one source, its mask switched by the instrument parameter source_masked
    assert type(plain.source) is type(masked.source)
    assert (plain.ctrl_params.source_masked, masked.ctrl_params.source_masked) == (False, True)


@pytest.mark.parametrize(("name", "main"), [("trex", "TREX_main"), ("cspec", "CSPEC_main")])
def test_the_repository_instr_is_the_model_with_a_test_of_the_sample_monitor(
    name, main, monkeypatch, tmp_path
):
    calls = []

    def fake(instrument, folder, monitor, ncount, parameters):  # instead of running McStas
        calls.append((instrument, folder, monitor, ncount, parameters))
        return folder / f"{instrument.name}.instr"

    overview = _page(name, "overview")
    monkeypatch.setattr(overview, "write_tested_instr", fake)
    assert overview.write_repository_instr(tmp_path) == tmp_path / f"{main}.instr"
    ((instrument, folder, monitor, ncount, parameters),) = calls
    cls, defaults = INSTRUMENTS[name]
    assert isinstance(instrument, cls) and instrument.ctrl_params == defaults
    assert (folder, monitor, ncount) == (tmp_path, "sample_monitor", 1e7)
    assert parameters == {"source_masked": 1}  # the choppers turning, the source masked by them
    assert cls.name != main  # the model keeps its own name


@pytest.mark.parametrize(("name", "module"), SAMPLE_PAGES)
def test_a_page_with_a_sample_has_it_between_the_sample_position_and_the_detector(name, module):
    instrument = _page(name, module).define_instrument()
    names = list(instrument.components)
    detector = {"trex": "banana_detector", "cspec": "detector_panel_0", "let": "banana_detector"}
    # a histogram monitor after sample_pos: mcrun counts the points of a scan by its files
    assert names.index("sample_pos") < names.index("sample_monitor") < names.index("sample")
    assert names.index("sample") < names.index(detector[name])
    assert instrument.sample.at_relative == "sample_pos"
    if module.endswith("_scan") or module.startswith("single_crystal"):
        assert list(instrument.sample.rotated) == [0, "omega", 0]
        assert "omega" in {param.name for param in instrument.instr_params}


def test_each_powder_magnon_page_has_a_table_of_its_own_in_the_inputs_folder():
    pages = [
        _page("cspec", "powder_magnon"),
        _page("let", "powder_magnon"),
        _page("trex", "powder_magnon_short"),
        _page("trex", "powder_magnon_middle"),
    ]
    paths = [page.sqw_path() for page in pages]
    assert all(path.is_absolute() and path.parent.name == "inputs" for path in paths)
    assert len({path.name for path in paths}) == len(paths)
    assert all(
        page.define_instrument().sample.Sqw_coh == str(path) for page, path in zip(pages, paths)
    )
    # but the 3 Å page of T-Rex, which has the table of CSPEC, in the workspace of T-Rex
    long = _page("trex", "powder_magnon_long").sqw_path()
    assert (long.name, long.parents[1].name) == (paths[0].name, "TRex")


@pytest.mark.parametrize(
    ("name", "module"),
    [("cspec", "magnon"), ("let", "powder_magnon"), ("trex", "powder_magnon_short")],
)
def test_the_magnon_of_a_page_runs_from_its_gap_to_its_top(name, module):
    page = _page(name, module)
    # the corner of the zone lies 24 J S above the gap
    assert page.MAGNON_GAP + 24 * page.MAGNON_JS == pytest.approx(page.MAGNON_TOP)
