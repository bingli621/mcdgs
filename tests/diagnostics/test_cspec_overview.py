from mcdgs.diagnostics.cspec import overview
from mcdgs.instruments.cspec.model import CSPEC


def test_the_repository_instr_is_cspec_main_with_a_test_of_the_sample_monitor(
    monkeypatch, tmp_path
):
    calls = []

    def fake(instrument, folder, monitor, ncount, parameters):  # instead of running McStas
        calls.append((instrument, folder, monitor, ncount, parameters))
        return folder / f"{instrument.name}.instr"

    monkeypatch.setattr(overview, "write_tested_instr", fake)
    assert overview.write_repository_instr(tmp_path) == tmp_path / "CSPEC_main.instr"
    ((cspec, folder, monitor, ncount, parameters),) = calls
    assert isinstance(cspec, CSPEC) and cspec.name == "CSPEC_main"
    assert cspec.params == CSPEC().params  # at its defaults
    assert (folder, monitor, ncount) == (tmp_path, "sample_monitor", 1e7)
    assert parameters == {"source_masked": 1}  # the choppers turning, the source masked by them
    assert CSPEC.name == "CSPEC"  # the model keeps its own name
