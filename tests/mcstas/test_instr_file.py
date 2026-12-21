import datetime
from importlib.metadata import version

import pytest

from mcdgs.instruments.cspec.model import CSPEC
from mcdgs.instruments.let.model import LET
from mcdgs.instruments.trex.model import TRex
from mcdgs.mcstas import build_mcstas
from mcdgs.mcstas.instr_file import BORDER, CREDIT, instr_header, replace_header


def _written(instrument, tmp_path):
    inst = build_mcstas(instrument, input_path=tmp_path)
    inst.write_full_instrument()
    return (tmp_path / f"{inst.name}.instr").read_text()


def _header(text):
    return text[: text.index(f"\n{BORDER}/\n")]


def test_the_credit_of_mcstas_and_mcstasscript_is_kept_word_for_word(tmp_path):
    text = _written(CSPEC(), tmp_path)
    assert text.startswith(f"/{BORDER}\n" + "\n".join(CREDIT) + "\n* Instrument: CSPEC\n")
    assert "* This file was written by McStasScript, which is a \n" in text
    assert "* Mads Bertelsen in 2019 while employed at the \n" in text


def test_the_identification_is_mcdgs_with_its_version_and_ess_dmsc(tmp_path):
    header = _header(_written(CSPEC(), tmp_path))
    assert f"* Written by: mcdgs {version('mcdgs')}\n" in header
    assert "* Origin: ESS DMSC\n" in header


@pytest.mark.parametrize(("instrument", "site"), [(CSPEC, "ESS"), (TRex, "ESS"), (LET, "ISIS")])
def test_the_site_is_where_the_instrument_is(tmp_path, instrument, site):
    header = _header(_written(instrument(), tmp_path))
    assert f"* Origin: ESS DMSC\n* %INSTRUMENT_SITE: {site}\n" in header


def test_without_a_site_there_is_no_instrument_site():
    assert "%INSTRUMENT_SITE" not in instr_header("X", "", "", [])


def test_mcstasscript_placeholders_are_gone(tmp_path):
    header = _header(_written(CSPEC(), tmp_path))
    assert "Please write" not in header and "[unit]" not in header


@pytest.mark.parametrize(
    ("instrument", "line"),
    [
        (CSPEC, "* CSPEC, the cold chopper spectrometer at ESS, as built by mcdgs.\n"),
        (TRex, "* TRex, the bispectral chopper spectrometer at ESS, as built by mcdgs.\n"),
        (LET, "* LET, the cold multi-chopper spectrometer at ISIS, as built by mcdgs.\n"),
    ],
)
def test_the_one_line_description_names_the_instrument(tmp_path, instrument, line):
    assert line in _header(_written(instrument(), tmp_path))


def test_every_parameter_has_its_unit_and_comment(tmp_path):
    cspec = CSPEC()
    header = _header(_written(cspec, tmp_path))
    params = header[header.index("* %Parameters\n") : header.index("* %Link\n")]
    lines = [f"* {p.name}: [{p.unit}] {p.comment}" for p in cspec.instr_params]
    assert params.splitlines()[1:-1] == lines
    assert "* omega: [deg] rotation of the goniometer about +Y" in lines


def test_the_link_is_the_repository_of_mcdgs(tmp_path):
    assert "* %Link\n* https://github.com/bingli621/mcdgs\n" in _written(CSPEC(), tmp_path)


def test_the_rest_of_the_file_is_mcstasscripts(tmp_path):
    inst = build_mcstas(CSPEC(), input_path=tmp_path)
    super(type(inst), inst).write_full_instrument()  # McStasScript's own
    original = (tmp_path / "CSPEC.instr").read_text()
    inst.write_full_instrument()
    written = (tmp_path / "CSPEC.instr").read_text()
    end = f"\n{BORDER}/\n"
    assert written.split(end, 1)[1] == original.split(end, 1)[1]


def test_the_date_is_written_as_mcstasscript_writes_it():
    date = datetime.datetime(2026, 12, 10, 17, 16, 37)
    assert "* Date: 17:16:37 on December 10, 2026\n" in instr_header("X", "", "", [], date)


def test_without_a_summary_the_description_is_the_name():
    assert "* X, as built by mcdgs.\n" in instr_header("X", "", "", [])


def test_a_parameter_without_a_unit_has_empty_brackets():
    assert "* focused: [] a switch\n" in instr_header("X", "", "", [("focused", "", "a switch")])


def test_without_tests_the_description_ends_before_the_parameters():
    assert "* \n* %Parameters\n" in instr_header("X", "", "", [])
    assert "%Example" not in instr_header("X", "", "", [])


def test_the_tests_end_the_description(tmp_path):
    inst = build_mcstas(TRex(), input_path=tmp_path)
    inst.add_test("sample_monitor", intensity=1.5e5, included_pars=[])
    inst.add_test("source_monitor", intensity=2e12, parameters={"bender_in": 1})
    inst.write_full_instrument()
    header = _header((tmp_path / "TRex.instr").read_text())
    tests = (
        "* %Example: Detector: sample_monitor_I=150000.0\n"
        "* %Example: bender_in=1 Detector: source_monitor_I=2000000000000.0\n"
        "* \n"
        "* %Parameters\n"
    )
    assert tests in header
    assert header.index("* %Description\n") < header.index(tests)


def test_the_tests_are_as_mcstasscript_writes_them(tmp_path):
    inst = build_mcstas(TRex(), input_path=tmp_path)
    inst.add_test("sample_monitor", intensity=1.5e5, parameters={"omega": 30})
    super(type(inst), inst).write_full_instrument()  # McStasScript's own
    original = [line for line in _header((tmp_path / "TRex.instr").read_text()).splitlines()]
    inst.write_full_instrument()
    written = _header((tmp_path / "TRex.instr").read_text()).splitlines()
    assert [line for line in original if "%Example" in line] == [
        line for line in written if "%Example" in line
    ]


def test_a_file_without_mcstasscripts_header_raises():
    with pytest.raises(ValueError, match="McStasScript's header comment"):
        replace_header("DEFINE INSTRUMENT X ()\n", "header")
