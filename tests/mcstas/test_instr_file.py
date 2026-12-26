import pytest

from mcdgs.diagnostics.let.source import LETSource, LETSourceCtrlParams
from mcdgs.instruments.cspec.model import CSPEC
from mcdgs.instruments.cspec.model import CtrlParams as CSPECCtrlParams
from mcdgs.instruments.let.model import LET
from mcdgs.instruments.let.model import CtrlParams as LETCtrlParams
from mcdgs.instruments.trex.model import CtrlParams as TRexCtrlParams
from mcdgs.instruments.trex.model import TRex
from mcdgs.mcstas import build_mcstas
from mcdgs.mcstas.instr_file import BORDER, CREDIT, replace_header


def _written(instrument, tmp_path):
    inst = build_mcstas(instrument, input_path=tmp_path)
    inst.write_full_instrument()
    return (tmp_path / f"{inst.name}.instr").read_text()


def _header(text):
    return text[: text.index(f"\n{BORDER}/\n")]


def test_the_credit_of_mcstas_and_mcstasscript_is_kept_word_for_word(tmp_path):
    text = _written(CSPEC(CSPECCtrlParams()), tmp_path)
    assert text.startswith(f"/{BORDER}\n" + "\n".join(CREDIT) + "\n* Instrument: CSPEC\n")
    assert "* This file was written by McStasScript, which is a \n" in text
    assert "* Mads Bertelsen in 2019 while employed at the \n" in text


@pytest.mark.parametrize(
    ("instrument", "facility"),
    [
        (CSPEC(CSPECCtrlParams()), "ESS"),
        (TRex(TRexCtrlParams()), "ESS"),
        (LET(LETCtrlParams()), "ISIS"),
        (LETSource(LETSourceCtrlParams()), "ISIS"),
    ],
)
def test_the_site_is_the_facility_of_the_instrument(tmp_path, instrument, facility):
    header = _header(_written(instrument, tmp_path))
    assert f"* Origin: ESS DMSC\n* %INSTRUMENT_SITE: {facility}\n" in header


def test_every_parameter_has_its_unit_and_comment(tmp_path):
    cspec = CSPEC(CSPECCtrlParams())
    header = _header(_written(cspec, tmp_path))
    params = header[header.index("* %Parameters\n") : header.index("* %Link\n")]
    lines = [f"* {name}: [{p.unit}] {p.comment}" for name, p in cspec.instr_params.items()]
    assert params.splitlines()[1:-1] == lines
    assert "* omega: [deg] rotation of the goniometer about +Y" in lines


def test_the_rest_of_the_file_is_mcstasscripts(tmp_path):
    inst = build_mcstas(CSPEC(CSPECCtrlParams()), input_path=tmp_path)
    super(type(inst), inst).write_full_instrument()  # McStasScript's own
    original = (tmp_path / "CSPEC.instr").read_text()
    inst.write_full_instrument()
    written = (tmp_path / "CSPEC.instr").read_text()
    end = f"\n{BORDER}/\n"
    assert written.split(end, 1)[1] == original.split(end, 1)[1]


def test_the_tests_are_as_mcstasscript_writes_them(tmp_path):
    inst = build_mcstas(TRex(TRexCtrlParams()), input_path=tmp_path)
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
