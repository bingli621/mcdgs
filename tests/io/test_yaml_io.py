from dataclasses import dataclass
from typing import Annotated

import pytest
import yaml

from mcdgs.core import BaseCtrlParams, Instrument, Param, ParamDict
from mcdgs.core.components import Progress_bar, Slit
from mcdgs.instruments import TRex
from mcdgs.instruments.trex.model import CtrlParams
from mcdgs.io import save
from mcdgs.io.dict_io import to_dict
from mcdgs.samples import la2ni7


def _read(path):
    return yaml.safe_load(path.read_text(encoding="utf-8"))


def test_the_file_holds_the_dict_of_the_instrument_in_its_order(tmp_path):
    trex = TRex(CtrlParams(), sample=la2ni7(mosaic=60))
    trex.update_ctrl_params(lambda0=4.0, bender_in=True, mode="RR")
    save(trex, tmp_path / "trex.yaml")
    data = _read(tmp_path / "trex.yaml")
    assert data == to_dict(trex)
    assert list(data) == list(to_dict(trex))


def test_a_masked_source_is_saved_with_its_chopper_train(tmp_path):
    ctrl_params = CtrlParams(source_masked=True)
    trex = TRex(ctrl_params=ctrl_params)
    save(trex, tmp_path / "trex.yaml")
    section = _read(tmp_path / "trex.yaml")["source"]
    assert section["component"] == "Polygon_ESS_butterfly"
    assert section["choppers"] == trex.source.choppers


def test_an_entry_is_written_on_one_line_however_long(tmp_path):
    save(TRex(CtrlParams()), tmp_path / "trex.yaml")
    text = (tmp_path / "trex.yaml").read_text(encoding="utf-8")
    assert "  t0_offset: {value: 0.0017, unit: s, comment: time added to choppers" in text
    assert "unit: Å" in text  # not escaped
    assert "  at: [0, 0, 0]\n" in text
    assert not any(line.startswith("      ") for line in text.splitlines())  # never wrapped


def test_an_instrument_that_cannot_be_saved_leaves_the_file_as_it_was(tmp_path):
    path = tmp_path / "trex.yaml"
    path.write_text("kept")
    trex = TRex(CtrlParams())
    trex.instrument = trex.origin
    with pytest.raises(ValueError, match="reserved name in a file"):
        save(trex, path)
    assert path.read_text() == "kept"


@dataclass(frozen=True)
class _TinyCtrlParams(BaseCtrlParams):
    gap: Annotated[float, "m", "slit opening"] = 0.01


class _Tiny(Instrument):
    """Another instrument: io/ works with it unchanged."""

    name = "tiny"

    def __init__(self, ctrl_params):
        super().__init__(ctrl_params)
        self.origin = Progress_bar(at=[0, 0, 0])
        self.slit = Slit(xwidth="gap", yheight=0.02, at=[0, 0, 1.0], relative="origin")

    @property
    def instr_params(self):
        return ParamDict(gap=Param(self.ctrl_params.gap, "m", "slit opening"))


def test_another_instrument_goes_through_the_same_io(tmp_path):
    ctrl_params = _TinyCtrlParams(gap=0.05)
    tiny = _Tiny(ctrl_params)
    save(tiny, tmp_path / "tiny.yaml")
    data = _read(tmp_path / "tiny.yaml")
    assert data == to_dict(tiny)
    assert (data["instrument"], data["name"]) == ("_Tiny", "tiny")
