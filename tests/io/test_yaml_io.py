from dataclasses import dataclass
from typing import Annotated

import pytest
import yaml

from mcdgs.core import CtrlParams, Instrument, Param, ParamDict
from mcdgs.core.components import Arm, Progress_bar, Slit
from mcdgs.instruments import TRex
from mcdgs.instruments.trex.model import TRexCtrlParams
from mcdgs.io import save
from mcdgs.io.dict_io import to_dict
from mcdgs.samples import la2ni7


def _read(path):
    return yaml.safe_load(path.read_text(encoding="utf-8"))


def test_the_file_holds_the_dict_of_the_instrument_in_its_order(tmp_path):
    trex = TRex(TRexCtrlParams(), sample=la2ni7(mosaic=60))
    trex.update_ctrl_params(lambda0=4.0, bender_in=True, mode="RR")
    save(trex, tmp_path / "trex.yaml")
    data = _read(tmp_path / "trex.yaml")
    assert data == to_dict(trex)
    assert list(data) == list(to_dict(trex))


def test_a_masked_source_is_saved_with_its_chopper_train(tmp_path):
    ctrl_params = TRexCtrlParams(source_masked=True)
    trex = TRex(ctrl_params=ctrl_params)
    save(trex, tmp_path / "trex.yaml")
    section = _read(tmp_path / "trex.yaml")["source"]
    assert section["component"] == "Polygon_ESS_butterfly"
    assert section["choppers"] == trex.source.choppers


def test_an_instrument_that_cannot_be_saved_leaves_the_file_as_it_was(tmp_path):
    path = tmp_path / "trex.yaml"
    path.write_text("kept")
    trex = TRex(TRexCtrlParams())
    trex.instrument = Arm()
    with pytest.raises(ValueError, match="reserved name in a file"):
        save(trex, path)
    assert path.read_text() == "kept"


@dataclass(frozen=True)
class _TinyCtrlParams(CtrlParams):
    gap: Annotated[float, "m", "slit opening"] = 0.01


class _Tiny(Instrument):
    """Another instrument: io/ works with it unchanged."""

    name = "tiny"

    def create_components(self, ctrl_params, sample=None):
        return {
            "origin": Progress_bar(at=[0, 0, 0]),
            "slit": Slit(
                xmin="-gap / 2",
                xmax="gap / 2",
                ymin=-0.01,
                ymax=0.01,
                at=[0, 0, 1.0],
                relative="origin",
            ),
        }

    def create_instr_params(self, ctrl_params):
        return ParamDict(gap=Param(ctrl_params.gap, "m", "slit opening"))


def test_another_instrument_goes_through_the_same_io(tmp_path):
    ctrl_params = _TinyCtrlParams(gap=0.05)
    tiny = _Tiny(ctrl_params)
    save(tiny, tmp_path / "tiny.yaml")
    data = _read(tmp_path / "tiny.yaml")
    assert data == to_dict(tiny)
    assert (data["instrument"], data["name"]) == ("_Tiny", "tiny")
