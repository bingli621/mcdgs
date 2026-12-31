import pytest

from mcdgs.core.components import Arm
from mcdgs.instruments import TRex
from mcdgs.instruments.trex.model import TRexCtrlParams
from mcdgs.io.dict_io import to_dict


def test_the_dict_names_the_class_then_holds_the_params_and_the_instr_params():
    trex = TRex(TRexCtrlParams())
    data = to_dict(trex)
    assert list(data)[:5] == ["instrument", "name", "params", "instr_params", "origin"]
    assert (data["instrument"], data["name"]) == ("TRex", "TRex")
    assert data["params"]["lambda0"] == {"value": 2.0, "unit": "Å", "comment": "central wavelength"}
    assert {name: entry["value"] for name, entry in data["instr_params"].items()} == {
        name: p.value for name, p in trex.instr_params.items()
    }


def test_a_section_is_the_component_then_where_it_sits():
    trex = TRex(TRexCtrlParams())
    section = to_dict(trex)["bender"]
    assert next(iter(section)) == "component" and section["component"] == "Pol_bender"
    assert list(section)[-4:] == ["at", "rotated", "relative", "position"]
    assert section["when"] == "bender_in==1"
    assert "name" not in section and "group" not in section  # the key; unset
    assert not any(key.startswith("_") for key in section)
    assert section["position"] == pytest.approx(trex.get_position_of("bender"))


def test_the_references_are_written_as_read():
    trex = TRex(TRexCtrlParams())
    trex.bender.rotated_relative = "origin"
    section = to_dict(trex)["bender"]
    assert list(section)[-5:] == ["at", "at_relative", "rotated", "rotated_relative", "position"]
    assert (section["at_relative"], section["rotated_relative"]) == ("arm_guide_4", "origin")
    assert "relative" not in section
    assert to_dict(trex)["origin"]["relative"] is None  # the lab frame


def test_a_component_named_like_a_key_of_the_file_is_refused():
    trex = TRex(TRexCtrlParams())
    trex.instrument = Arm()
    with pytest.raises(ValueError, match="instrument: reserved name in a file"):
        to_dict(trex)
