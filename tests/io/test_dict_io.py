import pytest

from mcdgs.instruments import TRex
from mcdgs.io.dict_io import to_dict


def test_the_dict_names_the_class_then_holds_the_params_and_the_instr_params():
    trex = TRex()
    data = to_dict(trex)
    assert list(data)[:5] == ["instrument", "name", "params", "instr_params", "origin"]
    assert (data["instrument"], data["name"]) == ("TRex", "TRex")
    assert data["params"]["lambda0"] == {"value": 2.0, "unit": "Å", "comment": "central wavelength"}
    assert {name: entry["value"] for name, entry in data["instr_params"].items()} == {
        p.name: p.value for p in trex.instr_params
    }


def test_a_section_is_the_component_then_where_it_sits():
    trex = TRex()
    section = to_dict(trex)["bender"]
    assert next(iter(section)) == "component" and section["component"] == "Pol_bender"
    assert list(section)[-4:] == ["at", "rotated", "relative", "position"]
    assert section["when"] == "bender_in==1"
    assert "name" not in section and "group" not in section  # the key; unset
    assert section["position"] == trex.positions()["bender"]


def test_a_component_named_like_a_key_of_the_file_is_refused():
    trex = TRex()
    trex.instrument = trex.origin
    with pytest.raises(ValueError, match="instrument: reserved name in a file"):
        to_dict(trex)
