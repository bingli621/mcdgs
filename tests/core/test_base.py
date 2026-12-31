from dataclasses import dataclass
from typing import Annotated

import pytest

from mcdgs.core import CtrlParams, Instrument, Param, ParamDict
from mcdgs.core.components import Arm, NXdisk_chopper, Progress_bar


@dataclass(frozen=True)
class ToyCtrlParams(CtrlParams):
    omega: Annotated[float, "deg", "sample rotation"] = 0.0
    ei: Annotated[float, "meV", "incident energy"] = 25.0


class Toy(Instrument):
    name = "toy"

    def create_components(self, ctrl_params, sample=None):
        return {
            "progress": Progress_bar(),
            "sample_pos": Arm(),
            "sample": Arm(at=[0, 0, 1], rotated=[0, "omega", 0], relative="sample_pos"),
            "detector": Arm(at=[0, 0, 2], relative="sample"),
        }

    def create_instr_params(self, ctrl_params):
        return ParamDict(omega=Param(ctrl_params.omega, "deg", "sample rotation"))


def test_the_params_are_those_given():
    ctrl_params = ToyCtrlParams(omega=5)
    assert Toy(ctrl_params).ctrl_params is ctrl_params
    with pytest.raises(TypeError, match="ctrl_params"):
        Toy()


def test_update_ctrl_params_replaces_the_frozen_ctrl_params():
    toy = Toy(ToyCtrlParams())
    toy.update_ctrl_params(omega=30)
    assert toy.ctrl_params == ToyCtrlParams(omega=30)
    with pytest.raises(TypeError):
        toy.update_ctrl_params(psi=1)


def test_components_are_named_after_their_attribute_in_beam_order():
    toy = Toy(ToyCtrlParams())
    assert list(toy.components) == ["progress", "sample_pos", "sample", "detector"]
    assert toy.sample.name == "sample"


def test_get_components_selects_a_type_in_beam_order():
    toy = Toy(ToyCtrlParams())
    toy.first = NXdisk_chopper()
    toy.second = NXdisk_chopper()
    choppers = toy.get_components(type="NXdisk_chopper")
    assert choppers == {"first": toy.first, "second": toy.second}
    assert choppers["first"] is toy.first
    assert list(toy.get_components(type="NXdisk_chopper", after="first")) == ["second"]
    assert toy.get_components(type="Slit") == {}
    with pytest.raises(ValueError, match="no component type 'NCdisk_chopper'"):
        toy.get_components(type="NCdisk_chopper")


def test_get_components_gives_those_between_two_in_beam_order():
    toy = Toy(ToyCtrlParams())
    assert toy.get_components() == toy.components
    assert list(toy.get_components(after="sample_pos")) == ["sample", "detector"]
    assert list(toy.get_components(before="sample")) == ["progress", "sample_pos"]
    assert toy.get_components(after="sample_pos", before="detector") == {"sample": toy.sample}
    assert toy.get_components(after="detector", before="sample_pos") == {}
    for wrong in ({"after": "missing"}, {"before": "missing"}):
        with pytest.raises(ValueError, match="missing"):
            toy.get_components(**wrong)


def test_a_new_component_goes_at_the_end_or_after_another():
    toy = Toy(ToyCtrlParams())
    toy.last = Arm()
    toy.insert_components_after("sample_pos", {"slit_1": Arm(), "slit_2": Arm()})
    assert list(toy.components) == (
        ["progress", "sample_pos", "slit_1", "slit_2", "sample", "detector", "last"]
    )
    assert toy.slit_1.name == "slit_1"


def test_inserting_a_component_already_there_changes_nothing():
    toy = Toy(ToyCtrlParams())
    components = {"slit": Arm(), "sample": Arm()}
    with pytest.raises(ValueError, match="already has .*sample"):
        toy.append_components(components)
    with pytest.raises(ValueError, match="already has .*sample"):
        toy.insert_components_after("sample_pos", components)
    with pytest.raises(ValueError, match="no component 'missing'"):
        toy.insert_components_after("missing", {"slit": Arm()})
    assert toy == Toy(ToyCtrlParams())
    assert list(toy.components) == ["progress", "sample_pos", "sample", "detector"]


def test_removing_what_is_not_a_component_removes_none():
    toy = Toy(ToyCtrlParams())
    for wrong in ("missing", "name", "get_positions"):
        with pytest.raises(ValueError, match=wrong):
            toy.remove_components("sample", wrong)
    assert toy == Toy(ToyCtrlParams())
    toy.remove_components("sample", "detector")
    assert list(toy.components) == ["progress", "sample_pos"]


def test_a_component_cannot_take_a_reserved_name():
    toy = Toy(ToyCtrlParams())
    with pytest.raises(ValueError, match="get_positions: reserved name"):
        toy.get_positions = Arm()
    with pytest.raises(ValueError, match="_ctrl_params: reserved name"):
        toy._ctrl_params = Arm()


def test_positions_follow_the_instrument_parameters():
    toy = Toy(ToyCtrlParams())
    assert toy.get_position_of("detector") == [0.0, 0.0, 3.0]
    toy.update_ctrl_params(omega=90)
    assert toy.get_position_of("detector") == pytest.approx(
        [2, 0, 1]
    )  # the sample's z is the lab's x
    assert toy.get_positions()["detector"] == pytest.approx([2, 0, 1])
    with pytest.raises(KeyError, match="missing"):
        toy.get_position_of("missing")


def test_equality_compares_name_params_and_components():
    assert Toy(ToyCtrlParams()) == Toy(ToyCtrlParams())
    ctrl_params = ToyCtrlParams(omega=1)
    assert Toy(ToyCtrlParams()) != Toy(ctrl_params=ctrl_params)
    other = Toy(ToyCtrlParams())
    other.detector = Arm(at=[0, 0, 4], relative="sample")
    assert Toy(ToyCtrlParams()) != other
    renamed = Toy(ToyCtrlParams())
    renamed.name = "other"
    assert Toy(ToyCtrlParams()) != renamed


def test_the_numbers_of_the_instr_params_leave_out_strings():
    class Named(Toy):
        def create_instr_params(self, ctrl_params):
            params = super().create_instr_params(ctrl_params)
            return ParamDict(**params, label=Param("a", "", "a string"))

    ctrl_params = ToyCtrlParams(omega=5)
    assert Named(ctrl_params=ctrl_params).instr_params.numbers() == {"omega": 5}
