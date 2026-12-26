from dataclasses import dataclass

import pytest

from mcdgs.core import BaseCtrlParams, Instrument, Param, ParamDict, param
from mcdgs.core.components import Arm, Guide_gravity, NXdisk_chopper, Progress_bar


@dataclass(frozen=True)
class ToyCtrlParams(BaseCtrlParams):
    omega: float = param(0.0, "deg", "sample rotation")
    ei: float = param(25.0, "meV", "incident energy")


class Toy(Instrument):
    name = "toy"

    def __init__(self, ctrl_params: ToyCtrlParams) -> None:
        super().__init__(ctrl_params)
        self.progress = Progress_bar()
        self.origin = Arm()
        self.sample = Arm(at=[0, 0, 1], rotated=[0, "omega", 0], relative="origin")
        self.detector = Arm(at=[0, 0, 2], relative="sample")

    @property
    def instr_params(self) -> ParamDict:
        omega = Param("omega", self.ctrl_params.omega, "deg", "sample rotation")
        return ParamDict([omega])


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
    assert list(toy.components) == ["progress", "origin", "sample", "detector"]
    assert toy.sample.name == "sample"


def test_the_choppers_are_the_disk_choppers_in_beam_order():
    toy = Toy(ToyCtrlParams())
    toy.first = NXdisk_chopper()
    toy.second = NXdisk_chopper()
    assert toy.choppers == {"first": toy.first, "second": toy.second}
    assert toy.choppers["first"] is toy.first


def test_the_upstream_guide_of_a_component_is_the_last_guide_before_it():
    toy = Toy(ToyCtrlParams())
    toy.unguided = NXdisk_chopper()
    toy.guide_1 = Guide_gravity(w1=0.03, h1=0.1, l=1)
    toy.guide_2 = Guide_gravity(w1=0.03, h1=0.1, l=1)
    toy.arm = Arm()
    toy.first = NXdisk_chopper()
    toy.second = NXdisk_chopper()
    assert toy.get_upstream_guide_of("unguided") is None
    assert toy.get_upstream_guide_of("guide_2") is toy.guide_1  # not itself
    assert toy.get_upstream_guide_of("first") is toy.guide_2
    assert toy.get_upstream_guide_of("second") is toy.guide_2
    with pytest.raises(ValueError, match="no component 'missing'"):
        toy.get_upstream_guide_of("missing")


def test_get_components_gives_those_between_two_in_beam_order():
    toy = Toy(ToyCtrlParams())
    assert toy.get_components() == toy.components
    assert list(toy.get_components(after="origin")) == ["sample", "detector"]
    assert list(toy.get_components(before="sample")) == ["progress", "origin"]
    assert toy.get_components(after="origin", before="detector") == {"sample": toy.sample}
    assert toy.get_components(after="detector", before="origin") == {}
    for wrong in ({"after": "missing"}, {"before": "missing"}):
        with pytest.raises(ValueError, match="missing"):
            toy.get_components(**wrong)


def test_components_are_appended_at_the_end_and_inserted_after_another():
    toy = Toy(ToyCtrlParams())
    toy.append_components({"last_1": Arm(), "last_2": Arm()})
    toy.insert_components_after("origin", {"slit_1": Arm(), "slit_2": Arm()})
    assert list(toy.components) == (
        ["progress", "origin", "slit_1", "slit_2", "sample", "detector", "last_1", "last_2"]
    )
    assert toy.slit_1.name == "slit_1"


def test_appending_or_inserting_a_component_already_there_changes_nothing():
    toy = Toy(ToyCtrlParams())
    components = {"slit": Arm(), "sample": Arm()}
    with pytest.raises(ValueError, match="already has .*sample"):
        toy.append_components(components)
    with pytest.raises(ValueError, match="already has .*sample"):
        toy.insert_components_after("origin", components)
    with pytest.raises(ValueError, match="no component 'missing'"):
        toy.insert_components_after("missing", {"slit": Arm()})
    assert toy == Toy(ToyCtrlParams())
    assert list(toy.components) == ["progress", "origin", "sample", "detector"]


def test_removing_what_is_not_a_component_removes_none():
    toy = Toy(ToyCtrlParams())
    for wrong in ("missing", "name", "get_positions"):
        with pytest.raises(ValueError, match=wrong):
            toy.remove_components("sample", wrong)
    assert toy == Toy(ToyCtrlParams())
    toy.remove_components("origin", "detector")
    assert list(toy.components) == ["progress", "sample"]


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
    assert toy.get_position_of("detector") == [2.0, 0.0, 1.0]  # the sample's z is the lab's x
    assert toy.get_positions()["detector"] == [2.0, 0.0, 1.0]
    with pytest.raises(ValueError, match="no component 'missing'"):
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


def test_the_summary_shows_params_instr_params_and_components():
    text = repr(Toy(ToyCtrlParams()))
    assert text.startswith("Toy 'toy'")
    assert "incident energy" in text
    assert "Instrument parameters (McStas):" in text
    assert "[0, omega, 0]" in text  # the sample's rotation, as given


def test_the_parameters_and_the_components_each_print_as_a_table_of_the_summary():
    toy = Toy(ToyCtrlParams(omega=30.0))
    ctrl_params, instr_params, components = map(
        str, (toy.ctrl_params, toy.instr_params, toy.components)
    )
    assert "incident energy" in ctrl_params
    assert instr_params.splitlines()[2].split(maxsplit=3) == [
        "omega",
        "30",
        "deg",
        "sample rotation",
    ]
    assert len(components.splitlines()) == 2 + len(toy.components)
    for table in (ctrl_params, instr_params, components):
        assert table in repr(toy)
    assert "progress" not in str(toy.get_components(after="progress"))


def test_the_instr_params_are_by_name():
    assert Toy(ToyCtrlParams(omega=30.0)).instr_params["omega"].value == 30.0


def test_running_conditions_are_the_name_and_the_ctrl_params_with_their_units():
    toy = Toy(ToyCtrlParams(omega=1 / 3))
    assert toy.running_conditions() == "toy · omega = 0.333333 deg · ei = 25 meV"
    assert toy.running_conditions("omega") == "toy · ei = 25 meV"
    toy.update_ctrl_params(ei=None)
    assert toy.running_conditions() == "toy · omega = 0.333333 deg · ei = None"


def test_the_numbers_of_the_instr_params_leave_out_strings():
    class Named(Toy):
        @property
        def instr_params(self) -> ParamDict:
            label = Param("label", "a", "", "a string")
            return ParamDict([*super().instr_params.values(), label])

    ctrl_params = ToyCtrlParams(omega=5)
    assert Named(ctrl_params=ctrl_params).instr_params.numbers() == {"omega": 5}
