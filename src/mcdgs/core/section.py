"""A section of an instrument: a stretch of its beam, as an instrument of its own.

A :class:`Section` works like any other instrument: it prints, runs and is saved the same way, and
its control parameters can be updated. It gets its components from the instrument it is cut from,
which does not change.
"""

from copy import deepcopy
from dataclasses import replace
from typing import TYPE_CHECKING, Any

from .base import Instrument
from .components import Arm, Component
from .params import ParamDict


class Section(Instrument):
    """The components of an instrument in a stretch of its beam.

    Each is where it is in the whole instrument, and is an attribute of the section too. With
    ``after``, the section starts with an :class:`.Arm`, now placed in the lab frame, at its current
    place, and all the others follow when it is moved. Without the source, a section has no neutrons
    of its own. Its :attr:`instr_params` are those its components use.

    Parameters
    ----------
    instrument:
        The instrument to cut the section from. It stays as it is, and shares no component with the
        section. It may be a section itself.
    after:
        Name of the component the section starts after, itself left out. ``None`` starts at the
        first component.
    before:
        Name of the component the section ends before, itself left out. ``None`` ends with the last
        component.
    name:
        McStas instrument name of the section, which gives it a build folder of its own. ``None``
        keeps that of the instrument.
    ctrl_params:
        Control parameters of the section, of a class of its own with only some of those of the
        instrument, by the same names. Only these are shown and can be updated; the others keep the
        values they have in the instrument. ``None`` keeps those of the instrument.

    Raises
    ------
    TypeError
        If ``ctrl_params`` has a field that is not a control parameter of the instrument.
    ValueError
        If ``after`` or ``before`` is not the name of a component. With ``after``, also if the
        section does not start with an :class:`.Arm`, or if another of its components is placed
        relative to one that is not in the section, or in the lab frame.

    Examples
    --------
    >>> from dataclasses import dataclass
    >>> from typing import Annotated
    >>> from mcdgs.core import CtrlParams, Section
    >>> from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
    >>> @dataclass(frozen=True)
    ... class ExtractionCtrlParams(CtrlParams):
    ...     lambda0: Annotated[float | None, "Å", "central wavelength"] = 2.0
    >>> trex = TRex(TRexCtrlParams(rrm=0))
    >>> ctrl_params = ExtractionCtrlParams(lambda0=None)
    >>> extraction = Section(trex, before="bw1", name="extraction", ctrl_params=ctrl_params)
    >>> extraction.kind, list(extraction.components)[-1], list(trex.components)[-1]
    ('Section of TRex', 'arm_bwc1', 'banana_detector')
    >>> extraction.update_ctrl_params(lambda0=4.0)
    >>> extraction.running_conditions(), list(extraction.instr_params)
    ('extraction · lambda0 = 4 Å', ['source_masked', 'bender_in', 'b_rot'])
    """

    cut_from: Instrument  # a copy of the instrument, as it was when the section was cut

    if TYPE_CHECKING:  # its components are those of any instrument: mypy cannot know them

        def __getattr__(self, name: str) -> Any: ...

    def __init__(
        self,
        instrument: Instrument,
        *,
        after: str | None = None,
        before: str | None = None,
        name: str | None = None,
        ctrl_params: Any = None,
    ) -> None:
        # not super().__init__, which adds all the components create_components returns
        whole = deepcopy(instrument)
        if ctrl_params is not None:
            whole.update_ctrl_params(**vars(ctrl_params))
        kept = dict(whole.get_components(after=after, before=before))
        if after is not None:
            first = next(iter(kept), None)
            if first is None or not isinstance(kept[first], Arm):
                raise ValueError(f"the section starts with {first}, but must start with an Arm")
            outside = {
                name: references
                for name, c in kept.items()
                if name != first and (references := {c.at_relative, c.rotated_relative} - {*kept})
            }
            if outside:
                raise ValueError(
                    "components of the section are placed relative to others that are not in it "
                    f"(None: the lab frame): {outside}"
                )
            at, rotated = whole.get_position_of(first), whole.get_angle_of(first)
            kept[first] = Arm(at=[*at], rotated=[*rotated])
        self.cut_from = whole
        self._ctrl_params = whole.ctrl_params if ctrl_params is None else ctrl_params
        self.name = whole.name if name is None else name
        self.summary, self.facility = whole.summary, whole.facility
        self.user_vars = whole.user_vars
        self.append_components(deepcopy(kept))

    @property
    def kind(self) -> str:
        """What the section is cut from, such as ``"Section of TRex"``."""
        return f"Section of {self.cut_from.kind}"

    def create_components(
        self, ctrl_params: Any, sample: Component | None = None
    ) -> dict[str, Component]:
        """Create all the components of the instrument the section is cut from.

        :meth:`update_ctrl_params` takes what changes from them, for those in the section.
        """
        return self.cut_from.create_components(self._all_ctrl_params(ctrl_params), sample)

    def create_instr_params(self, ctrl_params: Any) -> ParamDict:
        """Create the McStas instrument parameters that the components of the section use."""
        params = self.cut_from.create_instr_params(self._all_ctrl_params(ctrl_params))
        used = {name for c in self.components.values() for name in c.names_used()}
        return ParamDict({name: param for name, param in params.items() if name in used})

    def _all_ctrl_params(self, ctrl_params: Any) -> Any:
        """Return those of the instrument it is cut from, with the values of the section's own."""
        return replace(self.cut_from.ctrl_params, **vars(ctrl_params))

    def __eq__(self, other: object) -> bool:  # also those the section does not show
        return (
            isinstance(other, Section)
            and super().__eq__(other)
            and self._all_ctrl_params(self.ctrl_params) == other._all_ctrl_params(other.ctrl_params)
        )
