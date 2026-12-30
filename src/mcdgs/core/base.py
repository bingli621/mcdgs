"""Base class of every instrument.

An instrument is two things:

- its components, in beam order. Each is an attribute of the instrument, whose name is the McStas
  instance name and the name a component's ``relative`` refers to.
- its control parameters, ``ctrl_params``. This is a frozen dataclass, whose fields are annotated
  with a unit and a comment (see :class:`.params.CtrlParams`).

The io/ and mcstas/ layers rely only on what this base class provides:

- the parameters: ``ctrl_params``, ``update_ctrl_params`` to change them, ``instr_params``, and
  ``running_conditions``, which describes them in one line, such as for the title of a figure;
- the components: ``components``, all of them, and ``get_components``, those of a stretch of the
  beam or of a type, such as ``type="NXdisk_chopper"``;
- changing the components: set one as an attribute, or use ``append_components``,
  ``insert_components_after`` and ``remove_components``. ``validate`` checks before each change
  the name of every component, and that it is placed relative to one before it in the beam;
- where they are in the lab frame: ``get_positions`` and ``get_angles``;
- ``section``, which returns a copy with a stretch of the beam only;
- ``name``, equality and the summary (``repr``).
"""

from collections.abc import Mapping
from copy import deepcopy
from dataclasses import fields, replace
from typing import Any, Self

from . import components as component_types
from .components import Arm, Component
from .components.base import Placement
from .geometry import place_absolute, rotate_absolute
from .params import CtrlParams, ParamDict
from .utils import format_table, format_value


class Instrument:
    """Base class of an instrument made of components.

    Where a component takes a number, or a list of numbers such as ``at`` and ``rotated``, it may
    instead be given the name of an instrument parameter, or an expression of them such as
    ``"-chi"``, as in McStas.

    Parameters
    ----------
    ctrl_params:
        Control parameters, a frozen dataclass that extends :class:`.CtrlParams`. ``None`` takes
        :attr:`default_ctrl_params`.
    sample:
        The sample, if any: any component, such as those of :mod:`mcdgs.samples`, a
        ``Single_crystal`` or a ``Phonon_simple``. A copy goes in the instrument, its ``at`` and
        ``rotated`` relative to ``sample_pos``; ``sample`` itself is not changed.

    Raises
    ------
    TypeError
        If there are no ``ctrl_params``, and the class has no :attr:`default_ctrl_params`.
    ValueError
        If there is a ``sample``, but the instrument has no :class:`.Arm` named ``sample_pos``, or
        its :meth:`create_components` does not call :meth:`place_sample`.

    Notes
    -----
    A subclass must:

    - set the class attributes :attr:`name`, :attr:`summary`, what it is, such as ``"the cold
      chopper spectrometer at ESS"``, and :attr:`facility`, where it is, unless their defaults
      are right, and :attr:`default_ctrl_params`, to be created without control parameters;
    - create its components in :meth:`create_components`, in beam order. To take a sample, it also
      sets ``sample_pos``, the arm the sample is relative to, and calls :meth:`place_sample`
      before the detectors;
    - create those that depend on the control parameters in :meth:`components_from_ctrl_params`,
      if there are any, so that :meth:`update_ctrl_params` follows them.
      :meth:`create_components` takes them from there;
    - implement :meth:`create_instr_params`, if it has McStas instrument parameters. It reads no
      components, since a :meth:`section` leaves some out.

    An ``__init__`` of its own is only for what does not depend on the control parameters, such as
    a choice of sample. An attribute that :meth:`create_components` reads is set before
    ``super().__init__``, which calls it.

    A subclass may also list its components, each with its class, such as
    ``source: ESS_butterfly``. This sets nothing: it tells mypy and the editor what
    ``instrument.source`` is.

    It may also set :attr:`user_vars`, the McStas user variables of every neutron, such
    as ``(("double", "t_emit"),)``: a component's ``extend`` sets them and a ``Monitor_nD``
    records them.
    """

    name: str = "DGS"  # the McStas instrument name: an instance may change its own
    # what the instrument is, after its name in the header of the .instr file
    summary: str = "a disk chopper spectrometer"
    facility: str = "ESS"  # where the instrument is, its %INSTRUMENT_SITE in the .instr file
    # the McStas USERVARS, (C type, name) each: none, unless a subclass sets them
    user_vars: tuple[tuple[str, str], ...] = ()
    # the control parameters of an instrument created without any: a subclass sets them
    default_ctrl_params: CtrlParams | None = None

    sample_pos: Arm  # set by a subclass that takes a sample
    sample: Component  # only if the instrument is given one

    def __init__(self, ctrl_params: Any = None, sample: Component | None = None) -> None:
        if ctrl_params is None:
            ctrl_params = self.default_ctrl_params
        if ctrl_params is None:
            raise TypeError(f"{self.name}: give its ctrl_params, it has no default_ctrl_params")
        self._ctrl_params = ctrl_params
        # of a section: all those of the instrument it was cut from. None for a whole instrument
        self._whole_ctrl_params: Any = None
        self.create_components(sample)
        if sample is not None and "sample" not in self.components:
            raise ValueError(f"{self.name}: create_components does not call place_sample")

    def create_components(self, sample: Component | None = None) -> None:
        """Set the components as attributes, in beam order.

        There are none here: a subclass implements this, and ``__init__`` calls it. It does not read
        :attr:`ctrl_params` itself: the components that depend on them are those of
        :meth:`components_from_ctrl_params`, which it puts in their place in the beam.

        Parameters
        ----------
        sample:
            The sample, if any, for :meth:`place_sample`.
        """

    def components_from_ctrl_params(self, ctrl_params: Any) -> dict[str, Component]:
        """Create only the components that depend on the control parameters, by name.

        There are none here: a subclass that has them implements this. :meth:`create_components`
        calls it with :attr:`ctrl_params`, and :meth:`update_ctrl_params` with the old and the new
        ones, to see what changes. It reads no components, since a :meth:`section` leaves some out.

        Parameters
        ----------
        ctrl_params:
            Control parameters of the whole instrument, also if this is a :meth:`section`.

        Returns
        -------
        :
            New components, with the same names for any control parameters.
        """
        return {}

    def place_sample(self, sample: Component | None) -> None:
        """Set a copy of a sample, if there is one, as ``sample``, at ``sample_pos``.

        Its ``at`` and ``rotated`` are then relative to ``sample_pos``. :meth:`create_components`
        calls it where the sample is in the beam: after ``sample_pos`` and before the detectors.

        Parameters
        ----------
        sample:
            The sample. ``None`` does nothing.

        Raises
        ------
        ValueError
            If there is a sample, but no :class:`.Arm` named ``sample_pos`` to place it at.
        """
        if sample is None:
            return
        arms = [name for name, c in self.components.items() if isinstance(c, Arm)]
        if "sample_pos" not in arms:
            raise ValueError(f"{self.name} has no Arm named 'sample_pos' to place the sample at")
        self.sample = replace(
            sample, relative="sample_pos", _at_reference=None, _rotated_reference=None
        )

    def section(
        self,
        *,
        after: str | None = None,
        before: str | None = None,
        name: str | None = None,
        ctrl_params: Any = None,
    ) -> Self:
        """Return a copy of the instrument with the components of a stretch of the beam only.

        The instrument itself stays whole, and shares no component with the copy.

        Parameters
        ----------
        after:
            Name of the component the section starts after, itself left out. ``None`` starts at
            the first component.
        before:
            Name of the component the section ends before, itself left out. ``None`` ends with
            the last component.
        name:
            McStas instrument name of the section, which gives it a build folder of its own.
            ``None`` keeps that of the instrument.
        ctrl_params:
            Control parameters of the section, of a class of its own with only some of those of the
            instrument, by the same names. Only these are shown and can be updated; the others
            keep the values they have in the instrument. ``None`` keeps those of the instrument.

        Returns
        -------
        :
            An instrument of the same class with the components between the two, each where it is
            in the whole instrument. With ``after``, it starts with an :class:`.Arm`, now placed in
            the lab frame, at its current place, and all the others follow when it is moved. Without
            the source, the section has no neutrons of its own. Its :attr:`instr_params` are those
            its components use.

        Raises
        ------
        TypeError
            If ``ctrl_params`` has a field that is not a control parameter of the instrument.
        ValueError
            If ``after`` or ``before`` is not the name of a component. With ``after``, also if the
            section does not start with an :class:`.Arm`, or if another of its components is
            placed relative to one that is not in the section, or in the lab frame.

        Examples
        --------
        >>> from dataclasses import dataclass
        >>> from typing import Annotated
        >>> from mcdgs.core import CtrlParams
        >>> from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
        >>> @dataclass(frozen=True)
        ... class ExtractionCtrlParams(CtrlParams):
        ...     lambda0: Annotated[float | None, "Å", "central wavelength"] = 2.0
        >>> trex = TRex(TRexCtrlParams(rrm=0))
        >>> ctrl_params = ExtractionCtrlParams(lambda0=None)
        >>> extraction = trex.section(before="bw1", name="extraction", ctrl_params=ctrl_params)
        >>> list(extraction.components)[-1], list(trex.components)[-1]
        ('arm_bwc1', 'banana_detector')
        >>> extraction.update_ctrl_params(lambda0=4.0)
        >>> extraction.running_conditions(), list(extraction.instr_params)
        ('extraction · lambda0 = 4 Å', ['source_masked', 'bender_in', 'b_rot'])
        """
        kept = self.get_components(after=after, before=before)
        part = deepcopy(self)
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
            at, rotated = self.get_position_of(first), self.get_angle_of(first)
            setattr(part, first, Arm(at=[*at], rotated=[*rotated]))
        part.remove_components(*(name for name in self.components if name not in kept))
        if name is not None:
            part.name = name
        part._whole_ctrl_params = self._all_ctrl_params(self._ctrl_params)
        if ctrl_params is not None:
            part._set_ctrl_params(ctrl_params)
        return part

    @property
    def ctrl_params(self) -> Any:
        """Control parameters, a frozen dataclass.

        They are frozen; use :meth:`update_ctrl_params` to change them. A :meth:`section` may have
        a class of its own, with only some of those of the instrument.
        """
        return self._ctrl_params

    def update_ctrl_params(self, **values: Any) -> None:
        """Change control parameters, and the values of the components that depend on them.

        :meth:`components_from_ctrl_params` creates these components with the old and with the new
        parameters, and only the values that differ between the two are changed. The others stay,
        also those changed by hand. A component that was removed, such as by :meth:`section`, does
        not come back, and one that was replaced by another kind of component stays.

        Parameters
        ----------
        **values:
            New values by parameter name, e.g. ``update_ctrl_params(ei=25)``.

        Raises
        ------
        TypeError
            If a name is not a field of :attr:`ctrl_params`.
        ValueError
            If the control parameters refuse a value; the instrument is then as it was.
        """
        self._set_ctrl_params(replace(self._ctrl_params, **values))

    def _set_ctrl_params(self, ctrl_params: Any) -> None:
        """Take new control parameters, and change the values of the components that follow them."""
        before = self.components_from_ctrl_params(self._all_ctrl_params(self._ctrl_params))
        after = self.components_from_ctrl_params(self._all_ctrl_params(ctrl_params))
        self._ctrl_params = ctrl_params
        for name, new in after.items():
            old, component = before[name], self.components.get(name)
            if old == new or type(component) is not type(new):
                continue  # nothing to change, or it was removed or replaced by another kind
            changed = {
                f.name: getattr(new, f.name)
                for f in fields(new)
                if getattr(old, f.name) != getattr(new, f.name)
            }
            setattr(self, name, replace(component, **changed))

    def _all_ctrl_params(self, ctrl_params: Any) -> Any:
        """Return all the control parameters of the instrument, for those of a section.

        The others are those of the instrument it was cut from. A whole instrument has them all.
        """
        if self._whole_ctrl_params is None:
            return ctrl_params
        values = {f.name: getattr(ctrl_params, f.name) for f in fields(ctrl_params)}
        return replace(self._whole_ctrl_params, **values)

    @property
    def instr_params(self) -> ParamDict:
        """McStas instrument parameters by name, computed from the control parameters.

        A :meth:`section` has those its components use.
        """
        params = self.create_instr_params(self._all_ctrl_params(self._ctrl_params))
        if self._whole_ctrl_params is None:
            return params
        used = {name for c in self.components.values() for name in c.names_used()}
        return ParamDict({name: param for name, param in params.items() if name in used})

    def create_instr_params(self, ctrl_params: Any) -> ParamDict:
        """Create the McStas instrument parameters of the whole instrument.

        There are none here: a subclass that has them implements this. :attr:`instr_params` calls it
        each time it is read, so they follow the control parameters.

        Parameters
        ----------
        ctrl_params:
            Control parameters of the whole instrument, also if this is a :meth:`section`.
        """
        return ParamDict()

    @property
    def components(self) -> Mapping[str, Component]:
        """Components by name, in beam order: the attributes that hold one.

        They are in a new dict each time: to add, replace or remove a component, set the attribute
        of the instrument or use its methods.
        """
        return {n: v for n, v in vars(self).items() if isinstance(v, Component)}

    def __setattr__(self, name: str, value: Any) -> None:
        """Set an attribute, naming a component after the attribute it is set on.

        A new component goes at the end of the beam, and one of a name already there takes its
        place.

        Raises
        ------
        ValueError
            If ``value`` is a component and the components would not be valid with it
            (:meth:`validate`), such as with a name already taken by a method or another attribute
            of the instrument (e.g. ``components``, ``name``, ``_ctrl_params``). The instrument is
            then as it was.
        TypeError
            If ``name`` is that of a component, but ``value`` is not one.
        """
        components = self.components
        if isinstance(value, Component):
            self.validate({**components, name: value})
            value.name = name
        elif name in components:
            raise TypeError(f"{name} is a component: to remove it, use remove_components")
        super().__setattr__(name, value)

    def validate(self, components: Mapping[str, Component] | None = None) -> None:
        """Check the name of every component, and that it is placed relative to one before it.

        A name is one McStas takes, and no method, property or other attribute of the instrument
        has it. A component has one name: a second one needs a copy. McStas knows a component only
        once it is listed, so its reference comes before it.

        This runs before any change to the components of the instrument, and before its positions
        are computed or its ``.instr`` file is written, as the ``relative`` of a component can
        change on its own.

        Parameters
        ----------
        components:
            Components by name, in beam order. If ``None``, those of the instrument.

        Raises
        ------
        ValueError
            If a name is not one McStas takes or is not free, if a component is there under two
            names, or if it is placed relative to one that is not there, or that comes after it.
        """
        attributes = vars(self)
        components = self.components if components is None else components
        before: set[str | None] = {None}  # None: the lab frame
        names: dict[int, str] = {}  # the name of each component, by its id
        for name, component in components.items():
            if not (name.isidentifier() and name.isascii()):
                raise ValueError(
                    f"{name!r} is not a McStas name: it takes letters, digits and _, and does not "
                    "start with a digit"
                )
            taken = name in attributes and not isinstance(attributes[name], Component)
            if taken or hasattr(type(self), name):
                raise ValueError(
                    f"{name}: reserved name, already used by {type(self).__name__}; "
                    "give the component another name"
                )
            if (other := names.setdefault(id(component), name)) != name:
                raise ValueError(f"{name} is the component {other} itself: set a copy, by replace")
            for reference in (component.at_relative, component.rotated_relative):
                if reference not in before:
                    where = "comes after it" if reference in components else "is not there"
                    raise ValueError(f"{name} is placed relative to {reference!r}, which {where}")
            before.add(name)

    def get_components(
        self, *, type: str | None = None, after: str | None = None, before: str | None = None
    ) -> Mapping[str, Any]:
        """Return the components of a type, or of a stretch of the beam, by name, in beam order.

        Parameters
        ----------
        type:
            McStas component to select, the name of its class, such as ``"NXdisk_chopper"``.
            ``None`` selects every type.
        after:
            Name of the component the stretch starts after, itself left out. ``None`` starts at
            the first component.
        before:
            Name of the component the stretch ends before, itself left out. ``None`` ends with
            the last component.

        Returns
        -------
        :
            The components of the type, between the two. There are none if ``before`` does not
            come after ``after``. They are ``Any`` to mypy, which does not know a class from its
            name.

        Raises
        ------
        ValueError
            If ``type`` is not the name of a class of :mod:`mcdgs.core.components` or of a component
            of the instrument, or ``after`` or ``before`` not the name of a component.
        """
        components = self.components
        for name in (after, before):
            if name is not None and name not in components:
                raise ValueError(f"there is no component {name!r}")
        types = {*component_types.__all__, *(c.component_name for c in components.values())}
        if type is not None and type not in types:
            raise ValueError(f"there is no component type {type!r}")
        names = list(components)
        start = 0 if after is None else names.index(after) + 1
        stop = None if before is None else names.index(before)
        stretch = {name: components[name] for name in names[start:stop]}
        return {n: c for n, c in stretch.items() if type in (None, c.component_name)}

    def append_components(self, components: Mapping[str, Component]) -> None:
        """Add components at the end of the beam: :meth:`insert_components_after` ``None``."""
        self.insert_components_after(None, components)

    def insert_components_after(
        self, name: str | None, components: Mapping[str, Component]
    ) -> None:
        """Add components right after another one, in their order.

        Parameters
        ----------
        name:
            Name of the component they follow. ``None`` adds them at the end of the beam.
        components:
            Components by name, in beam order, such as the pieces of a guide.

        Raises
        ------
        ValueError
            If there is no component ``name``, if a name of ``components`` is already taken, or if
            the components would not be valid with them (:meth:`validate`); none is then added. To
            replace a component, in its place, set its attribute.
        """
        present = self.components
        downstream = {} if name is None else self.get_components(after=name)
        if taken := [new for new in components if new in present]:
            raise ValueError(f"the beam already has the components {taken}")
        upstream = {n: c for n, c in present.items() if n not in downstream}
        self.validate({**upstream, **components, **downstream})
        for moved in downstream:  # they go back after the new ones
            delattr(self, moved)
        for new, component in {**components, **downstream}.items():
            setattr(self, new, component)

    def remove_components(self, *names: str) -> None:
        """Remove components, such as ``remove_components("beamstop", "banana_detector")``.

        Parameters
        ----------
        *names:
            Names of the components.

        Raises
        ------
        ValueError
            If a name is not that of a component, or one that stays is placed relative to one of
            them (:meth:`validate`); none is then removed.
        """
        components = self.components
        if missing := [name for name in names if name not in components]:
            raise ValueError(f"there are no components {missing}")
        self.validate({n: c for n, c in components.items() if n not in names})
        for name in names:
            delattr(self, name)

    def get_positions(self) -> dict[str, list[float]]:
        """Compute the position of every component in the lab frame.

        Returns
        -------
        :
            ``[x, y, z]`` in m by component name, at the current angles. Values are rounded to
            1 nm so that rotation noise reads ``0.0``, never ``-0.0``.

        Raises
        ------
        ValueError
            If the components are not valid (:meth:`validate`).
        """
        self.validate()
        placed = place_absolute(self.components, self.instr_params.numbers())
        return {name: (position.round(9) + 0.0).tolist() for name, (position, _) in placed.items()}

    def get_angles(self) -> dict[str, list[float]]:
        """Compute the angles of every component in the lab frame.

        Returns
        -------
        :
            ``[rx, ry, rz]`` in deg by component name, as McStas ROTATED, at the current angles
            of the instrument (:func:`.rotate_absolute`).

        Raises
        ------
        ValueError
            If the components are not valid (:meth:`validate`).
        """
        self.validate()
        return rotate_absolute(self.components, self.instr_params.numbers())

    def get_position_of(self, name: str) -> list[float]:
        """Compute the position of one component in the lab frame.

        Parameters
        ----------
        name:
            Name of the component.

        Returns
        -------
        :
            ``[x, y, z]`` in m, as :meth:`get_positions` gives it.

        Raises
        ------
        KeyError
            If ``name`` is not the name of a component.
        """
        return self.get_positions()[name]

    def get_angle_of(self, name: str) -> list[float]:
        """Compute the angles of one component in the lab frame.

        Parameters
        ----------
        name:
            Name of the component.

        Returns
        -------
        :
            ``[rx, ry, rz]`` in deg, as :meth:`get_angles` gives it.

        Raises
        ------
        KeyError
            If ``name`` is not the name of a component.
        """
        return self.get_angles()[name]

    def running_conditions(self, *leave_out: str) -> str:
        """Describe the settings of the instrument in one line, such as for the title of a figure.

        Parameters
        ----------
        *leave_out:
            Names of control parameters to leave out, such as those a figure compares or scans.

        Returns
        -------
        :
            The instrument's name and its control parameters, each with its value and unit, such as
            ``"TRex · t0_offset = 0.0017 s · lambda0 = 2 Å · rrm = 18"``.
        """
        parts = [self.name]
        for name, param in self.ctrl_params.to_dict().items():
            if name not in leave_out:
                unit = "" if param.value is None else param.unit
                parts.append(f"{name} = {format_value(param.value)} {unit}".rstrip())
        return " · ".join(parts)

    def __repr__(self) -> str:
        """Summarize the instrument as the tables of its parameters and its components.

        Those of the parameters are also printed on their own, such as
        ``print(trex.instr_params)``.
        """
        headers = ("name", "component", *Placement._fields, "position", "angles")
        positions, angles = self.get_positions(), self.get_angles()
        rows = [
            (
                name,
                c.component_name,
                *c.placement().to_row(),
                format_value(positions[name]),
                format_value(angles[name]),
            )
            for name, c in self.components.items()
        ]
        return "\n\n".join(
            [
                f"{type(self).__name__} {self.name!r}",
                f"Control parameters:\n{self.ctrl_params}",
                f"Instrument parameters (McStas):\n{self.instr_params}",
                f"Components, in the order of the beam (m, deg):\n{format_table(headers, rows)}",
            ]
        )

    def __eq__(self, other: object) -> bool:  # also makes it unhashable: its components change
        if type(other) is not type(self):
            return False
        mine, others = (
            (i.name, i._ctrl_params, i._all_ctrl_params(i._ctrl_params), i.components)
            for i in (self, other)
        )
        return mine == others
