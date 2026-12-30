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
- ``name``, ``kind``, equality and the summary (``repr``).

A stretch of the beam of an instrument is an instrument too: see :mod:`.section`.
"""

from collections.abc import Mapping
from dataclasses import fields, replace
from typing import Any

from . import components as component_types
from .components import Arm, Component
from .components.base import Placement
from .geometry import angles_of, place_absolute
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
        If the components are not valid (:meth:`validate`), such as a ``sample`` without a
        ``sample_pos`` before it, or if there is a ``sample``, but :meth:`create_components` does
        not call :meth:`place_sample`.

    Notes
    -----
    A subclass must:

    - set the class attributes :attr:`name`, :attr:`summary`, what it is, such as ``"the cold
      chopper spectrometer at ESS"``, and :attr:`facility`, where it is, unless their defaults
      are right, and :attr:`default_ctrl_params`, to be created without control parameters;
    - return its components from :meth:`create_components`, in beam order. To take a sample, they
      include ``sample_pos``, the arm the sample is relative to, and, before the detectors, what
      :meth:`place_sample` returns;
    - return its McStas instrument parameters from :meth:`create_instr_params`, if it has any.

    Both get the control parameters, and only return what follows from them: they set nothing and
    read no components, since :meth:`update_ctrl_params` calls them again, when some components may
    have been changed or removed.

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
        components = self.create_components(ctrl_params, sample)
        if sample is not None and "sample" not in components:
            raise ValueError(f"{self.name}: create_components does not call place_sample")
        self.append_components(components)

    def create_components(
        self, ctrl_params: Any, sample: Component | None = None
    ) -> dict[str, Component]:
        """Create the components of the instrument, in beam order.

        There are none here: a subclass implements this. ``__init__`` sets them as attributes, and
        :meth:`update_ctrl_params` calls it with the old and the new control parameters, to see
        what changes.

        Parameters
        ----------
        ctrl_params:
            Control parameters of the instrument.
        sample:
            The sample, if any, for :meth:`place_sample`.

        Returns
        -------
        :
            New components by name, with the same names for any control parameters.
        """
        return {}

    def place_sample(self, sample: Component | None) -> dict[str, Component]:
        """Return a copy of a sample, if there is one, as ``sample``, at ``sample_pos``.

        :meth:`create_components` puts it where the sample is in the beam: after ``sample_pos`` and
        before the detectors.

        Parameters
        ----------
        sample:
            The sample, if any.

        Returns
        -------
        :
            The copy, by its name ``sample``, with its ``at`` and ``rotated`` relative to
            ``sample_pos``. Empty without a sample.
        """
        if sample is None:
            return {}
        placed = replace(sample, relative="sample_pos", _at_reference=None, _rotated_reference=None)
        return {"sample": placed}

    @property
    def kind(self) -> str:
        """What the instrument is, for its printout and its file: the name of its class."""
        return type(self).__name__

    @property
    def ctrl_params(self) -> Any:
        """Control parameters, a frozen dataclass.

        They are frozen; use :meth:`update_ctrl_params` to change them.
        """
        return self._ctrl_params

    def update_ctrl_params(self, **values: Any) -> None:
        """Change control parameters, and the values of the components that depend on them.

        :meth:`create_components` creates them with the old and with the new parameters, and only
        the values that differ between the two are changed. The others stay, also those changed by
        hand. A component that was removed does not come back, and one that was replaced by another
        kind of component stays.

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
        ctrl_params = replace(self._ctrl_params, **values)
        before = self.create_components(self._ctrl_params)
        after = self.create_components(ctrl_params)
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

    @property
    def instr_params(self) -> ParamDict:
        """McStas instrument parameters by name, computed from the control parameters."""
        return self.create_instr_params(self._ctrl_params)

    def create_instr_params(self, ctrl_params: Any) -> ParamDict:
        """Create the McStas instrument parameters of the instrument.

        There are none here: a subclass that has them implements this. :attr:`instr_params` calls it
        each time it is read, so they follow the control parameters.

        Parameters
        ----------
        ctrl_params:
            Control parameters of the instrument.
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
            component.name = new
            super().__setattr__(new, component)  # they are valid: not checked one by one again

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
            ``[rx, ry, rz]`` in deg by component name, as McStas ROTATED ABSOLUTE, at the current
            angles. Values are rounded to 1e-10 deg, as those of :meth:`get_positions`.

        Raises
        ------
        ValueError
            If the components are not valid (:meth:`validate`).
        """
        self.validate()
        placed = place_absolute(self.components, self.instr_params.numbers())
        return {name: (angles_of(m).round(10) + 0.0).tolist() for name, (_, m) in placed.items()}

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
                f"{self.kind} {self.name!r}",
                f"Control parameters:\n{self.ctrl_params}",
                f"Instrument parameters (McStas):\n{self.instr_params}",
                f"Components, in the order of the beam (m, deg):\n{format_table(headers, rows)}",
            ]
        )

    def __eq__(self, other: object) -> bool:  # also makes it unhashable: its components change
        if type(other) is not type(self):
            return False
        mine, others = ((i.name, i._ctrl_params, i.components) for i in (self, other))
        return mine == others
