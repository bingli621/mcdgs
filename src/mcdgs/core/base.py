"""Base class of every instrument.

An instrument is two things:

- its components, one attribute each, in beam order. The attribute name is the McStas instance
  name and the name a component's ``relative`` refers to.
- its control parameters, ``ctrl_params``. This is a frozen dataclass, whose fields are annotated
  with a unit and a comment (see :class:`.params.CtrlParams`).

The io/ and mcstas/ layers rely only on what this base class provides:

- the parameters: ``ctrl_params``, ``update_ctrl_params`` to change them, ``instr_params``, and
  ``running_conditions``, which describes them in one line, such as for the title of a figure;
- the components: ``components``, all of them, ``get_components``, those of a stretch of the beam,
  and ``choppers``, the disk choppers;
- changing the components: ``append_components``, ``insert_components_after`` and
  ``remove_components``. ``validate`` checks after each change that every component is placed
  relative to one before it in the beam;
- where they are in the lab frame: ``get_positions`` and ``get_angles``;
- ``section``, which creates the instrument with a stretch of the beam only;
- ``name``, equality and the summary (``repr``).
"""

from collections.abc import Mapping
from dataclasses import fields, replace
from typing import Any, Self

from .components import Arm, Component, Guide_gravity, NXdisk_chopper
from .components.base import Components
from .geometry import moves_with_params, place_absolute, rotate_absolute
from .params import ParamDict
from .utils import format_value


def _at_sample_pos(sample: Component) -> Component:
    """Return a copy of a sample, relative to ``sample_pos``.

    Raises
    ------
    ValueError
        If it is relative to another component.
    """
    for frame in (sample.at_relative, sample.rotated_relative):
        if frame not in (None, "sample_pos"):
            raise ValueError(f"the sample is relative to {frame!r}, not to 'sample_pos'")
    return replace(sample, relative="sample_pos", _at_reference=None, _rotated_reference=None)


def _changed_values(old: Component, new: Component) -> dict[str, Any]:
    """Return the values of ``new`` that differ from those of ``old``, by field name."""
    return {
        f.name: getattr(new, f.name)
        for f in fields(new)
        if getattr(old, f.name) != getattr(new, f.name)
    }


class Instrument:
    """Base class of an instrument made of components.

    Where a component takes a number, or a list of numbers such as ``at`` and ``rotated``, it may
    instead be given the name of an instrument parameter, or an expression of them such as
    ``"-chi"``, as in McStas.

    Parameters
    ----------
    ctrl_params:
        Control parameters, a frozen dataclass that extends :class:`.CtrlParams`.
    sample:
        The sample, if any: any component, such as those of :mod:`mcdgs.samples`, a
        ``Single_crystal`` or a ``Phonon_simple``, relative to ``sample_pos`` or to nothing
        (``relative`` ``None``). A copy goes in the instrument, relative to ``sample_pos``;
        ``sample`` itself is not changed.

    Raises
    ------
    ValueError
        If ``sample`` is relative to a component other than ``sample_pos``, or the instrument
        takes no sample: its :meth:`create_components` does not set one.

    Notes
    -----
    A subclass must:

    - set the class attributes :attr:`name`, :attr:`summary`, what it is, such as ``"the cold
      chopper spectrometer at ESS"``, and :attr:`facility`, where it is, unless their defaults
      are right;
    - set its components in :meth:`create_components`, in beam order. Whatever depends on the
      control parameters goes there, so that :meth:`update_ctrl_params` follows it. To take a
      sample, it also sets ``sample_pos``, the arm the sample is relative to, and ``sample``, from
      :meth:`given_sample`, before the detectors;
    - implement ``_all_instr_params``, if it has McStas instrument parameters. It reads no
      components, since a :meth:`section` leaves some out.

    An ``__init__`` of its own is only for what does not depend on the control parameters, such as
    a choice of sample. An attribute that :meth:`create_components` reads is set before
    ``super().__init__``, which calls it.

    A subclass may also set :attr:`user_vars`, the McStas user variables of every neutron, such
    as ``(("double", "t_emit"),)``: a component's ``extend`` sets them and a ``Monitor_nD``
    records them.
    """

    name: str = "DGS"  # the McStas instrument name: an instance may change its own
    # what the instrument is, after its name in the header of the .instr file
    summary: str = "a disk chopper spectrometer"
    facility: str = "ESS"  # where the instrument is, its %INSTRUMENT_SITE in the .instr file
    # the McStas USERVARS, (C type, name) each: none, unless a subclass sets them
    user_vars: tuple[tuple[str, str], ...] = ()
    # the names of the control parameters of a section; None for a whole instrument
    _section_params: tuple[str, ...] | None = None

    # set by a subclass that takes a sample
    sample_pos: Arm
    sample: Component | None

    def __init__(self, ctrl_params: Any, sample: Component | None = None) -> None:
        self._ctrl_params = ctrl_params
        # in a tuple: a component set as an attribute would be one of the instrument
        self._given_sample = () if sample is None else (_at_sample_pos(sample),)
        self.create_components()
        if sample is not None and "sample" not in self.components:
            raise ValueError(f"{self.name} takes no sample: create_components does not set it")

    def create_components(self) -> None:
        """Set the components as attributes, in beam order, from :attr:`ctrl_params`.

        There are none here: a subclass implements this. ``__init__`` calls it, and
        :meth:`update_ctrl_params` calls it on another instance, to see what the new values change.
        It only sets attributes of the instrument, and gives the same components each time.
        """

    def given_sample(self) -> Component | None:
        """Return the sample given to the instrument, relative to ``sample_pos``, or ``None``.

        :meth:`create_components` sets it in its place in the beam, after ``sample_pos`` and before
        the detectors: ``self.sample = self.given_sample()``.
        """
        return self._given_sample[0] if self._given_sample else None

    @classmethod
    def section(
        cls,
        ctrl_params: Any,
        *,
        after: str | None = None,
        before: str | None = None,
        name: str | None = None,
        **kwargs: Any,
    ) -> Self:
        """Create the instrument with the components of a stretch of the beam only.

        Parameters
        ----------
        ctrl_params:
            Control parameters, as the class takes them. Those given here, such as ``lambda0``
            and ``rrm`` for ``TRexCtrlParams(lambda0=None, rrm=0)``, are those of the section: its
            :attr:`shown_ctrl_params`. The others keep their defaults and are not shown.
        after:
            Name of the component the section starts after, itself left out. ``None`` starts at
            the first component.
        before:
            Name of the component the section ends before, itself left out. ``None`` ends with
            the last component.
        name:
            McStas instrument name of the section, which gives it a build folder of its own.
            ``None`` keeps that of the class.
        **kwargs:
            The other arguments of the class, such as ``sample``.

        Returns
        -------
        :
            An instrument of this class with the components between the two, each where it is in
            the whole instrument. A component left out that one of them is placed relative to is
            replaced by an :class:`.Arm`, at its place in the lab frame. Without the source, the
            section has no neutrons of its own. Its :attr:`instr_params` are those its components
            use.

        Raises
        ------
        ValueError
            If ``after`` or ``before`` is not the name of a component, or if a component to
            replace by an arm moves with an instrument parameter: the arm would not follow it.

        Examples
        --------
        >>> from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
        >>> ctrl_params = TRexCtrlParams(lambda0=None, rrm=0, bender_in=True)
        >>> front_end = TRex.section(ctrl_params, before="bw1", name="trex_front_end")
        >>> type(front_end).__name__, list(front_end.components)[-1]
        ('TRex', 'arm_bwc1')
        >>> list(front_end.shown_ctrl_params), list(front_end.instr_params)
        (['lambda0', 'rrm', 'bender_in'], ['source_masked', 'bender_in', 'b_rot'])
        """
        instrument = cls(ctrl_params, **kwargs)
        instrument._keep_only(after=after, before=before)
        if name is not None:
            instrument.name = name
        instrument._section_params = ctrl_params.given
        return instrument

    def _keep_only(self, *, after: str | None, before: str | None) -> None:
        """Remove the components outside a stretch of the beam, that of :meth:`get_components`.

        One that a component of the stretch is placed relative to is replaced by an
        :class:`.Arm`, at its place in the lab frame, so that the stretch stays where it is.

        Raises
        ------
        ValueError
            As :meth:`section`; the instrument is then as it was.
        """
        components = self.components
        kept = self.get_components(after=after, before=before)
        references = {r for c in kept.values() for r in (c.at_relative, c.rotated_relative)}
        left_out = [name for name in components if name not in kept]
        to_arms = [name for name in left_out if name in references]
        if moving := [name for name in to_arms if moves_with_params(name, components)]:
            raise ValueError(
                f"{moving} move with an instrument parameter, and components of the section are "
                "placed relative to them: include them in the section"
            )
        numbers = self.instr_params.numbers()
        placed = place_absolute(components, numbers)
        angles = rotate_absolute(components, numbers)
        for name in to_arms:
            position, _ = placed[name]
            at = (position.round(12) + 0.0).tolist()  # + 0.0: never -0.0
            setattr(self, name, Arm(at=at, rotated=[*angles[name]]))
        self.remove_components(*(name for name in left_out if name not in to_arms))

    @property
    def ctrl_params(self) -> Any:
        """Control parameters, a frozen dataclass.

        They are frozen; use :meth:`update_ctrl_params` to change them.
        """
        return self._ctrl_params

    @property
    def shown_ctrl_params(self) -> ParamDict:
        """The control parameters that printouts, titles and files show.

        They are all of :attr:`ctrl_params`, or those given to a :meth:`section`.
        """
        params: ParamDict = self.ctrl_params.to_dict()
        if self._section_params is None:
            return params
        return ParamDict({name: params[name] for name in self._section_params})

    def update_ctrl_params(self, **values: Any) -> None:
        """Change control parameters, and the values of the components that depend on them.

        The components are created with the old and with the new parameters, and only the values
        that differ between the two are changed. The others stay, also those changed by hand. A
        component that was removed, such as by :meth:`section`, does not come back, and one that
        was replaced by another kind of component stays.

        Parameters
        ----------
        **values:
            New values by parameter name, e.g. ``update_ctrl_params(ei=25)``.

        Raises
        ------
        TypeError
            If a name is not a field of :attr:`ctrl_params`, or not one given to a :meth:`section`.
        ValueError
            If the control parameters refuse a value; the instrument is then as it was.
        """
        section = self._section_params
        if section is not None and (unknown := [name for name in values if name not in section]):
            raise TypeError(f"{unknown}: not control parameters of the section {self.name}")
        ctrl_params = replace(self._ctrl_params, **values)
        before, after = self._created_with(self._ctrl_params), self._created_with(ctrl_params)
        self._ctrl_params = ctrl_params
        for name, component in self.components.items():
            old, new = before.get(name), after.get(name)
            if old is None or new is None or old == new:
                continue  # it does not depend on the control parameters
            if type(component) is type(new):  # else it was replaced by another kind
                setattr(self, name, replace(component, **_changed_values(old, new)))

    def _created_with(self, ctrl_params: Any) -> Components:
        """Return the components :meth:`create_components` sets for some control parameters.

        This instrument stays as it is: they are set on another one, with the same attributes.
        """
        other = object.__new__(type(self))
        settings = {n: v for n, v in vars(self).items() if not isinstance(v, Component)}
        vars(other).update({**settings, "_ctrl_params": ctrl_params})
        other.create_components()
        return other.components

    @property
    def instr_params(self) -> ParamDict:
        """McStas instrument parameters by name, computed from the control parameters.

        A :meth:`section` has those its components use.
        """
        params = self._all_instr_params
        if self._section_params is None:
            return params
        used = {name for c in self.components.values() for name in c.names_used()}
        return ParamDict({name: param for name, param in params.items() if name in used})

    @property
    def _all_instr_params(self) -> ParamDict:
        """The McStas instrument parameters of the whole instrument.

        There are none here: a subclass that has them implements this.
        """
        return ParamDict()

    @property
    def components(self) -> Components:
        """Components by name, in beam order.

        These are the attributes that hold a component, in the order :meth:`create_components`
        first sets them. An attribute set to ``None`` is left out.
        """
        return Components({n: v for n, v in vars(self).items() if isinstance(v, Component)})

    def __setattr__(self, attr: str, value: Any) -> None:
        """Set an attribute, naming a component after the attribute it is set on.

        Raises
        ------
        ValueError
            If ``value`` is a component and ``attr`` is already taken by something that is not
            a component: a method, a property or another attribute of the instrument (e.g.
            ``components``, ``name``, ``_ctrl_params``). The component would replace it. Or if
            the components would not be valid with it (:meth:`validate`). The instrument is then
            as it was.
        """
        current = vars(self).get(attr)
        sets_component = isinstance(value, Component)
        reserved = hasattr(type(self), attr) or not isinstance(current, Component | None)
        if sets_component and reserved:
            raise ValueError(
                f"{attr}: reserved name, already used by {type(self).__name__}; "
                "give the component another name"
            )
        if sets_component or isinstance(current, Component):  # the components change
            after = {**vars(self), attr: value}  # in its place, or at the end if it is new
            self.validate({n: v for n, v in after.items() if isinstance(v, Component)})
        if sets_component:
            value.name = attr
        super().__setattr__(attr, value)

    def validate(self, components: Mapping[str, Component] | None = None) -> None:
        """Check that every component is placed relative to one before it in the beam.

        McStas knows a component only once it is listed. This runs before any change to the
        components of the instrument, and before its positions are computed or its ``.instr`` file
        is written, as the ``relative`` of a component can change on its own.

        Parameters
        ----------
        components:
            Components by name, in beam order. If ``None``, those of the instrument.

        Raises
        ------
        ValueError
            If a component is placed relative to one that is not there, or that comes after it.
        """
        components = self.components if components is None else components
        before: set[str | None] = {None}  # None: the lab frame
        for name, component in components.items():
            for reference in (component.at_relative, component.rotated_relative):
                if reference not in before:
                    where = "comes after it" if reference in components else "is not there"
                    raise ValueError(
                        f"{self.name}: {name} is placed relative to {reference!r}, which {where}"
                    )
            before.add(name)

    def get_components(self, *, after: str | None = None, before: str | None = None) -> Components:
        """Return the components of a stretch of the beam, by name, in beam order.

        Parameters
        ----------
        after:
            Name of the component the stretch starts after, itself left out. ``None`` starts at
            the first component.
        before:
            Name of the component the stretch ends before, itself left out. ``None`` ends with
            the last component.

        Returns
        -------
        :
            The components between the two, none if ``before`` does not come after ``after``.

        Raises
        ------
        ValueError
            If ``after`` or ``before`` is not the name of a component.
        """
        components = self.components
        names = list(components)
        for name in (after, before):
            if name is not None:
                self._check_name(name)
        start = 0 if after is None else names.index(after) + 1
        stop = None if before is None else names.index(before)
        return Components({name: components[name] for name in names[start:stop]})

    def _check_name(self, name: str) -> None:
        """Raise a ``ValueError`` if ``name`` is not the name of a component."""
        if name not in self.components:
            raise ValueError(f"{self.name} has no component {name!r}")

    def append_components(self, components: Mapping[str, Component]) -> None:
        """Set components as attributes under their names, after those there are, in their order.

        Parameters
        ----------
        components:
            Components by name, in beam order, such as the pieces of a guide.

        Raises
        ------
        ValueError
            If a name is already that of a component, or the components would not be valid with
            them (:meth:`validate`); none is then set. To replace a component, in its place, set
            its attribute.
        """
        if taken := [name for name in components if name in self.components]:
            raise ValueError(f"{self.name} already has the components {taken}")
        self.validate({**self.components, **components})
        for name, component in components.items():
            setattr(self, name, component)

    def insert_components_after(self, name: str, components: Mapping[str, Component]) -> None:
        """Set components as attributes under their names, right after another component.

        Parameters
        ----------
        name:
            Name of the component they follow.
        components:
            Components by name, in beam order.

        Raises
        ------
        ValueError
            If the instrument has no component ``name``, or already has one of ``components``, or
            the components would not be valid with them (:meth:`validate`); none is then set.
        """
        downstream = self.get_components(after=name)
        upstream = {n: c for n, c in self.components.items() if n not in downstream}
        self.validate({**upstream, **components, **downstream})
        self.append_components(components)
        # what followed goes back to the end, after them
        self.remove_components(*downstream)
        self.append_components(downstream)

    def remove_components(self, *names: str) -> None:
        """Remove components.

        Parameters
        ----------
        *names:
            Names of the components, e.g. ``remove_components("beamstop", "banana_detector")``.

        Raises
        ------
        ValueError
            If a name is not that of a component, or one that stays is placed relative to one of
            them (:meth:`validate`); none is then removed.
        """
        if missing := [name for name in names if name not in self.components]:
            raise ValueError(f"{self.name} has no components {missing}")
        self.validate({n: c for n, c in self.components.items() if n not in names})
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
        ValueError
            If ``name`` is not the name of a component.
        """
        self._check_name(name)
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
        ValueError
            If ``name`` is not the name of a component.
        """
        self._check_name(name)
        return self.get_angles()[name]

    @property
    def choppers(self) -> dict[str, NXdisk_chopper]:
        """The disk choppers of the instrument, by name, in beam order.

        Returns
        -------
        :
            Every :class:`.NXdisk_chopper` in :attr:`components`: the instrument's own, with any
            change made to them since.
        """
        return {n: c for n, c in self.components.items() if isinstance(c, NXdisk_chopper)}

    def get_upstream_guide_of(self, name: str | None) -> Guide_gravity | None:
        """Return the guide in front of a component, on the source side.

        Parameters
        ----------
        name:
            Name of the component, such as a disk chopper. ``None`` is the end of the beam: in
            :meth:`create_components`, the place of the component set next.

        Returns
        -------
        :
            The last :class:`.Guide_gravity` before it in :attr:`components`, or ``None`` if there
            is none.

        Raises
        ------
        ValueError
            If ``name`` is not the name of a component.
        """
        upstream = self.get_components(before=name).values()
        guides = [c for c in upstream if isinstance(c, Guide_gravity)]
        return guides[-1] if guides else None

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
        for name, param in self.shown_ctrl_params.items():
            if name not in leave_out:
                unit = "" if param.value is None else param.unit
                parts.append(f"{name} = {format_value(param.value)} {unit}".rstrip())
        return " · ".join(parts)

    def __repr__(self) -> str:
        """Summarize the instrument as the tables of its parameters and its components.

        Each is also printed on its own, such as ``print(trex.instr_params)``, the components then
        without their lab-frame position and angles.
        """
        components = self.components.table(self.get_positions(), self.get_angles())
        return "\n\n".join(
            [
                f"{type(self).__name__} {self.name!r}",
                f"Control parameters:\n{self.shown_ctrl_params}",
                f"Instrument parameters (McStas):\n{self.instr_params}",
                f"Components, in the order of the beam (m, deg):\n{components}",
            ]
        )

    def __eq__(self, other: object) -> bool:  # also makes it unhashable: its components change
        if type(other) is not type(self):
            return False
        mine = (self.name, self._ctrl_params, self.components)
        return mine == (other.name, other._ctrl_params, other.components)
