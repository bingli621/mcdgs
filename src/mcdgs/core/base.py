"""Base class of every instrument.

An instrument is two things:

- its components, one attribute each, in beam order. The attribute name is the McStas instance
  name and the name a component's ``relative`` refers to.
- its control parameters, ``ctrl_params``. This is a frozen dataclass, whose fields carry a unit and
  a comment in their metadata (see :func:`.params.param`).

The io/ and mcstas/ layers rely only on what this base class provides: ``name``, ``ctrl_params``,
``update_ctrl_params``, ``components``, ``instr_params``, ``get_positions``, equality and the
summary (``repr``). ``append_components`` sets several components at once at the end of the beam,
``insert_components_after`` after another component, ``remove_components`` takes several out, and
``get_components`` gives those of a stretch of the beam. ``running_conditions`` and
``chopper_frequencies`` describe the settings of a run in one line, such as the title of a figure.
``choppers`` gives the disk choppers, and ``upstream_guides`` the guide in front of each.
"""

from collections.abc import Mapping
from dataclasses import asdict, fields, replace
from typing import Any

from .components import Component, Guide_gravity, NXdisk_chopper
from .geometry import place_absolute
from .params import InstrParam
from .utils import evaluate, format_value


class Instrument:
    """Base class of an instrument made of components.

    Where a component takes a number, or a list of numbers such as ``at`` and ``rotated``, it may
    instead be given the name of an instrument parameter, or an expression of them such as
    ``"-chi"``, as in McStas.

    Parameters
    ----------
    ctrl_params:
        Control parameters, a frozen dataclass.

    Notes
    -----
    A subclass must:

    - set the class attributes :attr:`name`, :attr:`summary`, what it is, such as ``"the cold
      chopper spectrometer at ESS"``, and :attr:`facility`, where it is, unless their defaults
      are right;
    - create its components in ``__init__`` in beam order, after calling
      ``super().__init__(ctrl_params)``;
    - implement :attr:`instr_params`, if it has McStas instrument parameters.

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

    def __setattr__(self, attr: str, value: Any) -> None:
        """Set an attribute, naming a component after the attribute it is set on.

        Raises
        ------
        ValueError
            If ``value`` is a component and ``attr`` is already taken by something that is not
            a component: a method, a property or another attribute of the instrument (e.g.
            ``components``, ``name``, ``_ctrl_params``). The component would replace it.
        """
        if isinstance(value, Component):
            current = vars(self).get(attr)
            taken = hasattr(type(self), attr) or not isinstance(current, Component | None)
            if taken:
                raise ValueError(
                    f"{attr}: reserved name, already used by {type(self).__name__}; "
                    "give the component another name"
                )
            value.name = attr
        super().__setattr__(attr, value)

    def __init__(self, ctrl_params: Any) -> None:
        self._ctrl_params = ctrl_params

    @property
    def ctrl_params(self) -> Any:
        """Control parameters, a frozen dataclass.

        They are frozen; use :meth:`update_ctrl_params` to change them.
        """
        return self._ctrl_params

    def update_ctrl_params(self, **values: Any) -> None:
        """Change control parameters.

        Parameters
        ----------
        **values:
            New values by parameter name, e.g. ``update_ctrl_params(ei=25)``.

        Raises
        ------
        TypeError
            If a name is not a field of :attr:`ctrl_params`.
        """
        self._ctrl_params = replace(self._ctrl_params, **values)

    @property
    def instr_params(self) -> list[InstrParam]:
        """McStas instrument parameters, computed from :attr:`ctrl_params`.

        There are none here: a subclass that has them implements this.
        """
        return []

    @property
    def components(self) -> dict[str, Component]:
        """Components by name, in beam order.

        These are the attributes that hold a component, in the order ``__init__`` first sets
        them. An attribute set to ``None`` is left out.
        """
        return {n: v for n, v in vars(self).items() if isinstance(v, Component)}

    def get_components(
        self, *, after: str | None = None, before: str | None = None
    ) -> dict[str, Component]:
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
            if name is not None and name not in components:
                raise ValueError(f"{self.name} has no component {name!r}")
        start = 0 if after is None else names.index(after) + 1
        stop = None if before is None else names.index(before)
        return {name: components[name] for name in names[start:stop]}

    def append_components(self, components: Mapping[str, Component]) -> None:
        """Set components as attributes under their names, after those there are, in their order.

        Parameters
        ----------
        components:
            Components by name, in beam order, such as the pieces of a guide.

        Raises
        ------
        ValueError
            If a name is already that of a component; none is then set. To replace a component, in
            its place, set its attribute.
        """
        if taken := [name for name in components if name in self.components]:
            raise ValueError(f"{self.name} already has the components {taken}")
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
            If the instrument has no component ``name``, or already has one of ``components``;
            none is then set.
        """
        downstream = self.get_components(after=name)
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
            If a name is not that of a component; none is then removed.
        """
        if missing := [name for name in names if name not in self.components]:
            raise ValueError(f"{self.name} has no components {missing}")
        for name in names:
            delattr(self, name)

    def get_positions(self) -> dict[str, list[float]]:
        """Compute the position of every component in the lab frame.

        Returns
        -------
        :
            ``[x, y, z]`` in m by component name, at the current angles. Values are rounded to
            1 nm so that rotation noise reads ``0.0``, never ``-0.0``.
        """
        placed = place_absolute(self.components, self.numeric_instr_params())
        return {name: (position.round(9) + 0.0).tolist() for name, (position, _) in placed.items()}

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
        if name not in self.components:
            raise ValueError(f"{self.name} has no component {name!r}")
        return self.get_positions()[name]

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

    @property
    def upstream_guides(self) -> dict[str, Guide_gravity | None]:
        """The guide in front of each disk chopper, on the source side, by chopper name.

        Returns
        -------
        :
            One entry per :class:`.NXdisk_chopper` in :attr:`components`, in beam order: the
            chopper's name, and the last :class:`.Guide_gravity` before it in
            :attr:`components`, or ``None`` if there is none.
        """
        guides: dict[str, Guide_gravity | None] = {}
        last: Guide_gravity | None = None
        for name, component in self.components.items():
            if isinstance(component, Guide_gravity):
                last = component
            elif isinstance(component, NXdisk_chopper):
                guides[name] = last
        return guides

    def tof_slit_edges(self, name: str, chopper: NXdisk_chopper) -> list[float]:
        """Return the slit edges tof takes for a disk chopper, which follows the beam axis.

        Its own, ``slit_edges``. A subclass may give others for a disk whose slits are not on
        the beam axis, such as the resolution choppers of LET, which have one slit for each
        channel of a double funnel.

        Parameters
        ----------
        name:
            The name of the disk chopper.

        Returns
        -------
        :
            Opening and closing edge of each slit from the disk's zero mark, in pairs, in deg.
        """
        return list(chopper.slit_edges)

    def chopper_frequencies(self, prefix: str = "") -> dict[str, float]:
        """Return the signed frequency of the disk choppers whose names start with ``prefix``.

        Parameters
        ----------
        prefix:
            Start of the chopper names, such as ``"ps"``. ``""`` takes every disk chopper.

        Returns
        -------
        :
            ``nu`` in Hz by chopper name, in beam order, at the current parameters: the sign is
            the sense of rotation, as in McStas.
        """
        params = self.numeric_instr_params()
        return {
            name: float(evaluate(chopper.nu, params))
            for name, chopper in self.choppers.items()
            if name.startswith(prefix)
        }

    def running_conditions(self) -> str:
        """Describe the settings of the instrument in one line, such as the title of a figure.

        The instrument's name. A subclass adds what sets its run, such as its control
        parameters and the frequencies of its choppers (:meth:`chopper_frequencies`).

        Returns
        -------
        :
            The description, its parts joined by ``" · "``.
        """
        return self.name

    def numeric_instr_params(self) -> dict[str, float]:
        """Return the McStas instrument parameters that are numbers, by name.

        Only numbers can stand in a component's values; a string parameter cannot. These are
        the values to evaluate a component's expressions with, such as ``nu="nu_ps1"``.

        Returns
        -------
        :
            Value by McStas name.
        """
        return {p.name: p.value for p in self.instr_params if isinstance(p.value, int | float)}

    def __repr__(self) -> str:
        """Summarize the instrument as tables.

        The tables show the control parameters, the McStas instrument parameters, and the components
        in beam order with their placement and lab-frame position. A component's own ``repr`` shows
        its values.
        """
        from tabulate import tabulate  # only when printed: importing does not need it

        values = asdict(self._ctrl_params)
        params = [
            (f.name, format_value(values[f.name]), f.metadata["unit"], f.metadata["comment"])
            for f in fields(self._ctrl_params)
        ]
        instr_params = [
            (p.name, format_value(p.value), p.unit, p.comment) for p in self.instr_params
        ]
        positions = self.get_positions()
        components = []
        for name, c in self.components.items():
            # four fixed columns, whether or not the references differ; "-": the lab frame
            where = [c.at, c.at_relative or "-", c.rotated, c.rotated_relative or "-"]
            components.append(
                (name, c.component_name, *map(format_value, where), format_value(positions[name]))
            )
        return "\n".join(
            [
                f"{type(self).__name__} {self.name!r}",
                "",
                "Control parameters:",
                tabulate(params, ("param", "value", "unit", "comment"), disable_numparse=True),
                "",
                "Instrument parameters (McStas):",
                tabulate(instr_params, ("name", "value", "unit", "comment"), disable_numparse=True),
                "",
                "Components, in the order of the beam (m, deg):",
                tabulate(
                    components,
                    ("name", "component", "at", "at_relative", "rotated", "rotated_relative")
                    + ("position",),
                ),
            ]
        )

    def __eq__(self, other: object) -> bool:  # also makes it unhashable: its components change
        if type(other) is not type(self):
            return False
        mine = (self.name, self._ctrl_params, self.components)
        return mine == (other.name, other._ctrl_params, other.components)
