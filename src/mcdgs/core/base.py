"""Base class of every instrument.

An instrument is two things:

- its components, one attribute each, in beam order. The attribute name is the McStas instance
  name and the name a component's ``relative`` refers to.
- its control parameters, ``params``. This is a frozen dataclass, the class's ``params_class``,
  whose fields carry a unit and a comment in their metadata (see :func:`.params.param`).

``INSTRUMENTS`` maps every subclass's class name to the class. A parameters file's
``instrument:`` entry names one of them.

The io/ and mcstas/ layers rely only on what this base class provides: ``name``, ``params``,
``update_params``, ``components``, ``instr_params``, ``positions``, equality and the summary
(``repr``). ``add_components`` sets several components at once, in order.
``running_conditions`` and ``chopper_frequencies`` describe the settings of a run in one line,
such as the title of a figure. ``choppers`` gives the disk choppers, and ``upstream_guides`` the
guide in front of each.
"""

from collections.abc import Mapping
from dataclasses import asdict, fields, replace
from typing import Any

from .components import Component, Guide_gravity, NXdisk_chopper
from .geometry import place_absolute
from .params import InstrParam
from .utils import evaluate, format_value

INSTRUMENTS: dict[str, type["Instrument"]] = {}  # every subclass of Instrument by class name


class Instrument:
    """Base class of an instrument made of components.

    Where a component takes a number, or a list of numbers such as ``at`` and ``rotated``, it may
    instead be given the name of an instrument parameter, or an expression of them such as
    ``"-chi"``, as in McStas.

    Parameters
    ----------
    params:
        Control parameters, an instance of :attr:`params_class`.
        If ``None``, the defaults of :attr:`params_class` are used.

    Notes
    -----
    A subclass must:

    - set the class attributes :attr:`params_class` and :attr:`name`, and may set
      :attr:`summary`, what it is, such as ``"the cold chopper spectrometer at ESS"``, and
      :attr:`site`, where it is, such as ``"ESS"``;
    - create its components in ``__init__`` in beam order, after calling
      ``super().__init__(params)``. ``__init__`` must accept ``params`` as a keyword, since io/
      creates instruments with that argument only;
    - implement :attr:`instr_params`, if it has McStas instrument parameters.

    A subclass may also set :attr:`user_vars`, the McStas user variables of every neutron, such
    as ``(("double", "t_emit"),)``: a component's ``extend`` sets them and a ``Monitor_nD``
    records them.
    """

    params_class: type  # the frozen dataclass of the control parameters: a subclass sets it
    name: str  # the McStas instrument name: a subclass sets it (an instance may change its own)
    # what the instrument is, after its name in the header of the .instr file: a subclass sets it
    summary: str = ""
    # its %INSTRUMENT_SITE in the .instr file, such as "ESS": none, unless a subclass sets it
    site: str = ""
    # the McStas USERVARS, (C type, name) each: none, unless a subclass sets them
    user_vars: tuple[tuple[str, str], ...] = ()

    def __init_subclass__(cls, **kwargs: Any) -> None:
        """Register the subclass in ``INSTRUMENTS`` under its class name."""
        super().__init_subclass__(**kwargs)
        INSTRUMENTS[cls.__name__] = cls

    def __setattr__(self, attr: str, value: Any) -> None:
        """Set an attribute, naming a component after the attribute it is set on.

        Raises
        ------
        ValueError
            If ``value`` is a component and ``attr`` is already taken by something that is not
            a component: a method, a property or another attribute of the instrument (e.g.
            ``positions``, ``name``, ``_params``). The component would replace it.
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

    def __init__(self, params: Any | None = None) -> None:
        self._params = self.params_class() if params is None else params

    @property
    def params(self) -> Any:
        """Control parameters, an instance of :attr:`params_class`.

        They are frozen; use :meth:`update_params` to change them.
        """
        return self._params

    def update_params(self, **values: Any) -> None:
        """Change control parameters.

        Parameters
        ----------
        **values:
            New values by parameter name, e.g. ``update_params(ei=25)``.

        Raises
        ------
        TypeError
            If a name is not a field of :attr:`params_class`.
        """
        self._params = replace(self._params, **values)

    @property
    def instr_params(self) -> list[InstrParam]:
        """McStas instrument parameters, computed from :attr:`params`.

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

    def add_components(self, components: Mapping[str, Component]) -> None:
        """Set components as attributes under their names, keeping their order.

        Parameters
        ----------
        components:
            Components by name, in beam order, such as the pieces of a guide.
        """
        for name, component in components.items():
            setattr(self, name, component)

    def positions(self) -> dict[str, list[float]]:
        """Compute the position of every component in the lab frame.

        Returns
        -------
        :
            ``[x, y, z]`` in m by component name, at the current angles. Values are rounded to
            1 nm so that rotation noise reads ``0.0``, never ``-0.0``.
        """
        placed = place_absolute(self.components, self.numeric_instr_params())
        return {name: (position.round(9) + 0.0).tolist() for name, (position, _) in placed.items()}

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
        chopper:
            The disk chopper.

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

        The tables show the params, the McStas instrument parameters, and the components in beam
        order with their placement and lab-frame position. A component's own ``repr`` shows its
        values.
        """
        from tabulate import tabulate  # only when printed: importing does not need it

        values = asdict(self._params)
        params = [
            (f.name, format_value(values[f.name]), f.metadata["unit"], f.metadata["comment"])
            for f in fields(self._params)
        ]
        instr_params = [
            (p.name, format_value(p.value), p.unit, p.comment) for p in self.instr_params
        ]
        positions = self.positions()
        components = []
        for name, c in self.components.items():
            where = (
                format_value(c.at),
                format_value(c.rotated),
                c.relative or "-",
                format_value(positions[name]),
            )
            components.append((name, c.component_name, *where))
        return "\n".join(
            [
                f"{type(self).__name__} {self.name!r}",
                "",
                "Params:",
                tabulate(params, ("param", "value", "unit", "comment"), disable_numparse=True),
                "",
                "Instrument parameters (McStas):",
                tabulate(instr_params, ("name", "value", "unit", "comment"), disable_numparse=True),
                "",
                "Components, in the order of the beam (m, deg):",
                tabulate(
                    components, ("name", "component", "at", "rotated", "relative", "position")
                ),
            ]
        )

    def __eq__(self, other: object) -> bool:  # also makes it unhashable: its components change
        if type(other) is not type(self):
            return False
        mine = (self.name, self._params, self.components)
        return mine == (other.name, other._params, other.components)
