"""Base class of every component."""

import re
from collections.abc import Mapping
from dataclasses import dataclass, field, fields
from typing import Any, ClassVar, NamedTuple

from mcdgs.core.utils import format_table, format_value, rounded


class Placement(NamedTuple):
    """Where a component sits, as McStas places it: AT and ROTATED, each with its RELATIVE.

    A reference is the name of a component, or ``None`` for the lab frame.
    """

    at: list[float | str]
    at_relative: str | None
    rotated: list[float | str]
    rotated_relative: str | None

    def to_dict(self) -> dict[str, Any]:
        """Return the values by name, with one ``relative`` if both references are the same.

        Returns
        -------
        :
            ``at``, ``rotated`` and ``relative`` when ``at`` and ``rotated`` are relative to the
            same component (or both to the lab frame, ``None``), else the four fields.
        """
        if self.at_relative == self.rotated_relative:
            return {"at": self.at, "rotated": self.rotated, "relative": self.at_relative}
        return self._asdict()

    def rounded(self) -> "Placement":
        """Return the placement with ``at`` and ``rotated`` as :func:`.utils.rounded` gives them."""
        return self._replace(at=rounded(self.at), rotated=rounded(self.rotated))

    def to_row(self) -> list[str]:
        """Return the text of each field, for a table; ``"-"`` is the lab frame."""
        return ["-" if value is None else format_value(value) for value in self.rounded()]


@dataclass(kw_only=True, repr=False)  # repr: its own, below; each subclass keeps it
class Component:
    """Base class of a McStas component.

    A subclass is named after the McStas component it stands for (``Slit``, ``NXdisk_chopper``,
    ...). Its fields are its McStas parameters, plus the instance keywords below. A component
    class is one McStas component, so its name says what to build. It is subclassed further only
    by the class of a McStas component that extends it, with all of its parameters, as
    ``Polygon_ESS_butterfly`` extends ``ESS_butterfly``. A value an instrument needs that McStas
    does not take belongs to the instrument.

    Parameters
    ----------
    name:
        McStas instance name, and the name a ``relative`` refers to. If ``None``, it is unset.
    at:
        Position (x, y, z) in m, relative to :attr:`at_relative`, as McStas AT.
    rotated:
        Rotation (about x, y, z) in deg, relative to :attr:`rotated_relative`, as McStas ROTATED.
    relative:
        Shorthand, for input only: name of the component that ``at`` and ``rotated`` are both
        relative to, unless :attr:`at_relative` or :attr:`rotated_relative` is set apart. If
        ``None``, they are absolute (lab frame). Read :attr:`at_relative` and
        :attr:`rotated_relative`, never ``relative``.
    _at_reference:
        Protected: set it through :attr:`at_relative`. Name of the component that ``at`` alone
        is relative to (McStas AT ... RELATIVE). If ``None``, ``relative`` is used.
    _rotated_reference:
        Protected: set it through :attr:`rotated_relative`. Name of the component that
        ``rotated`` alone is relative to (McStas ROTATED ... RELATIVE). If ``None``,
        ``relative`` is used.
    when:
        Condition under which the component acts, a C expression (McStas WHEN, without the
        keyword or brackets). If ``None``, it always acts.
    group:
        Name of the McStas GROUP the component belongs to. If ``None``, it is in none.
    jump:
        McStas JUMP, without the keyword: a target and its condition, such as
        ``"myself ITERATE 5"``. If ``None``, there is no jump.
    split:
        Number of times each neutron is repeated on reaching the component (McStas SPLIT), or
        an expression of instrument parameters. If ``None``, it is not split.
    extend:
        C code run after the component (McStas EXTEND, without the brackets). If ``None``,
        there is none.

    Attributes
    ----------
    KEYWORDS:
        The fields that are McStas instance keywords, not McStas parameters.
    component_name:
        McStas component, the name of the class.

    Notes
    -----
    ``name`` is not compared, and ``component_name`` is not a field, so it is neither saved nor
    compared.

    A field typed to take a ``str`` as well as a number (``at``, ``rotated``, ``split``, and
    some of a subclass's) may be given an instrument parameter's name, or an expression of them,
    instead of a number, as in McStas. Other fields take numbers only. A component does not know
    which of its values a run sets: the instrument declares its instrument parameters.

    A McStas string parameter is a plain ``str`` (``sector="W"``), never one in C quotes: the
    McStas builder adds the quotes. A string parameter that McStas leaves unset (``"NULL"``) is
    ``None``, which the builder writes as McStas's ``"NULL"``.

    A component does not know the file it came from. A value that follows from its own values is
    computed when used; one that depends on other components is left to the instrument.

    A subclass that computes McStas parameters overrides :meth:`mcstas_parameters` and adds them
    to ``super()``'s. It computes them from its own values, never from numbers of its own. The
    fields it computes from stay in the result; the builder leaves out those McStas does not
    know.
    """

    KEYWORDS: ClassVar[tuple[str, ...]] = (
        "name",
        "at",
        "rotated",
        "relative",
        "_at_reference",
        "_rotated_reference",
        "when",
        "group",
        "jump",
        "split",
        "extend",
    )

    name: str | None = field(default=None, compare=False)
    # placement
    at: list[float | str] = field(default_factory=lambda: [0, 0, 0])
    rotated: list[float | str] = field(default_factory=lambda: [0, 0, 0])
    relative: str | None = None
    _at_reference: str | None = None
    _rotated_reference: str | None = None
    # mcstas keywords
    when: str | None = None
    group: str | None = None
    jump: str | None = None
    split: int | str | None = None
    extend: str | None = None

    @property
    def component_name(self) -> str:
        """McStas component, the name of the class."""
        return type(self).__name__

    @property
    def at_relative(self) -> str | None:
        """Name of the component that ``at`` is relative to.

        The one set for ``at`` alone, else ``relative``; ``None`` is the lab frame. Setting it
        sets it for ``at`` alone; setting ``None`` makes ``at`` follow ``relative`` again.
        """
        return self._at_reference if self._at_reference is not None else self.relative

    @at_relative.setter
    def at_relative(self, reference: str | None) -> None:
        self._at_reference = reference

    @property
    def rotated_relative(self) -> str | None:
        """Name of the component that ``rotated`` is relative to.

        The one set for ``rotated`` alone, else ``relative``; ``None`` is the lab frame. Setting
        it sets it for ``rotated`` alone; setting ``None`` makes ``rotated`` follow ``relative``
        again.
        """
        return self._rotated_reference if self._rotated_reference is not None else self.relative

    @rotated_relative.setter
    def rotated_relative(self, reference: str | None) -> None:
        self._rotated_reference = reference

    def names_used(self) -> set[str]:
        """Return every name in its values, those of the instrument parameters it uses among them.

        These are the words of its strings, such as ``bender_in`` in ``when="bender_in==1"``, also
        of those in its lists and dicts.
        """
        names: set[str] = set()
        values: list[Any] = [getattr(self, f.name) for f in fields(self) if f.name != "name"]
        while values:
            value = values.pop()
            if isinstance(value, str):
                names.update(re.findall(r"[A-Za-z_]\w*", value))
            elif isinstance(value, Mapping):
                values.extend(value.values())
            elif isinstance(value, list | tuple):
                values.extend(value)
        return names

    def placement(self) -> Placement:
        """Return where the component sits. The references are as read, whichever way they were set."""
        return Placement(self.at, self.at_relative, self.rotated, self.rotated_relative)

    def mcstas_parameters(self) -> dict[str, Any]:
        """Return the McStas parameters of the component.

        Returns
        -------
        :
            Values by McStas parameter name: every field except the instance keywords
            (:attr:`KEYWORDS`), which McStas takes as the instance name, AT, ROTATED, ... instead.
        """
        names = [f.name for f in fields(self) if f.name not in self.KEYWORDS]
        return {name: getattr(self, name) for name in names}

    def __repr__(self) -> str:
        """Show the name, the McStas component and its values as a table, one row per field.

        The placement (:meth:`placement`) comes first and is always shown; the other instance
        keywords only when they are set. The protected fields behind the references are not
        shown.
        """
        title = self.component_name if self.name is None else f"{self.name} ({self.component_name})"
        placement = self.placement().rounded().to_dict()
        exclude = {"name", "relative", *placement}  # relative: only as placement gives it
        keywords = {  # the other instance keywords, when set
            key: getattr(self, key)
            for key in self.KEYWORDS
            if key not in exclude and not key.startswith("_") and getattr(self, key) is not None
        }
        shown = placement | keywords | self.mcstas_parameters()
        rows = [(key, format_value(value)) for key, value in shown.items()]
        return f"{title}:\n{format_table(('parameter', 'value'), rows)}"
