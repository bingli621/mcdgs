"""Parameters shared by all instruments.

- :class:`Param` is a value with its unit and a comment. :class:`ParamDict` holds several by name,
  and ``print`` shows them as a table.
- The control parameters of an instrument are what a user sets. They are a frozen dataclass that
  extends :class:`CtrlParams`, whose fields are ``Annotated`` with their unit and comment.
- The McStas instrument parameters, ``instr_params``, are what a run may set. The instrument computes
  them from its control parameters, as a :class:`ParamDict`.

Components stay general: a component value that an instrument parameter provides is given as
the parameter's name, or an expression of them, as in McStas (``rotated: [0, "omega", 0]``).

Design parameters are the components' own values. How they are stored in a file belongs to
io/, and how McStas runs belongs to mcstas/.
"""

from dataclasses import dataclass, fields, replace
from typing import Any, NamedTuple, Self, get_type_hints

from .utils import format_table, format_value


class Param(NamedTuple):
    """A value, with its unit and a comment, both for display."""

    value: Any
    unit: str = ""
    comment: str = ""


class ParamDict(dict[str, Param]):
    """Parameters by name. ``print`` shows them as a table.

    Examples
    --------
    >>> params = ParamDict(omega=Param(30.0, "deg", "sample rotation"), mode=Param("FF"))
    >>> params["omega"].value
    30.0
    >>> params.numbers()
    {'omega': 30.0}
    >>> print(params)
    name    value    unit    comment
    ------  -------  ------  ---------------
    omega   30       deg     sample rotation
    mode    FF
    """

    def numbers(self) -> dict[str, float]:
        """Return the values that are numbers, by name.

        Only numbers can stand in a component's values; a string cannot. Those of the instrument
        parameters are the values to evaluate a component's expressions with, such as
        ``nu="nu_ps1"``.
        """
        return {name: p.value for name, p in self.items() if isinstance(p.value, int | float)}

    def __str__(self) -> str:
        rows = [(name, format_value(p.value), p.unit, p.comment) for name, p in self.items()]
        return format_table(("name", "value", "unit", "comment"), rows)


@dataclass(frozen=True)
class CtrlParams:
    """Base class of the control parameters of an instrument. ``print`` shows them as a table.

    A subclass is a frozen dataclass too. Each of its fields is declared as
    ``Annotated[type, unit, comment]``, with its default.

    Examples
    --------
    >>> from typing import Annotated
    >>> @dataclass(frozen=True)
    ... class DGSCtrlParams(CtrlParams):
    ...     ei: Annotated[float, "meV", "incident energy"] = 25.0
    >>> DGSCtrlParams(ei=12.0).to_dict()["ei"]
    Param(value=12.0, unit='meV', comment='incident energy')
    """

    def __new__(cls, *args: Any, **values: Any) -> Self:
        """Create the parameters, and remember which were given: see :attr:`given`."""
        params = super().__new__(cls)
        by_position = [f.name for f in fields(cls)][: len(args)]
        object.__setattr__(params, "_given", (*by_position, *values))  # the class is frozen
        return params

    @property
    def given(self) -> tuple[str, ...]:
        """Names of the parameters given when they were created, whatever their values.

        Examples
        --------
        >>> from mcdgs.instruments.trex.model import TRexCtrlParams
        >>> TRexCtrlParams(lambda0=None, rrm=0).given
        ('lambda0', 'rrm')
        """
        given: tuple[str, ...] = vars(self)["_given"]
        return given

    def updated(self, **values: Any) -> Self:
        """Return the parameters with new values, by name.

        Those :attr:`given` are the ones given before, and these.

        Examples
        --------
        >>> from mcdgs.instruments.trex.model import TRexCtrlParams
        >>> TRexCtrlParams(lambda0=3.0).updated(mode="RR").given
        ('lambda0', 'mode')
        """
        params = replace(self, **values)
        given = dict.fromkeys((*self.given, *values))  # each name once
        object.__setattr__(params, "_given", tuple(given))  # the class is frozen
        return params

    def to_dict(self) -> ParamDict:
        """Return the parameters by name, each with its value, unit and comment.

        Raises
        ------
        TypeError
            If a field is not declared as ``Annotated[type, unit, comment]``.
        """
        hints = get_type_hints(type(self), include_extras=True)
        params = ParamDict()
        for f in fields(self):
            notes: tuple[str, ...] = getattr(hints[f.name], "__metadata__", ())
            if len(notes) != 2:
                raise TypeError(f"{f.name}: declare it as Annotated[type, unit, comment]")
            unit, comment = notes
            params[f.name] = Param(getattr(self, f.name), unit, comment)
        return params

    def to_instr_params(self, *names: str) -> ParamDict:
        """Return the parameters that are McStas instrument parameters as they are.

        Parameters
        ----------
        *names:
            Their names, in the order the ``.instr`` file declares them.

        Returns
        -------
        :
            Those of :meth:`to_dict`, but a bool as 1 or 0, since McStas has none.
        """
        params = self.to_dict()
        return ParamDict(
            {
                name: p._replace(value=int(p.value)) if isinstance(p.value, bool) else p
                for name, p in ((name, params[name]) for name in names)
            }
        )

    def __str__(self) -> str:
        return str(self.to_dict())
