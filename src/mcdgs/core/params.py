"""Parameters shared by all instruments.

- :class:`Param` is one parameter: its name, value, unit and comment. :class:`ParamDict` holds
  several by name, and ``print`` shows them as a table.
- The control parameters of an instrument are what a user sets. They are a frozen dataclass that
  extends :class:`BaseCtrlParams`, whose fields :func:`param` declares.
  :meth:`BaseCtrlParams.to_dict` gives them as a :class:`ParamDict`.
- The McStas instrument parameters, ``instr_params``, are what a run may set. The instrument computes
  them from its control parameters, as a :class:`ParamDict`.

Components stay general: a component value that an instrument parameter provides is given as
the parameter's name, or an expression of them, as in McStas (``rotated: [0, "omega", 0]``).

Design parameters are the components' own values. How they are stored in a file belongs to
io/, and how McStas runs belongs to mcstas/.
"""

from collections.abc import Iterable
from dataclasses import dataclass, field, fields
from typing import Any

from .utils import format_table, format_value


@dataclass(frozen=True)
class Param:
    """A parameter, with what a table or a file shows of it.

    Parameters
    ----------
    name:
        Name: for an instrument parameter, that of McStas.
    value:
        Value: for an instrument parameter, its default in a run.
    unit:
        Unit, for display.
    comment:
        Description, for display.
    """

    name: str
    value: Any = None
    unit: str = ""
    comment: str = ""


class ParamDict(dict[str, Param]):
    """Parameters by name. ``print`` shows them as a table.

    Parameters
    ----------
    params:
        The parameters, in their order.

    Examples
    --------
    >>> params = ParamDict([Param("omega", 30.0, "deg", "sample rotation"), Param("mode", "FF")])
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

    def __init__(self, params: Iterable[Param] = ()) -> None:
        super().__init__({param.name: param for param in params})

    def numbers(self) -> dict[str, float]:
        """Return the values that are numbers, by name.

        Only numbers can stand in a component's values; a string cannot. Those of the instrument
        parameters are the values to evaluate a component's expressions with, such as
        ``nu="nu_ps1"``.
        """
        return {name: p.value for name, p in self.items() if isinstance(p.value, int | float)}

    def __str__(self) -> str:
        rows = [(p.name, format_value(p.value), p.unit, p.comment) for p in self.values()]
        return format_table(("name", "value", "unit", "comment"), rows)


@dataclass(frozen=True)
class BaseCtrlParams:
    """Base class of the control parameters of an instrument. ``print`` shows them as a table.

    A subclass is a frozen dataclass too, and declares its fields with :func:`param`.
    """

    def to_dict(self) -> ParamDict:
        """Return the parameters by name, each with its value, unit and comment."""
        return ParamDict(Param(f.name, getattr(self, f.name), **f.metadata) for f in fields(self))

    def __str__(self) -> str:
        return str(self.to_dict())


def param(default: Any, unit: str, comment: str) -> Any:
    """Declare a field of the control parameters of an instrument.

    Parameters
    ----------
    default:
        Default value.
    unit:
        Unit, stored in the field's metadata.
    comment:
        Description, stored in the field's metadata.

    Returns
    -------
    :
        A dataclass field to assign in the class body. It is typed ``Any``, as
        ``dataclasses.field`` is, so that a type checker accepts it as the field's default.

    Examples
    --------
    >>> from dataclasses import dataclass
    >>> @dataclass(frozen=True)
    ... class CtrlParams(BaseCtrlParams):
    ...     ei: float = param(25.0, "meV", "incident energy")
    >>> CtrlParams(ei=12.0).to_dict()["ei"]
    Param(name='ei', value=12.0, unit='meV', comment='incident energy')
    """
    return field(default=default, metadata={"unit": unit, "comment": comment})
