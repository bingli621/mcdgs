"""Convert an instrument to a nested dict: what its parameters file holds, in any format.

:func:`to_dict` gives the complete dict. It is a record for reading: nothing makes an instrument
from it.

Layout, for T-Rex::

    instrument: TRex          # the class
    name: TRex                # the McStas instrument name
    params:                   # each param: its value, unit and comment (its field's metadata)
      lambda0: {value: 2.0, unit: Å, comment: central wavelength}
      ...
    instr_params:             # the McStas instrument parameters, computed from the params
      bender_in: {value: 0, unit: '', comment: bender in = 1, out = 0}
      ...
    guide_1:                  # one section per component, in beam order
      component: Guide_gravity    # the class, of the McStas component of the same name
      w1: 0.089955                # its own parameters, every one but those left unset (None)
      ...
      at: [0, 0, 0]               # where it sits: McStas AT, ROTATED, RELATIVE
      rotated: [0, 0, 0]
      relative: arm_nboa
      position: [-0.002022816656807591, 0.0, 1.895927]  # in the lab frame
    ...

A component value that an instrument parameter provides is the parameter's name, or an
expression of them, as in McStas (``rotated: [0, b_rot, 0]``).
"""

from dataclasses import asdict, fields
from typing import Any

from mcdgs.core import Instrument

FILE_KEYS = ("instrument", "name", "params", "instr_params")  # the keys that are no component
PLACEMENT = ("at", "rotated", "relative")  # written last in a section, before the position


def to_dict(instrument: Instrument) -> dict[str, Any]:
    """Convert an instrument to its complete nested dict.

    Parameters
    ----------
    instrument:
        The instrument.

    Returns
    -------
    :
        The class name (``instrument``), ``name``, ``params``, ``instr_params`` and one section
        per component, in beam order.

    Raises
    ------
    ValueError
        If a component is named like a key of :data:`FILE_KEYS`: its section would replace it.
    """
    if clash := sorted(set(instrument.components) & set(FILE_KEYS)):
        raise ValueError(f"{clash[0]}: reserved name in a file; give the component another name")
    return {
        "instrument": type(instrument).__name__,
        "name": instrument.name,
        "params": _params_to_dict(instrument.params),
        "instr_params": {
            p.name: {"value": p.value, "unit": p.unit, "comment": p.comment}
            for p in instrument.instr_params
        },
        **_components_to_dict(instrument),
    }


# the params section


def _params_to_dict(params: Any) -> dict[str, dict[str, Any]]:
    """Convert a params dataclass to ``{name: {"value", "unit", "comment"}}``."""
    return {
        f.name: {
            "value": getattr(params, f.name),
            "unit": f.metadata["unit"],
            "comment": f.metadata["comment"],
        }
        for f in fields(params)
    }


# the component sections


def _components_to_dict(instrument: Instrument) -> dict[str, dict[str, Any]]:
    """Convert the components to sections, keyed by name, in beam order.

    Each section holds ``component``, the component's parameters and instance keywords (those
    left unset, ``None``, left out), ``at``, ``rotated``, ``relative``, and last its lab-frame
    ``position`` in m at the instrument's params. The name is the section's key, so it is
    not in the section.

    The placement comes after the component's own parameters on purpose, although the dataclass
    fields start with it (from ``Component``). That way a section reads as what the component
    is, then where it sits.
    """
    positions = instrument.positions()
    sections = {}
    for name, component in instrument.components.items():
        values = asdict(component)
        del values["name"]  # the key of the section
        placement = {key: values.pop(key) for key in PLACEMENT}  # moved last
        sections[name] = {
            "component": component.component_name,
            **{key: value for key, value in values.items() if value is not None},
            **placement,
            "position": positions[name],
        }
    return sections
