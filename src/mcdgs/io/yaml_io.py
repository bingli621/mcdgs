"""YAML parameters files; the only module that knows YAML.

A parameters file is a record of an instrument, for reading only: :func:`save` writes one, and
nothing loads it back. It holds the nested dict of :mod:`.dict_io` (whose docstring shows the
layout), for any :class:`.Instrument`.

Each instrument keeps the file of its default as a reference; for T-Rex,
instruments/trex/params.yaml (``PARAMS_FILE``).

Files are UTF-8 (a unit such as ``Å`` is written as it is), in the order of the dict, with the
innermost lists and dicts on one line (``at: [0, 0, 1.0]``,
``lambda0: {value: 2.0, unit: Å, comment: central wavelength}``).
"""

from pathlib import Path

import yaml

from mcdgs.core import Instrument

from .dict_io import to_dict


def save(instrument: Instrument, path: str | Path) -> None:
    """Save the complete parameters file of an instrument, as YAML.

    The file names the class and holds the params, the McStas instrument parameters and every
    component. Keys keep their order, and the innermost lists and dicts are written on one
    line, however long.

    Parameters
    ----------
    instrument:
        The instrument.
    path:
        The file, overwritten if it exists.

    Raises
    ------
    ValueError
        As :func:`.to_dict`; a file that exists is then left as it was.
    """
    data = to_dict(instrument)
    with open(path, "w", encoding="utf-8") as f:
        yaml.safe_dump(
            data,
            f,
            sort_keys=False,
            default_flow_style=None,
            allow_unicode=True,
            width=float("inf"),  # never wrapped
        )
