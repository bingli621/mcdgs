"""The instruments, one package each.

Each is an Instrument subclass (core/) with its own components and parameters.

To add an instrument, add a package here like trex/, and import and export its class below.
"""

from .cspec.model import CSPEC
from .let.model import LET
from .simple_dgs.model import SimpleDGS
from .trex.model import TRex

__all__ = ["CSPEC", "LET", "SimpleDGS", "TRex"]
