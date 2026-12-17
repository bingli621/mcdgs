"""Instrument files: an adapter around the entities of core/, which imports nothing from here.

:func:`.save` writes any instrument to a YAML parameters file, a record for reading only.
"""

from .yaml_io import save

__all__ = ["save"]
