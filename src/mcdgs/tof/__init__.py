"""The chopper cascade of an instrument, without its optics.

:mod:`.builder` builds it as a tof model and gives its disks as scippneutron disk choppers, with
the tof sample of a McStas sample that changes the energy of the neutrons from :mod:`.sample`,
and the pulse of an ISIS moderator from :mod:`.isis`;
:mod:`.acceptance` draws its chopper acceptance diagram, and gives the vertices of what each chopper
lets through, with scippneutron's chopper cascade;
:mod:`.time_distance` draws its time-distance diagram, from the tof model; and :mod:`.reader`
counts the neutrons of a tof run on any bins, such as those of a McStas monitor.

The names below are imported from here, ``from mcdgs.tof import build_tof``.
"""

from .acceptance import acceptance_diagram, acceptance_vertices, chopper_cascade
from .builder import build_tof, disk_chopper, distances_from_source, get_choppers, wavelength_band
from .reader import read_tof_maps
from .sample import inelastic_sample
from .time_distance import time_distance_diagram

__all__ = [
    "acceptance_diagram",
    "acceptance_vertices",
    "build_tof",
    "chopper_cascade",
    "disk_chopper",
    "distances_from_source",
    "get_choppers",
    "inelastic_sample",
    "read_tof_maps",
    "time_distance_diagram",
    "wavelength_band",
]
