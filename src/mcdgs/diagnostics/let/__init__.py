"""The diagnostics of LET, one module per page of its documentation.

In the order of the beam, which is also the order of :data:`PAGES`:

1. :mod:`.overview`: the printout, the instrument file and the drawings of LET.
2. :mod:`.source`: the source, at the entrance of the shutter.
3. :mod:`.choppers`: each disk, and the acceptance diagrams of the cascade.
4. :mod:`.time_distance`: the time-distance diagrams.
5. :mod:`.neutrons_on_sample`: the neutrons at the sample position.
6. :mod:`.masked_source`: the plain and the masked source, at the sample monitor.
"""

# the modules of the pages, in the order above, with the folder of docs/instruments/let/figures/
# each writes to: pixi run docs-diagnostics runs them one after the other
PAGES: tuple[tuple[str, str], ...] = (
    ("overview", "overview"),
    ("source", "source"),
    ("choppers", "choppers"),
    ("time_distance", "time-distance"),
    ("neutrons_on_sample", "neutrons-on-sample"),
    ("masked_source", "masked-source"),
)
