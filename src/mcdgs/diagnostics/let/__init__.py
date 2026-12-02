"""The diagnostics of LET, one module per page of its documentation.

In the order of the beam, which is also the order of :data:`PAGES`:

1. :mod:`.overview`: the printout, the instrument file and the drawings of LET.
2. :mod:`.source`: the source, at the entrance of the shutter.
"""

# the modules of the pages, in the order above, with the folder of docs/instruments/let/figures/
# each writes to: pixi run docs-diagnostics runs them one after the other
PAGES: tuple[tuple[str, str], ...] = (
    ("overview", "overview"),
    ("source", "source"),
)
