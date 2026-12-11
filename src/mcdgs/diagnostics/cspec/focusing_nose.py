"""The focusing nose of CSPEC, the end of the guide exchanger, drawn from the side and from above.

:func:`main` draws the end of :class:`.CSPEC` with ``focused`` 1 with McStasScript's
``show_instrument``, which runs mcdisplay, from z = 158.6 to 160.0 m, and joins two views side by
side:

- from the side, z along the beam and y up, from -0.45 to -0.395 m: the mirrors of the first
  optic, which focuses in y;
- from above, z along the beam and x across it, from 0.33 to 0.36 m: the mirrors of the second
  optic, which focuses in x.

mcdisplay draws every component, whatever its ``WHEN``, so the unfocused guide ``guide_10_01``
is left out, and so are the detector panels, which would cover the end of the guide. The figure
is ``cspec_focusing_nose.png``. Run the module for it::

    pixi run python -m mcdgs.diagnostics.cspec.focusing_nose
"""

import tempfile
from pathlib import Path

import matplotlib.pyplot as plt

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.drawing import draw_instrument
from mcdgs.instruments.cspec.detectors import detector_panels
from mcdgs.instruments.cspec.model import CSPEC, Params
from mcdgs.mcstas import build_mcstas

NAME = "cspec_focusing_nose"
Z_LIMITS = (158.6, 160.0)  # m, along the beam: from the end of W03-09-02 to the sample
# the two views, by projection: their title and their limits across the beam, in m
VIEWS = {
    "zy": ("from the side: z along the beam, y up", (-0.45, -0.395)),
    "zx": ("from above: z along the beam, x across it", (0.33, 0.36)),
}


# --8<-- [start:instrument]
def define_instrument() -> CSPEC:
    """Return the instrument of this diagnostic: :class:`.CSPEC` with the focusing nose alone.

    The unfocused guide and the detector panels are taken out, so that the drawing shows the
    nose.
    """
    params = Params(focused=True)  # the focusing nose in the guide exchanger
    cspec = CSPEC(params=params)
    del cspec.guide_10_01  # the unfocused guide, drawn whatever focused is
    for name in detector_panels():  # they would cover the end of the guide
        delattr(cspec, name)
    return cspec


# --8<-- [end:instrument]


def main(out: Path | None = None) -> list[Path]:
    """Draw the focusing nose from the side and from above, side by side.

    Parameters
    ----------
    out:
        Folder of the figure. If ``None``, ``cspec_focusing_nose`` in the results folder of
        :meth:`.Workspace.find`.

    Returns
    -------
    :
        The path of the figure.
    """
    mcstas_instr = build_mcstas(define_instrument())  # in the build folder of CSPEC
    folder = cli.output_folder(out, NAME, CSPEC.name)
    fig, axes = plt.subplots(1, 2, figsize=(16, 6.5))  # 4:3 views, with their titles
    with tempfile.TemporaryDirectory() as views_folder:  # each view, before they are joined
        for ax, (projection, (title, across)) in zip(axes, VIEWS.items(), strict=True):
            view = draw_instrument(
                mcstas_instr,
                Path(views_folder) / f"{projection}.png",
                dpi=150,
                equal_aspect=False,  # the nose is 0.75 m long and a few cm across
                projection=projection,
                limits=[*Z_LIMITS, *across],
                width=800,
                height=600,
            )
            plt.close(plt.gcf())  # the figure of the view, saved: the current one
            ax.imshow(plt.imread(view))
            ax.set_title(title)
            ax.axis("off")
    fig.tight_layout()
    return [cli.save_figure(fig, folder / f"{NAME}.png")]


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
