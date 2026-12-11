"""The two ends of the CSPEC guide exchanger, drawn from the side and from above.

:func:`main` draws the end of :class:`.CSPEC`, with ``focused`` 1 and with ``focused`` 0, with
McStasScript's ``show_instrument``, which runs mcdisplay, from z = 158.6 to 160.0 m, and joins two
views side by side for each:

- from the side, z along the beam and y up, from -0.45 to -0.395 m: with the nose, the mirrors of
  the first optic, which focuses in y;
- from above, z along the beam and x across it, from 0.3175 to 0.3725 m, as wide as from the side:
  with the nose, the mirrors of the second optic, which focuses in x.

mcdisplay draws every component, whatever its ``WHEN``, so the other end is left out, and so are
the detector panels, which would cover the end of the guide. The figures are
``cspec_focusing_nose.png`` and ``cspec_unfocused_guide.png``. Run the module for them::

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
# the figure of each end, by focused
FIGURES = {True: "cspec_focusing_nose", False: "cspec_unfocused_guide"}
Z_LIMITS = (158.6, 160.0)  # m, along the beam: from the end of W03-09-02 to the sample
# the two views, by projection: their title and their limits across the beam, in m, both 55 mm
# wide and centered on the beam axis, at y = -0.4224 m and x = 0.343 to 0.347 m
VIEWS = {
    "zy": ("from the side: z along the beam, y up", (-0.45, -0.395)),
    "zx": ("from above: z along the beam, x across it", (0.3175, 0.3725)),
}


# --8<-- [start:instrument]
def define_instrument(focused: bool = True) -> CSPEC:
    """Return the instrument of this diagnostic: :class:`.CSPEC` with one end of the exchanger.

    The other end and the detector panels are taken out, so that the drawing shows this one.

    Parameters
    ----------
    focused:
        The focusing nose if ``True``, the unfocused guide W03-10-01 if ``False``.
    """
    params = Params(focused=focused)  # the end in the guide exchanger
    cspec = CSPEC(params=params)
    if focused:  # the other end, drawn whatever focused is
        del cspec.guide_10_01
    else:
        del cspec.nose_vertical
        del cspec.nose_horizontal
    for name in detector_panels():  # they would cover the end of the guide
        delattr(cspec, name)
    return cspec


# --8<-- [end:instrument]


def main(out: Path | None = None) -> list[Path]:
    """Draw the focusing nose and the unfocused guide, each from the side and from above.

    Parameters
    ----------
    out:
        Folder of the figures. If ``None``, ``cspec_focusing_nose`` in the results folder of
        :meth:`.Workspace.find`.

    Returns
    -------
    :
        The paths of the figures, the nose first.
    """
    folder = cli.output_folder(out, NAME, CSPEC.name)
    return [draw_end(focused, folder / f"{FIGURES[focused]}.png") for focused in FIGURES]


def draw_end(focused: bool, path: Path) -> Path:
    """Draw one end of the guide exchanger from the side and from above, side by side.

    Parameters
    ----------
    focused:
        The focusing nose if ``True``, the unfocused guide if ``False``.
    path:
        The file of the figure.

    Returns
    -------
    :
        The path of the figure.
    """
    mcstas_instr = build_mcstas(define_instrument(focused))  # in the build folder of CSPEC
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
    return cli.save_figure(fig, path)


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
