"""The choppers of LET: a picture of each disk, and the acceptance diagram of the cascade.

:func:`main` writes, at the default control parameters:

- ``<name>.svg``: scippneutron's drawing of each disk as built, from :func:`.get_choppers`, such
  as ``ps1.svg``: each resolution chopper with its two slits;
- ``let_acceptance.png``: the chopper acceptance diagram over the band of the source, the widest
  band, 0.1 to 10 Å, from :func:`.acceptance_diagram`;
- ``let_acceptance_de_1.1.png``: the same over the band of LET_vanad.instr, ``de`` = ``FILE_DE``.

The pulse of the diagram runs from 0 to ``EMISSION_TIME``, by when the moderator has emitted
99.9 % of its neutrons: the moderator of LET has no pulse length, its pulse tails off over ms. It
needs only mcdgs and scippneutron. Run the module for them::

    pixi run python -m mcdgs.diagnostics.let.choppers --out docs/instruments/let/figures/choppers
"""

from pathlib import Path

from mcdgs.diagnostics import cli
from mcdgs.instruments.let.model import LET, Params
from mcdgs.instruments.let.sources import EMISSION_TIME, FILE_DE
from mcdgs.tof import acceptance_diagram, get_choppers


# --8<-- [start:instrument]
def define_instrument() -> LET:
    """Return the instrument of this diagnostic: :class:`.LET` at its default parameters."""
    params = Params()  # the default control parameters
    return LET(params=params)


# --8<-- [end:instrument]


def main(out: Path | None = None) -> list[Path]:
    """Draw every chopper of LET and its acceptance diagrams, at the default parameters.

    Parameters
    ----------
    out:
        Folder to write to. If ``None``, ``let_choppers`` in the results folder of
        :meth:`.Workspace.find`.

    Returns
    -------
    :
        The paths of the pictures of the disks, in beam order, then of the two diagrams.
    """
    folder = cli.output_folder(out, "let_choppers", LET.name)
    paths = []

    # --8<-- [start:draw_choppers]
    let = define_instrument()
    for name, chopper in get_choppers(let, as_built=True).items():
        svg = chopper.make_svg(image_size=300)
        paths.append(cli.save_text(svg, folder / f"{name}.svg"))
    # --8<-- [end:draw_choppers]

    # --8<-- [start:acceptance]
    figure = acceptance_diagram(let, time_max=EMISSION_TIME)
    paths.append(cli.save_figure(figure, folder / "let_acceptance.png"))
    let.update_params(de=FILE_DE)  # the band of LET_vanad.instr, the choppers as they were
    narrow = acceptance_diagram(let, time_max=EMISSION_TIME)
    paths.append(cli.save_figure(narrow, folder / "let_acceptance_de_1.1.png"))
    # --8<-- [end:acceptance]
    return paths


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
