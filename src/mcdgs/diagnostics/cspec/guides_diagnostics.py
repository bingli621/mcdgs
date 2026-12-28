"""McStasScript's diagnostics of CSPEC: the beam along the guides, and the intensity before each component.

:func:`main` runs CSPEC in the white beam, 0.1 to 20 Å, with every chopper parked on its first slit,
``nu_mc`` 0, with :class:`.McStasScriptDiagnostics`, and writes the figures of the Guide
transmission page.

Run it::

    pixi run python -m mcdgs.diagnostics.cspec.guides_diagnostics
"""

from pathlib import Path

import numpy as np

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.guides_diagnostics import plot_transmission
from mcdgs.instruments.cspec.model import CSPEC, CSPECCtrlParams
from mcdgs.instruments.cspec.sources import L_MAX, L_MIN
from mcdgs.mcstas import McStasScriptDiagnostics

NAME = "cspec_guides_diagnostics"
# the wavelength bins of the transmission: 0.1 Å wide, over the white beam
WAVELENGTH_BINS = np.linspace(L_MIN, L_MAX, 200)
# the points by the name the figure gives them
POINT_NAMES = {
    "after source": "source",
    "before bw1": "bw1",
    "after guide_06_13": "end of the S-bender",
    "before sample_pos": "sample position",
}
# the sections of guide between consecutive points, and the whole way from two of them; the end
# of the straight guide, after guide_10_01, is left out, as the beam reaches the sample unchanged
SECTIONS = (
    ("after source", "before bw1"),
    ("before bw1", "after guide_06_13"),
    ("after guide_06_13", "before sample_pos"),
)
OVERALL = (
    ("after source", "before sample_pos"),
    ("before bw1", "before sample_pos"),
)


# --8<-- [start:instrument]
def define_instrument() -> CSPEC:
    """Return the instrument of this diagnostic: CSPEC in the white beam, its choppers parked."""
    # the white beam, 0.1 to 20 Å, every chopper parked on its first slit; the rest as default
    ctrl_params = CSPECCtrlParams(lambda0=None, nu_mc=0.0)
    return CSPEC(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def main(
    out: Path | None = None,
    ncount: float = 1e6,
    analysis_ncount: float = 1e7,
    seed: int = 1,
) -> list[Path]:
    """Run CSPEC with McStasScript's diagnostics, then for its diagram, and save the figures.

    The instrument is :class:`.CSPEC` in the white beam with its choppers parked, ``nu_mc`` 0,
    so the beam reaches the sample position unchopped, but for what the parked disks block.
    The runs go to the run folders ``cspec_guides_diagnostics`` and
    ``cspec_guides_diagnostics_analysis``, replaced on every run.

    Parameters
    ----------
    out:
        Folder of the files; by default ``cspec_guides_diagnostics`` in the results folder.
    ncount:
        Number of McStas neutrons of the run with the diagnostics, which keeps every ray at
        each point.
    analysis_ncount:
        Number of McStas neutrons of the run of the diagram.
    """
    folder = cli.output_folder(out, NAME, CSPEC.name)

    # --8<-- [start:diagnostics]
    diag = McStasScriptDiagnostics(define_instrument())

    diag.add_point(after="source")
    diag.add_point(before="bw1")  # the first bandwidth chopper
    diag.add_point(after="guide_06_13")  # the end of the S-bender
    diag.add_point(after="guide_10_01")  # the end of the straight guide
    diag.add_point(before="sample_pos")  # the sample position

    diag.add_view("x", "y", bins=100)  # the beam profile
    diag.add_view("t", "l", bins=100)  # wavelength against time
    diag.add_view("t")  # the time spectrum
    diag.add_view("l")  # the wavelength spectrum

    run = diag.run(NAME, ncount=ncount, seed=seed)
    # --8<-- [end:diagnostics]
    print(f"Diagnostics in {run.folder}")

    # --8<-- [start:plot]
    fig = diag.plot()
    diagnostics = cli.save_figure(fig, folder / f"{NAME}.png", dpi=100)
    # --8<-- [end:plot]

    # --8<-- [start:transmission]
    intensity = diag.histogram("l", WAVELENGTH_BINS)  # n/s per bin, at each point
    rays = diag.histogram("l", WAVELENGTH_BINS, weighted=False)
    title = diag.simulation.instrument.running_conditions()
    fig = plot_transmission(
        intensity,
        rays,
        WAVELENGTH_BINS,
        title,
        point_names=POINT_NAMES,
        sections=SECTIONS,
        overall=OVERALL,
    )
    transmission_path = cli.save_figure(fig, folder / "cspec_guides_transmission.png", dpi=100)
    # --8<-- [end:transmission]

    # --8<-- [start:analysis]
    run, fig = diag.run_analysis(f"{NAME}_analysis", ncount=analysis_ncount, seed=seed)
    diagram = cli.save_figure(fig, folder / "cspec_intensity.png", dpi=100)
    # --8<-- [end:analysis]
    return [diagnostics, transmission_path, diagram]


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
