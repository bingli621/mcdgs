"""Diffraction from a La2Ni7 crystal on LET: the horizontal scattering plane, in (Qx, Qz).

:class:`LETWithLa2Ni7` runs and is reduced as a :class:`.LETMeasurement`, in two parts split at
``sample_pos``. Every neutron in the arrival window of its sub-pulse counts, whatever its energy
transfer: the inelastic scattering is weak next to the Bragg peaks, so the plane is a diffraction
pattern.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.let.diffraction [--simulate]
"""

from pathlib import Path

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.diffraction import save_crystal_figures
from mcdgs.instruments.let.model import LET, LETCtrlParams
from mcdgs.instruments.let.samples import ABSORB_UNSCATTERED
from mcdgs.measurement import LETMeasurement
from mcdgs.samples import la2ni7

NAME = "let_diffraction"
FROM_SAMPLE = f"{NAME}_run_from_sample"  # the run folder of the part from the sample
SAMPLE_SPLIT = 10  # McStas SPLIT on the crystal: each neutron reaching it is repeated this often
LOG_DECADES = 4  # the color scale of the plane spans this many decades below the highest bin


# --8<-- [start:instrument]
class LETWithLa2Ni7(LET):
    """LET with a La2Ni7 crystal, from the source to the banana detector.

    The crystal is that of :func:`.la2ni7`, split ``SAMPLE_SPLIT`` times, absorbing the
    neutrons it does not scatter.
    """

    name = "let_la2ni7"  # the McStas instrument name

    def __init__(self, ctrl_params: LETCtrlParams) -> None:
        sample = la2ni7(name="sample", split=SAMPLE_SPLIT, extend=ABSORB_UNSCATTERED)
        super().__init__(sample=sample, ctrl_params=ctrl_params)


def define_instrument() -> LETWithLa2Ni7:
    """Return the instrument of this diagnostic: :class:`LETWithLa2Ni7` at its defaults."""
    ctrl_params = LETCtrlParams(source_masked=True)  # the defaults, with the masked source
    return LETWithLa2Ni7(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def define_measurement() -> LETMeasurement:
    """Return the measurement of this page, from the beam shared by those at its settings."""
    return LETMeasurement(define_instrument(), FROM_SAMPLE)


def analyze(out: Path | None = None) -> list[Path]:
    """Reduce the earlier runs, print the sub-pulses and save their Q maps, without McStas.

    The figures are ``let_diffraction.png``, the (Qx, Qz) plane of :func:`.plot_plane`, and
    ``let_diffraction_qy_qz.png``, the (Qy, Qz) map of each sub-pulse of
    :func:`.plot_vertical_planes`.

    Parameters
    ----------
    out:
        Folder of the files; by default ``let_diffraction`` in the results folder.
    """
    measurement = define_measurement()
    reduced = measurement.reduce(measurement.find_runs())
    return save_crystal_figures(
        reduced.pulses,
        reduced.events,
        cli.output_folder(out, NAME, LET.name),
        NAME,
        "LET",
        measurement.instrument.running_conditions(),
        LOG_DECADES,
    )


def main(out: Path | None = None) -> list[Path]:
    """Run McStas, then reduce and draw the runs with :func:`analyze`, into the folder ``out``."""
    define_measurement().simulate()
    return analyze(out)


if __name__ == "__main__":
    cli.run_page(__doc__, analyze, main)
