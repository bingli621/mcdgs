"""A diffraction scan of the La2Ni7 crystal on T-Rex, mapping the horizontal plane of reciprocal space.

:class:`TRexWithRotatingLa2Ni7` turns the crystal by ``omega`` about the vertical, which sweeps the
plane of 2a* + b* and c* through the horizontal plane. Only the part from ``sample_pos`` runs, once
per angle of ``OMEGAS``, from the beam of :mod:`.diagnostics.trex.diffraction`. The crystal repeats
each neutron ``SCAN_SPLIT`` times, fewer than there: from the 5e9 rays of the shared beam, a split
of 10 would give each angle 163 million neutrons, more than its reduction holds in memory.
:mod:`.diagnostics.diffraction_scan` reduces and draws the scan.

Reduce the scan already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.trex.diffraction_scan [--simulate]
"""

from pathlib import Path

import numpy as np

from mcdgs.core.components import Single_crystal
from mcdgs.diagnostics import cli
from mcdgs.diagnostics import diffraction_scan as rotation_scan
from mcdgs.diagnostics.diffraction_scan import IN_PLANE
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
from mcdgs.measurement import TRexMeasurement
from mcdgs.samples import la2ni7

NAME = "trex_diffraction_scan"
SCAN = f"{NAME}_omega_from_sample"  # the run folder of the scan, sample_pos -> detector
OMEGAS = np.arange(-30.0, 31.0, 2.0)  # deg, the angles of the scan
SCAN_SPLIT = 2  # McStas SPLIT on the crystal, at each angle: for 5x the rays of diffraction
Q_LIMIT = (
    10.0  # 1/Å: the map spans -Q_LIMIT to Q_LIMIT in Qx and Qz, beyond 2 ki of every sub-pulse
)


# --8<-- [start:instrument]
class TRexWithRotatingLa2Ni7(TRex):
    """T-Rex with a La2Ni7 crystal on a goniometer, turned by ``omega`` about the vertical.

    The crystal is that of :func:`.la2ni7`, with ``IN_PLANE`` in the horizontal plane at
    ``omega`` = 0, split ``SCAN_SPLIT`` times.
    """

    name = "trex_la2ni7_scan"  # the McStas instrument name

    def __init__(self, ctrl_params: TRexCtrlParams) -> None:
        super().__init__(sample=crystal(), ctrl_params=ctrl_params)


def crystal(split: int = SCAN_SPLIT) -> Single_crystal:
    """Return the La2Ni7 crystal of the scan, turned by ``omega`` about the vertical.

    Parameters
    ----------
    split:
        McStas SPLIT on the crystal.

    Returns
    -------
    :
        The crystal, with ``IN_PLANE`` in the horizontal plane at ``omega`` = 0.
    """
    return la2ni7(name="sample", split=split, in_plane=IN_PLANE, rotated=[0, "omega", 0])


def define_instrument() -> TRexWithRotatingLa2Ni7:
    """Return the instrument of this diagnostic: :class:`TRexWithRotatingLa2Ni7` at its defaults."""
    ctrl_params = TRexCtrlParams(source_masked=True)  # the defaults, with the masked source
    return TRexWithRotatingLa2Ni7(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def define_measurement() -> TRexMeasurement:
    """Return the measurement of this page, from the beam shared by those at its settings."""
    return TRexMeasurement(define_instrument(), SCAN)


def analyze(out: Path | None = None) -> list[Path]:
    """Reduce the earlier scan, and save it as ``trex_diffraction_scan.gif`` and ``trex_diffraction_scan.png``.

    The GIF, from :func:`.diffraction_scan.animate`, adds one angle per frame; the figure, from
    :func:`.diffraction_scan.plot_scan`, is its last frame, the whole scan. It runs no McStas.

    Parameters
    ----------
    out:
        Folder of the files; by default ``trex_diffraction_scan`` in the results folder.
    """
    measurement = define_measurement()
    scan = measurement.reduce_scan(measurement.find_runs())
    return rotation_scan.save_scan(
        rotation_scan.plane_maps(scan, Q_LIMIT),
        cli.output_folder(out, NAME, TRex.name),
        NAME,
        "T-Rex",
        measurement.instrument.running_conditions("omega"),
    )


def main(out: Path | None = None) -> list[Path]:
    """Run the scan, then reduce and draw it with :func:`analyze`, into the folder ``out``."""
    define_measurement().scan("omega", OMEGAS)
    return analyze(out)


if __name__ == "__main__":
    cli.run_page(__doc__, analyze, main)
