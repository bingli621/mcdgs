"""A diffraction scan of the La2Ni7 crystal on CSPEC, mapping the horizontal plane of reciprocal space.

:class:`CSPECWithRotatingLa2Ni7` turns the crystal by ``omega`` about the vertical, which sweeps the
plane of 2a* + b* and c* through the horizontal plane. Only the part from ``sample_pos`` runs, once
per angle of ``OMEGAS``, from the beam file of :mod:`.diagnostics.cspec.diffraction`. mcrun counts an
angle only with a histogram monitor after ``sample_pos``: here ``sample_monitor``, before the
crystal. :mod:`.diagnostics.diffraction_scan` reduces and draws the scan.

Run McStas and reduce the scan, or only reduce it again::

    pixi run python -m mcdgs.diagnostics.cspec.diffraction_scan
    pixi run python -c "from mcdgs.diagnostics.cspec.diffraction_scan import analyze; analyze()"
"""

from pathlib import Path

import numpy as np
import scipp as sc

from mcdgs.core.components import Single_crystal
from mcdgs.diagnostics import cli
from mcdgs.diagnostics import diffraction_scan as rotation_scan
from mcdgs.diagnostics.cspec import sample_runs as runs
from mcdgs.diagnostics.diffraction_scan import IN_PLANE, Q_STEP, QY_HALF_WIDTH
from mcdgs.diagnostics.sample_beams import run_folders
from mcdgs.instruments.cspec.model import CSPEC, CtrlParams
from mcdgs.mcstas import Simulation
from mcdgs.samples import la2ni7

NAME = "cspec_diffraction_scan"
SCAN = f"{NAME}_omega_from_sample"  # the run folder of the scan, sample_pos -> detector
OMEGAS = np.arange(-30.0, 31.0, 2.0)  # deg, the angles of the scan
SCAN_SPLIT = 10  # McStas SPLIT on the crystal, at each angle
# 1/Å: the map spans -Q_LIMIT to Q_LIMIT in Qx and Qz, beyond 2 ki of every sub-pulse, at most
# 2 x 2.69 1/Å
Q_LIMIT = 6.0


# --8<-- [start:instrument]
class CSPECWithRotatingLa2Ni7(CSPEC):
    """CSPEC with a La2Ni7 crystal on a goniometer, turned by ``omega`` about the vertical.

    The crystal is that of :func:`.la2ni7`, with ``IN_PLANE`` in the horizontal plane at
    ``omega`` = 0, split ``SCAN_SPLIT`` times. ``mc_monitor`` is :func:`.sample_runs.timing_monitor`,
    as in every diagnostic with a sample, so the components up to the sample are those of the
    beam it starts from.
    """

    name = "cspec_la2ni7_scan"  # the McStas instrument name

    def __init__(self, ctrl_params: CtrlParams) -> None:
        super().__init__(sample=crystal(), ctrl_params=ctrl_params)
        self.mc_monitor = runs.timing_monitor(ctrl_params)  # in its place, with finer time bins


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


def define_instrument() -> CSPECWithRotatingLa2Ni7:
    """Return the instrument of this diagnostic: :class:`CSPECWithRotatingLa2Ni7` at its defaults."""
    ctrl_params = CtrlParams(source_masked=True)  # the defaults, with the masked source
    return CSPECWithRotatingLa2Ni7(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def simulate(omegas: np.ndarray = OMEGAS, seed: int = runs.SAMPLE_SEED) -> Path:
    """Run the scan from ``sample_pos`` to the detector panels, once per angle, from the shared beam.

    The beam is that of :func:`.sample_runs.beam_run`, the one of
    :mod:`.diagnostics.cspec.diffraction`, made only if it is not there yet.

    Parameters
    ----------
    omegas:
        The angles of the crystal, in deg.
    seed:
        Seed of the random numbers; angle ``n`` takes ``seed + n * 1024``.

    Returns
    -------
    :
        The scan folder, ``SCAN`` in the runs folder of :meth:`.Workspace.find`, with one entry
        per angle.
    """
    instrument = define_instrument()
    beam = runs.beam_run(instrument.ctrl_params)  # made only if it is not there yet
    scan = Simulation(instrument).scan_from_arm(
        instrument.sample_pos, "omega", omegas, folder_name=SCAN, beam_run=beam.name, seed=seed
    )
    return scan.folder


def reduce_angles(
    scan: str | Path | None = None,
    to_sample: str | Path | None = None,
    step: float = Q_STEP,
    qy_half_width: float = QY_HALF_WIDTH,
) -> sc.DataArray:
    """Reduce every angle of a scan with :func:`.diffraction_scan.reduce_scan`.

    Parameters
    ----------
    scan:
        The scan folder of :func:`simulate`. If ``None``, ``SCAN`` in the runs folder.
    to_sample:
        The run to the sample, which gives the sub-pulses of every angle. If ``None``, that of
        :mod:`.diagnostics.cspec.diffraction`.
    step:
        The bin width in Qx and Qz, in 1/Å.
    qy_half_width:
        Half the width of the slice in Qy, in the crystal's frame, in 1/Å.

    Raises
    ------
    ValueError
        If the scan has no angles.
    """
    instrument = define_instrument()
    to_sample, scan = run_folders(
        instrument, runs.beam_instrument(instrument.ctrl_params), SCAN, to_sample, scan
    )
    pulses = runs.subpulse_timing_of_run(to_sample, instrument)
    return rotation_scan.reduce_scan(
        scan, pulses, runs.read_detector, runs.pixel_solid_angle, Q_LIMIT, step, qy_half_width
    )


def analyze(
    out: Path | None = None,
    scan: str | Path | None = None,
    to_sample: str | Path | None = None,
) -> list[Path]:
    """Reduce a scan and save it as ``cspec_diffraction_scan.gif`` and ``.png``.

    The GIF, from :func:`.diffraction_scan.animate`, adds one angle per frame; the figure, from
    :func:`.diffraction_scan.plot_scan`, is its last frame, the whole scan. It runs no McStas, so
    it can run again on the same scan.

    Parameters
    ----------
    out:
        Folder of the files; by default ``cspec_diffraction_scan`` in the results folder.
    scan, to_sample:
        As :func:`reduce_angles`.
    """
    return rotation_scan.save_scan(
        reduce_angles(scan, to_sample),
        cli.output_folder(out, NAME, CSPEC.name),
        NAME,
        "CSPEC",
        define_instrument().running_conditions("omega"),
    )


def main(out: Path | None = None) -> list[Path]:
    """Run the scan with :func:`simulate`, then reduce and draw it with :func:`analyze`.

    Parameters
    ----------
    out:
        Folder of the files, as :func:`analyze`.
    """
    return analyze(out, simulate())


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
