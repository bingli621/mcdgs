"""A diffraction scan of the La2Ni7 crystal on LET, mapping the horizontal plane of reciprocal space.

:class:`LETWithRotatingLa2Ni7` turns the crystal by ``omega`` about the vertical, which sweeps the
plane of 2a* + b* and c* through the horizontal plane. Only the part from ``sample_pos`` runs, once
per angle of ``OMEGAS``, from the beam file of :mod:`.diagnostics.let.diffraction`. mcrun counts an
angle only with a histogram monitor after ``sample_pos``: here ``sample_monitor``, before the
crystal. :mod:`.diagnostics.diffraction_scan` reduces and draws the scan.

Run McStas and reduce the scan, or only reduce it again::

    pixi run python -m mcdgs.diagnostics.let.diffraction_scan
    pixi run python -c "from mcdgs.diagnostics.let.diffraction_scan import analyze; analyze()"
"""

from pathlib import Path

import numpy as np
import scipp as sc

from mcdgs.core.components import Single_crystal
from mcdgs.diagnostics import cli
from mcdgs.diagnostics import diffraction_scan as rotation_scan
from mcdgs.diagnostics.diffraction_scan import IN_PLANE, Q_STEP, QY_HALF_WIDTH
from mcdgs.diagnostics.let import diffraction as plane
from mcdgs.diagnostics.let import sample_runs as runs
from mcdgs.diagnostics.sample_beams import run_folders
from mcdgs.instruments.let.model import LET, LETCtrlParams
from mcdgs.mcstas import Simulation
from mcdgs.samples import la2ni7

NAME = "let_diffraction_scan"
SCAN = f"{NAME}_omega_from_sample"  # the run folder of the scan, sample_pos -> detector
OMEGAS = np.arange(-30.0, 31.0, 2.0)  # deg, the angles of the scan
SCAN_SPLIT = 10  # McStas SPLIT on the crystal, at each angle
# 1/Å: the map spans -Q_LIMIT to Q_LIMIT in Qx and Qz, beyond 2 ki of every sub-pulse, at most
# 2 x 4.70 1/Å
Q_LIMIT = 10.0


# --8<-- [start:instrument]
class LETWithRotatingLa2Ni7(LET):
    """LET with a La2Ni7 crystal on a goniometer, turned by ``omega`` about the vertical.

    The crystal is that of :func:`crystal`.
    """

    name = "let_la2ni7_scan"  # the McStas instrument name

    def __init__(self, ctrl_params: LETCtrlParams) -> None:
        super().__init__(sample=crystal(), ctrl_params=ctrl_params)


def crystal(split: int = SCAN_SPLIT) -> Single_crystal:
    """Return the La2Ni7 crystal of the scan, turned by ``omega`` about the vertical.

    It absorbs the neutrons it does not scatter, :data:`.ABSORB_UNSCATTERED`.

    Parameters
    ----------
    split:
        McStas SPLIT on the crystal.

    Returns
    -------
    :
        The crystal, with ``IN_PLANE`` in the horizontal plane at ``omega`` = 0.
    """
    return la2ni7(
        name="sample",
        split=split,
        in_plane=IN_PLANE,
        rotated=[0, "omega", 0],
        extend=runs.ABSORB_UNSCATTERED,
    )


def define_instrument() -> LETWithRotatingLa2Ni7:
    """Return the instrument of this diagnostic: :class:`LETWithRotatingLa2Ni7` at its defaults."""
    ctrl_params = LETCtrlParams(source_masked=True)  # the defaults, with the masked source
    return LETWithRotatingLa2Ni7(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def simulate(omegas: np.ndarray = OMEGAS, seed: int = runs.SAMPLE_SEED) -> Path:
    """Run the scan from ``sample_pos`` to the banana, once per angle, from the shared beam.

    The beam is that of :func:`.sample_runs.beam_run`, the one of
    :mod:`.diagnostics.let.diffraction`, made only if it is not there yet.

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
    from_sample: str | Path | None = None,
    step: float = Q_STEP,
    qy_half_width: float = QY_HALF_WIDTH,
) -> sc.DataArray:
    """Reduce every angle of a scan with :func:`.diffraction_scan.reduce_scan`.

    Parameters
    ----------
    scan:
        The scan folder of :func:`simulate`. If ``None``, ``SCAN`` in the runs folder.
    from_sample:
        A run from the same beam file, whose ``sample_monitor`` gives the sub-pulses of every angle. If
        ``None``, that of :mod:`.diagnostics.let.diffraction`.
    step:
        The bin width in Qx and Qz, in 1/Å.
    qy_half_width:
        Half the width of the slice in Qy, in the crystal's frame, in 1/Å.

    Raises
    ------
    ValueError
        If the scan has no angles.
    """
    instrument, still = define_instrument(), plane.define_instrument()
    beam_instrument = runs.beam_instrument(instrument.ctrl_params)
    _, scan = run_folders(instrument, beam_instrument, SCAN, None, scan)
    _, from_sample = run_folders(still, beam_instrument, plane.FROM_SAMPLE, None, from_sample)
    # the beam of the scan is that of diffraction, which its instrument ran
    pulses = runs.subpulse_timing_of_run(from_sample, still)
    return rotation_scan.reduce_scan(
        scan, pulses, runs.read_detector, runs.pixel_solid_angle, Q_LIMIT, step, qy_half_width
    )


def analyze(
    out: Path | None = None,
    scan: str | Path | None = None,
    from_sample: str | Path | None = None,
) -> list[Path]:
    """Reduce a scan and save it as ``let_diffraction_scan.gif`` and ``.png``.

    The GIF, from :func:`.diffraction_scan.animate`, adds one angle per frame; the figure, from
    :func:`.diffraction_scan.plot_scan`, is its last frame, the whole scan. It runs no McStas, so
    it can run again on the same scan.

    Parameters
    ----------
    out:
        Folder of the files; by default ``let_diffraction_scan`` in the results folder.
    scan, from_sample:
        As :func:`reduce_angles`.
    """
    return rotation_scan.save_scan(
        reduce_angles(scan, from_sample),
        cli.output_folder(out, NAME, LET.name),
        NAME,
        "LET",
        define_instrument().running_conditions("omega"),
    )


def main(out: Path | None = None) -> list[Path]:
    """Run the scan with :func:`simulate`, then reduce and draw it with :func:`analyze`.

    The run from the sample of :mod:`.diagnostics.let.diffraction`, which times the sub-pulses,
    must exist: run it first.

    Parameters
    ----------
    out:
        Folder of the files, as :func:`analyze`.
    """
    return analyze(out, simulate())


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
