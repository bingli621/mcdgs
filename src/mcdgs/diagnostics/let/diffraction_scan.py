"""A diffraction scan of the La2Ni7 crystal on LET, mapping the horizontal plane of reciprocal space.

:class:`LETWithRotatingLa2Ni7` is :class:`.LET` with the La2Ni7 crystal of :func:`.la2ni7`,
(2 1 0) in the horizontal plane, on a goniometer that turns it by the instrument parameter
``omega`` about the vertical, as on T-Rex and CSPEC. Rotating about the vertical sweeps the plane
of 2a* + b* and c* through the horizontal plane of the instrument, so every angle sees more of
it. The crystal absorbs the neutrons it does not scatter, as in :mod:`.diagnostics.let.diffraction`:
the banana runs through 0°, and LET has no beamstop.

:func:`simulate` runs only the part from ``sample_pos`` to the banana, once per angle of
``OMEGAS``, from the beam file of :mod:`.diagnostics.let.diffraction`: the beam before the sample
does not depend on the crystal. The crystal repeats each neutron that reaches it ``SCAN_SPLIT``
times, as in :mod:`.diagnostics.let.diffraction`. mcrun counts an angle only with a histogram
monitor after ``sample_pos``: here ``sample_monitor``, before the crystal.

:func:`reduce_angles` reduces each angle with :func:`.diffraction_scan.reduce_scan`, as
:mod:`.diagnostics.let.diffraction` does, per incident neutron and per steradian, with the
sub-pulses at ``sample_monitor`` of its run from the sample, which started from the same beam,
turns the momentum transfer into the frame of the crystal, as it stands at ``omega`` = 0, and
keeps the neutrons near the horizontal plane, ``|Qy| < QY_HALF_WIDTH``, in one (Qx, Qz) map per
angle. :func:`analyze` draws them with :func:`.diffraction_scan.animate`, as a GIF that adds one
angle per frame, and the whole scan, its last frame, with :func:`.diffraction_scan.plot_scan`,
both on the log color scale of :func:`.draw_plane`, four decades deep. :func:`main` is
:func:`simulate`, then :func:`analyze`. Run the module for both::

    pixi run python -m mcdgs.diagnostics.let.diffraction_scan

or reduce the scan again without McStas::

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
from mcdgs.instruments.let.model import DEFAULT_PARAMS, LET, Params
from mcdgs.mcstas import Simulation, Workspace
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

    Parameters
    ----------
    params:
        Control parameters.
    source_masked:
        As in :class:`.LET`. True by default: the masked source of
        :func:`.sources.masked_source` spends the rays where the choppers let neutrons through.
    """

    name = "let_la2ni7_scan"  # the McStas instrument name

    def __init__(self, params: Params = DEFAULT_PARAMS, source_masked: bool = True) -> None:
        super().__init__(sample=crystal(), params=params, source_masked=source_masked)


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
    params = Params()  # the default control parameters
    return LETWithRotatingLa2Ni7(params=params)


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
    beam = runs.beam_run(instrument.params)  # made only if it is not there yet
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
    """Reduce every angle of a scan into its own (Qx, Qz) map, in the crystal's frame.

    The sub-pulses come from ``sample_monitor`` of the run from the sample of
    :mod:`.diagnostics.let.diffraction`, which started from the same beam file: the same for every
    angle, as :func:`.diffraction_scan.reduce_scan`.

    Parameters
    ----------
    scan:
        The scan folder of :func:`simulate`. If ``None``, ``SCAN`` in the runs folder of
        :meth:`.Workspace.find`.
    from_sample:
        The run from the sample that gives the sub-pulses. If ``None``, that of
        :mod:`.diagnostics.let.diffraction`.
    step:
        The bin width in Qx and Qz, in 1/Å.
    qy_half_width:
        Half the width of the slice in Qy, in the crystal's frame, in 1/Å.

    Returns
    -------
    :
        The maps of :func:`.diffraction_scan.reduce_scan`, along ``omega``, ``Qz`` and ``Qx``,
        from ``-Q_LIMIT`` to ``Q_LIMIT``.

    Raises
    ------
    ValueError
        If the scan has no angles.
    """
    workspace = Workspace.find(instrument=LET.name)
    scan = Path(scan or workspace.run_folder(SCAN))
    from_sample = Path(from_sample or workspace.run_folder(plane.FROM_SAMPLE))
    # the beam of the scan is that of diffraction, which its instrument ran
    pulses = runs.subpulse_timing_of_run(from_sample, plane.define_instrument())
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
        Folder of the files. If ``None``, ``let_diffraction_scan`` in the results folder of
        :meth:`.Workspace.find`.
    scan, from_sample:
        As :func:`reduce_angles`.

    Returns
    -------
    :
        The paths of the GIF and of the figure.
    """
    scan = Path(scan or Workspace.find(instrument=LET.name).run_folder(SCAN))
    maps = rotation_scan.crop(reduce_angles(scan, from_sample))
    hkl = " ".join(str(i) for i in IN_PLANE)
    title = (
        f"LET, La2Ni7 ({hkl}) in plane\n{define_instrument().running_conditions()}\n"
        "Q in the frame of the crystal at omega = 0"
    )
    folder = cli.output_folder(out, NAME, LET.name)
    gif = rotation_scan.animate(maps, folder / f"{NAME}.gif", title)
    print(f"Saved {gif}")
    figure = rotation_scan.plot_scan(maps, title)
    return [gif, cli.save_figure(figure, folder / f"{NAME}.png")]


def main(out: Path | None = None) -> list[Path]:
    """Run the scan with :func:`simulate`, then reduce and draw it with :func:`analyze`.

    The run from the sample of :mod:`.diagnostics.let.diffraction`, which times the sub-pulses,
    must exist: run it first.

    Parameters
    ----------
    out:
        Folder of the files, as :func:`analyze`.

    Returns
    -------
    :
        The paths of the GIF and of the figure.
    """
    return analyze(out, simulate())


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
