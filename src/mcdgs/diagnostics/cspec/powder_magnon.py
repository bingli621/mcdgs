"""The S(Q, E) of a powder magnon in every sub-pulse of CSPEC: the resolution across the train.

:class:`CSPECPowderMagnon` has the cylinder and the choppers of
:mod:`.diagnostics.cspec.elastic_resolution_incoherent_short`, so the same 14 sub-pulses. The
magnon, :data:`.MAGNON_8_MEV`, is in their reach: they have about a third of the Ei of those of
T-Rex at 2 Å. Its line is far narrower than the resolution. The powder also scatters elastically, on
the Bragg rings of the cell and incoherently (:func:`.magnon_sample`).

It runs and is reduced as a :class:`.CSPECMeasurement`, in two parts split at ``sample_pos``, and
:mod:`.diagnostics.powder_magnon` draws the maps. Their color scale is set by the bins of the
magnon, so the elastic line saturates.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.cspec.powder_magnon [--simulate]
"""

from pathlib import Path

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.magnon import MAGNON_8_MEV, magnon_sample
from mcdgs.diagnostics.powder_magnon import save_magnon_files
from mcdgs.instruments.cspec.detectors import detector_window
from mcdgs.instruments.cspec.model import CSPEC, CSPECCtrlParams
from mcdgs.measurement import CSPECMeasurement, CSPECWithTimingMonitor

NAME = "cspec_powder_magnon"
FROM_SAMPLE = f"{NAME}_run_from_sample"  # the run folder of the part from the sample
MAGNON = MAGNON_8_MEV  # T-Rex at 3 Å runs it too, to be compared
# the top of the color scale, as a percentile of the bins of the magnon: lower than for vanadium,
# so that the band shows in the upper colors, not only the hottest bins of the last sub-pulse
MAP_PERCENTILE = 98.0
# where the time-distance diagram starts: the monitor after the monochromatic choppers, the last
# before the sample, as CSPEC has no pre_sample_monitor
TIME_DISTANCE_MONITOR = "mc_monitor"


# --8<-- [start:instrument]
class CSPECPowderMagnon(CSPECWithTimingMonitor):
    """CSPEC with a powder of a magnon, from the source to the detector panels.

    The powder is that of :func:`.magnon_sample`, over the height of the window of
    :func:`.cspec.detectors.detector_window`. ``mc_monitor`` has the finer time
    bins of :class:`.CSPECWithTimingMonitor`, to time each sub-pulse.

    Parameters
    ----------
    sqw_file:
        The S(|Q|, E) file of the powder.
    """

    name = "cspec_powder_magnon"  # the McStas instrument name

    def __init__(self, ctrl_params: CSPECCtrlParams, sqw_file: str | Path) -> None:
        sample = magnon_sample(sqw_file, d_phi=detector_window()["focus_ah"])
        super().__init__(sample=sample, ctrl_params=ctrl_params)


def define_instrument() -> CSPECPowderMagnon:
    """Return the instrument of this diagnostic: :class:`CSPECPowderMagnon` at its defaults."""
    ctrl_params = CSPECCtrlParams(source_masked=True)  # the defaults, with the masked source
    return CSPECPowderMagnon(ctrl_params, MAGNON.sqw_path(CSPEC.name))


# --8<-- [end:instrument]


def define_measurement() -> CSPECMeasurement:
    """Return the measurement of this page, from the beam shared by those at its settings."""
    return CSPECMeasurement(define_instrument(), FROM_SAMPLE)


def analyze(out: Path | None = None) -> list[Path]:
    """Reduce the earlier runs and draw the S(Q, E) of all the sub-pulses, without McStas.

    The files are those of :func:`.save_magnon_files`, whose names start with
    ``cspec_powder_magnon``. Every pixel is kept: the direct beam passes between the
    two panels closest to it.

    Parameters
    ----------
    out:
        Folder of the files; by default ``cspec_powder_magnon`` in the results folder.
    """
    measurement = define_measurement()
    return save_magnon_files(
        measurement.instrument,
        MAGNON,
        measurement.reduce(measurement.find_runs()),
        cli.output_folder(out, NAME, CSPEC.name),
        NAME,
        instrument_label="CSPEC",
        monitor=TIME_DISTANCE_MONITOR,
        percentile=MAP_PERCENTILE,
    )


def main(out: Path | None = None) -> list[Path]:
    """Run McStas, then reduce and draw the runs with :func:`analyze`, into the folder ``out``.

    It writes the S(|Q|, E) file of the powder first, which McStas reads.
    """
    MAGNON.write_sqw(MAGNON.sqw_path(CSPEC.name))
    define_measurement().simulate()
    return analyze(out)


if __name__ == "__main__":
    cli.run_page(__doc__, analyze, main)
