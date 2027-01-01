"""The S(Q, E) of a powder magnon in every sub-pulse of LET: the resolution across the train.

:class:`LETPowderMagnon` follows :mod:`.diagnostics.cspec.powder_magnon`, with a magnon in reach of
the sub-pulse of ``ei``, 3.7 meV, whose arrival window reaches an energy transfer of 3 meV:
:data:`.MAGNON_2P5_MEV`, whose line is narrower than the resolution of LET at the lowest Ei. The six
sub-pulses reach from 46 to 0.86 meV, so the maps span only ``ENERGY_LIMIT`` and ``Q_LIMIT``, around
the band.

It runs and is reduced as a :class:`.LETMeasurement`, in two parts split at ``sample_pos``, and
:mod:`.diagnostics.powder_magnon` draws the maps.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.let.powder_magnon [--simulate]
"""

from pathlib import Path

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.magnon import MAGNON_2P5_MEV, magnon_sample
from mcdgs.diagnostics.powder_magnon import save_magnon_files
from mcdgs.instruments.let.detectors import detector_half_height
from mcdgs.instruments.let.model import LET, LETCtrlParams
from mcdgs.instruments.let.samples import ABSORB_UNSCATTERED
from mcdgs.measurement import LETMeasurement

NAME = "let_powder_magnon"
FROM_SAMPLE = f"{NAME}_run_from_sample"  # the run folder of the part from the sample
MAGNON = MAGNON_2P5_MEV
ENERGY_LIMIT = 3.0  # meV: the maps run from -ENERGY_LIMIT to ENERGY_LIMIT, past the band
Q_LIMIT = 4.0  # 1/Å: and from 0 to Q_LIMIT, past what the sub-pulse of ei reaches
# the top of the color scale, as a percentile of the bins with neutrons, as for CSPEC
MAP_PERCENTILE = 98.0
MAP_COLUMNS = 3  # the six maps in two rows of three
# where the time-distance diagram starts: the monitor after the resolution choppers, the last
# before the sample
TIME_DISTANCE_MONITOR = "monitor6"


# --8<-- [start:instrument]
class LETPowderMagnon(LET):
    """LET with a powder of a magnon, from the source to the banana detector.

    The powder is that of :func:`.magnon_sample`, over the height of the banana. It absorbs the
    neutrons it does not scatter.

    Parameters
    ----------
    sqw_file:
        The S(|Q|, E) file of the powder.
    """

    name = "let_powder_magnon"  # the McStas instrument name

    def __init__(self, ctrl_params: LETCtrlParams, sqw_file: str | Path) -> None:
        sample = magnon_sample(
            sqw_file, d_phi=2 * detector_half_height(), extend=ABSORB_UNSCATTERED
        )
        super().__init__(sample=sample, ctrl_params=ctrl_params)


def define_instrument() -> LETPowderMagnon:
    """Return the instrument of this diagnostic: :class:`LETPowderMagnon` at its defaults."""
    ctrl_params = LETCtrlParams(source_masked=True)  # the defaults, with the masked source
    return LETPowderMagnon(ctrl_params, MAGNON.sqw_path(LET.name))


# --8<-- [end:instrument]


def define_measurement() -> LETMeasurement:
    """Return the measurement of this page, from the beam shared by those at its settings."""
    return LETMeasurement(define_instrument(), FROM_SAMPLE)


def analyze(out: Path | None = None) -> list[Path]:
    """Reduce the earlier runs and draw the S(Q, E) of all the sub-pulses, without McStas.

    The files are those of :func:`.save_magnon_files`, whose names start with
    ``let_powder_magnon``. Every pixel is kept: the powder absorbs the direct
    beam.

    Parameters
    ----------
    out:
        Folder of the files; by default ``let_powder_magnon`` in the results folder.
    """
    measurement = define_measurement()
    return save_magnon_files(
        measurement.instrument,
        MAGNON,
        measurement.reduce(measurement.find_runs()),
        cli.output_folder(out, NAME, LET.name),
        NAME,
        instrument_label="LET",
        monitor=TIME_DISTANCE_MONITOR,
        percentile=MAP_PERCENTILE,
        columns=MAP_COLUMNS,
        energy_limit=ENERGY_LIMIT,
        q_limit=Q_LIMIT,
    )


def main(out: Path | None = None) -> list[Path]:
    """Run McStas, then reduce and draw the runs with :func:`analyze`, into the folder ``out``.

    It writes the S(|Q|, E) file of the powder first, which McStas reads.
    """
    MAGNON.write_sqw(MAGNON.sqw_path(LET.name))
    define_measurement().simulate()
    return analyze(out)


if __name__ == "__main__":
    cli.run_page(__doc__, analyze, main)
