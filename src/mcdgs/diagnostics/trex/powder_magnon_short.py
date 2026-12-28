"""The S(Q, E) of a powder magnon in every sub-pulse of T-Rex at 1 Å, RR, bender out.

The page of :mod:`.diagnostics.trex.powder_magnon` at ``LAMBDA0`` in ``"RR"``, for high resolution.
The 12 sub-pulses have an Ei of 217 to 29 meV, about four times those at 2 Å, so the magnon is one
of its own, in their reach: the cell of :data:`.MAGNON_A`, a gap of ``MAGNON_GAP``, a top of
``MAGNON_TOP``, and a line of ``MAGNON_WIDTH``, far narrower than the resolution at 1 Å. Its S(|Q|,
E) table runs to ``SQW_Q_MAX``, past 2 ki at the highest Ei.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.trex.powder_magnon_short [--simulate]
"""

from pathlib import Path

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.trex.powder_magnon import PowderMagnonPage, TRexPowderMagnon
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
from mcdgs.mcstas import Workspace
from mcdgs.samples import write_magnon_sqw

NAME = "trex_powder_magnon_short"
SQW_NAME = "trex_powder_magnon_short.sqw"  # in the inputs folder of the workspace
LAMBDA0 = 1.0  # Å, the central wavelength
MODES: tuple[Mode, ...] = ("RR",)  # high resolution
BENDER_IN = False  # the thermal guide 4a, not the bender and the cold guide 4b
# the magnon: a gap of MAGNON_GAP at Q = 0, up to MAGNON_TOP at the corner of the zone
MAGNON_GAP = 5.0  # meV
MAGNON_TOP = 100.0  # meV
MAGNON_JS = (MAGNON_TOP - MAGNON_GAP) / 24  # meV: the band is 24 JS wide
MAGNON_WIDTH = 0.1  # meV, the σ of the line: far below the narrowest FWHM at 1 Å, 1.5 meV
SQW_Q_MAX = 24.0  # 1/Å, past the largest |Q| of the highest Ei, 217 meV, on the gain side
SQW_Q_STEP = 0.05  # 1/Å
SQW_E_STEP = 0.05  # meV, finer than the line
ENERGY_STEP = 1.0  # meV, the bin width in E of the maps
Q_STEP = 0.1  # 1/Å, the bin width in |Q| of the maps
# the top of the color scale, as a percentile of the bins with neutrons: below the direct beam,
# in the few bins at E = 0 and the smallest |Q|
MAP_PERCENTILE = 99.0
# that of the map of all the sub-pulses together: lower, below the noise where only the highest
# Ei reach, above about 15 1/Å, so that the band fills the scale; its model keeps MAP_PERCENTILE
COMBINED_PERCENTILE = 95.0
MAP_COLUMNS = 4  # the panels in each row: the 12 sub-pulses in 3 rows of 4


def sqw_path(workspace: Workspace | None = None) -> Path:
    """Return the S(|Q|, E) file of the powder: ``SQW_NAME`` in the inputs folder.

    McStas reads it from the folder it runs in, so the path is absolute.

    Parameters
    ----------
    workspace:
        The workspace of the instrument. If ``None``, :meth:`.Workspace.find` of its workfolder.
    """
    workspace = Workspace.find(instrument=TRex.name) if workspace is None else workspace
    return (workspace.inputs_folder / SQW_NAME).resolve()


def write_sqw(path: str | Path) -> Path:
    """Write the S(|Q|, E) of the magnon of this diagnostic with :func:`.write_magnon_sqw`.

    The magnon has ``MAGNON_JS``, ``MAGNON_GAP`` and ``MAGNON_WIDTH``; the table runs to
    ``SQW_Q_MAX`` in steps of ``SQW_Q_STEP`` and ``SQW_E_STEP``, with the Bragg rings of the
    cell.

    Parameters
    ----------
    path:
        The file to write; its folder is created.
    """
    return write_magnon_sqw(
        path,
        js=MAGNON_JS,
        gap=MAGNON_GAP,
        width=MAGNON_WIDTH,
        q_max=SQW_Q_MAX,
        q_step=SQW_Q_STEP,
        e_step=SQW_E_STEP,
        rings=True,
    )


# --8<-- [start:instrument]
def define_instrument(mode: Mode = "RR") -> TRexPowderMagnon:
    """Return the instrument: :class:`.TRexPowderMagnon` at ``LAMBDA0``, with the bender out.

    The powder reads the S(|Q|, E) file of :func:`sqw_path`.

    Parameters
    ----------
    mode:
        The slits of the pulse-shaping and monochromatic choppers: ``"RR"``, the default, for
        high resolution, ``"FF"`` for high flux, or ``"RF"`` or ``"FR"`` between.

    Examples
    --------
    >>> define_instrument().ctrl_params.lambda0
    1.0
    >>> define_instrument().ctrl_params.bender_in
    False
    """
    # the defaults otherwise, in the mode
    ctrl_params = TRexCtrlParams(
        mode=mode, lambda0=LAMBDA0, bender_in=BENDER_IN, source_masked=True
    )
    return TRexPowderMagnon(ctrl_params, sqw_path())


# --8<-- [end:instrument]

page = PowderMagnonPage(
    NAME,
    define_instrument,
    lambda: write_sqw(sqw_path()),
    MODES,
    js=MAGNON_JS,
    gap=MAGNON_GAP,
    energy_step=ENERGY_STEP,
    q_step=Q_STEP,
    percentile=MAP_PERCENTILE,
    combined_percentile=COMBINED_PERCENTILE,
    columns=MAP_COLUMNS,
    note=" · bender out",
)


if __name__ == "__main__":
    cli.run_page(__doc__, page.analyze, page.main)
