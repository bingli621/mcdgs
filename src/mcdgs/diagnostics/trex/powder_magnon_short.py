"""The S(Q, E) of a powder magnon in every sub-pulse of T-Rex at 1 Å, RR, bender out.

:mod:`.diagnostics.trex.powder_magnon_middle` at ``LAMBDA0`` instead of its 2 Å, as
:mod:`.diagnostics.trex.elastic_resolution_incoherent_short` has its vanadium: the same
instrument, :class:`.TRexPowderMagnon`, the same two runs split at ``sample_pos``, and the same
reduction and figures, into the folders and files of ``NAME``. It runs in the mode of ``MODES``,
``"RR"``, the narrow slits of the choppers, for high resolution, with the bender out
(``BENDER_IN``), so the beam goes through the thermal guide 4a.

The 12 sub-pulses at 1 Å have an Ei of 217 to 29 meV, about four times those at 2 Å, so the magnon
is one of its own, in reach of them: the same cell of :data:`.MAGNON_A`, so the same zone centers in
|Q|, with a gap of ``MAGNON_GAP`` and a top of ``MAGNON_TOP``, and a line of ``MAGNON_WIDTH``, far
narrower than the narrowest FWHM at 1 Å, 1.5 meV. Its S(|Q|, E) table runs to ``SQW_Q_MAX``,
past 2 ki at the highest Ei, in steps of ``SQW_Q_STEP`` and ``SQW_E_STEP``, in its own file,
:func:`sqw_path`. The maps are binned by ``ENERGY_STEP`` and ``Q_STEP``, and drawn on a color scale
up to the ``MAP_PERCENTILE`` percentile of the bins of the magnon, those of the map of all the
sub-pulses together up to the ``COMBINED_PERCENTILE`` one.

Run McStas, then reduce and draw::

    pixi run python -c "from mcdgs.diagnostics.trex.powder_magnon_short import page; page.main()"

Running the module only reduces the runs again, without McStas; with ``--simulate``, it runs McStas
first::

    pixi run python -m mcdgs.diagnostics.trex.powder_magnon_short
"""

from pathlib import Path

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.trex.powder_magnon import PowderMagnonPage, TRexPowderMagnon
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.model import Params, TRex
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

    Returns
    -------
    :
        The path of the file.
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
    >>> define_instrument().params.lambda0
    1.0
    >>> define_instrument().params.bender_in
    False
    """
    # the defaults otherwise, in the mode
    params = Params(mode=mode, lambda0=LAMBDA0, bender_in=BENDER_IN, source_masked=True)
    return TRexPowderMagnon(sqw_path(), params=params)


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
    args = cli.parse_args(__doc__)
    if args.simulate:
        page.main(out=args.out)  # McStas, then the reduction
    else:
        page.analyze(out=args.out)  # the reduction of the runs already there, without McStas
