"""The S(Q, E) of the powder magnon of CSPEC in every sub-pulse of T-Rex at 3 Å, bender in.

:mod:`.diagnostics.trex.powder_magnon_middle` at ``LAMBDA0`` instead of its 2 Å, with the bender
in, as :mod:`.diagnostics.trex.elastic_resolution_incoherent_long` has its vanadium: the same
instrument, :class:`.TRexPowderMagnon`, the same modes of ``MODES``, the same two runs split at
``sample_pos`` in each mode, and the same reduction and figures, into the folders and files of
``NAME``. Two parameters change: ``lambda0``, to which the choppers are phased and whose band the
source simulates, and ``bender_in``, so the beam goes through the bender and the cold guide 4b
instead of the thermal guide 4a.

The sub-pulses have about half the Ei of those at 2 Å, 15 to 6 meV, close to those of CSPEC, so
the powder is that of :mod:`.diagnostics.cspec.powder_magnon`, so that the two instruments can be
compared: the same cylinder, the same cell, and the same magnon, from its gap of
:data:`.cspec.magnon.MAGNON_GAP` to :data:`.cspec.magnon.MAGNON_TOP`, in the same
S(|Q|, E) table, written into the workspace of T-Rex, :func:`sqw_path`. Only the height it scatters into is that of
T-Rex, the window of :func:`.solid_angles.detector_window`. The maps are binned as those of CSPEC,
by ``ENERGY_STEP`` and ``Q_STEP``, and drawn on a color scale up to the ``MAP_PERCENTILE``
percentile of the bins.

Run McStas, then reduce and draw::

    pixi run python -c "from mcdgs.diagnostics.trex.powder_magnon_long import page; page.main()"

Running the module only reduces the runs again, without McStas; with ``--simulate``, it runs McStas
first::

    pixi run python -m mcdgs.diagnostics.trex.powder_magnon_long
"""

from pathlib import Path

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.cspec import magnon
from mcdgs.diagnostics.trex.powder_magnon import PowderMagnonPage, TRexPowderMagnon
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.model import Params, TRex
from mcdgs.mcstas import Workspace

NAME = "trex_powder_magnon_long"
LAMBDA0 = 3.0  # Å, the central wavelength
BENDER_IN = True  # the bender and the cold guide 4b, not the thermal guide 4a
MODES: tuple[Mode, ...] = ("FF",)  # high flux
ENERGY_STEP = magnon.ENERGY_STEP  # meV, the bin width in E of the maps, as CSPEC
Q_STEP = magnon.Q_STEP  # 1/Å, the bin width in |Q| of the maps, as CSPEC
# the top of the color scale, as a percentile of the bins with neutrons: below the direct beam,
# at E = 0 and the smallest |Q|, and the rows that frame overlap fills at the edges of the windows
MAP_PERCENTILE = 98.0


def sqw_path() -> Path:
    """Return the S(|Q|, E) file of the powder: the table of CSPEC, in the inputs of T-Rex.

    It is :func:`.cspec.powder_magnon.sqw_path` in the workspace of T-Rex, so T-Rex writes and
    reads its own copy, never the one in the workspace of CSPEC.
    """
    return magnon.sqw_path(Workspace.find(instrument=TRex.name))


# --8<-- [start:instrument]
def define_instrument(mode: Mode = "FF") -> TRexPowderMagnon:
    """Return the instrument: :class:`.TRexPowderMagnon` at ``LAMBDA0``, with the powder of CSPEC.

    The bender is in, and the powder reads the S(|Q|, E) file of :func:`sqw_path`.

    Parameters
    ----------
    mode:
        The slits of the pulse-shaping and monochromatic choppers: ``"FF"``, the default, for
        high flux, ``"RR"`` for high resolution, or ``"RF"`` or ``"FR"`` between.

    Examples
    --------
    >>> define_instrument().params.lambda0
    3.0
    >>> define_instrument().params.bender_in
    True
    """
    # the defaults otherwise, in the mode
    params = Params(mode=mode, lambda0=LAMBDA0, bender_in=BENDER_IN, source_masked=True)
    return TRexPowderMagnon(sqw_path(), params=params)


# --8<-- [end:instrument]

page = PowderMagnonPage(
    NAME,
    define_instrument,
    lambda: magnon.write_sqw(sqw_path()),
    MODES,
    js=magnon.MAGNON_JS,
    gap=magnon.MAGNON_GAP,
    energy_step=ENERGY_STEP,
    q_step=Q_STEP,
    percentile=MAP_PERCENTILE,
    magnon="the powder magnon of CSPEC",
    note=" · bender in",
)


if __name__ == "__main__":
    args = cli.parse_args(__doc__)
    if args.simulate:
        page.main(out=args.out)  # McStas, then the reduction
    else:
        page.analyze(out=args.out)  # the reduction of the runs already there, without McStas
