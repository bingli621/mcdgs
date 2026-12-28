"""The S(Q, E) of the powder magnon of CSPEC in every sub-pulse of T-Rex at 3 Å, bender in.

The page of :mod:`.diagnostics.trex.powder_magnon` at ``LAMBDA0`` with the bender in, so the beam
goes through the cold guide 4b. The sub-pulses have an Ei of 15 to 6 meV, close to those of CSPEC,
so the powder is that of :mod:`.diagnostics.cspec.powder_magnon`, and the maps are binned as there,
to compare the two instruments. Only the height it scatters into is that of T-Rex.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.trex.powder_magnon_long [--simulate]
"""

from pathlib import Path

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.cspec import magnon
from mcdgs.diagnostics.trex.powder_magnon import PowderMagnonPage, TRexPowderMagnon
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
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
    >>> define_instrument().ctrl_params.lambda0
    3.0
    >>> define_instrument().ctrl_params.bender_in
    True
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
    cli.run_page(__doc__, page.analyze, page.main)
