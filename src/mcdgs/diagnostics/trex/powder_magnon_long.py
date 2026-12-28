"""The S(Q, E) of the powder magnon also run on CSPEC, in every sub-pulse of T-Rex at 3 Å.

The page of :mod:`.diagnostics.trex.powder_magnon` at ``LAMBDA0`` with the bender in, so the beam
goes through the cold guide 4b. The sub-pulses have an Ei of 15 to 6 meV, close to those of CSPEC,
so both run :data:`.MAGNON_8_MEV`, with the maps in the same bins, to compare the two instruments.
Only the height it scatters into is that of T-Rex.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.trex.powder_magnon_long [--simulate]
"""

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.magnon import MAGNON_8_MEV
from mcdgs.diagnostics.trex.powder_magnon import PowderMagnonPage, TRexPowderMagnon
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams

NAME = "trex_powder_magnon_long"
LAMBDA0 = 3.0  # Å, the central wavelength
MAGNON = MAGNON_8_MEV  # that of CSPEC
BENDER_IN = True  # the bender and the cold guide 4b, not the thermal guide 4a
MODES: tuple[Mode, ...] = ("FF",)  # high flux
# the top of the color scale, as a percentile of the bins with neutrons: below the direct beam,
# at E = 0 and the smallest |Q|, and the rows that frame overlap fills at the edges of the windows
MAP_PERCENTILE = 98.0


# --8<-- [start:instrument]
def define_instrument(mode: Mode = "FF") -> TRexPowderMagnon:
    """Return the instrument: :class:`.TRexPowderMagnon` at ``LAMBDA0``, with ``MAGNON``.

    The bender is in, and the powder reads the S(|Q|, E) file of ``MAGNON``.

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
    return TRexPowderMagnon(ctrl_params, MAGNON.sqw_path(TRex.name))


# --8<-- [end:instrument]

page = PowderMagnonPage(
    NAME,
    define_instrument,
    MAGNON,
    MODES,
    percentile=MAP_PERCENTILE,
    sample_label="the powder magnon of CSPEC",
    note=" · bender in",
)


if __name__ == "__main__":
    cli.run_page(__doc__, page.analyze, page.main)
