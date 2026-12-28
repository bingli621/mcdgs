"""The S(Q, E) of a powder magnon in every sub-pulse of T-Rex at 1 Å, RR, bender out.

The page of :mod:`.diagnostics.trex.powder_magnon` at ``LAMBDA0`` in ``"RR"``, for high resolution.
The 12 sub-pulses have an Ei of 217 to 29 meV, about four times those at 2 Å, so the magnon is one
of its own, in their reach: :data:`.MAGNON_100_MEV`, whose line is far narrower than the resolution
at 1 Å.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.trex.powder_magnon_short [--simulate]
"""

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.magnon import MAGNON_100_MEV
from mcdgs.diagnostics.trex.powder_magnon import PowderMagnonPage, TRexPowderMagnon
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams

NAME = "trex_powder_magnon_short"
MAGNON = MAGNON_100_MEV
LAMBDA0 = 1.0  # Å, the central wavelength
MODES: tuple[Mode, ...] = ("RR",)  # high resolution
BENDER_IN = False  # the thermal guide 4a, not the bender and the cold guide 4b
# the top of the color scale, as a percentile of the bins with neutrons: below the direct beam,
# in the few bins at E = 0 and the smallest |Q|
MAP_PERCENTILE = 99.0
# that of the map of all the sub-pulses together: lower, below the noise where only the highest
# Ei reach, above about 15 1/Å, so that the band fills the scale; its model keeps MAP_PERCENTILE
COMBINED_PERCENTILE = 95.0
MAP_COLUMNS = 4  # the panels in each row: the 12 sub-pulses in 3 rows of 4


# --8<-- [start:instrument]
def define_instrument(mode: Mode = "RR") -> TRexPowderMagnon:
    """Return the instrument: :class:`.TRexPowderMagnon` at ``LAMBDA0``, with the bender out.

    The powder reads the S(|Q|, E) file of ``MAGNON``.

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
    return TRexPowderMagnon(ctrl_params, MAGNON.sqw_path(TRex.name))


# --8<-- [end:instrument]

page = PowderMagnonPage(
    NAME,
    define_instrument,
    MAGNON,
    MODES,
    percentile=MAP_PERCENTILE,
    combined_percentile=COMBINED_PERCENTILE,
    columns=MAP_COLUMNS,
    note=" · bender out",
)


if __name__ == "__main__":
    cli.run_page(__doc__, page.analyze, page.main)
