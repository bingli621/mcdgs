"""The S(Q, E) of a powder magnon in every sub-pulse of T-Rex: the resolution across the RRM.

The page of :mod:`.diagnostics.trex.powder_magnon` at the default ``lambda0`` of
:class:`.TRexCtrlParams`, 2 Å, in ``"FF"``, for high flux: 15 sub-pulses, each with its own incident
energy. The magnon is :data:`.MAGNON_20_MEV`, from its gap at small |Q| to the top of its band. At
each |Q|, its S(|Q|, E) is a band between sharp edges, with a line far narrower than the resolution:
how much each sub-pulse blurs those edges is its resolution, across E and |Q|.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.trex.powder_magnon_middle [--simulate]
"""

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.magnon import MAGNON_20_MEV
from mcdgs.diagnostics.trex.powder_magnon import PowderMagnonPage, TRexPowderMagnon
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams

NAME = "trex_powder_magnon_middle"
MAGNON = MAGNON_20_MEV
MODES: tuple[Mode, ...] = ("FF",)  # high flux
# the top of the color scale, as a percentile of the bins with neutrons: below the direct beam,
# in the few bins at E = 0 and the smallest |Q|, over a million times the band
MAP_PERCENTILE = 99.0


# --8<-- [start:instrument]
def define_instrument(mode: Mode = "FF") -> TRexPowderMagnon:
    """Return the instrument of this diagnostic: :class:`.TRexPowderMagnon` at its defaults.

    Parameters
    ----------
    mode:
        The slits of the pulse-shaping and monochromatic choppers: ``"FF"``, the default, for
        high flux, ``"RR"`` for high resolution, or ``"RF"`` or ``"FR"`` between.
    """
    ctrl_params = TRexCtrlParams(mode=mode, source_masked=True)  # the defaults, in the mode, masked
    return TRexPowderMagnon(ctrl_params, MAGNON.sqw_path(TRex.name))


# --8<-- [end:instrument]

page = PowderMagnonPage(
    NAME,
    define_instrument,
    MAGNON,
    MODES,
    percentile=MAP_PERCENTILE,
)


if __name__ == "__main__":
    cli.run_page(__doc__, page.analyze, page.main)
