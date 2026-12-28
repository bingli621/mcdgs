"""The elastic resolution of T-Rex at a middle wavelength, from vanadium: ``lambda0`` of 2 Å.

The page of :mod:`.diagnostics.trex.elastic_resolution` at ``LAMBDA0`` with the bender out, as at
1 Å. The sub-pulses have about a quarter of the Ei of those at 1 Å, and their lines are 0.25 to
3.4 meV wide, so ``ENERGY_STEP`` is a fifth of that at 1 Å.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.trex.elastic_resolution_incoherent_middle [--simulate]
"""

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.trex.elastic_resolution import ElasticResolutionPage, TRexElasticResolution
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.model import TRexCtrlParams

NAME = "trex_elastic_resolution_incoherent_middle"
LAMBDA0 = 2.0  # Å, the central wavelength
ENERGY_STEP = 0.05  # meV, the bin width in E of the spectra and maps: the lines are 0.25 to 3.4 meV


# --8<-- [start:instrument]
def define_instrument(mode: Mode = "FF") -> TRexElasticResolution:
    """Return the instrument: :class:`.TRexElasticResolution` at ``LAMBDA0``, with the bender out.

    Parameters
    ----------
    mode:
        The slits of the pulse-shaping and monochromatic choppers: ``"FF"``, the default, for
        high flux, ``"RR"`` for high resolution, or ``"RF"`` or ``"FR"`` between.

    Examples
    --------
    >>> define_instrument().ctrl_params.lambda0
    2.0
    >>> define_instrument().ctrl_params.bender_in
    False
    """
    # the defaults otherwise, in the mode: the bender out, as at 1 Å
    ctrl_params = TRexCtrlParams(mode=mode, lambda0=LAMBDA0, source_masked=True)
    return TRexElasticResolution(ctrl_params=ctrl_params)


# --8<-- [end:instrument]

page = ElasticResolutionPage(NAME, define_instrument, ENERGY_STEP)


if __name__ == "__main__":
    cli.run_page(__doc__, page.analyze, page.main)
