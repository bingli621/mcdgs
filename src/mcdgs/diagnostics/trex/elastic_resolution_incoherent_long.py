"""The elastic resolution of T-Rex at a long wavelength, from vanadium: ``lambda0`` of 3 Å.

The page of :mod:`.diagnostics.trex.elastic_resolution` at ``LAMBDA0`` with the bender in: the beam
goes through the bender and the cold guide 4b instead of the thermal guide 4a. The sub-pulses have
about a ninth of the Ei of those at 1 Å, and their lines are down to about 0.1 meV wide in RR, so
``ENERGY_STEP`` is a fiftieth of that at 1 Å.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.trex.elastic_resolution_incoherent_long [--simulate]
"""

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.trex.elastic_resolution import ElasticResolutionPage, TRexElasticResolution
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.model import TRexCtrlParams

NAME = "trex_elastic_resolution_incoherent_long"
LAMBDA0 = 3.0  # Å, the central wavelength
BENDER_IN = True  # the bender and the cold guide 4b, not the thermal guide 4a
ENERGY_STEP = 0.005  # meV, the bin width in E of the spectra and maps: the lines are ~0.1 meV


# --8<-- [start:instrument]
def define_instrument(mode: Mode = "FF") -> TRexElasticResolution:
    """Return the instrument: :class:`.TRexElasticResolution` at ``LAMBDA0``, with the bender in.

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
    return TRexElasticResolution(ctrl_params=ctrl_params)


# --8<-- [end:instrument]

page = ElasticResolutionPage(NAME, define_instrument, ENERGY_STEP)


if __name__ == "__main__":
    cli.run_page(__doc__, page.analyze, page.main)
