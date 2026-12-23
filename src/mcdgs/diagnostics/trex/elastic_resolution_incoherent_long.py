"""The elastic resolution of T-Rex at a long wavelength, from vanadium: ``lambda0`` of 3 Å.

The page of :mod:`.diagnostics.trex.elastic_resolution`, which has the instrument, the runs, the
reduction and the figures, at ``LAMBDA0`` with the bender in: the beam goes through the bender and
the cold guide 4b instead of the thermal guide 4a of :mod:`.elastic_resolution_incoherent_short`.
The sub-pulses have about a ninth of the Ei of those at 1 Å, and their lines are down to about
0.1 meV wide in RR, so ``ENERGY_STEP`` is a fiftieth of that at 1 Å.

Run McStas, then reduce and draw::

    pixi run python -c "from mcdgs.diagnostics.trex.elastic_resolution_incoherent_long import page; page.main()"

Running the module only reduces the runs again, without McStas; with ``--simulate``, it runs McStas
first::

    pixi run python -m mcdgs.diagnostics.trex.elastic_resolution_incoherent_long
"""

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.trex.elastic_resolution import ElasticResolutionPage, TRexElasticResolution
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.model import Params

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
    >>> define_instrument().params.lambda0
    3.0
    >>> define_instrument().params.bender_in
    True
    """
    # the defaults otherwise, in the mode
    params = Params(mode=mode, lambda0=LAMBDA0, bender_in=BENDER_IN, source_masked=True)
    return TRexElasticResolution(params=params)


# --8<-- [end:instrument]

page = ElasticResolutionPage(NAME, define_instrument, ENERGY_STEP)


if __name__ == "__main__":
    args = cli.parse_args(__doc__)
    if args.simulate:
        page.main(out=args.out)  # McStas, then the reduction
    else:
        page.analyze(out=args.out)  # the reduction of the runs already there, without McStas
