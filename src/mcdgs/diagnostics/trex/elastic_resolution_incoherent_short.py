"""The elastic resolution of T-Rex at a short wavelength, from vanadium: ``lambda0`` of 1 Å.

The page of :mod:`.diagnostics.trex.elastic_resolution`, which has the instrument, the runs, the
reduction and the figures, at ``LAMBDA0`` with the bender out. The lines are 0.9 to 38 meV wide: on
bins finer than ``ENERGY_STEP``, the tails of the widest are so sparse that the bins left empty,
which the fit drops, widen its Gaussian.

Run McStas, then reduce and draw::

    pixi run python -c "from mcdgs.diagnostics.trex.elastic_resolution_incoherent_short import page; page.main()"

Running the module only reduces the runs again, without McStas; with ``--simulate``, it runs McStas
first::

    pixi run python -m mcdgs.diagnostics.trex.elastic_resolution_incoherent_short
"""

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.trex.elastic_resolution import ElasticResolutionPage, TRexElasticResolution
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.model import Params

NAME = "trex_elastic_resolution_incoherent_short"
LAMBDA0 = 1.0  # Å, the central wavelength
ENERGY_STEP = 0.25  # meV, the bin width in E of the spectra and maps: the lines are 0.9 to 38 meV


# --8<-- [start:instrument]
def define_instrument(mode: Mode = "FF") -> TRexElasticResolution:
    """Return the instrument of this diagnostic: :class:`.TRexElasticResolution` at ``LAMBDA0``.

    Parameters
    ----------
    mode:
        The slits of the pulse-shaping and monochromatic choppers: ``"FF"``, the default, for
        high flux, ``"RR"`` for high resolution, or ``"RF"`` or ``"FR"`` between.

    Examples
    --------
    >>> define_instrument().params.lambda0
    1.0
    """
    # the defaults otherwise, in the mode
    params = Params(mode=mode, lambda0=LAMBDA0, source_masked=True)
    return TRexElasticResolution(params=params)


# --8<-- [end:instrument]

page = ElasticResolutionPage(NAME, define_instrument, ENERGY_STEP)


if __name__ == "__main__":
    args = cli.parse_args(__doc__)
    if args.simulate:
        page.main(out=args.out)  # McStas, then the reduction
    else:
        page.analyze(out=args.out)  # the reduction of the runs already there, without McStas
