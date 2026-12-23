"""The elastic resolution of CSPEC, from vanadium, at the ``lambda0`` of its defaults, 3 Å.

The page of :mod:`.diagnostics.cspec.elastic_resolution`, which has the instrument, the runs, the
reduction and the figures, at the defaults of :class:`.Params`.

Run McStas, then reduce and draw::

    pixi run python -c "from mcdgs.diagnostics.cspec.elastic_resolution_incoherent_short import page; page.main()"

Running the module only reduces the runs again, without McStas; with ``--simulate``, it runs McStas
first::

    pixi run python -m mcdgs.diagnostics.cspec.elastic_resolution_incoherent_short
"""

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.cspec.elastic_resolution import (
    CSPECElasticResolution,
    ElasticResolutionPage,
)
from mcdgs.instruments.cspec.model import Params

NAME = "cspec_elastic_resolution_incoherent_short"


# --8<-- [start:instrument]
def define_instrument() -> CSPECElasticResolution:
    """Return the instrument of this diagnostic: :class:`.CSPECElasticResolution` at its defaults."""
    params = Params(source_masked=True)  # the defaults, with the masked source
    return CSPECElasticResolution(params=params)


# --8<-- [end:instrument]

page = ElasticResolutionPage(NAME, define_instrument)


if __name__ == "__main__":
    args = cli.parse_args(__doc__)
    if args.simulate:
        page.main(out=args.out)  # McStas, then the reduction
    else:
        page.analyze(out=args.out)  # the reduction of the runs already there, without McStas
