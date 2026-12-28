"""The elastic resolution of CSPEC, from vanadium, at the ``lambda0`` of its defaults, 3 Å.

The page of :mod:`.diagnostics.cspec.elastic_resolution` at the defaults of :class:`.CSPECCtrlParams`.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.cspec.elastic_resolution_incoherent_short [--simulate]
"""

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.cspec.elastic_resolution import (
    CSPECElasticResolution,
    ElasticResolutionPage,
)
from mcdgs.instruments.cspec.model import CSPECCtrlParams

NAME = "cspec_elastic_resolution_incoherent_short"


# --8<-- [start:instrument]
def define_instrument() -> CSPECElasticResolution:
    """Return the instrument of this diagnostic: :class:`.CSPECElasticResolution` at its defaults."""
    ctrl_params = CSPECCtrlParams(source_masked=True)  # the defaults, with the masked source
    return CSPECElasticResolution(ctrl_params=ctrl_params)


# --8<-- [end:instrument]

page = ElasticResolutionPage(NAME, define_instrument)


if __name__ == "__main__":
    cli.run_page(__doc__, page.analyze, page.main)
