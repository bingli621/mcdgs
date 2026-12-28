"""The elastic resolution of CSPEC at a long wavelength, from vanadium: ``lambda0`` of 8 Å.

The page of :mod:`.diagnostics.cspec.elastic_resolution` at ``LAMBDA0``. The sub-pulses have about a
seventh of the Ei of those at 3 Å, and their lines are some 0.01 meV wide, so ``ENERGY_STEP`` is a
fiftieth of that at 3 Å. The Gaussians are fitted within ``FIT_RANGE`` of E = 0 only: the elastic
neutrons of a 15th sub-pulse, too weak for :func:`.sample_runs.subpulse_timing`, fall in the window
of the last one found, near E = 0.66 meV.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.cspec.elastic_resolution_incoherent_long [--simulate]
"""

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.cspec.elastic_resolution import (
    CSPECElasticResolution,
    ElasticResolutionPage,
)
from mcdgs.instruments.cspec.model import CSPECCtrlParams

NAME = "cspec_elastic_resolution_incoherent_long"
LAMBDA0 = 8.0  # Å, the central wavelength
ENERGY_STEP = 0.001  # meV, the bin width in E of the spectra and maps: the lines are ~0.01 meV
FIT_RANGE = 0.5  # meV, the fits keep the bins of |E| up to this
MAP_RANGE = 1.0  # meV, the maps are drawn for |E| up to this


# --8<-- [start:instrument]
def define_instrument() -> CSPECElasticResolution:
    """Return the instrument of this diagnostic: :class:`.CSPECElasticResolution` at ``LAMBDA0``.

    Examples
    --------
    >>> define_instrument().ctrl_params.lambda0
    8.0
    """
    ctrl_params = CSPECCtrlParams(lambda0=LAMBDA0, source_masked=True)  # the defaults otherwise
    return CSPECElasticResolution(ctrl_params=ctrl_params)


# --8<-- [end:instrument]

page = ElasticResolutionPage(
    NAME,
    define_instrument,
    energy_step=ENERGY_STEP,
    fit_range=FIT_RANGE,
    map_range=MAP_RANGE,
)


if __name__ == "__main__":
    cli.run_page(__doc__, page.analyze, page.main)
