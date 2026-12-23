"""The elastic resolution of CSPEC at a long wavelength, from vanadium: ``lambda0`` of 8 Å.

:mod:`.diagnostics.cspec.elastic_resolution` at ``LAMBDA0`` instead of the
3 Å of :class:`.Params`: the same instrument, :class:`.CSPECElasticResolution` with the vanadium
cylinder and the detector panels, the same two runs split at ``sample_pos``, and the same
reduction, fits and figures, into the folders and files of ``NAME``. Only ``lambda0`` changes:
the choppers are phased to it, and the source simulates its band. The sub-pulses have about
a seventh of the Ei of those at 3 Å, and their elastic lines are some 0.01 meV wide, under a
tenth of those at 3 Å, so the spectra and the S(Q, E) maps are binned in E by ``ENERGY_STEP``, a
fiftieth of the 3 Å bins. The Gaussians are fitted within ``FIT_RANGE`` of E = 0 only: the
elastic neutrons of a 15th sub-pulse, too weak for :func:`.sample_runs.subpulse_timing`, fall in
the window of the last one found, near E = 0.66 meV. The S(Q, E) maps are drawn within
``MAP_RANGE`` of E = 0, where the lines are.

Run McStas, then reduce and draw::

    pixi run python -c "from mcdgs.diagnostics.cspec.elastic_resolution_incoherent_long import page; page.main()"

Running the module only reduces the runs again, without McStas; with ``--simulate``, it runs McStas
first::

    pixi run python -m mcdgs.diagnostics.cspec.elastic_resolution_incoherent_long
"""

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.cspec.elastic_resolution import (
    CSPECElasticResolution,
    ElasticResolutionPage,
)
from mcdgs.instruments.cspec.model import Params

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
    >>> define_instrument().params.lambda0
    8.0
    """
    params = Params(lambda0=LAMBDA0, source_masked=True)  # the defaults otherwise
    return CSPECElasticResolution(params=params)


# --8<-- [end:instrument]

page = ElasticResolutionPage(
    NAME,
    define_instrument,
    energy_step=ENERGY_STEP,
    fit_range=FIT_RANGE,
    map_range=MAP_RANGE,
)


if __name__ == "__main__":
    args = cli.parse_args(__doc__)
    if args.simulate:
        page.main(out=args.out)  # McStas, then the reduction
    else:
        page.analyze(out=args.out)  # the reduction of the runs already there, without McStas
