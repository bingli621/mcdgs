"""T-Rex up to its sample monitor, for the diagnostics of the masked source.

:mod:`.diagnostics.trex.masked_source`, :mod:`.diagnostics.trex.mask_a_source` and
:mod:`.diagnostics.trex.mask_validation` run it.
"""

from mcdgs.diagnostics.masked_source import LAMBDA_RESOLUTION, TIME_RESOLUTION
from mcdgs.instruments.trex.model import DEFAULT_PARAMS, Params, TRex
from mcdgs.instruments.trex.monitors import sample_monitor
from mcdgs.instruments.trex.sources import wavelength_band


class TRexToSampleMonitor(TRex):
    """T-Rex from the source to its sample monitor, without a sample, with finer bins there.

    The beamstop and the banana detector, after the sample, are left out. The sample monitor
    spans the band of the source, with time and wavelength bins finer than those of T-Rex, to
    show the shape of each sub-pulse.

    Parameters
    ----------
    params:
        Control parameters.
    lambda_resolution:
        The wavelength bin of the sample monitor, in Å.
    time_resolution:
        Its time bin, in s.
    """

    name = "trex_to_sample_monitor"  # the McStas instrument name

    def __init__(
        self,
        params: Params = DEFAULT_PARAMS,
        lambda_resolution: float = LAMBDA_RESOLUTION,
        time_resolution: float = TIME_RESOLUTION,
    ) -> None:
        super().__init__(params=params)
        # after the sample monitor
        del self.beamstop
        del self.banana_detector
        self.sample_monitor = sample_monitor(  # in its place, with finer bins
            lambda_limits=wavelength_band(params.lambda0),
            lambda_resolution=lambda_resolution,
            time_resolution=time_resolution,
        )
