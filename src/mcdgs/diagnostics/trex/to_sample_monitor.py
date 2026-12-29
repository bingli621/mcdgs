"""T-Rex up to its sample monitor, for the diagnostics of the masked source.

:mod:`.diagnostics.trex.masked_source`, :mod:`.diagnostics.trex.mask_a_source` and
:mod:`.diagnostics.trex.mask_validation` run it.
"""

from mcdgs.diagnostics.masked_source import LAMBDA_RESOLUTION, TIME_RESOLUTION
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
from mcdgs.instruments.trex.monitors import sample_monitor
from mcdgs.instruments.trex.sources import wavelength_band


def cut_to_sample_monitor(
    ctrl_params: TRexCtrlParams,
    name: str,
    lambda_resolution: float = LAMBDA_RESOLUTION,
    time_resolution: float = TIME_RESOLUTION,
) -> TRex:
    """Return T-Rex from the source to its sample monitor, without a sample, with finer bins there.

    The beamstop and the banana detector, after the sample, are left out. The sample monitor
    spans the band of the source, with time and wavelength bins finer than those of T-Rex, to
    show the shape of each sub-pulse.

    Parameters
    ----------
    ctrl_params:
        Control parameters: those given are those of the section.
    name:
        Its McStas instrument name, which gives it a build folder of its own.
    lambda_resolution:
        The wavelength bin of the sample monitor, in Å.
    time_resolution:
        Its time bin, in s.
    """
    trex = TRex(ctrl_params).section(before="beamstop", name=name)
    trex.sample_monitor = sample_monitor(  # in its place, with finer bins
        lambda_limits=wavelength_band(ctrl_params.lambda0),
        lambda_resolution=lambda_resolution,
        time_resolution=time_resolution,
    )
    return trex
