import numpy as np

from mcdgs.diagnostics.trex.bender_scan import (
    BAND_LIMITS,
    BAND_WIDTH,
    define_instrument,
)
from mcdgs.reduction.binning import monitor_bins


def test_every_edge_of_a_band_is_an_edge_of_a_bin_of_the_sample_monitor():
    limits = define_instrument().sample_monitor.bin_limits
    assert limits["lambda"][:2] == BAND_LIMITS
    edges = monitor_bins(limits)["wavelength"]
    for edge in np.arange(BAND_LIMITS[0], BAND_LIMITS[1] + BAND_WIDTH / 2, BAND_WIDTH):
        assert np.isclose(edges.values, edge, rtol=0, atol=1e-12).any()
