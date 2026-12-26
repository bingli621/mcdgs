import numpy as np

from mcdgs.diagnostics.trex.bender_scan import (
    BAND_LIMITS,
    BAND_WIDTH,
    TRexBenderScan,
    define_instrument,
)
from mcdgs.reduction.binning import monitor_bins


def assert_bands_on_bin_edges(instrument: TRexBenderScan) -> None:
    limits = instrument.sample_monitor.bin_limits
    assert limits["lambda"][:2] == BAND_LIMITS
    edges = monitor_bins(limits)["wavelength"]
    for edge in np.arange(BAND_LIMITS[0], BAND_LIMITS[1] + BAND_WIDTH / 2, BAND_WIDTH):
        assert np.isclose(edges.values, edge, rtol=0, atol=1e-12).any()


def test_every_edge_of_a_band_is_an_edge_of_a_bin_of_the_sample_monitor():
    assert_bands_on_bin_edges(define_instrument())


def test_the_sample_monitor_keeps_the_bands_when_lambda0_changes():
    instrument = define_instrument()
    instrument.update_ctrl_params(lambda0=3.0)
    assert_bands_on_bin_edges(instrument)
