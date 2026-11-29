import numpy as np

from mcdgs.diagnostics.trex.bender_scan import (
    BAND_LIMITS,
    BAND_WIDTH,
    TRexBenderScan,
    define_instrument,
)
from mcdgs.instruments.trex.model import Params, TRex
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
    instrument.update_params(lambda0=3.0)
    assert_bands_on_bin_edges(instrument)


def test_the_instrument_of_the_scan_is_trex_to_the_sample_parked_with_the_bender_in():
    instrument = define_instrument()
    assert isinstance(instrument, TRexBenderScan) and instrument.name == "trex_bender_scan"
    assert instrument.params == Params(lambda0=None, rrm=0, bender_in=True)
    params = Params(lambda0=None, rrm=0, bender_in=True)
    trex = TRex(params=params)
    # T-Rex up to the sample monitor: the beamstop and the banana detector are left out
    expected = [n for n in trex.components if n not in ("beamstop", "banana_detector")]
    assert list(instrument.components) == expected
    assert list(instrument.components)[-1] == "sample_monitor"
    # all but the sample monitor, which covers only the bands
    others = {n: c for n, c in instrument.components.items() if n != "sample_monitor"}
    assert others == {n: c for n, c in trex.components.items() if n in others}
    assert instrument.instr_params == trex.instr_params  # bender_in = 1, every chopper parked
    assert all(p.value == 0 for p in instrument.instr_params if p.name.startswith("nu_"))
