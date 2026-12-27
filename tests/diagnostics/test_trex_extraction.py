from dataclasses import replace

from mcdgs.diagnostics.trex.extraction import define_instrument
from mcdgs.diagnostics.trex.source import define_instrument as define_source
from mcdgs.instruments.trex.model import CtrlParams, TRex

UP_TO_THE_BEAM_MONITOR = [
    "origin", "source", "source_monitor", "arm_nboa", "guide_1", "guide_2", "guide_3",
    "arm_guide_4", "guide_4a", "bender", "guide_4b", "beam_monitor",
]  # fmt: skip


def test_the_extraction_is_trex_up_to_the_beam_monitor():
    extraction = define_instrument()
    assert list(extraction.components) == UP_TO_THE_BEAM_MONITOR
    trex = TRex(CtrlParams())
    for name, component in extraction.components.items():
        if name not in ("source", "source_monitor", "beam_monitor"):
            assert component == trex.components[name], name
    # the widest band, and no mask: the choppers are parked
    assert (extraction.source.Lmin, extraction.source.Lmax) == (0.1, 10.0)
    assert extraction.source.choppers == []
    assert extraction.source_monitor == define_source().source_monitor
    assert extraction.beam_monitor == replace(
        trex.beam_monitor, options=extraction.beam_monitor.options
    )
