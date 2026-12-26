from dataclasses import replace

from mcdgs.diagnostics.trex.extraction import Extraction, ExtractionCtrlParams
from mcdgs.diagnostics.trex.source import TRexSource, TRexSourceCtrlParams
from mcdgs.instruments.trex.model import CtrlParams, TRex
from mcdgs.instruments.trex.sources import source

UP_TO_THE_BEAM_MONITOR = [
    "origin", "source", "source_monitor", "arm_nboa", "guide_1", "guide_2", "guide_3",
    "arm_guide_4", "guide_4a", "bender", "guide_4b", "beam_monitor",
]  # fmt: skip


def test_the_extraction_is_trex_up_to_the_beam_monitor():
    extraction = Extraction(ExtractionCtrlParams())
    assert list(extraction.components) == UP_TO_THE_BEAM_MONITOR
    trex = TRex(CtrlParams())
    for name, component in extraction.components.items():
        if name not in ("source", "source_monitor", "beam_monitor"):
            assert component == trex.components[name], name
    # the extraction has no choppers, so the plain source, in the widest band, as the beam monitor
    assert extraction.source == source(0.1, 10.0)
    assert extraction.source_monitor == TRexSource(TRexSourceCtrlParams()).source_monitor
    assert extraction.beam_monitor == replace(
        trex.beam_monitor, options=extraction.beam_monitor.options
    )
