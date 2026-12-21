import json

from mcdgs.core.components import Polygon_Commodus_I3
from mcdgs.diagnostics.let.masked_source import LETToSampleMonitor, define_instrument
from mcdgs.diagnostics.masked_source import read_acceptance
from mcdgs.instruments.let.model import LET


def test_the_instrument_ends_at_the_sample_monitor_of_let():
    plain = define_instrument()
    names = list(plain.components)
    assert names == [n for n in LET().components if n not in ("detector_arm", "banana_detector")]
    assert names[-1] == "sample_monitor"
    assert plain.sample_monitor == LET().sample_monitor


def test_each_source_has_a_build_of_its_own():
    plain, masked = define_instrument(), define_instrument(source_masked=True)
    assert isinstance(masked, LETToSampleMonitor)
    assert (plain.name, masked.name) == ("let_to_sample_monitor", "let_to_sample_monitor_masked")
    # one source, its mask switched by the instrument parameter source_masked
    assert type(plain.source).__name__ == type(masked.source).__name__ == "Polygon_Commodus_I3"
    assert (plain.params.source_masked, masked.params.source_masked) == (False, True)


def test_the_acceptance_of_the_isis_source_is_the_mean_factor_of_its_weights(tmp_path):
    source = define_instrument(source_masked=True).source
    assert isinstance(source, Polygon_Commodus_I3)
    (tmp_path / "source.json").write_text(json.dumps({"acceptance": 0.5}))  # the area share
    assert read_acceptance(tmp_path, source) is None
    (tmp_path / "source_sampling.json").write_text(json.dumps({"acceptance": 0.0106}))
    assert read_acceptance(tmp_path, source) == 0.0106
