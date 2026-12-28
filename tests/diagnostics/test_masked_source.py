import json
from dataclasses import dataclass

import pytest

from mcdgs.core import Beamline, CtrlParams, Instrument
from mcdgs.core.components import Arm, Polygon_Commodus_I3
from mcdgs.diagnostics.let.masked_source import define_instrument
from mcdgs.diagnostics.masked_source import read_acceptance, run_source


@dataclass(frozen=True)
class NoCtrlParams(CtrlParams):
    """No control parameters."""


def test_run_source_needs_a_time_and_wavelength_monitor():
    class NoMonitor(Instrument):
        """A source and, where the sample monitor should be, an arm."""

        name = "no_monitor"

        def create_components(self, ctrl_params, sample=None):
            beamline = Beamline()
            beamline.source = Arm()
            beamline.sample_monitor = Arm()
            return beamline

    with pytest.raises(TypeError, match="sample_monitor is a Arm, not a Monitor_nD"):
        run_source(NoMonitor(NoCtrlParams()), "never_run", ncount=1, seed=1)


def test_the_acceptance_of_the_isis_source_is_the_mean_factor_of_its_weights(tmp_path):
    source = define_instrument(source_masked=True).source
    assert isinstance(source, Polygon_Commodus_I3)
    (tmp_path / "source.json").write_text(json.dumps({"acceptance": 0.5}))  # the area share
    assert read_acceptance(tmp_path, source) is None
    (tmp_path / "source_sampling.json").write_text(json.dumps({"acceptance": 0.0106}))
    assert read_acceptance(tmp_path, source) == 0.0106
