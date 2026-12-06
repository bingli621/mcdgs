import numpy as np
import pytest

from mcdgs.core import rotation
from mcdgs.diagnostics.trex import powder_diffraction
from mcdgs.diagnostics.trex import single_crystal_magnon as diagnostic
from mcdgs.diagnostics.trex.solid_angles import detector_window


def test_the_crystal_turns_by_omega_on_the_instrument_of_the_scan():
    trex = diagnostic.define_instrument()
    assert trex.sample.component_name == "SpinWave_BCO"
    assert trex.sample.split == diagnostic.SAMPLE_SPLIT
    assert list(trex.sample.rotated) == [0, "omega", 0]
    assert "omega" in {param.name for param in trex.instr_params}
    assert trex.params.lambda0 == 2.0


def test_the_scan_starts_from_the_beam_of_the_same_instrument_settings():
    assert diagnostic.BEAM_RUN == powder_diffraction.TO_SAMPLE
    assert diagnostic.define_instrument().params == powder_diffraction.define_instrument().params


def test_the_scan_runs_from_30_to_60_degrees():
    assert (diagnostic.OMEGAS[0], diagnostic.OMEGAS[-1]) == (30.0, 60.0)


@pytest.mark.parametrize("omega", [30.0, 45.0, 60.0])
def test_the_window_covers_the_detector_at_every_angle_of_the_scan(omega):
    window = diagnostic.scan_window()
    lab = detector_window()
    # the window's direction in the lab, with the crystal at omega
    target = rotation(0.0, omega, 0.0).T @ [window["target_x"], 0.0, window["target_z"]]
    off = np.degrees(
        np.arctan2(target[0], target[2]) - np.arctan2(lab["target_x"], lab["target_z"])
    )
    assert window["focus_aw"] / 2 >= lab["focus_aw"] / 2 + abs(off) - 1e-9
    assert window["focus_ah"] == lab["focus_ah"]
