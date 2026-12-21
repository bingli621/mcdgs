import numpy as np
import pytest

from mcdgs.diagnostics.trex.mask_a_source import (
    H_OVER_M_N,
    LAMBDA0,
    SOURCE_TIME_RESOLUTION,
    TRexMaskASource,
    check_region,
    clip_halfplane,
    define_instrument,
    numeric_train,
    opening_times,
    region_area,
    sampled_rectangle,
    transmit,
    transmit_train,
)
from mcdgs.instruments.trex.sources import wavelength_band

# the depth T-Rex's moderator emits from along the beam, as Polygon_ESS_butterfly prints it
EMISSION_Z = (-0.0470161, 0.0)


def test_both_sources_have_a_build_of_their_own_at_lambda0():
    plain, masked = define_instrument(), define_instrument(source_masked=True)
    assert isinstance(masked, TRexMaskASource)
    assert plain.name != masked.name
    assert plain.params.lambda0 == masked.params.lambda0 == LAMBDA0
    assert type(masked.source).__name__ == "Polygon_ESS_butterfly"
    (start, stop, bins), (l_start, l_stop, _) = masked.source_monitor.bin_limits.values()
    assert (stop - start) / bins == pytest.approx(SOURCE_TIME_RESOLUTION)
    assert (l_start, l_stop) == pytest.approx(wavelength_band(LAMBDA0), abs=0.005)


def test_the_train_has_numbers_where_the_source_has_parameter_names():
    train = numeric_train(define_instrument(source_masked=True))
    assert len(train) == 6
    assert all(isinstance(disk["speed"], float | int) for disk in train)
    assert all(isinstance(disk["delay"], float) for disk in train)
    assert numeric_train(define_instrument()) == train  # the same, the mask on or off


def test_a_window_is_widened_by_half_the_aperture_on_each_side():
    disk = {"speed": -10.0, "delay": 0.1, "beam": 0.0, "edges": [-18.0, 18.0], "path": 1.0,
            "aperture": 36.0}  # fmt: skip
    ((low, high),) = opening_times(disk)
    assert (low, high) == pytest.approx((0.1 - 0.01, 0.1 + 0.01))


def test_clipping_a_square_in_half():
    square = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]])
    half = clip_halfplane(square, 1.0, 0.0, 0.5)
    assert region_area([half]) == pytest.approx(0.5)
    assert len(clip_halfplane(square, 1.0, 0.0, -1.0)) == 0


def test_a_disk_open_half_the_time_passes_half_a_band_of_one_speed():
    # one speed, a whole number of turns of emission: half of it gets through
    disk = {"speed": 100.0, "delay": 0.0, "beam": 0.0, "edges": [0.0, 180.0], "path": 10.0,
            "aperture": 0.0}  # fmt: skip
    rectangle = sampled_rectangle((1e-3, 1e-3 + 1e-9), 0.05)
    passed = transmit([rectangle], disk, (0.0, 0.0), 0.0)
    assert region_area(passed) / region_area([rectangle]) == pytest.approx(0.5, rel=1e-6)


def test_the_trex_train_passes_what_mcstas_says_at_lambda0():
    masked = define_instrument(source_masked=True)
    band = wavelength_band(LAMBDA0)
    rectangle = sampled_rectangle((band[0] / H_OVER_M_N, band[1] / H_OVER_M_N), 3 * 2.857e-3)
    stages = transmit_train(
        rectangle, numeric_train(masked), EMISSION_Z, masked.source.path_spread_fraction
    )
    # Polygon_ESS_butterfly in McStas 3.10, chopper-lib 4.4.2: 29 polygons, acceptance 0.00688148
    assert [len(stage) for stage in stages][-1] == 29
    assert region_area(stages[-1]) / region_area([rectangle]) == pytest.approx(0.00688148, rel=1e-4)
    assert check_region(stages[-1], stages[-1]) == 0
    with pytest.raises(ValueError):
        check_region(stages[-1], stages[-2])
