import matplotlib

matplotlib.use("Agg")

import numpy as np

from mcdgs.diagnostics.guides_diagnostics import transmission


def test_the_transmission_has_no_value_where_too_few_rays_arrive():
    intensity = {"a": np.array([10.0, 10.0, 0.0]), "b": np.array([4.0, 1.0, 1.0])}
    rays = {"a": np.array([100.0, 100.0, 0.0]), "b": np.array([40.0, 5.0, 40.0])}
    result = transmission(intensity, rays, "a", "b")
    assert result[0] == 0.4
    assert np.isnan(result[1:]).all()  # too few rays; nothing at the start
