from pathlib import Path

import pytest

from mcdgs.diagnostics.powder_intensities import read_reflections


def test_a_laz_file_gives_its_reflections_and_cross_sections(tmp_path: Path):
    laz = tmp_path / "powder.laz"
    laz.write_text(
        "# Vc              254.52423 volume of unit cell in [A^3]\n"
        "# sigma_abs         2.77542 absorption\n"
        "# sigma_inc         0.11323 incoherent\n"
        "# H   K   L     Mult    dspc                   |Fc|^2\n"
        "   0    1    2     6       3.47871      0.50414677E+01\n"
        "   1    0    4     6       2.55010      0.57669010E+01\n"
    )
    powder = read_reflections(laz)
    assert powder.cell_volume == pytest.approx(254.52423)
    assert powder.sigma_abs == pytest.approx(2.77542)
    assert powder.sigma_inc == pytest.approx(0.11323)
    assert powder.hkl.tolist() == [[0, 1, 2], [1, 0, 4]]
    assert powder.f2 == pytest.approx([5.0414677, 5.7669010])
