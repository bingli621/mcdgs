import math
from dataclasses import dataclass, replace

import numpy as np
import pytest

from mcdgs.core import components
from mcdgs.core.components import (
    Commodus_I3,
    Component,
    ESS_butterfly,
    Incoherent,
    Monitor_nD,
    NXdisk_chopper,
    Phonon_simple,
    Pol_bender,
    Polygon_Commodus_I3,
    Polygon_ESS_butterfly,
    SpinWave_BCO,
)
from mcdgs.core.components.sources.chopper_train import aperture, chopper_train


@dataclass(kw_only=True, repr=False)
class Slit(Component):
    xwidth: float
    yheight: float


def test_every_component_class_is_one_mcstas_component():
    import mcdgs.instruments.trex.model  # noqa: F401  (defines its components: none subclassed)

    exported = [getattr(components, name) for name in components.__all__]
    classes = [c for c in exported if c is not Component]
    # only the class of a McStas component that extends another subclasses that one
    extends = {Polygon_ESS_butterfly: ESS_butterfly, Polygon_Commodus_I3: Commodus_I3}
    assert all(c.__bases__ == (extends.get(c, Component),) for c in classes)
    assert {
        c.__name__: [s.__name__ for s in c.__subclasses__()] for c in classes if c.__subclasses__()
    } == {"ESS_butterfly": ["Polygon_ESS_butterfly"], "Commodus_I3": ["Polygon_Commodus_I3"]}


def test_the_mcstas_parameters_leave_out_the_instance_keywords():
    slit = Slit(
        name="slit",
        at=[0, 0, 1],
        rotated=[0, "omega", 0],
        relative="origin",
        _at_reference="arm",
        _rotated_reference="arm",
        when="flag == 1",
        group="slits",
        jump="myself ITERATE 5",
        split="n_split",
        extend="hit = SCATTERED;",
        xwidth=0.1,
        yheight=0.2,
    )
    assert slit.mcstas_parameters() == {"xwidth": 0.1, "yheight": 0.2}


def test_at_relative_and_rotated_relative_override_relative_each_for_its_own():
    slit = Slit(relative="arm", xwidth=0.1, yheight=0.2)
    assert (slit.at_relative, slit.rotated_relative) == ("arm", "arm")
    slit.at_relative = "origin"
    assert (slit.at_relative, slit.rotated_relative) == ("origin", "arm")
    slit = Slit(xwidth=0.1, yheight=0.2)
    slit.rotated_relative = "origin"
    assert (slit.at_relative, slit.rotated_relative) == (None, "origin")


def test_at_relative_set_to_none_follows_relative_again_and_replace_keeps_it():
    slit = Slit(relative="arm", xwidth=0.1, yheight=0.2)
    slit.at_relative = "origin"
    assert replace(slit, relative="other").at_relative == "origin"
    slit.at_relative = None
    assert replace(slit, relative="other").at_relative == "other"


def test_repr_is_a_table_of_the_fields_under_the_name():
    text = repr(Slit(name="slit", at=[0, 0, 1], xwidth=0.1, yheight=1 / 3))
    assert text.startswith("slit (Slit):\n")
    assert "rotated" in text and "[0, 0, 0]" in text
    assert "0.333333" in text
    assert repr(Slit(xwidth=0.1, yheight=0.2)).startswith("Slit:\n")


def test_repr_shows_the_placement_as_read_and_not_relative_or_the_protected_fields():
    slit = Slit(relative="arm", xwidth=0.1, yheight=0.2)
    slit.rotated_relative = "origin"
    rows = [line.split()[0] for line in repr(slit).splitlines()[3:]]
    assert rows[:4] == ["at", "at_relative", "rotated", "rotated_relative"]
    assert "relative" not in rows and not any(row.startswith("_") for row in rows)
    assert "origin" in repr(slit)


def test_placement_gives_at_and_rotated_with_their_references():
    slit = Slit(at=[0, 0, 1], relative="arm", xwidth=0.1, yheight=0.2)
    slit.rotated_relative = "origin"
    assert slit.placement() == {
        "at": [0, 0, 1],
        "at_relative": "arm",
        "rotated": [0, 0, 0],
        "rotated_relative": "origin",
    }


@pytest.mark.parametrize(
    ("relative", "at_relative", "rotated_relative", "shared"),
    [
        ("arm", None, None, "arm"),  # the shorthand
        (None, "arm", "arm", "arm"),  # each set apart, to the same
        ("arm", "arm", None, "arm"),  # one set apart, to the shorthand's
        (None, None, None, None),  # the lab frame
    ],
)
def test_placement_gives_relative_alone_when_both_share_a_reference(
    relative, at_relative, rotated_relative, shared
):
    slit = Slit(at=[0, 0, 1], relative=relative, xwidth=0.1, yheight=0.2)
    slit.at_relative = at_relative
    slit.rotated_relative = rotated_relative
    assert slit.placement() == {"at": [0, 0, 1], "rotated": [0, 0, 0], "relative": shared}


def ess_butterfly(**values):
    return ESS_butterfly(
        **{
            "name": "source",
            "sector": "W",
            "beamline": 7,
            "acc_power": 2,
            "yheight": 0.03,
            "cold_frac": 0.3,
            "dist": 2,
            "focus_xw": 0.095,
            "focus_yh": 0.035,
            "n_pulses": 1,
            "Lmin": 0.1,
            "Lmax": "lambda_max",
        }
        | values
    )


@pytest.mark.parametrize("sector", ['"W"', "w", "X"])
def test_ess_butterfly_needs_a_sector_letter(sector):
    source = ess_butterfly(sector=sector)
    with pytest.raises(ValueError, match="is not 'N', 'S', 'E' or 'W'"):
        source.mcstas_parameters()


def polygon_ess_butterfly(**values):
    """A Polygon_ESS_butterfly with one disk, with ``values`` replacing its defaults."""
    disk = {
        "speed": "nu_ps1",
        "delay": "delay_ps1",
        "beam": 180,
        "edges": [-10, 10, 107.5, 142.5],
        "path": 107.95,
        "aperture": 3.2,
    }
    return Polygon_ESS_butterfly(
        **{"name": "source", "Lmin": 1, "Lmax": 3, "choppers": [disk]} | values
    )


def test_polygon_ess_butterfly_has_the_defaults_of_ess_butterfly():
    masked, plain = polygon_ess_butterfly(), ESS_butterfly(name="source", Lmin=1, Lmax=3)
    assert {
        k: v for k, v in masked.mcstas_parameters().items() if k in plain.mcstas_parameters()
    } == (plain.mcstas_parameters())
    assert (masked.frequency, masked.pulse_length) == (plain.frequency, plain.pulse_length)


@pytest.mark.parametrize(
    ("values", "reason"),
    [
        ({"tfocus_width": 1e-4}, "time focusing"),
        ({"use_region": 0}, "use_region=0"),
        ({"noise_fraction": 0.1}, "noise_fraction=0.1"),
    ],
)
def test_polygon_ess_butterfly_runs_without_resample_where_mcstas_refuses_it(
    values, reason, capsys
):
    source = polygon_ess_butterfly(**values)
    parameters = source.mcstas_parameters()
    assert f"resample=1 does not go with {reason};" in capsys.readouterr().out
    assert parameters["resample"] == 0
    assert source.resample == 1  # the field stays as it is


def test_without_resample_polygon_ess_butterfly_takes_time_focusing_silently(capsys):
    source = polygon_ess_butterfly(resample=0, tfocus_width=1e-4, noise_fraction=0.1)
    assert source.mcstas_parameters()["resample"] == 0
    assert capsys.readouterr().out == ""


def test_monitor_nd_bin_limits_reads_every_axis_of_options():
    monitor = Monitor_nD(options="time limits=[0.01 0.1] bins=1800 lambda limits=[0.1 10] bins=495")
    assert monitor.bin_limits == {"time": (0.01, 0.1, 1800), "lambda": (0.1, 10.0, 495)}
    assert Monitor_nD(options="lambda limits=[0.5 5] bins=50").bin_limits == {
        "lambda": (0.5, 5.0, 50)
    }


def test_monitor_nd_bin_limits_is_empty_without_axes():
    assert Monitor_nD().bin_limits == {}
    assert Monitor_nD(options="x bins=4, y bins=3, list all, pixel id, t").bin_limits == {}


def test_two_benders_share_no_mirror():
    first = Pol_bender(xwidth=0.06, yheight=0.04, length=0.05, radius=7.2)
    second = Pol_bender(xwidth=0.06, yheight=0.04, length=0.05, radius=7.2)
    first.rTopUpPar[3] = 4.0
    assert second.rTopUpPar[3] == 2.0
    assert first.rTopDownPar[3] == 2.0


def test_the_chopper_counts_its_edges():
    chopper = NXdisk_chopper(slit_edges=[0, 10, 90, 100])
    assert chopper.mcstas_parameters()["n_edges"] == 4


PHONON = {  # what Phonon_simple requires, as in McStas
    "radius": 0.005, "yheight": 0.01, "sigma_abs": 0.171, "sigma_inc": 0.003,
    "a": 4.9508, "b": 9.405, "M": 207.2, "c": 13.75, "DW": 1.0, "T": 300.0,
}  # fmt: skip


def test_the_phonon_branch_ends_at_four_times_the_sound_velocity_over_the_lattice_constant():
    assert Phonon_simple(**PHONON).branch_maximum == pytest.approx(4 * 13.75 / 4.9508)


MAGNON = {  # what SpinWave_BCO requires, as in McStas
    "radius": 0.005, "yheight": 0.01, "a1": 4.0, "a2": 4.0, "a3": 4.0,
    "j": 1.0, "ja": 0.0, "jb": 0.0, "jc": 0.0, "S": 2.5, "D": 0.0, "B": 0.0, "T": 10.0,
    "e_steps_low": 50, "e_steps_high": 50,
}  # fmt: skip


def test_the_incoherent_scattering_length_follows_the_density_of_atoms():
    assert Incoherent().scattering_length == pytest.approx(13.827 / 508)  # m
    assert Incoherent(pack=0.5).scattering_length == pytest.approx(2 * 13.827 / 508)
    assert Incoherent(sigma_inc=80.27, Vc=30.0).scattering_length == pytest.approx(30 / 8027)


def test_the_aperture_is_that_of_chopper_lib():
    # chopper-lib's example: a 100 mm window on a 0.5 m disk with 100 mm openings. Its README
    # gives 14.4 deg, its formula, in Polygon_ESS_butterfly_image.instr, 14.34 deg
    disk = NXdisk_chopper(slit_edges=[-10, 10], radius=0.5, yheight=0.1, xwidth=0.1)
    reach = math.sqrt(0.5**2 - 0.05**2)
    assert aperture(disk) == pytest.approx(2 * math.degrees(math.atan2(0.05, reach - 0.1)))
    assert aperture(disk) == pytest.approx(14.339, abs=1e-3)
    # wider than the width over the radius of the beam crossing, 12.7 deg: the inner corners
    # stand furthest round the disk
    assert aperture(disk) > math.degrees(0.1 / (0.5 - 0.1 / 2))


def test_the_chopper_train_describes_each_disk_at_its_path():
    first = NXdisk_chopper(slit_edges=[-10, 10], nu="nu_a", delay="delay_a", beam_angle=180)
    second = NXdisk_chopper(slit_edges=[0, 5, 90, 95], nu=14, delay=0.001)
    assert chopper_train([(first, 10.0), (second, 20.0)]) == [
        {
            "speed": "nu_a",
            "delay": "delay_a",
            "beam": 180,
            "edges": [-10, 10],
            "path": 10.0,
            "aperture": aperture(first),
        },
        {
            "speed": 14,
            "delay": 0.001,
            "beam": 0,
            "edges": [0, 5, 90, 95],
            "path": 20.0,
            "aperture": aperture(second),
        },
    ]


def test_the_chopper_train_refuses_a_beam_angle_that_is_a_parameter():
    disk = NXdisk_chopper(slit_edges=[-10, 10], beam_angle="beam_a")
    with pytest.raises(TypeError, match="beam_a"):
        chopper_train([(disk, 10.0)])


def test_a_ferromagnet_of_couplings_along_c_disperses_as_one_cosine():
    magnon = SpinWave_BCO(**MAGNON | {"j": 0.0, "jc": -0.5, "FM": 1, "D": -0.1, "B": 1.0})
    qz = np.linspace(-np.pi / 4, np.pi / 4, 9)
    q = np.column_stack([np.zeros_like(qz), np.zeros_like(qz), qz])
    # 2 S |jc| (1 - cos(qz c)) plus the gap of the anisotropy and of the field
    gap = 0.1 * (2.5 - 0.5) + 0.11590188615547234 * 1.0
    expected = 2 * 2.5 * 0.5 * (1 - np.cos(qz * 4.0)) + gap
    assert magnon.dispersion(q) == pytest.approx(expected)


def test_a_field_splits_the_two_branches_of_an_antiferromagnet():
    magnon = SpinWave_BCO(**MAGNON | {"D": -0.05, "B": 0.5})
    q = [[np.pi / 8, 0.1, 0.2]]
    split = magnon.dispersion(q, mode=0) - magnon.dispersion(q, mode=1)
    assert split == pytest.approx(2 * 0.11590188615547234 * 0.5)


def test_an_unphysical_dispersion_is_nan_where_mcstas_would_stop():
    ferromagnet = SpinWave_BCO(**MAGNON | {"FM": 1})  # j > 0: the energy is negative
    assert np.isnan(ferromagnet.dispersion([[np.pi / 4, 0, 0]])).all()
