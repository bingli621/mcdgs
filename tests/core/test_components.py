import math
from dataclasses import dataclass, replace

import numpy as np
import pytest

from mcdgs.core import components
from mcdgs.core.components import (
    Arm,
    Commodus_I3,
    Component,
    ESS_butterfly,
    FlatEllipse_finite_mirror,
    Guide_channeled,
    Guide_gravity,
    Incoherent,
    Isotropic_Sqw,
    Monitor_nD,
    NXdisk_chopper,
    Phonon_simple,
    Pol_bender,
    Polygon_Commodus_I3,
    Polygon_ESS_butterfly,
    PowderN,
    Progress_bar,
    SpinWave_BCO,
)
from mcdgs.core.components.sources.chopper_train import aperture, chopper_train


@dataclass(kw_only=True, repr=False)
class Slit(Component):
    xwidth: float
    yheight: float


def test_the_component_name_is_the_class_name():
    assert Slit(xwidth=0.1, yheight=0.2).component_name == "Slit"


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


def test_by_default_a_component_is_at_the_absolute_origin_with_no_instance_keyword():
    slit = Slit(xwidth=0.1, yheight=0.2)
    assert (slit.at, slit.rotated, slit.at_relative) == ([0, 0, 0], [0, 0, 0], None)
    assert (slit.at_relative, slit.rotated_relative) == (None, None)
    assert [slit.when, slit.group, slit.jump, slit.split, slit.extend] == [None] * 5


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


def test_the_name_is_not_compared():
    assert Slit(name="a", xwidth=0.1, yheight=0.2) == Slit(name="b", xwidth=0.1, yheight=0.2)


def test_repr_is_a_table_of_the_fields_under_the_name():
    text = repr(Slit(name="slit", at=[0, 0, 1], xwidth=0.1, yheight=1 / 3))
    assert text.startswith("slit (Slit):\n")
    assert "rotated" in text and "[0, 0, 0]" in text
    assert "0.333333" in text
    assert repr(Slit(xwidth=0.1, yheight=0.2)).startswith("Slit:\n")


def test_repr_shows_the_other_instance_keywords_only_when_set():
    assert "split" not in repr(Slit(xwidth=0.1, yheight=0.2))
    assert "split" in repr(Slit(split=10, xwidth=0.1, yheight=0.2))


def test_repr_shows_the_placement_as_read_and_not_relative_or_the_protected_fields():
    slit = Slit(relative="arm", xwidth=0.1, yheight=0.2)
    slit.rotated_relative = "origin"
    rows = [line.split()[0] for line in repr(slit).splitlines()[3:]]
    assert rows[:4] == ["at", "at_relative", "rotated", "rotated_relative"]
    assert "relative" not in rows and not any(row.startswith("_") for row in rows)
    assert "origin" in repr(slit)


def test_repr_shows_relative_alone_when_both_share_a_reference():
    rows = [
        line.split()[0]
        for line in repr(Slit(relative="arm", xwidth=0.1, yheight=0.2)).splitlines()[3:]
    ]
    assert rows[:3] == ["at", "rotated", "relative"]
    assert "at_relative" not in rows and "rotated_relative" not in rows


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


def test_progress_bar():
    assert Progress_bar().percent == 10  # McStas's default
    assert Progress_bar(percent=20).mcstas_parameters() == {"percent": 20}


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


def test_ess_butterfly():
    assert ess_butterfly().mcstas_parameters() == {
        "Lmin": 0.1,
        "Lmax": "lambda_max",
        "sector": "W",
        "beamline": 7,
        "acc_power": 2,
        "yheight": 0.03,
        "cold_frac": 0.3,
        "dist": 2,
        "focus_xw": 0.095,
        "focus_yh": 0.035,
        "n_pulses": 1,
        "c_performance": 1,
        "t_performance": 1,
        "target_index": 0,
        "tmax_multiplier": 3,
        "tfocus_dist": 0,
        "tfocus_time": 0,
        "tfocus_width": 0,
    }


def test_ess_butterfly_needs_only_the_wavelength_band():
    source = ESS_butterfly(Lmin=0.1, Lmax=10.0)
    assert (source.sector, source.beamline, source.acc_power) == ("W", 7, 2)
    assert source.cold_frac == 0.5  # McStas's default
    with pytest.raises(TypeError, match="Lmax"):
        ESS_butterfly(Lmin=0.1)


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


def test_polygon_ess_butterfly_has_the_parameters_of_ess_butterfly_and_its_own():
    parameters = polygon_ess_butterfly().mcstas_parameters()
    assert ess_butterfly().mcstas_parameters().keys() < parameters.keys()
    assert parameters.keys() - ess_butterfly().mcstas_parameters().keys() == {
        "choppers",
        "chopper_count",
        "filename",
        "path_spread_fraction",
        "noise_fraction",
        "emission_depth",
        "use_region",
        "resample",
        "save_polygons",
        "verify_acceptance",
    }
    assert parameters["chopper_count"] == 1
    assert parameters["filename"] == "source"  # unset: the component's name, not McStas's NULL


def test_polygon_ess_butterfly_has_the_defaults_of_ess_butterfly():
    masked, plain = polygon_ess_butterfly(), ESS_butterfly(name="source", Lmin=1, Lmax=3)
    assert {
        k: v for k, v in masked.mcstas_parameters().items() if k in plain.mcstas_parameters()
    } == (plain.mcstas_parameters())
    assert (masked.frequency, masked.pulse_length) == (plain.frequency, plain.pulse_length)


def test_polygon_ess_butterfly_without_choppers_is_ess_butterfly():
    source = Polygon_ESS_butterfly(Lmin=1, Lmax=3)
    assert source.choppers == []
    assert source.mcstas_parameters()["chopper_count"] == 0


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


def test_polygon_ess_butterfly_names_every_reason_it_runs_without_resample(capsys):
    polygon_ess_butterfly(use_region=0, noise_fraction=0.1).mcstas_parameters()
    assert "with use_region=0, noise_fraction=0.1;" in capsys.readouterr().out


def test_arm_has_no_mcstas_parameters():
    arm = Arm(name="sample_arm", at=[0, 0, 160], rotated=[0, "a3", 0], relative="origin")
    assert arm.mcstas_parameters() == {}


def guide_gravity(**values):
    return Guide_gravity(
        name="guide_1",
        w1=0.089955,
        h1=0.029992,
        w2=0.082455,
        h2=0.034937,
        l=0.9994,
        mleft=1.5,
        mright=1.5,
        mtop=4,
        mbottom=4,
        **values,
    )


def test_guide_gravity():
    parameters = guide_gravity().mcstas_parameters()
    assert len(parameters) == 23
    assert parameters["l"] == 0.9994
    assert parameters["mtop"] == 4
    assert parameters["m"] == 1.0  # McStas's default


def test_guide_gravity_needs_only_its_entrance_and_length():
    guide = Guide_gravity(w1=0.05, h1=0.1, l=2)
    assert (guide.w2, guide.h2, guide.mleft) == (0, 0, -1)  # McStas's defaults
    with pytest.raises(TypeError, match="'l'"):
        Guide_gravity(w1=0.05, h1=0.1)


def test_guide_channeled_needs_only_its_entrance_and_length():
    guide = Guide_channeled(w1=0.04, h1=0.09, l=1.98)
    assert (guide.w2, guide.h2, guide.m, guide.mx, guide.my) == (0, 0, 0, 1, 1)  # McStas's
    with pytest.raises(TypeError, match="'l'"):
        Guide_channeled(w1=0.04, h1=0.09)


def test_a_nested_mirror_optic_needs_no_parameter():
    parameters = FlatEllipse_finite_mirror().mcstas_parameters()
    assert len(parameters) == 17
    assert (parameters["nummirror"], parameters["mf"], parameters["mb"]) == (9, 4, 0)  # McStas's
    assert parameters["rfront_inner_file"] is None  # McStas's "NULL"


def test_commodus_i3_needs_only_its_energy_band():
    source = Commodus_I3(E0=3.36, E1=4.07)
    assert (source.Face, source.dist, source.beamcurrent) == ("TS1_S04_Merlin.mcstas", 1.7, 1)
    with pytest.raises(TypeError, match="'E1'"):
        Commodus_I3(E0=3.36)


def test_monitor_nd():
    monitor = Monitor_nD(
        name="lambda_monitor",
        at=[0, 0, 0.5],
        relative="sample_arm",
        xwidth=0.1,
        yheight=0.1,
        options="lambda limits=[0.5 5] bins=50",
    )
    parameters = monitor.mcstas_parameters()
    assert len(parameters) == 19
    assert parameters["options"] == "lambda limits=[0.5 5] bins=50"
    assert "user0" not in parameters and "username0" not in parameters


def test_monitor_nd_defaults_are_mcstas_s():
    monitor = Monitor_nD()
    assert (monitor.min, monitor.max) == (-1e40, 1e40)
    assert (monitor.options, monitor.filename, monitor.geometry) == (None, None, None)
    assert (monitor.bins, monitor.restore_neutron, monitor.nowritefile) == (0, 0, 0)


def test_monitor_nd_bin_limits_reads_every_axis_of_options():
    monitor = Monitor_nD(options="time limits=[0.01 0.1] bins=1800 lambda limits=[0.1 10] bins=495")
    assert monitor.bin_limits == {"time": (0.01, 0.1, 1800), "lambda": (0.1, 10.0, 495)}
    assert Monitor_nD(options="lambda limits=[0.5 5] bins=50").bin_limits == {
        "lambda": (0.5, 5.0, 50)
    }


def test_monitor_nd_bin_limits_is_empty_without_axes():
    assert Monitor_nD().bin_limits == {}
    assert Monitor_nD(options="x bins=4, y bins=3, list all, pixel id, t").bin_limits == {}


def test_a_bender_keeps_the_defaults_of_mcstas():
    bender = Pol_bender(xwidth=0.06, yheight=0.04, length=0.05, radius=7.2)
    parameters = bender.mcstas_parameters()
    assert (parameters["G"], parameters["nslit"], parameters["drawOption"]) == (9.8, 1, 1)
    assert parameters["rRightDownPar"] == [0.99, 0.0219, 6.07, 2.0, 0.003]


def test_a_bender_needs_its_size():
    with pytest.raises(TypeError):
        Pol_bender(xwidth=0.06, yheight=0.04, length=0.05)


def test_two_benders_share_no_mirror():
    first = Pol_bender(xwidth=0.06, yheight=0.04, length=0.05, radius=7.2)
    second = Pol_bender(xwidth=0.06, yheight=0.04, length=0.05, radius=7.2)
    first.rTopUpPar[3] = 4.0
    assert second.rTopUpPar[3] == 2.0
    assert first.rTopDownPar[3] == 2.0


def test_the_chopper_defaults_are_those_of_mcstas():
    parameters = NXdisk_chopper(slit_edges=[-10, 10]).mcstas_parameters()
    assert parameters == {
        "slit_edges": [-10, 10],
        "n_edges": 2,
        "radius": 0.35,
        "yheight": 0,
        "xwidth": 0,
        "nu": 0,
        "delay": 0,
        "park_angle": 0,
        "beam_angle": 0,
        "zero_angle": 0,
        "jitter": 0,
        "abs_out": 0,
        "verbose": 0,
    }


def test_the_chopper_counts_its_edges():
    chopper = NXdisk_chopper(slit_edges=[0, 10, 90, 100])
    assert chopper.mcstas_parameters()["n_edges"] == 4


def test_by_default_the_chopper_has_no_slits():
    chopper = NXdisk_chopper()
    assert chopper.slit_edges == []
    assert chopper.mcstas_parameters()["n_edges"] == 0
    assert NXdisk_chopper().slit_edges is not chopper.slit_edges  # each its own list


PHONON = {  # what Phonon_simple requires, as in McStas
    "radius": 0.005, "yheight": 0.01, "sigma_abs": 0.171, "sigma_inc": 0.003,
    "a": 4.9508, "b": 9.405, "M": 207.2, "c": 13.75, "DW": 1.0, "T": 300.0,
}  # fmt: skip


def test_the_phonon_sample_defaults_are_those_of_mcstas():
    assert Phonon_simple(**PHONON).mcstas_parameters() == PHONON | {
        "target_x": 0,
        "target_y": 0,
        "target_z": 0,
        "target_index": 0,
        "focus_r": 0,
        "focus_xw": 0,
        "focus_yh": 0,
        "focus_aw": 0,
        "focus_ah": 0,
        "gap": 0,
    }


@pytest.mark.parametrize("missing", sorted(PHONON))
def test_the_phonon_sample_requires_what_mcstas_requires(missing):
    with pytest.raises(TypeError):
        Phonon_simple(**{k: v for k, v in PHONON.items() if k != missing})


def test_the_phonon_branch_ends_at_four_times_the_sound_velocity_over_the_lattice_constant():
    assert Phonon_simple(**PHONON).branch_maximum == pytest.approx(4 * 13.75 / 4.9508)


MAGNON = {  # what SpinWave_BCO requires, as in McStas
    "radius": 0.005, "yheight": 0.01, "a1": 4.0, "a2": 4.0, "a3": 4.0,
    "j": 1.0, "ja": 0.0, "jb": 0.0, "jc": 0.0, "S": 2.5, "D": 0.0, "B": 0.0, "T": 10.0,
    "e_steps_low": 50, "e_steps_high": 50,
}  # fmt: skip


def test_the_magnon_sample_defaults_are_those_of_mcstas():
    assert SpinWave_BCO(**MAGNON).mcstas_parameters() == MAGNON | {
        "sigma_abs": 1,
        "sigma_inc": 0,
        "j_110": 0,
        "j_110_prime": 0,
        "FM": 0,
        "Fq": 1,
        "mode_input": 2,
        "DW": 1,
        "target_x": 0,
        "target_y": 0,
        "target_z": 0,
        "target_index": 0,
        "focus_r": 0,
        "focus_xw": 0,
        "focus_yh": 0,
        "focus_aw": 0,
        "focus_ah": 0,
        "verbose": 0,
    }


@pytest.mark.parametrize("missing", sorted(MAGNON))
def test_the_magnon_sample_requires_what_mcstas_requires(missing):
    with pytest.raises(TypeError):
        SpinWave_BCO(**{k: v for k, v in MAGNON.items() if k != missing})


def test_the_incoherent_sample_defaults_are_those_of_mcstas():
    assert Incoherent().mcstas_parameters() == {
        "geometry": None,
        "radius": 0,
        "xwidth": 0,
        "yheight": 0,
        "zdepth": 0,
        "thickness": 0,
        "target_x": 0,
        "target_y": 0,
        "target_z": 0,
        "target_index": 0,
        "focus_r": 0,
        "focus_xw": 0,
        "focus_yh": 0,
        "focus_aw": 0,
        "focus_ah": 0,
        "pack": 1,
        "p_interact": 1,
        "f_QE": 0,
        "gamma": 0,
        "Etrans": 0,
        "deltaE": 0,
        "sigma_abs": 5.08,
        "sigma_inc": 5.08,
        "Vc": 13.827,
        "concentric": 0,
        "order": 0,
    }


def test_the_incoherent_scattering_length_follows_the_density_of_atoms():
    assert Incoherent().scattering_length == pytest.approx(13.827 / 508)  # m
    assert Incoherent(pack=0.5).scattering_length == pytest.approx(2 * 13.827 / 508)
    assert Incoherent(sigma_inc=80.27, Vc=30.0).scattering_length == pytest.approx(30 / 8027)


def test_the_isotropic_sqw_sample_defaults_are_those_of_mcstas():
    assert Isotropic_Sqw().mcstas_parameters() == {
        "Sqw_coh": None,
        "Sqw_inc": None,
        "geometry": None,
        "radius": 0,
        "thickness": 0,
        "xwidth": 0,
        "yheight": 0,
        "zdepth": 0,
        "threshold": 1e-20,
        "order": 0,
        "T": 0,
        "verbose": 1,
        "d_phi": 0,
        "concentric": 0,
        "rho": 0,
        "sigma_abs": 0,
        "sigma_coh": 0,
        "sigma_inc": 0,
        "classical": -1,
        "density": 0,
        "weight": 0,
        "p_interact": -1,
        "norm": -1,
    }


def test_the_powder_sample_defaults_are_those_of_mcstas():
    assert PowderN().mcstas_parameters() == {
        "reflections": None,
        "geometry": None,
        "radius": 0,
        "yheight": 0,
        "xwidth": 0,
        "zdepth": 0,
        "thickness": 0,
        "pack": 1,
        "Vc": 0,
        "sigma_abs": 0,
        "sigma_inc": 0,
        "delta_d_d": 0,
        "p_inc": 0.1,
        "p_transmit": 0.1,
        "DW": 0,
        "nb_atoms": 1,
        "d_omega": 0,
        "d_phi": 0,
        "tth_sign": 0,
        "p_interact": 0.8,
        "concentric": 0,
        "density": 0,
        "weight": 0,
        "barns": 1,
        "Strain": 0,
        "focus_flip": 0,
        "target_index": 0,
    }


def test_the_powder_reflections_name_a_cif_file_of_the_samples_by_its_full_path():
    path = PowderN(reflections="elastic/La2Ni7.cif").mcstas_parameters()["reflections"]
    assert path.endswith("samples/elastic/La2Ni7.cif") and path.startswith("/")
    assert PowderN(reflections="Al2O3_sapphire.lau").mcstas_parameters()["reflections"] == (
        "Al2O3_sapphire.lau"
    )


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


def test_the_chopper_train_does_not_share_the_edges_of_the_disks():
    disk = NXdisk_chopper(slit_edges=[-10, 10])
    chopper_train([(disk, 10.0)])[0]["edges"].append(90)
    assert disk.slit_edges == [-10, 10]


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
