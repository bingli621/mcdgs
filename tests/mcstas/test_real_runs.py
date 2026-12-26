"""Real McStas runs of a small instrument and of T-Rex: compiled and simulated, nothing faked."""

import json
import shutil
from dataclasses import dataclass, replace

import h5py
import mcstasscript as ms
import numpy as np
import pytest
import scipp as sc

from mcdgs.core import InstrParam, Instrument, param
from mcdgs.core.components import (
    Arm,
    Commodus_I3,
    ESS_butterfly,
    Monitor_nD,
    NXdisk_chopper,
    Polygon_ESS_butterfly,
    Progress_bar,
)
from mcdgs.instruments import LET
from mcdgs.instruments.let import layout as let_layout
from mcdgs.instruments.let.model import CtrlParams as LETCtrlParams
from mcdgs.instruments.trex.model import CtrlParams as TRexCtrlParams
from mcdgs.instruments.trex.model import TRex
from mcdgs.mcstas import (
    OutdatedRunError,
    Run,
    RunType,
    Simulation,
    Workspace,
    read_mcstas_maps,
    read_monitor_total,
    read_pixels,
    write_tested_instr,
)
from mcdgs.reduction.binning import monitor_bins
from mcdgs.tof import build_tof, read_tof_maps

pytestmark = pytest.mark.skipif(shutil.which("mcrun") is None, reason="McStas is not on the PATH")

DETECTOR_AT = 1.0  # m from sample_pos


@dataclass(frozen=True)
class _CtrlParams:
    width: float = param(0.1, "m", "width of the detector")


class _Small(Instrument):
    name = "small"

    def __init__(self, ctrl_params):
        super().__init__(ctrl_params)
        self.origin = Progress_bar()
        self.source = ESS_butterfly(Lmin=2, Lmax=4, dist=2, focus_xw=0.05, focus_yh=0.05)
        self.sample_pos = Arm(at=[0, 0, 2], rotated=[0, 0.5, 0])  # the detector stays in the beam
        # a histogram, after sample_pos: mcrun counts a value of a scan only if one prints its
        # "Detector:" line, which the event list of the detector does not
        self.monitor = Monitor_nD(
            xwidth=0.2,
            yheight=0.2,
            options="t limits=[0 0.1] bins=10",
            restore_neutron=1,
            at=[0, 0, DETECTOR_AT / 2],
            relative="sample_pos",
        )
        self.detector = Monitor_nD(
            xwidth="width",
            yheight=0.1,
            options="x bins=4, y bins=3, list all, pixel id, t",
            at=[0, 0, DETECTOR_AT],
            relative="sample_pos",
        )

    @property
    def instr_params(self):
        return [InstrParam("width", self.ctrl_params.width, "m", "width of the detector")]


@pytest.fixture
def sim(tmp_path):
    return Simulation(_Small(_CtrlParams()), Workspace(tmp_path))


def test_a_run_of_mcstas_writes_the_file_it_returns(sim):
    run = sim.run(ncount=1e4, seed=1, mpi=None)
    assert run.data_file.is_file()
    assert Run.load(run.folder) == run  # the record of the run, in its folder
    assert sim.workspace.list_runs() == [run]
    assert (run.instrument, run.run_type, run.ncount, run.seed) == ("small", RunType.RUN, 1e4, 1)
    assert run.instr_params == {"width": 0.1}  # not given: as the instrument has it
    assert run.finished > run.started and run.duration == run.finished - run.started


def test_a_scan_runs_each_point_with_its_own_values_and_seed(sim):
    run = sim.scan("width", [0.1, 0.05], ncount=1e4, seed=1, n_jobs=2)
    points = read_pixels(run.folder, "detector", "source", "sample_pos")
    assert [params["width"] for params, _ in points] == [0.1, 0.05]
    with h5py.File(run.data_file) as f:
        # mcrun's seeds: seed + n * 1024
        assert [f[f"entry{n}/simulation"].attrs["Seed"] for n in (1, 2)] == [b"1", b"1025"]
    narrow, wide = points[1][1].sum().value, points[0][1].sum().value
    assert narrow < wide  # the instrument parameter reached McStas
    assert not (run.folder / "0").exists()  # mcrun merged the values, then removed them
    assert Run.load(run.folder) == run
    assert (run.run_type, run.variable, run.values) == (RunType.SCAN, "width", [0.1, 0.05])
    assert run.instr_params == {} and run.seed == 1  # the variable is in the values


def test_the_maps_of_a_scan_are_read_per_entry_as_mcstasscript_reads_the_first(sim):
    run = sim.scan("width", [0.1, 0.05, 0.02], ncount=1e4, seed=1, n_jobs=3)
    bins = {"toa": sc.linspace("toa", 0.0, 0.1, 11, unit="s")}  # of the histogram, "t ..."
    maps = read_mcstas_maps(run, {"monitor": bins})["monitor"]
    assert maps.dims == ("width", "toa")
    assert sc.identical(maps.coords["width"], sc.array(dims=["width"], values=run.values, unit="m"))
    # McStasScript reads the first entry alone: the same map
    first = ms.name_search("monitor", ms.load_data(str(run.folder)))
    np.testing.assert_array_equal(maps["width", 0].values, first.Intensity)
    single = sim.run(ncount=1e4, seed=1, mpi=None)  # as McStasScript loads it, without "width"
    assert read_mcstas_maps(single, {"monitor": bins})["monitor"].dims == ("toa",)
    with pytest.raises(ValueError, match=r"monitor: McStas has a map of \(10,\) bins"):
        read_mcstas_maps(run, {"monitor": {"toa": sc.linspace("toa", 0.0, 0.1, 6, unit="s")}})[
            "monitor"
        ]


def test_the_total_of_a_monitor_is_the_sum_of_its_map(sim):
    run = sim.run(ncount=1e4, seed=1, mpi=None)
    bins = {"toa": sc.linspace("toa", 0.0, 0.1, 11, unit="s")}  # of the histogram, "t ..."
    total = read_monitor_total(run, "monitor")
    assert total > 0
    assert total == pytest.approx(read_mcstas_maps(run, {"monitor": bins})["monitor"].sum().value)
    scan = sim.scan("width", [0.1], ncount=1e4, seed=1, n_jobs=1)
    with pytest.raises(ValueError, match="a scan of width, not a single run"):
        read_monitor_total(scan, "monitor")


def test_a_tested_instr_carries_the_total_of_its_monitor_at_the_defaults(tmp_path, monkeypatch):
    monkeypatch.setenv("MCDGS_WORKSPACE", str(tmp_path / "workspace"))
    small = _Small(_CtrlParams())
    small.name = "small_main"  # the file of a repository
    path = write_tested_instr(small, tmp_path / "instr", "monitor", ncount=1e4, mpi=None)
    assert path == tmp_path / "instr" / "small_main.instr"
    text = path.read_text()
    assert "DEFINE INSTRUMENT small_main (" in text
    # the run of the test, at the defaults and seed 1, in the workspace of the model
    run = Run.load(tmp_path / "workspace" / "small" / "runs" / "small_main_test")
    assert (run.ncount, run.seed, run.instr_params) == (1e4, 1, {"width": 0.1})
    total = float(f"{read_monitor_total(run, 'monitor'):.4g}")
    assert f"* %Example: Detector: monitor_I={total}\n" in text


def test_a_tested_instr_runs_its_test_with_the_parameters_of_the_test(tmp_path, monkeypatch):
    monkeypatch.setenv("MCDGS_WORKSPACE", str(tmp_path / "workspace"))
    small = _Small(_CtrlParams())
    small.name = "small_main"
    path = write_tested_instr(
        small, tmp_path / "instr", "monitor", ncount=1e4, mpi=None, parameters={"width": 0.05}
    )
    text = path.read_text()
    assert "width = 0.1" in text  # the default of the file stays that of the instrument
    run = Run.load(tmp_path / "workspace" / "small" / "runs" / "small_main_test")
    assert run.instr_params == {"width": 0.05}
    total = float(f"{read_monitor_total(run, 'monitor'):.4g}")
    assert f"* %Example: width=0.05 Detector: monitor_I={total}\n" in text


def test_a_split_run_gives_the_intensity_and_geometry_of_a_direct_run(sim):
    direct_run = sim.scan("width", [0.1], ncount=1e5, seed=1, n_jobs=1)
    direct = read_pixels(direct_run.folder, "detector", "source", "sample_pos")[0][1]

    arm = sim.instrument.sample_pos
    to_sample = sim.run_to_arm(arm, ncount=1e5, mpi=None)
    assert to_sample.beam_file.is_file() and sim.beam_run == to_sample.name
    assert to_sample.run_type is RunType.RUN_TO_ARM and Run.load(to_sample.folder) == to_sample
    assert to_sample.arm == "sample_pos"
    from_sample = sim.run_from_arm(arm, seed=2, mpi=None)
    assert Run.load(from_sample.folder) == from_sample
    assert from_sample.run_type is RunType.RUN_FROM_ARM
    assert from_sample.beam_run == to_sample.name and from_sample.ncount is None
    split = read_pixels(from_sample.folder, "detector", "source", "sample_pos", [0, 0, 1])[0][1]

    assert split.sum().value == pytest.approx(direct.sum().value, rel=0.05)
    # the part from the sample runs in the frame of sample_pos, at its origin
    assert np.allclose(split.coords["sample_position"].value, [0, 0, 0])
    pixel = split.coords["position"].values - split.coords["sample_position"].value
    assert np.allclose(pixel[:, 2], DETECTOR_AT)

    # an instrument parameter given to the part from the sample reaches McStas
    narrow = sim.run_from_arm(arm, seed=2, mpi=None, width=0.05)
    assert narrow.instr_params == {"width": 0.05}
    pixels = read_pixels(narrow.folder, "detector", "source", "sample_pos", [0, 0, 1])[0][1]
    assert pixels.sum().value < 0.75 * split.sum().value

    scan = sim.scan_from_arm(arm, "width", [0.1, 0.05], seed=3, n_jobs=2)
    points = read_pixels(scan.folder, "detector", "source", "sample_pos", [0, 0, 1])
    assert [params["width"] for params, _ in points] == [0.1, 0.05]
    assert points[1][1].sum().value < points[0][1].sum().value
    assert (scan.run_type, scan.values) == (RunType.SCAN_FROM_ARM, [0.1, 0.05])
    assert scan.beam_run == to_sample.name


def test_a_beam_is_reused_only_when_it_is_the_same_beam(sim, tmp_path):
    arm = sim.instrument.sample_pos
    beam = sim.run_to_arm(arm, "beam", ncount=1e4, seed=1, mpi=None, reuse=True)
    assert beam.instr_digest is not None and Run.load(beam.folder) == beam
    written = beam.beam_file.stat().st_mtime_ns

    again = sim.run_to_arm(arm, "beam", ncount=1e4, seed=1, mpi=None, reuse=True)
    assert again == beam and sim.beam_run == "beam"  # McStas did not run
    assert beam.beam_file.stat().st_mtime_ns == written

    other_seed = sim.run_to_arm(arm, "beam", ncount=1e4, seed=2, mpi=None, reuse=True)
    assert other_seed.seed == 2 and other_seed.started > beam.started  # it ran, in its place
    assert other_seed.instr_digest == beam.instr_digest  # the same instrument

    # another source: another instrument up to the arm, so another beam, even of the same name
    changed = _Small(_CtrlParams())
    changed.source = replace(changed.source, Lmin=3)
    changed_sim = Simulation(changed, Workspace(tmp_path))
    assert changed_sim.same_beam(changed.sample_pos, "beam", 1e4, 2) is None
    rerun = changed_sim.run_to_arm(
        changed.sample_pos, "beam", ncount=1e4, seed=2, mpi=None, reuse=True
    )
    assert rerun.instr_digest != beam.instr_digest
    assert changed_sim.same_beam(changed.sample_pos, "beam", 1e4, 2) == rerun

    # nor is it the same beam with another number of neutrons or other parameters
    assert changed_sim.same_beam(changed.sample_pos, "beam", 2e4, 2) is None
    assert changed_sim.same_beam(changed.sample_pos, "beam", 1e4, 2, width=0.05) is None
    rerun.beam_file.unlink()
    assert (
        changed_sim.same_beam(changed.sample_pos, "beam", 1e4, 2) is None
    )  # without its beam file


def test_a_run_is_current_until_its_instrument_or_its_beam_changes(sim, tmp_path):
    arm = sim.instrument.sample_pos
    sim.run_to_arm(arm, "beam", ncount=1e4, seed=1, mpi=None)
    run = sim.run_from_arm(arm, "from_arm", seed=2, mpi=None, width=0.05)
    assert sim.current_run("from_arm", width=0.05) == run
    with pytest.raises(OutdatedRunError, match="parameters"):
        sim.current_run("from_arm")
    with pytest.raises(FileNotFoundError, match="--simulate"):
        sim.current_run("other")

    # a workspace may move, though the .instr has the path of the beam
    workspace = Workspace(sim.workspace.root.parent.rename(tmp_path.with_name("moved")))
    moved = Simulation(_Small(_CtrlParams()), workspace)
    assert moved.current_run("from_arm", width=0.05).instr_digest == run.instr_digest

    changed = _Small(_CtrlParams())  # after the arm: the beam stays current
    changed.detector = replace(changed.detector, yheight=0.2)
    with pytest.raises(OutdatedRunError, match="out of date"):
        Simulation(changed, workspace).current_run("from_arm", width=0.05)
    assert moved.current_run("beam").run_type is RunType.RUN_TO_ARM

    # a run that fails leaves the earlier one, and its own log
    with pytest.raises(RuntimeError, match="mcrun failed"):
        moved.run("from_arm", ncount=1e4, custom_flags="--no-such-flag")
    assert moved.current_run("from_arm", width=0.05).started == run.started

    moved.run_to_arm(arm=moved.instrument.sample_pos, folder_name="beam", ncount=1e4, mpi=None)
    with pytest.raises(OutdatedRunError, match="a file it reads"):  # the beam was made again
        moved.current_run("from_arm", width=0.05)


def _detected(instrument, tmp_path, seed=1, ncount=1e5):
    """The intensity on the detector of a run of ``instrument``."""
    run = Simulation(instrument, Workspace(tmp_path)).scan("width", [0.1], ncount=ncount, seed=seed)
    return read_pixels(run.folder, "detector", "source", "sample_pos")[0][1].sum()


def test_polygon_ess_butterfly_without_a_disk_is_ess_butterfly(tmp_path):
    plain = _Small(_CtrlParams())
    masked = _Small(_CtrlParams())
    masked.source = Polygon_ESS_butterfly(
        Lmin=2, Lmax=4, dist=2, focus_xw=0.05, focus_yh=0.05, save_polygons=0
    )
    # the same rays, from the same seed: nothing is outside the region, so nothing is drawn again
    assert _detected(masked, tmp_path / "masked").value == pytest.approx(
        _detected(plain, tmp_path / "plain").value, rel=1e-12
    )


def _chopped(source):
    """_Small with ``source`` and, 1 m from it, a disk turning at 14 Hz, open around 6 ms."""
    small = _Small(_CtrlParams())
    small.source = source
    # a 3 Å neutron leaving at 2 ms flies 1 m in 0.758 ms, so the slit is centered on it
    small.chopper = NXdisk_chopper(
        slit_edges=[-10, 10], radius=0.35, yheight=0.05, nu=14, delay=0.002758, at=[0, 0, 1]
    )
    return small


def test_polygon_ess_butterfly_gives_the_intensity_of_the_choppers_alone(tmp_path):
    # aperture: the 5 cm by 5 cm window of the disk, from chopper-lib's formula
    reach = np.sqrt(0.35**2 - 0.025**2)
    aperture = float(2 * np.degrees(np.arctan2(0.025, reach - 0.05)))
    disk = {"speed": 14, "delay": 0.002758, "beam": 0, "edges": [-10, 10], "path": 1.0, "aperture": aperture}  # fmt: skip
    shape = {"Lmin": 2, "Lmax": 4, "dist": 2, "focus_xw": 0.05, "focus_yh": 0.05}
    masked = _chopped(Polygon_ESS_butterfly(**shape, choppers=[disk]))

    run = Simulation(masked, Workspace(tmp_path / "region")).run(ncount=1e3, seed=1, mpi=None)
    region = json.loads((run.folder / "source.json").read_text())  # named after the source
    # the disk passes a little over half of the 8.6 ms the source emits in, at each wavelength
    assert 0.5 < region["acceptance"] < 0.6

    # as much intensity from a quarter of the rays: over seeds, the two differ by 0.6 %,
    # each by about as much
    plain = _detected(_chopped(ESS_butterfly(**shape)), tmp_path / "plain", ncount=4e5)
    assert _detected(masked, tmp_path / "masked").value == pytest.approx(plain.value, rel=0.03)


def test_trex_with_the_masked_source_gives_the_intensity_on_the_sample(tmp_path):
    # the masked source gives the sample all the intensity of the plain one, from fewer rays:
    # at the defaults, 2.64e7 +- 5 % from 2e5 rays, and 2.72e7 +- 17 % from 2e6
    ctrl_params = TRexCtrlParams(source_masked=True)
    masked = TRex(ctrl_params=ctrl_params)
    run = Simulation(masked, Workspace(tmp_path)).run(ncount=2e5, seed=1, mpi=None)
    region = json.loads((run.folder / "source.json").read_text())
    assert 0 < region["acceptance"] < 0.02  # 42 polygons, about 1 %
    with h5py.File(run.data_file) as f:
        (name,) = [k for k in f["entry1/data"] if k.startswith("sample_monitor")]
        intensity = f[f"entry1/data/{name}/data"][...].sum()
    assert intensity == pytest.approx(2.7e7, rel=0.2)


def test_a_split_run_compiles_with_the_masked_source(tmp_path):
    # the run from the sample leaves out the source, and the type of its chopper train with it
    small = _Small(_CtrlParams())
    disk = {"speed": 14, "delay": 0.002758, "beam": 0, "edges": [-10, 10], "path": 1.0, "aperture": 9}  # fmt: skip
    small.source = Polygon_ESS_butterfly(
        Lmin=2, Lmax=4, dist=2, focus_xw=0.05, focus_yh=0.05, choppers=[disk]
    )
    sim = Simulation(small, Workspace(tmp_path))
    assert sim.run_to_arm(small.sample_pos, ncount=1e4, mpi=None).beam_file.is_file()
    assert sim.run_from_arm(small.sample_pos, seed=2, mpi=None).data_file.is_file()


@pytest.mark.parametrize("mode", ["FF", "RR"])
def test_trex_runs_through_with_its_choppers_turning(tmp_path, mode):
    # compiling alone let through an abort at INITIALIZE: the slit edges of the choppers
    trex = TRex(TRexCtrlParams())
    trex.update_ctrl_params(mode=mode)
    run = Simulation(trex, Workspace(tmp_path)).run(ncount=1e3, seed=1, mpi=None)
    assert run.data_file.is_file()


@dataclass(frozen=True)
class _NoCtrlParams:
    pass


class _Let(Instrument):
    """The moderator of LET at 3.7 meV, and two monitors 1 m on.

    A pencil beam, from a 1 mm moderator through a 1 mm window: the neutrons fly straight along
    the beam, as in tof. Those of the moderator of LET, 12 cm by 12 cm, through its window of
    4 cm by 9 cm 1.68 m on, fly about 0.06 % further, which makes the fastest arrive 4 % fewer in
    the first 0.1 ms.
    """

    name = "let_moderator"

    def __init__(self, ctrl_params):
        super().__init__(ctrl_params)
        self.origin = Progress_bar()
        self.source = Commodus_I3(
            Face="Let_TS2_HydroMod_Upgrade2021_8cmThick.mcstas",
            E0=3.7 / 1.1,
            E1=3.7 * 1.1,
            dist=1.68,
            modXsize=0.001,
            modZsize=0.001,
            xw=0.001,
            yh=0.001,
        )
        self.sample_pos = Arm(at=[0, 0, 1])
        for name, options in [
            ("wavelength_monitor", "lambda limits=[4.48 4.94] bins=23"),
            ("time_monitor", "time limits=[0.0011 0.0041] bins=30"),
        ]:
            monitor = Monitor_nD(
                xwidth=1, yheight=1, options=options, restore_neutron=1, at=[0, 0, 1]
            )
            setattr(self, name, monitor)


def test_the_tof_pulse_of_an_isis_moderator_is_the_one_mcstas_draws(tmp_path):
    let = _Let(_NoCtrlParams())
    run = Simulation(let, Workspace(tmp_path)).run(ncount=1e6, seed=2, mpi=None)
    tof_run = build_tof(let, neutrons=1_000_000, seed=2).run()
    for name in ("wavelength_monitor", "time_monitor"):
        bins = {name: monitor_bins(getattr(let, name).bin_limits)}
        mcstas = read_mcstas_maps(run, bins)[name]
        counted = read_tof_maps(tof_run, bins)[name]
        # the shapes, each over its own sum, against the errors of both
        mcstas_sum, tof_sum = mcstas.sum().value, counted.sum().value
        difference = counted.values / tof_sum - mcstas.values / mcstas_sum
        error = np.sqrt(counted.variances / tof_sum**2 + mcstas.variances / mcstas_sum**2)
        z = difference / error
        # over seeds, 0.8 to 1.4 for either; 1.9 once, with a tof sample of seed 1
        assert np.mean(z**2) < 1.6, name
        assert np.abs(z).max() < 4, name


def _let_on_the_axis():
    """LET with a beam 0.1 mm across, aimed at the sample, and disks without jitter.

    tof follows the neutrons on the beam axis, with disks that open on time: so does this LET.
    Its own beam, 4 cm across at the pulse-shaping choppers, takes tens of µs to be swept by a
    slit, and its jitter of 0.7 µs blurs each edge, both of which tof leaves out.
    """
    # the band of LET_vanad.instr: the widest band, the default, adds the epithermal neutrons of
    # the first µs of the pulse, which test the table, not the choppers
    let = LET(ctrl_params=LETCtrlParams(de=1.1))
    let.source = replace(
        let.source,
        modXsize=1e-4,
        modZsize=1e-4,
        xw=1e-4,
        yh=1e-4,
        dist=let_layout.L_SAMPLE,
    )
    for name, disk in let.choppers.items():
        setattr(let, name, replace(disk, jitter=0.0))
    return let


def test_the_tof_choppers_of_let_pass_what_mcstas_passes_on_the_axis(tmp_path):
    let = _let_on_the_axis()
    run = Simulation(let, Workspace(tmp_path)).run(ncount=1e7, seed=1, mpi=None)
    tof_run = build_tof(let, neutrons=2_000_000, seed=1).run()
    # before ps1, then after fo, pr and cr. monitor2, 1 mm after ps2, sees its edges so sharp
    # that the 0.1 mm of the beam shows in the first and the last bin. Not past the funnel: on
    # the beam axis McStas has the wall between the two channels of the double funnel, and tof
    # takes the two slits of each resolution chopper as one, as wide as both
    for name in ("monitor1", "monitor3", "monitor4", "monitor5"):
        bins = {name: monitor_bins(let.components[name].bin_limits)}
        mcstas = read_mcstas_maps(run, bins)[name]
        counted = read_tof_maps(tof_run, bins)[name]
        mcstas_sum, tof_sum = mcstas.sum().value, counted.sum().value
        difference = counted.values / tof_sum - mcstas.values / mcstas_sum
        error = np.sqrt(counted.variances / tof_sum**2 + mcstas.variances / mcstas_sum**2)
        z = difference[error > 0] / error[error > 0]
        # over seeds 1 to 3: 0.17 to 1.86 per bin, |z| at most 2.9, the means 0.35 µs apart
        assert np.mean(z**2) < 2.5, name
        assert np.abs(z).max() < 5, name
        # the mean time of arrival, within 0.5 µs
        times = sc.midpoints(mcstas.coords["toa"]).values
        means = [(m.values * times).sum() / m.sum().value for m in (mcstas, counted)]
        assert means[1] == pytest.approx(means[0], abs=0.5e-6), name
