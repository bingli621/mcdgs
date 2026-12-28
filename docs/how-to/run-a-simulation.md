# Run a McStas simulation

A [`Simulation`](../reference/mcstas.md) holds an instrument and the
[workspace](#where-the-files-go) its runs write into. The examples use `TRex`, as in
[Install and first run](../getting-started.md). For the timing of the choppers alone,
[tof](simulate-the-choppers-with-tof.md) is much faster.

```python
import numpy as np

from mcdgs.instruments.trex.model import CtrlParams, TRex
from mcdgs.mcstas import Simulation

ctrl_params = CtrlParams()  # the default control parameters
trex = TRex(ctrl_params)
simulation = Simulation(trex)
```

## One run

Keywords that are not settings of the run are McStas instrument parameters. Those you leave out
keep the instrument's values.

```python
run = simulation.run(ncount=1e6, seed=1, bender_in=1)
run.data_file  # mccode.h5, in the run folder run.folder
```

`run` uses all cores through MPI by default (`mpi="auto"`). Like every run method, it returns the
[record of the run](#find-and-clean-up-runs), which knows its folder and its McStas NeXus file.

McStasScript writes the instrument, and McStas's own `mcrun` compiles and runs it. Its output is
kept in `mcrun.log` in the run folder, and a run that fails raises a `RuntimeError` with the end
of it.

## Runs at different control parameters

To run at another control parameter, change it with `update_ctrl_params` between the runs. The
instrument parameters follow, and so do the components that depend on it. With `SimpleDGS`, of
[Build an instrument](build-an-instrument.md):

```python
from mcdgs.instruments.simple_dgs.model import CtrlParams, SimpleDGS

ctrl_params = CtrlParams(lambda0=2.0)
simple_dgs = SimpleDGS(ctrl_params)
dgs_simulation = Simulation(simple_dgs)
run_2A = dgs_simulation.run(ncount=1e8, seed=1)

simple_dgs.update_ctrl_params(lambda0=4.0)
run_4A = dgs_simulation.run(ncount=1e8, seed=1)
```

![The wavelength spectrum at the sample position of SimpleDGS, at lambda0 = 2 and 4 Å](../instruments/simple_dgs/figures/build-an-instrument/build_an_instrument.png)

Each run gives one line, at its `lambda0`. This checks the whole chain, from the control parameter
to the delays of the choppers and the band of the source.

!!! note "Faster choppers can pass more than one wavelength"

    The choppers open again every turn, so the pair can also pass wavelengths
    $h / (m_n\, \nu\, \Delta L)$ apart, with $\Delta L$ = 19 m between them. At 56 Hz that is
    3.72 Å, outside the simulated band of ±2.47 Å. At a higher `nu` it falls inside it.

An instrument parameter given as a keyword of a run, such as `dgs_simulation.run(delay_mc=0.032)`, holds
for that run only: the instrument keeps its own value.

## A scan

`scan` runs once per value of an instrument parameter, into one file with one entry per value. This is the [bender scan](../instruments/trex/bender-scan.md#the-scan), with fewer
neutrons and at the sample position:

```python
scan = simulation.scan(
    "b_rot",
    np.linspace(-0.8, 0.1, 19),
    ncount=1e5,  # per value
    seed=1,
    bender_in=1,
)
```

It is McStas's own list scan, `mcrun -L`: the instrument is compiled once, then the values run in
parallel (`--scan_split`), each without MPI, and `mcrun` merges them into one file.

- `n_jobs` limits how many values run at a time; by default, the number of cores less one.
- Value `n` uses the seed `seed + n * 1024`, as `mcrun` gives it, so the values do not repeat each
  other's random numbers. Without a `seed`, one is picked and kept in the record of the run.
- A name that is not an instrument parameter raises a `KeyError` before anything runs.

!!! warning "A scanned instrument needs a histogram monitor"

    `mcrun` keeps a value of a scan only if its run prints a `Detector:` line, which every
    histogram monitor does, and an event list, such as the banana detector, does not. With event
    lists alone, `mcrun` skips every value, and the scan raises a `RuntimeError` that points to
    `mcrun.log`. T-Rex has histogram monitors all along the beam.

## Where the files go

Everything is written into one folder, the workspace. Each instrument works in a folder of its
own there, named after its model: `TRex/`, `CSPEC/` or `LET/`. Every variant of an instrument, such
as the T-Rex of a diagnostics module, works in the folder of its model, so its runs can share a
beam with the other variants. A model of one part of an instrument, such as its source alone, names
the folder of the instrument: `Simulation(source, workfolder=TRex.name)`. In the folder of the
instrument, `TRex/` here:

| Folder | Contents |
| ------ | -------- |
| `mcdgs_workspace/TRex/builds/<instrument name>/` | The generated `.instr` and `.c` files and the compiled instrument. |
| `mcdgs_workspace/TRex/inputs/` | Files the runs read, such as the S(Q, E) table of a powder sample. |
| `mcdgs_workspace/TRex/runs/<run name>/` | What McStas wrote in one run, the output of `mcrun`, `mcrun.log`, and the record of the run. |
| `mcdgs_workspace/TRex/results/<name>/` | What is made from the runs, such as the figures of a diagnostics module. |

`mcdgs_workspace/` is next to your clone of the repository, wherever you run Python: outside it, so
that cleaning or deleting the clone leaves your runs alone. Two clones in the same folder share it.
If mcdgs is installed without its repository, it is in the folder you run Python in. To have it
somewhere else, such as on a larger disk, set the environment variable `MCDGS_WORKSPACE` to a
folder, or give the simulation a workspace:

```python
from mcdgs.mcstas import Workspace

workspace = Workspace.find("~/my_workspace")
simulation = Simulation(trex, workspace)
simulation.workspace.root  # ~/my_workspace/TRex, the folder of T-Rex in it
```

Each run writes a new folder in `runs/`, named after its start time and what it did, such as
`20261022-143005_scan_b_rot`.

!!! warning "A `folder_name` is replaced on every run"

    Giving a run a name, as in `simulation.run("bender_out", ...)`, makes the output easy to find
    from a plotting script. It replaces an earlier run of that name, once it has finished.

A run writes into `runs/_unfinished_<run name>/`, and moves to its own folder when it has finished. So
if it fails, the earlier run of that name is still there, and `mcrun.log` of the one that failed is in
the unfinished folder.

Only one run at a time goes on in the folder of an instrument, since two could write the same files. If
another program, such as a second diagnostics page, starts one there, it says that it is waiting, and
starts when the first has finished. If both need the same beam, the second uses that of the first.

## Find and clean up runs

A run that finished leaves its record, `run.json`, in its folder: the instrument, the type of the
run, when it started and finished, the number of neutrons, the seed, and the value of every
instrument parameter. A folder
without one is not a finished run. The runs are found by that record, also in a later session and
without the instrument:

```python
from mcdgs.mcstas import RunType

workspace = simulation.workspace
workspace.list_runs()  # the finished runs, newest first
scan = workspace.latest_run(RunType.SCAN)  # the newest scan
scan.folder, scan.data_file  # where it is, and its mccode.h5
scan.variable, scan.values, scan.instr_params  # what it simulated
```

`clean_runs` removes all but the newest of the runs named after their start time. It leaves those
that were given a `folder_name`, as the diagnostics give theirs to read them again:

```python
workspace.clean_runs(keep=5)  # all but the 5 newest
workspace.clean_runs(keep=1, run_type=RunType.RUN_TO_ARM)  # all but the newest beam
workspace.clean_runs(keep=5, named=True)  # the runs with a folder_name too
```

- Without a `run_type`, it never removes a `run_to_arm` run, whose beam file the
  [split runs](#a-split-run-at-an-arm) start from.
- With a `run_type`, it removes only runs of that type.
- It never removes a folder without a `run.json`.

`current_run` returns an earlier run by its name, only if it simulated the instrument as it is now:

```python
simulation.current_run("bender_out")
```

It raises an `OutdatedRunError` if an instrument parameter, a component or a file the run read has
changed since, such as an S(Q, E) table or the beam it started from. The files are compared by their
contents, so the workspace can be moved. Another version of McStas does not make a run out of date. The
diagnostics with a sample check both parts of their runs this way before they reduce them again; if
they are out of date, run the page with `--simulate`.

The build folders only hold what every run makes anew, so `simulation.workspace.clean_builds()`
removes them all.

### Free disk space

A scan keeps the events of every value, so the scans take most of the disk. This command lists them with
their sizes, and the folders of failed or stopped runs, and asks before it deletes anything:

```bash
pixi run clean-scans       # every instrument
pixi run clean-scans trex  # T-Rex only
```

It keeps the beams the scans start from, and the figures made from them. A diagnostics page whose scan
is deleted needs `--simulate` to be drawn again, and `pixi run docs-diagnostics` without it
stops at that page.

## A split run at an arm

Simulating the primary spectrometer is the expensive part. A split run does it once, dumps the beam
at an `Arm` of the instrument to an MCPL file, and starts every later run from there. Each part
takes the arm as its first argument, usually the instrument's `sample_pos`, and the instrument
needs a detector after it for the second part, as T-Rex has. For a scan from the arm, one of the
monitors after it must be a histogram, as `sample_monitor` of T-Rex is: see [A scan](#a-scan).

```python
from mcdgs.instruments.trex.model import CtrlParams, TRex
from mcdgs.samples import aluminum

ctrl_params = CtrlParams()
trex = TRex(ctrl_params, sample=aluminum())
simulation = Simulation(trex)
to_sample = simulation.run_to_arm(trex.sample_pos, "to_sample", ncount=1e8)  # once, many neutrons
to_sample.beam_file  # beam.mcpl.gz, in its run folder

simulation.run_from_arm(trex.sample_pos)  # part 2, from the beam of the run above
simulation.scan_from_arm(trex.sample_pos, "omega", [0, 10, 20])  # part 2, per goniometer angle
```

A later session names the run to the arm whose beam it starts from, which must be in the same
workspace:

```python
ctrl_params = CtrlParams()
trex = TRex(ctrl_params, sample=aluminum())
simulation = Simulation(trex)
simulation.scan_from_arm(trex.sample_pos, "omega", [0, 10, 20], beam_run="to_sample")
```

The record of the run to the arm names the arm, and part 2 must start at that same arm.

The beam of an earlier session is never picked by itself: the newest one in the workspace may be
that of another instrument. The number of neutrons in part 2 is the number in the file.

Part 2 has no incident monitor of its own. Its record names the run to the arm it started from,
and `monitor_file` gives the file of that run:

```python
from mcdgs.mcstas import monitor_file

scan = workspace.latest_run(RunType.SCAN_FROM_ARM)
scan.beam_run  # "to_sample"
monitor_file(scan)  # the mccode.h5 of "to_sample"
```

- Make a new beam file after changing a component up to the arm, or an instrument parameter they
  use: `reuse=True`, below, does it by itself.
- Removing a run to the arm leaves the runs from it without their monitor.
- Part 2 runs in the frame of the arm, so anything after it must be placed `relative` to it, not in
  the lab frame.

T-Rex places its `beamstop` and `banana_detector` `relative` to `sample_pos`. Its
`beamstop_monitor` comes before `sample_pos`, so it is counted in part 1, not part 2.

### Reuse a beam

With `reuse=True`, `run_to_arm` keeps the run already in its folder if it simulated the same beam,
and McStas does not run. `same_beam` decides, from the record of the run and the instrument now:

- the record is that of a finished run to the same arm, with the same `ncount`, `seed` and
  instrument parameters, and its beam file is there;
- its `instr_digest` is that of the instrument cut at the arm now: the `.instr` file past its
  header, which holds the time it was written, with the McStas version. Any change to a component
  up to the arm, to a file it reads, or another McStas, gives another digest.

Otherwise it runs, and replaces that run. It needs a `folder_name` and a `seed`, to find the beam
again:

```python
to_sample = simulation.run_to_arm(trex.sample_pos, "to_sample", ncount=1e8, seed=1, reuse=True)
```

The diagnostics with a sample share their beams this way: each instrument's `sample_runs` names
one beam per set of control parameters, such as `trex_beam_2A_ff_bender_out`, and every
diagnostic at those parameters starts from it, so McStas makes it once (see
[the reference](../reference/diagnostics.md)).
