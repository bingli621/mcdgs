# Install and first run

This page takes you from a fresh clone to a simulated spectrum at T-Rex's sample position.

## Install

McDGS is not on PyPI. It runs from a clone of the repository, in an environment managed by
[pixi](https://pixi.sh), on Linux (x86-64) or macOS 14 or later (Apple silicon). The environment
includes McStas itself.

```bash
git clone https://github.com/bingli621/mcdgs.git
cd mcdgs
pixi install
pixi run pytest
```

!!! warning "Run everything through pixi"

    Use `pixi run python my_script.py`, or open a `pixi shell` first. Calling the environment's
    Python directly leaves out the settings that locate McStas: building an instrument stops with
    `No component named Progress_bar in McStas installation`.

## Look at T-Rex

An instrument is a Python object, and creating one does not start McStas. Printing it shows its
parameters and its components in beam order:

```python
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams

ctrl_params = TRexCtrlParams()  # the default control parameters
trex = TRex(ctrl_params)
print(trex)
```

The last table gives the placement of each component, with `position` and `angles` in the lab frame:

```text
name                component              at                         at_relative         rotated             rotated_relative    position                      angles
origin              Progress_bar           [0, 0, 0]                  -                   [0, 0, 0]           -                   [0, 0, 0]                     [0, 0, 0]
source              Polygon_ESS_butterfly  [0, 0, 0]                  -                   [0, 0, 0]           -                   [0, 0, 0]                     [0, 0, 0]
arm_nboa            Arm                    [-0.00202282, 0, 1.89593]  -                   [0, -0.214998, 0]   -                   [-0.00202282, 0, 1.89593]     [0, -0.214998, 0]
...
sample_pos          Arm                    [0, 0, 1.815]              arm_mc              [0, 0, 0]           arm_mc              [0.830079, 0, 163.797]        [0, 0.430117, 0]
```

`print(trex.ctrl_params)` and `print(trex.instr_params)` print one table each, and
`trex.instr_params["nu_ps1"].value` is the value of one parameter.

The whole printout is in the [Technical details](instruments/trex/details.md#instrument-layout) of T-Rex.

Each component is an attribute, and printing one shows all of its values:

```python
print(trex.guide_1)
print(trex.get_position_of("sample_pos"))  # [x, y, z] in m
print(trex.get_angle_of("sample_pos"))  # [rx, ry, rz] in deg
```

## Run it

`TRex` has a time and wavelength monitor, `sample_monitor`, at the sample position. This script
runs T-Rex with the bender in and prints the spectrum that monitor records, summed over time.
[`read_mcstas_maps`](how-to/read-the-output.md#a-monitor) reads the monitor into scipp, on the bins
of the monitor. Save the script as `first_run.py` and run it with `pixi run python first_run.py`.

```python
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
from mcdgs.mcstas import Simulation, read_mcstas_maps
from mcdgs.reduction.binning import monitor_bins

ctrl_params = TRexCtrlParams()  # the default control parameters
trex = TRex(ctrl_params)
simulation = Simulation(trex)
run = simulation.run(ncount=1e7, bender_in=1)
print(run.data_file)

bins = {"sample_monitor": monitor_bins(trex.sample_monitor.bin_limits)}  # its own bins, 0.02 Å
spectrum = read_mcstas_maps(run, bins)["sample_monitor"].sum("toa")  # n/s, summed over time
edges = spectrum.coords["wavelength"]
for start in range(0, spectrum.sizes["wavelength"], 5):  # 0.1 Å at a time
    part = spectrum["wavelength", start : start + 5].sum()
    print(f"{edges[start].value:.2f} Å  {part.value:.3g} n/s")
```

The choppers pass one band of wavelengths around `lambda0`, 2.0 Å by default, from about 1.2 to
2.7 Å. It is highest near 2.4 Å, since the bender removes much of the short-wavelength side.
Few neutrons get through the choppers, so the script runs 1e7 rays: with 1e6 only a few dozen
reach the monitor, and the spectrum can have empty steps inside the band. The monitor's own bins
are 0.02 Å, so the script adds them up 0.1 Å at a time.

## What the run left behind

| Folder | Contents |
| ------ | -------- |
| `mcdgs_workspace/TRex/builds/TRex/` | The generated `.instr` and `.c` files and the compiled instrument. |
| `mcdgs_workspace/TRex/runs/<time>_run/` | The results of this run, in `mccode.h5`, and its record, `run.json`. |

`mcdgs_workspace/` is created next to your clone of the repository, wherever you run the script.
Set the environment variable `MCDGS_WORKSPACE` to a folder to have it there instead.

## Next

- [Core concepts](concepts.md) explains what the script above is made of.
- [Run a McStas simulation](how-to/run-a-simulation.md) covers scans and split runs.
- [Measure a sample](how-to/measure-a-sample.md) goes from a sample on an instrument to S(Q, E).
- [Simulate the choppers with tof](how-to/simulate-the-choppers-with-tof.md) shows which
  wavelengths reach the sample, and when, in under a second.
