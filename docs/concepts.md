# Core concepts

## An instrument is a class

An instrument is a subclass of [`Instrument`](reference/core.md) holding two things:

- its **components**, in beam order, in a `Beamline`, each also an attribute of the instrument;
- its **control parameters**, `ctrl_params`, a frozen dataclass.

The attribute name of a component is its McStas instance name, and the name other components use
to refer to it. `trex.guide_1` is the component `guide_1` in the generated `.instr` file.

## Components

A component is a dataclass named after the McStas component it stands for, such as
`Guide_gravity`. Its fields are the McStas parameters, with McStas's names and defaults. See
[Components](reference/components.md) for the ones that exist.

Every component also has the McStas instance keywords: `at`, `rotated`, `relative`, `when`,
`group`, `jump`, `split` and `extend`. For example, T-Rex's guide 4a only acts with the bender out:

```python
Guide_gravity(..., relative="arm_guide_4", when="bender_in==0")
```

A value can also be the name of a McStas instrument parameter, or an expression of them, as in
McStas. The bender rotates with `rotated=[0, "b_rot", 0]`.

## Four kinds of parameter

| Kind | Where it lives | Changed by | Example |
| ---- | -------------- | ---------- | ------- |
| Design parameter | The fields of a component | Editing the instrument | `guide_1.w1` |
| Control parameter | `instrument.ctrl_params` | `instrument.update_ctrl_params(...)` | `rrm=18`, `mode="FF"`, `bender_in=True` |
| McStas instrument parameter | `instrument.instr_params`, computed from the control parameters | A keyword of a run | `nu_mc1`, `delay_mc1`, `bender_in` |
| Simulation parameter | Neither the instrument nor its parameters | A keyword of a run or a build | `simulation.run(ncount=1e6)`, `build_tof(trex, neutrons=1_000_000)` |

The control parameters are the settings of the instrument as it is operated, such as the
repetition rate multiplication `rrm` and the chopper mode `mode` of T-Rex.

The McStas instrument parameters are the ones McStas knows about, and the instrument computes them
from its control parameters. For T-Rex, the frequency `nu_<chopper>`, delay `delay_<chopper>`
and park angle `park_<chopper>` of each chopper follow from `lambda0`, `rrm`, `mode` and
`t0_offset`. Their values in `instr_params`, by name, are the defaults of a run, and a keyword of a
run overrides them for that run only, without changing the instrument, as in
`simulation.run(bender_in=1)`.

The simulation parameters say how to simulate, not what: the number of neutrons, `ncount` of a
McStas run or `neutrons` of a tof source, a random seed, or the number of MPI processes. They
belong to one run, or one tof model, and are never stored with the instrument.

## Coordinates

Positions and rotations are those of McStas: z along the beam, y up, x to the left of the beam. `at`
is in m and `rotated` in deg, about x, then y, then z. `at` is relative to the component named by
`at_relative`, `rotated` to the one named by `rotated_relative`, as McStas `AT (...) RELATIVE a
ROTATED (...) RELATIVE b`; `None` is the lab frame. `instrument.get_positions()` and
`instrument.get_angles()` follow these chains back to the lab frame.

`relative` is a shorthand, for input only: it gives both at once. To place one apart, set it
after the component is made:

```python
arm = Arm(at=[0, 0, 1], relative="a")  # at and rotated relative to a
arm.rotated_relative = "b"  # rotated relative to b instead
arm.rotated_relative = None  # rotated follows relative again
```

Read where a component sits from `at_relative` and `rotated_relative`, never from `relative`.
`placement()` gives `at`, `rotated` and `relative` when both share a reference, however it was
set, else `at`, `at_relative`, `rotated` and `rotated_relative`. The parameters file and the
printout of a component show that; the table of an instrument always has all four columns.

## From instrument to result

An instrument can be simulated with McStas or with tof. Neither changes the instrument, so the
same object can go to both.

### With McStas

1. [`build_mcstas`](reference/mcstas.md) turns the instrument into a McStasScript instrument. It
   adds the instrument parameters, then the components in beam order.
2. [`Simulation`](reference/mcstas.md) has McStasScript write it as a `.instr` file to
   `mcdgs_workspace/<model>/builds/<instrument name>/`, and runs it with McStas's own `mcrun`,
   which compiles it there. `<model>` is the name of the instrument's model, such as `TRex`, which
   every variant of T-Rex shares. McStasScript only builds the instrument; `mcrun` runs it, a scan
   as its own list scan. Every run builds the instrument anew, so a change applies to the next run.
3. Each run writes a folder in `mcdgs_workspace/<model>/runs/` with a McStas NeXus file,
   `mccode.h5`, and the output of `mcrun`, `mcrun.log`.
4. [`read_mcstas_maps`](reference/mcstas.md) reads the time and wavelength maps of monitors of a
   run, in n/s per bin: of a single run as McStasScript loads it, of a scan entry by entry with
   mcstastox, since McStasScript loads only the first. [`read_pixels`](reference/mcstas.md) reads
   a detector, pixel by pixel. See [Read the output](how-to/read-the-output.md).

### With tof

1. [`build_tof`](reference/tof.md) turns the instrument into a tof model: the source, the choppers,
   and a detector at every monitor. It leaves out the optics, and measures each distance in a
   straight line from the source.
2. `tof_run = model.run()` follows the neutrons in memory and writes no files.
3. `tof_run["sample_monitor"]` holds the neutrons at the monitor at the sample position, with their
   wavelength and time of arrival. See [Simulate the choppers with tof](how-to/simulate-the-choppers-with-tof.md).
   [`read_tof_maps`](reference/tof.md) counts them on the bins of McStas monitors, so that
   [`mcdgs.diagnostics.compare`](reference/diagnostics.md) can put both maps side by side, as on
   [Source](instruments/trex/source.md).

[Build an instrument](how-to/build-an-instrument.md) writes one step by step.
[Code layout](code-layout.md) shows where each of these parts lives in the code.
