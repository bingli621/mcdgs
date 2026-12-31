# Build an instrument

An instrument is a Python class. This page writes one step by step: `SimpleDGS`, a direct geometry
spectrometer reduced to its principle, with a source, a straight guide, three disk choppers, three
monitors and a detector. [Design the choppers for RRM](design-the-choppers-for-rrm.md) explains how it
works and why its choppers are as they are, and
[the finished design](design-the-choppers-for-rrm.md#the-finished-design) lists the names, the distances
and the dimensions that the code below takes.

## Where each value goes

Before writing any code, decide what kind of parameter each value is.
[Core concepts](../concepts.md#four-kinds-of-parameter) explains the four kinds:

| If the value | It is a | It goes in | In `SimpleDGS` |
| ------------ | ------- | ---------- | -------------- |
| is fixed when the instrument is built | Design parameter | A field of a component | The width of the guide, the slit of a chopper |
| is chosen for an experiment | Control parameter | `SimpleDGSCtrlParams` | `lambda0`, `rrm`, `t0_offset` |
| follows from that choice, such as the frequency and the delay of a chopper | Instrument parameter | `create_instr_params`, computed from the control parameters | `nu_ps`, `delay_ps`, and those of `bw` and `mc` |
| says how to simulate, not what | Simulation parameter | Not in the instrument: a keyword of the run | `ncount`, `seed` |

So a user sets `lambda0` and `rrm`, and never the frequency or the delay of a chopper: the
instrument computes those.

## The imports and the dimensions

The whole instrument is in one file. It starts with the imports and the dimensions that several
components share:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/instruments/simple_dgs/model.py:imports"
```
<!-- fmt:on -->

## 1. The control parameters

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/instruments/simple_dgs/model.py:ctrl_params"
```
<!-- fmt:on -->

- The class is a frozen dataclass that extends `CtrlParams`. Its values cannot be changed in
  place, only with `update_ctrl_params` ([Change a control parameter](#change-a-control-parameter)),
  so the instrument always knows.
- Each field is `Annotated[type, unit, comment]`, with a default. The printout shows the unit and
  the comment.
- `__post_init__` refuses values that make no sense. It runs when the parameters are created and
  each time they change. Here `rrm` must be even, or `ps` would be open at another time in every
  second pulse ([Repeat with every source pulse](design-the-choppers-for-rrm.md#5-repeat-with-every-source-pulse)).
  A McStas run would not show that: it simulates one pulse.

## 2. The components

A function creates each kind of component. The guide, the choppers and the detector
depend on no control parameter:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/instruments/simple_dgs/model.py:fixed"
```
<!-- fmt:on -->

The source and the monitors do. The source simulates a wavelength band around `lambda0`, the one
that reaches the sample in one source period, and the monitors cover the same band:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/instruments/simple_dgs/model.py:band"
```
<!-- fmt:on -->

The axes of a monitor are written by `monitor_options`, each with its range and its step in the unit of
McStas. `time_range_from_band` gives the range of `"time"`: from the arrival of the fastest neutron of the
band, leaving at the start of the pulse, to that of the slowest, leaving at its end. `monitor_options`
takes any other variable of `Monitor_nD` the same way: `{"energy": ((5.0, 15.0), 0.1)}` is a spectrum of
energy, in meV, and two axes make a 2D map.

The instrument creates its components in `create_components`, which gets the control parameters and
returns the components by name. `Instrument` calls it when the instrument is created, and sets them as
its attributes:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/instruments/simple_dgs/model.py:components"
```
<!-- fmt:on -->

- **The key is the name.** `"ps"` is the component `ps` in the `.instr` file, and `simple_dgs.ps` once
  the instrument is created.
- **The list at the top sets nothing.** `ps: NXdisk_chopper` tells mypy and your editor what
  `simple_dgs.ps` is. The instrument works without it.
- **`default_ctrl_params` are the control parameters of `SimpleDGS()`**, created without any.
- **The order is the beam order.** The neutrons meet the components in the order `create_components`
  returns them. The straight guide is in three parts, since `bw` and `ps` each stand in a gap in it.
- **It only returns the components.** It sets nothing, and takes `lambda0` from the control
  parameters it is given, not from `self`: `Instrument` calls it again when one of them changes.
- **A value can be the name of an instrument parameter.** `ps` has `nu="nu_ps"` and
  `delay="delay_ps"`, which step 3 defines.
- **A component can be placed relative to one before it**, with `at` in m and `rotated` in deg.
  Without `relative`, it is in the lab frame. A reference that does not come before it raises a
  `ValueError` at once.
- **An `Arm` is a frame to place others in.** The detector is relative to `sample_pos`, and so is a
  sample. The arm must have this name.
- **The sample has a place in the beam too.** `place_sample` returns the one the instrument is
  created with ([Add a sample](#add-a-sample)), at `sample_pos`, and nothing if `sample` is `None`. An
  instrument without this line, or without `sample_pos`, refuses a sample.
- **The beam order need not be the order in space.** `beamstop_monitor` stands after the sample, but
  comes before it in the beam order. Each neutron is taken to the monitor, counted, and given back
  unchanged (`restore_neutron=1`), so the monitor records the direct beam as if there were no
  sample.

[Components](../reference/components.md) lists the components there are and their fields.

## 3. The instrument parameters

`create_instr_params` gives the values of these names, computed from the control parameters it is
given:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/instruments/simple_dgs/model.py:instr_params"
```
<!-- fmt:on -->

The [frequencies](design-the-choppers-for-rrm.md#what-rrm-changes) and the
[delays](design-the-choppers-for-rrm.md#6-set-the-delays) are those of the design: at `rrm` = 4, 14 Hz for
`bw`, 84 Hz for `ps` and 56 Hz for `mc`, all three phased to `lambda0`.

Read them as `instrument.instr_params`. It calls `create_instr_params` each time, so they always
follow the control parameters.

## Change a control parameter

That is the whole instrument. `update_ctrl_params` of `Instrument` changes a control parameter, and
everything that depends on it follows:

```python
simple_dgs.update_ctrl_params(lambda0=4.0)
```

- The instrument parameters are computed again, so the choppers move to the new wavelength.
- `create_components` is called with the old and with the new control parameters, and the values that
  differ are changed: here the band of the source and of the monitors.
- Every other value stays, also one you changed yourself, such as `simple_dgs.sample_monitor.xwidth`.

This works because `create_components` is the only place that says how the components depend on the
control parameters. It must return the same names for any of them. A value set elsewhere, such as
after the instrument is created, does not follow them.

## Check it

The finished file is
[`model.py`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/instruments/simple_dgs/model.py),
in a package of its own in `mcdgs.instruments`, as every instrument. Create the
instrument and print it:

```python
from mcdgs.instruments.simple_dgs.model import SimpleDGS, SimpleDGSCtrlParams

ctrl_params = SimpleDGSCtrlParams(lambda0=2.0, rrm=4)
simple_dgs = SimpleDGS(ctrl_params)
print(simple_dgs)
```

```text
--8<-- "docs/instruments/simple_dgs/figures/build-an-instrument/build_an_instrument.txt"
```

Check the `position` column, in the lab frame, against
[the design](design-the-choppers-for-rrm.md#the-finished-design): a component in the wrong place shows
there.

Then look at it. The function
[`draw`](../reference/diagnostics.md#mcdgs.diagnostics.simple_dgs.build_an_instrument.draw) made the
views below. In them, a name with an arrow, in the color of the component, marks the center of every
component but the three parts of the guide. Components at the same place share a label.

![SimpleDGS seen from above, from the source to the detector](../instruments/simple_dgs/figures/build-an-instrument/simple_dgs_top.png)

The whole instrument from above: z along the beam and x across it, in m. x is stretched about 57
times more than z, or the guide, 3 cm wide, would be a thin line; so the detector looks like a
line, not an arc. In gray on the left is the source, with the moderator and the beam ports around
it. The guide is in green up to `bw`, in blue up to `ps` and in cyan up to `mc`. The choppers are the longest lines
across the guide: their disks, seen edge on.

![SimpleDGS seen from the side, from the source to the beamstop monitor](../instruments/simple_dgs/figures/build-an-instrument/simple_dgs_side.png)

The same from the side, with y up, stretched likewise and without the detector, which would cover the
end of the beamline. The disks reach below the beam, which crosses them at the top.

![The end of SimpleDGS and its detector, from above, at the same scale on both axes](../instruments/simple_dgs/figures/build-an-instrument/simple_dgs_sample_top.png)

The last meters from above, with the same scale on both axes: `pre_sample_monitor` is 1.5 m before
the sample position, at z = 164 m, `beamstop_monitor` 2.5 m after it, and the detector 3 m from it.
The detector's angles are positive toward +x, so it reaches 120° at the top and −30° at the bottom.

![The end of SimpleDGS and its detector, from the side, at the same scale on both axes](../instruments/simple_dgs/figures/build-an-instrument/simple_dgs_sample_side.png)

The same from the side. The detector is 2 m high, centered on the beam, and drawn transparent, so that
the sample position and `beamstop_monitor` show through it.

## Add a sample

Without a sample, only the direct beam reaches the detector, near 0°. Give one when you create the
instrument:

```python
from mcdgs.samples import vanadium

simple_dgs = SimpleDGS(ctrl_params, sample=vanadium())
```

It goes to `sample_pos`, after `sample_monitor` in beam order, and so before the detector.

## Where to go from here

First check the timing of the choppers, in under a second:
[Simulate the choppers with tof](simulate-the-choppers-with-tof.md). Then the instrument is ready to
[run in McStas](run-a-simulation.md).

[T-Rex](../instruments/trex/index.md), [CSPEC](../instruments/cspec/index.md) and
[LET](../instruments/let/index.md) follow the same three steps, with more components. Their packages
have a module each for the guides, the choppers, the monitors and the detectors, next to
`model.py`. To make the simulation of an instrument with choppers faster, see
[Mask a source](mask-a-source.md).

## Making the figures

The figures and the printout are not made with the site: `pixi run docs-diagnostics simple_dgs`
makes them again.
