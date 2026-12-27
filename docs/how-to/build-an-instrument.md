# Build an instrument

An instrument is a Python class. This page writes one step by step: `SimpleDGS`, a direct geometry
spectrometer reduced to its principle, with a source, a straight guide, two disk
choppers, three monitors and a detector.

- The **pulse-shaping chopper**, `ps`, at 32 m, cuts a short pulse out of the long one of the
  source.
- The **monochromatic chopper**, `mc`, at 58 m, lets through the neutrons of that pulse that arrive
  at one time, so those of one wavelength.
- The **pre-sample monitor**, `pre_sample_monitor`, is at 58.5 m, after the guide and `mc`.
- The **sample position** is at 60 m. `sample_monitor` records the beam there, which only a
  simulation can do with a sample in place.
- The **beamstop monitor**, `beamstop_monitor`, is at 62.5 m, after the sample and before the
  detector. The flight of the neutrons between it and `pre_sample_monitor` gives their incident
  energy.
- The **detector**, `banana_detector`, is part of a cylinder 3 m around the sample, from −30° to
  120° in the horizontal plane and 2 m high.

`SimpleDGS` is no real instrument, and its dimensions are round numbers.

![SimpleDGS seen from above, from the source to the detector](../instruments/simple_dgs/figures/build-an-instrument/simple_dgs_top.png)

The whole instrument from above, as McStas draws it: z along the beam and x across it, in m. x is
stretched, so the detector does not look round. In gray on the left is the source, with the moderator
and the beam ports around it. The guide is in green up to `ps`, in yellow, and in blue up to `mc`,
in magenta. The short lines are `pre_sample_monitor`, in cyan, and `beamstop_monitor`, in orange. The
sample position is in dark gray, between them, and the detector in red.

![The end of SimpleDGS seen from above, with the detector around the sample position](../instruments/simple_dgs/figures/build-an-instrument/simple_dgs_detector.png){ width="600" }

The last meters, with the same scale on both axes: `pre_sample_monitor` is 1.5 m before the sample
position, at z = 60 m, `beamstop_monitor` 2.5 m after it, and the detector 3 m from it. The
detector's angles are positive toward +x, so it reaches 120° at the top and −30° at the bottom.

![The disk of both choppers, with one slit of 10°](../instruments/simple_dgs/figures/build-an-instrument/chopper_ps.svg){ width="300" }

The disk of `ps`: 0.35 m in radius, with one slit, 10° wide and 5 cm high. That of `mc` is the
same, and turns at the same frequency; only its delay is different. The beam crosses the disk at the
top. TDC, the top dead center, is its zero mark, from which the edges of the slit are measured.

## Where each value goes

Before writing any code, decide what kind of parameter each value is.
[Core concepts](../concepts.md#four-kinds-of-parameter) explains the four kinds:

| If the value | It is a | It goes in | In `SimpleDGS` |
| ------------ | ------- | ---------- | -------------- |
| is fixed when the instrument is built | Design parameter | A field of a component | The width of the guide, the slit of a chopper |
| is chosen for an experiment | Control parameter | `CtrlParams` | `lambda0`, `nu`, `t0_offset` |
| is what McStas needs to run at that choice | McStas instrument parameter | `_all_instr_params`, computed from the control parameters | `nu_ps`, `delay_ps`, `nu_mc`, `delay_mc` |
| says how to simulate, not what | Simulation parameter | Not in the instrument: a keyword of the run | `ncount`, `seed` |

So a user sets the wavelength, `lambda0`, and never the delay of a chopper: the instrument
computes that.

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

- The class is a frozen dataclass that extends `BaseCtrlParams`. Its values cannot be changed in
  place, only with `update_ctrl_params` ([step 4](#4-change-a-control-parameter)), so the
  instrument always knows.
- Each field is `Annotated[type, unit, comment]`, with a default. The printout shows the unit and
  the comment.
- `__post_init__` refuses values that make no sense. It runs when the parameters are created and
  each time they change. Here the choppers must turn at a multiple of the 14 Hz of the source, or
  they would be open at another time in each pulse.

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

The instrument sets its components in `__init__`, after calling that of `Instrument`:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/instruments/simple_dgs/model.py:components"
```
<!-- fmt:on -->

- **The attribute is the name.** `self.ps` is the component `ps` in the `.instr` file.
- **The order is the beam order.** McStas takes the components in the order `__init__` sets them.
  The straight guide is in two parts, `guide_1` and `guide_2`, since `ps` stands in a gap in it.
- **A value can be the name of an instrument parameter.** `ps` has `nu="nu_ps"` and
  `delay="delay_ps"`, which step 3 defines.
- **A component can be placed relative to one before it**, with `at` in m and `rotated` in deg.
  Without `relative`, it is in the lab frame. A reference that does not come before it raises a
  `ValueError` at once.
- **An `Arm` is a frame to place others in.** The detector is relative to `sample_pos`, and a
  sample would be too.
- **The beam order need not be the order in space.** `beamstop_monitor` stands after the sample, but
  comes before it in the beam order. McStas takes each neutron to the monitor, counts it, and
  gives it back unchanged (`restore_neutron=1`), so the monitor records the direct beam as if there
  were no sample.

[Components](../reference/components.md) lists the components there are and their fields.

## 3. The McStas instrument parameters

`_all_instr_params` gives the values of these names, computed from the control parameters:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/instruments/simple_dgs/model.py:instr_params"
```
<!-- fmt:on -->

The delay is the time at which the middle of the slit is on the beam. A neutron of wavelength
$\lambda_0$ leaves the moderator at $t_0$, `t0_offset`, and flies the distance $L$ to the
chopper, so

$$t_\mathrm{delay} = t_0 + \frac{L}{v(\lambda_0)}, \qquad v(\lambda_0) = \frac{h}{m_n \lambda_0}.$$

For `ps` at 2 Å it is 1.70 ms + 16.18 ms = 17.88 ms.

It is a property, computed each time it is read, so it always follows the control parameters.
Read it as `instrument.instr_params`.

## 4. Change a control parameter

`update_ctrl_params` of `Instrument` replaces the control parameters, and the instrument parameters
follow. A component with a number computed from a control parameter does not: it must be created
again. Here these are the source and the monitors, whose band depends on `lambda0`:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/instruments/simple_dgs/model.py:update"
```
<!-- fmt:on -->

`replace_components` puts each in its place in the beam. Without this step, the choppers would move
to the new wavelength while the source still emitted the old band. An instrument in which no
component takes such a number does not need its own `update_ctrl_params`.

## Check it

The finished file is
[`model.py`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/instruments/simple_dgs/model.py),
in a package of its own in `mcdgs.instruments`, as every instrument. Creating an instrument does not
start McStas, so look at it first:

```python
from mcdgs.instruments.simple_dgs.model import CtrlParams, SimpleDGS

ctrl_params = CtrlParams(lambda0=2.0)
simple_dgs = SimpleDGS(ctrl_params)
print(simple_dgs)
```

```text
--8<-- "docs/instruments/simple_dgs/figures/build-an-instrument/build_an_instrument.txt"
```

Check the `position` column, in the lab frame, against the design: a component in the wrong place
shows there.

## Run it

The simulation parameters come in only now, as keywords of the run:

```python
from mcdgs.mcstas import Simulation

simulation = Simulation(simple_dgs)
run_2A = simulation.run(ncount=1e8, seed=1)

simple_dgs.update_ctrl_params(lambda0=4.0)
run_4A = simulation.run(ncount=1e8, seed=1)
```

An instrument parameter can also be a keyword of a run, such as `simulation.run(delay_mc=0.032)`.
It holds for that run only, and the instrument keeps its own value.
[Run a McStas simulation](run-a-simulation.md) covers runs and scans, and
[Read the output](read-the-output.md) the monitors.

![The wavelength spectrum at the sample position of SimpleDGS, at lambda0 = 2 and 4 Å](../instruments/simple_dgs/figures/build-an-instrument/build_an_instrument.png)

Each run gives one line, at its `lambda0`. This checks the whole chain, from the control parameter
to the delays of the choppers and the band of the source.

!!! note "Faster choppers can pass more than one wavelength"

    The choppers open again every turn, so the pair can also pass wavelengths
    $h / (m_n\, \nu\, \Delta L)$ apart, with $\Delta L$ = 26 m between them. At 56 Hz that is
    2.72 Å, outside the simulated band of ±2.47 Å. At a higher `nu` it falls inside it.

## Add a sample

Without a sample, only the direct beam reaches the detector, near 0°. A sample goes after
`sample_monitor` in beam order, and so before the detector:

```python
from mcdgs.samples import vanadium

sample = vanadium(relative="sample_pos")
simple_dgs.insert_components_after("sample_monitor", {"sample": sample})
run = simulation.run(ncount=1e8, seed=1)
```

Give the sample `relative="sample_pos"`: without it, it would be at the origin, at the source.

The detector lists each neutron that reaches it, with its pixel, time and wavelength.
[Detector pixels](read-the-output.md#detector-pixels) shows how to read them.

## Where to go from here

[T-Rex](../instruments/trex/index.md), [CSPEC](../instruments/cspec/index.md) and
[LET](../instruments/let/index.md) follow the same four steps, with more components. Their packages
have a module each for the guides, the choppers, the monitors and the detectors, next to
`model.py`. To make the simulation of an instrument with choppers faster, see
[Mask a source](mask-a-source.md).

## Making the figures

The figures and the printout need McStas, so they are not made with the site:
`pixi run docs-diagnostics simple_dgs` makes them again.
