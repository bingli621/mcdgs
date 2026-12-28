# Build an instrument

An instrument is a Python class. This page writes one step by step: `SimpleDGS`, a direct geometry
spectrometer reduced to its principle, with a source, a straight guide, two disk
choppers, three monitors and a detector.

- The **pulse-shaping chopper**, `ps`, at 38 m, cuts a short pulse out of the long one of the
  source.
- The **monochromatic chopper**, `mc`, at 57 m, lets through the neutrons of that pulse that arrive
  while it is open. Each opening picks one wavelength.
- The **pre-sample monitor**, `pre_sample_monitor`, is at 58.5 m, after the guide and `mc`.
- The **sample position** is at 60 m. `sample_monitor` records the beam there, which only a
  simulation can do with a sample in place.
- The **beamstop monitor**, `beamstop_monitor`, is at 62.5 m, after the sample and before the
  detector. The flight of the neutrons between it and `pre_sample_monitor` gives their incident
  energy (see [Determine the incident energy](determine-the-incident-energy.md)).
- The **detector**, `banana_detector`, is part of a cylinder 3 m around the sample, from −30° to
  120° in the horizontal plane and 2 m high.

`SimpleDGS` is no real instrument, and its dimensions are round numbers. It works as T-Rex and CSPEC
do: its choppers let several wavelengths of each source pulse through
([How the choppers work together](#how-the-choppers-work-together)).

In the views below, a name with an arrow, in the color of the component, marks the center of every
component but the two parts of the guide. Components at the same place share a label.

![SimpleDGS seen from above, from the source to the detector](../instruments/simple_dgs/figures/build-an-instrument/simple_dgs_top.png)

The whole instrument from above: z along the beam and x across it, in m. x is stretched about 22
times more than z, or the guide, 3 cm wide, would be a thin line; so the detector looks like a
line, not an arc. In gray on the left is the source, with the moderator and the beam ports around
it. The guide is in green up to `ps` and in blue up to `mc`. The choppers are the longest lines
across the guide: their disks, seen edge on.

![SimpleDGS seen from the side, from the source to the beamstop monitor](../instruments/simple_dgs/figures/build-an-instrument/simple_dgs_side.png)

The same from the side, with y up, stretched likewise and without the detector, which would cover the
end of the beamline. The disks reach below the beam, which crosses them at the top.

![The end of SimpleDGS and its detector, from above, at the same scale on both axes](../instruments/simple_dgs/figures/build-an-instrument/simple_dgs_sample_top.png)

The last meters from above, with the same scale on both axes: `pre_sample_monitor` is 1.5 m before
the sample position, at z = 60 m, `beamstop_monitor` 2.5 m after it, and the detector 3 m from it.
The detector's angles are positive toward +x, so it reaches 120° at the top and −30° at the bottom.

![The end of SimpleDGS and its detector, from the side, at the same scale on both axes](../instruments/simple_dgs/figures/build-an-instrument/simple_dgs_sample_side.png)

The same from the side. The detector is 2 m high, centered on the beam, and drawn transparent, so that
the sample position and `beamstop_monitor` show through it.

![The disk of both choppers, with one slit of 10°](../instruments/simple_dgs/figures/build-an-instrument/chopper_ps.svg){ width="300" }

The disk of `ps`: 0.35 m in radius, with one slit, 10° wide and 5 cm high. That of `mc` is the
same; only its frequency and its delay are different. The beam crosses the disk at the top.
TDC, the top dead center, is its zero mark, from which the edges of the slit are measured.

## How the choppers work together

The source gives 14 pulses per second, 71.4 ms apart. With one wavelength from each, the detector
would wait most of that time. So the choppers let several through, one after the other, each with
its own incident energy. This is **repetition rate multiplication**, and the factor `rrm` sets how many.

![The time-distance diagram of SimpleDGS at rrm = 4, two pulses: from each, four bundles of colored lines that start together at the source and spread out toward the detector](../instruments/simple_dgs/figures/simulate-the-choppers-with-tof/simple_dgs_time_distance.png)

Each line is a neutron: time runs across, and distance from the source up. The colored ones reach
the detector. The black lines are the choppers: a neutron crosses one only where it is open.
[Simulate the choppers with tof](simulate-the-choppers-with-tof.md) shows how to draw this diagram.

**1. `mc` picks the wavelengths.** Its disk has one slit, so it opens once per turn. It turns `rrm`
times per source period:

$$f_\mathrm{mc} = \texttt{rrm} \times 14\ \mathrm{Hz}.$$

Neutrons that leave the source together reach `mc` in the order of their wavelengths, the shortest
first, and each opening lets one wavelength through. From one opening to the next, $1/f_\mathrm{mc}$
later, the wavelength grows by

$$\Delta\lambda = \frac{h}{m_n} \frac{1}{f_\mathrm{mc}\, L_\mathrm{mc}} = \frac{4.96\ \mathrm{Å}}{\texttt{rrm}}, \qquad L_\mathrm{mc} = 57\ \mathrm{m}.$$

**2. `ps` must be open for each of them.** It sets when the neutrons leave the source, and how
sharp each wavelength is. `ps` is closer to the source, so the wavelengths have spread out less there:
they pass it closer together in time, in proportion to the distance, 38/57 = 2/3 of the time
between them at `mc`. So `ps` must open 3/2 times as often. It has one slit too, so it turns 3/2 times
as fast:

$$f_\mathrm{ps} = \frac{L_\mathrm{mc}}{L_\mathrm{ps}}\, f_\mathrm{mc} = \frac{3}{2} \times \texttt{rrm} \times 14\ \mathrm{Hz}.$$

At any other frequency, some wavelengths would find `ps` closed, or leave the source at another time
than the rest, where its pulse is weaker.

**3. Every source pulse must find the choppers in the same place.** So each must turn a whole number of
times per source period: `mc` turns `rrm` times and `ps` 3/2 `rrm` times, so `rrm` must be even. This is
why the ratio of the distances is a simple fraction.

**4. The delays choose which wavelengths.** Both choppers are phased to `lambda0`, which always
passes. The others follow, $\Delta\lambda$ apart on both sides of it.

| `rrm` | `mc` | `ps` | $\Delta\lambda$ | Wavelengths at `lambda0` = 2 Å |
| ----- | ---- | ---- | --------------- | ------------------------------ |
| 2 | 28 Hz | 42 Hz | 2.48 Å | **2.00**, 4.48 Å |
| 4, the default | 56 Hz | 84 Hz | 1.24 Å | 0.76, **2.00**, 3.24, 4.48 Å |
| 8 | 112 Hz | 168 Hz | 0.62 Å | 0.14, 0.76, 1.38, **2.00**, 2.62, 3.24, 3.86, 4.48 Å |

The simulated band ends at 4.47 Å, so of the last one only a part is there. A higher `rrm` gives
more incident energies, and sharper ones, since faster choppers are open for less time; but each has
fewer neutrons.

[T-Rex](../instruments/trex/choppers.md#frequencies) works the same way, with the same ratio of
distances, 162/108 = 3/2. Its pulse-shaping disks have two slits for each mode, so they open twice per
turn, and turn at 3/4 of the frequency of the monochromatic choppers. A real instrument also has
bandwidth choppers, which keep the slow neutrons of one pulse out of the next. `SimpleDGS` needs
none, as its source only simulates the band that fits in one source period.

## Where each value goes

Before writing any code, decide what kind of parameter each value is.
[Core concepts](../concepts.md#four-kinds-of-parameter) explains the four kinds:

| If the value | It is a | It goes in | In `SimpleDGS` |
| ------------ | ------- | ---------- | -------------- |
| is fixed when the instrument is built | Design parameter | A field of a component | The width of the guide, the slit of a chopper |
| is chosen for an experiment | Control parameter | `CtrlParams` | `lambda0`, `rrm`, `t0_offset` |
| follows from that choice, such as the frequency and the delay of a chopper | Instrument parameter | `_all_instr_params`, computed from the control parameters | `nu_ps`, `delay_ps`, `nu_mc`, `delay_mc` |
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

- The class is a frozen dataclass that extends `BaseCtrlParams`. Its values cannot be changed in
  place, only with `update_ctrl_params` ([step 4](#4-change-a-control-parameter)), so the
  instrument always knows.
- Each field is `Annotated[type, unit, comment]`, with a default. The printout shows the unit and
  the comment.
- `__post_init__` refuses values that make no sense. It runs when the parameters are created and
  each time they change. Here `rrm` must be even, or `ps` would be open at another time in every
  second pulse ([How the choppers work together](#how-the-choppers-work-together)). A McStas run would
  not show that: it simulates one pulse.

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
- **The order is the beam order.** The neutrons meet the components in the order `__init__` sets them.
  The straight guide is in two parts, `guide_1` and `guide_2`, since `ps` stands in a gap in it.
- **A value can be the name of an instrument parameter.** `ps` has `nu="nu_ps"` and
  `delay="delay_ps"`, which step 3 defines.
- **A component can be placed relative to one before it**, with `at` in m and `rotated` in deg.
  Without `relative`, it is in the lab frame. A reference that does not come before it raises a
  `ValueError` at once.
- **An `Arm` is a frame to place others in.** The detector is relative to `sample_pos`, and a
  sample would be too.
- **The beam order need not be the order in space.** `beamstop_monitor` stands after the sample, but
  comes before it in the beam order. Each neutron is taken to the monitor, counted, and given back
  unchanged (`restore_neutron=1`), so the monitor records the direct beam as if there were no
  sample.

[Components](../reference/components.md) lists the components there are and their fields.

## 3. The instrument parameters

`_all_instr_params` gives the values of these names, computed from the control parameters:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/instruments/simple_dgs/model.py:instr_params"
```
<!-- fmt:on -->

The frequencies are those of [How the choppers work together](#how-the-choppers-work-together): 56 Hz
for `mc` and 84 Hz for `ps` at `rrm` = 4.

The delay is the time at which the middle of the slit is on the beam. A neutron of wavelength
$\lambda_0$ leaves the moderator at $t_0$, `t0_offset`, and flies the distance $L$ to the
chopper, so

$$t_\mathrm{delay} = t_0 + \frac{L}{v(\lambda_0)}, \qquad v(\lambda_0) = \frac{h}{m_n \lambda_0}.$$

For `ps` at 2 Å it is 1.70 ms + 19.21 ms = 20.91 ms.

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
in a package of its own in `mcdgs.instruments`, as every instrument. Create the
instrument and print it:

```python
from mcdgs.instruments.simple_dgs.model import CtrlParams, SimpleDGS

ctrl_params = CtrlParams(lambda0=2.0, rrm=4)
simple_dgs = SimpleDGS(ctrl_params)
print(simple_dgs)
```

```text
--8<-- "docs/instruments/simple_dgs/figures/build-an-instrument/build_an_instrument.txt"
```

Check the `position` column, in the lab frame, against the design: a component in the wrong place
shows there.

## Add a sample

Without a sample, only the direct beam reaches the detector, near 0°. A sample goes after
`sample_monitor` in beam order, and so before the detector:

```python
from mcdgs.samples import vanadium

sample = vanadium(relative="sample_pos")
simple_dgs.insert_components_after("sample_monitor", {"sample": sample})
```

Give the sample `relative="sample_pos"`: without it, it would be at the origin, at the source.

## Where to go from here

First check the timing of the choppers, in under a second:
[Simulate the choppers with tof](simulate-the-choppers-with-tof.md). Then the instrument is ready to
[run in McStas](run-a-simulation.md).

[T-Rex](../instruments/trex/index.md), [CSPEC](../instruments/cspec/index.md) and
[LET](../instruments/let/index.md) follow the same four steps, with more components. Their packages
have a module each for the guides, the choppers, the monitors and the detectors, next to
`model.py`. To make the simulation of an instrument with choppers faster, see
[Mask a source](mask-a-source.md).

## Making the figures

The figures and the printout are not made with the site: `pixi run docs-diagnostics simple_dgs`
makes them again.
