# Build an instrument

An instrument is a Python class. This page writes one step by step: `SimpleDGS`, a direct geometry
spectrometer reduced to its principle, with a source, a straight guide, three disk
choppers, three monitors and a detector.

- The **bandwidth chopper**, `bw`, at 20 m, lets through a band of wavelengths, 1.2 Å wide, around
  `lambda0`.
- The **pulse-shaping chopper**, `ps`, at 108 m, cuts a short pulse out of the long one of the
  source.
- The **monochromatic chopper**, `mc`, at 162 m, lets through the neutrons of that pulse that arrive
  while it is open. Each opening picks one wavelength.
- The **pre-sample monitor**, `pre_sample_monitor`, is at 162.5 m, after the guide and `mc`.
- The **sample position** is at 164 m. `sample_monitor` records the beam there, which only a
  simulation can do with a sample in place.
- The **beamstop monitor**, `beamstop_monitor`, is at 166.5 m, after the sample and before the
  detector. The flight of the neutrons between it and `pre_sample_monitor` gives their incident
  energy (see [Determine the incident energy](determine-the-incident-energy.md)).
- The **detector**, `banana_detector`, is part of a cylinder 3 m around the sample, from −30° to
  120° in the horizontal plane and 2 m high.

`SimpleDGS` is no real instrument, and its dimensions are round numbers. It works as T-Rex and CSPEC
do, and is about as long: its choppers let several wavelengths of each source pulse through
([How the choppers work together](#how-the-choppers-work-together)).

In the views below, a name with an arrow, in the color of the component, marks the center of every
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

![The disk of bw, with one slit of 30.6°](../instruments/simple_dgs/figures/build-an-instrument/chopper_bw.svg){ width="300" }
![The disk of ps and of mc, with one slit of 10°](../instruments/simple_dgs/figures/build-an-instrument/chopper_ps.svg){ width="300" }

The disk of `bw`, then that of `ps`. Both are 0.35 m in radius and have one slit, 5 cm high: 30.6° wide
for `bw`, and 10° for `ps`. That of `mc` is the same as that of `ps`; only its frequency and its delay
are different. The beam crosses the disks at the top. TDC, the top dead center, is the zero mark, from which the edges of the slit are measured.

## How the choppers work together

The source gives 14 pulses per second, 71.4 ms apart. With one wavelength from each, the detector
would wait most of that time. So the choppers let several through, one after the other, each with
its own incident energy. This is **repetition rate multiplication**, and the factor `rrm` sets how many.

![The time-distance diagram of SimpleDGS at rrm = 4, two pulses: from each, three bundles of colored lines that start together at the source and spread out toward the detector](../instruments/simple_dgs/figures/simulate-the-choppers-with-tof/simple_dgs_time_distance.png)

Each line is a neutron: time runs across, and distance from the source up. The colored ones reach
the detector. The black lines are the choppers: a neutron crosses one only where it is open.
[Simulate the choppers with tof](simulate-the-choppers-with-tof.md) shows how to draw this diagram.

**1. `mc` picks the wavelengths.** Its disk has one slit, so it opens once per turn. It turns `rrm`
times per source period:

$$f_\mathrm{mc} = \texttt{rrm} \times 14\ \mathrm{Hz}.$$

Neutrons that leave the source together reach `mc` in the order of their wavelengths, the shortest
first, and each opening lets one wavelength through. From one opening to the next, $1/f_\mathrm{mc}$
later, the wavelength grows by

$$\delta\lambda = \frac{h}{m_n} \frac{1}{f_\mathrm{mc}\, L_\mathrm{mc}} = \frac{1.74\ \mathrm{Å}}{\texttt{rrm}}, \qquad L_\mathrm{mc} = 162\ \mathrm{m}.$$

**2. `ps` must be open for each of them.** It sets when the neutrons leave the source, and how
sharp each wavelength is. `ps` is closer to the source, so the wavelengths have spread out less there:
they pass it closer together in time, in proportion to the distance, 108/162 = 2/3 of the time
between them at `mc`. So `ps` must open 3/2 times as often. It has one slit too, so it turns 3/2 times
as fast:

$$f_\mathrm{ps} = \frac{L_\mathrm{mc}}{L_\mathrm{ps}}\, f_\mathrm{mc} = \frac{3}{2} \times \texttt{rrm} \times 14\ \mathrm{Hz}.$$

At any other frequency, some wavelengths would find `ps` closed, or leave the source at another time
than the rest, where its pulse is weaker.

**3. `bw` keeps the pulses of the source apart.** `ps` and `mc` alone would pass every wavelength
$\delta\lambda$ apart, however long, and the slow neutrons of one pulse would arrive with the fast ones of the
next. So only a band may pass. For it to reach the sample within one source period, it can be at most

$$\Delta\lambda_\mathrm{max} = \frac{h}{m_n} \frac{1}{14\ \mathrm{Hz} \times L_\mathrm{sample}} = 1.7\ \mathrm{Å}, \qquad L_\mathrm{sample} = 164\ \mathrm{m}.$$

`SimpleDGS` takes less, $\Delta\lambda$ = 1.2 Å. With 1.7 Å, the wavelengths at the two edges of the band
would be cut, and the last one of a pulse would reach the sample together with the first one of the next.

`bw` turns at 14 Hz, so it opens once for each pulse. Its slit is as wide as the disk turns while
this band passes, at $L_\mathrm{bw}$ = 20 m:

$$\theta = 360° \times 14\ \mathrm{Hz} \times \frac{m_n L_\mathrm{bw}}{h}\, \Delta\lambda = 30.6°.$$

Its distance is a compromise. Closer to the source, the edges of the band blur, because the neutrons
leave over some time, about 1 ms before and after `t0_offset`: at 20 m that blurs them by 0.2 Å,
at 10 m by 0.4 Å. Farther away, the next turn of `bw` lets through slow neutrons that are not so slow:
at 20 m those around 16 Å, at 30 m those around 11 Å.

**4. Every source pulse must find the choppers in the same place.** So each must turn a whole number of
times per source period: `bw` turns once, `mc` `rrm` times and `ps` 3/2 `rrm` times, so `rrm` must be
even. This is why the ratio of the distances of `ps` and `mc` is a simple fraction.

**5. The delays choose which wavelengths.** All three choppers are phased to `lambda0`, which always
passes, in the middle of the band. The others follow, $\delta\lambda$ apart on both sides of it.

| `rrm` | `bw` | `mc` | `ps` | $\delta\lambda$ | Wavelengths at `lambda0` = 2 Å |
| ----- | ---- | ---- | ---- | --------------- | ------------------------------ |
| 2 | 14 Hz | 28 Hz | 42 Hz | 0.87 Å | **2.00** Å |
| 4, the default | 14 Hz | 56 Hz | 84 Hz | 0.44 Å | 1.56, **2.00**, 2.44 Å |
| 8 | 14 Hz | 112 Hz | 168 Hz | 0.22 Å | (1.35), 1.56, 1.78, **2.00**, 2.22, 2.44, (2.65) Å |

The two in parentheses are at the edges of the band: `bw` lets only a little of them through.

A higher `rrm` gives more incident energies, and sharper ones, since faster choppers are open for less
time; but each has fewer neutrons.

[T-Rex](../instruments/trex/choppers.md#frequencies) works the same way, with the same ratio of
distances, 162/108 = 3/2. Its pulse-shaping disks have two slits for each mode, so they open twice per
turn, and turn at 3/4 of the frequency of the monochromatic choppers. It has two disks where
`SimpleDGS` has one: the pairs of pulse-shaping and monochromatic disks open and close the beam faster,
and the second bandwidth chopper also stops the slow neutrons that the first lets through a turn later.

## Where each value goes

Before writing any code, decide what kind of parameter each value is.
[Core concepts](../concepts.md#four-kinds-of-parameter) explains the four kinds:

| If the value | It is a | It goes in | In `SimpleDGS` |
| ------------ | ------- | ---------- | -------------- |
| is fixed when the instrument is built | Design parameter | A field of a component | The width of the guide, the slit of a chopper |
| is chosen for an experiment | Control parameter | `SimpleDGSCtrlParams` | `lambda0`, `rrm`, `t0_offset` |
| follows from that choice, such as the frequency and the delay of a chopper | Instrument parameter | `_all_instr_params`, computed from the control parameters | `nu_ps`, `delay_ps`, and those of `bw` and `mc` |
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

The instrument creates its components in `create_components`, which `Instrument` calls when the
instrument is created. It sets them one by one on `beamline`, an empty `Beamline`, and returns it:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/instruments/simple_dgs/model.py:components"
```
<!-- fmt:on -->

- **The attribute is the name.** `beamline.ps` is the component `ps` in the `.instr` file. On the
  instrument it is `simple_dgs.ps`.
- **The list at the top sets nothing.** `ps: NXdisk_chopper` tells mypy and your editor what
  `simple_dgs.ps` is. The instrument works without it.
- **The order is the beam order.** The neutrons meet the components in the order `create_components`
  sets them. The straight guide is in three parts, since `bw` and `ps` each stand in a gap in it.
- **What depends on a control parameter is set here too.** The source and the monitors take
  `lambda0` from `ctrl_params`, the argument.
- **A value can be the name of an instrument parameter.** `ps` has `nu="nu_ps"` and
  `delay="delay_ps"`, which step 3 defines.
- **A component can be placed relative to one before it**, with `at` in m and `rotated` in deg.
  Without `relative`, it is in the lab frame. A reference that does not come before it raises a
  `ValueError` at once.
- **An `Arm` is a frame to place others in.** The detector is relative to `sample_pos`, and so is a
  sample. The arm must have this name.
- **The sample has a place in the beam too.** `place_sample` sets the one the instrument is created
  with ([Add a sample](#add-a-sample)) at `sample_pos`. If `sample` is `None` it does nothing. An
  instrument without this line, or without `sample_pos`, refuses a sample.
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

The frequencies are those of [How the choppers work together](#how-the-choppers-work-together): 14 Hz
for `bw`, and at `rrm` = 4, 84 Hz for `ps` and 56 Hz for `mc`.

The delay is the time at which the middle of the slit is on the beam. A neutron of wavelength
$\lambda_0$ leaves the moderator at $t_0$, `t0_offset`, and flies the distance $L$ to the
chopper, so

$$t_\mathrm{delay} = t_0 + \frac{L}{v(\lambda_0)}, \qquad v(\lambda_0) = \frac{h}{m_n \lambda_0}.$$

For `ps` at 2 Å it is 1.70 ms + 54.60 ms = 56.30 ms.

It is a property, computed each time it is read, so it always follows the control parameters.
Read it as `instrument.instr_params`.

## Change a control parameter

That is the whole instrument. `update_ctrl_params` of `Instrument` changes a control parameter, and
everything that depends on it follows:

```python
simple_dgs.update_ctrl_params(lambda0=4.0)
```

- The instrument parameters are computed again, so the choppers move to the new wavelength.
- The components are created with the old and with the new control parameters, and the values that
  differ are changed: here the band of the source and of the monitors.
- Every other value stays, also one you changed yourself, such as `simple_dgs.sample_monitor.xwidth`.

This works because `create_components` is the only place that says how the components depend on the
control parameters. A value set elsewhere, such as after the instrument is created, does not follow
them.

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

Check the `position` column, in the lab frame, against the design: a component in the wrong place
shows there.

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
