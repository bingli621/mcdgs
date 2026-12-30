# Time-distance diagram

The time-distance diagram follows neutrons of LET from the moderator, through the choppers, to
the sample and the detector. Time runs across and distance from the source up. Each neutron is a
straight line whose slope is its speed, so the slow, long wavelengths lean further to the right.
It comes from a [tof](../../how-to/simulate-the-choppers-with-tof.md) run. tof follows each
neutron through the choppers, but takes the guides as letting everything through.

## The code

tof takes the pulse of the moderator of LET from its McStas table (see [Source](source.md)), each
[monitor](details.md#monitors) of LET as a detector, and the
[banana detector](details.md#detector) as one detector, `detector`, 3.5 m beyond the sample. So
the rays run on from the last disk, `res2`, to the sample and the detector. The
instrument is LET at its default parameters:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/let/time_distance.py:instrument"
```
<!-- fmt:on -->

`time_distance_diagram(let)`, from `mcdgs.tof.time_distance`, builds the tof model of the
instrument at its current parameters, runs it and draws the diagram:

<!-- fmt:off -->
```python
from mcdgs.tof import time_distance_diagram

--8<-- "src/mcdgs/diagnostics/let/time_distance.py:time_distance"
```
<!-- fmt:on -->

`N_PULSES`, `VISIBLE_RAYS` and `BLOCKED_RAYS` are set at the top of the module; their values are
below. The diagram has one pulse: the neutrons that reach the detector do so within 72 ms, while
the next pulse leaves 100 ms after the first.

## The parameters of the simulation

The first diagram is at the default control parameters, with these settings:

--8<-- "docs/instruments/let/figures/time-distance/let_time_distance_params.txt"

The band of the source follows from `ei` and `de`. The frequencies and delays of the choppers
follow from the control parameters, as [Chopper timing](details.md#chopper-timing) explains.

## At the defaults

![The time-distance diagram of LET, one pulse at the default parameters](figures/time-distance/let_time_distance.png)

- **Colored lines** are neutrons that reach the detector, colored by wavelength.
- **Gray lines** are neutrons that a chopper stops. Each one ends at the chopper that stops it.
- **Black lines** are the choppers. Each gap in a line is a time when that chopper is open.
- **Thick gray lines** are the pulse at the moderator, the monitors and the detector: the time
  monitors `monitor1` to `monitor6`, each by its chopper; the monitors at the movable guide, at
  21.5 and 22.4 m; those at the sample, at 25 m, whose labels overlap; and `detector` at 28.5 m.

The band of the source at the defaults is the widest, 0.1 to 10 Å. Six sub-pulses reach the
detector, one for each incident energy the choppers pass in the band: 1.3, 3.0, 4.7, 6.4, 8.1 and
9.7 Å, from 46 to 0.86 meV, arriving at the detector from about 10 to 70 ms. Each is a narrow fan
that leaves the moderator at the start of the pulse. The pulse-shaping choppers stop most of the
pulse; the pulse-removal chopper stops the neutrons that left late, which would reach the
resolution choppers at their openings in between (see [Choppers](choppers.md#frequencies)); and
the resolution choppers trim each sub-pulse to its final width. The
fastest neutrons of the band, of 0.1 Å, cross the whole instrument in a few ms and are stopped,
in gray at the bottom left.

## With the band of ISIS_LET.instr

![The time-distance diagram of LET, one pulse with de = 1.1](figures/time-distance/let_time_distance_de_1.1.png)

The same choppers, with `de` = 1.1, as ISIS_LET.instr has it: 3.364 to 4.07 meV, 4.483 to
4.932 Å.

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/let/time_distance.py:file_band"
```
<!-- fmt:on -->

The band is narrow, so the neutrons fly as one bundle. Those that leave the moderator late are
stopped at the pulse-shaping choppers, at 7.8 m, and at the pulse-removal chopper, at 11.7 m,
and a few at the resolution choppers, at 23.5 m.
One sub-pulse reaches the sample, about 30 ms after the pulse, from 4.65 to 4.72 Å: the incident
energy `ei`. The other sub-pulses of the choppers are 1.684 Å away, outside the band.

The labels of components close together overlap: `ps1`, `ps2` and `fo`, `res1`, `res2` and
`monitor6`, and the monitors at the movable guide and at the sample.
The title is `let.running_conditions()`, the control parameters with their values; that of the
second diagram has its `de` on a line above. tof draws the time in µs.

## Other settings

Change the control parameters with `update_ctrl_params` and draw again. The other settings are
keyword arguments; `figsize` and `cmap` set the size of the figure and the colormap:

```python
let.update_ctrl_params(ei=8.0, res="HR")
time_distance_diagram(let, 100_000, seed=1, blocked_rays=0)  # no gray lines
```

[`mcdgs.diagnostics.let.time_distance`](../../reference/diagnostics.md) makes the diagrams and the
table of their parameters, and `pixi run docs-diagnostics` runs it.
