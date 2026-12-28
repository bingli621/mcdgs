# Determine the incident energy

The incident energy Ei of a chopper spectrometer is not known exactly from its settings, so it is
measured, as on a real instrument: two monitors in the direct beam record when a pulse reaches
them, and Ei follows from the distance between them and the time the neutrons take.

This page shows how, with `SimpleDGS` of [Build an instrument](build-an-instrument.md) at
`lambda0` = 2 Å and `rrm` = 4. For each pulse of the source, its choppers let four sub-pulses through,
each with its own Ei
([How the choppers work together](build-an-instrument.md#how-the-choppers-work-together)). It also
shows how to get Ei from one monitor, for an instrument that does not have two, and
[what to watch with several sub-pulses](#several-sub-pulses).

## The two monitors

| Monitor | Along the beam | Where |
| ------- | -------------- | ----- |
| `pre_sample_monitor` | 58.5 m | After the guide and the monochromatic chopper, 1.5 m before the sample |
| `beamstop_monitor` | 62.5 m | At the beamstop, 2.5 m after the sample and before the detector |

Both record time against wavelength, in time bins of 5 µs. `beamstop_monitor` stands after the
sample, but comes before it in the beam order, so it counts the direct beam even with a sample in
place (see [Build an instrument](build-an-instrument.md#2-the-components)).

`sample_monitor`, at the sample position, is not used: on a real instrument, the sample is there.

## Run the instrument

Run it, and read the maps of both monitors, as in [Read the output](read-the-output.md#a-monitor):

```python
from mcdgs.instruments.simple_dgs.model import CtrlParams, SimpleDGS
from mcdgs.mcstas import Simulation, read_mcstas_maps
from mcdgs.reduction.binning import monitor_bins

MONITORS = ("pre_sample_monitor", "beamstop_monitor")

ctrl_params = CtrlParams(lambda0=2.0, rrm=4)
instrument = SimpleDGS(ctrl_params)
run = Simulation(instrument).run(ncount=1e8, seed=1)
bins = {name: monitor_bins(getattr(instrument, name).bin_limits) for name in MONITORS}
maps = read_mcstas_maps(run, bins)
```

## Find the sub-pulses at each monitor

`find_patches` finds the sub-pulses in a map. A sub-pulse is a run of time bins with neutrons, and its
time is the mean time of its neutrons, weighted by their intensity:

<!-- fmt:off -->
```python
from mcdgs.reduction.patches import find_patches

--8<-- "src/mcdgs/diagnostics/simple_dgs/determine_the_incident_energy.py:pulses"
```
<!-- fmt:on -->

![The intensity at both monitors of SimpleDGS against time, with four sub-pulses at each and their mean times](../instruments/simple_dgs/figures/determine-the-incident-energy/determine_the_incident_energy.png)

The intensity at both monitors against time, summed over wavelength, with four time bins of the
monitors to a point. The dashed lines are the mean times, `pulses[name].time`:

| Sub-pulse | At `pre_sample_monitor` | At `beamstop_monitor` | Flight between them |
| --------- | ----------------------- | --------------------- | ------------------- |
| 0 | 12.979 ms | 13.755 ms | 0.777 ms |
| 1, `lambda0` | 31.279 ms | 33.302 ms | 2.023 ms |
| 2 | 49.595 ms | 52.868 ms | 3.273 ms |
| 3 | 67.784 ms | 72.273 ms | 4.489 ms |

## Ei from the two monitors

The positions of the monitors come from the instrument:

<!-- fmt:off -->
```python
import scipp as sc

--8<-- "src/mcdgs/diagnostics/simple_dgs/determine_the_incident_energy.py:positions"
```
<!-- fmt:on -->

`subpulse_flight` takes the sub-pulses and the position at each monitor, pairs them, and gives the
flight of each between them:

<!-- fmt:off -->
```python
from mcdgs.reduction.patches import subpulse_flight

--8<-- "src/mcdgs/diagnostics/simple_dgs/determine_the_incident_energy.py:two_monitors"
```
<!-- fmt:on -->

`flight.coords["incident_energy"]` is Ei, with one value for each sub-pulse:
138.648, 20.438, 7.807 and 4.150 meV. That of `lambda0` comes from a flight of 4 m in 2.0229 ms.
Nothing is assumed about the source or the choppers.

### How it is calculated

A neutron that flies the distance $L$ in the time $t$ has the wavelength and the energy

$$
\lambda_i = \frac{h\,t}{m_n L}, \qquad E_i = \frac{h^2}{2 m_n \lambda_i^2} = \frac{1}{2} m_n \left(\frac{L}{t}\right)^2 .
$$

mcdgs writes this as a graph of [scippneutron](https://scipp.github.io/scippneutron/) functions,
`EI_GRAPH`. Each entry is a coordinate, and the function that computes it from the coordinates
named by its arguments, or another name for a coordinate:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/reduction/incident_energy.py:ei_graph"
```
<!-- fmt:on -->

![The graph of EI_GRAPH, drawn by sc.show_graph: start_position and end_position become source_position and position, which give Ltotal; time_at_start and time_at_end give tof; tof and Ltotal give incident_wavelength, which gives incident_energy](../instruments/simple_dgs/figures/determine-the-incident-energy/determine_the_incident_energy_graph.svg)

The graph, drawn by `sc.show_graph`: the coordinates are boxes, and the functions gray labels
between them. A dashed arrow gives a coordinate another name. In scippneutron a flight runs from a
source to a position; here it runs between any two points, so the start is named the source and the
end the position.

| Coordinate | Function | Computes |
| ---------- | -------- | -------- |
| `Ltotal` | `total_straight_beam_length_no_scatter` | $L$, from `start_position` to `end_position` |
| `tof` | `time_of_flight`, of mcdgs | $t = \texttt{time_at_end} - \texttt{time_at_start}$ |
| `incident_wavelength` | `wavelength_from_tof` | $\lambda_i$ |
| `incident_energy` | `incident_energy_from_wavelength` | $E_i$ |

[`incident_flight`](../reference/reduction.md) follows the graph for any two positions and times,
and `subpulse_flight` calls it.

## Ei from one monitor

With one monitor, the flight starts at the source. When the sub-pulses leave the source is
not measured: it is taken to be `t0_offset`, 1.7 ms, the time the choppers are phased to:

<!-- fmt:off -->
```python
from mcdgs.reduction.incident_energy import incident_flight

--8<-- "src/mcdgs/diagnostics/simple_dgs/determine_the_incident_energy.py:one_monitor"
```
<!-- fmt:on -->

`from_source["incident_energy"]` is 20.446 meV for the sub-pulse of `lambda0`, from a flight of
58.5 m in 29.579 ms.

## Check the result

The monitors of a simulation also record the wavelength of each neutron, which those of a real
instrument do not. The mean wavelength of each sub-pulse gives the Ei it should have:

<!-- fmt:off -->
```python
from scippneutron.conversion import tof as tof_kernels

--8<-- "src/mcdgs/diagnostics/simple_dgs/determine_the_incident_energy.py:reference"
```
<!-- fmt:on -->

| Sub-pulse | Mean wavelength | Ei from it | Two monitors | One monitor |
| --------- | --------------- | ---------- | ------------ | ----------- |
| 0 | 0.768 Å | 138.633 meV | 138.648 meV (+0.01 %) | 140.621 meV (+1.43 %) |
| 1, `lambda0` | 2.001 Å | 20.431 meV | 20.438 meV (+0.03 %) | 20.446 meV (+0.07 %) |
| 2 | 3.238 Å | 7.804 meV | 7.807 meV (+0.04 %) | 7.798 meV (−0.08 %) |
| 3 | 4.440 Å | 4.150 meV | 4.150 meV (−0.01 %) | 4.096 meV (−1.30 %) |

Two monitors give every Ei to 0.04 %. One monitor is off by more than 1 % for the first and the last
sub-pulse, whose neutrons do not leave the source at 1.7 ms on average. Those of sub-pulse 0 leave
0.08 ms earlier, which matters most for the shortest flight. Those of sub-pulse 3 leave 0.43 ms
later: the end of the simulated band, at 4.47 Å, cuts off the neutrons that leave early.

## Which method to use

$E_i$ goes as $1/t^2$, so an error $\delta t$ in the time of the flight gives

$$
\frac{\delta E_i}{E_i} = 2\,\frac{\delta t}{t} .
$$

For the sub-pulse of `lambda0`:

| | Two monitors | One monitor |
| - | ------------ | ----------- |
| Assumes | Nothing about the source | That every sub-pulse leaves the source at `t0_offset` |
| Flight here | 2.02 ms: short | 29.6 ms: long |
| An error of 10 µs at a monitor | 1.0 % in Ei with it at one of the two | 0.07 % in Ei |
| What to watch | The time bins of the monitors | The time the sub-pulse leaves the source: 0.1 ms off is 0.7 % in Ei |

Use two monitors if the instrument has them, with fine time bins. The mean time of a sub-pulse
that fills only one or two bins can be off by up to half a bin. Those of `SimpleDGS` are up to
0.18 ms wide (RMS), many bins of 5 µs. Those of T-Rex are only 0.02 to 0.03 ms wide: there, bins
of 0.05 ms put Ei off by up to 1 %, and bins of 5 µs by 0.2 % at most (see
[Why the time bins matter](../instruments/trex/incident-energy.md#why-the-time-bins-matter)).

One monitor is good enough where every sub-pulse leaves the source close to `t0_offset`, and better the
longer the instrument.

## Several sub-pulses

The same code works for any number of sub-pulses: `find_patches` finds every one, and the coordinates
of `flight` have one value for each, along `subpulse`. Two things are to watch:

- **Weak patches.** Some neutrons leak through between the sub-pulses. `subpulse_flight` leaves out
  the patches with less than 2 % of the intensity of the strongest, its `min_fraction`.
- **The pairs.** The n-th sub-pulse at one monitor is taken to be the n-th at the other. This needs
  a flight between the monitors shorter than the time between sub-pulses, which it does not
  check. Here the flight takes at most 4.5 ms, and the sub-pulses are 18 ms apart.
  It raises a `ValueError` if the monitors do not have as many sub-pulses, or if one reaches
  the second monitor first.

The results of each instrument:

- [T-Rex](../instruments/trex/incident-energy.md) has both monitors, and compares both methods for
  its 15 sub-pulses.
- [CSPEC](../instruments/cspec/incident-energy.md) has no pre-sample or beamstop monitor yet, and
  uses one monitor.

## Making the figures

The figures need McStas, so they are not made with the site: `pixi run docs-diagnostics simple_dgs`
makes them again, with those of [Build an instrument](build-an-instrument.md). To make them alone,
run:

```bash
pixi run python -m mcdgs.diagnostics.simple_dgs.determine_the_incident_energy
```

It runs 1e8 McStas rays with seed 1, prints the values of this page, and saves the figures to
`mcdgs_workspace/SimpleDGS/results/determine_the_incident_energy/`, or to the folder given with
`--out`.
