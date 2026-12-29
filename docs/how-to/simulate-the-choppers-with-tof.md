# Simulate the choppers with tof

Before a McStas simulation, check that the choppers let through the neutrons they should. This
page shows how to do so with two diagrams, of `SimpleDGS` of
[Build an instrument](build-an-instrument.md) at `lambda0` = 2 Å:

| Diagram | Shows | Made from |
| ------- | ----- | --------- |
| [Chopper acceptance diagram](#the-chopper-acceptance-diagram) | When the neutrons that pass leave the source, and with which wavelengths | The opening times of the choppers alone: no neutrons, so it is exact |
| [Time-distance diagram](#the-time-distance-diagram) | The flight of the neutrons, from the source to the detector | A [tof](https://scipp.github.io/tof) run |

tof follows neutrons from the source through the choppers along a single flight path. It knows
nothing of guides or benders, so a million neutrons take well under a second, with nothing to
compile. For intensities, divergence or anything the optics do, use
[McStas](run-a-simulation.md).

Both diagrams take the same instrument object as McStas, with no change to it:

```python
from mcdgs.instruments.simple_dgs.model import SimpleDGS, SimpleDGSCtrlParams

ctrl_params = SimpleDGSCtrlParams(lambda0=2.0, rrm=4)
instrument = SimpleDGS(ctrl_params)
```

## The chopper acceptance diagram

<!-- fmt:off -->
```python
from mcdgs.tof import acceptance_diagram

--8<-- "src/mcdgs/diagnostics/simple_dgs/simulate_the_choppers_with_tof.py:acceptance"
```
<!-- fmt:on -->

![The chopper acceptance diagram of SimpleDGS at rrm = 4, up to 10 ms: a rectangle, one broad stripe of bw across it, thin stripes of ps inside it, and a short piece of mc along three of them](../instruments/simple_dgs/figures/simulate-the-choppers-with-tof/simple_dgs_acceptance.png)

Each point is a neutron, by the time it leaves the source and its wavelength. Each chopper is drawn
over the ones before it, so the last color, that of `mc`, is what reaches the sample.

The dark rectangle is the pulse of the source. Each stripe across it is an opening of a chopper, and
what is left where the stripes of all the choppers overlap passes. The method is that of J.R.D.
Copley, [An acceptance diagram analysis of the contaminant pulse removal problem with direct geometry
neutron chopper spectrometers](https://doi.org/10.1016/S0168-9002(03)01731-5).

The rectangle covers the simulated band, 1.10 to 2.90 Å. In time it goes to 10 ms: the
ESS pulse is 3.5 ms long, followed by a tail. `mc` keeps nothing after 2.7 ms, so the tail does not
reach the sample.

`bw` opens once, so it has one broad stripe, and nothing outside it passes. Inside that
stripe, `mc` keeps three pieces: these are the wavelengths that reach the sample, 0.44 Å apart. The pieces are one above the other: all the wavelengths leave the source at the same time, as
they should ([Design the choppers for RRM](design-the-choppers-for-rrm.md#3-open-ps-for-each-of-them)).
If the frequencies did not match the distances, the pieces would be at different times, or missing.

### Set the time and wavelength range

Give the limits of the pulse, wavelengths in Å and times in s. Here they are around the piece of
`lambda0`:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/simple_dgs/simulate_the_choppers_with_tof.py:acceptance_zoom"
```
<!-- fmt:on -->

![The chopper acceptance diagram of SimpleDGS at rrm = 4, from 1.7 to 2.3 Å and 0.5 to 10 ms: the piece that mc keeps is a thin parallelogram in the stripe of ps, inside that of bw](../instruments/simple_dgs/figures/simulate-the-choppers-with-tof/simple_dgs_acceptance_zoom.png)

The center of the piece is at 1.7 ms and 2 Å: `t0_offset` and `lambda0`, to which the choppers are
phased. If it is not there, a delay is wrong.

Each limit can be left out:

| Argument | Unit | Default |
| -------- | ---- | ------- |
| `wavelength_min`, `wavelength_max` | Å | The band of the source, here 1.10 to 2.90 Å |
| `time_min` | s | 0 |
| `time_max` | s | The pulse length of the source, 3.5 ms at ESS. An ISIS moderator has none, so give it, as for [LET](../instruments/let/choppers.md#acceptance-diagrams) |

They set the pulse that the choppers cut, not only the view: a piece that reaches beyond them is cut
off.

### Get the numbers

`acceptance_diagram` returns the vertices of the pieces with the figure, for the source and every chopper
by name. Those of `mc` are what reaches the sample:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/simple_dgs/simulate_the_choppers_with_tof.py:vertices"
```
<!-- fmt:on -->

```text
[[2.692 1.534]
 [1.7   1.57 ]
 [0.717 1.594]
 [0.718 1.594]
 [1.7   1.558]]
[[2.692 1.97 ]
 [1.7   2.006]
 [0.708 2.03 ]
 [1.7   1.994]]
[[2.683 2.406]
 [2.682 2.406]
 [1.7   2.442]
 [0.708 2.466]
 [1.7   2.43 ]]
```

There is one array for each piece, with a row for each vertex: the time it leaves the source, in ms, and
its wavelength, in Å. So the neutrons around `lambda0` on the sample have 1.970 to 2.030 Å, and leave
the source from 0.71 to 2.69 ms, as do the others. The first and the last piece have a fifth vertex, as
`bw` just cuts off a corner.

`acceptance_vertices` takes the same limits and gives the vertices alone, without drawing.

## The time-distance diagram

<!-- fmt:off -->
```python
from mcdgs.tof import time_distance_diagram

N_PULSES = 2  # pulses of the source
neutrons, seed = 1_000_000, 1  # neutrons per pulse
--8<-- "src/mcdgs/diagnostics/simple_dgs/simulate_the_choppers_with_tof.py:time_distance"
```
<!-- fmt:on -->

![The time-distance diagram of SimpleDGS at rrm = 4, two pulses: from each, three bundles of colored lines from the source to the detector](../instruments/simple_dgs/figures/simulate-the-choppers-with-tof/simple_dgs_time_distance.png)

Time runs across, in µs, and distance from the source up. The diagram shows two pulses of the source,
71.4 ms apart at 14 Hz; without `n_pulses`, it shows one.

- **Colored lines** are neutrons that reach the detector, colored by wavelength.
- **Gray lines** are neutrons that a chopper stops. Each ends at the chopper that stops it.
- **Black lines** are the choppers. Each gap in a line is a time when that chopper is open.
- **Thick gray lines** are the pulse of the source, the monitors and the detector.

`bw` lets a band through, once for each pulse. Each opening of `ps` lets through the neutrons around
one wavelength of it. Behind `ps` they spread out again, the short wavelengths ahead, and an opening of
`mc` cuts a narrower band out of them. Three bundles of each pulse reach the detector:
three incident energies.

The second pulse shows whether the pulses overlap. Here they do not: the last neutrons of the first
reach the detector at about 105 ms, the first ones of the second at 139 ms.

### Set what it shows

| Argument | Sets | Default |
| -------- | ---- | ------- |
| `n_pulses` | The number of pulses of the source | 1 |
| `visible_rays` | How many neutrons of each pulse that reach the detector are drawn, at most | 2000 |
| `blocked_rays` | The same for those that do not; 0 leaves out the gray lines | 5000 |
| `between` | Two components, to zoom in on the beamline between them | The whole instrument |

The end of the instrument, for example:

```python
time_distance_diagram(instrument, seed=1, between=("pre_sample_monitor", "detector"))
```

### Get the numbers of the neutrons

To count the neutrons, run the tof model yourself, here with one pulse:

<!-- fmt:off -->
```python
from mcdgs.tof import build_tof

--8<-- "src/mcdgs/diagnostics/simple_dgs/simulate_the_choppers_with_tof.py:run"
```
<!-- fmt:on -->

```text
Result:
  Source: 1 pulses, 1000000 neutrons per pulse.
  Choppers:
    bw: visible=621695, blocked=378305
    ps: visible=16956, blocked=604739
    mc: visible=6519, blocked=10437
  Detectors:
    pre_sample_monitor: visible=6519
    sample_monitor: visible=6519
    beamstop_monitor: visible=6519
    detector: visible=6519
```

`visible` neutrons pass, and `blocked` ones are stopped.
[What goes into the model](#what-goes-into-the-model) lists what tof takes from the instrument, and
[Read the neutrons](#read-the-neutrons) shows how to get their wavelengths and times.

## Change `rrm`

A higher `rrm` turns `ps` and `mc` faster; `bw` stays at 14 Hz. The diagrams show at once what that does. Here it is twice
the default, with `mc` at 112 Hz and `ps` at 168 Hz:

<!-- fmt:off -->
```python
HIGH_RRM = 8
--8<-- "src/mcdgs/diagnostics/simple_dgs/simulate_the_choppers_with_tof.py:high_rrm"
```
<!-- fmt:on -->

![The chopper acceptance diagram of SimpleDGS at rrm = 8, up to 10 ms: the same broad stripe of bw, with twice as many thin stripes of ps inside it, and a short piece of mc on seven of them](../instruments/simple_dgs/figures/simulate-the-choppers-with-tof/simple_dgs_acceptance_high_rrm.png)

There are now seven pieces, 0.22 Å apart, still all around 1.7 ms. The first and the last are at the
edges of the band, and `bw` cuts most of them. Each is narrower: that of `lambda0`
has 1.985 to 2.015 Å, against 1.970 to 2.030 Å at `rrm` = 4.

![The time-distance diagram of SimpleDGS at rrm = 8, two pulses: from each, seven bundles of colored lines from the source to the detector](../instruments/simple_dgs/figures/simulate-the-choppers-with-tof/simple_dgs_time_distance_high_rrm.png)

So each pulse gives five whole wavelengths instead of three, each sharper but with fewer neutrons.

## Which diagram to use

| | Acceptance diagram | Time-distance diagram |
| - | ------------------ | --------------------- |
| The pulse of the source | A rectangle: every time counts the same | Its real shape, with its tail |
| Result | Exact limits | Neutrons, with Monte Carlo noise |
| Best for | Which wavelengths pass, and which part of the pulse they come from | When the neutrons arrive, and which chopper stops the others |

## What goes into the model

`build_tof` takes only what tof understands, by the type of the component:

| Component | In tof |
| --------- | ------ |
| `ESS_butterfly`, or `Polygon_ESS_butterfly` | The source: tof's pulse for the beam port that `sector` and `beamline` name, from `Lmin` to `Lmax`, at 14 Hz. The number of pulses is not the source's: `build_tof` takes it as `n_pulses`, 1 by default. W7 gets the T-Rex pulse and W3 the C-SPEC one; a beam port mcdgs does not know yet gets tof's standard ESS pulse. `cold_frac` and the focusing are not used. |
| `Commodus_I3`, or `Polygon_Commodus_I3` | The source: the pulse of its McStas table, which tof does not have, from `E0` to `E1`, in meV, at the frequency of its ISIS target station, 10 Hz for LET. See [Source of LET](../instruments/let/source.md). |
| `NXdisk_chopper` | A chopper, with the same slit edges, frequency, direction and phase as in McStas. |
| `Monitor_nD` that histograms, a monitor | A detector named after it, which records the neutrons reaching it. T-Rex has five: `source_monitor`, at the entrance of guide 1; `beam_monitor`, after guide 4; `pre_sample_monitor`, before the sample; `sample_monitor`, at the sample position; and `beamstop_monitor`, after it. A curved one is its radius beyond its position, where its neutrons arrive. |
| `Monitor_nD` that lists pixels, the detector | One detector, `detector`, for all of them: the banana of T-Rex or of LET, or the twelve panels of CSPEC. It is as far beyond the sample, the component they are relative to, as they are: the radius of a curved one, the distance of the center of a flat one. They must all be as far from the sample, or `build_tof` raises. With no `Monitor_nD`, the model has no detector. |
| A sample that changes the energy: `Isotropic_Sqw`, such as the powder magnon; `Phonon_simple`, such as lead; or `Incoherent` with `deltaE` or `f_QE` | An inelastic sample named after it. Every neutron that reaches it loses an energy $\Delta E = E_i - E_f$ drawn uniformly over two bands, from $-w_\mathrm{max}$ to $-w_\mathrm{min}$, the neutron gaining energy, and from $w_\mathrm{min}$ to $w_\mathrm{max}$, losing it, as often. For `Isotropic_Sqw`, $w_\mathrm{min}$ and $w_\mathrm{max}$ are the lowest and the highest $\lvert w \rvert$ at which its S(q, w) file reaches the sample's `threshold`, below which McStas leaves S(q, w) out: 0 and 20.12 meV for the powder magnon of T-Rex at 2 Å, whose file holds the Bragg rings at 0 and a band of 5 to 20 meV, widened by its line. For `Phonon_simple`, they are the ends of its branch, `gap` and $\sqrt{\mathrm{gap}^2 + (4c/a)^2}$. For `Incoherent`, they are those of $E_\mathrm{trans} \pm \Delta E$, or 0 and $10\gamma$ for its quasielastic Lorentzian, which has no end; $\pm 10\gamma$ holds 94 % of it. It shows every arrival time the sample can give, not the intensities. A monitor before the sample in beam order but beyond it, such as `beamstop_monitor`, then records the beam after the sample, not before. |
| Anything else, such as `Guide_gravity`, `Slit`, `Single_crystal`, `PowderN` or an elastic `Incoherent` such as vanadium | Left out: tof takes the optics as letting everything through, and an elastic sample as not there. |

A component's distance is the straight line from the moderator to its position. For T-Rex this
is within 1 mm of the path along the curved guide: 0.3 µs of flight at 2 Å, about 1 % of the
shortest chopper opening. The tof source itself is 5 cm from the moderator, where tof sampled
its pulse, so that its neutrons do not fly those 5 cm twice.

The choppers open and close exactly as in McStas. The tests check this every 0.5 µs over two
pulses, for every T-Rex disk in the FF and RR modes, and check that a neutron reaches the sample in tof
exactly when the McStas disks would let it through. Two settings of `NXdisk_chopper` cannot be
carried over:

- A parked disk (`nu = 0`) raises an error: McStas holds it still at `park_angle`, while tof would
  take it as always open.
- The size of the openings, `jitter` and `abs_out` have no part in tof.

## Read the neutrons

Each detector of the tof run holds every neutron of the source, with a mask for those stopped on
the way. With `tof_run` at `rrm` = 4, from [above](#get-the-numbers-of-the-neutrons):

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/simple_dgs/simulate_the_choppers_with_tof.py:neutrons"
```
<!-- fmt:on -->

```text
1.534 to 2.466 Å
66.27 to 102.95 ms
```

The wavelengths are within the limits of the acceptance diagram. The coordinates also hold the
`birth_time` and the `speed` of each neutron.

## Compare settings

Building a model is cheap, so change the control parameters and build again:

```python
for rrm in (2, 4, 8):
    instrument.update_ctrl_params(rrm=rrm)
    print(rrm, build_tof(instrument, seed=1).run()["sample_monitor"])
```

With the same seed, all runs start from the same neutrons.

## Other instruments

Every instrument works the same way: put `TRex`, `CSPEC` or `LET` in place of `SimpleDGS`. Their
diagrams, with several sub-pulses:

| Instrument | Acceptance diagram | Time-distance diagram |
| ---------- | ------------------ | --------------------- |
| T-Rex | [Choppers](../instruments/trex/choppers.md#acceptance-diagram) | [Time-distance diagram](../instruments/trex/time-distance.md) |
| CSPEC | [Choppers](../instruments/cspec/choppers.md#acceptance-diagram) | [Time-distance diagram](../instruments/cspec/time-distance.md) |
| LET | [Choppers](../instruments/let/choppers.md#acceptance-diagrams) | [Time-distance diagram](../instruments/let/time-distance.md) |

## Making the figures

The figures are not made with the site: `pixi run docs-diagnostics simple_dgs` makes them again, with
those of the other pages about `SimpleDGS`. To make them alone, which needs no McStas, run:

```bash
pixi run python -m mcdgs.diagnostics.simple_dgs.simulate_the_choppers_with_tof
```
