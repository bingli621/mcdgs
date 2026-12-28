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
from mcdgs.instruments.simple_dgs.model import CtrlParams, SimpleDGS

ctrl_params = CtrlParams(lambda0=2.0, nu=56.0)
instrument = SimpleDGS(ctrl_params)
```

## The chopper acceptance diagram

<!-- fmt:off -->
```python
from mcdgs.tof import acceptance_diagram

--8<-- "src/mcdgs/diagnostics/simple_dgs/simulate_the_choppers_with_tof.py:acceptance"
```
<!-- fmt:on -->

![The chopper acceptance diagram of SimpleDGS at 56 Hz: a rectangle, three slanted stripes across it, and a thin piece along the middle one](../instruments/simple_dgs/figures/simulate-the-choppers-with-tof/simple_dgs_acceptance.png)

Each point is a neutron, by the time it leaves the source and its wavelength. Each chopper is drawn
over the ones before it, so the last color, that of `mc`, is what reaches the sample.

### How it is made

1. **The source is a rectangle**: from 0 to the pulse length of the source, 3.5 ms, over its
   wavelength band, 0.1 to 4.47 Å.
2. **Each opening of a chopper is a slanted stripe.** A neutron of wavelength $\lambda$ that leaves
   the source at $t$ reaches a chopper at the distance $L$ at $t + m_n L \lambda / h$. It passes if
   the chopper is open then, from $t_\mathrm{open}$ to $t_\mathrm{close}$:

    $$t_\mathrm{open} \le t + \frac{m_n L}{h} \lambda \le t_\mathrm{close}.$$

    So a neutron that leaves later must be faster, and the stripe falls to the right. The farther
    the chopper, the flatter and the narrower its stripes.

3. **What passes all the choppers is where their stripes overlap.** The stripes of `ps` and `mc` have
   different slopes, so they cross, and only a short piece is left.

`acceptance_diagram` does this with the chopper cascade of
[scippneutron](https://scipp.github.io/scippneutron/). It cuts the rectangle at each chopper in
turn, then moves what is left back to the source. The method is that of J.R.D. Copley, [An
acceptance diagram analysis of the contaminant pulse removal problem with direct geometry neutron
chopper spectrometers](https://doi.org/10.1016/S0168-9002(03)01731-5).

### Read it

`ps` opens three times for neutrons of this band, so there are three stripes, 1.86 Å apart. `mc`
keeps a piece of the middle one, and nothing of the others. To see that piece, draw a narrower band:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/simple_dgs/simulate_the_choppers_with_tof.py:acceptance_zoom"
```
<!-- fmt:on -->

![The chopper acceptance diagram of SimpleDGS at 56 Hz, from 1.7 to 2.3 Å: the piece that mc keeps is a parallelogram in the stripe of ps](../instruments/simple_dgs/figures/simulate-the-choppers-with-tof/simple_dgs_acceptance_zoom.png)

The center of the piece is at 1.7 ms and 2 Å: `t0_offset` and `lambda0`, to which the choppers are
phased. If it is not there, a delay is wrong. `chopper_cascade` gives the same polygons as numbers:

<!-- fmt:off -->
```python
from mcdgs.tof import chopper_cascade

--8<-- "src/mcdgs/diagnostics/simple_dgs/simulate_the_choppers_with_tof.py:cascade"
```
<!-- fmt:on -->

```text
source: 0.00 to 3.50 ms, 0.100 to 4.470 Å
ps: 0.00 to 2.34 ms, 0.100 to 0.344 Å
ps: -0.00 to 3.50 ms, 1.787 to 2.203 Å
ps: 0.00 to 3.50 ms, 3.646 to 4.062 Å
mc: 0.46 to 2.94 ms, 1.897 to 2.103 Å
```

So the neutrons on the sample have 1.897 to 2.103 Å, and leave the source from 0.46 to 2.94 ms.

An ISIS moderator has no pulse length: give the end of the rectangle, `time_max`, in s, as for
[LET](../instruments/let/choppers.md#acceptance-diagrams).

## The time-distance diagram

<!-- fmt:off -->
```python
from mcdgs.tof import time_distance_diagram

N_PULSES = 2  # pulses of the source
neutrons, seed = 1_000_000, 1  # neutrons per pulse
--8<-- "src/mcdgs/diagnostics/simple_dgs/simulate_the_choppers_with_tof.py:time_distance"
```
<!-- fmt:on -->

![The time-distance diagram of SimpleDGS at 56 Hz, two pulses: from each, one bundle of colored lines from the source to the detector](../instruments/simple_dgs/figures/simulate-the-choppers-with-tof/simple_dgs_time_distance.png)

Time runs across, in µs, and distance from the source up. The diagram shows two pulses of the source,
71.4 ms apart at 14 Hz; without `n_pulses`, it shows one.

- **Colored lines** are neutrons that reach the detector, colored by wavelength.
- **Gray lines** are neutrons that a chopper stops. Each ends at the chopper that stops it.
- **Black lines** are the choppers. Each gap in a line is a time when that chopper is open.
- **Thick gray lines** are the pulse of the source, the monitors and the detector.

### How it is made

1. **Build the tof model** from the instrument, with [`build_tof`](../reference/tof.md):
   the source, the choppers, the monitors and the detector, each at its distance
   ([What goes into the model](#what-goes-into-the-model)).
2. **Run it.** tof draws neutrons from the pulse of the source, each with a time $t$ and a wavelength
   $\lambda$. A chopper stops those that reach it while it is closed.
3. **Draw each neutron as a straight line**, from the source at $t$, with its speed
   $h / (m_n \lambda)$ as the slope. So long wavelengths lean further to the right.

`time_distance_diagram` does all three. To have the results as well, take the steps yourself, here with
one pulse:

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
    ps: visible=31387, blocked=968613
    mc: visible=3900, blocked=27487
  Detectors:
    pre_sample_monitor: visible=3900
    sample_monitor: visible=3900
    beamstop_monitor: visible=3900
    detector: visible=3900
```

`visible` neutrons pass, and `blocked` ones are stopped. `tof_run.plot()` then draws the diagram, with
the settings of tof.

### Read it

`ps` cuts a short pulse out of the long one. Behind it the neutrons spread out again, the short
wavelengths ahead, and `mc` cuts one wavelength out of them. One bundle of each pulse reaches the
detector: one incident energy.

The second pulse shows whether the pulses overlap. Here they do not: the neutrons of the first arrive
at the detector at 33 to 34 ms, long before the second pulse leaves the source.

The diagram draws only some of the neutrons of each pulse, at most 2000 that
reach the detector and 5000 that do not.
`visible_rays` and `blocked_rays` change that; `blocked_rays=0` leaves out the gray lines. To zoom in
on the end of the instrument, name two components:

```python
time_distance_diagram(instrument, seed=1, between=("pre_sample_monitor", "detector"))
```

## Find the other wavelengths

The choppers open again every turn, so at a higher frequency the pair can pass other
wavelengths too. The diagrams show it at once. Here both choppers turn at 168 Hz:

<!-- fmt:off -->
```python
FAST_NU = 168.0  # Hz
--8<-- "src/mcdgs/diagnostics/simple_dgs/simulate_the_choppers_with_tof.py:fast"
```
<!-- fmt:on -->

![The chopper acceptance diagram of SimpleDGS at 168 Hz: eight stripes, with a short piece left on every other one, all at the same time](../instruments/simple_dgs/figures/simulate-the-choppers-with-tof/simple_dgs_acceptance_fast.png)

`ps` now has eight stripes, and `mc` keeps a piece of four. Their centers are
$h / (m_n\, \nu\, \Delta L)$ = 1.239 Å apart, with $\Delta L$ = 19 m between the choppers:

| Wavelength | Leaves the source |
| ---------- | ----------------- |
| 0.726 to 0.795 Å | 1.29 to 2.11 ms |
| 1.966 to 2.034 Å, `lambda0` | 1.29 to 2.11 ms |
| 3.205 to 3.274 Å | 1.29 to 2.11 ms |
| 4.444 to 4.470 Å, cut by the end of the band | 1.74 to 2.11 ms |

![The time-distance diagram of SimpleDGS at 168 Hz, two pulses: from each, four bundles of colored lines from the source to the detector](../instruments/simple_dgs/figures/simulate-the-choppers-with-tof/simple_dgs_time_distance_fast.png)

Four bundles of each pulse reach the detector, each of another incident energy. The line at `lambda0`
is narrower than at 56 Hz, which is what the higher frequency is for. T-Rex and CSPEC measure with
[several incident energies](determine-the-incident-energy.md#several-sub-pulses) in each pulse on
purpose. For one alone, `SimpleDGS` would need another chopper.

### Why they leave the source together

All the wavelengths leave the source around `t0_offset`, because `mc` is 3/2 times as far from it as
`ps`: 57 m and 38 m. Neutrons that leave together and reach `mc` some time apart reach `ps` 38/57 = 2/3
of that time apart. So those that pass `mc` three turns apart pass `ps` two turns apart, and find both
open.

- **At another ratio**, the other wavelengths would leave earlier or later than `lambda0`, some from
  the weak ends of the pulse.
- **Two of three openings of `mc` pass nothing here**, since both choppers open equally often. To use
  them all, `ps` must open 3/2 times as often as `mc`, as on
  [T-Rex](../instruments/trex/choppers.md#frequencies).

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
the way. With `tof_run` at 56 Hz, from [above](#the-time-distance-diagram):

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/simple_dgs/simulate_the_choppers_with_tof.py:neutrons"
```
<!-- fmt:on -->

```text
1.897 to 2.101 Å
31.71 to 32.36 ms
```

The wavelengths are within the limits of the acceptance diagram. The coordinates also hold the
`birth_time` and the `speed` of each neutron.

## Compare settings

Building a model is cheap, so change the control parameters and build again:

```python
for nu in (56.0, 112.0, 168.0):
    instrument.update_ctrl_params(nu=nu)
    print(nu, build_tof(instrument, seed=1).run()["sample_monitor"])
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
