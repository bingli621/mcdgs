# Mask a source

A chopper spectrometer throws away almost every neutron its source emits: at their defaults, the
disks of T-Rex let through 0.7 % of what the source draws in time and wavelength, those of CSPEC
1.9 %, and those of LET 1.1 % of the intensity of its moderator's table. A McStas run with the plain source spends the other 98 to 99 % of
its rays on neutrons a disk stops long before the sample. Masking the source makes it emit only
the neutrons the choppers can let through, so the same rays give a far smaller error, with the
same intensity.

This page shows how to mask a source, how the masked source works, and what to watch out for,
with T-Rex at `lambda0` = 2 Å as the worked example. The Masked source page of each instrument
compares both sources at its sample, sub-pulse by sub-pulse:
[T-Rex](../instruments/trex/masked-source.md), [CSPEC](../instruments/cspec/masked-source.md)
and [LET](../instruments/let/masked-source.md).

!!! note "Credit"

    The masked source of the ESS is
    [`Polygon_ESS_butterfly`](https://github.com/mcdotstar/mcstas-chopper-lib/blob/main/Polygon_ESS_butterfly.comp),
    written by Gregory Tucker (ESS), with the exact transmitted region of his
    [chopper-lib](https://github.com/mcdotstar/mcstas-chopper-lib). It ships with McStas as a
    contributed component. mcdgs only describes the chopper train to it. mcdgs's own
    `Polygon_Commodus_I3`, for the ISIS moderator of LET, is written after it.

## Mask the source of an instrument

Each instrument always has the masked source, and the instrument parameter `source_masked`
switches its mask on (1) or off (0, the default). Off, every ray is that of the plain source.
The control parameter `source_masked` sets it:

```python
from mcdgs.instruments.trex.model import CtrlParams, TRex
from mcdgs.mcstas import Simulation

ctrl_params = CtrlParams(lambda0=2.0, source_masked=True)
trex = TRex(ctrl_params=ctrl_params)
run = Simulation(trex).run(ncount=1e7, seed=1)
```

Being an instrument parameter, it can also be switched for one run without building the
instrument again, as `source_masked=1` on the `mcrun` command line. McStas cannot hold the plain
and the masked source in one instrument, since both define the same functions, so the masked one
stands in for both.

| Instrument | Plain source | Masked source | The train follows | Refuses |
| ---------- | ------------ | ------------- | ----------------- | ------- |
| `TRex` | `ESS_butterfly` | `Polygon_ESS_butterfly` | `lambda0`, `rrm`, the mode | `rrm` 0 |
| `CSPEC` | `ESS_butterfly` | `Polygon_ESS_butterfly` | `lambda0`, `nu_mc`, `n` | `nu_mc` 0 |
| `LET` | `Commodus_I3` | `Polygon_Commodus_I3` | `ei`, `de`, `res` | |

Nothing else changes: the source keeps every value of the plain one, its band and its focusing, and
gains the description of the disks. It stays masked or not when `update_ctrl_params` changes the
parameters the train follows. Parked choppers have no windows to mask with: T-Rex and CSPEC, whose
choppers can be parked, refuse `source_masked` with them: their `CtrlParams` raise a `ValueError`,
when they are made and when `update_ctrl_params` parks the choppers or masks the source. Parked
choppers take the mask off.

## Mask the source of another instrument

The masked source needs one entry per disk, as chopper-lib's `chopper_parameters` takes it:
`ChopperTrainParameters`. `chopper_train` makes them from the `NXdisk_chopper` components and
their flight paths from the moderator:

```python
from mcdgs.core.components import Polygon_ESS_butterfly
from mcdgs.core.components.sources.chopper_train import chopper_train

train = chopper_train([(ps1, 107.95), (ps2, 108.05), (mc1, 162.03), (mc2, 162.04)])
source = Polygon_ESS_butterfly(
    name="source",
    Lmin=1.095,
    Lmax=2.905,
    choppers=train,
    path_spread_fraction=1e-4,
    # ... and every value of the ESS_butterfly it replaces
)
```

| Field | What it is |
| ----- | ---------- |
| `speed`, `delay` | The frequency and the delay of the disk: numbers, or the names of instrument parameters, so that the train follows them |
| `beam`, `edges` | Where the beam crosses the disk, and every slit edge, from its zero mark, in deg |
| `path` | The flight path from the moderator to the disk, along the guide axis, in m |
| `aperture` | The angle the beam window subtends about the spindle, in deg. A disk without a window takes the angle the beam spans on it |

The builder declares the train in the instrument file, as a C array the component reads. The
disks themselves stay in the instrument: the mask decides which neutrons are emitted, and the
disks still cut them as before. Take both from the same components, as `chopper_train` does: a
train that does not match the disks biases the result (see
[What to watch out for](#what-to-watch-out-for)).

## How the masked source works

### One disk

A neutron leaves the moderator at time $t$ with inverse velocity $a = 1/v$, and reaches a disk a
path $L$ away at $t + L a$. If an opening of the disk is on the beam from $t_\mathrm{open}$ to
$t_\mathrm{close}$, the neutron passes if

$$t_\mathrm{open} \le t + L a \le t_\mathrm{close},$$

a band between two parallel lines of slope $-L$ in the plane of $(a, t)$. A turning disk repeats
it every turn, $1/\lvert \nu \rvert$ later, so one disk passes a set of parallel bands.
chopper-lib widens each band in three ways:

- **The aperture.** The beam crosses the disk over a window, not at a point, so an opening is on
  some of the beam for `aperture` / (360 $\lvert\nu\rvert$) longer, half before and half after.
- **The depth of the moderator.** `ESS_butterfly` emits from surfaces up to 47 mm before the
  source's origin, from which `path` is measured, so the path is anything from $L$ to
  $L + 47$ mm (`emission_depth` = 1).
- **The guides.** A ray bouncing along a guide flies further than the guide axis, by up to
  `path_spread_fraction` of $L$: 1e-4 for T-Rex, CSPEC and LET. On LET this also covers the
  jitter of the disks.

The last two make the path a range, $[L_\mathrm{short}, L_\mathrm{long}]$, so the neutron passes
if some path in it gets it there while the disk is open: the band opens into a wedge,
$t + L_\mathrm{short}\, a \le t_\mathrm{close}$ and $t + L_\mathrm{long}\, a \ge t_\mathrm{open}$.
These are a support, not a distribution: they only ever let more through, and the ray tracing of
the disks decides what actually passes.

### The train

A train passes what every disk passes: the intersection of the disks' sets of bands. Each band
is convex, and intersection distributes over union, so what passes is a union of convex
polygons, one per choice of opening and turn of each disk. chopper-lib clips the source's
rectangle by each disk in turn, so nothing is binned and nothing is approximated.

On T-Rex at 2 Å:

![What each disk of T-Rex lets through, and the region after it](../instruments/trex/figures/mask-a-source/mask_a_source_disks.png)

Each panel is one disk, in beam order, over the rectangle the source draws from: 1.095 to
2.905 Å, the band of `lambda0`, and 0 to 8.571 ms, three times `ESS_SOURCE_DURATION`. In light
blue is what the disk passes alone; in red what the disks up to it pass together.

- **bw1 and bw2**, the bandwidth choppers at 14 Hz, open once per pulse: they cut off two
  corners, the fast neutrons emitted early and the slow ones emitted late, which would reach the
  sample outside its frame.
- **ps1 and ps2**, the pulse-shaping pair at 189 Hz, cut the band into 35, then 17 diagonal
  strips: the sub-pulses. Each is a short pulse, 4.01 ms apart at the sample.
- **mc1 and mc2**, the monochromatic pair at 252 Hz, open for 5.9 % of the time, and leave a thin
  sliver of each strip: 42 polygons, then 29.

### The region

![The region, and a zoom on one polygon with the window edges of every disk](../instruments/trex/figures/mask-a-source/mask_a_source_region.png)

--8<-- "docs/instruments/trex/figures/mask-a-source/mask_a_source_region.txt"

On the left, the 29 polygons over the sampled rectangle. They cover 0.688 % of it: the
**acceptance**. Most are the 15 sub-pulses, emitted from 0.5 to 2.9 ms, plus one beyond each
end of the band. The rest are slivers emitted late, at 4.6 to 5.9 ms and after 8.3 ms, in the
tail of the pulse: the geometry lets them through, but `ESS_butterfly` emits so little then that
they carry almost nothing. The region is geometry only; the brilliance is left to the source.

On the right, the polygon nearest 2 Å, against the time it would reach mc2 straight from the
source's origin. There the edges of mc1 and mc2, which close it in time, stand upright, and those
of ps1 and ps2, which close it in wavelength, slant: each edge of the polygon is the edge of a
window of one disk. The bandwidth choppers pass the whole of it.

`mcdgs.diagnostics.trex.source_region` does the clipping again in Python, disk by disk, for these
figures. It gives the same 29 polygons as the region McStas writes, with the same area to
2.5e-7, the precision of the moderator depth McStas prints.

### Drawing from the region

`ESS_butterfly` draws $\lambda$ uniformly over its band, so $a = \lambda m_n / h$ uniformly
too, and $t$ uniformly over the emission window, independently. With `resample` = 1, the
default, `Polygon_ESS_butterfly` lets `ESS_butterfly` draw a ray, and if its $(a, t)$ falls
outside the region, draws it again uniformly inside the region: a polygon by its area, and a
point in it. It then gives the ray the brilliance of its new wavelength and emission time, as
`ESS_butterfly` would, and multiplies every ray's weight, redrawn or not, by the acceptance.

That leaves every result after the choppers unbiased. A uniform draw restricted to the region,
with the region's share of the rectangle as weight, has the same expectation inside the region
as the uniform draw over the rectangle; outside it, the disks would have stopped the ray anyway.
The acceptance is exact, from the areas of the polygons, and is one number for the whole run.
Only the rays are spent differently.

### A source drawn from a table: `Polygon_Commodus_I3`

McStas has no masked `Commodus_I3`, the ISIS moderator, so mcdgs has its own component,
`Polygon_Commodus_I3`, in `mcdgs/mcstas/comps`. A build copies it next to the instrument, where
McStas finds it. It extends `Commodus_I3` as `Polygon_ESS_butterfly` extends `ESS_butterfly`, and
computes the same region before the run, with the inverse velocity along the beam, $1/v_z$.

`Commodus_I3` does not draw $a$ and $t$ uniformly, but from the table of the moderator: an
energy bin by its intensity, an energy within the bin, and an emission time from the time
profile of the bin. So `Polygon_Commodus_I3` keeps the point and the direction `Commodus_I3`
draws for a ray, and draws again, as `Commodus_I3` draws:

1. an energy bin, among the bins whose energies can reach the region, and an energy within it;
2. the emission times the region has at the ray's $1/v_z$: a few windows. If the bin has no
   intensity in them, the energy is drawn again;
3. an emission time from the time profile of the bin, inside the windows only.

Each ray's weight is that of `Commodus_I3` times three factors:

$$
f = f_\text{bins} \, f_\text{region} \, f_\text{windows},
$$

where $f_\text{bins}$ is the share of the intensity of the table in those bins,
$f_\text{windows}$ the share of the bin's intensity inside the windows, and $f_\text{region}$
the probability that an energy drawn has windows where its bin has intensity. The first two are
exact. $f_\text{region}$ depends on the energy within the bin, which `Commodus_I3` interpolates,
and on the direction, so the component estimates it before the run, from $10^6$ rays drawn the
same way. Its error is a systematic error of the intensity, which McStas prints.

The mean of $f$ over the rays is the share of the table's intensity the source emits, what the
choppers let through: the acceptance. Each ray may draw several energies before one lands in a
window, so a masked ray costs more than a plain one; on LET, about six energies per ray.

## What the rays look like

On T-Rex at 2 Å:

![The rays of both sources at the entrance of guide 1, the region in red](../instruments/trex/figures/mask-a-source/mask_a_source_rays.png)

Both sources at the source monitor, at the entrance of guide 1, 1.9 m from the moderator, from
1e7 rays each, on one log color scale. The region is moved to the monitor by each neutron's
flight time from both ends of the moderator's depth.

The plain source fills the whole rectangle, sheared by the flight: the bright first 3 ms of the
pulse and its fading tail. The masked source puts its rays only in the region. The intensity per
bin there is the same for both; the masked source has 145 times as many rays in it, each with
1/145 of the weight.

## The statistics

Both sources run `TRexToSampleMonitor`, T-Rex to its sample monitor without a sample, with the
same seed, 1, at 1e6, 1e7 and 1e8 rays. The time is the wall time on 18 cores, compiling
included.

--8<-- "docs/instruments/trex/figures/mask-a-source/mask_a_source.txt"

![The intensity at the sample, its relative error and the share of the rays reaching the sample, against the number of rays](../instruments/trex/figures/mask-a-source/mask_a_source_statistics.png)

- **The same intensity.** The masked source gives 2.49e7 to 2.55e7 n/s at every number of
  rays. The plain source reaches it within its error bars, from below: with 39 rays at the sample
  from 1e6, it has not yet found the rare bright ones.
- **About 1/acceptance more rays at the sample.** 0.66 % of the masked source's rays reach the
  sample, against 0.0046 % of the plain one's: 143 times more at 1e8 rays, against
  1/acceptance = 145. The masked rays are still lost in the guides, in space and divergence,
  which the mask does not touch: masking cuts only time and wavelength.
- **A twelfth of the error.** Both errors fall as $1/\sqrt{\text{rays}}$ (dotted), and the masked
  one is 12.6 to 12.9 times smaller, about $\sqrt{145}$. The plain source would need about
  1.6e10 rays, 160 times as many, to match the masked one at 1e8.
- **140 times the figure of merit.** One over the relative error squared times the time is
  1.92e4 /s for the masked source at 1e8 rays and 137 /s for the plain one. A masked ray costs
  a little more, since more of them go all the way through the guides.

The gain is largest where the choppers pass least. At their defaults, at 1e8 rays:

| Instrument | Acceptance | Error, plain over masked | Figure of merit, masked over plain |
| ---------- | ---------- | ------------------------ | ---------------------------------- |
| [T-Rex](../instruments/trex/masked-source.md) | 0.0069 | 12 | about 140 |
| [CSPEC](../instruments/cspec/masked-source.md) | 0.019 | 7 | about 44 |
| [LET](../instruments/let/masked-source.md) | 0.0106 | 6 | about 3 to 7 |

On LET the gain is smaller still: two thirds of the rays are lost in the guides before the first
disk, with either source, and each masked ray draws several energies.

## Check a run

`Polygon_ESS_butterfly` prints what it did at the start of a run, in `mcrun.log`:

```text
source: emitting from -0.0470161 m to 0 m along the beam, so each disc is reached over [path -0 m, path +0.0470161 m], plus the guide's spread
source: resampling into 29 polygon(s), 50 triangle(s); acceptance 0.00688148, so the ray weight carries that factor and the run keeps its whole ncount
```

and at its end the acceptance against the share of the rays `ESS_butterfly` first drew that
fell in the region, which should agree within its statistics:

```text
source: region acceptance 0.00688148; sampled 0.006876 over 1e+06 draws; 29 polygon(s), area 2.69803e-08 s^2/m
```

It also writes the region to `source.json` in the run folder: the sampled rectangle, the
acceptance, the inverse velocity bands and the vertices of every polygon, in s/m and s.
`read_region` in `mcdgs.diagnostics.trex.source_region` reads it. `Polygon_Commodus_I3` writes
`source.json` too, and `source_sampling.json`, the factors of its weights and the acceptance.

## What to watch out for

- **The components before the choppers see the masked beam.** Every component after the
  choppers sees the beam it would see with the plain source. Those before them do not: a monitor
  between the source and the first disk counts only the neutrons the choppers will let through.
  For the beam the guides carry to the choppers, use the plain source.
- **The choppers must turn.** A parked disk has no windows to mask with.
- **The train must match the disks.** The mask is drawn from the `choppers` given to the source,
  not from the disks in the instrument. A disk left out of the train only lets more through; a
  wrong phase or path in it would remove neutrons the disks pass, and bias the result.
  `chopper_train` takes both from the same components.
- **The support must be wide enough.** A neutron whose real flight path to a disk is longer than
  the mask allows passes the disk but is never emitted. See
  [Validating the mask against bouncing neutrons](#validating-the-mask-against-bouncing-neutrons).
- **Time focusing.** `Polygon_ESS_butterfly` refuses `resample` = 1 with time focusing,
  `use_region` = 0 or a `noise_fraction`; mcdgs then runs it with `resample` = 0, which absorbs
  the rays outside the region instead, and says so.

## Validating the mask against bouncing neutrons

The mask takes each disk to be reached over a flight path from `path`, along the guide axis, to
`path` plus the moderator's depth plus `path_spread_fraction` of `path`. A neutron bouncing along
the guides flies further than the axis, about $\theta^2/2$ per meter at an angle $\theta$ to it:
about 5e-5 at 2 Å in an m = 3 guide, but up to 1.5e-4 at 2.9 Å in m = 3.5. One that flies
further than the mask allows passes the disks but is never emitted, so the mask can only lose
intensity, never add it.

[`mcdgs.diagnostics.trex.mask_validation`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/trex/mask_validation.py)
tests this directly, on T-Rex. It runs a mask ten times wider, `path_spread_fraction` = 1e-3,
which contains the default one and keeps its statistics. Every neutron carries its emission
time, inverse speed and emission point, user variables the source sets, and a list monitor right
after mc2 records each one that passes. Those emitted outside the default mask are what it loses:
their share of the weight, per sub-pulse, is the bias. Each neutron's real flight path to mc2,
beyond the one the mask takes, checks the $\theta^2/2$ estimate, and must stay well below 1e-3
for the wide mask to be wide enough. A second run with the default mask compares the intensity
at the sample. The same test, with a list monitor after the last disk, applies to any instrument.

At `lambda0` = 2 Å, with 1e8 rays and seed 1 for each mask:

![The neutrons that pass mc2 from the wide mask, at emission, over the polygons of both masks](../instruments/trex/figures/mask-validation/mask_validation_neutrons.png)

--8<-- "docs/instruments/trex/figures/mask-validation/mask_validation_loss.txt"

![The flight path of each neutron to mc2 beyond the mask's, against its wavelength](../instruments/trex/figures/mask-validation/mask_validation_excess_path.png)

--8<-- "docs/instruments/trex/figures/mask-validation/mask_validation_totals.txt"

- **Nothing is lost.** All 345,271 neutrons that pass mc2 from the wide mask were emitted inside
  the default one, in each of the 17 sub-pulses from 1.2 to 2.8 Å. In the polygon nearest
  `lambda0` they fill the middle of the default mask, clear of its edges.
- **The flight path stays within the mask.** Beyond the path the mask takes, a neutron flies
  6.3e-6 of the path to mc2 at the median, 3.2e-5 at the 99.9th percentile and 4.6e-5 at most:
  under half of the default 1e-4, as the $\theta^2/2$ estimate of 5e-5 at 2 Å says. It grows
  slowly with the wavelength, to its largest at 2.5 to 2.6 Å.
- **The same intensity at the sample.** The default mask gives 0.9960 ± 0.0033 of the wide one,
  within its error bars of 1.

The test covers the frame of `lambda0` = 2 Å only. Other settings, up to the 2.9 Å of the
estimate's 1.5e-4, are not tested yet.

```bash
pixi run python -m mcdgs.diagnostics.trex.mask_validation
```

## Making the figures

The figures need McStas, so they are not made with the site: `pixi run docs-diagnostics trex`
makes them again, with the other files of the T-Rex pages. To make them alone, run:

```bash
pixi run python -m mcdgs.diagnostics.trex.mask_a_source
```

It runs both sources at 1e6, 1e7 and 1e8 rays with seed 1, checks the region it computes
against `source.json`, and saves the figures and the tables to
`mcdgs_workspace/TRex/results/trex_mask_a_source/`, or to the folder given with `--out`.
