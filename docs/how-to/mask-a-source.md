# Mask a source

A chopper spectrometer throws away almost every neutron its source emits: at its defaults, the
six disks of T-Rex let through 0.7 % of what the source draws in time and wavelength. A McStas
run with the plain source, `ESS_butterfly`, spends the other 99.3 % of its rays on neutrons a
disk stops long before the sample. Masking the source makes it emit only the neutrons the
choppers can let through, so the same rays give a far smaller error.

This page shows how to mask a source, and what the masked source does inside, with T-Rex at
`lambda0` = 2 Å as the example. [Masked source](../instruments/trex/masked-source.md) compares
both sources at the sample, sub-pulse by sub-pulse.

!!! note "Credit"

    The masked source is
    [`Polygon_ESS_butterfly`](https://github.com/mcdotstar/mcstas-chopper-lib/blob/main/Polygon_ESS_butterfly.comp),
    written by Gregory Tucker (ESS), with the exact transmitted region of his
    [chopper-lib](https://github.com/mcdotstar/mcstas-chopper-lib). It ships with McStas as a
    contributed component. mcdgs only describes the chopper train to it; mcdgs's own
    `Polygon_Commodus_I3`, the same for the ISIS moderator of LET, is written after it.

## Mask the source of T-Rex

`TRex` takes the masked source with `source_masked=True`:

```python
from mcdgs.instruments.trex.model import Params, TRex
from mcdgs.mcstas import Simulation

trex = TRex(params=Params(lambda0=2.0), source_masked=True)
run = Simulation(trex).run(ncount=1e7, seed=1)
```

Nothing else changes: the source keeps every value of the plain one, its band, its focusing on
the entrance of guide 1, and gains the description of the six disks. It stays masked when
`update_params` changes `lambda0`, `rrm` or the mode, and when the instrument is saved and
loaded. It refuses `rrm` 0, which parks the choppers: there is nothing to mask with.

## Mask the source of another instrument

The masked source needs one entry per disk, as chopper-lib's `chopper_parameters` takes it:
`ChopperTrainParameters`. `chopper_train` makes them from the `NXdisk_chopper` components and
their flight paths from the moderator:

```python
from mcdgs.core.components import Polygon_ESS_butterfly
from mcdgs.core.components.masked_source import chopper_train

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

| Field | What it is | T-Rex |
| ----- | ---------- | ----- |
| `speed`, `delay` | The frequency and the delay of the disk, numbers or the names of instrument parameters | `nu_<name>`, `delay_<name>`, so they follow `lambda0`, `rrm` and the mode |
| `beam`, `edges` | Where the beam crosses the disk, and every slit edge, from its zero mark, in deg | As the disk |
| `path` | The flight path from the moderator to the disk, in m | 31.96 m for bw1 to 162.04 m for mc2 |
| `aperture` | The angle the beam window subtends about the spindle, in deg | 4.2° to 13.5° |

The builder declares the train in the instrument file, as a C array the component reads. The
disks themselves stay in the instrument: the mask decides which neutrons are emitted, and the
disks still cut them as before.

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
- **The guides.** A ray bouncing along a guide flies further than the straight line, by up to
  `path_spread_fraction` of $L$, 1e-4 for T-Rex.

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

`mcdgs.diagnostics.trex.mask_a_source` does the clipping again in Python, disk by disk, for these
figures. It gives the same 29 polygons as the region McStas writes, with the same area to
2.5e-7, the precision of the moderator depth McStas prints.

### Drawing from the region

The plain source draws $\lambda$ uniformly over its band, so $a = \lambda m_n / h$ uniformly
too, and $t$ uniformly over the emission window, independently. With `resample` = 1, the
default, `Polygon_ESS_butterfly` lets `ESS_butterfly` draw a ray, and if its $(a, t)$ falls
outside the region, draws it again uniformly inside the region: a polygon by its area, and a
point in it. It then gives the ray the brilliance of its new wavelength and emission time, as
`ESS_butterfly` would, and multiplies every ray's weight, redrawn or not, by the acceptance.

That leaves every result after the choppers unbiased. A uniform draw restricted to the region,
with the region's share of the rectangle as weight, has the same expectation inside the region
as the uniform draw over the rectangle; outside it, the disks would have stopped the ray anyway.
The acceptance is exact, from the areas of the polygons, and is one number for the whole run.

## What the rays look like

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
same seed, 1, at 1e6, 1e7 and 1e8 rays. The time is the wall time on two cores, compiling
included.

--8<-- "docs/instruments/trex/figures/mask-a-source/mask_a_source.txt"

![The intensity at the sample, its relative error and the share of the rays reaching the sample, against the number of rays](../instruments/trex/figures/mask-a-source/mask_a_source_statistics.png)

- **The same intensity.** The masked source gives 2.54e7 n/s at every number of rays. The plain
  source reaches it within its error bars, from below: with 44 rays at the sample from 1e6, it
  has not yet found the rare bright ones.
- **About 1/acceptance more rays at the sample.** 0.66 % of the masked source's rays reach the
  sample, against 0.0045 % of the plain one's: 148 times more at 1e8 rays, against
  1/acceptance = 145. The masked rays are still lost in the
  guides, in space and divergence, which the mask does not touch: masking cuts only time and
  wavelength.
- **A twelfth of the error.** Both errors fall as $1/\sqrt{\text{rays}}$ (dotted), and the masked
  one is 12.3 to 12.6 times smaller, about $\sqrt{145}$. The plain source would need about
  1.6e10 rays, 160 times as many, to match the masked one at 1e8.
- **114 times the figure of merit.** One over the relative error squared times the time is
  1.64e3 /s for the masked source at 1e8 rays and 14.4 /s for the plain one. A masked ray costs
  a little more, since more of them go all the way through the guides.

## Check a run

The masked source prints what it did at the start of a run, in `mcrun.log`:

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
`read_region` in `mcdgs.diagnostics.trex.mask_a_source` reads it.

## What to watch out for

- **The components before the choppers see the masked beam.** The source and beam monitors count
  only the neutrons the choppers will pass. For the beam up to the choppers, use the plain
  source.
- **The choppers must turn.** A parked disk has no windows to mask with: `TRex` refuses
  `source_masked=True` with `rrm` 0.
- **The train must match the disks.** The mask is drawn from the `choppers` given to the source,
  not from the disks in the instrument. A disk left out of the train only lets more through; a
  wrong phase or path in it would remove neutrons the disks pass, and bias the result.
  `chopper_train` takes both from the same components.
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
tests this directly. It runs T-Rex with a mask ten times wider, `path_spread_fraction` = 1e-3,
which contains the default one and keeps its statistics. Every neutron carries its emission
time, inverse speed and emission point, user variables the source sets, and a list monitor right
after mc2 records each one that passes. Those emitted outside the default mask are what it loses:
their share of the weight, per sub-pulse, is the bias. Each neutron's real flight path to mc2,
beyond the one the mask takes, checks the $\theta^2/2$ estimate, and must stay well below 1e-3
for the wide mask to be wide enough. A second run with the default mask compares the intensity
at the sample.

!!! warning "Not run yet"

    The test is written but has not been run at production statistics. Its figures and tables
    will go here once it has.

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
`mcdgs_workspace/results/trex_mask_a_source/`, or to the folder given with `--out`.
