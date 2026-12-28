# Masked source

The choppers of LET let through less than 1 % of what the source emits over the widest band. A
McStas run with the plain source, `Commodus_I3`, spends more than 99 % of its rays on neutrons
that a chopper stops before the sample. The masked source, `Polygon_Commodus_I3`, emits only the
neutrons the choppers can let through.

[`mcdgs.diagnostics.let.masked_source`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/let/masked_source.py)
runs LET with each source, with the same number of rays, and compares what reaches the sample.
Both give the same intensity, and the masked source's error is seven times smaller.

## The mask of LET

McStas has no masked `Commodus_I3`, so mcdgs has its own component, `Polygon_Commodus_I3`,
written after `Polygon_ESS_butterfly`, the masked source of the ESS.
[Mask a source](../../how-to/mask-a-source.md) shows how that one works, with T-Rex as the
example: the region of (inverse velocity, emission time) the disks pass, which components see the
masked beam, and what to watch out for. All of it holds for LET too. What differs is how the
source draws from the region (see [Drawing from the table](#drawing-from-the-table)).

For LET at its defaults (`ei` = 3.7 meV, `res` = `HF`, the widest band, 0.1 to 10 Å), the region
is 186 polygons, over the 1 s of emission of the table. The source draws from 23 of the 74
energy bins of the table, 39 % of its intensity, and $f_\text{region}$ is 0.1479 ± 0.0004: about
seven energies per ray. The acceptance is 0.0079.

`masked_chopper_train` in `mcdgs.instruments.let.choppers` describes the seven disks to the
component: their frequencies and delays from the instrument parameters `nu_<name>` and
`delay_<name>`, their beam angles and slit edges, and their flight paths, as on
[Choppers](choppers.md). The disks of LET have no beam window: a disk passes a neutron by where it
crosses. The train gives each disk the angle the beam spans on it: 40 mm wide up to the
contaminant-removal chopper, and 20 mm at the resolution choppers, the width of the guide there
(see [Guides](details.md#guides)). The source also allows each disk a flight path
up to `PATH_SPREAD_FRACTION` = 1e-4 longer than the guide axis, which also covers the jitter of
the disks.

`LET` masks its source with `source_masked=True`:

```python
from mcdgs.instruments.let.model import LET, LETCtrlParams

ctrl_params = LETCtrlParams(source_masked=True)
let = LET(ctrl_params=ctrl_params)
```

The source stays masked when `update_ctrl_params` changes `ei`, `de` or `res`, with the new slit of
the resolution choppers for a new `res`. With the masked source, `monitor1`, before the first
disk, sees only the neutrons the choppers will let through.

### Drawing from the table

`Polygon_Commodus_I3` is in `mcdgs/mcstas/comps`. A build copies it next to the instrument, where
McStas finds it. It extends `Commodus_I3` as `Polygon_ESS_butterfly` extends `ESS_butterfly`, and
computes the same region before the run, with the inverse velocity along the beam, $a = 1/v_z$.

`Commodus_I3` does not draw $a$ and the emission time $t$ uniformly, but from the
table of the moderator: an energy bin by its intensity, an energy within the bin, and an emission
time from the time profile of the bin. So `Polygon_Commodus_I3` keeps the point and the direction `Commodus_I3`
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
window, so a masked ray costs more than a plain one.

## The setup

`main` runs the section of `LET` up to its sample monitor twice, at the defaults, without a
sample: once with each source, with 1e8 rays and seed 1.

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/let/masked_source.py:instrument"
```
<!-- fmt:on -->

Its sample monitor is that of LET. Its time bins are those of the masked source diagnostics of
T-Rex and CSPEC; finer wavelength bins, over the widest band, would make a map of 32 million
bins.

| Axis | Range | Bins | Bin width |
| ---- | ----- | ---- | --------- |
| Time | 0.63 to 66.40 ms | 6577 | 0.01 ms |
| Wavelength | 0.1 to 10 Å | 400 | 0.025 Å |

## The result

--8<-- "docs/instruments/let/figures/masked-source/let_masked_source.txt"

- **The same intensity.** Both sources give the sample 1.15e5 n/s. The masked source gives 0.5 %
  less, 0.6 times the error of the plain source. Against a plain run of 1e9 rays, it gives 0.07 %
  more, and every sub-pulse agrees within 1.6 %, 2.4 times the error or less.
- **A seventh of the error.** From the same 1e8 rays, the plain source has an error of 0.79 % and
  the masked source 0.11 %. The plain source would need about 5e9 rays to do as well.
- **Dearer per ray.** The masked run takes 21 s and the plain one 9 s, compiling included. Each
  masked ray draws about seven energies and goes all the way to the sample, where most plain rays
  stop at the first disk. The figure of merit, one over the relative error squared times the time,
  is about 22 times higher with the masked source.

## The figures

### Spectrum and time profile

![The wavelength spectrum and the time profile at the sample monitor, of both sources](figures/masked-source/let_masked_source.png)

The wavelength spectrum, summed over time, and the time profile, summed over wavelength, of both
sources, with error bars. The same six sub-pulses arrive with both, 10.64 ms and 1.68 Å apart,
one for each opening of the pulse-shaping choppers whose neutrons the other choppers let through
(see [Neutrons on sample](neutrons-on-sample.md)). The third, at 4.69 Å, is that of `ei`.

### On a log scale

![The same, on a log intensity axis](figures/masked-source/let_masked_source_log.png)

The same, on a log intensity axis six decades deep. With either source, nothing arrives between
the sub-pulses. The masked source draws the tails of each sub-pulse down to about 1e-5 of its
peak, a decade or more below where the plain source stops with 1e8 rays.

### Every sub-pulse

![The time profile around each of the six sub-pulses, of both sources](figures/masked-source/let_masked_source_peaks.png)

The time profile around each sub-pulse, 0.1 ms on each side. `find_peaks` finds them in the
profile of the masked source: runs of bins above 1 % of the highest bin, a gap of more than
1 ms starting the next. Each sub-pulse is about 0.08 ms across. In every one, the masked source
follows the plain source within its error bars, with error bars about seven times smaller.

## Making the figures

The figures need McStas, so they are not made with the site: `pixi run docs-diagnostics` makes
them again, with the other files of the LET pages. To make them yourself, run:

```bash
pixi run python -m mcdgs.diagnostics.let.masked_source
```

At its defaults, `main` runs 1e8 rays with each source, with seed 1, and saves the figures and
the table to `mcdgs_workspace/LET/results/let_masked_source/`, or to the folder given with `--out`.
The masked source also writes two files in its run folder: its region, `source.json`, the
polygons and their area, and `source_sampling.json`, the factors of its weights and the
acceptance.
