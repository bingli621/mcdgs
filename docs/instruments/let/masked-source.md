# Masked source

The choppers of LET let through about 1 % of what the source emits over the widest band. A McStas
run with the plain source, `Commodus_I3`, spends the other 99 % of its rays on neutrons that a
chopper stops before the sample. The masked source, `Polygon_Commodus_I3`, emits only the
neutrons the choppers can let through.

[`mcdgs.diagnostics.let.masked_source`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/let/masked_source.py)
runs LET with each source, with the same number of rays, and compares what reaches the sample.
Both give the same intensity, and the masked source's error is six times smaller.

## How the masked source works

McStas has no masked `Commodus_I3`, so mcdgs has its own component, `Polygon_Commodus_I3`, in
`mcdgs/mcstas/comps`. A build copies it next to the instrument, where McStas finds it. It extends
`Commodus_I3` as `Polygon_ESS_butterfly` extends `ESS_butterfly`, and computes the same region
before the run: the pairs of inverse velocity along the beam, $1/v_z$, and emission time $t$
that pass all the disks, a union of convex polygons (see
[How the masked source works](../trex/masked-source.md#how-the-masked-source-works) for T-Rex).

The ESS source draws $1/v$ and $t$ uniformly, so `Polygon_ESS_butterfly` can draw them inside
the region directly. `Commodus_I3` draws them from the table of the moderator, which is not
uniform: an energy bin by its intensity, an energy within the bin, and an emission time from
the time profile of the bin. `Polygon_Commodus_I3` keeps the point and the direction
`Commodus_I3` draws for a ray, and draws again, as `Commodus_I3` draws:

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
choppers let through: the acceptance in the table below. For LET at its defaults (`ei` =
3.7 meV, `res` = `HF`, the widest band, 0.1 to 10 Å), the region is 744 polygons, over the 1 s of
emission of the table. The source draws from 23 of the 74 energy bins of the table, 39 % of its
intensity, and $f_\text{region}$ is 0.1604 ± 0.0004: about six energies per ray. The acceptance
is 0.0106.

`masked_chopper_train` in `mcdgs.instruments.let.choppers` describes the seven disks to the
component: their frequencies and delays from the instrument parameters `nu_<name>` and
`delay_<name>`, their beam angles and slit edges, and their flight paths, as on
[Choppers](choppers.md). The disks of LET have no beam window: a disk passes a neutron by where it
crosses. The train gives each disk the angle the beam spans on it: 40 mm wide up to the
contaminant-removal chopper, and 30 mm at the resolution choppers, across the two channels of
the [double funnel](details.md#the-double-funnel). The source also allows each disk a flight path
up to $10^{-4}$ longer than the straight line, as for T-Rex, which also covers the jitter of the
disks.

### Using it

`LET` takes the masked source with `source_masked=True`:

```python
from mcdgs.instruments.let.model import LET

let = LET(source_masked=True)
```

The source stays masked when `update_params` changes `ei`, `de` or `res`, with the new slits of
the resolution choppers for a new `res`, and when the instrument is saved to a parameters file
and loaded again.

Every component after the choppers sees the beam it would see with the plain source. The
components before them do not: `monitor1`, before the first disk, sees only the neutrons the
choppers will let through. For the beam the guides carry to the choppers, use the plain source.

## The setup

`main` runs `LETToSampleMonitor` twice, LET up to its sample monitor at the defaults, without a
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

- **The same intensity.** Both sources give the sample 6.4e4 n/s. The masked source gives 1.2 %
  less, 1.1 times the error of the plain source. Against a plain run of 1e9 rays, it gives 0.26 %
  more, and every sub-pulse agrees within 1.2 %, 1.9 times the error or less.
- **A sixth of the error.** From the same 1e8 rays, the plain source has an error of 1.07 % and
  the masked source 0.17 %. The plain source would need about 4e9 rays to do as well.
- **Dearer per ray.** The masked run takes 41 s and the plain one 7 s, compiling included,
  about 5 s each. Each masked ray draws six energies and goes all the way to the sample, where
  most plain rays stop at the first disk. The figure of merit, one over the relative error
  squared times the time, is 6.5 times higher with the masked source. With the time of compiling
  left out, it is about 3 times. The gain is smaller than for T-Rex and CSPEC: two thirds of the
  rays are lost in the guides before the first disk, with either source.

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
1 ms starting the next. Each sub-pulse is about 0.05 ms across. In every one, the masked source
follows the plain source within its error bars, with error bars about six times smaller.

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
