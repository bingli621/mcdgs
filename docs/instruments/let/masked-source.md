# Masked source

The choppers of LET let through about 1 % of what the source emits over the widest band. A McStas
run with the plain source, `Commodus_I3`, spends the other 99 % of its rays on neutrons that a
chopper stops before the sample. The masked source, `Polygon_Commodus_I3`, emits only the
neutrons the choppers can let through.

[`mcdgs.diagnostics.let.masked_source`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/let/masked_source.py)
runs LET with each source, with the same number of rays, and compares what reaches the sample.
Both give the same intensity, and the masked source's error is six times smaller.

## The mask of LET

McStas has no masked `Commodus_I3`, so mcdgs has its own component, `Polygon_Commodus_I3`,
written after `Polygon_ESS_butterfly`. [Mask a source](../../how-to/mask-a-source.md) shows how
both work: the region of (inverse velocity, emission time) the disks pass, and, for
`Polygon_Commodus_I3`, how it draws from the table of the moderator inside that region, with
three factors in each ray's weight (see
[A source drawn from a table](../../how-to/mask-a-source.md#a-source-drawn-from-a-table-polygon_commodus_i3)).
It also covers what holds for any masked source: which components see the masked beam, and what
to watch out for.

For LET at its defaults (`ei` = 3.7 meV, `res` = `HF`, the widest band, 0.1 to 10 Å), the region
is 744 polygons, over the 1 s of emission of the table. The source draws from 23 of the 74
energy bins of the table, 39 % of its intensity, and $f_\text{region}$ is 0.1604 ± 0.0004: about
six energies per ray. The acceptance is 0.0106.

`masked_chopper_train` in `mcdgs.instruments.let.choppers` describes the seven disks to the
component: their frequencies and delays from the instrument parameters `nu_<name>` and
`delay_<name>`, their beam angles and slit edges, and their flight paths, as on
[Choppers](choppers.md). The disks of LET have no beam window: a disk passes a neutron by where it
crosses. The train gives each disk the angle the beam spans on it: 40 mm wide up to the
contaminant-removal chopper, and 30 mm at the resolution choppers, across the two channels of
the [double funnel](details.md#the-double-funnel). The source also allows each disk a flight path
up to `PATH_SPREAD_FRACTION` = 1e-4 longer than the guide axis, which also covers the jitter of
the disks.

`LET` masks its source with `source_masked=True`:

```python
from mcdgs.instruments.let.model import LET, CtrlParams

ctrl_params = CtrlParams(source_masked=True)
let = LET(ctrl_params=ctrl_params)
```

The source stays masked when `update_ctrl_params` changes `ei`, `de` or `res`, with the new slits of
the resolution choppers for a new `res`. With the masked source, `monitor1`, before the first
disk, sees only the neutrons the choppers will let through.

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
- **Dearer per ray.** The masked run takes 45 s and the plain one 9 s, compiling included,
  about 6 s each. Each masked ray draws six energies and goes all the way to the sample, where
  most plain rays stop at the first disk. The figure of merit, one over the relative error
  squared times the time, is 7.4 times higher with the masked source. With the time of compiling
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
