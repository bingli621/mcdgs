# Masked source

The choppers of CSPEC let through about 2 % of what the source emits. A McStas run with the plain
source, `ESS_butterfly`, spends the other 98 % of its rays on neutrons that a chopper stops long
before the sample. The masked source, `Polygon_ESS_butterfly`, emits only the neutrons the
choppers can let through, so none of its rays is spent on a neutron a chopper stops. The guides
still lose rays in space and divergence, as with the plain source.

[`mcdgs.diagnostics.cspec.masked_source`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/cspec/masked_source.py)
runs CSPEC with each source, with the same number of rays, and compares what reaches the sample.
Both give the same intensity, but the masked source's error is seven times smaller.

## The mask of CSPEC

[Mask a source](../../how-to/mask-a-source.md) shows how the masked source works, with T-Rex as
its example: before the run, the component computes which (1/v, t) pairs pass all the disks, a
union of convex polygons, and draws its rays inside that region only, each with its weight
multiplied by the acceptance, the share of the sampled plane the region covers. It also covers
what holds for any masked source: which components see the masked beam, and what to watch out
for.

For CSPEC at its defaults (`lambda0` = 3 Å, `nu_mc` = 224 Hz, `n` = 1), the region is 21
polygons in 15 bands of 1/v, over the band of `lambda0` and 8.571 ms of emission. Its acceptance
is 0.019: 1.9 % of the sampled plane can reach the sample.

`source` in `mcdgs.instruments.cspec.sources`, given the chopper train, describes the eight
disks to the component, from the same values as the disks themselves: their frequencies and delays from the instrument
parameters `nu_<name>` and `delay_<name>`, their beam angles and slit edges, their flight paths,
as on [Choppers](choppers.md), and the angle their beam window subtends on the disk, which widens
each opening a little in time. Each disk is also allowed a flight path up to
`PATH_SPREAD_FRACTION` = 1e-4 longer than the guide axis.

`CSPEC` masks its source with `source_masked=True`:

```python
from mcdgs.instruments.cspec.model import CSPEC, CSPECCtrlParams

ctrl_params = CSPECCtrlParams(source_masked=True)
cspec = CSPEC(ctrl_params=ctrl_params)
```

It does not take `nu_mc` 0, which parks the choppers: see
[Chopper timing](details.md#chopper-timing). With the masked source, the source monitor and the
beam monitor, before the choppers, see only the neutrons the choppers will let through.

## The setup

`main` runs the section of `CSPEC` up to its sample monitor twice, at the defaults, without a
sample: once with each source, with 1e8 rays and seed 1. Its sample monitor has the bins of the
masked source diagnostic of T-Rex, finer than those of CSPEC, to show the shape of each
sub-pulse:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/cspec/masked_source.py:instrument"
```
<!-- fmt:on -->

| Axis | Range | Bins | Bin width |
| ---- | ----- | ---- | --------- |
| Time | 83.9 to 162.3 ms | 7843 | 0.01 ms, a fifth of that of CSPEC |
| Wavelength | 2.074 to 3.928 Å | 927 | 0.002 Å, a tenth of that of CSPEC |

## The result

--8<-- "docs/instruments/cspec/figures/masked-source/cspec_masked_source.txt"

- **The same intensity.** Both sources give the sample 6.5e7 n/s. The masked source gives 0.16 %
  less, 0.14 times the error of the plain source.
- **A seventh of the error.** From the same 1e8 rays, the plain source has an error of 1.13 % and
  the masked source 0.15 %. The plain source would need about 5.5e9 rays to do as well.
- **About as dear per ray.** The masked run takes 28 s, the plain one 22 s, which varies from
  run to run. The figure of merit, one over the relative error squared times the time, is about
  43 times higher with the masked source. The gain is smaller than for T-Rex, about 150 times,
  as the choppers of CSPEC pass more of the sampled plane, 1.9 % against 0.7 %.

## The figures

### Spectrum and time profile

![The wavelength spectrum and the time profile at the sample monitor, of both sources](figures/masked-source/cspec_masked_source.png)

The wavelength spectrum, summed over time, and the time profile, summed over wavelength, of both
sources, with error bars. The same 15 sub-pulses arrive with both, 4.51 ms apart: the 4.46 ms
between two openings of the monochromatic choppers, and the flight of the 0.111 Å between two
sub-pulses over the 1.5 m from those choppers to the sample. In the spectrum each is about
0.04 Å across. The masked source draws each shape smoothly, while the plain source scatters
about it by up to a quarter of its height.

### On a log scale

![The same, on a log intensity axis](figures/masked-source/cspec_masked_source_log.png)

The same, on a log intensity axis six decades deep. With either source, nothing arrives between
the sub-pulses. The first and the last sub-pulses, at 2.22 and 3.78 Å, are much weaker than the
others, their highest bins 13 to 67 times lower. They are not on the
[acceptance diagram](choppers.md#acceptance-diagram), which shows 13 sub-pulses: it follows the
beam axis only, while the masked source widens each opening by the beam window of its disk, and
has 15 bands. Most likely, these two pass only through the side of a window.

### Every sub-pulse

![The time profile around each of the 15 sub-pulses, of both sources](figures/masked-source/cspec_masked_source_peaks.png)

The time profile around each sub-pulse, 0.1 ms on each side. `find_peaks` finds them in the
profile of the masked source: runs of bins above 1 % of the highest bin, a gap of more than
1 ms starting the next. Each sub-pulse is about 0.06 ms across, six or seven bins, but for the
two weakest, at the ends of the band, two and four bins. In every one, the masked source follows
the plain source within the error bars of the plain source, with its own too small to see.

## Making the figures

The figures need McStas, so they are not made with the site: `pixi run docs-diagnostics` makes
them again, with the other files of the CSPEC pages. To make them yourself, run:

```bash
pixi run python -m mcdgs.diagnostics.cspec.masked_source
```

At its defaults, `main` runs 1e8 rays with each source, with seed 1, and saves the figures and
the table to `mcdgs_workspace/CSPEC/results/cspec_masked_source/`, or to the folder given with
`--out`. The masked source also writes its region, `source.json` in its run folder: the
polygons, their area and the acceptance.
