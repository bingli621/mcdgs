# Masked source

The choppers of T-Rex let through about 1 % of what the source emits. A McStas run with the plain
source, `ESS_butterfly`, spends the other 99 % of its rays on neutrons that a chopper stops long
before the sample. The masked source, `Polygon_ESS_butterfly`, emits only the neutrons the
choppers can let through, so none of its rays is spent on a neutron a chopper stops. The guides
still lose rays in space and divergence: 0.66 % of its rays reach the sample, against 0.0046 % of
the plain source's, 1/acceptance more (see [Mask a source](../../how-to/mask-a-source.md#the-statistics)).

[`mcdgs.diagnostics.trex.masked_source`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/trex/masked_source.py)
runs T-Rex with each source, with the same number of rays, and compares what reaches the sample.
Both give the same intensity, but the masked source's error is ten times smaller.

## The mask of T-Rex

[Mask a source](../../how-to/mask-a-source.md) shows how the masked source works, with T-Rex at
these defaults as its example: what each disk lets through, the region, the rays, and the
statistics at several numbers of rays. It also covers what holds for any masked source: which
components see the masked beam, and what to watch out for.

For T-Rex at its defaults (`lambda0` = 2 Å, `rrm` = 18, mode `"FF"`), the region is 29 polygons,
42 after mc1 and 29 once mc2 has cut them (McStas 3.11.2, chopper-lib 4.4.2). Its acceptance is
0.0069: 0.7 % of the sampled plane, 1.095 to 2.905 Å and 0 to 8.571 ms of emission, can reach
the sample.

`source` in `mcdgs.instruments.trex.sources`, given the chopper train, describes the six disks
to the component, from the same values as the disks themselves:

| Field | Value |
| ----- | ----- |
| `speed`, `delay` | The instrument parameters `nu_<name>` and `delay_<name>`, so they follow `lambda0`, `rrm` and the mode |
| `beam`, `edges` | The beam angle and all the slit edges of the disk: the mode only changes the delay |
| `path` | The distance of the disk from the moderator along the beam, as on [Choppers](choppers.md): 31.96 m for bw1 to 162.04 m for mc2 |
| `aperture` | The angle the beam window subtends on the disk, 4.2° for the monochromatic choppers to 13.5° for the pulse-shaping ones |

The path through the guides may be longer than the guide axis, by up to `PATH_SPREAD_FRACTION` =
1e-4 of the path (FIXME, not in Table of Optics v3.2), which widens each window a little more for
slow neutrons. [Validating the mask](../../how-to/mask-a-source.md#validating-the-mask-against-bouncing-neutrons)
shows that it is enough at `lambda0` = 2 Å: no neutron passing mc2 flies more than 4.6e-5 of
the path beyond the guide axis, and none is lost. Other `lambda0` are not tested yet.

`TRex` masks its source with `source_masked=True`:

```python
from mcdgs.instruments.trex.model import CtrlParams, TRex

ctrl_params = CtrlParams(source_masked=True)
trex = TRex(ctrl_params=ctrl_params)
```

It does not take `rrm` 0, which parks the choppers: `TRex(ctrl_params=CtrlParams(rrm=0,
source_masked=True))` and `update_ctrl_params(rrm=0)` raise a `ValueError`. With the masked source,
the source monitor and the beam monitor, before the choppers, see only the neutrons the choppers
will let through.

## The setup

`main` runs `TRexToSampleMonitor` twice, T-Rex up to its sample monitor at the defaults, without
a sample: once with each source, with 1e8 rays and seed 1. Its sample
monitor has finer bins than that of T-Rex, to show the shape of each sub-pulse:

| Axis | Range | Bins | Bin width |
| ---- | ----- | ---- | --------- |
| Time | 45.3 to 123.8 ms | 7843 | 0.01 ms, a fifth of that of T-Rex |
| Wavelength | 1.095 to 2.905 Å | 905 | 0.002 Å, a tenth of that of T-Rex |

## The result

--8<-- "docs/instruments/trex/figures/masked-source/trex_masked_source.txt"

- **The same intensity.** Both sources give the sample 2.5e7 n/s. The plain source has the total
  of [Neutrons on sample](neutrons-on-sample.md#scale-and-transmission), 2.496e7 n/s, since it is
  the same run. The masked source gives 2.0 % more, 0.8 times the error of the plain source.
- **A twelfth of the error.** From the same 1e8 rays, the plain source has an error of 2.4 % and
  the masked source 0.19 %. The plain source would need about 1.6e10 rays to do as well.
- **No dearer per ray.** Both runs take about as long, 12 to 15 s here, which varies from run to
  run. The figure of merit, one over the relative error squared times the time, is about 140
  times higher with the masked source; with the time, it varies a little from run to run.

## The figures

### Spectrum and time profile

![The wavelength spectrum and the time profile at the sample monitor, of both sources](figures/masked-source/trex_masked_source.png)

The wavelength spectrum, summed over time, and the time profile, summed over wavelength, of both
sources, with error bars. The same 15 sub-pulses arrive with both, 4.01 ms apart. In the
spectrum each is about 0.04 Å across, with a flat top. The masked source draws that shape
smoothly, while the plain source scatters about it by up to half its height.

### On a log scale

![The same, on a log intensity axis](figures/masked-source/trex_masked_source_log.png)

The same, on a log intensity axis six decades deep. With either source, nothing arrives
[between the sub-pulses](neutrons-on-sample.md#between-the-sub-pulses). The masked source also
shows one more sub-pulse beyond each end of the band, at 1.21 and 2.79 Å, about two decades
below the others: the plain source has too few rays there to show them.

### Every sub-pulse

![The time profile around each of the 15 sub-pulses, of both sources](figures/masked-source/trex_masked_source_peaks.png)

The time profile around each sub-pulse, 0.1 ms on each side. `find_peaks` finds them in the
profile of the masked source: runs of bins above 1 % of the highest bin, a gap of more than
1 ms starting the next. Each sub-pulse is about 0.06 ms across, five to seven bins. In every
one, the masked source follows the plain source within its error bars, with error bars too small
to see.

## Making the figures

The figures need McStas, so they are not made with the site: `pixi run docs-diagnostics` makes
them again, with the other files of the T-Rex pages. To make them yourself, run:

```bash
pixi run python -m mcdgs.diagnostics.trex.masked_source
```

At its defaults, `main` runs 1e8 rays with each source, with seed 1, and saves the figures and
the table to `mcdgs_workspace/TRex/results/trex_masked_source/`, or to the folder given with `--out`. The masked source also writes its region, `source.json` in its run folder: the
polygons, their area and the acceptance.
