# Guide transmission

[`mcdgs.diagnostics.cspec.guides_diagnostics`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/cspec/guides_diagnostics.py)
follows the beam of CSPEC through all its guides, from the source to the sample position. It
runs `CSPEC` in the white beam, 0.1 to 20 Å (`lambda0` `None`), with every chopper parked on its
first slit (`nu_mc` 0), so the beam is not chopped: what it loses on the way is what the guides
take out, and the little the parked disks block.

It uses McStasScript's two tools: its beam diagnostics, the beam at five points along the
instrument, and its diagram of the intensity before every component. From the rays of the
diagnostics it also draws the transmission of the guides by wavelength.
[Run McStasScript's diagnostics](../../how-to/run-mcstasscript-diagnostics.md) has the code and
explains both tools, with T-Rex; the code for CSPEC is the same but for its points. The guides
themselves are listed in [Technical details](details.md#guides).

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/cspec/guides_diagnostics.py:instrument"

--8<-- "src/mcdgs/diagnostics/cspec/guides_diagnostics.py:diagnostics"
```
<!-- fmt:on -->

## The beam along the guides

The points are after the source, before the first bandwidth chopper `bw1` (14.9 m), after
W03-06-13 at the end of the S-bender (54.4 m), after W03-10-01 at the end of the straight guide
(159.6 m) and before `sample_pos` (160.0 m). Each row is one point; the columns are the beam
profile, wavelength against time, and the spectra in time and in wavelength, in n/s per bin. At
1e6 neutrons and seed 1:

![The beam after the source, before the first bandwidth chopper, at the end of the S-bender and of the straight guide, and at the sample position](figures/guides/cspec_guides_diagnostics.png)

After the source, the beam leaves the two moderators side by side, within the pulse, about
3 ms long. The cold moderator, at x above 0, sends 90 % of the rays, so its side looks smoother.
The spectrum has two peaks, at about 1.1 and 2.5 Å, and a long tail to 20 Å. Further along, a
neutron arrives later the longer its wavelength, so wavelength against time is a band, thinner
at every point. Before the first bandwidth chopper, the beam fills the guide, 70 by 55 mm, and
has 4.1 times less intensity than after the source. From there on the thermal peak is gone, and
the spectrum peaks at 2.6 Å. At the end of the straight guide, the exit of the guide exchanger,
the beam fills it, 22.6 by 49 mm. It then flies free for 0.39 m, without loss, and spreads to a
spot up to 0.13 m wide and 0.07 m high at the sample position. 394250 of the 1e6 rays reach it.

## The intensity before each component

McStasScript's diagram lists the components in beam order, with the intensity just before each,
in n/s, and the number of rays, on a log scale. Each step of the line is what one component
loses. At 1e7 neutrons and seed 1:

??? abstract "The diagram of the intensity before each component"

    ![The components of CSPEC and the intensity before each](figures/guides/cspec_intensity.png)

The intensity falls from 9.5e11 n/s at the entrance of W03-01-011 to 7.9e10 n/s at the sample
position. Most of it is lost in the first 4 m; the parked choppers take little. At some
components the line drops and comes back further on: to 0 before `nose_vertical`,
`nose_horizontal` and the first four detector panels, and to about half before `arm_gap_bbg`,
`arm_gap_bwfa`, `guide_01_012` and `guide_06_012`. Those are how the diagram's monitor reads there,
not losses: a component after them has the beam back. The nose is not in the beam here, since
`focused` is False. `guide_01_012` and `guide_06_012` are the second halves of elements the model
splits in two, which start where the first halves end.

## Transmission of the guides

### Along the beam

The transmission of a section is the intensity at its exit over that at its entrance, read from
the diagram's run, at 1e7 neutrons. The sections follow the tables of
[Technical details](details.md#guides):

| Guides | From → to, m | In, n/s | Out, n/s | Transmission |
| ------ | ------------ | ------- | -------- | ------------ |
| W03-01-01 to 02-01, to the BBG | 1.9 → 5.9 | 9.540e11 | 2.523e11 | 0.264 |
| W03-03-01 to 05-10, with `bw1` and `bw2` | 5.9 → 27.9 | 2.523e11 | 1.938e11 | 0.768 |
| W03-06-011 to 06-13, end of the S-bender | 27.9 → 54.4 | 1.938e11 | 1.578e11 | 0.814 |
| W03-06-14 to 06-39, widening | 54.4 → 104.6 | 1.578e11 | 1.496e11 | 0.948 |
| `bw3`, W03-06-40 and 07-01, `ps1` and `ps2` | 104.6 → 105.8 | 1.496e11 | 1.487e11 | 0.994 |
| W03-08-01 to 09-01, narrowing | 105.8 → 158.5 | 1.487e11 | 9.781e10 | 0.658 |
| `rrm`, `mc1`, `mc2`, W03-09-02 | 158.5 → 158.8 | 9.781e10 | 8.983e10 | 0.918 |
| W03-10-01, the guide exchanger, to the sample | 158.8 → 160.0 | 8.983e10 | 7.852e10 | 0.874 |
| All | 1.9 → 160.0 | 9.540e11 | 7.852e10 | 0.082 |

From the [beam monitor](beam-monitor.md) after the BBG, the guides pass 0.311 of the beam to the
sample position. The losses are not spread evenly:

- **The first 4 m take most.** They pass a quarter of the beam: W03-01-01, which widens from
  45 × 43 mm to 61.7 × 51 mm, passes 0.40 of what enters it, W03-01-02 0.80 and W03-01-03 0.84.
  Most likely, the source sends more divergence into the guide than its m 3 to 4 carries.
- **The S-bender takes the short wavelengths.** From `bw1` to its end it passes 0.72 of the
  beam, and almost nothing below 1 Å (see [By wavelength](#by-wavelength)).
- **The widening guides after the S-bender lose little**, 5 % over 50 m.
- **The narrowing end takes 34 %**, most of it in its last 10 m, W03-08-22 to 09-01, which
  pass 0.72: the guide narrows from 114.66 × 73.89 mm to 27.44 × 49.84 mm, which raises the
  divergence of the beam.
- **The guide exchanger takes 12.6 %.** W03-10-01, of an assumed size (see
  [Technical details](details.md#straight-guides)), is as narrow as the exit of W03-09-02. Most
  likely the beam, which leaves the narrowing guide with a large divergence, reflects in it at
  large angles, where the mirrors of m 3.5 reflect less.
- **The parked choppers take about 4 % together**: about 0.1 % each for `bw1`, `bw2` and `bw3`,
  0.34 % for the pulse-shaping pair, and 3.4 % for `rrm`, `mc1` and `mc2`, whose slits are
  4.45° wide.

### By wavelength

The rays of the beam diagnostics give the transmission by wavelength, as the ratio of the
intensities at two points, in bins of 0.1 Å, at 1e6 neutrons. On the left are the sections
between the points, on the right the whole way to the sample position, on a log scale. A bin
that fewer than 20 rays reach has no value:

![The transmission by wavelength of the sections of guide, and from the source and from bw1 to the sample position](figures/guides/cspec_guides_transmission.png)

The end of the straight guide, after W03-10-01, is left out: the beam reaches the sample
position from there unchanged. In wider bands, from the same rays:

| From → to | 0.5–1 Å | 1–1.5 Å | 1.5–2 Å | 2–3 Å | 3–4 Å | 4–6 Å | 6–8 Å | 8–10 Å | 10–15 Å | 15–20 Å |
| --------- | ------- | ------- | ------- | ----- | ----- | ----- | ----- | ------ | ------- | ------- |
| Source → `bw1` | 0.008 | 0.023 | 0.093 | 0.289 | 0.417 | 0.501 | 0.541 | 0.554 | 0.561 | 0.565 |
| `bw1` → end of the S-bender | 0.000 | 0.212 | 0.512 | 0.637 | 0.732 | 0.817 | 0.893 | 0.922 | 0.932 | 0.934 |
| End of the S-bender → sample | 0.008 | 0.355 | 0.350 | 0.415 | 0.469 | 0.541 | 0.625 | 0.674 | 0.721 | 0.767 |
| `bw1` → sample | 0.000 | 0.075 | 0.179 | 0.264 | 0.343 | 0.442 | 0.558 | 0.621 | 0.672 | 0.717 |

Below 0.5 Å only 94 rays reach `bw1`, and none the end of the S-bender. The value from there to
the sample at 0.5 to 1 Å rests on 132 rays of very small weight. Here the source is the beam just
after it, all the source sends toward the guide system. The mean wavelength is 2.72 Å after the
source, 3.96 Å before `bw1`, 4.26 Å at the end of the S-bender and 4.65 Å at the sample position.

- **Every section passes the long wavelengths best.** A supermirror of a given m reflects up to
  an angle in proportion to the wavelength, so the guides carry the long wavelengths at much
  larger angles than the short ones.
- **Up to `bw1`, the thermal neutrons are lost**: under 3 % pass below 1.5 Å, against 55 % at 8
  to 10 Å, and hardly more beyond.
- **The S-bender takes what is left of them.** Its vertical curve of 1600 m leaves no line of
  sight through the 55 mm high guide, so a neutron must reflect off its walls to pass. The angle
  that needs, about $\sqrt{2 \times 55\ \text{mm} / 1600\ \text{m}} = 0.48°$, is the critical
  angle of m 3 at about 1.6 Å: below it the transmission falls, to 0.02 % at 0.5 to 1 Å.
- **After the S-bender, too, the long wavelengths pass best**, from 35 % at 1.5 to 2 Å to 67 %
  at 8 to 10 Å and 77 % at 15 to 20 Å.

Overall, from the source to the sample position, 8 % pass at 2 to 3 Å, 14 % at 3 to 4 Å,
34 % at 8 to 10 Å and 41 % at 15 to 20 Å, and almost nothing below 1.5 Å: the mean wavelength
rises from 2.72 Å to 4.65 Å.

## Making the figures

The figures need McStas, so they are not made with the site: `pixi run docs-diagnostics` makes
them again, with the other files of the CSPEC pages. To make them yourself, run:

```bash
pixi run python -m mcdgs.diagnostics.cspec.guides_diagnostics
```

It saves the three figures to `mcdgs_workspace/CSPEC/results/cspec_guides_diagnostics/`, or to the
folder given with `--out`. The transmissions of the tables are read from the run folders it
writes, `cspec_guides_diagnostics` and `cspec_guides_diagnostics_analysis` in the workspace.
