# Focusing nose comparison

The guide exchanger, the last element of the CSPEC guide before the sample, holds one of two ends:
the unfocused guide W03-10-01, or the focusing nose, which focuses the beam toward the sample. The
control parameter `focused` chooses between them. CSPEC_nl-specs_1.E.xlsx leaves the guide
exchanger to be defined, so neither end is from the sheet (FIXME).

The nose is two nested mirror optics, McStas `FlatEllipse_finite_mirror` (C. Herb et al.,
Nucl. Instrum. Meth. A 1040, 2022). Each is a stack of mirrors, each mirror curved along
the beam into an ellipse with the same two focal points as the others. One optic focuses in y, the
other in x.

This page describes the nose and draws it and the unfocused guide, then
[compares it with the unfocused guide](#the-comparison), at the sample position, on a powder
and on vanadium.

In short, the nose spreads the beam out to about ±2° both ways, and squeezes it into a spot about
6 mm wide and 14 mm high. On the central 1 × 1 cm it gives 2.6 times the flux of the unfocused
guide. With the slit and the 10 mm powder, the Bragg lines are about 2 times stronger, with the
same position and width. On vanadium, the elastic line is 1.7 to 2.1 times stronger, and 4 to 11 %
wider: the nose trades a little energy resolution for intensity.

At [longer wavelengths](#longer-wavelengths), 5, 8 and 10 Å, the nose gains less, but no longer
widens the elastic line. Through the slit, the central 1 × 1 cm gains about 1.5 times. The
elastic line of vanadium is 1.7 times stronger at 5 Å, 1.55 times at 8 Å and 1.5 times at 10 Å.
It is 1 to 8 % wider at 5 Å, and as wide as with the unfocused guide at 8 and 10 Å, within the
errors.

## The focusing nose

Both ends start at `arm_guide_exchanger`, 31 mm after the exit of W03-09-02, at 158.86 m along the
beam, and 1.144 m before `sample_pos`. Each acts only when its `WHEN` condition holds:

| Component | `WHEN` | What it is |
| --------- | ------ | ---------- |
| `arm_guide_exchanger` | always | The start of the guide exchanger, along the trajectory. |
| `guide_10_01` | `focused==0` | The unfocused guide W03-10-01, straight, 750 mm long, 22.6 mm wide and 49 mm high, m = 3.5. |
| `nose_vertical` | `focused==1` | The first optic, rotated 90° about z, so it focuses in y. |
| `nose_horizontal` | `focused==1` | The second optic, 10 mm after the first, which focuses in x. |

The nose is 751 mm long. Each optic has 4 mirrors on each side of the axis. The focal points are
along the beam from the start of the nose:

| | `nose_vertical` | `nose_horizontal` |
| --- | --- | --- |
| Focuses in | y | x |
| Mirrors from the start of the nose | 0 to 0.45 m | 0.46 to 0.751 m |
| First focal point (`LStart`, also `sourceDist`) | −4.0 m | 0.01 m |
| Second focal point (`LEnd`) | 1.1 m, 44 mm before `sample_pos` | 1.01 m, 134 mm before `sample_pos` |
| Outermost mirror from the axis at the start (`r_0`) | 25.5 mm | 11.2 mm |
| Mirrors on each side (`nummirror`) | 4 | 4 |

In `FlatEllipse_finite_mirror`, each focal point is given from the start of the optic: `LStart`
is −4.0 m for the first and −0.45 m for the second, `LEnd` 1.1 m and 0.55 m. The mirrors of both
optics are the same: m = 3.5 on both sides of each mirror (`mf`, `mb`), which both reflect
(`doubleReflections` = 1), with $R_0$ = 0.99, $Q_c$ = 0.021 Å$^{-1}$, $\alpha$ = 6.07 Å and
$W$ = 0.003 Å$^{-1}$. Each mirror is 0.3 mm thick (`mirror_width`) and 0.1 m wide across its
focusing plane (`mirror_sidelength`).

`focused` is a control parameter of `CSPEC`, False by default, and reaches McStas as the
instrument parameter `focused`, 1 or 0. Both ends are in the instrument file, so a run chooses one
without building the instrument again, such as `sim.run(..., focused=1)`.

## Seen from the side and from above

The instrument of these drawings is `CSPEC` with one end of the guide exchanger. mcdisplay draws
every component, whatever its `WHEN`, so the other end is taken out, and so are the detector
panels, which would cover the end of the guide:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/cspec/focusing_nose.py:instrument"
```
<!-- fmt:on -->

![The focusing nose of CSPEC, from the side and from above](figures/focusing-nose/cspec_focusing_nose.png)

Both views run from 158.6 to 160.0 m in z, from the end of W03-09-02 to the sample, and are
stretched across the beam, by the same 55 mm both ways: y from −0.45 to −0.395 m from the side,
x from 0.3175 to 0.3725 m from above. The beam axis is at y = −0.4224 m, and turns from
x = 0.343 to 0.347 m.

- From the side (projection `zy`), the green block on the left is the end of W03-09-02. The dark
  blue lines are the 8 mirrors of `nose_vertical`, from 158.86 to 159.31 m: 4 on each side of
  the axis, which lean toward it, toward their focal point behind the nose. The magenta block is
  `nose_horizontal` seen from the side: its mirrors are 0.1 m high, wider than the view. The
  yellow lines mark `arm_guide_exchanger`, and the cyan line at 160.0 m is `sample_pos`.
- From above (projection `zx`), the blue block is `nose_vertical` seen from above, its mirrors
  0.1 m wide. The magenta lines are the 8 mirrors of `nose_horizontal`, from 159.32 to 159.61 m,
  4 on each side of the axis. The outer ones curve: this part of their ellipse holds its widest
  point, halfway between the two focal points.

![The unfocused guide W03-10-01 of CSPEC, from the side and from above](figures/focusing-nose/cspec_unfocused_guide.png)

The unfocused guide is drawn the same way, in the same views, with the nose taken out in its
place. The blue block is `guide_10_01`, from 158.86 to 159.61 m, in front of the green end of
W03-09-02: 49 mm high from the side, from −0.447 to −0.398 m, and 22.6 mm wide from above,
straight along the axis as it turns. The guide is no narrower at its exit, so the beam leaves it
as wide as it came in. The yellow lines mark `arm_guide_exchanger`, and the magenta line at
160.0 m is `sample_pos`.

The drawings need McStas, so they are not made with the site:
[`mcdgs.diagnostics.cspec.focusing_nose`](../../reference/diagnostics.md) draws them with
McStasScript's `show_instrument` (mcdisplay), and `pixi run docs-diagnostics` runs it. They show
the instrument as of that run.

## The comparison

`CSPECNoseComparison`, in
[`mcdgs.diagnostics.cspec.nose_comparison`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/cspec/nose_comparison.py),
compares the unfocused guide and the focusing nose:

- the beam at the sample position: its divergence and its wavelength spectrum on 1 × 1 cm,
  where it crosses the sample position in x and y, and all four for each sub-pulse;
- the [Al2O3 powder](powder-diffraction.md), with a 10 × 10 mm slit at the end of the guide and a
  powder of the same size: its intensity in |Q| for each sub-pulse;
- a vanadium cylinder of the same size in its place, with the slit: the elastic line of each
  sub-pulse, at E = 0, whose width is the
  [energy resolution](elastic-resolution-incoherent-short.md);
- at `lambda0` = 5, 8 and 10 Å as well, the beam at the sample position, without and with the
  slit, and the elastic line, to see whether the nose still gains at long wavelengths without
  widening the line.

## The setup of the comparison

`CSPECNoseComparison` is `CSPEC` with the powder of [Diffraction (powder)](powder-diffraction.md), at
the default control parameters, with the [masked source](masked-source.md). Before the powder,
at `sample_pos`, it has seven monitors that leave the neutrons unchanged:

| Monitor | Size | Bins |
| ------- | ---- | ---- |
| `sample_divergence_monitor` | 1 × 1 cm | horizontal and vertical divergence, ±3°, 0.05° |
| `sample_lambda_monitor` | 1 × 1 cm | wavelength, over the band of `lambda0`, 0.02 Å |
| `sample_xy_monitor` | 80 × 80 mm | x and y, 1 mm |
| `sample_x_lambda_monitor` | 80 × 80 mm | x, 1 mm, and wavelength, 0.02 Å |
| `sample_y_lambda_monitor` | 80 × 80 mm | y, 1 mm, and wavelength, 0.02 Å |
| `sample_hdiv_lambda_monitor` | 1 × 1 cm | horizontal divergence, ±3°, 0.05°, and wavelength, 0.02 Å |
| `sample_vdiv_lambda_monitor` | 1 × 1 cm | vertical divergence, ±3°, 0.05°, and wavelength, 0.02 Å |

The last four map x, y and the divergence against the wavelength, so that each sub-pulse can be
summed on its own.

With `slit`, it also has `guide_exit_slit`, a 10 × 10 mm `Slit` 0.751 m after
`arm_guide_exchanger`: past the exit of the unfocused guide, 0.75 m long, and at the exit of the
nose. The slit is 0.393 m before `sample_pos`. Its powder is a cylinder as wide and as high as
the slit, 10 mm across and 10 mm high; without the slit, it is 20 mm across, as in
[Diffraction (powder)](powder-diffraction.md).

With `vanadium`, the sample is the vanadium of `vanadium` in place of the powder, as wide and as
high, scattering once (`order=1`) into the window of the detector panels, as on
[Elastic resolution (short wavelength)](elastic-resolution-incoherent-short.md#the-setup).

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/cspec/nose_comparison.py:instrument"
```
<!-- fmt:on -->

In `CSPEC`, `sample_pos` hangs off `arm_iscs`, at the start of the guide. A run that starts at
`arm_guide_exchanger` cannot see it, so here `sample_pos` hangs off `arm_guide_exchanger`,
1.144 m after it, at the same place and turned the same way.

## The runs

Everything before the guide exchanger is the same for both ends, so `simulate` cuts the beam at
`arm_guide_exchanger` once: 1e9 rays from the masked source, in 3.6 minutes on 18 cores, of
which 8,412,531 neutrons reach the arm. From that beam, each end runs to the detector panels
three times: without the slit, with the slit and the powder, and with the slit and the
vanadium, `focused` = 0 or 1, in 11 to 14 seconds each. The sub-pulses are those of `mc_monitor`,
before the guide exchanger, the same for all six runs.

| Run | `focused` | Slit | Gives |
| --- | --------- | ---- | ----- |
| unfocused guide | 0 | none | divergence, wavelength, x and y, each sub-pulse |
| focusing nose | 1 | none | divergence, wavelength, x and y, each sub-pulse |
| unfocused guide, slit | 0 | 10 × 10 mm | powder, gain, x and y, each sub-pulse |
| focusing nose, slit | 1 | 10 × 10 mm | powder, gain, x and y, each sub-pulse |
| unfocused guide, vanadium | 0 | 10 × 10 mm | elastic line |
| focusing nose, vanadium | 1 | 10 × 10 mm | elastic line |

## The divergence

![The horizontal and the vertical divergence at the sample position, on 1 × 1 cm, of both ends](figures/nose-comparison/cspec_nose_comparison_divergence.png)

`plot_divergence` draws the divergence on the central 1 × 1 cm, each way summed over the other,
in n/s per bin of 0.05°. The legend gives the total and the root mean square of the divergence:
the profiles are spiky, so a width at half maximum would be set by a single bin.

| | Horizontal, rms | Vertical, rms | Reach |
| - | --------------- | ------------- | ----- |
| Unfocused guide | 0.56° | 0.36° | ±1.2° horizontally, ±0.9° vertically |
| Focusing nose | 0.67° | 0.83° | ±1.9° both ways |

- **The unfocused guide** passes the divergence of the guide in front, sharply cut where the
  m = 3.5 coating stops reflecting, and spiky, in the pattern of its reflections.
- **The nose** fills the divergence out to about ±2° both ways, more than twice as far
  vertically, with smooth wings: its mirrors turn the beam toward the sample from wider angles.

## The wavelength spectrum

![The wavelength spectrum on 1 × 1 cm of both ends, and the gain of the nose for each sub-pulse](figures/nose-comparison/cspec_nose_comparison_wavelength.png)

`plot_wavelength` draws the spectrum on the central 1 × 1 cm, in n/s per bin of 0.02 Å: the 14
sub-pulses of `lambda0` = 3 Å. `window_gain` sums the spectrum of each end over the window of
each sub-pulse, halfway to the one before and the one after, and divides one by the other.

| | Unfocused guide | Focusing nose | Gain |
| - | --------------- | ------------- | ---- |
| Flux on 1 × 1 cm | 5.98e6 n/s | 1.54e7 n/s | 2.58 |

The gain is 2.54 to 2.72 from sub-pulse 0 to 12, and 2.95 ± 0.09 in sub-pulse 13, the tail of
the pulse.

## The beam at the sample position

![The beam at the sample position in x and y, of both ends, with their profiles](figures/nose-comparison/cspec_nose_comparison_xy.png)

`plot_xy` draws where the neutrons cross the sample position, in n/s per bin of 1 × 1 mm, on one
color scale, with the 1 × 1 cm of the other monitors drawn in white, and below, the profile
along x and along y of both, with their full width at half maximum.

| | Total | FWHM in x | FWHM in y |
| - | ----- | --------- | --------- |
| Unfocused guide | 6.52e7 n/s | 19.2 mm | 48.1 mm |
| Focusing nose | 7.49e7 n/s | 6.4 mm | 14.1 mm |

The nose takes 15 % more neutrons to the sample position, but puts them in a spot: that is why
the 1 × 1 cm gains 2.6 times. Around the spot is a faint cross along x and along y, which
reaches the edge of the map, ±40 mm, in x, so the total of the nose may be a little low. These
are likely the neutrons that only one of the two optics turned toward the sample, focused one way
only.

## The beam with the slit

![The beam at the sample position in x and y, of both ends, with the 10 × 10 mm slit at the end of the guide](figures/nose-comparison/cspec_nose_comparison_xy_slit.png)

The slit cuts the cross away. The beam still spreads on its way from the slit to the sample,
0.393 m, so at the sample position it is about 20 mm across, wider than the powder:

| With the slit | Total | FWHM in x | FWHM in y |
| ------------- | ----- | --------- | --------- |
| Unfocused guide | 5.71e6 n/s | 13.7 mm | 9.9 mm |
| Focusing nose | 8.85e6 n/s | 6.3 mm | 10.5 mm |

Through the slit, the nose takes 1.55 times the neutrons of the unfocused guide to the sample
position, and 1.83 times on the central 1 × 1 cm: 5.75e6 n/s against 3.14e6 n/s.

## The beam of each sub-pulse

![The profiles in x and y and the divergence each way at the sample position, of each sub-pulse, of both ends](figures/nose-comparison/cspec_nose_comparison_subpulses.png)

`plot_subpulses` draws the beam at the sample position one sub-pulse to a row: its profile in x
and in y on the 80 × 80 mm, and its horizontal and vertical divergence on the central 1 × 1 cm,
in n/s per bin. `subpulse_profiles` sums the maps of each over the wavelength window of the
sub-pulse, as `window_gain` does. Each panel goes from 0 to just above its highest bin.

The beam has the same shape in every sub-pulse, from 2.33 to 3.67 Å, and only its intensity
changes, as the spectrum does: neither end sorts the neutrons by wavelength across the sample.
The spot of the nose, with its cross out to ±40 mm in x, and its divergence out to about ±2°,
are there in each. Sub-pulse 13, the tail of the pulse, has about 30 times fewer neutrons, and is
the noisiest.

![The same, with the 10 × 10 mm slit at the end of the guide](figures/nose-comparison/cspec_nose_comparison_subpulses_slit.png)

With the slit, the same holds: in every sub-pulse the nose gives a narrower and higher peak in
x, a higher one in y, and a wider divergence each way.

## The powder

The powder of the runs with the slit is reduced as in
[Diffraction (powder)](powder-diffraction.md#the-reduction): per neutron of each sub-pulse at
`mc_monitor`. `mc_monitor` is before the guide exchanger, the same for both ends, so the
patterns of the two compare as they are.

![The intensity in |Q| of each of the 14 sub-pulses, with the slit, of both ends, on a linear scale](figures/nose-comparison/cspec_nose_comparison_q.png)

`plot_patterns` draws both ends on a panel for each sub-pulse, each bin as a point with its
error. On the linear scale, each panel goes from 0 to just above its highest bin. The nose
makes every line about twice as high, in the same place and with the same width: the extra
divergence it brings does not widen the lines at this resolution.

![The intensity in |Q| of each of the 14 sub-pulses, with the slit, of both ends, on a log scale](figures/nose-comparison/cspec_nose_comparison_q_log.png)

On the log scale, the panels share their intensity axis. The incoherent scattering between the
lines, about 1e-6 1/sr with the unfocused guide, rises by the same factor as the lines, so the
ratio of the lines to it does not change. Sub-pulse 13, the tail of the pulse, is the noisiest
in both.

## The gain

![The gain of the nose for each sub-pulse, in the powder and on 1 × 1 cm, with the slit](figures/nose-comparison/cspec_nose_comparison_gain.png)

`powder_gain` integrates the pattern of each sub-pulse past the direct beam, |Q| > 0.2 Å⁻¹, and
divides that of the nose by that of the unfocused guide. `plot_gains` draws it beside the gain
on the central 1 × 1 cm of the runs with the slit:

| Sub-pulse | λi | Gain on 1 × 1 cm | Gain in the powder |
| --------- | -- | ---------------- | ------------------ |
| 0 | 2.331 Å | 2.01 ± 0.03 | 2.22 ± 0.03 |
| 3 | 2.666 Å | 1.89 ± 0.02 | 2.09 ± 0.02 |
| 6 | 3.000 Å | 1.84 ± 0.02 | 2.01 ± 0.02 |
| 9 | 3.334 Å | 1.74 ± 0.02 | 1.92 ± 0.02 |
| 12 | 3.669 Å | 1.74 ± 0.02 | 1.94 ± 0.02 |
| 13 | 3.780 Å | 1.80 ± 0.08 | 1.69 ± 0.08 |

- **The powder gains about 2 times**, a little more at short wavelengths: 2.2 in sub-pulse 0,
  1.9 in sub-pulse 11.
- **It gains more than the 1 × 1 cm**, by about 10 %: the powder is a cylinder, 10 mm across,
  which also catches the beam just outside the central 1 × 1 cm, where the spot of the nose is
  still bright.
- Without the slit, with the powder 20 mm across, the powder gained 1.8 to 2.1 as well, as the
  wide cross of the nose then reached it too.

## The elastic line

The vanadium runs are reduced as on
[Elastic resolution (short wavelength)](elastic-resolution-incoherent-short.md#the-reduction):
`energy_spectra` sums the neutrons of each sub-pulse into the energy transfer E = Ei − Ef, in bins
of 0.05 meV, per neutron at `mc_monitor`, per steradian and per meV, and `fit_elastic_lines` fits
a Gaussian to the line of each against Ef.

![The elastic line of each of the 14 sub-pulses from vanadium, of both ends, with their Gaussian fits](figures/nose-comparison/cspec_nose_comparison_vanadium.png)

`plot_elastic_lines` draws both ends on a panel for each sub-pulse, each bin as a point with its
error and the Gaussian as a dashed line, within 4 times the wider FWHM of the two on either side
of 0. The nose makes every line taller, and a little wider.

![The FWHM of the elastic line of both ends against Ei, as a fraction of Ei, and the gain of the nose in its intensity](figures/nose-comparison/cspec_nose_comparison_resolution.png)

`plot_resolution` draws the FWHM of both ends against Ei, the FWHM as a fraction of Ei, and the
gain of the nose: the ratio of the intensity of the two lines, each summed over E.

| Sub-pulse | Ei | FWHM, unfocused | FWHM, nose | Wider by | Gain |
| --------- | -- | --------------- | ---------- | -------- | ---- |
| 0 | 15.05 meV | 0.557 ± 0.010 meV | 0.616 ± 0.008 meV | 11 % | 2.13 |
| 3 | 11.51 meV | 0.387 ± 0.005 meV | 0.412 ± 0.004 meV | 6 % | 2.01 |
| 6 | 9.09 meV | 0.279 ± 0.004 meV | 0.299 ± 0.003 meV | 7 % | 1.96 |
| 9 | 7.36 meV | 0.206 ± 0.003 meV | 0.215 ± 0.002 meV | 4 % | 1.86 |
| 12 | 6.08 meV | 0.151 ± 0.003 meV | 0.159 ± 0.002 meV | 5 % | 1.85 |
| 13 | 5.73 meV | 0.104 ± 0.004 meV | 0.110 ± 0.003 meV | 6 % | 1.73 |

- **The line is centered at E = 0** with both ends, within 0.04 meV, so the nose does not shift
  the incident energy.
- **It is 4 to 11 % wider with the nose**, the most at the highest Ei. Likely, the wider
  divergence of the nose spreads the flight paths to the sample and the angles at which the
  neutrons cross it, which spreads their times of flight.
- **It is 1.7 to 2.1 times stronger**, more at high Ei, about as the powder gains. Most of the gain
  in intensity is kept: per unit of FWHM, the nose still gains 1.6 to 2.0 times.

The fits of each sub-pulse, as `lines_table` lists them:

??? note "Unfocused guide W03-10-01"

    --8<-- "docs/instruments/cspec/figures/nose-comparison/cspec_nose_comparison_lines_unfocused.txt"

??? note "Focusing nose"

    --8<-- "docs/instruments/cspec/figures/nose-comparison/cspec_nose_comparison_lines_focused.txt"

## Longer wavelengths

Everything above is at `lambda0` = 3 Å, the default. `simulate(lambda0=...)` runs the same cut
and the same six runs at 5, 8 and 10 Å, `LONG_LAMBDA0S`: the choppers are phased to each, at
their default frequencies, and the source simulates its band. Each takes about 4.8 minutes, the
cut at `arm_guide_exchanger` from 1e9 rays included. Their folders and figures carry the
wavelength in their names, such as `cspec_nose_comparison_8A`. `analyze_wavelengths` draws, at
each, the beam at the sample position without and with the slit, and the elastic lines of the
vanadium, then compares the gains at all four wavelengths.

The elastic line narrows as Ei falls, from about 0.06 meV at 5 Å to 0.008 meV at 10 Å, so
`ELASTIC_BINNING` bins each wavelength more finely in E, and fits its Gaussian only near E = 0,
as on [Elastic resolution (long wavelength)](elastic-resolution-incoherent-long.md):

| `lambda0` | Bins in E | Fitted within | Sub-pulses |
| --------- | --------- | ------------- | ---------- |
| 3 Å | 0.05 meV | every bin | 14 |
| 5 Å | 0.01 meV | ±1.2 meV | 14 |
| 8 Å | 0.001 meV | ±0.5 meV | 14 |
| 10 Å | 0.0005 meV | ±0.3 meV | 15 |

### The gain at every wavelength

![The gain of the nose on 1 × 1 cm with the slit, in the intensity of the elastic line, and the ratio of the widths of the elastic lines, of each sub-pulse at 3, 5, 8 and 10 Å](figures/nose-comparison/cspec_nose_comparison_wavelengths.png)

`plot_wavelength_scan` draws, for each sub-pulse at its λi, a color for each `lambda0`: the gain
on the central 1 × 1 cm with the slit, the gain in the intensity of the elastic line, and the
FWHM of the line with the nose over that with the unfocused guide. Sub-pulse 0 of each, at the
edge of the openings of the choppers, has few neutrons and the largest errors, and is left out
of the ranges below, as is sub-pulse 14 at 10 Å from the widths.

| `lambda0` | Gain on 1 × 1 cm, slit | Gain in the elastic line | FWHM, nose / unfocused |
| --------- | ---------------------- | ------------------------ | ---------------------- |
| 3 Å | 1.70 to 2.01 | 1.73 to 2.13 | 1.04 to 1.11 |
| 5 Å | 1.52 to 1.62 | 1.62 to 1.73 | 1.01 to 1.08 |
| 8 Å | 1.48 to 1.56 | 1.52 to 1.57 | 0.99 to 1.04 |
| 10 Å | 1.46 to 1.62 | 1.44 to 1.53, then down to 1.06 | 0.96 to 1.03 |

- **The flux gain falls from 3 to 5 Å, then holds**: about 1.5 on the central 1 × 1 cm, at 5, 8
  and 10 Å alike.
- **The elastic line gains about as much as the 1 × 1 cm**: a little more at 3 and 5 Å, as the
  powder does, and the same at 8 and 10 Å. The vanadium is 10 mm across and 10 mm high, so it
  takes the center of the beam, not the whole beam, which gains little or nothing at long
  wavelengths (below).
- **The line is no wider with the nose** at 8 and 10 Å, within the errors of the fits, about
  2 %, and 1 to 8 % wider at 5 Å, against 4 to 11 % at 3 Å. The widening is largest where Ei is
  highest.
- At 10 Å, the gain in the elastic line falls in the last four sub-pulses, from 1.35 at
  10.45 Å to 1.06 ± 0.08 at 10.78 Å, while the gain on 1 × 1 cm does not: the line of the
  unfocused guide grows stronger there, that of the nose less. Why is not yet understood (FIXME).

### The beam at the sample position

![The beam at the sample position in x and y, of both ends, at 5 Å](figures/nose-comparison/cspec_nose_comparison_5A_xy.png)

![The same at 8 Å](figures/nose-comparison/cspec_nose_comparison_8A_xy.png)

![The same at 10 Å](figures/nose-comparison/cspec_nose_comparison_10A_xy.png)

Without the slit, as at 3 Å, the nose puts the beam in a spot about 8 mm wide and 16 mm high.
The beam of the unfocused guide is wider in x than at 3 Å, 26 to 30 mm against 19 mm, likely
as its walls reflect neutrons of longer wavelength at larger angles:

| Without the slit | Total | On 1 × 1 cm | FWHM in x | FWHM in y |
| ---------------- | ----- | ----------- | --------- | --------- |
| 5 Å, unfocused guide | 3.32e7 n/s | 2.75e6 n/s | 26.1 mm | 48.1 mm |
| 5 Å, focusing nose | 3.46e7 n/s | 6.95e6 n/s | 7.7 mm | 16.1 mm |
| 8 Å, unfocused guide | 8.22e6 n/s | 5.95e5 n/s | 28.9 mm | 48.1 mm |
| 8 Å, focusing nose | 7.51e6 n/s | 1.34e6 n/s | 7.8 mm | 16.3 mm |
| 10 Å, unfocused guide | 3.69e6 n/s | 2.51e5 n/s | 29.6 mm | 48.2 mm |
| 10 Å, focusing nose | 3.19e6 n/s | 5.57e5 n/s | 7.8 mm | 16.4 mm |

On the central 1 × 1 cm the nose gains 2.5 times at 5 Å and 2.2 times at 8 and 10 Å. It takes
4 % more neutrons to the sample position than the unfocused guide at 5 Å, and 9 and 14 % fewer
at 8 and 10 Å.

![The beam at the sample position in x and y, of both ends, with the 10 × 10 mm slit, at 5 Å](figures/nose-comparison/cspec_nose_comparison_5A_xy_slit.png)

![The same at 8 Å](figures/nose-comparison/cspec_nose_comparison_8A_xy_slit.png)

![The same at 10 Å](figures/nose-comparison/cspec_nose_comparison_10A_xy_slit.png)

| With the slit | Total | On 1 × 1 cm | FWHM in x | FWHM in y |
| ------------- | ----- | ----------- | --------- | --------- |
| 5 Å, unfocused guide | 3.24e6 n/s | 1.24e6 n/s | 15.4 mm | 10.3 mm |
| 5 Å, focusing nose | 3.83e6 n/s | 1.94e6 n/s | 6.4 mm | 12.8 mm |
| 8 Å, unfocused guide | 8.10e5 n/s | 2.39e5 n/s | 25.0 mm | 10.6 mm |
| 8 Å, focusing nose | 8.10e5 n/s | 3.58e5 n/s | 6.5 mm | 13.4 mm |
| 10 Å, unfocused guide | 3.62e5 n/s | 9.87e4 n/s | 26.4 mm | 10.6 mm |
| 10 Å, focusing nose | 3.41e5 n/s | 1.47e5 n/s | 6.5 mm | 13.4 mm |

Through the slit, the nose still narrows the beam in x to about 6.5 mm, but makes it a little
higher in y than the unfocused guide. At 8 and 10 Å it takes as many neutrons, or fewer, to the
sample position: it only gathers them toward the center, so the 1 × 1 cm gains 1.5 times.

### The elastic line

![The elastic line of each of the 14 sub-pulses at 5 Å from vanadium, of both ends, with their Gaussian fits](figures/nose-comparison/cspec_nose_comparison_5A_vanadium.png)

![The FWHM of the elastic line of both ends against Ei at 5 Å, as a fraction of Ei, and the gain of the nose in its intensity](figures/nose-comparison/cspec_nose_comparison_5A_resolution.png)

![The elastic line of each of the 14 sub-pulses at 8 Å](figures/nose-comparison/cspec_nose_comparison_8A_vanadium.png)

![The FWHM and the gain at 8 Å](figures/nose-comparison/cspec_nose_comparison_8A_resolution.png)

![The elastic line of each of the 15 sub-pulses at 10 Å](figures/nose-comparison/cspec_nose_comparison_10A_vanadium.png)

![The FWHM and the gain at 10 Å](figures/nose-comparison/cspec_nose_comparison_10A_resolution.png)

As at 3 Å, `plot_elastic_lines` draws both ends on a panel for each sub-pulse, and
`plot_resolution` the FWHM, the FWHM as a fraction of Ei, and the gain, against Ei. The line is
centered at E = 0 with both ends. At the middle sub-pulse of each:

| `lambda0` | Ei | FWHM, unfocused | FWHM, nose | Wider by | Gain |
| --------- | -- | --------------- | ---------- | -------- | ---- |
| 5 Å | 3.27 meV | 0.0620 ± 0.0008 meV | 0.0647 ± 0.0006 meV | 4 % | 1.67 |
| 8 Å | 1.28 meV | 0.0153 ± 0.0002 meV | 0.0158 ± 0.0002 meV | 3 % | 1.56 |
| 10 Å | 0.818 meV | 0.0084 ± 0.0002 meV | 0.0084 ± 0.0001 meV | 0 % | 1.50 |

The FWHM is about 2 % of Ei at 5 Å, 1.2 % at 8 Å and 1.0 % at 10 Å, with either end.

The fits of each sub-pulse, as `lines_table` lists them:

??? note "5 Å, unfocused guide W03-10-01"

    --8<-- "docs/instruments/cspec/figures/nose-comparison/cspec_nose_comparison_5A_lines_unfocused.txt"

??? note "5 Å, focusing nose"

    --8<-- "docs/instruments/cspec/figures/nose-comparison/cspec_nose_comparison_5A_lines_focused.txt"

??? note "8 Å, unfocused guide W03-10-01"

    --8<-- "docs/instruments/cspec/figures/nose-comparison/cspec_nose_comparison_8A_lines_unfocused.txt"

??? note "8 Å, focusing nose"

    --8<-- "docs/instruments/cspec/figures/nose-comparison/cspec_nose_comparison_8A_lines_focused.txt"

??? note "10 Å, unfocused guide W03-10-01"

    --8<-- "docs/instruments/cspec/figures/nose-comparison/cspec_nose_comparison_10A_lines_unfocused.txt"

??? note "10 Å, focusing nose"

    --8<-- "docs/instruments/cspec/figures/nose-comparison/cspec_nose_comparison_10A_lines_focused.txt"

## Running it

`main` runs `simulate` at 3 Å, the cut and all six runs, then at 5, 8 and 10 Å, then `analyze`,
which reduces the runs at 3 Å and draws their figures, and `analyze_wavelengths`, which does the
same for the longer wavelengths and compares them all. `simulate_from_exchanger` runs the two
ends again, without or with the slit, with the powder or the vanadium, from the beam at the guide
exchanger, for a change after it. Run the module to reduce the runs again, without McStas:

```
pixi run python -m mcdgs.diagnostics.cspec.nose_comparison
```
