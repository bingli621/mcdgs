# Diffraction (powder)

`TRexWithAl2O3`, in
[`mcdgs.diagnostics.trex.powder_diffraction`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/trex/powder_diffraction.py),
puts an Al2O3 powder on `sample_pos` and reduces every neutron that reaches the banana detector
to its momentum transfer Q. It keeps every neutron in the arrival window of its sub-pulse,
whatever its energy transfer: the powder scatters elastically only. A powder scatters the same
way about the beam, so besides the horizontal plane of Q, as for the
[crystal](diffraction.md), the result is the intensity in |Q| of each of the 15 sub-pulses, drawn
over each other.

## The setup

`TRexWithAl2O3` is `TRex` with the powder of `al2o3` on `sample_pos`, with the beamstop and the
banana detector. Its control parameters are the defaults: mode `"FF"`, `lambda0` = 2 Å and
`rrm` = 18. It has the [masked source](masked-source.md).

| | |
| - | - |
| Powder | Al2O3, McStas `PowderN` with `Al2O3.cif`, the structure of corundum, a solid cylinder 20 mm across and 10 mm high |
| Scattering | the Bragg cones of every reflection, ideal lines, and incoherent scattering, single scattering only |
| Cell and cross-sections | computed by McStas from the structure: $V_c$ = 254.52 Å³ with 6 Al2O3 per cell, $\sigma_{abs}$ = 2.775 b and $\sigma_{inc}$ = 0.113 b per cell |
| `d_phi` | 51.96°: each Bragg cone is spread only over the height of the detector, seen from the sample |
| `SPLIT` | 10 |
| `slit_mc` | closed to the size of the powder: 20 mm wide and 10 mm high, from 20.5 mm by 34.5 mm |
| Detector | the banana detector, 3 m from the sample, 0.625° by 16 mm pixels, 25° below the beam to 15° above |

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/trex/powder_diffraction.py:instrument"
```
<!-- fmt:on -->

`slit_mc`, 0.7 m before the sample, is closed to the size of the powder, so that the pre-sample
monitor, after it, counts the beam that reaches the powder rather than the wider beam of the
guide. The beam still spreads a little over the 0.7 m, so it is somewhat larger than the powder
at the sample.

## Two runs, split at the sample

`simulate` runs McStas in two parts, as for the
[crystal](diffraction.md#two-runs-split-at-the-sample), with 1e9 rays from the masked source:

1. **From the source to `sample_pos`**: 1.3 minutes on 18 cores. Through the closed slit, the
   beam file at `sample_pos` holds 2,211,316 neutrons, a third of what as many rays bring through
   the open slit of the crystal. The beam before the sample goes through the closed slit, so it is not
   that of the crystal.
2. **From that beam through the powder to the detector**: a few seconds.

## The reduction

The sub-pulses, the neutrons and the normalization are those of the
[crystal](diffraction.md#the-reduction): each neutron is divided by the solid angle of its pixel
and by the intensity of its sub-pulse at the pre-sample monitor, so the intensity is per
incident neutron at the pre-sample monitor and per steradian.

For the intensity in |Q|, `powder_patterns` puts each neutron at the elastic |Q| of its pixel,

$$|Q| = 2 k_i \sin\theta,$$

with the $k_i$ of its sub-pulse and the $2\theta$ of the center of the pixel. In each bin of
0.01 Å⁻¹, the fraction of the incident neutrons of the sub-pulse scattered into it is divided by
the solid angle of the pixels whose elastic |Q| falls in it,

$$I(|Q|) = \frac{\sum_{n \in \text{bin}} w_n}{\sum_{p \in \text{bin}} \Omega_p},$$

where $w_n$ is the fraction of the incident neutrons that neutron $n$ stands for and $\Omega_p$
the solid angle of pixel $p$. That is the intensity per incident neutron and per steradian,
whatever the part of the detector that sees the bin. Each neutron counts with the variance
$w_n^2$, so a bin has the error $\sqrt{\sum w_n^2} / \sum \Omega_p$.

A neutron and its pixel always fall in the same bin. With the |Q| of the time of flight instead,
which varies continuously, a neutron could fall in a bin between two columns of pixels, which
none of them covers: the columns of the banana detector leave gaps of up to 0.57° in 2θ,
0.024 Å⁻¹ at |Q| = 5 Å⁻¹, wider than two bins. The few pixels at the edge of such a bin then
made spikes far above the pattern. The powder scatters elastically, so the two |Q| differ only
by the resolution.

## The plane

![The intensity in (Qx, Qz) of the 15 sub-pulses, near the horizontal plane, on a log scale](figures/powder-diffraction/trex_powder_diffraction.png)

`plot_plane` draws the intensity in (Qx, Qz), as for the [crystal](diffraction.md#the-plane),
summed over |Qy| < 0.25 Å⁻¹. Each sub-pulse draws its arc, of radius $k_i$ through the origin,
and its Bragg neutrons lie where the arc crosses a ring of the powder, of radius $2\pi / d$ about
the origin. With 15 arcs, each ring is a row of peaks across them. Between the peaks, in dark
blue, is the incoherent scattering of the powder.

## The detector view

![The detector view of each of the 15 sub-pulses, in θ and height, on a log scale](figures/powder-diffraction/trex_powder_diffraction_detector.png)

`detector_views` puts every neutron at the horizontal angle θ and the height of the center of
its pixel, as the detector shows it, unrolled about the vertical through the sample: θ is 0 along
the beam and positive toward +x. In each bin of 1° by 0.02 m, as in `powder_patterns`, the
fraction of the incident neutrons of the sub-pulse scattered into it is divided by the solid
angle of the pixels whose center falls in it,

$$I(\theta, y) = \frac{\sum_{n \in \text{bin}} w_n}{\sum_{p \in \text{bin}} \Omega_p},$$

the intensity per incident neutron and per steradian. A bin is wider than a pixel, so every bin
inside the detector holds at least one pixel, and one or two pixels in it give the same
intensity.

`plot_detector_views` draws the view of each sub-pulse on its own panel, θ from high to low, on one log color scale
from 6 decades below the strongest line past the direct beam, $|\theta| > 5°$, down at the incoherent
scattering, to 5 times that line, so that the strong lines are not all at the red end. A bin without a neutron is white. Each panel is drawn to the scale of the detector:
a degree of θ is drawn as wide as the arc it spans on the detector, 3 m from the
sample, on the scale of the height, so near the
beam, where a cone crosses the detector in a circle of radius $R \cdot 2\theta_B$, the ring is
round. Each Bragg cone of the powder, of half-angle
$2\theta_B$ about the beam, crosses the detector as a Debye-Scherrer ring: closed circles about the beam where $2\theta_B$ is small, curving the other way past
90°, and nearly straight lines in between. The rings move out with λi, as $\sin\theta_B =
\lambda_i / 2d$. The small square at $\theta = 0$ is the direct beam past the beamstop. The banana detector reaches 25°
below the beam and 15° above, so the rings are cut off above.

## The intensity in |Q|

![The intensity in |Q| of each of the 15 sub-pulses, over each other](figures/powder-diffraction/trex_powder_diffraction_q.png)

`plot_powder_patterns` draws the intensity in |Q| of every sub-pulse over each other, each bin
as a point with its error, joined to the next. The scale is linear, from 0 to just above the
highest bin past the direct beam, |Q| > 0.2 Å⁻¹: the direct beam past the beamstop runs off the
top. The first sub-pulse reaches |Q| = 9.07 Å⁻¹, the last 4.44 Å⁻¹. Between the lines, the
incoherent scattering is about 2e-5 1/sr, below 1e-4 of the strongest line, (1 1 3), 0.31 1/sr
in sub-pulse 5.

Every sub-pulse puts each line at the same |Q|, but not with the same height. The line
(1 0 4), integrated over |Q| from 2.38 to 2.55 Å⁻¹:

| Sub-pulse | λi | Area | Center | Width |
| --------- | -- | ---- | ------ | ----- |
| 0 | 1.317 Å | 1.18e-3 ± 0.04e-3 | 2.465 Å⁻¹ | 0.074 Å⁻¹ |
| 3 | 1.613 Å | 1.15e-3 ± 0.02e-3 | 2.466 Å⁻¹ | 0.073 Å⁻¹ |
| 7 | 2.000 Å | 1.09e-3 ± 0.01e-3 | 2.467 Å⁻¹ | 0.070 Å⁻¹ |
| 10 | 2.290 Å | 0.94e-3 ± 0.01e-3 | 2.466 Å⁻¹ | 0.070 Å⁻¹ |
| 12 | 2.484 Å | 0.91e-3 ± 0.01e-3 | 2.465 Å⁻¹ | 0.067 Å⁻¹ |
| 14 | 2.683 Å | 0.71e-3 ± 0.02e-3 | 2.468 Å⁻¹ | 0.066 Å⁻¹ |

The area is in 1/sr Å⁻¹ per neutron at the pre-sample monitor, and the width is the area over
the height of the line.

- **The center** is the same to 0.2 %, against 2.464 Å⁻¹ for the d of the cell, 2.550 Å.
- **The width** shrinks a little as λi grows, from 0.074 Å⁻¹ to 0.066 Å⁻¹: the spread in wavelength of a sub-pulse is a smaller part of a longer wavelength,
  and at the same |Q| a longer wavelength scatters at a larger 2θ, where an error in the angle
  shifts |Q| less.
- **The area** falls, by 23 % from sub-pulse 0 to 12 and 40 % to 14, faster than the width, so
  the line is lower at the longer wavelengths, from 0.016 to 0.011 1/sr. With this
  normalization, per steradian and per |Q|, the $\lambda^3$ of the strength of a powder line
  cancels, so the area would be the same in every sub-pulse for the same beam on the powder.
  The beam is not the same: the longer wavelengths spread more past the closed slit, and less
  of the beam at the pre-sample monitor crosses the powder, as
  [the Bragg intensities](#the-bragg-intensities) show.

## The reflection list

`Al2O3.cif` is the structure of corundum, R-3c, with the cell and the atoms of the header of the
McStas list `Al2O3_sapphire.lau`: a = 4.757 Å, c = 12.9877 Å, Al at (0, 0, 0.35211) and O at
(0.30626, 0, 1/4). McStas computes every reflection from it with cif2hkl, 1902 rows down to
d = 0.5 Å, past the reach of the first sub-pulse, and the cell and the cross-sections from the
atoms. The first lines:

| hkl | d | \|Q\| | Multiplicity | \|F\|² | Area, sub-pulse 7 |
| --- | - | --- | ------------ | ---- | ----------------- |
| 0 1 2 | 3.479 Å | 1.806 Å⁻¹ | 6 | 5.0 b | 1.7e-3 |
| 1 0 4 | 2.550 Å | 2.464 Å⁻¹ | 6 | 5.8 b | 1.1e-3 |
| 1 1 0 | 2.379 Å | 2.641 Å⁻¹ | 6 | 0.8 b | 0.1e-3 |
| 0 0 6 | 2.165 Å | 2.903 Å⁻¹ | 2 | 53.3 b | 2.3e-3 |
| 1 1 3 | 2.085 Å | 3.014 Å⁻¹ | 12 | 77.3 b | 20.1e-3 |
| 0 2 4 | 1.739 Å | 3.612 Å⁻¹ | 6 | 27.9 b | 2.5e-3 |
| 1 1 6 | 1.601 Å | 3.925 Å⁻¹ | 12 | 67.3 b | 9.8e-3 |

The (1 1 3) line is the strongest, 18 times the (1 0 4): for neutrons, its |F|² is 13 times
larger, and it has twice the multiplicity. Past |Q| of about 5 Å⁻¹ the lines crowd together and
overlap, as the patterns show.

## The Bragg intensities

![The integrated intensity of each Bragg line of the 15 sub-pulses against the expected one, and their ratio along |Q|](figures/powder-diffraction/trex_powder_diffraction_intensities.png)

`bragg_lines`, of [`mcdgs.measurement.powder`](../../reference/measurement.md), integrates every
Bragg line of the patterns and sets it beside the intensity that the structure of the powder and the
beam on it should give, as on
[CSPEC](../cspec/powder-diffraction.md#the-bragg-intensities). The lines agree with it to 1 % on
average: the reduced over the expected intensity is 0.990 ± 0.025, the mean and the spread of
the 129 lines of all the sub-pulses.

**The expected intensity.** A reflection of multiplicity $j$ scatters, per unit volume of the
powder and per unit of path, the fraction

$$\mu_{hkl} = \frac{\lambda^3 j |F|^2}{4 V_0^2 \sin\theta} = \frac{4\pi^3 j |F|^2}{V_0^2 k_i^2 Q}$$

of the neutrons onto its cone, as `PowderN` does. The cone spreads over $2\pi \sin 2\theta$
steradians per radian of $2\theta$, and $d|Q| = k_i \cos\theta \, d(2\theta)$, so per incident
neutron and per steradian, integrated over |Q|, the line is

$$\int I \, d|Q| = \frac{2\pi^2 j |F|^2}{V_0^2 Q^2} \langle \ell T \rangle,$$

the same at every wavelength. $\langle \ell T \rangle$ is the path through the powder of the
neutrons of the sub-pulse, per neutron at the pre-sample monitor, each attenuated on its way in
and out, $T = e^{-\mu (l_1 + l_2)}$. It comes from the beam file at `sample_pos`: every neutron
that crosses the cylinder, its weight scaled by the `initial_ray_count` of the file, as
`MCPL_input` does, scatters at a random point along its path onto the cone of the reflection,
within `d_phi`. $\mu$ is the attenuation of `PowderN`: the absorption, which grows with λ, the
incoherent scattering, and the Bragg scattering of every reflection the neutron reaches,
$Q < 2 k_i$. The reflections, $j$, $|F|^2$, $V_0$ and the cross-sections are those cif2hkl lists
from `Al2O3.cif`, the same list `PowderN` computes.

**The reduced intensity.** Each line is integrated 0.08 Å⁻¹ either side of its reflections, and
reflections closer than 0.16 Å⁻¹ are one line, such as (0 0 6) with (1 1 3); the figure labels
each line with its strongest reflection. The incoherent scattering is taken off as a flat
background, the median of the bins outside every line. A line is left out of a sub-pulse when
a bin of its window is past its reach. Past 6.6 Å⁻¹ the reflections are closer than 0.16 Å⁻¹
and make one line up to 10.3 Å⁻¹, beyond every sub-pulse, so the last line is (2 2 6).

The attenuation takes out 38 to 46 % of the intensity of a line in every sub-pulse, $\mu$ = 31
to 37 m⁻¹. The path is what changes: through the closed slit, 75 % of the neutrons of
sub-pulse 0 at the pre-sample monitor cross the powder, and 49 % of those of sub-pulse 14,
whose wavelength spreads further over the 0.7 m to the sample. For the line (1 0 4):

| Sub-pulse | λi | Crossing | $\langle \ell \rangle$ | $T$ | $\mu$ | Expected | Reduced | Reduced / expected |
| --------- | -- | -------- | ---------------------- | --- | ----- | -------- | ------- | ------------------ |
| 0 | 1.317 Å | 75 % | 12.7 mm | 0.56 | 34.8 m⁻¹ | 1.24e-3 | 1.17e-3 | 0.94 |
| 3 | 1.613 Å | 73 % | 12.3 mm | 0.54 | 37.1 m⁻¹ | 1.16e-3 | 1.14e-3 | 0.99 |
| 7 | 2.000 Å | 67 % | 10.9 mm | 0.58 | 34.1 m⁻¹ | 1.10e-3 | 1.09e-3 | 0.99 |
| 10 | 2.290 Å | 61 % | 9.5 mm | 0.57 | 36.6 m⁻¹ | 0.94e-3 | 0.93e-3 | 1.00 |
| 12 | 2.484 Å | 57 % | 8.6 mm | 0.62 | 31.1 m⁻¹ | 0.92e-3 | 0.91e-3 | 0.99 |
| 14 | 2.683 Å | 49 % | 6.8 mm | 0.60 | 35.2 m⁻¹ | 0.71e-3 | 0.71e-3 | 1.00 |

The intensities are in 1/sr Å⁻¹ per neutron at the pre-sample monitor; crossing is the part of
the neutrons at the pre-sample monitor that cross the powder, and $T$ and $\mu$ are averages
over the path. The 40 % fall of the area from sub-pulse 0 to 14 is that of the path. The lines
furthest off are those of sub-pulse 0, as low as 0.89, within 2.5 of their errors: it has the
fewest neutrons, 103,034.

## The sub-pulses

`analyze` prints the mean and the spread of the reduced over the expected intensity of the
lines, and each sub-pulse: its Ei, its flux at the pre-sample monitor, through the closed
slit, and the fraction of its neutrons that reach the detector within its window, the direct
beam past the beamstop included:

| Sub-pulse | λi | Ei | Flux | On the detector |
| --------- | -- | -- | ---- | --------------- |
| 0 | 1.317 Å | 47.17 meV | 2.8e5 n/s | 4.2 % |
| 3 | 1.613 Å | 31.46 meV | 7.6e5 n/s | 8.4 % |
| 7 | 2.000 Å | 20.45 meV | 5.8e5 n/s | 18.9 % |
| 10 | 2.290 Å | 15.59 meV | 5.7e5 n/s | 30.0 % |
| 14 | 2.683 Å | 11.36 meV | 1.5e5 n/s | 51.8 % |

## Making the figures

The figures need McStas, so they are not made with the site. To run McStas and make them, run:

```bash
pixi run python -c "from mcdgs.diagnostics.trex.powder_diffraction import main; main()"
```

At its defaults, `main` runs the beam at `sample_pos`, 1e9 rays from the masked source with seed 1,
if it is not there yet, then the part from it with seed 2, as for the figures here. It prints the sub-pulses and saves the figures to
`mcdgs_workspace/TRex/results/trex_powder_diffraction/`, or to the folder given as `out`. Running the
module, as `pixi run docs-diagnostics` does, only reduces the runs again, without McStas; with `--simulate`, it runs `main`, McStas first:

```bash
pixi run python -m mcdgs.diagnostics.trex.powder_diffraction
```
