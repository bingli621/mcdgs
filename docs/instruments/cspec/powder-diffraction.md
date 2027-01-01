# Diffraction (powder)

`CSPECWithAl2O3`, in
[`mcdgs.diagnostics.cspec.powder_diffraction`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/cspec/powder_diffraction.py),
puts an Al2O3 powder on `sample_pos` and reduces every neutron that reaches the detector panels
to its momentum transfer Q. It follows [Diffraction (powder) of T-Rex](../trex/powder-diffraction.md),
with the same powder and the same reduction: the horizontal plane of Q, and the intensity in |Q|
of each of the 14 sub-pulses, drawn over each other.

## The setup

`CSPECWithAl2O3` is `CSPEC` with the powder of `al2o3` on `sample_pos` and the detector panels.
Its control parameters are the defaults: `lambda0` = 3 Å, `nu_mc` = 224 Hz, `n` = 1 and
`t0_offset` = 1.7 ms. It has the [masked source](masked-source.md), and `mc_monitor` has time
bins of 5 µs, as on [Incident energy](incident-energy.md#the-setup), to time each sub-pulse.

| | |
| - | - |
| Powder | Al2O3, McStas `PowderN` with `Al2O3.cif`, the structure of corundum, a solid cylinder 20 mm across and 10 mm high |
| Scattering | the Bragg cones of every reflection, ideal lines, and incoherent scattering, single scattering only |
| `d_phi` | 55.13°: each Bragg cone is spread only over the height of the panels, seen from the sample |
| `SPLIT` | 10 |
| Detector | the twelve flat panels, 3.5 m from the sample, from −31.5° to 143.8° from the beam and 1.75 m above and below it |

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/cspec/powder_diffraction.py:instrument"
```
<!-- fmt:on -->

Unlike on T-Rex, no slit is closed to the size of the powder: the beam before the sample is that
of the [crystal](diffraction.md), and `mc_monitor` counts the whole beam.

## One run, from the beam of the crystal

The beam before the sample does not depend on the sample, so `simulate` runs only the part from
`sample_pos` to the panels, from the beam of [Diffraction (single-crystal)](diffraction.md),
`cspec_beam_3A`: its 36,938,314 neutrons, in 20 seconds on 18 cores. The sub-pulses are those of the
run of the crystal to the sample.

## The reduction

The reduction is that of [T-Rex](../trex/powder-diffraction.md#the-reduction): each neutron is
divided by the solid angle of its pixel and by the intensity of its sub-pulse at `mc_monitor`,
and `powder_patterns` puts it at the elastic |Q| of its pixel, $2 k_i \sin\theta$, in bins of
0.01 Å⁻¹, over the solid angle of the pixels that see each bin.

## The plane

![The intensity in (Qx, Qz) of the 14 sub-pulses, near the horizontal plane, on a log scale](figures/powder-diffraction/cspec_powder_diffraction.png)

`plot_plane` draws the intensity in (Qx, Qz), summed over |Qy| < 0.25 Å⁻¹, on a log scale two
decades deep, as for the [crystal](diffraction.md#the-plane). Each sub-pulse draws its arc, of
radius $k_i$ through the origin, and its Bragg neutrons lie where the arc crosses a ring of the
powder, of radius $2\pi / d$ about the origin. The spots are smaller than on T-Rex: the lines
are sharper. The gap at Qx = 0 is the space between the two panels closest to the direct beam.

## The detector view

![The detector view of each of the 14 sub-pulses, in θ and height, on a log scale](figures/powder-diffraction/cspec_powder_diffraction_detector.png)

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
6 decades deep, from the strongest line past the direct beam, $|\theta| > 5°$, down to the incoherent
scattering. A bin without a neutron is white. Each panel is drawn to the scale of the detector:
a degree of θ is drawn as wide as the arc it spans on the detector, 3.5 m from the
sample, on the scale of the height, so near the
beam, where a cone crosses the detector in a circle of radius $R \cdot 2\theta_B$, the ring is
round. Each Bragg cone of the powder, of half-angle
$2\theta_B$ about the beam, crosses the detector as a Debye-Scherrer ring: arcs curving about the beam at small $2\theta_B$, the other way past 90°. They move out
with λi, as $\sin\theta_B = \lambda_i / 2d$. The white band from −4° to 4° is the gap between
the two panels closest to the direct beam, which passes through it.

## The intensity in |Q|

![The intensity in |Q| of each of the 14 sub-pulses, over each other](figures/powder-diffraction/cspec_powder_diffraction_q.png)

`plot_powder_patterns` draws the intensity in |Q| of every sub-pulse over each other, each bin
as a point with its error, joined to the next, on a linear scale. The first sub-pulse reaches
|Q| = 5.12 Å⁻¹, the last 3.16 Å⁻¹. Between the lines, the incoherent scattering is about
5e-6 1/sr, below 1e-4 of the strongest line, (1 1 3), 0.25 1/sr in sub-pulse 13.

The line (1 0 4), integrated over |Q| from 2.38 to 2.55 Å⁻¹:

| Sub-pulse | λi | Area | Center | Width |
| --------- | -- | ---- | ------ | ----- |
| 0 | 2.331 Å | 2.33e-4 ± 0.02e-4 | 2.463 Å⁻¹ | 0.056 Å⁻¹ |
| 3 | 2.666 Å | 2.26e-4 ± 0.01e-4 | 2.464 Å⁻¹ | 0.051 Å⁻¹ |
| 6 | 3.000 Å | 2.43e-4 ± 0.01e-4 | 2.464 Å⁻¹ | 0.047 Å⁻¹ |
| 9 | 3.334 Å | 2.64e-4 ± 0.01e-4 | 2.465 Å⁻¹ | 0.043 Å⁻¹ |
| 12 | 3.669 Å | 2.57e-4 ± 0.01e-4 | 2.466 Å⁻¹ | 0.037 Å⁻¹ |
| 13 | 3.780 Å | 2.55e-4 ± 0.03e-4 | 2.466 Å⁻¹ | 0.028 Å⁻¹ |

The area is in 1/sr Å⁻¹ per neutron at `mc_monitor`, and the width is the area over the height
of the line.

- **The center** is the same to 0.1 %, 2.463 to 2.466 Å⁻¹, against 2.464 Å⁻¹ for the d of the
  cell, 2.550 Å.
- **The width** shrinks as λi grows, by about two times, as on
  [T-Rex](../trex/powder-diffraction.md#the-intensity-in-q): the line of sub-pulse 13 is the
  narrowest, so the tallest.
- **The area** changes from one sub-pulse to another by up to 25 %, from 2.26e-4 in sub-pulse 3 to
  2.82e-4 in 8. This is the attenuation in the powder, which
  changes as reflections come within reach of a sub-pulse and fall out of it, as
  [the Bragg intensities](#the-bragg-intensities) show. Sub-pulse 13, the tail of the pulse, has
  only 66,322 neutrons on the panels, and the largest error.

## The reflection list

`Al2O3.cif` is the structure of corundum, R-3c, with the cell and the atoms of the header of the
McStas list `Al2O3_sapphire.lau`: a = 4.757 Å, c = 12.9877 Å, Al at (0, 0, 0.35211) and O at
(0.30626, 0, 1/4). McStas computes every reflection from it with cif2hkl, 1902 rows down to
d = 0.5 Å, and the cell and the cross-sections from the atoms. The first lines:

| hkl | d | \|Q\| | Multiplicity | \|F\|² | Area, sub-pulse 6 |
| --- | - | --- | ------------ | ---- | ----------------- |
| 0 1 2 | 3.479 Å | 1.806 Å⁻¹ | 6 | 5.0 b | 3.9e-4 |
| 1 0 4 | 2.550 Å | 2.464 Å⁻¹ | 6 | 5.8 b | 2.4e-4 |
| 1 1 0 | 2.379 Å | 2.641 Å⁻¹ | 6 | 0.8 b | 0.3e-4 |
| 0 0 6 | 2.165 Å | 2.903 Å⁻¹ | 2 | 53.3 b | 4.5e-4 |
| 1 1 3 | 2.085 Å | 3.014 Å⁻¹ | 12 | 77.3 b | 44.0e-4 |
| 0 2 4 | 1.739 Å | 3.612 Å⁻¹ | 6 | 27.9 b | 5.5e-4 |
| 1 1 6 | 1.601 Å | 3.925 Å⁻¹ | 12 | 67.3 b | 22.5e-4 |

The (1 1 3) line is the strongest, 18 times the (1 0 4): for neutrons, its |F|² is 13 times
larger, and it has twice the multiplicity.

## The Bragg intensities

![The integrated intensity of each Bragg line of the 14 sub-pulses against the expected one, and their ratio along |Q|](figures/powder-diffraction/cspec_powder_diffraction_intensities.png)

`bragg_lines`, of [`mcdgs.measurement.powder`](../../reference/measurement.md), integrates every
Bragg line of the patterns and sets it beside the intensity that the structure of the powder and the
beam on it should give. The lines agree with it within 0.1 % on average: the
reduced over the expected intensity is 1.000 ± 0.017, the mean and the spread of the 76 lines of
all the sub-pulses.

**The expected intensity.** A reflection of multiplicity $j$ scatters, per unit volume of the
powder and per unit of path, the fraction

$$\mu_{hkl} = \frac{\lambda^3 j |F|^2}{4 V_0^2 \sin\theta} = \frac{4\pi^3 j |F|^2}{V_0^2 k_i^2 Q}$$

of the neutrons onto its cone, as `PowderN` does. The cone spreads over $2\pi \sin 2\theta$
steradians per radian of $2\theta$, and $d|Q| = k_i \cos\theta \, d(2\theta)$, so per incident
neutron and per steradian, integrated over |Q|, the line is

$$\int I \, d|Q| = \frac{2\pi^2 j |F|^2}{V_0^2 Q^2} \langle \ell T \rangle,$$

the same at every wavelength. $\langle \ell T \rangle$ is the path through the powder of the
neutrons of the sub-pulse, per neutron at `mc_monitor`, each attenuated on its way in and out,
$T = e^{-\mu (l_1 + l_2)}$. It comes from the beam file at `sample_pos`: every neutron that
crosses the cylinder, its weight scaled by the `initial_ray_count` of the file, as `MCPL_input`
does, scatters at a random point along its path onto the cone of the reflection, within
`d_phi`. $\mu$ is the attenuation of `PowderN`: the absorption, which grows with λ, the
incoherent scattering, and the Bragg scattering of every reflection the neutron reaches,
$Q < 2 k_i$. The reflections, $j$, $|F|^2$, $V_0$ and the cross-sections are those cif2hkl lists
from `Al2O3.cif`, the same list `PowderN` computes.

**The reduced intensity.** Each line is integrated 0.08 Å⁻¹ either side of its reflections, and
reflections closer than 0.16 Å⁻¹ are one line, such as (0 0 6) with (1 1 3); the figure labels
each line with its strongest reflection. The incoherent scattering is taken off as a flat
background, the median of the bins outside every line. A line is left out of a sub-pulse when
a bin of its window is not seen by a pixel, at the gaps between the panels, such as (1 0 4) in
sub-pulses 10 and 11.

The beam is wider than the powder: 14 to 15 % of the neutrons at `mc_monitor` cross it, in every
sub-pulse, so the path is the same, 2.2 to 2.4 mm per neutron at `mc_monitor`. The attenuation
is not. It takes out 30 to 45 % of the intensity of a line, $\mu$ = 23 to 36 m⁻¹, and $\mu$
changes from one sub-pulse to the next as reflections come within reach. For the line (1 0 4):

| Sub-pulse | λi | $\langle \ell \rangle$ | $T$ | $\mu$ | Expected | Reduced | Reduced / expected |
| --------- | -- | ---------------------- | --- | ----- | -------- | ------- | ------------------ |
| 0 | 2.331 Å | 2.25 mm | 0.59 | 33.6 m⁻¹ | 2.31e-4 | 2.33e-4 | 1.01 |
| 3 | 2.666 Å | 2.26 mm | 0.58 | 35.1 m⁻¹ | 2.27e-4 | 2.26e-4 | 0.99 |
| 6 | 3.000 Å | 2.26 mm | 0.62 | 30.8 m⁻¹ | 2.43e-4 | 2.42e-4 | 1.00 |
| 9 | 3.334 Å | 2.27 mm | 0.68 | 25.0 m⁻¹ | 2.67e-4 | 2.63e-4 | 0.98 |
| 12 | 3.669 Å | 2.32 mm | 0.66 | 27.0 m⁻¹ | 2.66e-4 | 2.56e-4 | 0.96 |
| 13 | 3.780 Å | 2.37 mm | 0.65 | 28.6 m⁻¹ | 2.67e-4 | 2.54e-4 | 0.95 |

The intensities are in 1/sr Å⁻¹ per neutron at `mc_monitor`; $T$ and $\mu$ are averages over the
path. The changes of the area are those of $T$: from sub-pulse 0 to 9, the one rises by 13 % and the
other by 14 %. The lines furthest off are (1 1 0) in sub-pulse 9, 0.92, and (1 0 4) in sub-pulse 13,
0.95, with an error of 1.1 %.

## The sub-pulses

`analyze` prints the mean and the spread of the reduced over the expected intensity of the
lines, and each sub-pulse: its Ei, its flux at `mc_monitor` and the fraction of its
neutrons that reach the panels within its window:

| Sub-pulse | λi | Ei | Flux | On the panels |
| --------- | -- | -- | ---- | ------------- |
| 0 | 2.331 Å | 15.05 meV | 2.7e6 n/s | 0.64 % |
| 3 | 2.666 Å | 11.51 meV | 7.2e6 n/s | 0.48 % |
| 6 | 3.000 Å | 9.09 meV | 7.1e6 n/s | 0.61 % |
| 9 | 3.334 Å | 7.36 meV | 6.4e6 n/s | 0.48 % |
| 12 | 3.669 Å | 6.08 meV | 4.0e6 n/s | 0.66 % |
| 13 | 3.780 Å | 5.73 meV | 1.9e5 n/s | 0.69 % |

The direct beam passes between the two panels closest to it, so the fraction is the neutrons
the powder scatters.

## Making the figures

The figures need McStas, so they are not made with the site. The run starts from the beam of
[Diffraction (single-crystal)](diffraction.md#making-the-figures), and runs it first if it is not
there yet. To run McStas and make them, run:

```bash
pixi run python -c "from mcdgs.diagnostics.cspec.powder_diffraction import main; main()"
```

At its defaults, `main` runs from the beam of the crystal with seed 2, as for the figures here,
after the beam itself with seed 1 if it is not there yet.
It prints the sub-pulses and saves the figures to
`mcdgs_workspace/CSPEC/results/cspec_powder_diffraction/`, or to the folder given as `out`. Running
the module, as `pixi run docs-diagnostics` does, only reduces the run again, without McStas; with `--simulate`, it runs `main`, McStas first:

```bash
pixi run python -m mcdgs.diagnostics.cspec.powder_diffraction
```
