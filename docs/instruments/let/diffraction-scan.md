# Diffraction scan

`LETWithRotatingLa2Ni7`, in
[`mcdgs.diagnostics.let.diffraction_scan`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/let/diffraction_scan.py),
turns the La2Ni7 crystal about the vertical, one angle at a time, and maps the horizontal plane
of its reciprocal space. Each angle is reduced as on
[Diffraction (single-crystal)](diffraction.md); turned into the frame of the crystal, the angles
add up to one map. It follows [Diffraction scan of CSPEC](../cspec/diffraction-scan.md) and
[of T-Rex](../trex/diffraction-scan.md), with the same crystal, orientation and angles.

## The setup

`LETWithRotatingLa2Ni7` is `LET` with the crystal of `la2ni7` on a goniometer: McStas
`ROTATED (0, omega, 0)`, with `omega` an instrument parameter of the model, as on CSPEC;
ISIS_LET.instr has none. Its control parameters are the defaults, as on
[Diffraction (single-crystal)](diffraction.md#the-setup).

| | |
| - | - |
| Crystal | La2Ni7, as on [Diffraction (single-crystal)](diffraction.md#the-setup), absorbing the neutrons it does not scatter |
| Orientation at omega = 0 | c* along the beam; (2 1 0) in the horizontal plane, to the left of the beam |
| omega | −30° to 30°, in 31 steps of 2° |
| `SPLIT` | 10, as for one angle on [Diffraction (single-crystal)](diffraction.md#the-setup) |

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/let/diffraction_scan.py:instrument"
```
<!-- fmt:on -->

The orientation is that of T-Rex and CSPEC, not that of
[Diffraction (single-crystal)](diffraction.md#the-setup), which has (1.357 1 0) in the
horizontal plane. With (2 1 0) in the horizontal plane, 2a* + b* and c* span it, so turning the
crystal about the vertical keeps that plane of reciprocal space horizontal. Each angle brings
other reflections of it onto the Ewald spheres of the sub-pulses.

## The scan

`scan` runs only the part from `sample_pos` to the banana, with `scan_from_arm` of
[`Simulation`](../../how-to/run-a-simulation.md), once per angle and in parallel. Each angle starts
from the beam of [Diffraction (single-crystal)](diffraction.md#two-runs-split-at-the-sample),
`let_beam_3.7meV`, the 21,083,971 neutrons at `sample_pos` from 1e9 rays of the masked source: the
beam before the sample does not depend on the crystal, and `scan` runs it first only if it is not
there yet. The 31 angles take about 35 seconds, and about 1.6 GB, in one file with one entry per
angle. Each angle passes through `sample_monitor`, a histogram monitor after `sample_pos`, without
which mcrun would not count it.

## The reduction

The 6 sub-pulses are those of `sample_monitor` in the run from the sample of
[Diffraction (single-crystal)](diffraction.md#the-reduction), which started from the same beam file:
the same for every angle. `reduce_scan` of [`LETMeasurement`](../../reference/measurement.md) reads
the angles one at a time. Each is reduced and normalized as there, per incident neutron and per
steradian. Then `crystal_frame` turns its Q by the angle of the crystal, with the McStas rotation
matrix of `ROTATED (0, omega, 0)`: Q is then in the frame of the crystal as it stands at omega = 0,
and a reflection has the same Q at every angle. The neutrons with |Qy| < 0.5 Å⁻¹ in that frame go
into one (Qx, Qz) map per angle, with `plane_maps`, 618,000 to 972,000 neutrons each, and the maps
of all angles add up.

## The map

![The horizontal plane of reciprocal space of La2Ni7, adding one angle per frame from omega = −30° to 30°](figures/diffraction-scan/let_diffraction_scan.gif)

`animate` builds the map up one angle per frame, with the angles summed so far in the title; the
last frame is the whole scan. Qx is along (2 1 0) and Qz along (0 0 1). The crystal frame is
fixed, so the region the banana covers turns about the origin with omega, and each reflection
appears as that region passes it. The color scale is that of
[Diffraction (single-crystal)](diffraction.md#the-plane), logarithmic, in turbo, four decades
deep below the highest bin beyond |Q| = 0.2 Å⁻¹, here of the whole scan for every frame, so the
map grows brighter as the angles add up. The top of the scale is a Bragg peak, (−1 0 7) at
(Qx, Qz) ≈ (−1.35, 1.79) Å⁻¹, about 19 per (0.02 Å⁻¹)², not the meeting of the arcs, at most
about 1.5.

`plot_scan` draws the whole scan, the last frame of the GIF, as a figure of its own:

![The horizontal plane of reciprocal space of La2Ni7, the 31 angles from omega = −30° to 30° summed](figures/diffraction-scan/let_diffraction_scan.png)

The Bragg peaks line up in rows along c*, as on
[T-Rex](../trex/diffraction-scan.md#the-map) and [CSPEC](../cspec/diffraction-scan.md#the-map).
Each row is the reflections (h k l) of one h and k, all l, whose in-plane part lies within the
slice of Qy. LET reaches all seven rows of T-Rex, and one more:

| Row | Qx | Qy |
| --- | -- | -- |
| (1 1 l) | +2.44 Å⁻¹ | +0.47 Å⁻¹ |
| (1 0 l) | +1.36 Å⁻¹ | −0.47 Å⁻¹ |
| (0 0 l) | 0 | 0 |
| (−1 0 l) | −1.36 Å⁻¹ | +0.47 Å⁻¹ |
| (−1 −1 l) | −2.44 Å⁻¹ | −0.47 Å⁻¹ |
| (−2 −1 l) | −3.80 Å⁻¹ | 0 |
| (−3 −1 l) | −5.15 Å⁻¹ | +0.47 Å⁻¹ |
| (−3 −2 l) | −6.24 Å⁻¹ | −0.47 Å⁻¹ |

- **Two maps in one.** Sub-pulse 0, at 45.9 meV and ki = 4.70 Å⁻¹, reaches |Q| up to 9.4 Å⁻¹,
  and draws the outer map, to Qx = −7.5 Å⁻¹ and Qz = 9.3 Å⁻¹, with the rows (−2 −1 l) to (−3 −2
  l). It spreads few neutrons over a large region, so that part of the map is speckled, dark
  blue, with the Bragg peaks in it no brighter than about 1, that of (−1 −1 18) at (−2.45, 4.61)
  Å⁻¹. Sub-pulses 1 to 5, ki 2.08 Å⁻¹ and below, draw the inner map within |Q| ≈ 4 Å⁻¹, filled
  and brighter, with the strongest peaks, of the rows (−1 0 l), (−1 −1 l) and (0 0 l). The ki of
  CSPEC lie between the two, 1.66 to 2.69 Å⁻¹.
- **(1 1 l) and (1 0 l), on the right of the beam.** The banana reaches −40° on that side,
  further than the −31.5° of CSPEC, and sub-pulse 0 reaches Qx up to $k_i \sin 40°$ = 3.0 Å⁻¹ at
  a single angle, so both rows show at the right of the map, (1 1 l) at Qx = +2.44 Å⁻¹ beyond the
  reach of CSPEC.
- **The strongest peaks.** After (−1 0 7), the brightest are (−1 −1 6) at (−2.45, 1.55) Å⁻¹,
  about 10, (0 0 14) at (−0.01, 3.59) Å⁻¹ and (−1 0 1) at (−1.35, 0.25) Å⁻¹, about 5, and
  (−1 0 11) at (−1.37, 2.81) Å⁻¹, about 4.
- **The incoherent scattering.** Between the peaks is the incoherent scattering of the crystal,
  which follows the banana around as the crystal turns. It is brightest near the origin, where
  the arcs of all the sub-pulses meet, as on [Diffraction (single-crystal)](diffraction.md#the-plane),
  and the longer wavelengths cover small |Q| with many pixels. The bands of the inner map, each
  ending in a scalloped edge near Qx ≈ 0, are the regions of sub-pulses 1 to 5, one inside the
  other, each of radius about 2 ki.
- **The empty notch.** The white wedge right of c*, between Qx ≈ 0 and 0.8 Å⁻¹ and up to
  Qz ≈ 1.8 Å⁻¹, is out of reach of elastic neutrons at every angle. An elastic neutron scattered
  by 2θ has its Q at an angle θ from the Qx axis, so on the right of the beam, where 2θ reaches
  only −40°, at most 20° from it at a single angle, and at most 50° once the crystal turns by up
  to 30°. Steeper than that on the right side, only neutrons that changed energy land. Elsewhere
  the smallest ki, 0.64 Å⁻¹, against 1.66 Å⁻¹ on CSPEC, brings the elastic circles close to the
  origin, so the map has no empty region along c* as on CSPEC.

## Making the figures

The GIF and the figure need McStas, so they are not made with the site. The scan takes its
sub-pulses from the run from the sample of [Diffraction (single-crystal)](diffraction.md), so run
that first. Then, to run McStas and make them, run:

```bash
pixi run python -c "from mcdgs.diagnostics.let.diffraction_scan import main; main()"
```

`main` runs the 31 angles, then saves the GIF and the figure to
`mcdgs_workspace/LET/results/let_diffraction_scan/`, or to the folder given as `out`. Running the
module, as `pixi run docs-diagnostics` does, only reduces the scan again, without McStas; with
`--simulate`, it runs `main`, McStas first:

```bash
pixi run python -m mcdgs.diagnostics.let.diffraction_scan
```
