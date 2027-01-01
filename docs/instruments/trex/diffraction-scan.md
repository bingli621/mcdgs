# Diffraction scan

`TRexWithRotatingLa2Ni7`, in
[`mcdgs.diagnostics.trex.diffraction_scan`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/trex/diffraction_scan.py),
turns the La2Ni7 crystal about the vertical, one angle at a time, and maps the horizontal plane
of its reciprocal space. Each angle is reduced as on [Diffraction (single-crystal)](diffraction.md); turned
into the frame of the crystal, the angles add up to one map.

## The setup

`TRexWithRotatingLa2Ni7` is `TRex` with the crystal of `la2ni7` on a goniometer: McStas
`ROTATED (0, omega, 0)`, with `omega` an instrument parameter. Its control parameters are the
defaults.

| | |
| - | - |
| Crystal | La2Ni7, as on [Diffraction (single-crystal)](diffraction.md#the-setup) |
| Orientation at omega = 0 | c* along the beam; (2 1 0) in the horizontal plane, to the left of the beam |
| omega | −30° to 30°, in 31 steps of 2° |
| `SPLIT` | 2, a fifth of that of [Diffraction (single-crystal)](diffraction.md#the-setup): the beam has 5e9 rays, and a split of 10 would give each angle 163 million neutrons, more than its reduction holds in memory |

With (2 1 0) in the horizontal plane, 2a* + b* and c* span it, so turning the crystal about the
vertical keeps that plane of reciprocal space horizontal. Each angle brings other reflections of
it onto the Ewald spheres of the sub-pulses.

## The scan

`scan` runs only the part from `sample_pos` to the detector, with `scan_from_arm` of
[`Simulation`](../../how-to/run-a-simulation.md), once per angle and in parallel. Each angle starts
from the beam of [Diffraction (single-crystal)](diffraction.md#two-runs-split-at-the-sample),
`trex_beam_2A_ff_bender_out`, the 33,115,613 neutrons at `sample_pos` from 5e9 rays of the masked
source: the beam before the sample does not depend on the crystal, and `scan` runs it first only if
it is not there yet. The 31 angles take 1.4 minutes on 18 cores, 17 at a time, 32.6 million neutrons
each, and about 24 GB, in one file with one entry per angle.

## The reduction

`reduce_scan` of [`TRexMeasurement`](../../reference/measurement.md) takes the sub-pulses from the
beam, the same for every angle, and reads the angles one at a time. Each is reduced and normalized
as on [Diffraction (single-crystal)](diffraction.md#the-reduction), per incident neutron and per
steradian. Then `crystal_frame` turns its Q by the angle of the crystal, with the McStas rotation
matrix of `ROTATED (0, omega, 0)`: Q is then in the frame of the crystal as it stands at omega = 0,
and a reflection has the same Q at every angle. The neutrons with |Qy| < 0.5 Å⁻¹ in that frame go
into one (Qx, Qz) map per angle, with `plane_maps`, and the maps of all angles add up.

## The map

![The horizontal plane of reciprocal space of La2Ni7, adding one angle per frame from omega = −30° to 30°](figures/diffraction-scan/trex_diffraction_scan.gif)

`animate` builds the map up one angle per frame, with the angles summed so far in the title;
the last frame is the whole scan. Qx is along (2 1 0) and Qz along (0 0 1). The crystal frame is
fixed, so the region the detector covers turns about the origin with omega, and each reflection
appears as that region passes it. The color scale is that of
[Diffraction (single-crystal)](diffraction.md#the-plane), logarithmic, in turbo, four decades deep below the
highest bin beyond the direct beam, here of the whole scan for every frame, so the map grows
brighter as the angles add up.

`plot_scan` draws the whole scan, the last frame of the GIF, as a figure of its own:

![The horizontal plane of reciprocal space of La2Ni7, the 31 angles from omega = −30° to 30° summed](figures/diffraction-scan/trex_diffraction_scan.png)

The Bragg peaks line up in rows along c*. Each row is the reflections (h k l) of one h and k,
all l, whose in-plane part lies within the slice of Qy:

| Row | Qx | Qy |
| --- | -- | -- |
| (1 0 l) | +1.36 Å⁻¹ | −0.47 Å⁻¹ |
| (0 0 l) | 0 | 0 |
| (−1 0 l) | −1.36 Å⁻¹ | +0.47 Å⁻¹ |
| (−1 −1 l) | −2.44 Å⁻¹ | −0.47 Å⁻¹ |
| (−2 −1 l) | −3.80 Å⁻¹ | 0 |
| (−3 −1 l) | −5.15 Å⁻¹ | +0.47 Å⁻¹ |
| (−3 −2 l) | −6.24 Å⁻¹ | −0.47 Å⁻¹ |

(−2 −1 l) and (0 0 l) lie in the horizontal plane; the others lie 0.47 Å⁻¹ above or below it,
just inside the slice. Between the peaks is the incoherent scattering of the crystal, which
follows the detector around as the crystal turns. An elastic neutron has its Q on the circle of
its sub-pulse, of radius ki through the origin, and the smallest ki is 2.34 Å⁻¹. The empty
region near the origin lies inside that circle at every angle of the scan, so no elastic neutron
reaches it.

## Making the figures

The GIF and the figure need McStas, so they are not made with the site. The scan starts from the
beam of [Diffraction (single-crystal)](diffraction.md), and runs it first if it is not there yet. To
run McStas and make them, run:

```bash
pixi run python -c "from mcdgs.diagnostics.trex.diffraction_scan import main; main()"
```

`main` runs the 31 angles, then saves the GIF and the figure to
`mcdgs_workspace/TRex/results/trex_diffraction_scan/`, or to the folder given as `out`. Running the
module, as `pixi run docs-diagnostics` does, only reduces the scan again, without McStas; with
`--simulate`, it runs `main`, McStas first:

```bash
pixi run python -m mcdgs.diagnostics.trex.diffraction_scan
```
