# Diffraction (single-crystal)

`TRexWithLa2Ni7`, in
[`mcdgs.diagnostics.trex.diffraction`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/trex/diffraction.py),
puts the La2Ni7 crystal on `sample_pos` and reduces every neutron that reaches the banana
detector to its momentum transfer Q. It keeps every neutron in the arrival window of its
sub-pulse, whatever its energy transfer: the inelastic scattering is weak next to the Bragg
peaks, so the plane is a diffraction pattern. It uses the sub-pulses and incident energies of
[Incident energy](incident-energy.md), and the [reduction package](../../reference/reduction.md)
throughout. The result is the horizontal plane of Q, where each of the 15 sub-pulses draws its
own arc.

## The setup

`TRexWithLa2Ni7` is `TRex` with the crystal of `la2ni7` on `sample_pos`, with the beamstop and
the banana detector. Its control parameters are the defaults: mode `"FF"`, `lambda0` = 2 Å and
`rrm` = 18. It has the [masked source](masked-source.md), which emits only the neutrons the
choppers let through.

| | |
| - | - |
| Crystal | La2Ni7, P6₃/mmc, a = 5.0556 Å, c = 24.598 Å, a 5 mm cube with a 30′ mosaic |
| Orientation | c* along the beam; (1.357 1 0) in the horizontal plane, to the left of the beam |
| Scattering | Bragg reflections from the CIF, and incoherent scattering, single scattering only |
| `SPLIT` | 10: few neutrons reach a 5 mm crystal, so McStas repeats each one that does |
| Detector | the banana detector, 3 m from the sample, 0.625° by 16 mm pixels, 25° below the beam to 15° above |

## Two runs, split at the sample

The guides and choppers take nearly all the time of a run, and they do not depend on the sample.
So `simulate` runs McStas in two parts, with `run_to_arm` and `run_from_arm` of
[`Simulation`](../../how-to/run-a-simulation.md):

1. **From the source to `sample_pos`**: the beam that every diagnostic at 2 Å in FF with the
   bender out shares, `trex_beam_2A_ff_bender_out` of `beam_run` in `sample_runs`. It holds
   5e9 rays, those the [powder magnon at 2 Å](powder-magnon-middle.md) needs, which took
   6.7 minutes on 18 cores. Its folder holds the pre-sample and beamstop monitors, which come
   before `sample_pos` in beam order, and the beam at `sample_pos`, a beam file of 33,115,613
   neutrons. A diagnostic that finds it there, from the same instrument up to the sample, does
   not run it again. With the masked source nearly every ray reaches the sample: 1e10 rays of
   the plain source took about 10 minutes, for less than a fiftieth as many.
2. **From that beam through the crystal to the detector**: about ten seconds. It can run again,
   with another crystal or orientation, from the same beam.

The second part runs in the frame of `sample_pos`: the sample is the origin, z is the axis of
`arm_mc`, straight along the beam from the pre-sample monitor, y is up and x to the left of the
beam. That is the beam frame, so the positions need no change.

`reduce_runs` and `analyze` read the two runs again without McStas, so the reduction can change
without running it.

## The reduction

The reduction is shared with the other diagnostics with a sample, in `sample_runs`:

1. **The sub-pulses.** `subpulse_timing` finds the 15 sub-pulses at the pre-sample and beamstop
   monitors of the first part with `find_patches` and `subpulse_flight`, as on
   [Determine the incident energy](../../how-to/determine-the-incident-energy.md#several-sub-pulses). Each gets its Ei from the
   flight between the monitors, and the time it reaches the sample with `time_at_sample`.
2. **The neutrons.** `read_detector` reads the neutrons of the banana detector of the second
   part, by pixel. The second part has no source, so the incident beam is given by its direction, z.
3. **The windows.** `events_to_q_and_energy` gives each pixel and sub-pulse the arrival window
   of `arrival_window`, for an energy transfer from −0.8 Ei to 0.8 Ei, as on
   [Neutrons on sample](neutrons-on-sample.md#arrival-windows-at-the-detector). A neutron inside
   the window of a sub-pulse takes its Ei and its time at the sample, whatever its energy
   transfer within the window, and `QE_GRAPH` gives its Q = ki − kf, as (Qx, Qy, Qz).
4. **The normalization.** `normalized_events`, of the reduction package, divides each neutron
   by the solid angle of its pixel, from `pixel_solid_angle`, and by the intensity of its sub-pulse at the pre-sample
   monitor, its incoming flux. The intensity is then per incident neutron and per steradian,
   in 1/sr.

The pixels of the detector cover 4.4 × 10⁻⁵ to 5.9 × 10⁻⁵ sr each, the least at the top and the
bottom, which are furthest from the sample. Together they cover 2.09 sr, close to the
$\pi (\sin 15° + \sin 25°) = 2.14$ sr of the whole detector.

## The plane

![The intensity in (Qx, Qz) of the 15 sub-pulses, near the horizontal plane, on a log scale](figures/diffraction/trex_diffraction.png)

`plot_plane` keeps the neutrons near the horizontal plane, |Qy| < 0.5 Å⁻¹, sums them over Qy
and draws them in (Qx, Qz). The detector also sees reflections well above and below the plane,
and a sum over all Qy would put those in the plane too. The color scale is logarithmic, in
turbo, four decades deep below the highest bin beyond the direct beam, |Q| > 0.2 Å⁻¹. The
direct beam that passes the beamstop, at Q = 0, is far above the rest and takes the color of
the top.

- **The arcs.** Each sub-pulse has its own ki, from 2.34 to 4.77 Å⁻¹. Its elastic neutrons
  lie on a circle of radius ki through the origin, centered on ki along the beam, and the
  detector covers part of it: 15 arcs, one per sub-pulse. They are the incoherent scattering of
  the crystal.
- **The Bragg peaks.** Two columns of peaks, at Qx ≈ −2.5 and −3.8 Å⁻¹, are the reflections
  (−1 −1 l) and (−2 −1 l), at Qy = −0.22 and +0.39 Å⁻¹ in this orientation. Along each, a
  reflection lights up where the Ewald sphere of one sub-pulse crosses it: with 15 wavelengths,
  many l of each row are reached.
- **Nothing inside the arcs.** No neutron arrives
  [between the sub-pulses](neutrons-on-sample.md#between-the-sub-pulses), so every neutron on
  the detector belongs to the window of its own sub-pulse.

## The vertical planes

![The intensity in (Qy, Qz) of each of the 15 sub-pulses, summed over Qx, on one log scale](figures/diffraction/trex_diffraction_qy_qz.png)

`plot_vertical_planes` draws each sub-pulse on its own panel, in (Qy, Qz): Qz along the beam,
across, and Qy up. It sums the neutrons with |Qx| < 5 Å⁻¹, which is all of them, since the
detector reaches Qx from −4.9 to 2.8 Å⁻¹. The panels share their axes and one color scale,
logarithmic, in turbo, so their intensities compare directly. Its bottom is four decades below
the highest bin of any sub-pulse beyond the direct beam, as on [The plane](#the-plane), and its
top a tenth of that bin, so that the strong Bragg peaks reach the red end, not only the one bin.
The bins above the top take its color.

- **The reach of each sub-pulse.** Q = ki − kf, so a neutron scattered down has Qy up. The
  detector reaches 25° below the beam and 15° above, so each sub-pulse covers Qy from about
  $-k_i \sin 15°$ to $k_i \sin 25°$: from −1.2 to 2.0 Å⁻¹ for sub-pulse 0, and from −0.6 to
  1.0 Å⁻¹ for sub-pulse 14. Its reach in Qz shrinks with ki too, from 8.8 to 4.2 Å⁻¹.
- **The Bragg peaks in and out of the plane.** The two rows of [The plane](#the-plane) lie at
  Qy = −0.22 and +0.39 Å⁻¹, as lines of peaks across a panel, such as the row at +0.39 Å⁻¹ in
  sub-pulse 3. Above and below them, at |Qy| up to about 1.8 Å⁻¹, are the reflections out of
  the horizontal plane, which the slice |Qy| < 0.5 Å⁻¹ of [The plane](#the-plane) leaves out.
- **The direct beam** past the beamstop is at Q = 0, at the left of each panel, in the color
  of the top.

## The sub-pulses

`analyze` prints each sub-pulse: its Ei, its flux at the pre-sample monitor and the fraction of
its neutrons that reach the detector within its window. Split at |Q| = 0.2 Å⁻¹, as in the table,
that fraction is the direct beam past the beamstop, and the neutrons the crystal scatters:

| Sub-pulse | λi | Ei | Flux | Direct beam | Scattered |
| --------- | -- | -- | ---- | ----------- | --------- |
| 0 | 1.317 Å | 47.17 meV | 8.1e5 n/s | 1.7 % | 0.13 % |
| 1 | 1.418 Å | 40.71 meV | 2.0e6 n/s | 4.6 % | 0.34 % |
| 3 | 1.613 Å | 31.46 meV | 2.2e6 n/s | 9.4 % | 0.54 % |
| 7 | 2.000 Å | 20.45 meV | 1.7e6 n/s | 22.7 % | 0.35 % |
| 10 | 2.290 Å | 15.59 meV | 1.7e6 n/s | 36.6 % | 0.36 % |
| 14 | 2.683 Å | 11.36 meV | 4.5e5 n/s | 59.5 % | 0.03 % |

The direct beam past the beamstop grows with the wavelength, from 1.7 % to 60 %: the guides pass
the long wavelengths at larger angles, so their beam spreads more over the 3 m to the beamstop.
The crystal scatters 0.03 to 0.5 % of each sub-pulse into the detector.

## Making the figures

The figures need McStas, so they are not made with the site. To run McStas and make them, run:

```bash
pixi run python -c "from mcdgs.diagnostics.trex.diffraction import main; main()"
```

At its defaults, `main` runs the beam at `sample_pos` with seed 1 if it is not there yet, then the
part from it with seed 2, as for the figures here. It prints the sub-pulses and saves the figures to
`mcdgs_workspace/TRex/results/trex_diffraction/`, or to the folder given as `out`. Running the
module, as `pixi run docs-diagnostics` does, only reduces the runs again, without McStas; with
`--simulate`, it runs `main`, McStas first:

```bash
pixi run python -m mcdgs.diagnostics.trex.diffraction
```
