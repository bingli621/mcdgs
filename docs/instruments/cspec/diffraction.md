# Diffraction (single-crystal)

`CSPECWithLa2Ni7`, in
[`mcdgs.diagnostics.cspec.diffraction`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/cspec/diffraction.py),
puts the La2Ni7 crystal on `sample_pos` and reduces every neutron that reaches the detector
panels to its momentum transfer Q. It keeps every neutron in the arrival window of its
sub-pulse, whatever its energy transfer: the inelastic scattering is weak next to the Bragg
peaks, so the plane is a diffraction pattern. The result is the horizontal plane of Q, where
each of the 14 sub-pulses draws its own arc. It follows
[Diffraction (single-crystal) of T-Rex](../trex/diffraction.md), with the same crystal in the same orientation,
and uses the sub-pulses and incident energies of [Incident energy](incident-energy.md) and the
[reduction package](../../reference/reduction.md) throughout.

## The setup

`CSPECWithLa2Ni7` is `CSPEC` with the crystal of `la2ni7` on `sample_pos` and the detector
panels. Its control parameters are the defaults: `lambda0` = 3 Å, `nu_mc` = 224 Hz, `n` = 1 and
`t0_offset` = 1.7 ms. It has the [masked source](masked-source.md), and `mc_monitor` has time
bins of 5 µs, as on [Incident energy](incident-energy.md#the-setup), to time each sub-pulse.

| | |
| - | - |
| Crystal | La2Ni7, P6₃/mmc, a = 5.0556 Å, c = 24.598 Å, a 5 mm cube with a 30′ mosaic |
| Orientation | c* along the beam; (1.357 1 0) in the horizontal plane, to the left of the beam |
| Scattering | Bragg reflections from the CIF, and incoherent scattering, single scattering only |
| `SPLIT` | 10: few neutrons reach a 5 mm crystal, so McStas repeats each one that does |
| Detector | the twelve flat panels, 3.5 m from the sample, from −31.5° to 143.8° from the beam and 1.75 m above and below it |

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/cspec/diffraction.py:instrument"
```
<!-- fmt:on -->

## Two runs, split at the sample

As on [T-Rex](../trex/diffraction.md#two-runs-split-at-the-sample), `simulate` runs McStas in two
parts, with `run_to_arm` and `run_from_arm` of
[`Simulation`](../../how-to/run-a-simulation.md):

1. **From the source to `sample_pos`**: `cspec_beam_3A`, the beam every CSPEC diagnostic at 3 Å
   shares, 5e9 rays from the masked source, as on
   [Elastic resolution](elastic-resolution-incoherent-short.md#two-runs-split-at-the-sample). Its
   folder holds `mc_monitor` and the beam at `sample_pos`.
2. **From that beam through the crystal to the panels.** 1,595,540 neutrons reach them, on all
   but two of the 98,304 pixels. It can run again, with another crystal or orientation, from the same beam.

The second part runs in the frame of `sample_pos`: the sample is the origin, z is along the
beam, y is up and x to the left of the beam. `reduce_runs` and `analyze` read the two runs again
without McStas.

## The reduction

The reduction is shared with the [elastic resolution](elastic-resolution-incoherent-short.md), in
`cspec.sample_runs`:

1. **The sub-pulses.** `subpulse_timing` finds the 14 sub-pulses at `mc_monitor` of the first
   part. CSPEC has no beamstop monitor, so each gets its Ei from its flight from the source to
   `mc_monitor` alone, leaving the source at `t0_offset`, as on
   [Incident energy](incident-energy.md#how-ei-is-calculated), and the time it reaches the
   sample from the flight on, with `time_at_sample`.
2. **The neutrons.** `read_detector` reads the neutrons of the twelve panels of the second part,
   by pixel. Every pixel is kept: CSPEC has no beamstop, and the direct beam passes between the
   two panels nearest to it.
3. **The windows.** `events_to_q_and_energy` gives each pixel and sub-pulse the arrival window
   of `arrival_window`, for an energy transfer from −0.8 Ei to 0.8 Ei, as on
   [Neutrons on sample](neutrons-on-sample.md#arrival-windows-at-the-detector). A neutron inside
   the window of a sub-pulse takes its Ei and its time at the sample, whatever its energy
   transfer within the window, and `QE_GRAPH` gives its Q = ki − kf, as (Qx, Qy, Qz).
4. **The normalization.** `normalized_events` divides each neutron by the solid angle of its
   pixel, from `pixel_solid_angle`, and by the intensity of its sub-pulse at `mc_monitor`, its
   incoming flux. The intensity is then per incident neutron and per steradian, in 1/sr.

## The plane

![The intensity in (Qx, Qz) of the 14 sub-pulses, near the horizontal plane, on a log scale](figures/diffraction/cspec_diffraction.png)

`plot_plane` keeps the neutrons near the horizontal plane, |Qy| < 0.5 Å⁻¹, sums them over Qy and
draws them in (Qx, Qz), as on [T-Rex](../trex/diffraction.md#the-plane): a log scale in turbo,
below the highest bin beyond |Q| = 0.2 Å⁻¹. The scale is two decades deep, two fewer than on
T-Rex. No direct beam reaches the panels: CSPEC has no beamstop, and the beam passes through the
gap of ±4° between the two panels closest to it. The highest bin is a Bragg peak, (−1 −1 6) of
sub-pulse 0, about 3 per (0.02 Å⁻¹)². The arcs meet near the origin at about 0.12, and the
incoherent arcs elsewhere are about 0.005, under the bottom of the scale: a deeper scale would
lift them into cyan and green. With two they are dark blue, as on T-Rex, and the Bragg peaks and
the meeting of the arcs stand out above them. A bin below the bottom of the
scale takes its color.

- **The arcs.** Each sub-pulse has its own ki, from 1.66 to 2.69 Å⁻¹. Its elastic neutrons lie
  on a circle of radius ki through the origin, centered on ki along the beam, and the panels
  cover part of it: 14 arcs, one per sub-pulse, the incoherent scattering of the crystal. Most
  of the panels are on one side of the beam, at x > 0, which gives Qx < 0. On the other side,
  from −31.5° to −4°, the arcs reach Qx up to 1.4 Å⁻¹. No pixel lies within 4° of the beam, so
  the arcs stop short of the origin.
- **Brightest near the origin, but not more intense.** All the arcs meet at the origin, so a bin
  of Q at small |Q| sums the pixels of many sub-pulses. Per steradian, the incoherent
  scattering is about the same at every angle, about 1.1 × 10⁴ n/s per steradian from 5° to
  125°, away from the Bragg peaks.
- **The Bragg peaks.** The strongest in the plane lie in one column at Qx ≈ −2.5 Å⁻¹, at
  Qz ≈ 1.5, 2.0, 2.55, 3.05 and 3.55 Å⁻¹: the reflections (−1 −1 l), as on T-Rex, with l = 6 to 14
  in steps of 2, which are 2c* = 0.51 Å⁻¹ apart. Each lights up where the Ewald sphere of one sub-pulse crosses it.
  The column (−2 −1 l) of T-Rex, at Qx ≈ −3.8 Å⁻¹, is out of reach: $|Q_x| = k_f \sin 2\theta$ is at most $k_i$,
  and no sub-pulse has ki above 2.7 Å⁻¹.
- **Nothing inside the arcs.** No neutron arrives
  [between the sub-pulses](neutrons-on-sample.md#between-the-sub-pulses), so every neutron on
  the panels belongs to the window of its own sub-pulse.

## The vertical planes

![The intensity in (Qy, Qz) of each of the 14 sub-pulses, summed over Qx, on one log scale](figures/diffraction/cspec_diffraction_qy_qz.png)

`plot_vertical_planes` draws each sub-pulse on its own panel, in (Qy, Qz), summed over
|Qx| < 5 Å⁻¹, as on [T-Rex](../trex/diffraction.md#the-vertical-planes): Qz along the beam,
across, and Qy up, with one color scale for all the panels. As on T-Rex, its bottom is four
decades below the highest bin, and its top a tenth of that bin, so that the strong Bragg peaks
reach the red end. The bottom is two decades lower than on [The plane](#the-plane): summed over
Qx, the map takes in the reflection above the plane of sub-pulse 11, and that reflection is the
highest bin.

- **The reach of each sub-pulse.** The panels reach 1.75 m above and below the beam at 3.5 m,
  26.6° at their middle, so each sub-pulse covers Qy from about $-k_i \sin 26.6°$ to
  $k_i \sin 26.6°$, symmetric, unlike on T-Rex: ±1.22 Å⁻¹ for sub-pulse 0 and ±0.74 Å⁻¹ for
  sub-pulse 13. Its reach in Qz shrinks with ki, from 4.9 to 3.0 Å⁻¹.
- **The Bragg peaks in and out of the plane.** The row (−1 −1 l) of [The plane](#the-plane) is
  at Qy = −0.22 Å⁻¹, in sub-pulses 0 to 2. The other peaks lie out of the horizontal plane, at
  Qy ≈ 0.6 and −0.8 Å⁻¹, which the slice |Qy| < 0.5 Å⁻¹ of [The plane](#the-plane) leaves out.
  The strongest, in sub-pulse 11 at (Qy, Qz) ≈ (0.60, 2.80) Å⁻¹, is the reflection that takes
  most of what that sub-pulse scatters, as in [The sub-pulses](#the-sub-pulses). The next, in
  sub-pulse 9 at (0.60, 3.06) Å⁻¹, takes almost half of what sub-pulse 9 scatters.
- **Sub-pulse 13** is brighter than the others, with fewer neutrons. Its flux at `mc_monitor` is
  about 20 times lower than that of sub-pulse 12, so each of its neutrons carries about 20 times
  the weight per incident neutron.
- **No direct beam.** It passes through the gap between the two panels closest to it, so
  nothing marks Q = 0, unlike on T-Rex.

## The sub-pulses

`analyze` prints each sub-pulse: its Ei, its flux at `mc_monitor` and the fraction of its
neutrons that the crystal scatters into the panels within its window. Some of them:

| Sub-pulse | λi | Ei | Flux | Scattered |
| --------- | -- | -- | ---- | --------- |
| 0 | 2.331 Å | 15.05 meV | 2.7e6 n/s | 0.071 % |
| 6 | 3.000 Å | 9.09 meV | 7.1e6 n/s | 0.051 % |
| 9 | 3.334 Å | 7.36 meV | 6.4e6 n/s | 0.119 % |
| 11 | 3.557 Å | 6.46 meV | 5.4e6 n/s | 0.127 % |
| 12 | 3.669 Å | 6.08 meV | 4.0e6 n/s | 0.035 % |
| 13 | 3.780 Å | 5.73 meV | 1.9e5 n/s | 0.038 % |

The crystal scatters 0.035 to 0.071 % of each sub-pulse into the panels, except sub-pulses 9 and
11, 0.119 and 0.127 %. Each sends much of what it scatters into one Bragg reflection above the
plane, which the slice of the plane leaves out: 45 % for sub-pulse 9, at
(Qx, Qy, Qz) ≈ (−1.33, 0.62, 3.06) Å⁻¹ and 2θ ≈ 129°, and 79 % for sub-pulse 11, at
(−1.29, 0.62, 2.81) Å⁻¹ and 2θ ≈ 126°.
On T-Rex the crystal scatters 0.03 to 0.5 % of each sub-pulse. One likely reason is the beam:
at the sample of CSPEC it is about 20 mm wide and 47 mm high (FWHM), against 21 mm by 26 mm on
T-Rex, so the 5 mm cube catches a smaller part of it. This has not been checked.

## Making the figures

The figures need McStas, so they are not made with the site. To run McStas and make them, run:

```bash
pixi run python -c "from mcdgs.diagnostics.cspec.diffraction import main; main()"
```

At its defaults, `main` runs the beam at `sample_pos` with seed 1 if it is not there yet, then the
part from it with seed 2, as for the figures here. It prints the sub-pulses and saves the figures to
`mcdgs_workspace/CSPEC/results/cspec_diffraction/`, or to the folder given as `out`. Running the
module, as `pixi run docs-diagnostics` does, only reduces the runs again, without McStas; with `--simulate`, it runs `main`, McStas first:

```bash
pixi run python -m mcdgs.diagnostics.cspec.diffraction
```
