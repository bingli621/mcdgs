# Diffraction (single-crystal)

`LETWithLa2Ni7`, in
[`mcdgs.diagnostics.let.diffraction`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/let/diffraction.py),
puts the La2Ni7 crystal on `sample_pos` and reduces every neutron that reaches the banana
detector to its momentum transfer Q. It keeps every neutron in the arrival window of its
sub-pulse, whatever its energy transfer: the inelastic scattering is weak next to the Bragg
peaks, so the plane is a diffraction pattern. The result is the horizontal plane of Q, where
each of the 6 sub-pulses draws its own arc. It follows
[Diffraction (single-crystal) of CSPEC](../cspec/diffraction.md), with the same crystal in the
same orientation, and uses the sub-pulses of [Neutrons on sample](neutrons-on-sample.md) and the
[reduction package](../../reference/reduction.md) throughout.

## The setup

`LETWithLa2Ni7` is `LET` with the crystal of `la2ni7` on `sample_pos` and the banana detector.
Its control parameters are the defaults: `ei` = 3.7 meV, the high-flux mode, with the
resolution disks at 200 Hz and the whole band of 0.1 to 10 Å. It has the
[masked source](masked-source.md).

| | |
| - | - |
| Crystal | La2Ni7, P6₃/mmc, a = 5.0556 Å, c = 24.598 Å, a 5 mm cube with a 30′ mosaic |
| Orientation | c* along the beam; (1.357 1 0) in the horizontal plane, to the left of the beam |
| Scattering | Bragg reflections from the CIF, and incoherent scattering, single scattering only |
| `SPLIT` | 10: few neutrons reach a 5 mm crystal, so McStas repeats each one that does |
| The direct beam | absorbed by the crystal, every neutron it does not scatter, as by the vanadium of LET_vanad.instr: the banana runs through 0°, and LET has no beamstop |
| Detector | the banana, 3.5 m from the sample, from −40° to 140° from the beam and 2 m above and below it, in 295 × 136 pixels |

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/let/diffraction.py:instrument"
```
<!-- fmt:on -->

## Two runs, split at the sample

As on [CSPEC](../cspec/diffraction.md#two-runs-split-at-the-sample), `simulate` runs McStas in
two parts, with `run_to_arm` and `run_from_arm` of
[`Simulation`](../../how-to/run-a-simulation.md):

1. **From the source to `sample_pos`**, with 1e9 rays from the masked source. Its folder holds
   the beam at `sample_pos`.
2. **From that beam through `sample_monitor` and the crystal to the banana.** 309,179 neutrons
   reach it. It can run again, with another crystal or orientation, from the same beam.

The second part runs in the frame of `sample_pos`: the sample is the origin, z is along the
beam, y is up and x to the left of the beam. `reduce_runs` and `analyze` read the second part
again without McStas.

## The reduction

The reduction is in `let.sample_runs`, and needs only the second part:

1. **The sub-pulses.** `sample_monitor` comes after `sample_pos` and before the crystal, so the
   second part records the beam that reaches the crystal. `subpulse_timing` finds the 6
   sub-pulses there, as on [Neutrons on sample](neutrons-on-sample.md#arrival-windows-at-the-detector).
   Each gets its Ei from its flight from the source, leaving it at `pha_offset`, and the time it
   reaches the sample, `time_at_sample`, from `sample_monitor` itself, at the sample.
2. **The neutrons.** `read_detector` reads the neutrons of the banana, by pixel. Every pixel is
   kept: the crystal absorbs the direct beam.
3. **The windows.** `events_to_q_and_energy` gives each pixel and sub-pulse the arrival window
   of `arrival_window`, for an energy transfer from −0.8 Ei to 0.8 Ei. A neutron inside the
   window of a sub-pulse takes its Ei and its time at the sample, whatever its energy transfer
   within the window, and `QE_GRAPH` gives its Q = ki − kf, as (Qx, Qy, Qz).
4. **The normalization.** `normalized_events` divides each neutron by the solid angle of its
   pixel, from `pixel_solid_angle`, and by the intensity of its sub-pulse at `sample_monitor`,
   its incoming flux. The intensity is then per incident neutron and per steradian, in 1/sr.

## The plane

![The intensity in (Qx, Qz) of the 6 sub-pulses, near the horizontal plane, on a log scale](figures/diffraction/let_diffraction.png)

`plot_plane` keeps the neutrons near the horizontal plane, |Qy| < 0.5 Å⁻¹, sums them over Qy and
draws them in (Qx, Qz), as on [CSPEC](../cspec/diffraction.md#the-plane): a log scale in turbo,
four decades deep below the highest bin beyond |Q| = 0.2 Å⁻¹. That bin, about 0.03 per
(0.02 Å⁻¹)², is where the arcs meet near the origin. No direct beam reaches the banana, though
it passes through 0°: the crystal absorbs it.

- **The arcs.** Each sub-pulse has its own ki, from 4.70 Å⁻¹ at 45.9 meV to 0.64 Å⁻¹ at
  0.86 meV. Its elastic neutrons lie on a circle of radius ki through the origin, centered on ki
  along the beam, and the banana covers 180° of it: 6 arcs, one per sub-pulse, the incoherent
  scattering of the crystal. Most of the banana is on the left of the beam, at x > 0, which gives
  Qx < 0. On the right, from −40° to 0°, the arcs reach Qx up to 3 Å⁻¹ for sub-pulse 0.
- **Sub-pulses 2 to 5 cover small Q, and sub-pulse 0 a large one.** The ki of LET span a factor
  of 7, against 1.6 on CSPEC. The arcs of 2 to 5, below ki = 1.34 Å⁻¹, crowd within
  |Q| < 2.7 Å⁻¹, while that of sub-pulse 0, at 45.9 meV, reaches |Q| = 8.8 Å⁻¹. It is speckled:
  it has the fewest neutrons of all but one, 18,046, the weakest flux at the sample but one,
  3.5 × 10³ n/s, and spreads them over the longest arc.
- **Per steradian, the incoherent scattering is flat in angle**, and weaker the longer the
  wavelength: see [The incoherent scattering](#the-incoherent-scattering).
- **Few Bragg peaks in the plane.** The strongest, at (Qx, Qz) ≈ (−3.8, 1.65) and (−3.85,
  2.05) Å⁻¹, are of sub-pulse 0, the only one with a ki large enough to reach
  |Qx| ≈ 3.8 Å⁻¹, where [T-Rex](../trex/diffraction.md#the-plane) has its column (−2 −1 l):
  $|Q_x| = k_f \sin 2\theta$ is at most about $k_i$. Their bins, about 0.01, are under that of
  the meeting of the arcs. The column (−1 −1 l) of T-Rex and CSPEC, at Qx ≈ −2.5 Å⁻¹, is
  within the reach of sub-pulse 0 too, but its Ewald sphere crosses none of it.
- **Nothing inside the arcs.** The windows do not overlap, and no neutron arrives between the
  sub-pulses, so every neutron on the banana belongs to the window of its own sub-pulse.

## The vertical planes

![The intensity in (Qy, Qz) of each of the 6 sub-pulses, summed over Qx, on one log scale](figures/diffraction/let_diffraction_qy_qz.png)

`plot_vertical_planes` draws each sub-pulse on its own panel, in (Qy, Qz), summed over
|Qx| < 5 Å⁻¹, as on [CSPEC](../cspec/diffraction.md#the-vertical-planes): Qz along the beam,
across, and Qy up, with one color scale for all the panels, four decades deep, its top a tenth
of the highest bin.

- **The reach of each sub-pulse.** The banana reaches 2 m above and below the beam at 3.5 m,
  29.7° at its middle, so each sub-pulse covers Qy from about $-k_i \sin 29.7°$ to
  $k_i \sin 29.7°$, symmetric: ±2.3 Å⁻¹ for sub-pulse 0 and ±0.32 Å⁻¹ for sub-pulse 5. Its reach
  in Qz, $k_i (1 - \cos 140°)$, shrinks with ki, from 8.3 Å⁻¹ to 1.1 Å⁻¹.
- **The Bragg peaks of sub-pulse 0.** At 45.9 meV, it lights up a dozen reflections in and out
  of the plane, up to Qy ≈ ±1.8 Å⁻¹ and Qz ≈ 7.7 Å⁻¹. None takes much of what it scatters: the
  strongest, at (Qx, Qy, Qz) ≈ (−3.87, 1.79, 6.67) Å⁻¹ and 2θ ≈ 115°, 3 %.
- **One reflection in sub-pulse 1.** The bright spot at the far edge of sub-pulse 1, at
  (Qx, Qy, Qz) ≈ (−1.31, 0.62, 3.57) Å⁻¹ and 2θ ≈ 136°, out of the slice of
  [The plane](#the-plane), takes 43 % of what that sub-pulse scatters into the banana. It is a
  reflection with l = 14, Qz = 14 c*, and the same (Qx, Qy), of length a* = 1.44 Å⁻¹, as the
  one that takes 80 % of sub-pulse 11 on [CSPEC](../cspec/diffraction.md#the-sub-pulses), with
  l = 11 there.
- **No Bragg peak in sub-pulses 2 to 5.** Their Ewald spheres, ki below 1.34 Å⁻¹, cross no
  reflection of this orientation: they show only the incoherent scattering, brightest at the
  smallest Qz, the smallest 2θ, where many pixels fall into each bin.

## The sub-pulses

`analyze` prints each sub-pulse: its Ei, its flux at `sample_monitor` and the fraction of its
neutrons that the crystal scatters into the banana within its window:

| Sub-pulse | λi | Ei | Flux | Neutrons | Scattered |
| --------- | -- | -- | ---- | -------- | --------- |
| 0 | 1.336 Å | 45.87 meV | 3.5e3 n/s | 18,046 | 0.054 % |
| 1 | 3.018 Å | 8.98 meV | 2.6e4 n/s | 128,289 | 0.077 % |
| 2 | 4.702 Å | 3.70 meV | 1.8e4 n/s | 92,850 | 0.039 % |
| 3 | 6.385 Å | 2.01 meV | 9.1e3 n/s | 42,410 | 0.032 % |
| 4 | 8.068 Å | 1.26 meV | 4.6e3 n/s | 18,977 | 0.026 % |
| 5 | 9.752 Å | 0.86 meV | 2.4e3 n/s | 8,607 | 0.021 % |

The crystal scatters 0.02 to 0.05 % of each sub-pulse into the banana, except sub-pulse 1,
0.077 %, of which the one reflection above the plane takes 43 %. Without it, sub-pulse 1 would
scatter about 0.044 %, in line with the others. The fraction falls with the wavelength, as the
incoherent scattering does, in [The incoherent scattering](#the-incoherent-scattering). The
sub-pulses and their fluxes are those of the masked source on [Masked source](masked-source.md),
at the same `sample_monitor`.

## The incoherent scattering

Away from the Bragg peaks, the crystal scatters the same per steradian at every angle the banana
covers, within each sub-pulse: within about 10 %, from −35° to 140°, in bands of 20° to 30°. Sub-pulse 1
is the exception from 120° to 140°, where its one reflection is. The level falls with the
wavelength, from 2.2 × 10⁻⁴ per incident neutron and per steradian for sub-pulse 0 to
0.89 × 10⁻⁴ for sub-pulse 5. The incoherent cross section does not depend on the wavelength; the
attenuation in the crystal does. cif2hkl gives the cell, 544.5 Å³, an absorption cross section
of 197.5 b at 1.798 Å, which grows as λ, and an incoherent one of 154.6 b. Over a path of 5 mm
through the cube, in and out, the transmission $e^{-\mu L}$, with

$$
\mu = \frac{1}{V}\left(\sigma_\mathrm{abs}\,\frac{\lambda}{1.798\ \text{Å}} + \sigma_\mathrm{inc}\right),
$$

follows the level closely, relative to sub-pulse 1:

| Sub-pulse | λi | $\mu$ | $e^{-\mu L}$, relative | The level, relative |
| --------- | -- | ----- | ----------------------- | ------------------- |
| 0 | 1.336 Å | 0.55 cm⁻¹ | 1.18 | 1.18 |
| 1 | 3.018 Å | 0.89 cm⁻¹ | 1 | 1 |
| 2 | 4.702 Å | 1.23 cm⁻¹ | 0.84 | 0.87 |
| 3 | 6.385 Å | 1.57 cm⁻¹ | 0.71 | 0.72 |
| 4 | 8.068 Å | 1.91 cm⁻¹ | 0.60 | 0.60 |
| 5 | 9.752 Å | 2.25 cm⁻¹ | 0.51 | 0.48 |

The path of 5 mm is a rough mean, and the level of sub-pulse 0 holds some of its Bragg peaks, so
the agreement is an estimate, not a fit. A larger crystal would show the attenuation more.

## Making the figures

The figures need McStas, so they are not made with the site. To run McStas and make them, run:

```bash
pixi run python -c "from mcdgs.diagnostics.let.diffraction import main; main()"
```

At its defaults, `main` runs the beam at `sample_pos`, 1e9 rays from the masked source with seed 1,
if it is not there yet, then the part from it with seed 2, as for the figures here. It prints the
sub-pulses and saves the figures to `mcdgs_workspace/LET/results/let_diffraction/`, or to the folder
given as `out`. Running the module, as `pixi run docs-diagnostics` does, only reduces the runs
again, without McStas; with `--simulate`, it runs `main`, McStas first:

```bash
pixi run python -m mcdgs.diagnostics.let.diffraction
```
