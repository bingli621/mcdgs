# Single-crystal magnon

`TRexWithRotatingMagnonCrystal`, in
[`mcdgs.diagnostics.trex.single_crystal_magnon`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/trex/single_crystal_magnon.py),
puts a crystal that scatters from its magnons on a goniometer and turns it about the vertical,
one angle at a time, as on [Diffraction scan](diffraction-scan.md). It reduces the scan to
S(Q, E) along (h 0 0), and to the (h 0 l) plane over a band of energy transfer, for each of the
15 sub-pulses and for all of them together. A powder magnon, as on
[Powder magnon (middle wavelength)](powder-magnon-middle.md), averages the dispersion over every
direction of Q. A crystal keeps it: each sub-pulse draws one sharp line in (Q, E), so the figures
show how far the resolution of each sub-pulse blurs it. The page runs at `lambda0` = 2 Å, in FF,
from the same beam as the powder magnon at 2 Å.

## The sample

The crystal is `crystal_magnon`, a `SpinWave_BCO`, in `samples/inelastic/single_crystal.py`. It is
a model, not a material: a body-centered cubic antiferromagnet, with the spins on the corners
opposite those on the body centers. Each spin $S$ is coupled by $J$ to its eight nearest
neighbors only, and an easy-axis anisotropy $D$ along z opens a gap. The magnon is

$$
\hbar\omega(\mathbf{Q}) = \sqrt{A^2 - \left(8JS \cos\frac{Q_x a}{2} \cos\frac{Q_y a}{2} \cos\frac{Q_z a}{2}\right)^2},
\qquad A = 8JS - 2D\left(S - \tfrac{1}{2}\right)
$$

With $a$ = 4 Å, $S$ = 2.5, $J$ = 0.75 meV and $D$ = −0.05 meV, $A$ = 15.2 meV. Along (h 0 0) the
band runs from a gap of 2.46 meV at every zone center, $Q_x = 2\pi n / a$ = 0, 1.57, 3.14,
4.71 Å⁻¹, ..., to 15.2 meV halfway between them. It lies within the incident energies of T-Rex
at 2 Å, as the band of the powder magnon does. With no field, the two branches of the
antiferromagnet are one.

| | |
| - | - |
| Crystal | a cylinder 10 mm across and 10 mm high, `SpinWave_BCO`, cubic, $a$ = 4 Å |
| Magnetic model | antiferromagnet (`FM=0`), $S$ = 2.5, $J$ = 0.75 meV, no other couplings, $D$ = −0.05 meV, no field |
| Temperature | 5 K |
| Orientation at omega = 0 | a along x, across the beam; c along z, the beam; b vertical |
| omega | 30° to 90°, in 61 steps of 1° |
| Scattering | each neutron that reaches it, once, from one magnon, into a window that covers the detector at every angle, `scan_window`; `SPLIT 2` |
| Detector | the banana detector, as for vanadium |

`SpinWave_BCO` aims its window in its own frame, which turns with omega. `scan_window` points it
at the middle of the detector when the crystal is at the middle of the scan, 60°, and widens it
by the 60° the scan spans, so at either end it still covers the whole detector.

### Where the intensity is

How strongly the crystal scatters from a magnon depends on Q, not only on its energy.
`SpinWave_BCO` weighs each magnon by

- **a coherence factor**, $2S\left[S\left(J(0) - J(\mathbf{Q})\right) - 2D\left(S - \tfrac{1}{2}\right)\right] / \hbar\omega$,
  with $J(\mathbf{Q}) = 8J \cos\frac{Q_x a}{2} \cos\frac{Q_y a}{2} \cos\frac{Q_z a}{2}$. At
  (h 0 l) with h + l odd, the antiferromagnetic zone centers, $J(\mathbf{Q}) = -J(0)$ and it is
  large. At h + l even, the nuclear zone centers, $J(\mathbf{Q}) = J(0)$, and only the anisotropy
  is left: at the gap the magnon of (2 0 0) is some 150 times weaker than that of (1 0 0).
- **a polarization factor**, $1 + Q_z^2 / Q^2$, the spins along z: 1 along (h 0 0), 2 along
  (0 0 l).
- **the Bose factor** of creating the magnon, $n + 1$. At 5 K, $k_B T$ = 0.43 meV, far below the
  gap, so it is 1, and the crystal scatters next to nothing at negative E.

`SpinWave_BCO.dispersion` and `SpinWave_BCO.intensity` give the energy and the weight of each
magnon as McStas computes them, so the model drawn over the figures is that of the simulation,
without the resolution of the instrument.

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/trex/single_crystal_magnon.py:instrument"
```
<!-- fmt:on -->

## The scan

`simulate` runs only the part from `sample_pos` to the detector, with `scan_from_arm` of
[`Simulation`](../../how-to/run-a-simulation.md), once per angle. Every angle starts from the beam
file of [Powder magnon (middle wavelength)](powder-magnon-middle.md): the neutrons at
`sample_pos` from 5e9 rays of the masked source, at 2 Å in FF. The beam before the sample does
not depend on the sample, so the run to the sample is shared. The scan holds some 30 GB of
neutrons per unit of `SPLIT`, one entry per angle.

## The reduction

`reduce_scan` reads the angles one at a time, so the scan never needs all its neutrons in memory.
Each angle is reduced as the vanadium is, with the sub-pulses of the run to the sample:

1. It leaves out the pixels within 5° of the beam, which see the direct beam past the beamstop.
2. `normalized_events` divides each neutron by the flux of its sub-pulse and by the solid angle
   of its pixel; times that solid angle, it is the fraction of the incident neutrons it stands
   for.
3. `scattered_fractions` divides each by its $k_f/k_i$, which the crystal scatters with, as on
   [Powder magnon (middle wavelength)](powder-magnon-middle.md#runs-and-reduction), so the
   neutrons sum to S(Q, E) itself.
4. `crystal_frame` turns their Q into the frame of the crystal at omega = 0, as on
   [Diffraction scan](diffraction-scan.md#the-reduction), so a magnon has the same Q at every
   angle.

The neutrons with $\lvert Q_y \rvert$ and $\lvert Q_z \rvert$ below 0.1 Å⁻¹ go into the cut along
Qx, in bins of 0.05 Å⁻¹ and 0.25 meV. Those with $\lvert Q_y \rvert$ below 0.1 Å⁻¹ and E from 9 to
11 meV go into the plane, in bins of 0.05 Å⁻¹ in Qx and in Qz. The histograms of all the angles
add up.

### The coverage

A bin is reached by more pixels, at more angles, in one part of the map than in another, so the
sum of the neutrons is not yet S(Q, E). `cut_coverage` and `plane_coverage`, in
`reduction/mdnorm.py`, do for the vector Q of a crystal what `q_e_coverage` does for the |Q| of a
powder, as MDNorm does. For each sub-pulse, each pixel sees every E of the arrival window, each at
its own Q: a trajectory through (Q, E), turned into the frame of the crystal at every angle of the
scan. Each bin collects the solid angle of every pixel times the length in E of its trajectory
inside the bin, over every angle, in sr meV. That counts every pixel the neutrons are kept from,
also those no neutron reached, which `detector_pixels` reads from the scan file.

The histogram of each sub-pulse divided by its coverage is its S(Q, E), per steradian and per
meV; a bin no trajectory crosses is white. The sub-pulses together are pooled as on
[Powder magnon (middle wavelength)](powder-magnon-middle.md#sq-e-of-all-the-sub-pulses-together):
the neutrons of all of them, divided by the flux times the coverage of each sub-pulse, summed.

## S(Q, E) along (h 0 0)

`plot_cuts_by_subpulse` draws the cut of each sub-pulse, from the highest Ei to the lowest, on one
linear color scale, in turbo, up to the 99th percentile of the covered bins: above it are a few
bins at the edge of the coverage, where one neutron over a sliver of coverage stands high. The
dashed white line is the dispersion of the model along (h 0 0), without resolution.

![S(Q, E) of the magnon crystal along (h 0 0) in each of the 15 sub-pulses in FF, Qx across and E up, from the highest Ei to the lowest, normalized by the coverage of each bin over the 61 angles of the scan, with the dispersion of the model as a dashed white line](figures/single-crystal-magnon/trex_single_crystal_magnon_subpulses_sqe.png)

The scan reaches Qx from −6 to about 0.9 Å⁻¹, and the white region below the band at each Ei is
the part of (Qx, E) the detector does not see at any angle. Over it, every sub-pulse follows the
dispersion:

- **The magnon is strong at (−1 0 0) and (−3 0 0), Qx = −1.57 and −4.71 Å⁻¹, and faint at
  (−2 0 0), Qx = −3.14 Å⁻¹.** These are the antiferromagnetic and the nuclear zone centers of
  [Where the intensity is](#where-the-intensity-is): the gap at (−2 0 0) is barely there in any
  sub-pulse. Along each branch the intensity falls from the antiferromagnetic zone center to the
  nuclear one.
- **The highest Ei, 47 to 36 meV, see the whole band but blur it**, most at its top, at 15 meV,
  where the line is about 2 meV wide. The 47.2 meV sub-pulse, in the tail of the source spectrum,
  is the noisiest.
- **The lower the Ei, the sharper the line**, down to a few bins wide from about 22 meV on, but
  the less of the band each sees: its arrival window stops at 0.8 Ei, 9.1 meV for the lowest,
  11.4 meV.
- **Faint lines off the dispersion** cross the maps of the lowest Ei, from 14.4 meV down. On the
  powder magnon at 2 Å the lowest Ei have frame overlap; whether these lines are that has not been
  checked yet.

Nothing lies at negative E: at 5 K the crystal annihilates next to no magnons.

## S(Q, E) along (h 0 0) of all the sub-pulses together

`plot_cut` draws the cut of all the sub-pulses pooled on the left. On the right is the model,
`model_cut`: the one-magnon S(Q, E) of `SpinWave_BCO.intensity`, a delta function in E at the
energy of the dispersion, averaged over each bin, its Qx and the slice of $\lvert Q_y \rvert$
and $\lvert Q_z \rvert$ below 0.1 Å⁻¹, without resolution. It is drawn over the bins the
simulation covers only, scaled to it by one factor, least squares over those bins, on the same
color scale.

![S(Q, E) of the magnon crystal along (h 0 0) of all the 15 sub-pulses of T-Rex together, at 2 Å in FF, Qx across and E up, the neutrons pooled and normalized by the flux times the coverage of every sub-pulse, beside the model in the same bins, without resolution and scaled by one factor, both with the dispersion of the model as a dashed white line](figures/single-crystal-magnon/trex_single_crystal_magnon_sqe.png)

The simulation and the model have the same pattern: bright Vs to the gap at (−1 0 0) and
(−3 0 0), a faint one at (−2 0 0), and the intensity fading along each branch towards it. The
simulation is the model blurred by the resolution: its line is a few bins wide where the model's
is one, and widest at the top of the band and on the steep branch near Qx = −1 Å⁻¹, where the
highest Ei contribute most. The scale factor, 1.74e-4, only brings the model, in the arbitrary
units of its weights, to the simulation: it is not a calibration.

## S(Q, E) in the (h 0 l) plane

`plot_planes_by_subpulse` draws the horizontal plane of the crystal, (Qx, Qz), summed from 9 to
11 meV, for each sub-pulse, on one color scale as above. In the plane, the magnon at 9 to 11 meV
is a ring about 0.35 Å⁻¹ in radius around each zone center (h 0 l); the dashed white lines are
the contours of the model at 9 and at 11 meV.

![S(Q, E) of the magnon crystal in the (h 0 l) plane from 9 to 11 meV in each of the 15 sub-pulses in FF, Qx across and Qz up, from the highest Ei to the lowest, normalized by the coverage of each bin over the 61 angles of the scan, with the contours of the model at 9 and 11 meV as dashed white lines](figures/single-crystal-magnon/trex_single_crystal_magnon_subpulses_plane.png)

The region each sub-pulse covers shrinks as its Ei falls, since a slower neutron reaches less of
Q at 10 meV. The rings at h + l odd, such as (−3 0 0), (−2 0 1) and (−1 0 0), are bright, those at
h + l even, such as (−2 0 0) and (−1 0 1), faint, as along (h 0 0); (0 0 1) is the brightest, by
the polarization factor. The rings of the highest Ei are broad and grainy, those of the lower Ei
sharp. As in the cut, the lowest Ei, from 14.4 meV down, show faint arcs that lie on no ring.

## S(Q, E) in the (h 0 l) plane of all the sub-pulses together

`plot_plane` draws the plane of all the sub-pulses pooled beside the model, `model_plane`,
averaged over each bin and per meV of the band from 9 to 11 meV, and scaled and drawn as for
the cut.

![S(Q, E) of the magnon crystal in the (h 0 l) plane from 9 to 11 meV of all the 15 sub-pulses of T-Rex together, at 2 Å in FF, Qx across and Qz up, the neutrons pooled and normalized by the flux times the coverage of every sub-pulse, beside the model in the same bins, without resolution and scaled by one factor, both with the contours of the model at 9 and 11 meV as dashed white lines](figures/single-crystal-magnon/trex_single_crystal_magnon_plane.png)

Together the sub-pulses cover the plane from Qx = −6 to 1.5 Å⁻¹ and Qz = −4.3 to 5.5 Å⁻¹, and
the rings stand where the model puts them, with the same pattern of bright and faint. In the
simulation they are thicker than the two contours, by the resolution, and the most at large
|Q|: the ring at (−3 0 −2) is smeared towards the edge of the coverage. A faint haze between the
rings, near (−2.5, 2.5) Å⁻¹, is the arcs of the lowest Ei. The scale factor here, 2.9e-4, is
fitted on its own, and does not compare with that of the cut.

## Making the figures

The figures need the scan, which needs McStas, so they are not made with the site. The scan
starts from the beam of [Powder magnon (middle wavelength)](powder-magnon-middle.md), and runs it
first if it is not there yet:

```console
pixi run python -c "from mcdgs.diagnostics.trex.single_crystal_magnon import main; main()"
```

This runs the 61 angles, then `analyze`, which writes `trex_single_crystal_magnon_subpulses_sqe.png`,
`trex_single_crystal_magnon_sqe.png`, `trex_single_crystal_magnon_subpulses_plane.png` and
`trex_single_crystal_magnon_plane.png` into the results folder. Running the module only reduces
the scan again, without McStas:

```console
pixi run python -m mcdgs.diagnostics.trex.single_crystal_magnon
```

That is what `pixi run docs-diagnostics` runs for this page, so the scan must already be in the
workspace.
