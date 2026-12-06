# Powder magnon

`LETPowderMagnon`, in
[`mcdgs.diagnostics.let.powder_magnon`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/let/powder_magnon.py),
puts a powder that scatters from one magnon branch on `sample_pos`, and draws S(Q, E) for each
of the 6 sub-pulses in one figure. The magnon spreads intensity across E and |Q|, and its band
has sharp edges, so the figure shows how each sub-pulse blurs a dispersive excitation over its
whole Q–E window. It follows [Powder magnon of CSPEC](../cspec/powder-magnon.md), with a magnon
scaled to the incident energies of LET.

The reduction and the figure are those of CSPEC and T-Rex. The parts the instruments share are
in [`mcdgs.diagnostics.powder_magnon`](../../reference/diagnostics.md).

## The sample

The powder is `powder_magnon`, an `Isotropic_Sqw`, in `samples/inelastic/powder.py`, as on CSPEC.
It reads a table of S(|Q|, E) that `write_magnon_sqw` writes. The magnon is that of a
simple-cubic ferromagnet with exchange $J$ between nearest neighbors, spins $S$ and an anisotropy
gap $\Delta$:

$$
\hbar\omega(\mathbf{q}) = \Delta + 4JS\,(3 - \cos q_x a - \cos q_y a - \cos q_z a)
$$

The sub-pulses of LET at the defaults have Ei from 45.9 to 0.86 meV, and the arrival window of
the sub-pulse of `ei`, 3.7 meV, reaches an energy transfer of 0.8 Ei = 3.0 meV. The magnon of
CSPEC, from 1 to 8 meV, is mostly out of that reach, so LET has its own. It keeps the cell of
CSPEC and T-Rex, $a$ = 4 Å, so the zone centers are at the same |Q|. With $\Delta$ = 0.3 meV and
$JS$ = 2.2/24 meV = 0.0917 meV, the band runs from the 0.3 meV gap at the zone center to 2.5 meV
at the zone corner, $(\pi/a)(1, 1, 1)$. A powder sees, at each |Q|, every wavevector of that
length. `write_magnon_sqw` averages the magnon over the directions of a Fibonacci lattice of the
sphere and smooths each row with a Gaussian of $\sigma$ = 0.005 meV. At small |Q| the powder band
is a narrow dispersive line, $\Delta + 2JS\,(\lvert Q \rvert a)^2$. At larger |Q| it is a band
between a lowest and a highest energy, `magnon_band`, with sharp edges.

| | |
| - | - |
| Sample | a solid cylinder 20 mm across and 10 mm high, `Isotropic_Sqw` |
| S(\|Q\|, E) | 0 to 10 Å⁻¹ in steps of 0.02 Å⁻¹, past the largest \|Q\| of LET, −2.53 to 2.53 meV in steps of 0.0025 meV, symmetric in E, each side of each row normalized to one magnon |
| Cross-sections | 5 b coherent per 64 Å³ cell, only the scale of the intensity; no absorption, no incoherent scattering |
| Taken as it is | `T=-1`: no detailed balance; `classical=0`, `norm=1`; the table holds both sides, so the magnon is annihilated as often as it is created, a Bose factor of 1 |
| Scattering | single scattering only (`order=1`), within `d_phi` = 59.5° of the horizontal plane, the height of the banana, 90% of the neutrons made to scatter (`p_interact=0.9`), each neutron sent through it 4 times (`SPLIT 4`) |
| The direct beam | absorbed by the powder, every neutron it does not scatter: the banana runs through 0°, and LET has no beamstop |
| Detector | the banana, from −40° to 140° |

The magnetic form factor and the polarization factor are left out, so the intensity does not
fall with |Q|. The two sides of E are equal, a Bose factor of 1, as on
[CSPEC](../cspec/powder-magnon.md#both-sides-of-e-with-a-bose-factor-of-1): any difference
between them comes from the instrument or the reduction, not from the sample.

`simulate` writes the table into the builds folder of the workspace, `sqw_path`, as
`let_powder_magnon.sqw`, apart from those of T-Rex and CSPEC, before it runs McStas.

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/let/powder_magnon.py:instrument"
```
<!-- fmt:on -->

## Runs and reduction

`simulate` runs the default control parameters, `ei` = 3.7 meV in the high-flux mode, with the
masked source, in the two parts of
[Diffraction (single-crystal)](diffraction.md#two-runs-split-at-the-sample):

1. **From the source to `sample_pos`**, with 1e9 rays, in 6 minutes.
2. **From that beam through `sample_monitor` and the powder to the banana**, in 7 seconds. Each
   neutron of the beam goes through the powder 4 times, which gives 1.78 million detector
   events.

`reduce_runs` is the reduction of [Diffraction (single-crystal)](diffraction.md#the-reduction):
the sub-pulses of `subpulse_timing` at `sample_monitor`, every pixel of the banana, the neutrons
of each sub-pulse divided by the solid angle of their pixel and by its flux, then `q_e_maps`,
S(Q, E) normalized by the coverage of each bin, in bins of 0.02 meV and 0.05 Å⁻¹. As on
[CSPEC](../cspec/powder-magnon.md#runs-and-reduction), `q_e_maps` divides each neutron by its
$k_f/k_i$, so the maps are S(Q, E) itself.

The sub-pulses of LET span a factor of 50 in Ei, against 2.6 on CSPEC, so maps over the arrival
window of the highest Ei, ±37 meV, would leave the band of 2.5 meV a thin stripe. The maps
span instead −3 to 3 meV and 0 to 4 Å⁻¹, `ENERGY_LIMIT` and `Q_LIMIT`, past the band and past
what the sub-pulse of `ei` reaches.

## S(Q, E)

`plot_magnon_maps` draws the 6 maps in two rows of three, from the highest Ei to the lowest, with `plot_q_e_maps`:
one linear color scale for all of them, up to the 98th percentile of the bins, white where the
sub-pulse cannot reach. Over each map, dashed white lines show the lowest and the highest energy
of the magnon at each |Q|, without resolution, at positive E and mirrored at negative E. How far
the intensity spreads past them is the resolution of that sub-pulse. The sample puts nothing
between the two bands nor beyond them, so whatever lies there comes from the instrument or the
reduction.

![S(Q, E) of the powder magnon in each of the 6 sub-pulses, |Q| across and E up, from the highest Ei to the lowest, over the energy gain and the energy loss, normalized by the coverage of each bin, with the edges of the band of the model as dashed white lines on both sides](figures/powder-magnon/let_powder_magnon_sqe.png)

The pattern is that of CSPEC, at the same |Q| and a smaller energy scale. At every zone center,
$\lvert Q \rvert = (2\pi/a)\sqrt{h^2 + k^2 + l^2}$ = 1.57, 2.22, 2.72, 3.14 Å⁻¹, the inner edge
drops back to the gap, and a dark V of little intensity rises from it. Between the Vs, bright
arches run across the band. At small |Q| the steep dispersion, from 0.3 meV to about 1 meV at
0.5 Å⁻¹, is the bright inner edge of the intensity: there the whole band is one narrow line, so
its intensity per meV is the highest of the map. The same pattern stands at negative E, upside
down.

- **Sub-pulse 0, at 45.9 meV, shows no band.** Its map holds only 3 meV on each side of the
  elastic line, 7 % of its Ei. Its elastic line is 2.1 meV wide (see
  [Elastic resolution](elastic-resolution.md)), as wide as the band of 2.2 meV, so it most likely
  blurs the band away. It has few neutrons, so the map is noise.
- **Sub-pulses 1 and 2, at 9.0 and 3.7 meV, see the whole band on both sides**, 1 up to
  |Q| = 4 Å⁻¹ and 2 up to about 3 Å⁻¹. Both draw the Vs, the arches and the gap sharply, 2 the
  sharpest.
- **Sub-pulses 3 to 5, at 2.0, 1.3 and 0.86 meV, see only the bottom of the band.** Their
  arrival windows stop at an energy transfer of ±0.8 Ei: ±1.6, ±1.0 and ±0.69 meV.

The two sides test the instrument against each other, since the sample scatters the same on
both. Inside the band, over the (|Q|, |E|) both sides reach and above 0.2 Å⁻¹, the mean S(Q, E)
of the gain side is 0.98, 0.97 and 0.95 of that of the loss side for sub-pulses 1, 2 and 3. The
absolute scale agrees between sub-pulses too: the loss side, summed over E at |Q| = 1, 1.4 and
2 Å⁻¹, is 1.05, 1.02 and 1.06 × 10⁻³ per steradian for sub-pulse 1, and 1.07, 1.10 and
1.11 × 10⁻³ for sub-pulse 2. Over the bins of the band that sub-pulses 2 and 3 both reach, the
mean of 3 is 1.01 that of 2.

The margins below are not one FWHM of the elastic line, as on CSPEC, but 3 % of Ei, at least
0.05 meV, from the edges of the band; they leave out |Q| below 0.2 Å⁻¹. They were chosen before
[Elastic resolution](elastic-resolution.md), where the FWHM is 3.0 % of Ei for sub-pulse 1 and
2.1 % for sub-pulse 2, so they are at least one FWHM for both.

- **Little between the bands, up to sub-pulse 3.** Between the two bands there is 2.1 % of the
  mean intensity of the band for sub-pulse 1, likely its resolution, wider than the margin of
  0.27 meV, and 0.1 % for 2 and 3.
- **Intensity past the gain band.** Beyond the outer edge of the band, the loss side holds
  0.2 % and 0.3 % of the band for sub-pulses 1 and 2, and the gain side 3.2 % and 1.5 %. As on
  CSPEC, it is most likely the resolution, which broadens with Ef, so the gain band is blurred
  more than the loss band.
- **Frame overlap from sub-pulse 3 into sub-pulses 4 and 5.** The band reaches 2.5 meV, more
  than the Ei of 3 to 5. A neutron of sub-pulse 3, at 2.0 meV, that loses 1.76 to 1.92 meV
  leaves with an Ef of 0.25 to 0.09 meV, slow enough to reach the banana in the arrival window
  of sub-pulse 4, which gives it the Ei of 4 and a wrong energy transfer, across the window.
  Where a millisecond of arrival time spans the fewest meV, at the energy-loss end of the
  window, these neutrons pile up: the top two rows of sub-pulse 4 are 17 times the mean of the
  0.5 meV below them, the red line along the top of its map. Its loss side is 4.5 times its
  gain side, and its band, over the bins sub-pulse 2 also reaches, 2.2 times that of 2. Between
  its bands lies 5.5 % of the intensity of the band.
- **Sub-pulse 5, the last at 0.86 meV, has frame overlap too.** Its top rows are 2.2 times the
  0.5 meV below, it has 8.6 % between the bands, and its gain side is 0.69 of its loss side.
  Past the loss band, at small |Q| where the band is lower than its window, it is as bright as
  the band.

McStas reports that 5.9 million of the 9.5 million neutrons that should scatter, 63 %, are
transmitted instead, because it finds no (|Q|, E) of the table that sends them towards the
banana: 3.5 % on CSPEC. Most likely they are those of the sub-pulses of low Ei, which cannot
lose the energy of most of the band; this has not been checked. It costs
statistics, not the scale: S(Q, E) of sub-pulse 3, whose Ei is below the top of the band, agrees
with that of sub-pulse 2 within 1 %.

## S(Q, E) of all the sub-pulses together

`combined_q_e_map` makes one map of all the sub-pulses, as on
[Powder magnon (short wavelength)](../trex/powder-magnon-short.md#sq-e-of-all-the-sub-pulses-together): it pools
the neutrons of every sub-pulse, then divides each bin by the flux times the coverage of each
sub-pulse, summed, rather than adding the maps above. `plot_combined_magnon_map` draws it on
the left, on the color scale of the maps of each sub-pulse. On the right is the model,
`magnon_powder_map`: the S(|Q|, E) of the powder, without resolution, in the same bins and
white where no sub-pulse reaches. Both have the edges of the band over them, dashed, and the
outline of the (|Q|, E) each Ei reaches, in solid white lines. Their color scales are their
own: the model is one magnon on each side, in 1/meV.

![S(Q, E) of the powder magnon of all the 6 sub-pulses of LET together, |Q| across and E up, the neutrons pooled and normalized by the flux times the coverage of every sub-pulse, with the edges of the band of the model as dashed white lines on both sides, beside the model in the same bins, where the sub-pulses reach, with the outline of the reach of each Ei as solid white lines](figures/powder-magnon/let_powder_magnon_combined_sqe.png)

Together the 6 sub-pulses cover the whole band, 0.3 to 2.5 meV on both sides, over the range
of the maps, 0 to 4 Å⁻¹. Bright ridges cross inside the band, where the energies of the magnon
over a sphere of |Q| pile up, and the map is brightest along the steep start of the band at small
|Q|. The frame overlap of sub-pulse 4 is in it: the red line on the loss side at 1 meV, from 0.5
to 1.1 Å⁻¹, lies on the top of the outline of its reach, the end of its window. Above about 3.7 Å⁻¹ and above the top of the band, fewer
sub-pulses reach, near the edge of their coverage, and the map is noisy there.

The ridges and the bright start of the band are those of the model, at the same |Q| and E, only
broadened by the resolution. The red line at 1 meV is not in the model: it comes from the
instrument, not the sample.

## Time-distance diagram

`plot_time_distance` draws the time-distance diagram of tof for one pulse, from `monitor6`, 1.5 m
before the sample, to the detector, for the neutrons that reach it. In tof the powder is an
inelastic sample: every neutron that reaches it loses an energy drawn uniformly over both sides
of the band of its S(|Q|, E), as on
[CSPEC](../cspec/powder-magnon.md#time-distance-diagram) (see
[Simulate the choppers with tof](../../how-to/simulate-the-choppers-with-tof.md)). So the diagram
shows every arrival time that the sample can give, not the intensities. tof colors each stretch
of a ray by its wavelength where it starts; the color scale spans the incident wavelengths and
3 Å more. A neutron that loses almost all its energy is slower than the end of the scale, dark
red.

![Time-distance diagram of LET with the powder magnon in tof, one pulse, from monitor6 to the detector: the 6 sub-pulses rise steeply to the sample, each in its own color, then fan out to the detector, the later ones widely, with dark red rays of the neutrons that lose almost all their energy crossing the fans of the next sub-pulses](figures/powder-magnon/let_powder_magnon_time_distance.png)

Sub-pulses 0 to 2 fan out little, since the band is small next to their Ei. From sub-pulse 3 on,
the band reaches the Ei: the neutrons that lose most of it leave the sample slowly, dark red,
and cross the fans of the next sub-pulses before the banana, the frame overlap of the S(Q, E)
maps. `sample_pos` and `sample_monitor` are at the same place, 25 m from the source, so their
labels overlap.

## Making the figures

```console
pixi run python -c "from mcdgs.diagnostics.let.powder_magnon import main; main()"
```

This runs McStas, then `analyze`, which writes `let_powder_magnon_sqe.png`,
`let_powder_magnon_combined_sqe.png` and
`let_powder_magnon_time_distance.png` into the results folder. `pixi run python -m
mcdgs.diagnostics.let.powder_magnon` only reduces the runs again, without McStas.
