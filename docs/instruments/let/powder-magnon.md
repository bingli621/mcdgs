# Powder magnon

`LETPowderMagnon`, in
[`mcdgs.diagnostics.let.powder_magnon`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/let/powder_magnon.py),
puts a powder that scatters from one magnon branch on `sample_pos`, and elastically too, on the
Bragg rings of its cell and incoherently, and draws S(Q, E) for each of the 6 sub-pulses in one
figure. The magnon spreads intensity across E and |Q|, and its band has sharp edges, so the
figure shows how each sub-pulse blurs a dispersive excitation over its whole Q–E window, beside
its elastic line. It follows [Powder magnon of CSPEC](../cspec/powder-magnon.md), with a magnon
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
| S(\|Q\|, E) | 0 to 10 Å⁻¹ in steps of 0.02 Å⁻¹, past the largest \|Q\| of LET, −2.53 to 2.53 meV in steps of 0.0025 meV, symmetric in E, each side of each row normalized to one magnon; the Bragg rings of the cell at E = 0 |
| Cross-sections | 5 b coherent and 1 b incoherent per 64 Å³ cell, only the scale of the intensity; no absorption |
| Taken as it is | `T=-1`: no detailed balance; `classical=0`, `norm=1`; the table holds both sides, so the magnon is annihilated as often as it is created, a Bose factor of 1 |
| Scattering | single scattering only (`order=1`), within `d_phi` = 59.5° of the horizontal plane, the height of the banana, 90% of the neutrons made to scatter (`p_interact=0.9`), each neutron sent through it 4 times (`SPLIT 4`) |
| The direct beam | absorbed by the powder, every neutron it does not scatter: the banana runs through 0°, and LET has no beamstop |
| Detector | the banana, from −40° to 140° |

The magnetic form factor and the polarization factor are left out, so the intensity does not
fall with |Q|. The two sides of E are equal, a Bose factor of 1, as on
[CSPEC](../cspec/powder-magnon.md#both-sides-of-e-with-a-bose-factor-of-1): any difference
between them comes from the instrument or the reduction, not from the sample.

As on CSPEC and T-Rex, the table holds the Bragg rings of the cell at E = 0, and the powder
scatters incoherently with `sigma_inc` = 1 b, elastic and the same in every direction: see
[Bragg rings and the incoherent line](../trex/powder-magnon-middle.md#bragg-rings-and-the-incoherent-line)
of T-Rex. The cell is the same, so are the rings: at the zone centers, 1.57, 2.22, 2.72,
3.14 Å⁻¹, ..., where the band comes down to the gap.

The magnon is `MAGNON_2P5_MEV` of [`mcdgs.diagnostics.magnon`](../../reference/diagnostics.md),
which has the magnons of every page and the powder that scatters them, `magnon_sample`. `simulate`
writes its table into the inputs folder of the workspace, as `let_powder_magnon.sqw`, before it runs
McStas.

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/magnon.py:sample"

--8<-- "src/mcdgs/diagnostics/let/powder_magnon.py:instrument"
```
<!-- fmt:on -->

## Runs and reduction

`simulate` runs the default control parameters, `ei` = 3.7 meV in the high-flux mode, with the
masked source, in the two parts of
[Diffraction (single-crystal)](diffraction.md#two-runs-split-at-the-sample):

1. **From the source to `sample_pos`**, with 1e9 rays, in 3 minutes.
2. **From that beam through `sample_monitor` and the powder to the banana**, in 7 seconds. Each
   neutron of the beam goes through the powder 4 times. The beam at `sample_pos` does not depend
   on the sample, so it is the one every diagnostic of LET at its defaults shares,
   `let_beam_3.7meV`: `simulate` makes it only if it is not there yet, and otherwise runs only
   this part.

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
one linear color scale for all of them, white where the sub-pulse cannot reach. The scale is set
by the magnon: it reaches the 98th percentile of the bins at |E| of the gap, 0.3 meV, or more,
so the elastic line, far brighter, saturates. Over each map, dashed white lines show the lowest
and the highest energy of the magnon at each |Q|, without resolution, at positive E and mirrored
at negative E. How far the intensity spreads past them is the resolution of that sub-pulse.
Between the two bands the sample puts only its elastic line, at E = 0, and nothing beyond them,
so whatever else lies there comes from the instrument or the reduction.

![S(Q, E) of the powder magnon in each of the 6 sub-pulses, |Q| across and E up, from the highest Ei to the lowest, over the energy gain and the energy loss, normalized by the coverage of each bin, with the edges of the band of the model as dashed white lines on both sides, and the saturated elastic line at E = 0 with the Bragg rings on it](figures/powder-magnon/let_powder_magnon_sqe.png)

The pattern is that of CSPEC, at the same |Q| and a smaller energy scale. At every zone center,
$\lvert Q \rvert = (2\pi/a)\sqrt{h^2 + k^2 + l^2}$ = 1.57, 2.22, 2.72, 3.14 Å⁻¹, the inner edge
drops back to the gap, and a dark V of little intensity rises from it. Between the Vs, bright
arches run across the band. At small |Q| the steep dispersion, from 0.3 meV to about 1 meV at
0.5 Å⁻¹, is the bright inner edge of the intensity: there the whole band is one narrow line, so
its intensity per meV is the highest of the map. The same pattern stands at negative E, upside
down.

- **Sub-pulse 0, at 45.9 meV, shows no band.** Its map holds only 3 meV on each side of the
  elastic line, 7 % of its Ei. Its elastic line is 4.3 meV wide (see
  [Elastic resolution](elastic-resolution.md)), twice the band of 2.2 meV, so it most likely
  blurs the band away. It has few neutrons, so the map is noise, crossed by the Bragg rings as
  faint stripes in E: its elastic line spreads them over most of the map.
- **Sub-pulses 1 and 2, at 9.0 and 3.7 meV, see the whole band on both sides**, 1 up to
  |Q| = 4 Å⁻¹ and 2 up to about 3 Å⁻¹. 2 draws the Vs, the arches and the gap sharply; 1, with
  a resolution of 0.38 meV, blurs them. Their elastic line holds the Bragg rings as blocks, 1
  from 1.57 to 3.85 Å⁻¹, 2 at 1.57 and 2.22 Å⁻¹, as far as each reaches at E = 0; the line of 1
  is wider, its resolution coarser.
- **Sub-pulses 3 to 5, at 2.0, 1.3 and 0.86 meV, see only the bottom of the band.** Their
  arrival windows stop at an energy transfer of ±0.8 Ei: ±1.6, ±1.0 and ±0.69 meV.

The two sides test the instrument against each other, since the sample scatters the same on
both. Inside the band they agree for sub-pulses 1 to 3, and part where the instrument adds what
the sample does not have:

- **Little between the bands, up to sub-pulse 3**, away from the elastic line: some for
  sub-pulse 1, likely its resolution, and almost nothing for 2 and 3.
- **Intensity past the gain band.** Beyond the outer edge of the band, the loss side is nearly
  empty, but the gain side holds a little intensity. As on CSPEC, it is most likely the
  resolution, which broadens with Ef, so the gain band is blurred more than the loss band.
- **Frame overlap from sub-pulse 3 into sub-pulses 4 and 5.** The band reaches 2.5 meV, more
  than the Ei of 3 to 5. A neutron of sub-pulse 3, at 2.0 meV, that loses 1.76 to 1.92 meV
  leaves with an Ef of 0.25 to 0.09 meV, slow enough to reach the banana in the arrival window
  of sub-pulse 4, which gives it the Ei of 4 and a wrong energy transfer, across the window.
  Where a millisecond of arrival time spans the fewest meV, at the energy-loss end of the
  window, these neutrons pile up: the saturated line along the top of the map of sub-pulse 4.
  They add to its loss side, which stands far above its gain side.
- **Sub-pulse 5, the last at 0.86 meV, has frame overlap too**, between the bands and on its
  loss side. Past the loss band, at small |Q| where the band is lower than its window, it is
  as bright as the band.

McStas reports that a large part of the neutrons that should scatter are transmitted instead,
far more than on CSPEC, because it finds no (|Q|, E) of the table that sends them towards the
banana. Most likely they are those of the sub-pulses of low Ei, which cannot lose the energy of
most of the band; this has not been checked. It costs statistics, not the scale, as far as the
maps show: sub-pulses 2 and 3 draw the band they share at the same level.

### The magnon in numbers

`measure_magnon` measures each map, as on
[T-Rex and CSPEC](../trex/powder-magnon-long.md#t-rex-and-cspec):

- **Gain / loss**: the mean intensity of the band on the gain side over that on the loss side, in
  the bins reached on both. The powder scatters the same on both, so it should be 1.
- **Between the bands**: the mean intensity between the two bands, as a fraction of that in the
  band. The bins within 0.1 Ei of E = 0 and within 0.05 Ei of the band are left out.
- **Top stripe**: the brightest row in the top 0.1 meV of the map, over the mean of the 0.1 meV
  below it. The other two measures leave this top 0.1 meV out.

A dash is a measure with too few bins, or a map whose top rows are empty.

--8<-- "docs/instruments/let/figures/powder-magnon/let_powder_magnon_measures.txt"

- **The two sides agree to 6% or better in sub-pulses 1 to 3.** The 0.66 of sub-pulse 0 says
  nothing about the magnon: its map is noise, without a band.
- **Between the bands, 2 and 3 are clean**, below 0.1%. The frame overlap starts with sub-pulse 4,
  at 5.5% of the band, and is 11.8% in 5. In 0 and 1 the margins, which grow with Ei, leave no
  bins to measure.
- **The top stripe is that of sub-pulse 4**, 27 times the rows below it: the saturated line at the
  end of its window. Even without it, the loss side of 4 is the stronger one, a gain / loss of
  0.81. Sub-pulse 2 has no neutrons in its top rows. The maps of 0 and 1 stop at 3 meV, long
  before the end of their windows, so they cannot show a stripe.

## S(Q, E) of all the sub-pulses together

`combined_q_e_map` makes one map of all the sub-pulses, as on
[Powder magnon (short wavelength)](../trex/powder-magnon-short.md#sq-e-of-all-the-sub-pulses-together): it pools
the neutrons of every sub-pulse, then divides each bin by the flux times the coverage of each
sub-pulse, summed, rather than adding the maps above. `plot_combined_magnon_map` draws it on
the left. On the right is the model, `magnon_powder_map` with the elastic part of
`powder_elastic_map`: the S(|Q|, E) of the powder, without resolution, in the same bins and
white where no sub-pulse reaches. Both have the edges of the band over them, dashed, and the
outline of the (|Q|, E) each Ei reaches, in solid white lines. Their color scales are their
own, each set by the magnon, so the elastic line saturates on both: the model is one magnon on
each side, in 1/meV.

![S(Q, E) of the powder magnon of all the 6 sub-pulses of LET together, |Q| across and E up, the neutrons pooled and normalized by the flux times the coverage of every sub-pulse, with the edges of the band of the model as dashed white lines on both sides, beside the model in the same bins, where the sub-pulses reach, with the outline of the reach of each Ei as solid white lines, and the saturated elastic line at E = 0 with the Bragg rings on it](figures/powder-magnon/let_powder_magnon_combined_sqe.png)

Together the 6 sub-pulses cover the whole band, 0.3 to 2.5 meV on both sides, over the range
of the maps, 0 to 4 Å⁻¹. Bright ridges cross inside the band, where the energies of the magnon
over a sphere of |Q| pile up, and the map is brightest along the steep start of the band at small
|Q|. Between the bands lies the elastic line, with the Bragg rings on it at 1.57, 2.22, 2.72,
3.14, 3.51 and 3.85 Å⁻¹, each broadened in E by the resolution of the highest Ei that reach
it. The frame overlap of sub-pulse 4 is in it: the red line on the loss side at 1 meV, from 0.5
to 1.1 Å⁻¹, lies on the top of the outline of its reach, the end of its window. Above about 3.7 Å⁻¹ and above the top of the band, fewer
sub-pulses reach, near the edge of their coverage, and the map is noisy there.

The ridges and the bright start of the band are those of the model, at the same |Q| and E, only
broadened by the resolution. The red line at 1 meV is not in the model: it comes from the
instrument, not the sample.

## Time-distance diagram

`plot_time_distance` draws the time-distance diagram of tof for one pulse, from `monitor6`, 1.5 m
before the sample, to the detector, for the neutrons that reach it. In tof the powder is an
inelastic sample: every neutron that reaches it loses an energy drawn uniformly over both sides
of the band of its S(|Q|, E), from $-$2.5 to 2.5 meV across the elastic line, as on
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
`let_powder_magnon_combined_sqe.png`, `let_powder_magnon_time_distance.png` and the table,
`let_powder_magnon_measures.txt`, into the results folder. `pixi run python -m
mcdgs.diagnostics.let.powder_magnon` only reduces the runs again, without McStas; with `--simulate`, it runs `main`, McStas first.
