# Powder magnon (middle wavelength)

`TRexPowderMagnon`, in
[`mcdgs.diagnostics.trex.powder_magnon`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/trex/powder_magnon.py),
replaces the vanadium of
[Elastic resolution (short wavelength)](elastic-resolution-incoherent-short.md) with a powder
that scatters from one magnon branch, and elastically too: on the Bragg rings of its cell and
incoherently. It draws S(Q, E) for each of the 15 sub-pulses in one figure. Vanadium gives one
line at E = 0, so it measures the resolution at a single energy transfer. The magnon spreads
intensity across E and |Q|, and its band has sharp edges, so the figure shows how each sub-pulse
blurs a dispersive excitation over its whole Q–E window, beside its elastic line. This
page runs at `lambda0` = 2 Å; [Powder magnon (short wavelength)](powder-magnon-short.md) runs at
1 Å, in RR, with a wider band, and [Powder magnon (long wavelength)](powder-magnon-long.md) at
3 Å, with the powder of CSPEC. The three pages share the instrument, the runs and the reduction,
`PowderMagnonPage`; the settings of this one are in
[`mcdgs.diagnostics.trex.powder_magnon_middle`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/trex/powder_magnon_middle.py).

## The sample

The powder is `powder_magnon`, an `Isotropic_Sqw`, in `samples/inelastic/powder.py`. It reads a
table of S(|Q|, E) that `write_magnon_sqw` writes. The magnon is that of a simple-cubic
ferromagnet with exchange $J$ between nearest neighbors, spins $S$ and an anisotropy gap $\Delta$:

$$
\hbar\omega(\mathbf{q}) = \Delta + 4JS\,(3 - \cos q_x a - \cos q_y a - \cos q_z a)
$$

With $a$ = 4 Å, $\Delta$ = 5 meV and $JS$ = 0.625 meV, the band runs from the 5 meV gap at the zone
center to 20 meV at the zone corner, $(\pi/a)(1, 1, 1)$. A powder sees, at each |Q|, every
wavevector of that length. `write_magnon_sqw` averages the magnon over 20,000 directions on a
Fibonacci lattice of the sphere and smooths each row with a Gaussian of $\sigma$ = 0.03 meV, far below
the resolution of T-Rex. At small |Q| the powder band is a narrow dispersive line, $\Delta + 2JS\,(\lvert Q \rvert a)^2$.
At larger |Q| it is a band between a lowest and a highest energy, `magnon_band`, with sharp
edges.

| | |
| - | - |
| Sample | a solid cylinder 20 mm across and 10 mm high, the size of the vanadium, `Isotropic_Sqw` |
| S(\|Q\|, E) | 0 to 10 Å⁻¹ in steps of 0.02 Å⁻¹, −20.2 to 20.2 meV in steps of 0.02 meV, symmetric in E, each side of each row normalized to one magnon; the Bragg rings of the cell at E = 0 |
| Cross-sections | 5 b coherent and 1 b incoherent per 64 Å³ cell, only the scale of the intensity; no absorption |
| Taken as it is | `T=-1`: no detailed balance; `classical=0`, `norm=1`; the table holds both sides, so the magnon is annihilated as often as it is created, a Bose factor of 1 |
| Scattering | single scattering only (`order=1`), within `d_phi` = 52° of the horizontal plane, 90% of the neutrons made to scatter (`p_interact=0.9`), each neutron sent through it 4 times (`SPLIT 4`) |
| Detector | the banana detector, as for vanadium |

The magnetic form factor and the polarization factor are left out, so the intensity does not
fall with |Q|. `Isotropic_Sqw` has no horizontal focusing: it scatters over the whole horizontal
circle, and the banana detector catches the half of it between −36° and 144°.

### Bragg rings and the incoherent line

The powder also scatters elastically, so the maps show the elastic line of each sub-pulse beside
the magnon. `write_magnon_sqw(rings=True)` adds the Bragg rings of the simple-cubic cell to the
table, at E = 0. A ring lies at each length of the reciprocal lattice,
$\tau = (2\pi/a)\sqrt{h^2 + k^2 + l^2}$ = 1.57, 2.22, 2.72, 3.14 Å⁻¹, ..., the zone centers where
the band comes down to the gap. The cell holds one atom, so every reflection has the same
structure factor, and the Debye-Waller factor is 1. The elastic coherent S(|Q|) of the powder is
then, from `bragg_rings`:

$$
S(\lvert Q \rvert) = \sum_\tau \frac{m_\tau\, (2\pi)^3}{a^3\, 4\pi \tau^2}\,
\delta(\lvert Q \rvert - \tau)
$$

with $m_\tau$ the multiplicity of the ring, the number of $(h, k, l)$ of length $\tau$: the
points of the reciprocal lattice spread over the sphere of radius $\tau$. Averaged over |Q|, the
rings give $S = 1$, the scattering of one atom, as each side of the magnon is one magnon. So
the elastic and the inelastic parts of the table are set against each other by the cell alone,
with no free scale. Each ring is split between the two values of |Q| of the table about it, so
that its weight and its mean |Q| are kept, in the one value of E at 0.

The incoherent line is not in the table. With `sigma_inc` = 1 b, a fifth of the coherent cross
section, and no `Sqw_inc`, `Isotropic_Sqw` scatters incoherently with an S of 1, elastic and the
same in every direction, as vanadium. `powder_elastic_map` is the elastic part of the model, the
rings and the incoherent line weighted by `sigma_inc / sigma_coh`, in the bins of a map.

### Both sides of E, with a Bose factor of 1

A magnon is created when the neutron loses energy, at positive E, and annihilated when it gains
energy, at negative E. In a sample at a temperature $T$, detailed balance ties the two sides by
the Bose factor:

$$
S(Q, -E) = e^{-E / k_B T}\, S(Q, E)
$$

Here the two sides are equal at every energy transfer, a Bose factor of 1, the limit
$k_B T \gg E$. `write_magnon_sqw` writes the table on both sides itself, $S(Q, -E) = S(Q, E)$,
and `T=-1` makes `Isotropic_Sqw` take it as it is, with no detailed balance. The figure then shows
the band on both sides of E, as strong on each: any difference between them comes from the
instrument or the reduction, not from the sample.

The magnon is `MAGNON_20_MEV` of [`mcdgs.diagnostics.magnon`](../../reference/diagnostics.md),
which has the magnons of every page and the powder that scatters them, `magnon_sample`. `simulate`
writes its table into the inputs folder of the workspace, before it runs McStas. McStas reads it
when the instrument starts, in both parts of the run, so the path is absolute.

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/magnon.py:sample"

--8<-- "src/mcdgs/diagnostics/trex/powder_magnon.py:instrument"
```
<!-- fmt:on -->

This page runs it at its own settings:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/trex/powder_magnon_middle.py:instrument"
```
<!-- fmt:on -->

## Runs and reduction

`simulate` runs FF only, the default `lambda0` = 2 Å and `rrm` = 18, with the masked source, in
the two parts of [Diffraction (single-crystal)](diffraction.md#two-runs-split-at-the-sample): from the source to
`sample_pos` with 5e9 rays, then from that beam through the powder to the detector. Each neutron of
the beam goes through the powder 4 times. The beam at `sample_pos` does not depend on the sample,
so it is the one the diagnostics at 2 Å in FF share, `trex_beam_2A_ff_bender_out`, also that of
the [crystal](diffraction.md): `simulate` makes it only if it is not there yet, and otherwise runs
only the second part.

`reduce_runs` is the reduction of the vanadium: the sub-pulses of `subpulse_timing`, the
neutrons of each sub-pulse divided by the solid angle of their pixel and by its flux, and
`q_e_maps`, S(Q, E) normalized by the coverage of each bin, in bins of 0.25 meV and 0.1 Å⁻¹.
Unlike the vanadium, it keeps every pixel, also those within 5° of the beam: they hold the low
|Q| of the magnon, the steep start of the band near the gap. They also see the direct beam that
passes the beamstop, which lands in a few bins at E = 0 and the smallest |Q|.

The intensity a detector measures is the double-differential cross section, which holds a factor
$k_f/k_i$ on top of S(Q, E):

$$
\frac{d^2\sigma}{d\Omega\, dE_f} = \frac{\sigma}{4\pi}\, \frac{k_f}{k_i}\, S(Q, E),
\qquad \frac{k_f}{k_i} = \sqrt{\frac{E_f}{E_i}} = \sqrt{1 - \frac{E}{E_i}}
$$

`Isotropic_Sqw` scatters with it, so a neutron that gains energy, and leaves faster, counts more
than one that loses as much. `q_e_maps` removes it: it divides each neutron by its $k_f/k_i$,
from `kf_over_ki`, before it histograms them, so the maps are S(Q, E) itself. Without that, the
gain side of a sub-pulse would be brighter than its loss side, though the sample scatters the same
on both: by about 2 across the band at the lowest Ei, and by up to 3 at the edges of an arrival
window, $\sqrt{1.8 / 0.2}$ at $E = \mp 0.8\, E_i$.

## S(Q, E)

`plot_magnon_maps` draws the 15 maps, from the highest Ei to the lowest, over the whole arrival
windows: from −38 to 38 meV, $\mp 0.8$ of the highest Ei, so both the energy the neutron gains and
the energy it loses. It draws them with `plot_q_e_maps` of the vanadium: one linear color scale
for all of them, white where the sub-pulse cannot reach. The scale is set by the magnon: it
stops at the 99th percentile of the bins at |E| of the gap, 5 meV, or more, where only the
magnon can be. The elastic line, far brighter, saturates, and so does the direct beam, the spot
at E = 0 and |Q| ≈ 0 of each map.
Over each map, dashed white lines show the lowest and the highest energy of the magnon at each
|Q|, without resolution, at positive E and mirrored at negative E. How far the intensity spreads
past them is the resolution of that sub-pulse. Between the two bands the sample puts only its
elastic line, at E = 0, and nothing beyond them, so whatever else lies there comes from the
instrument or the reduction.

![S(Q, E) of the powder magnon in each of the 15 sub-pulses in FF, |Q| across and E up, from the highest Ei to the lowest, over the energy gain and the energy loss, normalized by the coverage of each bin, with the edges of the band of the model as dashed white lines on both sides, and the saturated elastic line at E = 0 with the Bragg rings on it](figures/powder-magnon-middle/trex_powder_magnon_middle_ff_sqe.png)

The elastic line runs across every map, saturated, and widens with Ei: it is the elastic
resolution of each sub-pulse, as on
[Elastic resolution (middle wavelength)](elastic-resolution-incoherent-middle.md). On it the
Bragg rings stand out as blocks at the zone centers, each as wide in E as the line and as wide in
|Q| as the resolution makes it. The more rings at larger |Q|, the closer they lie, until they
merge into one band at the highest Ei.

The powder magnon is not a smooth band. At every zone center,
$\lvert Q \rvert = (2\pi/a)\sqrt{h^2 + k^2 + l^2}$ = 1.57, 2.22, 2.72, 3.14 Å⁻¹, ..., the inner
edge drops back to the gap, and a dark V of little intensity rises from it. Between the Vs,
bright arches run across the band. At small |Q| the steep dispersion, from 5 meV to about 10 meV
below 1 Å⁻¹, is the inner edge of the intensity. The same pattern stands at negative E, upside
down. How sharply each sub-pulse draws it is its resolution:

- **The highest Ei, 47 to 36 meV (0 to 2), see the whole band on both sides but blur it.** The Vs
  and the arches merge into one broad band, and the gap at 5 meV is a soft floor. Sub-pulse 0,
  in the tail of the source spectrum, has the fewest neutrons, and is the noisiest.
- **From 23 to 14 meV (6 to 11), the pattern is sharp**, though these sub-pulses see only the
  band within 0.8 Ei of zero.
- **The lowest Ei, 13 to 11 meV (12 to 14), see only the bottom of the band**, up to about 9 meV
  on each side for the 11.4 meV sub-pulse, and are faint and grainy. Some of the neutrons that
  should scatter are transmitted instead, as McStas reports, because it finds no (|Q|, E) of the
  table that sends them towards the detector. That loss is heaviest where little of the band can
  be reached, so the intensity of these sub-pulses is somewhat too low.

The two sides test the instrument against each other, since the sample scatters the same on
both. Inside the band they agree for most sub-pulses, and part where the instrument adds what the
sample does not have:

- **Frame overlap, from sub-pulse 8 on.** A neutron that loses most of its energy, 11 to 20 meV,
  is slow enough to reach the detector in the arrival window of a later sub-pulse, so the
  reduction gives it the Ei of that one, and so a wrong energy transfer, anywhere across the
  window. These neutrons are the speckle between the two bands, away from the elastic line, in
  sub-pulses 8 to 14, the more the lower the Ei. They come from earlier sub-pulses, so they add
  to the loss side, and in the lowest Ei the gain side falls behind it.
- **Intensity past the gain band.** Beyond the outer edge of the band the loss side is empty, but
  the gain side holds a little intensity, more at the lower Ei. It is most likely the resolution,
  which broadens with Ef: a neutron that gains 20 meV leaves with more energy than the elastic
  line, so the gain band is blurred more than the loss band, and the more so the lower the Ei.

The edges of the windows, at $\mp 0.8$ Ei, are a little brighter in the lowest Ei, on both
sides. It has not been explained yet.

## S(Q, E) of all the sub-pulses together

`combined_q_e_map` makes one map of all the sub-pulses, as on
[Powder magnon (short wavelength)](powder-magnon-short.md#sq-e-of-all-the-sub-pulses-together): it pools
the neutrons of every sub-pulse, then divides each bin by the flux times the coverage of each
sub-pulse, summed, rather than adding the maps above. `plot_combined_magnon_map` draws it on
the left. On the right is the model, `magnon_powder_map` with the elastic part of
`powder_elastic_map`: the S(|Q|, E) of the powder, without resolution, in the same bins and white
where no sub-pulse reaches. Both have the edges of the band over them, dashed, and the outline of
the (|Q|, E) each Ei reaches, in solid white lines. Their color scales are their own, each set by
the magnon as on the maps of each sub-pulse, so the elastic line saturates on both: the model is
one magnon on each side, in 1/meV.

![S(Q, E) of the powder magnon of all the 15 sub-pulses of T-Rex together, at 2 Å in FF, |Q| across and E up, the neutrons pooled and normalized by the flux times the coverage of every sub-pulse, with the edges of the band of the model as dashed white lines on both sides and the saturated elastic line with the Bragg rings at E = 0, beside the model in the same bins, where the sub-pulses reach, with the outline of the reach of each Ei as solid white lines](figures/powder-magnon-middle/trex_powder_magnon_middle_ff_combined_sqe.png)

Together the 15 sub-pulses cover the whole band, 5 to 20 meV on both sides, from about 0.3 to
10 Å⁻¹. The band is brightest in its middle, at 10 to 15 meV, and its edges follow the arches of
the model at small |Q|. Between the two bands lies the elastic line, with the Bragg rings on it;
little else lies there: the frame overlap of the lowest Ei, from sub-pulse 8 on, is diluted among
the neutrons of the other sub-pulses. The direct beam is the saturated spot at E = 0 and
|Q| ≈ 0.

The model has the same structure. The steep start of the band, below about 1.2 Å⁻¹, is its
brightest part too, so the bright bins along the low-angle edge of the coverage come from the
sample. Inside the band the model has sharp ridges, where the energies of the magnon over a sphere
of |Q| pile up, at 10 to 15 meV; the resolution of FF at 2 Å blurs them into the bright patches of
the left, near 2 and 3 Å⁻¹.

## Time-distance diagram

`plot_time_distance` draws the time-distance diagram of tof for one pulse, zoomed in on the
flight from `pre_sample_monitor`, 0.3 m before the sample, to the detector, for the neutrons that reach it. In tof the
powder is an inelastic sample: every neutron that reaches it loses an energy drawn uniformly over
both sides of the band of its S(|Q|, E), $-w_\mathrm{max}$ to $-w_\mathrm{min}$ and
$w_\mathrm{min}$ to $w_\mathrm{max}$. Its table holds the Bragg rings at E = 0, so
$w_\mathrm{min}$ is 0 and the band runs across the elastic line, from $-$20 to 20 meV (see
[Simulate the choppers with tof](../../how-to/simulate-the-choppers-with-tof.md)). So the diagram
shows every arrival time that the sample can give, not the intensities. tof colors each stretch
of a ray by its wavelength where it starts, and the color scale spans the incident wavelengths,
at the monitor, and 3 Å more. So before the sample each sub-pulse has its own color, and after it the rays
take the color of their final wavelength, past the ends of the scale for the larger transfers.
The few neutrons left with almost no energy arrive far later than the rest, so the time axis
stops at the 99th percentile of the arrivals, and those few rays run off the right edge.

![Time-distance diagram of T-Rex with the powder magnon in tof, one pulse, from pre_sample_monitor to the detector: the sub-pulses rise steeply to the sample, each in its own color, then fan out to the detector, colored by their final wavelength](figures/powder-magnon-middle/trex_powder_magnon_middle_ff_time_distance.png)

Each sub-pulse rises steeply to the sample, then fans out: steeper for the neutrons that gain
energy, shallower for those that lose it, and in between, at the slope it came in with, for
those that keep it. The shallowest rays, the neutrons that lose the most energy, reach the detector among the rays of later sub-pulses. That is the frame overlap of the S(Q, E) maps, from sub-pulse 8 on.

## Making the figures

```console
pixi run python -c "from mcdgs.diagnostics.trex.powder_magnon_middle import page; page.main()"
```

This runs McStas, then `analyze`, which writes `trex_powder_magnon_middle_ff_sqe.png`,
`trex_powder_magnon_middle_ff_combined_sqe.png` and
`trex_powder_magnon_middle_ff_time_distance.png` into the results folder. `pixi run python -m mcdgs.diagnostics.trex.powder_magnon_middle` only reduces the runs again,
without McStas; with `--simulate`, it runs `page.main`, McStas first.
