# Powder magnon (short wavelength)

[`mcdgs.diagnostics.trex.powder_magnon_short`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/trex/powder_magnon_short.py)
draws the S(Q, E) of a powder magnon in each sub-pulse of T-Rex at `lambda0` = 1 Å, in RR, with
the bender out, and the S(Q, E) of all the sub-pulses together. The powder scatters elastically
too, on the Bragg rings of its cell and incoherently. Everything else is as on
[Powder magnon (middle wavelength)](powder-magnon-middle.md), at 2 Å: the same instrument, the
same two runs and the same reduction. The choppers are phased to `lambda0`, and the masked source
simulates its band, as on
[Elastic resolution (short wavelength)](elastic-resolution-incoherent-short.md). RR, the narrow
slits of the pulse-shaping and monochromatic choppers, gives the finest resolution. With the
bender out, the beam goes through the thermal guide 4a.

The beam on the sample is a train of 12 sub-pulses with Ei from 218 to 29 meV, about four times
those at 2 Å. The magnon of the middle-wavelength page, from 5 to 20 meV, would fill only the
bottom of their windows, so this page has a magnon of its own, with a band from 5 to 100 meV.

## The setup

`define_instrument` returns `TRexPowderMagnon` with `lambda0` = 1 Å, `mode` = RR,
`bender_in` = False and the other control parameters at their defaults: `rrm` = 18, the
pulse-shaping choppers at 189 Hz and the monochromatic choppers at 252 Hz. The sample is the
cylinder of [the middle-wavelength page](powder-magnon-middle.md#the-sample), scattering into the
window of the banana detector, but it reads a table of its own,
`trex_powder_magnon_short.sqw`, that of `MAGNON_100_MEV` of
[`mcdgs.diagnostics.magnon`](../../reference/diagnostics.md):

| | This page | Middle wavelength |
| - | - | - |
| Lattice constant $a$ | 4 Å | 4 Å |
| Gap $\Delta$ | 5 meV | 5 meV |
| Top of the band, $\Delta + 24JS$ | 100 meV | 20 meV |
| $JS$ | 3.96 meV | 0.625 meV |
| $\sigma$ of the line | 0.1 meV | 0.03 meV |
| \|Q\| of the table | 0 to 24 Å⁻¹, in steps of 0.05 Å⁻¹ | 0 to 10 Å⁻¹, in steps of 0.02 Å⁻¹ |
| Steps of E of the table | 0.05 meV | 0.02 meV |

The cell is the same, so are the zone centers in |Q|, and so are the Bragg rings at E = 0 and
the incoherent line of
[the middle-wavelength page](powder-magnon-middle.md#bragg-rings-and-the-incoherent-line). The line, $\sigma$ = 0.1 meV, is still far
narrower than the narrowest elastic line at 1 Å in RR, 0.92 meV FWHM at 29 meV. The table runs to
24 Å⁻¹, past the largest |Q| the detector reaches, about 23 Å⁻¹, at the largest 2θ for the
highest Ei on the gain side.

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/trex/powder_magnon_short.py:instrument"
```
<!-- fmt:on -->

## Runs and reduction

`simulate` runs the two parts of
[Diffraction (single-crystal)](diffraction.md#two-runs-split-at-the-sample): from the source to
`sample_pos` with 2e10 rays, in 22 minutes, then from that beam through the powder to the
detector, in 11 s. The beam is the one the diagnostics at 1 Å in RR share,
`trex_beam_1A_rr_bender_out`, also that of the vanadium in RR: `simulate` makes it only if it is
not there yet, and otherwise runs only the second part. Each neutron of the beam goes through the
powder 4 times. The beam has 4 times the rays of those at 2 and 3 Å, for the reason below.

Far more of the neutrons that should scatter are lost than at 2 or 3 Å: McStas reports that a
large part of them are transmitted instead, because it finds no (|Q|, E) of the table that sends
them towards the detector. The table spans the reach of the highest Ei, up to 24 Å⁻¹ and
100 meV, and most of it is out of reach of the lower Ei: at 29 meV a neutron reaches at most
about 7.5 Å⁻¹, and loses at most 29 meV.

`reduce_runs` is that of the middle-wavelength page, with every pixel of the detector, in bins of
1 meV and 0.1 Å⁻¹: the arrival windows are up to 350 meV tall, 14 times those at 2 Å.

## S(Q, E) of each sub-pulse

`plot_magnon_maps` draws the 12 maps, in rows of 4, over the whole arrival windows, from −175 to
175 meV, with the edges of the band of the model as dashed white lines. The color scale is set by
the magnon, as at 2 Å: it stops at the 99th percentile of the bins at |E| of the gap, 5 meV, or
more, so the elastic line and the direct beam, at E = 0 and |Q| ≈ 0, saturate.

![S(Q, E) of the powder magnon in each of the 12 sub-pulses of T-Rex at 1 Å in RR with the bender out, |Q| across and E up, from the highest Ei to the lowest, over the energy gain and the energy loss, normalized by the coverage of each bin, with the edges of the band of the model as dashed white lines on both sides, and the saturated elastic line at E = 0 with the Bragg rings on it](figures/powder-magnon-short/trex_powder_magnon_short_rr_sqe.png)

Every map is bright inside the two bands of the model. Between them, around E = 0, lies only the
elastic line, saturated, with the Bragg rings on it as blocks at small |Q|: RR keeps the rest of
the gap clean. The line is widest at the highest Ei, whose resolution is coarsest, and there the
rings at large |Q| merge into it. The intensity is not even across the band. It is brightest in its middle, at 40 to 70 meV,
and weakest near the gap: at large |Q| a powder averages the magnon over the whole zone, so each
row of the table is the density of states of the magnon, which is small at the bottom of the band
and peaks inside it. At small |Q| the bottom edge of the band rises from the gap in the arches
between the zone centers, 1.57, 2.22, 2.72, 3.14 Å⁻¹, ..., sharpest at the lowest Ei.

The highest Ei, 218 and 162 meV (0 and 1), see the whole band on both sides, out to 17 and
13 Å⁻¹ at its top. Sub-pulse 2, 126 meV, just reaches 100 meV. From sub-pulse 3 on, the arrival
window, $\mp 0.8\, E_i$, cuts the band: the lowest Ei, 33 and 29 meV, see only its bottom 20 to
25 meV.

## S(Q, E) of all the sub-pulses together

`combined_q_e_map` makes one map of all the sub-pulses. It does not add the 12 maps above. Each
of them is already S(Q, E), so their sum would count S(Q, E) once for every sub-pulse that
reaches a bin, and the bins that many sub-pulses reach would stand above the rest. Their plain
mean would be wrong too: a sub-pulse that reaches a bin only at its edge, with little coverage and
few neutrons, would weigh as much as one that covers it fully.

Instead, it pools the neutrons, then normalizes once. Each neutron $n$, of sub-pulse $i(n)$, is
put back in the unit of the beam, divided only by its $k_f/k_i$. All of them are histogrammed
together, and each bin of (|Q|, E) is divided by the flux $\Phi_i$ of each sub-pulse times its
coverage $C_i$, the solid angle times the length in E of the trajectories of its pixels inside the
bin, summed over the sub-pulses:

$$
S(Q, E) = \frac{\sum_{n \in \text{bin}} w_n \big/ \left(k_f/k_i\right)_n}
{\sum_i \Phi_i\, C_i(Q, E)}
$$

with $w_n$ the weight of the neutron. This is the normalization of MDNorm for several incident
energies. Each sub-pulse weighs by $\Phi_i C_i$, as its neutrons do, so the map is S(Q, E) per
steradian and per meV, in the unit of the maps of each sub-pulse, from all the neutrons that reach
a bin, whatever their Ei. `plot_combined_magnon_map` draws it on the left, on a color scale set
by the magnon, as the maps of each sub-pulse, but to the 95th percentile of its bins rather than
the 99th: above about 15 Å⁻¹ only the two highest Ei reach, and their noisy bins would otherwise
set the top of the scale and leave the band dim. On the right is the model, `magnon_powder_map` with
the elastic part of `powder_elastic_map`: the S(|Q|, E) of the powder, without resolution, in
the same bins and white where no sub-pulse reaches. At the center of
each bin of |Q|, it histograms the energies of the magnon over 200,000 directions, 10 times those
of the table of the powder, so that it is smooth on the bins. Both have the edges of the band over
them, dashed, and the outline of the (|Q|, E) each Ei reaches, the bins of its own map that are
not white, in solid white lines. Their color scales are their own: the model is one magnon on each side, in 1/meV, and the
factor between the two, from the cross section, the density of the powder and its scattering
forced by McStas, is not set here.

![S(Q, E) of the powder magnon of all the 12 sub-pulses of T-Rex together, at 1 Å in RR with the bender out, |Q| across and E up, the neutrons pooled and normalized by the flux times the coverage of every sub-pulse, with the edges of the band of the model as dashed white lines on both sides, beside the model in the same bins, where the sub-pulses reach, with the outline of the reach of each Ei as solid white lines, and the saturated elastic line at E = 0](figures/powder-magnon-short/trex_powder_magnon_short_rr_combined_sqe.png)

Together the sub-pulses cover the whole band, gap to top on both sides, from about 1 to
20 Å⁻¹. Its level is that of the maps of each sub-pulse, not 12 times it, as it should be for
S(Q, E). Below about 60 meV, many sub-pulses reach
each bin, and the map is smooth. Above it, only the five highest Ei reach, and above about
15 Å⁻¹ only the two highest, so the map is noisier there. Below about 10 Å⁻¹ the middle of the band is striped in |Q|, as in the maps of each
sub-pulse.

The elastic line runs across the map, with the Bragg rings on it below about 5 Å⁻¹. Past about
12 Å⁻¹ only the highest Ei reach it, and there it is several meV wide: their resolution.

The model has the same structure: the gap empty but for the elastic line, the band brightest at 35
to 70 meV, the arches at small |Q|, and the stripes in |Q|, which are ridges where the energies of
the magnon over a sphere of |Q| pile up. Its brightest bins, at |Q| of 1 to 3 Å⁻¹ along the
low-angle edge of the coverage, are where the McStas map is brightest too: they come from the
sample. The resolution at 1 Å in RR, 0.92 to 20 meV, blurs the ridges and the edges of the band.

## Time-distance diagram

`plot_time_distance` draws the time-distance diagram of tof from `pre_sample_monitor` to the
detector, as on [the middle-wavelength page](powder-magnon-middle.md#time-distance-diagram).

![Time-distance diagram of T-Rex at 1 Å in RR with the powder magnon in tof, one pulse, from pre_sample_monitor to the detector: the sub-pulses rise steeply to the sample, each in its own color, then fan out to the detector, colored by their final wavelength](figures/powder-magnon-short/trex_powder_magnon_short_rr_time_distance.png)

The sub-pulses reach the sample every 4 ms. The first five, 218 to 82 meV, barely fan out: their
neutrons are so fast that even a large energy transfer moves their arrival by little over the
3 m to the detector. From sub-pulse 5 on, the fans widen, and the rays of the neutrons that lose
almost all their energy, the darkest red, reach the detector among the rays of later sub-pulses.
The arrival windows, $\mp 0.8\, E_i$, leave most of them out.

## Making the figures

```console
pixi run python -c "from mcdgs.diagnostics.trex.powder_magnon_short import page; page.main()"
```

This runs McStas, then `analyze`, which writes `trex_powder_magnon_short_rr_sqe.png`,
`trex_powder_magnon_short_rr_combined_sqe.png` and
`trex_powder_magnon_short_rr_time_distance.png` into the results folder.
`pixi run python -m mcdgs.diagnostics.trex.powder_magnon_short` only reduces the runs again,
without McStas; with `--simulate`, it runs `page.main`, McStas first.
