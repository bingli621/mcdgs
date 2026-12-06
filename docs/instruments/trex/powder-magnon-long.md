# Powder magnon (long wavelength)

[`mcdgs.diagnostics.trex.powder_magnon_long`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/trex/powder_magnon_long.py)
draws the S(Q, E) of a powder magnon in each sub-pulse of T-Rex at `lambda0` = 3 Å, with the
bender in. It holds the powder of [Powder magnon of CSPEC](../cspec/powder-magnon.md), so the two
instruments can be compared on the same sample at about the same Ei. Everything else is as on
[Powder magnon (middle wavelength)](powder-magnon-middle.md), at 2 Å: the same instrument, the
same two runs and the same reduction. Two control parameters change, as on
[Elastic resolution (long wavelength)](elastic-resolution-incoherent-long.md). The choppers are
phased to `lambda0`, and the masked source simulates its band. With `bender_in`, the beam goes
through the [bender](bender-scan.md) and the cold guide 4b instead of the thermal guide 4a.

The beam on the sample is a train of 15 sub-pulses with Ei from 15.2 to 6.0 meV, close to the 14
of CSPEC, from 15.0 to 5.7 meV. The magnon of the middle-wavelength page, from 5 to 20 meV, is
mostly out of their reach: within the 0.8 Ei that their arrival windows reach, a sub-pulse of
9 meV sees only the bottom of that band, from 5 to 7 meV.

## The setup

`define_instrument` returns `TRexPowderMagnon` with `lambda0` = 3 Å, `bender_in` = True and the
other control parameters at their defaults: FF, `rrm` = 18, the pulse-shaping choppers at 189 Hz
and the monochromatic choppers at 252 Hz. The sample reads the S(|Q|, E) table of CSPEC,
`cspec_powder_magnon.sqw`. That magnon has the same cell as that of T-Rex, so the same zone
centers in |Q|, with a gap of 1 meV, a top of 8 meV and a line of $\sigma$ = 0.01 meV, both sides
of E, a Bose factor of 1 (see [The sample](../cspec/powder-magnon.md#the-sample) of CSPEC). The
cylinder, its scattering and the banana detector are those of
[the middle-wavelength page](powder-magnon-middle.md#the-sample). Only the height the powder
scatters into differs from CSPEC: that of the window of the banana detector of T-Rex.

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/trex/powder_magnon_long.py:instrument"
```
<!-- fmt:on -->

## Runs and reduction

`simulate` runs the two parts of
[Diffraction (single-crystal)](diffraction.md#two-runs-split-at-the-sample): from the source to
`sample_pos` with 5e9 rays, in 7.4 minutes, then from that beam through the powder to the
detector. The beam at `sample_pos` does not depend on the sample, so `simulate(beam=False)` runs
only the second part, from the beam file of an earlier first part. Each neutron of the beam goes
through the powder 4 times, which gives 64 million detector events.

`reduce_runs` is that of the middle-wavelength page, with every pixel of the detector, in the
bins of CSPEC: 0.1 meV and 0.05 Å⁻¹.

## S(Q, E)

`plot_magnon_maps` draws the 15 maps over the whole arrival windows, from −13 to 13 meV, with
the edges of the band of the model as dashed white lines. The color scale stops at the 98th
percentile of the bins, as on CSPEC. That is below the direct beam, at E = 0 and |Q| ≈ 0, and
below the rows that frame overlap fills at the top of the later windows.

![S(Q, E) of the powder magnon of CSPEC in each of the 15 sub-pulses of T-Rex at 3 Å with the bender in, FF, |Q| across and E up, from the highest Ei to the lowest, over the energy gain and the energy loss, normalized by the coverage of each bin, with the edges of the band of the model as dashed white lines on both sides](figures/powder-magnon-long/trex_powder_magnon_long_ff_sqe.png)

The pattern is that of CSPEC: the Vs at the zone centers, 1.57, 2.22, 2.72, 3.14 Å⁻¹, ..., the
arches between them, and the steep dispersion from the 1 meV gap at small |Q|, the brightest part
of each map. Every sub-pulse draws it sharply: its elastic line, 0.62 meV wide at 15.2 meV down to
0.16 meV at 6.0 meV, is small next to the 7 meV band. The highest Ei, 15.2 to 12.9 meV (0 to 2),
see the whole band on both sides. The lower the Ei, the less of it.

Fewer of the neutrons that should scatter are lost than with the magnon of the middle-wavelength
page: McStas reports that 2.4 % of them, 433,754 of 17.9 million, are transmitted instead, because
it finds no (|Q|, E) of the table that sends them towards the detector. On CSPEC it is 3.4 %.

### T-Rex and CSPEC

The table compares the maps of the two instruments, measured in the same way. The FWHM is that
of the elastic line of each sub-pulse, fitted on
[Elastic resolution (long wavelength)](elastic-resolution-incoherent-long.md) for T-Rex, in FF,
and on [Elastic resolution (short wavelength)](../cspec/elastic-resolution-incoherent-short.md)
for CSPEC. Gain/loss is the mean S(Q, E) of the gain side over that of the loss side, inside the
band, over the (|Q|, |E|) both sides reach. Between bands is the mean between the two bands, at
least one FWHM from their edges and at |Q| above 0.2 Å⁻¹, past the direct beam, as a fraction of
the mean of the band. Past the gain band is the mean of the gain side beyond the outer edge of
the band, at least one FWHM from it, as the same fraction, above and below 1.2 Å⁻¹. Top stripe is
the brightest row within 0.5 meV of the top of the window, at the largest energy loss, over the
mean of the 0.5 meV below it.

| | T-Rex, 3 Å | CSPEC |
| - | - | - |
| Sub-pulses | 15, 15.2 to 6.0 meV | 14, 15.0 to 5.7 meV |
| FWHM of the elastic line | 0.62 to 0.16 meV | 0.59 to 0.10 meV |
| Gain/loss | 0.98 for 0 to 9; 0.91, 0.74, 0.72, 0.71 and 0.81 for 10 to 14 | 0.96 to 0.99 for 0 to 7; 0.86, 0.74, 0.47, 0.50, 0.93 and 0.52 for 8 to 13 |
| Between bands | at most 0.07 % for 0 to 7; 0.5 %, 1.0 %, 1.4 %, 1.6 %, 2.5 %, 6.0 % and 16 % for 8 to 14 | at most 0.07 % for 0 to 6; 0.7 %, 1.2 %, 1.5 %, 1.9 %, 3.3 %, 6.5 % and 44 % for 7 to 13 |
| Past the gain band, \|Q\| above 1.2 Å⁻¹ | 0.2 % to 0.4 % for 0 to 3; 0.6 % to 2.4 % for 4 to 8; 6 % and 8 % for 9 and 10 | 0.2 % to 0.5 % for 0 to 3; 1.2 % to 2.9 % for 4 to 7; 6 % for 8 |
| Past the gain band, \|Q\| below 1.2 Å⁻¹ | 0.5 % to 1.6 % for 0 to 5; 3.2 % to 5.8 % for 6 to 8; 10 % to 21 % for 9 to 12; 42 % and 81 % for 13 and 14 | 0.5 % to 3.5 % for 0 to 5; 15 % to 23 % for 6 to 9; 41 % to 85 % for 10 to 13 |
| Top stripe | 3.7, 10, 14 and 9.6 for 10 to 13 | 2.5, 6.1, 11, 20, 21 and 2.3 for 7 to 12 |
| Neutrons transmitted instead of scattered | 2.4 % | 3.4 % |

At the same Ei the elastic line of CSPEC is narrower, by 10 % to 20 %: 0.45 meV at 12.5 meV
against 0.54 meV at 12.9 meV on T-Rex, and 0.28 meV at 9.1 meV against 0.32 meV. Both
instruments draw the band equally well on both sides at the higher Ei, and both lose it to frame
overlap at the lower Ei, where a neutron that creates a magnon is slow enough to reach the
detector in the window of a later sub-pulse:

- **The frame overlap sets in at about the same Ei**: at sub-pulse 8, 8.5 meV, on T-Rex, and at
  7, 8.4 meV, on CSPEC. Down to that Ei both hold less than 0.1 % of the band between the bands.
- **Below it, T-Rex keeps its two sides closer.** Its gain side is 0.71 to 0.91 of its loss side
  for 10 to 14, where that of CSPEC falls to 0.47 to 0.52 for 10, 11 and 13. Its last sub-pulse
  has 16 % of the band between the bands, that of CSPEC 44 %.
- **Both pile neutrons into a stripe at the top of the later windows**, at the largest energy
  loss: up to 14 times the 0.5 meV below it on T-Rex, for 10 to 13, and up to 21 times on CSPEC,
  for 7 to 12. These are the dark red rows at the top of the maps. On T-Rex the stripe starts
  three sub-pulses later, at a lower Ei, 7.6 meV against 8.4 meV.
- **Past the gain band, above 1.2 Å⁻¹, both hold about as much**, a few tenths of a percent of
  the band at the highest Ei, rising to 6 % to 8 % at the lowest Ei that still reach past it.
- **Below 1.2 Å⁻¹, CSPEC holds more past the gain band from sub-pulse 6 on**, 15 % to 23 % of the
  band at 9.1 to 7.4 meV, where T-Rex holds 3.5 % to 12 % at 9.1 to 7.6 meV. On CSPEC it is the
  streak along the low-angle edge of the coverage described on its
  [page](../cspec/powder-magnon.md#sq-e).

## S(Q, E) of all the sub-pulses together

`combined_q_e_map` makes one map of all the sub-pulses, as on
[Powder magnon (short wavelength)](powder-magnon-short.md#sq-e-of-all-the-sub-pulses-together): it pools
the neutrons of every sub-pulse, then divides each bin by the flux times the coverage of each
sub-pulse, summed, rather than adding the maps above. `plot_combined_magnon_map` draws it on
the left, on the color scale of the maps of each sub-pulse. On the right is the model,
`magnon_powder_map`: the S(|Q|, E) of the powder, without resolution, in the same bins and
white where no sub-pulse reaches. Both have the edges of the band over them, dashed, and the
outline of the (|Q|, E) each Ei reaches, in solid white lines. Their color scales are their
own: the model is one magnon on each side, in 1/meV.

![S(Q, E) of the powder magnon of CSPEC of all the 15 sub-pulses of T-Rex together, at 3 Å with the bender in, FF, |Q| across and E up, the neutrons pooled and normalized by the flux times the coverage of every sub-pulse, with the edges of the band of the model as dashed white lines on both sides, beside the model in the same bins, where the sub-pulses reach, with the outline of the reach of each Ei as solid white lines](figures/powder-magnon-long/trex_powder_magnon_long_ff_combined_sqe.png)

Together the 15 sub-pulses cover the whole band, 1 to 8 meV on both sides, from about 0.1 to
6 Å⁻¹. The resolution at these Ei is fine enough to show more than the edges of the band: bright
ridges cross inside it, where the energies of the magnon over a sphere of |Q| pile up. The map is
brightest at small |Q|, where the steep start of the band runs along the low-angle edge of the
coverage. The frame overlap at the top of the later windows is in it too: the horizontal stripes
on the loss side, at 5 to 6 meV from 1 to 2.6 Å⁻¹, are the bright top rows of the later
sub-pulses, whose windows end there.

The ridges are those of the model, at the same |Q| and E, only broadened by the resolution, and
the bright start of the band at small |Q| is in the model too. The stripes are not: they come from
the instrument, not the sample.

## Time-distance diagram

`plot_time_distance` draws the time-distance diagram of tof from `pre_sample_monitor` to the
detector, as on [the middle-wavelength page](powder-magnon-middle.md#time-distance-diagram).

![Time-distance diagram of T-Rex at 3 Å with the powder magnon of CSPEC in tof, one pulse, from pre_sample_monitor to the detector: the sub-pulses rise steeply to the sample, each in its own color, then fan out to the detector, colored by their final wavelength](figures/powder-magnon-long/trex_powder_magnon_long_ff_time_distance.png)

The sub-pulses reach the sample every 4 ms. The fans of the first seven stay apart. From about
sub-pulse 7 on, the shallowest rays, the neutrons that lose the most energy, reach the detector
among the rays of later sub-pulses: the frame overlap of the S(Q, E) maps.

## Making the figures

```console
pixi run python -c "from mcdgs.diagnostics.trex.powder_magnon_long import main; main()"
```

This runs McStas, then `analyze`, which writes `trex_powder_magnon_long_ff_sqe.png`,
`trex_powder_magnon_long_ff_combined_sqe.png` and
`trex_powder_magnon_long_ff_time_distance.png` into the results folder.
`pixi run python -m mcdgs.diagnostics.trex.powder_magnon_long` only reduces the runs again,
without McStas.
