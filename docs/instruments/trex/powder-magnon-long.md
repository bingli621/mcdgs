# Powder magnon (long wavelength)

[`mcdgs.diagnostics.trex.powder_magnon_long`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/trex/powder_magnon_long.py)
draws the S(Q, E) of a powder magnon in each sub-pulse of T-Rex at `lambda0` = 3 Å, with the
bender in. It holds the powder of [Powder magnon of CSPEC](../cspec/powder-magnon.md), with
its Bragg rings and its incoherent line, so the two instruments can be compared on the same
sample at about the same Ei. Everything else is as on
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
and the monochromatic choppers at 252 Hz. The magnon is
the one CSPEC runs: both pages take it, and the bins of their maps, from `MAGNON_8_MEV` of
[`mcdgs.diagnostics.magnon`](../../reference/diagnostics.md). The sample reads its S(|Q|, E)
table, `cspec_powder_magnon.sqw`, written with the Bragg rings at E = 0 into the inputs folder of
T-Rex, and scatters incoherently with `sigma_inc` = 1 b. That magnon has the same cell as that of
the middle-wavelength page, so the same zone centers in |Q|, with a gap of 1 meV, a top of 8 meV and a line of $\sigma$ = 0.01 meV, both sides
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
`sample_pos` with 5e9 rays, in 7.5 minutes, then from that beam through the powder to the
detector. The beam at `sample_pos` does not depend on the sample, so it is the one the
diagnostics at 3 Å in FF with the bender in share, `trex_beam_3A_ff_bender_in`: `simulate` makes it
only if it is not there yet, and otherwise runs only the second part. Each neutron of the beam
goes through the powder 4 times.

The reduction is that of the middle-wavelength page, with every pixel of the detector, in the
bins of CSPEC: 0.1 meV and 0.05 Å⁻¹.

## S(Q, E)

`plot_magnon_maps` draws the 15 maps over the whole arrival windows, from −13 to 13 meV, with
the edges of the band of the model as dashed white lines. The color scale is set by the magnon:
it stops at the 98th percentile of the bins at |E| of the gap, 1 meV, or more. The elastic line
and the direct beam, at E = 0 and |Q| ≈ 0, saturate, and so do the rows that frame overlap fills
at the top of the later windows.

![S(Q, E) of the powder magnon of CSPEC in each of the 15 sub-pulses of T-Rex at 3 Å with the bender in, FF, |Q| across and E up, from the highest Ei to the lowest, over the energy gain and the energy loss, normalized by the coverage of each bin, with the edges of the band of the model as dashed white lines on both sides, and the saturated elastic line at E = 0 with the Bragg rings on it](figures/powder-magnon-long/trex_powder_magnon_long_ff_sqe.png)

The pattern is that of CSPEC: the Vs at the zone centers, 1.57, 2.22, 2.72, 3.14 Å⁻¹, ..., the
arches between them, and the steep dispersion from the 1 meV gap at small |Q|, the brightest part
of each map. Every sub-pulse draws it sharply: its elastic line, 0.63 meV wide at 15.2 meV down to
0.16 meV at 6.0 meV, is small next to the 7 meV band. The highest Ei, 15.2 to 12.9 meV (0 to 2),
see the whole band on both sides. The lower the Ei, the less of it.

The elastic line runs between the two bands of every map, narrower the lower the Ei, with the
Bragg rings on it as blocks at the zone centers, each where the bottom of the band comes down to
the gap. Few of the neutrons that should scatter are lost: McStas transmits only a small part of
them instead, where it finds no (|Q|, E) of the table that sends them towards the detector.

### T-Rex and CSPEC

The two instruments see the same powder at about the same Ei, and `measure_magnon` measures the
maps of both in the same way:

- **Gain / loss**: the mean intensity of the band on the gain side over that on the loss side, in
  the bins reached on both. The powder scatters the same on both, so it should be 1.
- **Between the bands**: the mean intensity between the two bands, as a fraction of that in the
  band. The powder has only its elastic line there, so the bins within 0.1 Ei of E = 0 are left
  out, and those within 0.05 Ei of the band, more than the FWHM of the elastic line.
- **Top stripe**: the brightest row in the top 0.5 meV of the window, over the mean of the 0.5 meV
  below it. The other two measures leave this top 0.5 meV out.

A dash is a window that runs past the 13 meV of the maps, or whose top rows are empty. T-Rex at
3 Å, FF:

--8<-- "docs/instruments/trex/figures/powder-magnon-long/trex_powder_magnon_long_ff_measures.txt"

CSPEC at 3 Å:

--8<-- "docs/instruments/cspec/figures/powder-magnon/cspec_powder_magnon_measures.txt"

- **The magnon is the same on both sides of E, on both instruments**, to 3% or better on
  T-Rex and 6% on CSPEC, in every sub-pulse but the last of each.
- **Frame overlap between the bands sets in at the same Ei**, about 8.5 meV, and grows alike as Ei
  falls: 2 to 3% of the band at 7 meV, 5 to 7% at 6.4 meV.
- **The top stripe is stronger on CSPEC, and starts at a higher Ei**: at 8.5 meV, against 7.6 meV on
  T-Rex. At its brightest it is 22 times the rows below it, against 13 times. On both it is only in
  the top 0.5 meV of the window, so it can be cut away.
- **The last sub-pulse of each is the poorest.** Between its bands, sub-pulse 14 of T-Rex, at
  6.0 meV, has 18% of the intensity of the band, and sub-pulse 13 of CSPEC, at 5.7 meV, 54%. They
  hold far fewer neutrons than the ones before them, so frame overlap weighs more.
- **CSPEC has the sharper elastic line**: with vanadium, its FWHM is 10 to 14% below that of T-Rex
  at the same Ei, from 14 to 6.4 meV
  ([T-Rex](elastic-resolution-incoherent-long.md),
  [CSPEC](../cspec/elastic-resolution-incoherent-short.md)).

The color scales of the two pages cannot be compared: each instrument divides by the flux at its
own monitor, `pre_sample_monitor` close to the sample on T-Rex, and `mc_monitor`, before the last
of the guide, on CSPEC.

## S(Q, E) of all the sub-pulses together

`combined_q_e_map` makes one map of all the sub-pulses, as on
[Powder magnon (short wavelength)](powder-magnon-short.md#sq-e-of-all-the-sub-pulses-together): it pools
the neutrons of every sub-pulse, then divides each bin by the flux times the coverage of each
sub-pulse, summed, rather than adding the maps above. `plot_combined_magnon_map` draws it on
the left. On the right is the model, `magnon_powder_map` with the elastic part of
`powder_elastic_map`: the S(|Q|, E) of the powder, without resolution, in the same bins and
white where no sub-pulse reaches. Both have the edges of the band over them, dashed, and the
outline of the (|Q|, E) each Ei reaches, in solid white lines. Their color scales are their
own, each set by the magnon, so the elastic line saturates on both: the model is one magnon on
each side, in 1/meV.

![S(Q, E) of the powder magnon of CSPEC of all the 15 sub-pulses of T-Rex together, at 3 Å with the bender in, FF, |Q| across and E up, the neutrons pooled and normalized by the flux times the coverage of every sub-pulse, with the edges of the band of the model as dashed white lines on both sides, beside the model in the same bins, where the sub-pulses reach, with the outline of the reach of each Ei as solid white lines, and the saturated elastic line at E = 0 with the Bragg rings on it](figures/powder-magnon-long/trex_powder_magnon_long_ff_combined_sqe.png)

Together the 15 sub-pulses cover the whole band, 1 to 8 meV on both sides, from about 0.1 to
6 Å⁻¹. The resolution at these Ei is fine enough to show more than the edges of the band: bright
ridges cross inside it, where the energies of the magnon over a sphere of |Q| pile up. The map is
brightest at small |Q|, where the steep start of the band runs along the low-angle edge of the
coverage. Between the bands lies the elastic line, with the Bragg rings on it at 1.57, 2.22,
2.72 Å⁻¹, .... The frame overlap at the top of the later windows is in it too: the horizontal stripes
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
pixi run python -c "from mcdgs.diagnostics.trex.powder_magnon_long import page; page.main()"
```

This runs McStas, then `analyze`, which writes `trex_powder_magnon_long_ff_sqe.png`,
`trex_powder_magnon_long_ff_combined_sqe.png` and
`trex_powder_magnon_long_ff_time_distance.png` into the results folder.
`pixi run python -m mcdgs.diagnostics.trex.powder_magnon_long` only reduces the runs again,
without McStas; with `--simulate`, it runs `page.main`, McStas first.
