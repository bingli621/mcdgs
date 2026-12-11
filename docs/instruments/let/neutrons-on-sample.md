# Neutrons on sample

`LETToSample`, in
[`mcdgs.diagnostics.let.neutrons_on_sample`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/let/neutrons_on_sample.py),
compares McStas and [tof](../../how-to/simulate-the-choppers-with-tof.md) at the sample position
of LET, 25 m from the source. On the way are all the guides and all the
[choppers](choppers.md): McStas models both, tof only the choppers. The page shows what reaches
the sample, in time and wavelength, and where the two models differ, over the widest band of the
source, the default, and over the band of LET_vanad.instr; and, from McStas, where the neutrons
cross the sample position. It follows [Neutrons on sample of CSPEC](../cspec/neutrons-on-sample.md).

## The setup

`LETToSample` is `LET` up to the sample: without a sample, and without the detector and the arm
of LET_vanad.instr after it. Its control parameters are those of `LET`. It has one time and
wavelength monitor that LET does not, `source_monitor`, right after the source: the entrance of
the shutter, as on [Source](source.md), where both models see the same beam. At the sample it
reads `sample_monitor`, the time and wavelength monitor of LET there (see
[Monitors](details.md#at-the-sample)).

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/let/neutrons_on_sample.py:instrument"
```
<!-- fmt:on -->

`sample_monitor`, 80 mm × 100 mm, records one 2D map of time against wavelength. Its wavelength
axis is the band of the source in 400 bins; its time axis runs from the fastest neutron of the
band, leaving at once, to the slowest, leaving 3.2 ms late, in bins of 10 µs. A new `ei` or `de`
gives both monitors their axes again.

Where the neutrons cross the sample position is in `sample_psd`, the position monitor of LET
there: 80 mm × 100 mm, in 100 × 100 bins, wider than the beam.

`main` runs the setup twice, with 1e8 McStas neutrons and 1e7 tof neutrons and seed 1: at the
default parameters, over the widest band, 0.1 to 10 Å, and with `de` = 1.1, the band of
LET_vanad.instr, as in the second [time-distance diagram](time-distance.md).

## Scale and transmission

tof is brought to n/s as on [Neutrons on sample of CSPEC](../cspec/neutrons-on-sample.md#scale-and-transmission).
The scale is set at `source_monitor`, where both models see the same beam. At `sample_monitor`
a transmission $T$ on top of it stands for what the guides take out, tuned so that both models
have the same total there:

$$
T = \frac{\text{McStas total at the sample monitor}}{\text{tof neutrons at the sample monitor} \times \text{scale}}
$$

| | At the defaults | With `de` = 1.1 |
| --- | --- | --- |
| McStas at `source_monitor` | 9.501e8 n/s | 3.600e7 n/s |
| Scale, per tof neutron | 95.01 n/s | 3.603 n/s |
| McStas at `sample_monitor` | 6.468e4 n/s, 6.81e-5 of the source | 1.792e4 n/s, 4.98e-4 of the source |
| tof neutrons at `sample_monitor` | 34,718 of 1e7 | 172,412 of 1e7 |
| $T$ | 0.0196 | 0.0289 |

The intensities are per µA of proton current, as those of `Commodus_I3`.

## At the defaults

### On linear scales

![McStas and tof at the sample monitor of LET at the default parameters, on linear scales](figures/neutrons-on-sample/let_neutrons_on_sample.png)

The maps of both models on one linear color scale, then the wavelength spectrum and the time
profile of both, with error bars and the points joined by lines. Six sub-pulses reach the sample,
10.64 ms and 1.68 Å apart, one for each opening of the pulse-shaping choppers whose neutrons
the resolution choppers pass (see [Choppers](choppers.md#frequencies)). On the maps each is a dot; in the spectrum and the profile, a
spike.

| Sub-pulse | At the sample | Wavelength | McStas | tof | McStas / tof |
| --------- | ------------- | ---------- | ------ | --- | ------------ |
| 1 | 8.52 ms | 1.34 Å | 3.87e3 n/s | 1.56e4 n/s | 0.25 |
| 2 | 19.15 ms | 3.02 Å | 2.65e4 n/s | 3.12e4 n/s | 0.85 |
| 3 | 29.79 ms | 4.69 Å, `ei` | 1.84e4 n/s | 1.20e4 n/s | 1.53 |
| 4 | 40.43 ms | 6.37 Å | 9.25e3 n/s | 3.91e3 n/s | 2.37 |
| 5 | 51.07 ms | 8.05 Å | 4.22e3 n/s | 1.40e3 n/s | 3.03 |
| 6 | 61.71 ms | 9.73 Å | 2.41e3 n/s | 568 n/s | 4.25 |

The two models agree in the time and the wavelength of every sub-pulse, to 5 µs and 0.003 Å, but
not in how the intensity is spread over the band: McStas has more of the long wavelengths, by a
factor that grows from 0.25 at 1.34 Å to 4.3 at 9.7 Å. The single transmission of 0.0196 is thus
an average. The guides pass more of the long wavelengths than of the short ones, as guides do,
since the largest angle a supermirror reflects grows with the wavelength, and tof has no guides.
Which guides of LET cut the short wavelengths most has not been studied yet.

### On log scales

![McStas and tof at the sample monitor of LET at the default parameters, on log scales](figures/neutrons-on-sample/let_neutrons_on_sample_log.png)

The same, on log scales: the maps three decades deep, in viridis with the empty bins in white,
and the spectrum and the profile on a log intensity axis. Nothing reaches the sample between the
sub-pulses.

### The patches

![The center of mass of each patch at the sample monitor of LET at the default parameters](figures/neutrons-on-sample/let_neutrons_on_sample_patches.png)

A patch is a run of time bins with neutrons; a gap of more than 1 ms starts the next one.
`find_patches` gives the center of mass of each, and `plot_patches` draws them: McStas as filled
circles, tof as hollow squares, colored by intensity on one log scale. Both models have six. Each
sub-pulse of tof is also drawn: a black cross at its incident wavelength when it reaches the
sample, and its arrival window at the detector as a gray band, with a thin line when its elastic
neutrons arrive ([below](#arrival-windows-at-the-detector)).

### The beam across the sample position

![The beam of McStas at the sample position of LET: the map of x against y, and its profile along each axis](figures/neutrons-on-sample/let_neutrons_on_sample_xy.png)

The map of `sample_psd`, in n/s per bin, with both axes to the same scale, and its profiles:
summed over y, against x, and summed over x, against y, with the errors of McStas. tof has no x
and y, so this figure is of McStas alone.

The beam is centered on the axis, with a full width at half maximum of 37.3 mm in x and 37.6 mm
in y: the double funnel widens it back to 40 mm, the width Bewley et al. (2011) give at the
sample. All of it is within `sample_psd`, 80 mm × 100 mm: it reaches ±30 mm in x and ±40 mm in
y, where `sample_psd` of LET_vanad.instr, 40 mm × 60 mm, would cut it in x. The last guide, the tank section, ends 0.38 m before the
sample, its two channels 40 mm wide together and 40 mm high, and the snout, out, is 0 m long:
the beam spreads from there.

## With the band of LET_vanad.instr

`de` = 1.1, as LET_vanad.instr has it, around the default `ei`: 3.364 to 4.07 meV, 4.483 to
4.932 Å.

![McStas and tof at the sample monitor of LET with de = 1.1, on linear scales](figures/neutrons-on-sample/let_neutrons_on_sample_de_1.1.png)

One sub-pulse reaches the sample, 29.79 ms after the pulse, from 4.65 to 4.72 Å, its mean at
4.694 Å in McStas and 4.692 Å in tof: the incident energy `ei`, 3.7 meV, with 1.79e4 n/s, as at
the defaults. In time it is under 0.1 ms long, the opening of the resolution choppers.

Its wavelength and time are slanted on the map: the shorter wavelengths left the moderator
later, and reach the sample at the same time as the longer ones. McStas has less of the short
wavelengths than tof, and its time profile is narrower and higher: 12 µs RMS, where tof has
23 µs. tof follows the beam axis and takes each resolution chopper as one slit as wide as its
two, 28 mm at `HF` (see [Choppers](details.md#choppers)), where McStas sends the neutrons
through the two channels of the double funnel, each crossed by a slit 14 mm wide: on the middle
of a channel the pair is open half as long as tof's, and less away from it. The beam of LET is
also 4 cm wide at the other choppers, and in McStas the two disks of a pair overlap for less time
away from the axis. With a beam 0.1 mm across on the axis, the two models agree within the
statistics at every monitor up to the contaminant-removal chopper
(`test_the_tof_choppers_of_let_pass_what_mcstas_passes_on_the_axis` in the tests); on the axis,
McStas has the wall between the channels after it.

![McStas and tof at the sample monitor of LET with de = 1.1, on log scales](figures/neutrons-on-sample/let_neutrons_on_sample_de_1.1_log.png)

On log scales, McStas has a weak tail of the sub-pulse to shorter wavelengths, down to 4.63 Å,
three decades below its peak, where tof stops at 4.65 Å: away from the axis, the neutrons meet
the edges of the slits a little earlier or later, which tof leaves out.

![The center of mass of the patch at the sample monitor of LET with de = 1.1](figures/neutrons-on-sample/let_neutrons_on_sample_de_1.1_patches.png)

## Arrival windows at the detector

Each sub-pulse reaches the sample with its own incident energy Ei. A neutron the sample scatters
reaches the banana detector, 3.5 m further, sooner if it gains energy and later if it loses it.
`subpulse_windows` gives the window in which the neutrons of each sub-pulse arrive, for an energy
transfer E from −0.8 Ei to 0.8 Ei, with the functions of the
[reduction package](../../reference/reduction.md):

1. `find_patches` finds the sub-pulses at `sample_monitor`, the patches with at least 2 % of the
   intensity of the strongest.
2. `incident_flight` gives each its Ei, from the flight from the source, leaving it at
   `pha_offset`, to the sample.
3. `sample_monitor` is at the sample, so the time of a sub-pulse there is when it reaches the
   sample.
4. `arrival_window` gives when the neutrons of each reach the detector, with Ef = Ei − E: the
   window opens with the fastest, E = −0.8 Ei, and closes with the slowest, E = 0.8 Ei. The
   elastic neutrons, E = 0, fly through the sample without changing speed, and arrive in
   between.

At the defaults:

--8<-- "docs/instruments/let/figures/neutrons-on-sample/let_neutrons_on_sample_windows.txt"

The times are from the start of the pulse. The sub-pulse at 9.73 Å holds 1.8 % of the tof
neutrons of the strongest, under the 2 %, so it has no window here, though it reaches the sample.
Each window is longer for the longer wavelengths, 1.8 ms at 1.34 Å and 10.6 ms at 8.07 Å, since
slower neutrons spread more over the 3.5 m, while the sub-pulses stay 10.64 ms apart. So the gap
from the close of one window to the opening of the next, the last column, shrinks with the
wavelength, from 10.0 to 3.3 ms; the windows do not overlap.

With `de` = 1.1, one sub-pulse:

--8<-- "docs/instruments/let/figures/neutrons-on-sample/let_neutrons_on_sample_de_1.1_windows.txt"

## Making the figures

The figures need McStas, so they are not made with the site: `pixi run docs-diagnostics` makes
them again, with the other files of the LET pages. To make them yourself, run:

```bash
pixi run python -m mcdgs.diagnostics.let.neutrons_on_sample
```

At its defaults, `main` runs 1e8 McStas neutrons and 1e7 tof neutrons, with seed 1, and saves the
figures to `mcdgs_workspace/LET/results/let_neutrons_on_sample/`, or to the folder given with `--out`.
