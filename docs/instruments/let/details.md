# Technical details

LET is modeled as
[LET_vanad.instr](https://github.com/bingli621/md_norm/blob/main/runs/LET_vanad_medium/LET_vanad.instr)
has it, with its values: every component, in its order and at its place, with the same
parameters, but for three parts, which follow LET as
[Bewley et al. (2011)](https://doi.org/10.1016/j.nima.2011.01.173) and
[Klenø et al. (2014)](https://doi.org/10.3233/JNR-140010) describe it:

- the **double funnel**: around the resolution choppers the beam runs in two channels, where
  LET_vanad.instr has one funnel to 20 mm (see [Guides](#guides));
- the resolution choppers have **two slits** each, one for each channel (see
  [Choppers](#choppers));
- the **detector** spans −40° to 140°, where LET_vanad.instr has 5° to 140° (see
  [Detector](#detector)).

One default differs too: the source simulates the widest band, 0.1 to 10 Å, where
LET_vanad.instr simulates the band of one incident energy (see [Source](#source)). The beamline
is straight: every component is on the beam axis, along z from the moderator face, but for the
two channels of the double funnel. Three more things differ in form, not in what McStas
computes (see [Differences from LET_vanad.instr](#differences)): the choppers are
`NXdisk_chopper`, the monitors `Monitor_nD`, and the chopper timings are computed in Python.
Before the double funnel, the two slits and the detector, run in McStas at 10⁹ rays with `de` =
1.1, the model agreed with LET_vanad.instr on every monitor and on the detector within the
statistics.

[LET](index.md) shows the whole model as McStas draws it. [Instrument layout](#instrument-layout)
lists every component with its position. The code is in
[`mcdgs.instruments.let`](../../reference/let.md).

## Control parameters

The instrument parameters of LET_vanad.instr, with its defaults.

| Parameter | Default | Meaning |
| --------- | ------- | ------- |
| `ei` | 3.7 meV | Incident energy the choppers are phased to. |
| `de` | `None` | The source simulates `ei / de` to `ei * de`. `None` is the widest band, 0.1 to 10 Å; LET_vanad.instr has 1.1. |
| `pr_speed` | 100 Hz | Frequency of the pulse-removal chopper. |
| `res_speed` | 200 Hz | Frequency of the resolution choppers. The contaminant-removal chopper turns at half of it, the pulse-shaping choppers at a half or a quarter, by `res`. |
| `fo_phase` | 95000 µs | Phase of the frame-overlap chopper. |
| `pha_offset` | 80 µs | Time at which the neutrons of `ei` leave the moderator, for every chopper but the frame-overlap chopper, and for the time monitors. |
| `res` | `HF` | Resolution: `HR`, `I` or `HF`, which set the slits of the resolution choppers and the frequency of the pulse-shaping choppers. |
| `snout` | `out` | The snout in or out. |
| `monitors_on` | 1 | 1 records `monitor1` to `monitor6`. |
| `movable_monitors` | 0 | 1 records the monitors at the movable guide. |
| `omega` | 0.0 deg | Goniometer rotation about +y, as on CSPEC; LET_vanad.instr has none. |
| `source_masked` | `False` | `True` masks the source: it emits only the neutrons the choppers can let through (see [Masked source](masked-source.md)). LET_vanad.instr has no such source. |

`monitors_on`, `movable_monitors` and `omega` reach McStas as they are, and `source_masked` as 1 or
0. The others reach it through the frequency and delay of each disk, the band of the source, the
limits of the monitors, the slits of the resolution choppers and the length of the snout. A new
value, through `update_ctrl_params`, gives each of these its new value, and keeps any other change
made to the components.

## Instrument layout

`print(let)` lists the control parameters, the McStas instrument parameters they give, and every
component in the order of the beam. For each component, `at` and `rotated` are its
placement in the `.instr` file, `at` relative to the component named under `at_relative` and
`rotated` to the one under `rotated_relative`, or to the origin where that is `-`. `position` is
where it ends up in the lab frame. Lengths are in m and angles in deg.

??? abstract "print(let)"

    ```text
    --8<-- "docs/instruments/let/figures/overview/let_print.txt"
    ```

[`mcdgs.diagnostics.let.overview`](../../reference/diagnostics.md) makes the printout, and
`pixi run docs-diagnostics` runs it.

## Source

`Polygon_Commodus_I3`, the hydrogen moderator of ISIS target station 2, from its McStas table for
LET, `Let_TS2_HydroMod_Upgrade2021_8cmThick.mcstas`. With `source_masked` `False`, the default, its
mask is off, and it emits as the plain `Commodus_I3` of LET_vanad.instr. The table is an MCNP tally
of the neutrons leaving the moderator toward the beamline: their intensity per energy and emission
time, per µA of proton current. McStas draws each neutron from it and sends it from the moderator
face toward the focusing rectangle, the entrance of the shutter.

| Parameter | Value |
| --------- | ----- |
| Moderator face | 0.12 m × 0.12 m |
| Focusing rectangle | 0.04 m × 0.09 m, 1.68 m on |
| Energy band | 0.1 to 10 Å, 0.818 to 8180 meV, at the default `de`, `None`; `ei / de` to `ei * de` with a number |
| Pulse frequency | 10 Hz, that of target station 2 |

With `de` `None`, the default, the source simulates the widest band, 0.1 to 10 Å, as T-Rex and
CSPEC do: every incident energy the choppers pass within it reaches the sample, six at the
default `ei` (see [Choppers](choppers.md#acceptance-diagrams)). The energies are those McStas
gives the neutrons of 10 and 0.1 Å, from their speed. LET_vanad.instr has `de` = 1.1, a band in
energy around `ei`, which holds the one incident energy `ei`: 3.364 to 4.07 meV at 3.7 meV. It
holds two energy bins of the table, which change at 3.594 meV: their time profiles, mixed, are the
pulse of the band.

tof draws the same pulse from the same table (see [`mcdgs.tof.isis`](../../reference/tof.md)), and
[Source](source.md) compares the two at the entrance of the shutter.

## Guides

Every section is straight or tapered, with $R_0$ = 0.995, $\alpha$ = 4.38 Å and $W$ = 0.003 Å⁻¹
on every side. The sections of LET_vanad.instr are each a `Guide_channeled` of one channel. Up to
the movable guide, `m` is 0, which leaves the m-values of each pair of sides: 2 on the left and
right, 3 on the top and bottom. The movable guide and the snout have `m` = 4 on every side.
Positions are of the entrance, in m; widths and heights in mm.

| Section | From, m | Length, m | Width in → out | Height in → out | m sides, top and bottom |
| ------- | ------- | --------- | -------------- | --------------- | ----------------------- |
| `shutter` | 1.680 | 1.980 | 40 | 90 | 2, 3 |
| `insert` | 3.740 | 2.500 | 40 | 90 | 2, 3 |
| `after_insert` | 6.300 | 1.514 | 40 | 90 | 2, 3 |
| `between_ps_and_fo` | 7.852 | 0.312 | 40 | 90 | 2, 3 |
| `between_fo_and_pr` | 8.236 | 3.499 | 40 | 90 | 2, 3 |
| `between_pr_and_cr` | 11.765 | 3.886 | 40 | 90 | 2, 3 |
| `between_cr_and_movable` | 15.681 | 5.800 | 40 | 90 → 63.9 | 2, 3 |
| `movable_guide` | 21.489 | 0.8813 | 40 | 63.9 → 57.18 | 4 |
| `funnel_left`, `funnel_right` | 22.373 | 1.107 | 20 → 10 each | 57.11 → 48.68 | 3.8 |
| `tank_section_left`, `tank_section_right` | 23.520 | 1.1 | 10 → 20 each | 48.4 → 40 | 3.8 |
| `snout` | 24.622 | 0.23 in, 0 out | 40 | 40 | 4 |

Out, the snout is 0 m long, and its entrance, 40 mm by 40 mm, still limits the beam.

### The double funnel

LET compresses the beam into two channels at the resolution choppers, so that their slits can be
narrow without losing the flux of a wide beam (Bewley et al. 2011, Fig. 3). Around the
resolution choppers, the model follows that design:

- the movable guide stays 40 mm wide, where LET_vanad.instr narrows it to 31.1 mm;
- the funnel splits the 40 mm into two channels, `funnel_left` at x = +10 mm and
  `funnel_right` at x = −10 mm, each narrowing from 20 to 10 mm. At the entrance they touch;
  at the exit, at the resolution choppers, they are 10 mm apart;
- the tank section widens them back, `tank_section_left` and `tank_section_right`, each from 10
  to 20 mm: 40 mm together at the snout, which is 40 mm wide, where LET_vanad.instr has 20 mm.
  So the beam at the sample is 40 mm wide, as Bewley et al. give it.

Each channel is a `Guide_gravity`, without gravity, with m = 3.8 on every side, as Bewley et al.
give the funnel. The heights are those of LET_vanad.instr. The two channels of a section are a
McStas `GROUP`: a neutron goes through the one whose entrance it reaches, and one that reaches
neither, on the wall between them or outside them, is absorbed.

## Choppers

Five choppers, named by their role as in
[Bewley et al. (2011)](https://doi.org/10.1016/j.nima.2011.01.173), Chopper 1 to 5 in the beam
order of ISIS: the pulse-shaping choppers `ps1` and `ps2`, the frame-overlap chopper `fo`, the
pulse-removal chopper `pr`, the contaminant-removal chopper `cr`, and the resolution choppers
`res1` and `res2`. The pulse-shaping and the resolution choppers are pairs of disks 10 mm apart,
straddling their place: 7.833 m and 23.499 m. Each disk but the resolution choppers has its
slits evenly spaced, the first centered on its zero mark.

| Disk | Flight path, m | Slits | Radius, m | Slit height, m | Axle |
| ---- | -------------- | ----- | --------- | -------------- | ---- |
| `ps1` | 7.828 | 6 of 10.622°, 60° apart | 0.35 | 0.095 | Below |
| `ps2` | 7.838 | 6 of 10.622°, 60° apart | 0.35 | 0.095 | Above |
| `fo` | 8.200 | 1 of 92.569° | 0.6 | 0.107 | Below |
| `pr` | 11.749 | 2 of 8.749°, 180° apart | 0.34 | 0.09 | Below |
| `cr` | 15.664 | 6 of 8.808°, 60° apart | 0.338 | 0.09 | Below |
| `res1` | 23.494 | 2 of 2.507° (`HF`), at ±1.790° | 0.35 | 0.06 | Below |
| `res2` | 23.504 | 2 of 2.507° (`HF`), at ±1.790° | 0.35 | 0.06 | Above |

LET_vanad.instr gives each disk the width of its slits, `xwidth`, where the beam crosses it:
$r - h/2$ from the axle, for a disk of radius $r$ and slits $h$ high. The angle of the slit is
the one that chord subtends there,

$$
\theta_0 = 2 \arcsin \frac{x_\text{width}}{2 (r - h/2)}.
$$

The disks have no beam window: the slit, not a window, sets how wide the beam passes. Every disk
has a timing jitter of 0.7 µs, and absorbs what passes outside it.

**The resolution choppers.** LET_vanad.instr gives each one slit, 15 mm wide for `HR`, 20 mm
for `I` and 28 mm for `HF`. Here each has two, one for each channel of the double funnel, as the
disks of LET have (Klenø et al. 2014, Fig. 4), each half as wide: 7.5, 10 and 14 mm, so 1.343°,
1.791° and 2.507°. The two pass as wide a beam together as the one slit of the file. They are
centered on either side of the zero mark, at the angle where each channel, 10 mm to the side,
crosses the disk 0.32 m from the axle: $\arctan(10/320)$ = 1.790°. When the zero mark is on the
beam, both slits are on their channels, on both disks.

tof follows the beam axis, where the wall between the two channels is. It takes each resolution
chopper as having one slit, centered on the zero mark, as wide as the two together: 5.014° at
`HF`, the slit of LET_vanad.instr. On one ray, the pair is open while both slits cover it, so tof
opens for the 28 mm of that slit, where McStas opens for the 14 mm of one slit on the middle of
a channel, and for 9 mm averaged over the channel: the sub-pulses of tof are longer.

The second disk of each pair has its axle above the beam, the first below. Turning the same way,
the two cross the beam in opposite directions: they open and close it faster than one disk.

## Chopper timing

Each disk takes its frequency and delay from the McStas instrument parameters `nu_<name>` and
`delay_<name>`, computed as in LET_vanad.instr:

| Disks | Frequency |
| ----- | --------- |
| `ps1`, `ps2` | `res_speed` / 4, or / 2 with `res` `HR`: 50 Hz |
| `fo` | 10 Hz, the source frequency |
| `pr` | `pr_speed`: 100 Hz |
| `cr` | `res_speed` / 2: 100 Hz |
| `res1`, `res2` | `res_speed`: 200 Hz |

Every disk but the frame-overlap chopper has the center of a slit on the beam when the neutrons
of `ei`, leaving the moderator at `pha_offset`, reach it. They fly at $v = 437.393 \sqrt{E_i}$ m/s, with $E_i$
in meV, McStas's own conversion: 841.343 m/s at 3.7 meV, a wavelength of 4.70 Å. The delay of
a disk is when its zero mark passes the beam,

$$
\text{delay} = t_0 + \frac{L}{v} - \frac{\text{phase}}{360° \times \nu},
$$

with $t_0$ = `pha_offset`, $L$ the flight path, $\nu$ the frequency and phase the angle from the
center of the first slit to the beam: 0° for a disk with its axle below, 180° for one with its
axle above. The frame-overlap chopper has its slit on the beam at `fo_phase` + 14500 µs, 109.5 ms at the
default, which is 9.5 ms into each 100 ms period.

| Disk | Delay at the default, ms |
| ---- | ------------------------ |
| `ps1` | 9.3842 |
| `ps2` | −0.6039 |
| `fo` | 109.5 |
| `pr` | 14.0446 |
| `cr` | 18.6979 |
| `res1` | 28.0044 |
| `res2` | 25.5163 |

The second disk of each pair is half a turn behind its first, from its axle above the beam: its
delay is that of LET_vanad.instr less half a period, 10 ms for the pulse-shaping choppers and
2.5 ms for the resolution choppers. Its slit is on the beam at the same time.

The slit edges of each disk reach McStas as an array of their own, declared in the `.instr` file
as `<name>_slit_edges`. See the [McStas instrument file](instr-file.md).

[Choppers](choppers.md) draws each disk and the acceptance diagrams of the cascade, and
[Time-distance diagram](time-distance.md) follows the neutrons through it.

## Monitors

Each monitor is a `Monitor_nD` that leaves the neutrons unchanged. Up to the resolution choppers
each records the same as the monitor of LET_vanad.instr at its place, over the same window and
bins; at the sample there are two of a different kind (see [below](#at-the-sample)).

| Monitor | At, m | Window, mm | Records | Records when |
| ------- | ----- | ---------- | ------- | ------------ |
| `monitor1` | 7.827, before `ps1` | 60 × 100 | time, 100 bins | `monitors_on` 1 |
| `monitor2` | 7.839, after `ps2` | 60 × 100 | time, 100 bins | `monitors_on` 1 |
| `monitor3` | 8.201, after `fo` | 60 × 100 | time, 100 bins | `monitors_on` 1 |
| `monitor4` | 11.750, after `pr` | 60 × 100 | time, 100 bins | `monitors_on` 1 |
| `monitor5` | 15.665, after `cr` | 60 × 80 | time, 100 bins | `monitors_on` 1 |
| `movable_front_psd`, `movable_front_divergence` | 21.485 | 60 × 80 | x, y, 50 × 50; divergence ±3°, 50 × 50 | `movable_monitors` 1 |
| `movable_back_psd`, `movable_back_divergence` | 22.372 | 60 × 80 | x, y, 100 × 100; divergence ±3°, 50 × 50 | `movable_monitors` 1 |
| `monitor6` | 23.505, after `res2` | 60 × 60 | time, 100 bins | `monitors_on` 1 |
| `sample_psd` | 25, before the sample | 80 × 100 | x, y, 100 × 100 | always |
| `sample_monitor` | 25 | 80 × 100 | time against wavelength, 10 µs × 400 bins | always |

Each time monitor spans the times the neutrons of the band reach it, from the moderator at
`pha_offset`: from those of the shortest wavelength to those of the longest.

### At the sample

Two monitors record the beam that reaches the sample, where it is, its time of arrival and its
wavelength:

- `sample_psd`, the position, as the `PSD_monitor` of LET_vanad.instr there, in 100 × 100 bins;
- `sample_monitor`, a map of the time of arrival against the wavelength. Its wavelength axis is
  the band of the source in 400 bins: 0.1 to 10 Å at the default `de`, `None`, and 4.483 to
  4.932 Å at `de` = 1.1. Its time axis runs from the fastest neutron of the band, leaving the
  moderator at once, to the slowest, leaving 3.2 ms late, by when the moderator has emitted
  99.9 % of its neutrons, in bins of 10 µs. A new `ei` or `de` gives it its axes again.

Both are 80 mm × 100 mm, wider than the beam, 40 mm × 40 mm at the end of the double funnel and
spreading from there; LET_vanad.instr has 40 mm × 60 mm, which with the double funnel would cut
the beam at its edges. LET_vanad.instr also has a `Divergence_monitor`, a `TOF_monitor` of the
arrival of `ei` and an `E_monitor` there, which are left out: `sample_monitor` gives the time of
arrival and the wavelength of every neutron of the band.

## Sample

The model has no sample unless one is given. That of LET_vanad.instr is
`vanadium_tube()` in [`mcdgs.instruments.let.samples`](../../reference/let.md): an `Incoherent`
hollow cylinder 24 mm across and 4 mm high, with walls 0.25 mm thick, of vanadium. It scatters
in every direction, a neutron interacts with a probability of 0.2, and it absorbs a neutron it
does not scatter, so the direct beam does not reach the detector. `LET(sample=vanadium_tube())`
puts it at `sample_pos`, after the monitors there.

## Detector

`banana_detector`, a `Monitor_nD` cylinder 3.5 m around the sample and 4 m high, centered on the
beam. It spans −40° to 140° from the beam, positive toward +x, as Bewley et al. (2011) give
LET, where LET_vanad.instr has 5° to 140°. It has 295 pixels across, each 0.610° wide, as wide
as the 221 of LET_vanad.instr over 135°, by 136 in height, numbered from 0 as Mantid does. 4 m
high, it reaches ±29.7° above and below the beam, the ±30° of LET. It is one bank: a neutron
that goes straight through the sample reaches it near 0°, unless the sample absorbs it, as the
vanadium tube does. It lists every neutron that reaches it, with its pixel and time. The arm
`detector_arm` of LET_vanad.instr, at the sample and turned 90° about y, is kept, though nothing
is placed on it.

## Differences from LET_vanad.instr { #differences }

Besides the double funnel, the two slits of the resolution choppers, the detector and the
monitors at the sample, with
`de` = 1.1, what McStas computes is the same; how the file says it differs:

- **Choppers.** Each `DiskChopper` is an `NXdisk_chopper` with the same slits, radius, height,
  jitter and absorption, and no beam window, as `DiskChopper` has none. LET_vanad.instr turns
  the second disk of each pair by 180° about the beam; here its `beam_angle` is 180°, which puts
  its axle above the beam, with its delay half a turn earlier.
- **Monitors.** Each `TOF_monitor`, `PSD_monitor` and `Divergence_monitor` up to the
  resolution choppers is a `Monitor_nD` over the same window, axis, limits and bins. The time monitors record in s, not
  µs, and the position monitors in m, not cm.
- **Timings.** LET_vanad.instr computes the delays, the band and the limits of the monitors in
  its `INITIALIZE`, from its instrument parameters. Here they are computed in Python from the
  control parameters, with the same formulas and McStas's own constants, and McStas takes the
  results. `res` and `snout` must be one of the values of LET_vanad.instr, `HR`, `I` or `HF`, and
  `in` or `out`.
- **The band of the source.** `de` defaults to `None`, the widest band, 0.1 to 10 Å, where
  LET_vanad.instr has 1.1. With `de` = 1.1, the model is that of LET_vanad.instr.
- **Names.** The choppers by their role, from `ps1` and `ps2` for `LET_Chopper1_disk1` and
  `LET_Chopper1_disk2` to `res1` and `res2` for those of Chopper 5, and the control parameters
  after them: `pr_speed`, `res_speed` and `fo_phase` for `ch3_speed`, `ch5_speed` and `ch2_phase`.
  The rest in the lower case of McDGS: `monitor1`
  for `Monitor1`, `sample_pos` for the arm `sample`, `tank_section_left` and
  `tank_section_right` for the two channels in place of `tanksection`, and `movable_guide` for
  `moveable_guide`.

The places of the monitors after a chopper and of the disks of a pair are sums of the distances
of LET_vanad.instr, such as 8.200 + 0.001 m, rounded to 1 nm.
