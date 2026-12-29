# Design the choppers for RRM

A pulsed source gives a chopper spectrometer time to measure with several incident energies per
pulse, one after the other. This is **repetition rate multiplication**, RRM, and it takes choppers
whose distances, frequencies and delays fit together. This page chooses them step by step for
`SimpleDGS`, a direct geometry spectrometer at the ESS, reduced to its principle:

- The **bandwidth chopper**, `bw`, at 20 m, lets through a band of wavelengths around
  the central one, `lambda0`.
- The **pulse-shaping chopper**, `ps`, at 108 m, cuts a short pulse out of the long one of the
  source.
- The **monochromatic chopper**, `mc`, at 162 m, lets through the neutrons of that pulse that arrive
  while it is open. Each opening picks one wavelength.
- The **sample position** is at 164 m, and the **detector** is part of a cylinder 3 m around it.
- Three **monitors** record the beam: `pre_sample_monitor` before the sample, `sample_monitor` at its
  position, which only a simulation can do with a sample in place, and `beamstop_monitor` after it.

`SimpleDGS` is no real instrument, and its dimensions are round numbers. It works as T-Rex and CSPEC
do, and is about as long. The page takes its length, its guide, its detector and the 10° slits of
`ps` and `mc` as given. [Build an instrument](build-an-instrument.md) then writes it in Python.

The source gives 14 pulses per second, 71.4 ms apart. With one wavelength from each, the detector
would wait most of that time. So the choppers let several through, each with its own incident energy.
The factor `rrm` sets how many.

![The time-distance diagram of SimpleDGS at rrm = 4, two pulses: from each, three bundles of colored lines that start together at the source and spread out toward the detector](../instruments/simple_dgs/figures/simulate-the-choppers-with-tof/simple_dgs_time_distance.png)

Each line is a neutron: time runs across, and distance from the source up. The colored ones reach
the detector. The black lines are the choppers: a neutron crosses one only where it is open.
[Simulate the choppers with tof](simulate-the-choppers-with-tof.md) shows how to draw this diagram.

## 1. Choose the band

The slow neutrons of one pulse must not arrive with the fast ones of the next, so only a band of
wavelengths may pass. For it to reach the sample within one source period, it can be at most

$$\Delta\lambda_\mathrm{max} = \frac{h}{m_n} \frac{1}{14\ \mathrm{Hz} \times L_\mathrm{sample}} = 1.7\ \mathrm{Å}, \qquad L_\mathrm{sample} = 164\ \mathrm{m}.$$

The longer the instrument, the narrower the band. `SimpleDGS` takes less, $\Delta\lambda$ = 1.2 Å.
With 1.7 Å, the wavelengths at the two edges of the band would be cut, and the last one of a pulse
would reach the sample together with the first one of the next.

## 2. Pick the wavelengths with `mc`

The disk of `mc` has one slit, so it opens once per turn. It turns `rrm` times per source period:

$$f_\mathrm{mc} = \texttt{rrm} \times 14\ \mathrm{Hz}.$$

Neutrons that leave the source together reach `mc` in the order of their wavelengths, the shortest
first, and each opening lets one wavelength through. From one opening to the next, $1/f_\mathrm{mc}$
later, the wavelength grows by

$$\delta\lambda = \frac{h}{m_n} \frac{1}{f_\mathrm{mc}\, L_\mathrm{mc}} = \frac{1.74\ \mathrm{Å}}{\texttt{rrm}}, \qquad L_\mathrm{mc} = 162\ \mathrm{m}.$$

## 3. Open `ps` for each of them

`ps` sets when the neutrons leave the source, and how sharp each wavelength is. It is closer to the
source than `mc`, so the wavelengths have spread out less there: they pass it closer together in time,
in proportion to the distance, 108/162 = 2/3 of the time between them at `mc`. So `ps` must open 3/2
times as often. It has one slit too, so it turns 3/2 times as fast:

$$f_\mathrm{ps} = \frac{L_\mathrm{mc}}{L_\mathrm{ps}}\, f_\mathrm{mc} = \frac{3}{2} \times \texttt{rrm} \times 14\ \mathrm{Hz}.$$

At any other frequency, some wavelengths would find `ps` closed, or leave the source at another time
than the rest, where its pulse is weaker.

## 4. Cut the band with `bw`

`ps` and `mc` alone would pass every wavelength $\delta\lambda$ apart, however long. `bw` lets through
only the band of step 1. It turns at 14 Hz, so it opens once for each pulse. Its slit is as wide as
the disk turns while the band passes, at $L_\mathrm{bw}$ = 20 m:

$$\theta = 360° \times 14\ \mathrm{Hz} \times \frac{m_n L_\mathrm{bw}}{h}\, \Delta\lambda = 30.6°.$$

Its distance is a compromise. Closer to the source, the edges of the band blur, because the neutrons
leave over some time, about 1 ms before and after `t0_offset`: at 20 m that blurs them by 0.2 Å,
at 10 m by 0.4 Å. Farther away, the next turn of `bw` lets through slow neutrons that are not so slow:
at 20 m those around 16 Å, at 30 m those around 11 Å.

![The disk of bw, with one slit of 30.6°](../instruments/simple_dgs/figures/build-an-instrument/chopper_bw.svg){ width="300" }
![The disk of ps and of mc, with one slit of 10°](../instruments/simple_dgs/figures/build-an-instrument/chopper_ps.svg){ width="300" }

The disk of `bw`, then that of `ps`, which is the same as that of `mc`. The beam crosses the disks at
the top. TDC, the top dead center, is the zero mark, from which the edges of the slit are measured.

## 5. Repeat with every source pulse

Every source pulse must find the choppers in the same place. So each must turn a whole number of
times per source period: `bw` turns once, `mc` `rrm` times and `ps` 3/2 `rrm` times, so `rrm` must be
even. This is why the ratio of the distances of `ps` and `mc` is a simple fraction.

## 6. Set the delays

The delays choose which wavelengths pass. All three choppers are phased to `lambda0`, which always
passes, in the middle of the band. The others follow, $\delta\lambda$ apart on both sides of it.

The delay is the time at which the middle of the slit is on the beam. A neutron of wavelength
$\lambda_0$ leaves the moderator at $t_0$, `t0_offset`, and flies the distance $L$ to the
chopper, so

$$t_\mathrm{delay} = t_0 + \frac{L}{v(\lambda_0)}, \qquad v(\lambda_0) = \frac{h}{m_n \lambda_0}.$$

For `ps` at 2 Å it is 1.70 ms + 54.60 ms = 56.30 ms.

## What `rrm` changes

| `rrm` | `bw` | `mc` | `ps` | $\delta\lambda$ | Wavelengths at `lambda0` = 2 Å |
| ----- | ---- | ---- | ---- | --------------- | ------------------------------ |
| 2 | 14 Hz | 28 Hz | 42 Hz | 0.87 Å | **2.00** Å |
| 4, the default | 14 Hz | 56 Hz | 84 Hz | 0.44 Å | 1.56, **2.00**, 2.44 Å |
| 8 | 14 Hz | 112 Hz | 168 Hz | 0.22 Å | (1.35), 1.56, 1.78, **2.00**, 2.22, 2.44, (2.65) Å |

The two in parentheses are at the edges of the band: `bw` lets only a little of them through.

A higher `rrm` gives more incident energies, and sharper ones, since faster choppers are open for less
time; but each has fewer neutrons.

## The finished design

| Component | Distance from the moderator | Dimensions |
| --------- | --------------------------- | ---------- |
| Guide | 2 m to `mc`, with a gap of 2 cm at `bw` and at `ps` | Straight, 3 × 3 cm, m = 3 |
| `bw` | 20 m | Disk of radius 0.35 m, one slit, 30.6° wide and 5 cm high |
| `ps` | 108 m | Disk of radius 0.35 m, one slit, 10° wide and 5 cm high |
| `mc` | 162 m | The same as `ps` |
| `pre_sample_monitor` | 162.5 m, after the guide and `mc` | 10 × 10 cm |
| `sample_monitor` | 164 m, at the sample position | 10 × 10 cm |
| `beamstop_monitor` | 166.5 m, after the sample and before the detector | 10 × 10 cm |
| `banana_detector` | 3 m around the sample position | From −30° to 120° in the horizontal plane, 2 m high |

The flight of the neutrons between `pre_sample_monitor` and `beamstop_monitor` gives their incident
energy (see [Determine the incident energy](determine-the-incident-energy.md)).

## Real instruments: T-Rex and CSPEC

Both work the same way, with more disks.

[T-Rex](../instruments/trex/choppers.md#frequencies) has the same ratio of distances,
162/108 = 3/2. Its pulse-shaping disks have two slits for each mode, so they open twice per
turn, and turn at 3/4 of the frequency of the monochromatic choppers. A half turn swaps the two slits,
so they need not make whole turns per source period, only open a whole number of times: `rrm` must be
even here too. T-Rex has two disks where
`SimpleDGS` has one: the pairs of pulse-shaping and monochromatic disks open and close the beam faster,
and the second bandwidth chopper also stops the slow neutrons that the first lets through a turn later.

[CSPEC](../instruments/cspec/choppers.md#frequencies) has that ratio too, 158.5/105.7 = 3/2. Its
pulse-shaping disks have three slits, so they turn at 1/2 of the frequency of the monochromatic
choppers. These disks are in pairs as well, and there are three bandwidth choppers. Instead of `rrm`,
you set the frequency of the monochromatic choppers, `nu_mc`, and a number `n`.

What `SimpleDGS` does not have is the **RRM chopper** of CSPEC, just before the monochromatic ones. It
turns at `nu_mc` / `n`, so it passes only every `n`-th of their openings. The wavelengths are then `n`
times as far apart, and as sharp as before. In `SimpleDGS`, a lower `rrm` also spreads the wavelengths
out, but makes them less sharp, since `ps` and `mc` turn more slowly.

## Where to go from here

[Build an instrument](build-an-instrument.md) writes `SimpleDGS` from this design. Then
[Simulate the choppers with tof](simulate-the-choppers-with-tof.md) checks that the choppers let
through the wavelengths they should.
