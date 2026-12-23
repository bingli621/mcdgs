# Choppers

LET has five choppers, named by their role as in
[Bewley et al. (2011)](https://doi.org/10.1016/j.nima.2011.01.173), Chopper 1 to 5 in the beam
order of ISIS: the pulse-shaping choppers `ps1` and `ps2`, the frame-overlap chopper `fo`, the
pulse-removal chopper `pr`, the contaminant-removal chopper `cr`, and the resolution choppers
`res1` and `res2`. The pulse-shaping and the resolution choppers are pairs of counter-rotating
disks, the others single disks. This page gives how their frequencies and delays follow
from the [control parameters](details.md#control-parameters), shows each disk as scippneutron
draws it, and what the cascade lets through, in chopper acceptance diagrams. Pictures and
diagrams are at the default parameters: `ei` = 3.7 meV, `de` `None`, the widest band, `res` =
`HF`, `pr_speed` = 100 Hz, `res_speed` = 200 Hz, `fo_phase` = 95000 µs and `pha_offset` = 80 µs.

## Frequencies

| Chopper | Frequency | At the defaults | Slits | Openings per second |
| ------- | --------- | --------------- | ----- | ------------------- |
| Pulse-shaping, `ps1`, `ps2` | `res_speed` / 4, or / 2 with `res` `HR` | 50 Hz | 6 | 300 |
| Frame-overlap, `fo` | 10 Hz, the source frequency | 10 Hz | 1 | 10 |
| Pulse-removal, `pr` | `pr_speed` | 100 Hz | 2 | 200 |
| Contaminant-removal, `cr` | `res_speed` / 2 | 100 Hz | 6 | 600 |
| Resolution, `res1`, `res2` | `res_speed` | 200 Hz | 2, one per channel, open together | 200 |

A chopper at a distance $L$ from the moderator that opens every $\tau$ passes, of the neutrons
that leave the moderator together, wavelengths a step apart:

$$
\Delta\lambda = \frac{3956\ \text{m Å/s} \times \tau}{L}.
$$

The pulse-shaping choppers, at 7.833 m, open every 1/300 s, so the wavelengths they pass are
1.684 Å apart. The resolution choppers, at 23.499 m, open every 1/200 s: 0.842 Å apart, half as
far. So of the neutrons that leave the moderator together, every other opening of the resolution
choppers receives some: one incident energy each, which LET measures together. The
contaminant-removal chopper, at 15.664 m, opens every 1/600 s, 0.421 Å apart, so it passes them
all.

The neutrons that leave the moderator later fly in each opening of the pulse-shaping choppers
with shorter wavelengths; those that leave 2.5 ms later would reach the resolution choppers at the
opening in between. The pulse-removal and the contaminant-removal choppers cut them off: of what
the pulse-shaping choppers pass, the pulse-removal chopper keeps the neutrons that left within
1.2 ms, and the contaminant-removal chopper within 0.8 ms (see the
[diagrams](#acceptance-diagrams)). The frame-overlap chopper turns once per pulse of the source,
with one slit of 93°: within a pulse, it passes almost all of what the pulse-shaping choppers
do.

The resolution choppers cut each sub-pulse shortest. Each disk has two slits, one for each
channel of the double funnel (see [Choppers](details.md#choppers)); `res` sets how wide each is,
7.5 mm for `HR`, 10 mm for `I` and 14 mm for `HF`, and the higher `res_speed`, the shorter each
opening. tof follows the beam axis, between the channels, and takes each disk as having one
slit as wide as the two: 15, 20 or 28 mm, the slit of LET_vanad.instr. Its openings are then
longer than those McStas gives through the channels.

**Counter-rotation.** The two pulse-shaping choppers, and the two resolution choppers, turn the
same way at the same frequency, the first with its axle below the beam (`beam_angle` 0°), the second with its axle
above it (180°). Turning the same way from opposite sides, their slit edges cross the beam in
opposite directions, so a pair opens and closes the beam faster than one disk.

## Delays

The delay of a disk is when its zero mark passes the beam. Every disk but the frame-overlap
chopper is phased so that its opening is centered on the beam when the neutrons of `ei`,
leaving the moderator at `pha_offset`, reach it: a slit, or for a resolution chopper its two
slits, each on its channel. They fly at $v = 437.393 \sqrt{E_i}$ m/s, with $E_i$ in meV: 841.343 m/s
at 3.7 meV, a wavelength of 4.70 Å. So

$$
\text{delay} = t_0 + \frac{L}{v} - \frac{\theta}{360° \times \nu},
$$

with $t_0$ = `pha_offset`, $L$ the flight path to the disk, $\nu$ its frequency and $\theta$ the
angle the disk turns from its zero mark to put its opening on the beam: 0° with the axle below
the beam, 180° above, as the opening is centered on the zero mark. The frame-overlap chopper
has its slit on the beam at `fo_phase` + 14500 µs.

| Disk | Flight path $L$ | `ei` arrives at | $\theta$ | Delay |
| ---- | --------------- | --------------- | -------- | ----- |
| `ps1` | 7.828 m | 9.384 ms | 0° | 9.384 ms |
| `ps2` | 7.838 m | 9.396 ms | 180° | −0.604 ms |
| `fo` | 8.200 m | | 0° | 109.5 ms |
| `pr` | 11.749 m | 14.045 ms | 0° | 14.045 ms |
| `cr` | 15.664 m | 18.698 ms | 0° | 18.698 ms |
| `res1` | 23.494 m | 28.004 ms | 0° | 28.004 ms |
| `res2` | 23.504 m | 28.016 ms | 180° | 25.516 ms |

The second disk of each pair turns half a turn, 10 ms at 50 Hz and 2.5 ms at 200 Hz, from its
zero mark to its slit. The frame-overlap chopper turns once in 100 ms, so its delay of 109.5 ms
is 9.5 ms into
each period of the source. [Chopper timing](details.md#chopper-timing) gives where the flight
paths come from.

## The disks

[`get_choppers`](../../reference/tof.md) turns each `NXdisk_chopper` of an instrument into a
scippneutron `DiskChopper`, by name and in beam order, with the same frequency, phase, radius and
slit height. With `as_built=True` it keeps the slits of each disk, which scippneutron draws with
`make_svg`; without, it gives the slits tof takes, one for each resolution chopper:

<!-- fmt:off -->
```python
from pathlib import Path

from mcdgs.instruments.let.model import LET
from mcdgs.tof import get_choppers

folder = Path(".")  # where the pictures go
--8<-- "src/mcdgs/diagnostics/let/choppers.py:draw_choppers"
```
<!-- fmt:on -->

| Disk | Frequency | Beam crosses the disk | Slits |
| ---- | --------- | --------------------- | ----- |
| `ps1` | 50 Hz | at the top | six of 10.622°, 60° apart |
| `ps2` | 50 Hz | at the bottom | six of 10.622°, 60° apart |
| `fo` | 10 Hz | at the top | one of 92.569° |
| `pr` | 100 Hz | at the top | two of 8.749°, 180° apart |
| `cr` | 100 Hz | at the top | six of 8.808°, 60° apart |
| `res1` | 200 Hz | at the top | two of 2.507°, at ±1.790° |
| `res2` | 200 Hz | at the bottom | two of 2.507°, at ±1.790° |

| `ps1` | `ps2` |
| :---: | :---: |
| ![The first pulse-shaping chopper, ps1](figures/choppers/chopper_ps1.svg) | ![The second pulse-shaping chopper, ps2](figures/choppers/chopper_ps2.svg) |

| `fo` | `pr` | `cr` |
| :---: | :---: | :---: |
| ![The frame-overlap chopper, fo](figures/choppers/chopper_fo.svg) | ![The pulse-removal chopper, pr](figures/choppers/chopper_pr.svg) | ![The contaminant-removal chopper, cr](figures/choppers/chopper_cr.svg) |

| `res1` | `res2` |
| :---: | :---: |
| ![The first resolution chopper, res1](figures/choppers/chopper_res1.svg) | ![The second resolution chopper, res2](figures/choppers/chopper_res2.svg) |

Each disk is seen from the source, with its zero mark at the top (`TDC`, blue). The slits are
cut out of the gray disk, with their edges labeled `begin` and `end`; the red line is where the
beam crosses the disk, and the arrow the sense of rotation. The arrows of all the disks point the
same way; the two pulse-shaping choppers, and the two resolution choppers, have the beam on
opposite sides, which is their counter-rotation. The drawing does not turn the disk by its phase: it is the disk as built,
not at any moment of the pulse.

The disks have no beam window, as `DiskChopper` in LET_vanad.instr has none: the slit alone sets
how much of the beam passes. The red line is the beam axis; the slits of a resolution chopper
are on either side of it, where the two channels cross the disk. The acceptance diagrams and
tof follow the beam axis only, with one slit for each resolution chopper.

## Acceptance diagrams

The acceptance diagram follows the pulse, a rectangle in time and wavelength, through the
choppers with scippneutron's chopper cascade. After each chopper, what is left is moved back to
the source, so the diagram shows which times and wavelengths leaving the moderator each chopper
accepts. See [Acceptance diagram of T-Rex](../trex/choppers.md#acceptance-diagram) for more.

The moderator of LET has no pulse length: its pulse rises within 0.1 ms and tails off over ms
(see [Source](source.md)). The rectangle runs from 0 to 3.2 ms, by when the moderator has emitted
99.9 % of its neutrons, and `acceptance_diagram` needs that end, `time_max`, for an ISIS
moderator.

<!-- fmt:off -->
```python
from mcdgs.tof import acceptance_diagram

--8<-- "src/mcdgs/diagnostics/let/choppers.py:acceptance"
```
<!-- fmt:on -->

### Over the band of the source

![The chopper acceptance diagram of LET at the default parameters, over the band of the source, 0.1 to 10 Å](figures/choppers/let_acceptance.png)

The band of the source at the defaults, the widest, 0.1 to 10 Å. Each chopper is drawn over the
ones before it, in turbo from the source to the last chopper. The pulse-shaping and the
frame-overlap choppers keep a slanted stripe from each opening of the pulse-shaping choppers; the
frame-overlap chopper, open for 26 ms of each 100, passes almost all of what the pulse-shaping
choppers do. The pulse-removal chopper keeps of each stripe the neutrons that left the moderator
within 1.2 ms, and the contaminant-removal chopper within 0.8 ms. The resolution choppers keep a
short piece of six of
them, 1.684 Å apart, each of the neutrons that leave within 0.36 ms:

| Sub-pulse | Wavelength | Incident energy |
| --------- | ---------- | --------------- |
| 1 | 1.284 to 1.354 Å | 47.0 meV |
| 2 | 2.967 to 3.038 Å | 9.08 meV |
| 3 | 4.649 to 4.721 Å, `ei` | 3.73 meV |
| 4 | 6.334 to 6.405 Å | 2.02 meV |
| 5 | 8.018 to 8.088 Å | 1.26 meV |
| 6 | 9.702 to 9.771 Å | 0.86 meV |

The incident energies are those of the middle of each piece. Below 1.28 Å nothing passes: the
stripe of the next opening of the pulse-shaping choppers would be 1.684 Å shorter, below 0 Å.

### With the band of LET_vanad.instr

![The chopper acceptance diagram of LET with de = 1.1, the band of LET_vanad.instr](figures/choppers/let_acceptance_de_1.1.png)

The same choppers with `de` = 1.1, as LET_vanad.instr has it: 3.364 to 4.07 meV, 4.483 to
4.932 Å.

- The pulse-shaping and the frame-overlap choppers keep two slanted stripes, one from each of
  two openings of the pulse-shaping choppers.
- The pulse-removal chopper removes the second stripe, of the neutrons that leave the moderator
  late and fly in the next opening of the pulse-shaping choppers, and keeps of the first those
  that left within 0.81 ms; the contaminant-removal chopper
  within 0.79 ms.
- The resolution choppers keep a short piece of it: one sub-pulse, from 4.649 to 4.721 Å, of the neutrons
  that leave the moderator within 0.36 ms. That is the incident energy, `ei`, at 4.70 Å.

The next sub-pulses are 1.684 Å away, outside this band: at `de` = 1.1 the source simulates one
incident energy only.

The title is `let.running_conditions()`: `ei`, `res` and the frequencies of the choppers in beam
order, PS, FO, PR, CR and RES, those of the two disks of a pair joined by a slash. Unlike [tof](../../how-to/simulate-the-choppers-with-tof.md),
the diagram follows no neutrons: it is exact and fast, but the pulse is a rectangle, not the shape
of the pulse of the moderator.

[`mcdgs.diagnostics.let.choppers`](../../reference/diagnostics.md) makes the pictures and the
diagrams, and `pixi run docs-diagnostics` runs it.
