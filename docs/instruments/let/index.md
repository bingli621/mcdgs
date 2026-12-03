# LET

LET is the cold-neutron direct geometry spectrometer of ISIS, on target station 2. The model is
that of [LET_vanad.instr](https://github.com/bingli621/md_norm/blob/main/runs/LET_vanad_medium/LET_vanad.instr):
the moderator of LET, straight guides 25 m to the sample, five choppers, and a cylindrical
detector 3.5 m around the sample. [Technical details](details.md) lists every component, with
its position, and describes each part.

Here is the model at the default [control parameters](details.md#control-parameters), as McStas
draws it, in m: from above and from the side, stretched across the beam; the end of the beamline
and the detector from above, at the same scale on both axes; and along the beam.

## Seen from above

![LET seen from above, z along the beam and x across it](figures/overview/overview_top.png)

z is along the beam and x across it (projection `zx`). x is stretched: the view runs from −0.8
to 0.8 m in x over 27 m in z, so that the guides show. The gray lines at the origin are the
drawing of the source. The guides follow in alternating colors, from the shutter at 1.68 m to the
snout at 24.6 m, 40 mm wide, but for the double funnel around the resolution choppers, two
channels that narrow to 10 mm, 10 mm apart, and widen back (see
[The double funnel](details.md#the-double-funnel)). The thin lines across the beam are the
chopper disks, seen edge on: the pulse-shaping choppers at 7.83 m, the frame-overlap chopper at
8.2 m, the largest, the pulse-removal chopper at 11.75 m, the contaminant-removal chopper at
15.66 m and the resolution choppers at 23.5 m. The sample position is at 25 m. The detector is
left out: it has a view of its own,
[below](#around-the-sample).

These figures need McStas, so they are not made with the site:
[`mcdgs.diagnostics.let.overview`](../../reference/diagnostics.md) draws them with
McStasScript's `show_instrument` (mcdisplay), and `pixi run docs-diagnostics` runs it. They show
the instrument as of that run.

## Seen from the side

![LET seen from the side, z along the beam and y up](figures/overview/overview_side.png)

z is along the beam and y up (projection `zy`), stretched likewise: −0.8 to 0.8 m in y over 27 m
in z. The guides are 90 mm high up to the contaminant-removal chopper, and from there narrow to
40 mm at the snout. The disks reach above or below the beam, from their axles: those of `ps2`
and `res2` are above it, all others below, and the frame-overlap chopper, 0.6 m in radius,
reaches past the bottom of the view.

## Around the sample

![The end of LET and its detector, from above, at the same scale on both axes](figures/overview/overview_sample_top.png)

From above again, at the same scale on both axes, from 20 to 29 m along the beam. The detector
is the arc, 3.5 m around the sample position, from −40° to 140° from the beam, positive on the
side of +x. It is 4 m high. Before the sample are the movable guide, the two channels of the
funnel, the resolution choppers seen edge on, the two channels of the tank section and the
snout, which is out, 0 m long, at the default.

## From sample to source

![LET seen against the beam, x across it and y up](figures/overview/overview_along_beam.png)

x is across the beam and y up (projection `xy`), at the same scale on both axes, with the
components from after the source to the last disk drawn on top of each other. It leaves out the
source, which would cover the rest. The guides are the small rectangle at the center.

The disks of all choppers but the frame-overlap chopper are 0.34 to 0.35 m in radius. Those
above the beam are `ps2` and `res2`, which cross the beam the other way (see
[Choppers](details.md#choppers)); all others are below it. The largest disk, below, is the
frame-overlap chopper, 0.6 m in radius, with a single slit of 93°. mcdisplay colors the components in turn, in the
order of the instrument, so tell the disks apart by where they are.
