# LET

LET is the cold-neutron direct geometry spectrometer of ISIS, on target station 2. The model is
that of
[ISIS_LET.instr](https://github.com/mccode-dev/McCode/blob/main/mcstas-comps/examples/ISIS/ISIS_LET/ISIS_LET.instr),
the LET example of McStas: the moderator of LET, straight guides 25 m to the sample, five
choppers, and a cylindrical detector 3.5 m around the sample. [Technical details](details.md)
lists every component, with its position, and describes each part.

Here is the model at the default [control parameters](details.md#control-parameters), as McStas
draws it: from above, from the side, around the sample and along the beam, in m. The second view
from above and the view from the side are stretched across the beam; the others have the same
scale on their two axes.

In all views but the first, a name with an arrow, in the color of the component, marks the center
of every component in view except the guide segments. `sample_pos` and `detector_arm` are McStas
`Arm` components: positions that others are placed on, drawn as axes 0.2 m long, with no effect on
the neutrons; the view along the beam does not name them. Components at the same place share a
label.

## Seen from above

![LET seen from above, from the source to the detector, at the same scale on both axes](figures/overview/overview_top_equal.png)

First, the whole instrument from the source to the banana detector, at the same scale on both axes:
x from −3 to 4 m over 31 m in z. This is its true shape: the guide is straight and a few cm wide, so
it is a thin line. The next view stretches x so that the width of the guide shows.

![LET seen from above, z along the beam and x across it](figures/overview/overview_top.png)

z is along the beam and x across it (projection `zx`). x is stretched about 8 times more than z: the
view runs from −1 to 1 m in x over 34 m in z. The gray lines at the origin are the
drawing of the source. The guides follow in alternating colors, from the shutter at 1.68 m to the
snout at 24.6 m, 40 mm wide up to the movable guide at 21.5 m, then narrowing to 20 mm before the
resolution choppers. The thin lines across the beam are the chopper disks, seen edge on: the
pulse-shaping choppers `ps1` and `ps2` at 7.83 m, the frame-overlap chopper `fo` at 8.2 m, the
largest, the pulse-removal chopper `pr` at 11.75 m, the contaminant-removal chopper `cr` at 15.66 m
and the resolution choppers `res1` and `res2` at 23.5 m. The sample position is at 25 m. The line
near 28.5 m is the banana detector.

These figures need McStas, so they are not made with the site:
[`mcdgs.diagnostics.let.overview`](../../reference/diagnostics.md) draws them with
McStasScript's `show_instrument` (mcdisplay), and `pixi run docs-diagnostics` runs it. They show
the instrument as of that run.

## Seen from the side

![LET seen from the side, z along the beam and y up](figures/overview/overview_side.png)

z is along the beam and y up (projection `zy`). y is stretched about 6 times more than z: the view
runs from −1.4 to 1 m in y over 34 m in z. It leaves out the banana detector, which would cover the
last choppers. The guides are 90 mm high up to the contaminant-removal chopper, and from there
narrow to 40 mm at the snout. The disks reach above or below the beam, from their axles: those of
`ps2` and `res2` are above it, all others below. The frame-overlap chopper, 0.6 m in radius, reaches
the lowest.

## Around the sample

![The end of LET and its detector, from above, at the same scale on both axes](figures/overview/overview_sample_top.png)

From above again, from 20 to 30.5 m along the beam. The banana detector is the arc, 3.5 m around the
sample position, from −40° to 140° from the beam, positive on the side of +x. Before the sample are
the movable guide, with a pair of monitors at each end, the funnel, the resolution choppers seen
edge on, the tank section and the snout, which is out, 0 m long, at the default.

![The end of LET and its detector, from the side, at the same scale on both axes](figures/overview/overview_sample_side.png)

The same from the side. The detector is 4 m high, centered on the beam. It is drawn transparent, so
that the resolution choppers and the sample position show through it.

## From sample to source

![LET seen against the beam, x across it and y up](figures/overview/overview_along_beam.png)

x is across the beam and y up (projection `xy`), with the components drawn on top of each other and
nearly transparent, so that those behind show. The view runs from −1.2 to 1.2 m in x and from −1.4
to 1 m in y. It leaves out the source and the detector, which would cover the rest: it draws the
components from after the source to the snout. The guides are the small rectangle at the center.

The disks of all choppers but the frame-overlap chopper are 0.34 to 0.35 m in radius. Those
above the beam are `ps2` and `res2`, which cross the beam the other way (see
[Choppers](details.md#choppers)); all others are below it. The largest disk, below, is `fo`, the
frame-overlap chopper, 0.6 m in radius, with a single slit of 93°. The arrow of each name leads to the
middle of its disk. mcdisplay colors the components in turn, from the first one drawn, so a
component has another color here than in the other views.
