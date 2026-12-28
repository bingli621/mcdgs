# T-Rex

The T-Rex model at the default [control parameters](details.md#control-parameters), as McStas
draws it: from above, from the side, along the beam and around the sample, in m. The second view
from above and the view from the side are stretched across the beam; the others have the same
scale on their two axes. [Technical details](details.md) lists every component, with its position,
and describes each part.

In all views but the first, a name with an arrow, in the color of the component, marks the center
of every component in view except the guide segments. The names starting with `arm_`, and
`sample_pos`, are of McStas `Arm` components: positions that others are placed on, drawn as axes
0.2 m long, with no effect on the neutrons; the view along the beam does not name them. Components
at the same place share a label.

## Seen from above

![T-Rex seen from above, from the source to the detector, at the same scale on both axes](figures/overview/overview_top_equal.png)

First, the whole instrument from the source to the banana detector, at the same scale on both axes: x
from −10 to 8 m over 180 m in z. This is its true shape. The guide is a few cm wide, so it is a thin
line, and its curve is barely visible. Each guide segment is a rectangle with its ends square to
the beam, turned a little from the one before it to follow the curve. The next view stretches x
so that the curve and the width of the guide show.

![T-Rex seen from above, z along the beam and x across it](figures/overview/overview_top.png)

!!! note "The guide segments are rectangles, not parallelograms"
    x is stretched about 46 times more than z in this view. A stretch along one axis does not
    keep angles: the slanted long sides of a turned segment slant about 46 times more, while
    its ends, almost parallel to x, stay almost vertical. So each rectangle is drawn as a
    parallelogram, and the more the segment is turned, the more it leans. The view above
    shows the true shape.

z is along the beam and x across it (projection `zx`). x is stretched: the view runs from −0.7 to
1.4 m in x over 215 m in z, so that the curve shows. The gray lines at the origin are the drawing
of the source. The guides follow it in alternating colors up to `sample_pos`, 163.8 m along the
beam, and drawn as wide as they are: the curve takes the beam axis about 0.83 m across, and the
guide narrows toward the sample. The thin lines across the beam are the chopper disks, seen edge
on: `bw1` near 32 m, `bw2` near 40 m, the pulse-shaping choppers near 108 m and the monochromatic
choppers near 162 m. The line near 166.8 m is the banana detector.

These figures need McStas, so they are not made with the site:
[`mcdgs.diagnostics.trex.overview`](../../reference/diagnostics.md) draws them with McStasScript's
`show_instrument` (mcdisplay), and `pixi run docs-diagnostics` runs it. They show the instrument as of
that run.

## Seen from the side

![T-Rex seen from the side, z along the beam and y up](figures/overview/overview_side.png)

z is along the beam and y up (projection `zy`). y is stretched about 44 times more than z: the view
runs from −1.1 to 1.1 m in y over 215 m in z. It leaves out the banana detector, which would cover
the last choppers. The guide stays level: it curves only across the beam. It widens from 30 to 85 mm
in height over the first 42 m, and narrows again from about 124 m, to 30 mm toward the sample. The
gray block at the origin is the drawing of the source. The vertical lines are the chopper disks,
seen edge on: `bw1`, `bw2` and `mc2` reach below the beam, `ps1`, `ps2` and `mc1` above it.

## Around the sample

![The end of T-Rex and its detector, from above, at the same scale on both axes](figures/overview/overview_sample_top.png)

From above again, from 159 to 169 m along the beam. The banana detector is the arc, 3 m around the
sample position, from −36° to 144° from the beam, positive on the side of +x. The beamstop is just
in front of it, on the beam. Before the sample are the end of the guide, the monochromatic
choppers seen edge on, and the slit after them, `slit_mc`.

![The end of T-Rex and its detector, from the side, at the same scale on both axes](figures/overview/overview_sample_side.png)

The same from the side. The detector is 2.2 m high and lowered by 0.3 m, so it reaches farther below
the beam than above it. It is drawn transparent, so that the choppers and the sample position show
through it.

## From detector to source

![T-Rex seen against the beam, x across it and y up](figures/overview/overview_along_beam.png)

x is across the beam and y up (projection `xy`), with the components drawn on top of each other
and nearly transparent, so that those behind show. The view runs from −0.8 to 1.7 m in x and from
−1.2 to 1.2 m in y. It leaves out the source and
the banana detector, which would cover the rest: it draws the components from `source_monitor`
to the beamstop. The guides are the narrow band at y = 0, running from x ≈ 0 near the source to
x ≈ 0.83 m at the sample.

The chopper disks are 0.7 m across, each to one side of the beam. The two disks of `bw1` and
`bw2`, and of `ps1` and `ps2`, sit on the same side and overlap. `mc1` and `mc2` sit on
opposite sides. The arrow of each name leads to the middle of its disk. mcdisplay colors the
components in turn, from the first one drawn, so a component has another color here than in the
other views.

| Disk | Choppers | Position | Side of the beam |
| ---- | -------- | -------- | ---------------- |
| Left | `bw1`, `bw2` | x ≈ 0.01 to 0.03 m | Below |
| Middle | `ps1`, `ps2` | x ≈ 0.41 m | Above |
| Right, upper | `mc1` | x ≈ 0.82 m | Above |
| Right, lower | `mc2` | x ≈ 0.82 m | Below |

The notches at the edge of the disks are the slits. The four of each pulse-shaping chopper are
the clearest: two of 20° and two of 35°. [Choppers](choppers.md) draws each disk on its own and
explains its frequency, delay and counter-rotation, and its acceptance diagram shows what the
choppers pass; [Simulate the choppers with tof](../../how-to/simulate-the-choppers-with-tof.md)
follows neutrons through them.
