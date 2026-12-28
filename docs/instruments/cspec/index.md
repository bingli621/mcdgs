# CSPEC

The CSPEC model at the default [control parameters](details.md#control-parameters), as McStas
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

![CSPEC seen from above, from the source to the sample, at the same scale on both axes](figures/overview/overview_top_equal.png)

First, the whole instrument from the source to the sample, at the same scale on both axes: x
from −10 to 8 m over 175 m in z. This is its true shape. The guide is a few cm wide, so it is a thin
line, and its curve is barely visible. Each guide segment is a rectangle with its ends square to
the beam, turned a little from the one before it to follow the curve. The next view stretches x
so that the curve and the width of the guide show.

![CSPEC seen from above, z along the beam and x across it](figures/overview/overview_top.png)

!!! note "The guide segments are rectangles, not parallelograms"
    x is stretched about 47 times more than z in this view. A stretch along one axis does not
    keep angles: the slanted long sides of a turned segment slant about 47 times more, while
    its ends, almost parallel to x, stay almost vertical. So each rectangle is drawn as a
    parallelogram, and the more the segment is turned, the more it leans. The view above
    shows the true shape. Where the guide widens or narrows, the segments are tapered: that
    change of width is real, only exaggerated.

z is along the beam and x across it (projection `zx`). x is stretched: the view runs from −0.9 to
1.1 m in x over 210 m in z, so that the curve shows. The gray lines at the origin are the drawing
of the source. The guides follow it in alternating colors up to `sample_pos`, 160.0 m along the
beam, and drawn as wide as they are. The horizontal curve takes the beam axis to x ≈ −0.13 m in the
S-bender, and the straight guides on to x ≈ 0.35 m at the sample. The guide widens from 70 to 115
mm after 54 m and narrows to 23 mm toward the sample. The thin lines across the beam are the
chopper disks, seen edge on: `bw1` near 15 m, `bw2` near 20 m, `bw3` and the pulse-shaping choppers
near 105 m, and the RRM and monochromatic choppers near 158.5 m. The lines near 163.5 m are three
of the detector panels.

These figures need McStas, so they are not made with the site:
[`mcdgs.diagnostics.cspec.overview`](../../reference/diagnostics.md) draws them with
McStasScript's `show_instrument` (mcdisplay), and `pixi run docs-diagnostics` runs it. They show
the instrument as of that run.

## Seen from the side

![CSPEC seen from the side, z along the beam and y up](figures/overview/overview_side.png)

!!! note "The guide segments of the S-bender are not parallelograms"
    y is stretched about 41 times more than z in this view, so the guide segments of the
    S-bender, turned to follow its vertical curve, look like parallelograms too, for the same
    reason as in the view from above.

z is along the beam and y up (projection `zy`). y is stretched: the view runs from −1.4 to 0.9 m in
y over 210 m in z. It leaves out the detector, which would cover the last choppers. The guide drops 0.422 m in the vertical
S-bender, from the entrance of the guide system at 1.9 m to 54.4 m, and is level after it.
The guide is drawn as wide as it is high: it widens from 55 to 111 mm from about 54 m, narrows
again from about 93 m, and narrows to 49 mm toward the sample. The gray block at the origin is
the drawing of the source, and the vertical lines are the chopper disks, seen edge on.

## Around the sample

![The end of CSPEC and its detector, from above, at the same scale on both axes](figures/overview/overview_sample_top.png)

From above again, from 155 to 166 m along the beam. The twelve detector panels stand 3.5 m around
the sample position, from 137° to −25° from the beam, positive on the side of +x. The direct beam
leaves through the gap between `detector_panel_9` and `detector_panel_10`. Before the sample are
the end of the guide, the RRM and monochromatic choppers seen edge on, and the focusing nose,
`nose_vertical` and `nose_horizontal`.

![The end of CSPEC and its detector, from the side, at the same scale on both axes](figures/overview/overview_sample_side.png)

The same from the side. The panels are 3.5 m high, centered on the height of the beam, and drawn
transparent, so that the choppers and the sample position show through them. `detector_panel_8`
and `detector_panel_11` overlap in this view, and so do `detector_panel_9` and
`detector_panel_10`: they are on opposite sides of the beam.

## From sample to source

![CSPEC seen against the beam, x across it and y up](figures/overview/overview_along_beam.png)

x is across the beam and y up (projection `xy`), with the components drawn on top of each other
and nearly transparent, so that those behind show. The view runs from −1.0 to 1.3 m in x and from
−1.3 to 0.8 m in y. It leaves out the source,
which would cover the rest: it draws the components from `arm_iscs` to the focusing nose. The guides
run from y = 0 at the source down to y = −0.42 m after the S-bender, and from x ≈ 0.02 m at the
entrance of the guide system, through x ≈ −0.13 m in the S-bender, to x ≈ 0.35 m at the sample.

The chopper disks are 0.7 m across, each to one side of the beam, with the arrow of its name to the
middle of the disk. mcdisplay colors the components in turn, from the first one drawn, so a
component has another color here than in the other views.

| Disks | Choppers | Position | Side of the beam |
| ----- | -------- | -------- | ---------------- |
| Upper left | `bw1`, `bw2` | x ≈ −0.08 to −0.10 m, y ≈ −0.05 to −0.10 m | Above |
| Middle | `bw3`, `ps1` | x ≈ 0.11 m, y = −0.42 m | Above |
| Lower left | `ps2` | x ≈ 0.12 m, y = −0.42 m | Below |
| Right, upper | `mc1` | x ≈ 0.34 m, y = −0.42 m | Above |
| Right, lower | `rrm`, `mc2` | x ≈ 0.34 m, y = −0.42 m | Below |

The notches at the edge of the disks are the slits. The axle of each disk, above or below the
beam, is not in CSPEC_nl-specs_1.E.xlsx: see [Choppers](details.md#choppers).
