# Focusing nose

The guide exchanger, the last element of the CSPEC guide before the sample, holds one of two ends:
the unfocused guide W03-10-01, or the focusing nose, which focuses the beam toward the sample. The
control parameter `focused` chooses between them. CSPEC_nl-specs_1.E.xlsx leaves the guide
exchanger to be defined, so neither end is from the sheet (FIXME).

The nose is two nested mirror optics, McStas `FlatEllipse_finite_mirror` (C. Herb et al.,
Nucl. Instrum. Meth. A 1040, 2022). Each is a stack of mirrors, each mirror curved along
the beam into an ellipse with the same two focal points as the others. One optic focuses in y, the
other in x.

## The setup

Both ends start at `arm_guide_exchanger`, 31 mm after the exit of W03-09-02, at 158.86 m along the
beam, and 1.144 m before `sample_pos`. Each acts only when its `WHEN` condition holds:

| Component | `WHEN` | What it is |
| --------- | ------ | ---------- |
| `arm_guide_exchanger` | always | The start of the guide exchanger, along the trajectory. |
| `guide_10_01` | `focused==0` | The unfocused guide W03-10-01, straight, 750 mm long, 22.6 mm wide and 49 mm high, m = 3.5. |
| `nose_vertical` | `focused==1` | The first optic, rotated 90° about z, so it focuses in y. |
| `nose_horizontal` | `focused==1` | The second optic, 10 mm after the first, which focuses in x. |

The nose is 751 mm long. Each optic has 4 mirrors on each side of the axis. The focal points are
along the beam from the start of the nose:

| | `nose_vertical` | `nose_horizontal` |
| --- | --- | --- |
| Focuses in | y | x |
| Mirrors from the start of the nose | 0 to 0.45 m | 0.46 to 0.751 m |
| First focal point (`LStart`, also `sourceDist`) | −4.0 m | 0.01 m |
| Second focal point (`LEnd`) | 1.1 m, 44 mm before `sample_pos` | 1.01 m, 134 mm before `sample_pos` |
| Outermost mirror from the axis at the start (`r_0`) | 25.5 mm | 11.2 mm |
| Mirrors on each side (`nummirror`) | 4 | 4 |

In `FlatEllipse_finite_mirror`, each focal point is given from the start of the optic: `LStart`
is −4.0 m for the first and −0.45 m for the second, `LEnd` 1.1 m and 0.55 m. The mirrors of both
optics are the same: m = 3.5 on both sides of each mirror (`mf`, `mb`), which both reflect
(`doubleReflections` = 1), with $R_0$ = 0.99, $Q_c$ = 0.021 Å$^{-1}$, $\alpha$ = 6.07 Å and
$W$ = 0.003 Å$^{-1}$. Each mirror is 0.3 mm thick (`mirror_width`) and 0.1 m wide across its
focusing plane (`mirror_sidelength`).

`focused` is a control parameter of `CSPEC`, False by default, and reaches McStas as the
instrument parameter `focused`, 1 or 0. Both ends are in the instrument file, so a run chooses one
without building the instrument again, such as `sim.run(..., focused=1)`.

## Seen from the side and from above

The instrument of this page is `CSPEC` with the focusing nose. mcdisplay draws every component,
whatever its `WHEN`, so the unfocused guide is taken out, and so are the detector panels, which
would cover the end of the guide:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/cspec/focusing_nose.py:instrument"
```
<!-- fmt:on -->

![The focusing nose of CSPEC, from the side and from above](figures/focusing-nose/cspec_focusing_nose.png)

Both views run from 158.6 to 160.0 m in z, from the end of W03-09-02 to the sample, and are
stretched across the beam: y from −0.45 to −0.395 m from the side, x from 0.33 to 0.36 m from
above. The beam axis is at y = −0.4224 m, and turns from x = 0.343 to 0.347 m.

- From the side (projection `zy`), the green block on the left is the end of W03-09-02. The dark
  blue lines are the 8 mirrors of `nose_vertical`, from 158.86 to 159.31 m: 4 on each side of
  the axis, which lean toward it, toward their focal point behind the nose. The magenta block is
  `nose_horizontal` seen from the side: its mirrors are 0.1 m high, wider than the view. The
  yellow lines mark `arm_guide_exchanger`, and the cyan line at 160.0 m is `sample_pos`.
- From above (projection `zx`), the blue block is `nose_vertical` seen from above, its mirrors
  0.1 m wide. The magenta lines are the 8 mirrors of `nose_horizontal`, from 159.32 to 159.61 m,
  4 on each side of the axis. The outer ones curve: this part of their ellipse holds its widest
  point, halfway between the two focal points.

[Focusing nose comparison](nose-comparison.md) compares the beam of the nose at the sample, and
on a powder, with that of the unfocused guide.

The figure needs McStas, so it is not made with the site:
[`mcdgs.diagnostics.cspec.focusing_nose`](../../reference/diagnostics.md) draws it with
McStasScript's `show_instrument` (mcdisplay), and `pixi run docs-diagnostics` runs it. It shows the
instrument as of that run.
