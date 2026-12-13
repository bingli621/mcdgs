# McStas instrument file

This is the McStas instrument file the model generates, at the default
[control parameters](details.md#control-parameters). The chopper timings, `nu_<name>` and
`delay_<name>`, `monitors_on`, `movable_monitors` and the goniometer angle `omega` are the defaults of its instrument
parameters. [`mcdgs.diagnostics.let.overview`](../../reference/diagnostics.md) writes it to
`mcdgs_workspace/LET/builds/LET/` and copies it here; `pixi run docs-diagnostics` runs it. The tests
check that this copy matches the current code.
Download it, or expand it below:

[Download LET.instr](figures/overview/LET.instr){ .md-button download="LET.instr" }

??? abstract "LET.instr"

    ```c
    --8<-- "docs/instruments/let/figures/overview/LET.instr"
    ```

## How the components are placed

McStasScript's `show_diagram()` draws the components of the same file in beam order. Each blue
arrow points from a component to the one it is placed `AT ... RELATIVE` to, and each red arrow to
the one it is `ROTATED ... RELATIVE` to; `ABSOLUTE` is the lab frame. The color of a box is the
kind of McStas component. Every component up to the sample position is placed relative to
`origin`, at its distance from the moderator, and the monitors, the sample and the detector
relative to `sample_pos`.
[`mcdgs.diagnostics.let.overview`](../../reference/diagnostics.md) draws it with the instrument
file.

![The legend of show_diagram(): the colors of the kinds of McStas component, and the blue and red arrows](figures/overview/let_diagram_legend.png)

???+ abstract "show_diagram()"

    ![McStasScript's diagram of the components of LET and what each is placed relative to](figures/overview/let_diagram.png)
