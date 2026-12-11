"""The time-distance diagram of LET, from its tof model.

tof takes the monitors of LET as detectors, and its banana detector as one, 3.5 m beyond the
sample, so the rays reach the detector.

:func:`main` writes, at the default control parameters:

- ``let_time_distance.png``: the time-distance diagram of one pulse, from
  :func:`.time_distance_diagram`;
- ``let_time_distance_params.txt``: the parameters of that run, from
  :func:`.time_distance.parameters_table`;
- ``let_time_distance_de_1.1.png``: the same with ``de`` = ``FILE_DE``, the band of
  LET_vanad.instr, which holds one incident energy, ``ei``.

One pulse: the neutrons that reach the detector do so within about 75 ms, and the next pulse
leaves 100 ms after the first. It needs only mcdgs and tof. Run the module for them::

    pixi run python -m mcdgs.diagnostics.let.time_distance --out FOLDER
"""

from pathlib import Path

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.time_distance import parameters_table
from mcdgs.instruments.let.model import LET, Params
from mcdgs.instruments.let.sources import FILE_DE
from mcdgs.tof import time_distance_diagram

N_PULSES = 1
"""Pulses of the diagram."""
VISIBLE_RAYS = 2000
"""Most rays drawn per pulse, of the neutrons that reach the detector."""
BLOCKED_RAYS = 5000
"""Most rays drawn per pulse, in gray, of the neutrons a chopper stops."""


# --8<-- [start:instrument]
def define_instrument() -> LET:
    """Return the instrument of this diagnostic: :class:`.LET` at its default parameters."""
    params = Params()  # the default control parameters
    return LET(params=params)


# --8<-- [end:instrument]


def control_parameters(let: LET) -> list[tuple[str, str]]:
    """Return the control parameters of LET that set the source and the choppers, as rows.

    Parameters
    ----------
    let:
        The instrument.

    Returns
    -------
    :
        ``ei``, ``de``, ``res``, ``pr_speed``, ``res_speed``, ``fo_phase`` and ``pha_offset``,
        each with its value and unit.
    """
    p = let.params
    return [
        ("`ei`", f"{p.ei:g} meV"),
        ("`de`", "`None`, the widest band" if p.de is None else f"{p.de:g}"),
        ("`res`", f"`{p.res}`"),
        ("`pr_speed`", f"{p.pr_speed:g} Hz"),
        ("`res_speed`", f"{p.res_speed:g} Hz"),
        ("`fo_phase`", f"{p.fo_phase:g} µs"),
        ("`pha_offset`", f"{p.pha_offset * 1e6:g} µs"),
    ]


def main(out: Path | None = None, neutrons: int = 1_000_000, seed: int = 1) -> list[Path]:
    """Draw the time-distance diagram of LET and list its parameters, at the defaults.

    Parameters
    ----------
    out:
        Folder to write to. If ``None``, ``let_time_distance`` in the results folder of
        :meth:`.Workspace.find`.
    neutrons:
        Number of tof neutrons per pulse.
    seed:
        Seed of the random numbers.

    Returns
    -------
    :
        The paths of the diagram, of the table of its parameters and of the diagram with
        ``de`` = ``FILE_DE``.
    """
    folder = cli.output_folder(out, "let_time_distance", LET.name)

    # --8<-- [start:time_distance]
    let = define_instrument()
    figure = time_distance_diagram(
        let,
        neutrons,
        seed=seed,
        n_pulses=N_PULSES,
        visible_rays=VISIBLE_RAYS,
        blocked_rays=BLOCKED_RAYS,
    )
    path = cli.save_figure(figure, folder / "let_time_distance.png")
    # --8<-- [end:time_distance]

    table = parameters_table(
        let,
        control_parameters(let),
        neutrons=neutrons,
        seed=seed,
        n_pulses=N_PULSES,
        visible_rays=VISIBLE_RAYS,
        blocked_rays=BLOCKED_RAYS,
    )
    paths = [path, cli.save_text(table, folder / "let_time_distance_params.txt")]

    # --8<-- [start:file_band]
    let.update_params(de=FILE_DE)  # the band of LET_vanad.instr, the choppers as they were
    figure = time_distance_diagram(
        let,
        neutrons,
        seed=seed,
        n_pulses=N_PULSES,
        visible_rays=VISIBLE_RAYS,
        blocked_rays=BLOCKED_RAYS,
        title=f"de = {FILE_DE:g}",
    )
    paths.append(cli.save_figure(figure, folder / "let_time_distance_de_1.1.png"))
    # --8<-- [end:file_band]
    return paths


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
