"""The time-distance diagram of CSPEC, from its tof model.

:func:`main` draws two pulses at the default control parameters, with the sample monitor as a
detector, so that the rays reach the sample, and writes the parameters of the run. It needs no
McStas.

Run it::

    pixi run python -m mcdgs.diagnostics.cspec.time_distance
"""

from pathlib import Path

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.time_distance import parameters_table
from mcdgs.instruments.cspec.model import CSPEC, CSPECCtrlParams
from mcdgs.tof import time_distance_diagram

N_PULSES = 2
"""Pulses of the diagram."""
VISIBLE_RAYS = 2000
"""Most rays drawn per pulse, of the neutrons that reach the sample."""
BLOCKED_RAYS = 5000
"""Most rays drawn per pulse, in gray, of the neutrons a chopper stops."""


# --8<-- [start:instrument]
def define_instrument() -> CSPEC:
    """Return the instrument of this diagnostic: :class:`.CSPEC` at its default parameters."""
    ctrl_params = CSPECCtrlParams()  # the default control parameters
    return CSPEC(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def control_parameters(cspec: CSPEC) -> list[tuple[str, str]]:
    """Return the control parameters of CSPEC that set the choppers, as formatted rows.

    Parameters
    ----------
    cspec:
        The instrument.

    Returns
    -------
    :
        ``lambda0``, ``nu_mc``, ``n``, ``t0_offset`` and ``bw3_delay``, each with its value and
        unit.
    """
    p = cspec.ctrl_params
    return [
        ("`lambda0`", f"{p.lambda0:g} Å"),
        ("`nu_mc`", f"{p.nu_mc:g} Hz"),
        ("`n`", f"{p.n}"),
        ("`t0_offset`", f"{p.t0_offset * 1e3:g} ms"),
        ("`bw3_delay`", f"{p.bw3_delay * 1e3:g} ms"),
    ]


def main(out: Path | None = None, neutrons: int = 1_000_000, seed: int = 1) -> list[Path]:
    """Draw the time-distance diagram of CSPEC and list its parameters, at the defaults.

    Parameters
    ----------
    out:
        Folder to write to. If ``None``, ``cspec_time_distance`` in the results folder of
        :meth:`.Workspace.find`.
    neutrons:
        Number of tof neutrons per pulse.
    """
    folder = cli.output_folder(out, "cspec_time_distance", CSPEC.name)

    # --8<-- [start:time_distance]
    cspec = define_instrument()
    figure = time_distance_diagram(
        cspec,
        neutrons,
        seed=seed,
        n_pulses=N_PULSES,
        visible_rays=VISIBLE_RAYS,
        blocked_rays=BLOCKED_RAYS,
    )
    path = cli.save_figure(figure, folder / "cspec_time_distance.png")
    # --8<-- [end:time_distance]

    table = parameters_table(
        cspec,
        control_parameters(cspec),
        neutrons=neutrons,
        seed=seed,
        n_pulses=N_PULSES,
        visible_rays=VISIBLE_RAYS,
        blocked_rays=BLOCKED_RAYS,
    )
    return [path, cli.save_text(table, folder / "cspec_time_distance_params.txt")]


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
