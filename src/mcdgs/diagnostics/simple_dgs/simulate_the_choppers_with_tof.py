"""The choppers of SimpleDGS, of the how-to page Simulate the choppers with tof.

The page shows how to make the chopper acceptance diagram and the time-distance diagram, at
the default ``rrm`` and at ``HIGH_RRM``, where the choppers let more wavelengths through. It needs
no McStas.

Run it::

    pixi run python -m mcdgs.diagnostics.simple_dgs.simulate_the_choppers_with_tof
"""

from pathlib import Path

from mcdgs.diagnostics import cli
from mcdgs.instruments.simple_dgs.model import CtrlParams, SimpleDGS
from mcdgs.tof import acceptance_diagram, build_tof, chopper_cascade, time_distance_diagram

HIGH_RRM = 8  # twice the default: twice as many wavelengths, each in a narrower line
N_PULSES = 2  # pulses of the source in the time-distance diagrams


# --8<-- [start:instrument]
def define_instrument() -> SimpleDGS:
    """Return the instrument of this diagnostic: SimpleDGS at 2 Å and ``rrm`` 4."""
    ctrl_params = CtrlParams(lambda0=2.0, rrm=4)
    return SimpleDGS(ctrl_params)


# --8<-- [end:instrument]


def print_accepted(instrument: SimpleDGS) -> None:
    """Print the times at the source and the wavelengths that each chopper accepts."""
    # --8<-- [start:cascade]
    frames, names = chopper_cascade(instrument, time_max=0.01)
    source = frames.frames[0].distance
    for name, frame in zip(names, frames.frames, strict=True):
        for polygon in frame.propagate_to(source).subframes:
            time = polygon.time.to(unit="ms").values
            wavelength = polygon.wavelength.to(unit="angstrom").values
            print(
                f"{name}: {time.min():.2f} to {time.max():.2f} ms, "
                f"{wavelength.min():.3f} to {wavelength.max():.3f} Å"
            )
    # --8<-- [end:cascade]


def print_tof_run(instrument: SimpleDGS, neutrons: int, seed: int) -> None:
    """Print the result of a tof run, and the neutrons that reach the sample position."""
    # --8<-- [start:run]
    model = build_tof(instrument, neutrons=neutrons, seed=seed)
    tof_run = model.run()
    print(tof_run)
    # --8<-- [end:run]
    # --8<-- [start:neutrons]
    neutrons_at_sample = tof_run["sample_monitor"].data["pulse", 0]
    reached = neutrons_at_sample[~neutrons_at_sample.masks["blocked_by_others"]]
    wavelength = reached.coords["wavelength"]
    toa = reached.coords["toa"].to(unit="ms")  # time of arrival
    print(f"{wavelength.min().value:.3f} to {wavelength.max().value:.3f} Å")
    print(f"{toa.min().value:.2f} to {toa.max().value:.2f} ms")
    # --8<-- [end:neutrons]


def main(out: Path | None = None, neutrons: int = 1_000_000, seed: int = 1) -> list[Path]:
    """Draw both diagrams at ``rrm`` 4 and at ``HIGH_RRM``, and print what the choppers let through.

    Parameters
    ----------
    out:
        Folder of the files; by default ``simulate_the_choppers_with_tof`` in the results folder.
    neutrons:
        Number of tof neutrons per pulse.
    """
    folder = cli.output_folder(out, "simulate_the_choppers_with_tof", SimpleDGS.name)
    instrument = define_instrument()
    print_accepted(instrument)
    print_tof_run(instrument, neutrons, seed)

    # --8<-- [start:acceptance]
    acceptance = acceptance_diagram(instrument, time_max=0.01)  # s, so 10 ms
    # --8<-- [end:acceptance]
    # --8<-- [start:acceptance_zoom]
    acceptance_zoom = acceptance_diagram(
        instrument,
        wavelength_min=1.7,  # Å
        wavelength_max=2.3,
        time_min=0.0005,  # s, so 0.5 ms
        time_max=0.01,  # s, so 10 ms
    )
    # --8<-- [end:acceptance_zoom]
    # --8<-- [start:time_distance]
    time_distance = time_distance_diagram(instrument, neutrons, seed=seed, n_pulses=N_PULSES)
    # --8<-- [end:time_distance]

    # --8<-- [start:high_rrm]
    instrument.update_ctrl_params(rrm=HIGH_RRM)
    high_rrm_acceptance = acceptance_diagram(instrument, time_max=0.01)
    high_rrm_time_distance = time_distance_diagram(
        instrument, neutrons, seed=seed, n_pulses=N_PULSES
    )
    # --8<-- [end:high_rrm]
    print(f"rrm = {HIGH_RRM}")
    print_accepted(instrument)
    print_tof_run(instrument, neutrons, seed)

    figures = {
        "acceptance": acceptance,
        "acceptance_zoom": acceptance_zoom,
        "time_distance": time_distance,
        "acceptance_high_rrm": high_rrm_acceptance,
        "time_distance_high_rrm": high_rrm_time_distance,
    }
    return [
        cli.save_figure(figure, folder / f"simple_dgs_{name}.png")
        for name, figure in figures.items()
    ]


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
