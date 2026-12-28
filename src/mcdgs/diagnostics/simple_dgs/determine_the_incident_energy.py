"""The incident energy of SimpleDGS, of the how-to page Determine the incident energy.

SimpleDGS lets several sub-pulses through for each pulse of the source, each with its own incident
energy. It follows from the flight between the pre-sample and the beamstop monitor, and also from
the flight from the source to the pre-sample monitor alone, leaving the source at ``t0_offset``. The
mean wavelength at the pre-sample monitor gives the energy it should have.

Run it::

    pixi run python -m mcdgs.diagnostics.simple_dgs.determine_the_incident_energy
"""

from collections.abc import Mapping
from pathlib import Path

import matplotlib.pyplot as plt
import scipp as sc
from matplotlib.figure import Figure
from scippneutron.conversion import tof as tof_kernels

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.compare import plot_profile
from mcdgs.diagnostics.incident_energy import save_graph
from mcdgs.instruments.simple_dgs.model import SimpleDGS, SimpleDGSCtrlParams
from mcdgs.mcstas import Simulation, read_mcstas_maps
from mcdgs.reduction.binning import bins_title, monitor_bins
from mcdgs.reduction.incident_energy import incident_flight
from mcdgs.reduction.patches import MIN_FRACTION, Patches, find_patches, subpulse_flight

MONITORS = ("pre_sample_monitor", "beamstop_monitor")  # in the order the neutrons reach them
TIME_BINS_SUMMED = 4  # time bins of the monitors to one of the figure


# --8<-- [start:instrument]
def define_instrument() -> SimpleDGS:
    """Return the instrument of this diagnostic: SimpleDGS at 2 Å and ``rrm`` 4."""
    ctrl_params = SimpleDGSCtrlParams(lambda0=2.0, rrm=4)
    return SimpleDGS(ctrl_params)


# --8<-- [end:instrument]


def find_pulses(
    maps: Mapping[str, sc.DataArray], bins: Mapping[str, Mapping[str, sc.Variable]]
) -> dict[str, Patches]:
    """Find the sub-pulses at each monitor: mean time, mean wavelength and intensity of each.

    Parameters
    ----------
    maps, bins:
        The time and wavelength map of each monitor, and its bin edges, by its name.
    """
    # --8<-- [start:pulses]
    pulses = {name: find_patches(maps[name].values, bins[name]) for name in MONITORS}
    # --8<-- [end:pulses]
    return pulses


def fly_between_monitors(
    positions: Mapping[str, sc.Variable], pulses: Mapping[str, Patches]
) -> sc.DataArray:
    """Return the flight of each sub-pulse between the monitors, as :func:`.subpulse_flight`.

    Parameters
    ----------
    positions:
        The position of every component, by its name.
    pulses:
        The sub-pulses at each monitor, of :func:`find_pulses`.
    """
    # --8<-- [start:two_monitors]
    flight = subpulse_flight(
        start=pulses["pre_sample_monitor"],
        start_position=positions["pre_sample_monitor"],
        end=pulses["beamstop_monitor"],
        end_position=positions["beamstop_monitor"],
    )
    # --8<-- [end:two_monitors]
    return flight


def fly_from_source(
    positions: Mapping[str, sc.Variable], t0_offset: float, flight: sc.DataArray
) -> dict[str, sc.Variable]:
    """Return the flight of each sub-pulse from the source to the pre-sample monitor.

    Parameters
    ----------
    positions:
        The position of every component, by its name.
    t0_offset:
        When the sub-pulses leave the source, in s.
    flight:
        The flight between the monitors, with the time at the pre-sample monitor.
    """
    # --8<-- [start:one_monitor]
    from_source = incident_flight(
        start_position=positions["source"],
        time_at_start=sc.scalar(t0_offset, unit="s").to(unit="ms"),
        end_position=positions["pre_sample_monitor"],
        time_at_end=flight.coords["time_at_start"],
    )
    # --8<-- [end:one_monitor]
    return from_source


def print_incident_energies(flight: sc.DataArray, from_source: Mapping[str, sc.Variable]) -> None:
    """Print Ei of each sub-pulse from both flights, and that of its mean wavelength."""
    # --8<-- [start:reference]
    reference = tof_kernels.energy_from_wavelength(wavelength=flight.coords["wavelength_at_start"])
    # --8<-- [end:reference]
    for i, expected in enumerate(reference.to(unit="meV").values):
        wavelength = flight.coords["wavelength_at_start"].values[i]
        print(f"sub-pulse {i}: mean wavelength {wavelength:.4f} Å, Ei {expected:.3f} meV")
        for label, coords in (("two monitors", flight.coords), ("one monitor", from_source)):
            energy = coords["incident_energy"].to(unit="meV").values[i]
            print(
                f"  {label}: L {coords['Ltotal'].value:.3f} m, "
                f"tof {coords['tof'].to(unit='ms').values[i]:.4f} ms, "
                f"λi {coords['incident_wavelength'].to(unit='Å').values[i]:.4f} Å, "
                f"Ei {energy:.3f} meV, {(energy - expected) / expected:+.2%}"
            )


def plot_pulses(
    maps: Mapping[str, sc.DataArray], pulses: Mapping[str, Patches], title: str
) -> Figure:
    """Draw the intensity of both monitors against time, with the mean time of each sub-pulse.

    The weak patches, which :func:`.subpulse_flight` leaves out, are not marked.

    Parameters
    ----------
    maps, pulses:
        The time and wavelength map of each monitor, and the sub-pulses in it, by its name.
    """
    times = {name: found.strongest(MIN_FRACTION).time for name, found in pulses.items()}
    fig, ax = plt.subplots(figsize=(8, 4.5), layout="constrained")
    for name, color in zip(MONITORS, ("tab:blue", "tab:orange")):
        profile = maps[name].sum("wavelength")
        edges = profile.coords["toa"].to(unit="ms")
        n_bins = (edges.size - 1) // TIME_BINS_SUMMED
        profile.coords["toa"] = edges
        profile = profile.rebin(
            toa=edges["toa", : n_bins * TIME_BINS_SUMMED + 1 : TIME_BINS_SUMMED]
        )
        ax.set_prop_cycle(color=[color])
        plot_profile(ax, profile, f"{name}\n{bins_title({'toa': profile.coords['toa']})}")
        for i, time in enumerate(times[name]):
            ax.axvline(time, color=color, ls="--", lw=1, label=None if i else "mean times")
    first, last = times[MONITORS[0]][0], times[MONITORS[-1]][-1]
    ax.set(title=title, xlim=(first - 2, last + 2))
    ax.set_ylim(bottom=0)
    ax.grid(True, alpha=0.4)
    ax.legend(fontsize="small")
    return fig


def main(out: Path | None = None, ncount: float = 1e8, seed: int = 1) -> list[Path]:
    """Run McStas on :func:`define_instrument`, print Ei and save the figures.

    The figures are ``determine_the_incident_energy.png``, the sub-pulses at both monitors, from
    :func:`plot_pulses`, and ``determine_the_incident_energy_graph.svg``, the graph of the
    calculation, from :func:`.save_graph`.

    Parameters
    ----------
    out:
        Folder of the files; by default ``determine_the_incident_energy`` in the results folder.
    ncount:
        Number of McStas neutrons. Many: the choppers let through few of them.
    """
    name = "determine_the_incident_energy"
    instrument = define_instrument()
    run = Simulation(instrument).run(name, ncount=ncount, seed=seed)
    bins = {monitor: monitor_bins(getattr(instrument, monitor).bin_limits) for monitor in MONITORS}
    maps = read_mcstas_maps(run, bins)

    pulses = find_pulses(maps, bins)
    for monitor, found in pulses.items():
        print(f"{monitor}: {found.time.size} patches")
        for time, width, intensity in zip(found.time, found.time_width, found.intensity):
            print(f"  {intensity:.4g} n/s, at {time:.4f} ms, width {width:.4f} ms")
    # --8<-- [start:positions]
    positions = {
        component: sc.vector(position, unit="m")
        for component, position in instrument.get_positions().items()
    }
    t0_offset = instrument.ctrl_params.t0_offset
    # --8<-- [end:positions]
    flight = fly_between_monitors(positions, pulses)
    print_incident_energies(flight, fly_from_source(positions, t0_offset, flight))

    folder = cli.output_folder(out, name, SimpleDGS.name)
    figure = plot_pulses(maps, pulses, instrument.running_conditions())
    files = [cli.save_figure(figure, folder / f"{name}.png"), save_graph(folder / f"{name}_graph")]
    print(f"Saved {files[-1]}")
    return files


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
