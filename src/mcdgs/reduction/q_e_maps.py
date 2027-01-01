"""S(Q, E) maps: the neutrons in |Q| and E, over the coverage of each bin.

:func:`q_e_maps` gives one map per sub-pulse, and :func:`combined_q_e_map` one of all of them. Both
divide the :func:`.scattered_fractions` by the coverage of :func:`.q_e_coverage`.
"""

import numpy as np
import scipp as sc

from mcdgs.reduction.binning import bin_edges
from mcdgs.reduction.elastic_lines import ENERGY_STEP
from mcdgs.reduction.inelastic import DEFAULT_ENERGY_TRANSFER_RATIO, scattered_fractions
from mcdgs.reduction.mdnorm import momentum_transfer, q_e_coverage

__all__ = ["combined_q_e_map", "q_e_maps"]

MAP_Q_STEP = 0.05  # 1/Å, the bin width in |Q| of the S(Q,E) maps; in E, ENERGY_STEP


def _map_edges(
    pulses: sc.DataArray,
    two_theta: sc.Variable,
    window: tuple[float, float],
    energy_step: float,
    q_step: float,
    energy_limit: float | None,
    q_limit: float | None,
) -> tuple[sc.Variable, sc.Variable]:
    """Return the bin edges in E and in |Q| of the maps of :func:`q_e_maps`.

    Parameters are those of :func:`q_e_maps`.

    Returns
    -------
    :
        The edges ``energy_transfer``, in meV, and ``Q``, in 1/Å.
    """
    highest = float(pulses.coords["incident_energy"].to(unit="meV").max().value)
    if energy_limit is None:
        energy_limit = float(np.ceil(max(map(abs, window)) * highest))
    energy = bin_edges("energy_transfer", -energy_limit, energy_limit, energy_step, unit="meV")
    if q_limit is None:
        # the largest |Q| of all: at the largest 2θ, and the largest kf, of the highest Ei
        largest = float(two_theta.to(unit="deg").max().value)
        q_limit = float(np.ceil(momentum_transfer(highest, window[0] * highest, largest)))
    q = bin_edges("Q", 0.0, q_limit, q_step, unit="1/Å")
    return energy, q


def q_e_maps(
    events: sc.DataArray,
    pulses: sc.DataArray,
    two_theta: sc.Variable,
    solid_angle: sc.Variable,
    window: tuple[float, float] = DEFAULT_ENERGY_TRANSFER_RATIO,
    energy_step: float = ENERGY_STEP,
    q_step: float = MAP_Q_STEP,
    energy_limit: float | None = None,
    q_limit: float | None = None,
) -> sc.DataArray:
    """Return S(Q, E) of each sub-pulse: its neutrons in |Q| and E, over the coverage of each bin.

    In each bin, the :func:`.scattered_fractions` are divided by the coverage of
    :func:`.q_e_coverage`: the solid angle of every pixel times the length in E of its trajectory
    inside the bin, the normalization of MDNorm. Every sub-pulse has the same bins, so that all the
    maps span the same range.

    Parameters
    ----------
    events:
        The neutrons of :func:`.normalized_events`, in 1/sr.
    pulses:
        The sub-pulses, with their ``incident_energy`` and ``incident_wavelength``.
    two_theta, solid_angle:
        The scattering angle and the solid angle of each pixel the neutrons come from.
    window:
        The smallest and the largest ``E / Ei`` of the arrival windows.
    energy_step, q_step:
        The bin widths, in meV and in 1/Å.
    energy_limit:
        The maps run from ``-energy_limit`` to ``energy_limit``, in meV. If ``None``, the arrival
        window of the highest Ei, rounded up to a whole meV.
    q_limit:
        The maps run from 0 to ``q_limit``, in 1/Å. If ``None``, the largest |Q| the detector
        reaches, rounded up to a whole 1/Å.

    Returns
    -------
    :
        S(Q, E) per steradian and per meV, along ``subpulse``, ``energy_transfer`` and ``Q``. A bin no
        trajectory of its sub-pulse crosses is NaN.
    """
    energies = pulses.coords["incident_energy"].to(unit="meV")
    energy, q = _map_edges(pulses, two_theta, window, energy_step, q_step, energy_limit, q_limit)
    fractions = scattered_fractions(events, pulses)
    fractions.coords["Q"] = events.coords["Q"].to(unit="1/Å")
    grouped = fractions.group(sc.arange("subpulse", pulses.sizes["subpulse"]))
    scattered = grouped.hist(energy_transfer=energy, Q=q).transpose(
        ["subpulse", "energy_transfer", "Q"]
    )
    coverage = sc.concat(
        [
            q_e_coverage(two_theta, solid_angle, sc.scalar(ei, unit="meV"), energy, q, window)
            for ei in energies.values  # one sub-pulse at a time
        ],
        "subpulse",
    ).to(unit="sr*meV")
    covered = coverage.values > 0
    values = np.full(covered.shape, np.nan)
    values[covered] = scattered.values[covered] / coverage.values[covered]
    per_coverage = sc.scalar(1.0, unit=scattered.unit) / sc.scalar(1.0, unit=coverage.unit)
    maps = sc.DataArray(
        sc.array(dims=scattered.dims, values=values) * per_coverage,
        coords={"energy_transfer": energy, "Q": q},
    )
    maps.coords["incident_energy"] = pulses.coords["incident_energy"].copy()
    return maps


def combined_q_e_map(
    events: sc.DataArray,
    pulses: sc.DataArray,
    two_theta: sc.Variable,
    solid_angle: sc.Variable,
    window: tuple[float, float] = DEFAULT_ENERGY_TRANSFER_RATIO,
    energy_step: float = ENERGY_STEP,
    q_step: float = MAP_Q_STEP,
    energy_limit: float | None = None,
    q_limit: float | None = None,
) -> sc.DataArray:
    """Return one S(Q, E) of all the sub-pulses: their neutrons pooled, then normalized once.

    The :func:`.scattered_fractions` of every sub-pulse, times its flux, are histogrammed together,
    and each bin is divided by the sum of the flux of each sub-pulse times its coverage,
    :func:`.q_e_coverage`: the normalization of MDNorm for several incident energies. So each
    sub-pulse weighs by its flux times its coverage. The sum of the maps of :func:`q_e_maps` would
    instead add S(Q, E) once for every sub-pulse that reaches a bin, and their mean would give one
    that only grazes a bin the weight of one that covers it.

    Parameters
    ----------
    events, pulses, two_theta, solid_angle, window, energy_step, q_step, energy_limit, q_limit:
        As :func:`q_e_maps`; ``pulses`` with their flux as data, in the unit that
        :func:`.normalized_events` divided the neutrons by.

    Returns
    -------
    :
        S(Q, E) per steradian and per meV, along ``energy_transfer`` and ``Q``. A bin no trajectory of
        any sub-pulse crosses is NaN.
    """
    energy, q = _map_edges(pulses, two_theta, window, energy_step, q_step, energy_limit, q_limit)
    fractions = scattered_fractions(events, pulses)
    fractions.coords["Q"] = events.coords["Q"].to(unit="1/Å")
    flux = pulses.data.values[events.coords["subpulse"].values]  # of each neutron's sub-pulse
    fractions.data = fractions.data * sc.array(dims=events.dims, values=flux, unit=pulses.data.unit)
    scattered = fractions.hist(energy_transfer=energy, Q=q).transpose(["energy_transfer", "Q"])
    # the coverage of each sub-pulse, weighted by its flux, summed over the sub-pulses
    normalization: np.ndarray = np.sum(
        [
            float(intensity)
            * q_e_coverage(two_theta, solid_angle, sc.scalar(ei, unit="meV"), energy, q, window)
            .to(unit="sr*meV")
            .values
            for intensity, ei in zip(
                pulses.data.values, pulses.coords["incident_energy"].to(unit="meV").values
            )
        ],
        axis=0,
    )
    covered = normalization > 0
    values = np.full(covered.shape, np.nan)
    values[covered] = scattered.values[covered] / normalization[covered]
    # the unit of the neutrons over that of the flux times the coverage
    per_normalization = (
        sc.scalar(1.0, unit=scattered.unit)
        / sc.scalar(1.0, unit=pulses.data.unit)
        / sc.scalar(1.0, unit="sr*meV")
    )
    return sc.DataArray(
        sc.array(dims=scattered.dims, values=values) * per_normalization,
        coords={"energy_transfer": energy, "Q": q},
    )
