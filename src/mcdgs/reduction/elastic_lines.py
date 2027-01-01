"""The elastic line of each sub-pulse, and the Gaussian that gives its width.

Vanadium scatters incoherently and elastically, so every neutron it scatters has an energy transfer
of zero: the width of its elastic line is the energy resolution of the instrument.
:func:`energy_spectra` bins the neutrons of :func:`.normalized_events`, and
:func:`fit_elastic_lines` fits the lines. Each neutron is divided by its kf/ki, so that a line has
the shape of S(E), not of (kf/ki) S(E).
"""

import warnings

import numpy as np
import scipp as sc
from scipy.optimize import curve_fit

from mcdgs.reduction.binning import bin_edges
from mcdgs.reduction.inelastic import DEFAULT_ENERGY_TRANSFER_RATIO, scattered_fractions

__all__ = ["FWHM_PER_SIGMA", "energy_spectra", "fit_elastic_lines", "gaussian"]

ENERGY_STEP = 0.05  # meV, the bin width of the spectra
FWHM_PER_SIGMA = 2 * np.sqrt(2 * np.log(2))  # the full width at half maximum of a Gaussian
# the Gaussian is fitted to the bins of at least this fraction of the highest one: further out,
# a bin holds few neutrons, and the variance of their weights is no error for it
FIT_FRACTION = 0.2
# a fit needs more bins than the three parameters of the Gaussian, for its χ² per degree of freedom
MIN_FIT_BINS = 4


def energy_spectra(
    events: sc.DataArray,
    pulses: sc.DataArray,
    solid_angle: sc.Variable,
    step: float = ENERGY_STEP,
) -> sc.DataArray:
    """Sum the neutrons of each sub-pulse into a histogram of their energy transfer.

    The :func:`.scattered_fractions`, summed over the pixels and divided by their solid angle, are
    S(E) averaged over the detector. A bin has the error √Σw².

    Parameters
    ----------
    events:
        The neutrons of :func:`.normalized_events`, in 1/sr.
    pulses:
        The sub-pulses, with their ``incident_energy`` and ``incident_wavelength``.
    solid_angle:
        The solid angle of all the pixels the neutrons come from, in sr.
    step:
        The bin width of the energy transfer, in meV.

    Returns
    -------
    :
        The intensity per incident neutron, per steradian and per meV, along ``subpulse`` and
        ``energy_transfer``, whose bins are symmetric about 0 and wide enough for the arrival window of
        the highest Ei.
    """
    highest = float(pulses.coords["incident_energy"].to(unit="meV").max().value)
    limit = np.ceil(max(map(abs, DEFAULT_ENERGY_TRANSFER_RATIO)) * highest)
    edges = bin_edges("energy_transfer", -limit, limit, step, unit="meV")
    fractions = scattered_fractions(events, pulses)
    fractions.variances = fractions.values**2  # a neutron of weight w counts with variance w²
    n = pulses.sizes["subpulse"]
    grouped = fractions.group(sc.arange("subpulse", n))
    spectra = grouped.hist(energy_transfer=edges) / solid_angle.to(unit="sr")
    spectra = spectra / sc.scalar(step, unit="meV")
    for name in ("incident_energy", "incident_wavelength"):
        spectra.coords[name] = pulses.coords[name].copy()
    return spectra


def gaussian(x: np.ndarray, height: float, center: float, sigma: float) -> np.ndarray:
    """Return a Gaussian of ``height`` at ``center``, with standard deviation ``sigma``.

    Its full width at half maximum is ``FWHM_PER_SIGMA`` times ``sigma``, about 2.355 times.

    Examples
    --------
    At half its FWHM from the center, it is at half its height:

    >>> round(float(gaussian(np.array([1.0 + FWHM_PER_SIGMA / 2]), 2.0, 1.0, 1.0)[0]), 12)
    1.0
    """
    return height * np.exp(-((x - center) ** 2) / (2 * sigma**2))


def fit_elastic_lines(spectra: sc.DataArray, fit_fraction: float = FIT_FRACTION) -> sc.Dataset:
    """Fit a Gaussian to the elastic line of each sub-pulse, against the final energy.

    The final energy of a neutron is ``Ef = Ei - E``, with the Ei of its sub-pulse. The fit
    weighs each bin by its error, and keeps only the core of the line: the bins of at least
    ``fit_fraction`` of the highest. The tails of the lines are not Gaussian, and a bin there
    holds few neutrons, some with tiny weights, whose variance is no error for the bin.

    A line too noisy for a Gaussian, from a sub-pulse with too few neutrons, is not fitted: its
    values are NaN, and a warning names it. The weakest sub-pulses, at the edges of the openings
    of the choppers, are such lines at long wavelengths, where the source has few neutrons.

    Parameters
    ----------
    spectra:
        The spectra of :func:`energy_spectra`, with their variances.
    fit_fraction:
        The lowest bin fitted, as a fraction of the highest.

    Returns
    -------
    :
        Along ``subpulse``, each with its variance from the fit: ``center``, the Ef of the peak,
        ``sigma`` and ``fwhm``, ``FWHM_PER_SIGMA`` times ``sigma``, in meV, and ``height``; and
        ``intensity``, the spectrum summed over the energy transfer, per incident neutron and per
        steradian, and ``reduced_chi2``, the χ² of the fit per degree of freedom. The coordinates
        are those of ``spectra`` along ``subpulse``. A line not fitted has NaN values and
        variances, and NaN ``reduced_chi2``.

    Raises
    ------
    ValueError
        If the core of a line has fewer than ``MIN_FIT_BINS`` bins: the bins of the energy
        transfer are too wide for the line, as 0.05 meV bins for the lines of 0.02 meV at 8 Å.
    """
    spectra = spectra.transpose(["subpulse", "energy_transfer"])
    edges = spectra.coords["energy_transfer"].to(unit="meV")
    transfer = sc.midpoints(edges).values
    energies = spectra.coords["incident_energy"].to(unit="meV").values
    names = ("height", "center", "sigma")
    found: dict[str, list[float]] = {f"{name}{part}": [] for name in names for part in ("", "_var")}
    chi2 = []
    for i, (values, variances, ei) in enumerate(zip(spectra.values, spectra.variances, energies)):
        core = (values >= fit_fraction * values.max()) & (variances > 0)
        if core.sum() < MIN_FIT_BINS:
            step = (edges[1] - edges[0]).value
            raise ValueError(
                f"the elastic line of sub-pulse {i}, at Ei = {ei:.3g} meV, has {core.sum()} bins "
                f"of at least {fit_fraction} of its highest, fewer than the {MIN_FIT_BINS} its "
                f"fit needs: bin the energy transfer finer than {step:.3g} meV"
            )
        x, y, error = ei - transfer[core], values[core], np.sqrt(variances[core])
        mean = np.average(x, weights=y)
        start = (y.max(), mean, np.sqrt(np.average((x - mean) ** 2, weights=y)))
        try:
            best, covariance = curve_fit(gaussian, x, y, p0=start, sigma=error, absolute_sigma=True)
        except RuntimeError:  # the fit does not converge: noise, not a line
            warnings.warn(
                f"the elastic line of sub-pulse {i}, at Ei = {ei:.3g} meV, is too noisy for a "
                "Gaussian: too few neutrons; it is not fitted, its values are NaN",
                stacklevel=2,
            )
            for name in names:
                found[name].append(np.nan)
                found[f"{name}_var"].append(np.nan)
            chi2.append(np.nan)
            continue
        best[2] = abs(best[2])  # the sign of sigma does not matter
        for name, value, variance in zip(names, best, np.diag(covariance)):
            found[name].append(float(value))
            found[f"{name}_var"].append(float(variance))
        residuals = (y - gaussian(x, *best)) / error
        chi2.append(float(residuals @ residuals) / (x.size - len(names)))
    lines = sc.Dataset(
        {
            name: sc.array(
                dims=["subpulse"],
                values=found[name],
                variances=found[f"{name}_var"],
                unit=spectra.unit if name == "height" else "meV",
            )
            for name in names
        }
    )
    lines["fwhm"] = lines["sigma"] * FWHM_PER_SIGMA
    lines["intensity"] = (spectra * (edges[1:] - edges[:-1])).sum("energy_transfer").data
    lines["reduced_chi2"] = sc.array(dims=["subpulse"], values=chi2)
    for name in ("incident_energy", "incident_wavelength"):
        lines.coords[name] = spectra.coords[name].copy()
    return lines
