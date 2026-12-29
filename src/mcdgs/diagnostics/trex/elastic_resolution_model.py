"""The analytic elastic resolution of T-Rex: the width of the elastic line, without McStas.

The Analytic elastic resolution page of T-Rex in the documentation derives the model step by step
and compares it with McStas. In short, a neutron that passes the pulse-shaping and the monochromatic
choppers ``δt_P`` and ``δt_M`` off the centers of their openings, and scatters off the center of the
sample, which makes its path ``δpath`` longer, is measured with an energy transfer off by

    δE = (2 Ei v0 / L2) (A δt_M - B δt_P) + 2 Ei δpath / L2,    A = 1 + B,    B = L_MD / L_PM,

with ``v0`` the speed of the sub-pulse, ``L_PM`` the path between the two pairs of choppers,
``L_MD`` that from the monochromatic choppers to the detector and ``L2`` that from the sample to the
detector. This is eq. (3) of Lechner (2000) on the elastic line, and eq. (19) of Gaspar (2007) at
Ei = Ef. :func:`literature_resolution` gives the width by that equation as written.
:func:`elastic_resolution` differs from it in two places:

- The opening of each pair of counter-rotating disks is that of the beam inside both slits, computed
  exactly (:func:`pair_transmission`), not the triangle of FWHM ``a / (2 u)`` of eq. (1) of Gaspar
  (2007), which holds only for a beam at least as wide as the slit ``a``.
- The three distributions of ``δE`` are convolved, not their widths added in quadrature, which for
  triangles and trapezoids gives a line about 25 % too wide.

The width is that of a Gaussian fitted to the core of the result, as :func:`.fit_elastic_lines` fits
the simulated lines. The detector adds nothing: the simulated one has no depth. Left out are terms
of second order in the offsets, the spread of path lengths in the guide, gravity, the scattering out
of the horizontal plane, and the bandwidth choppers, which cut the outermost sub-pulses of a frame
and make them narrower than the model.

References
----------
R. E. Lechner, "Quasielastic high-resolution time-of-flight spectrometers employing multi-disk
chopper cascades for spallation sources", Proceedings of ICANS-XV (Tsukuba, 2000), JAERI-Conf
2001-002, pp. 357-376, https://www.osti.gov/etdeweb/servlets/purl/20226979.

A. M. Gaspar, "Methods for analytically estimating the resolution and intensity of neutron
time-of-flight spectrometers. The case of the TOFTOF spectrometer", arXiv:0710.5319 (2007),
https://arxiv.org/abs/0710.5319.
"""

import warnings
from dataclasses import dataclass

import numpy as np
import scipp as sc
from scipy.constants import electron_volt, h, m_n
from scipy.optimize import OptimizeWarning, curve_fit
from scipy.signal import fftconvolve

from mcdgs.core import speed_from_wavelength
from mcdgs.instruments.trex.choppers import DISKS, chopper_timings
from mcdgs.instruments.trex.model import TRex

FWHM_PER_SIGMA = 2 * np.sqrt(2 * np.log(2))  # the full width at half maximum of a Gaussian
FIT_FRACTION = 0.2  # as the reduction: the Gaussian is fitted to the bins of at least this
GRID_STEPS = 400  # the narrowest of the three distributions spans this many steps of the grid
PAIRS = {"pulse_shaping": ("ps1", "ps2"), "monochromatic": ("mc1", "mc2")}


@dataclass(frozen=True)
class ChopperPair:
    """A counter-rotating pair of chopper disks, as the resolution sees it.

    Attributes
    ----------
    distance:
        From the moderator to the middle of the pair, along the beam, in m.
    spacing:
        From the first disk to the second, along the beam, in m.
    slit_arc:
        The width of the slit on the beam, at the rim, in m.
    rim_speed:
        The speed of the rim, in m/s, the same for both disks.
    beam_width:
        The width of the beam window of the disks, in m.
    """

    distance: float
    spacing: float
    slit_arc: float
    rim_speed: float
    beam_width: float


@dataclass(frozen=True)
class ResolutionGeometry:
    """What the elastic resolution depends on.

    Attributes
    ----------
    pulse_shaping, monochromatic:
        The two chopper pairs.
    sample_distance:
        From the middle of the monochromatic pair to the sample, ``L_MS``, in m.
    detector_distance:
        From the sample to the detector, ``L2``, in m.
    sample_radius:
        The radius of the cylinder of the sample, in m.
    two_theta_ranges:
        The scattering angles the detector sees, as (start, stop) in deg.
    lambda0:
        The wavelength the choppers are phased to, in Å.
    """

    pulse_shaping: ChopperPair
    monochromatic: ChopperPair
    sample_distance: float
    detector_distance: float
    sample_radius: float
    two_theta_ranges: tuple[tuple[float, float], ...]
    lambda0: float

    @property
    def coefficients(self) -> tuple[float, float]:
        """Return ``A`` and ``B``, the weights of the two offsets in the flight time.

        ``A`` weighs the offset at the monochromatic pair, ``B`` that at the pulse-shaping pair.

        Returns
        -------
        :
            ``A = 1 + L_MD / L_PM`` and ``B = L_MD / L_PM``.
        """
        l_pm = self.monochromatic.distance - self.pulse_shaping.distance
        l_md = self.sample_distance + self.detector_distance
        return 1 + l_md / l_pm, l_md / l_pm


def read_pair(instrument: TRex, names: tuple[str, str]) -> ChopperPair:
    """Read a counter-rotating pair of the instrument, in its mode.

    Parameters
    ----------
    instrument:
        The instrument, with turning choppers.
    names:
        The two disks, in beam order, such as ``("ps1", "ps2")``.

    Returns
    -------
    :
        The pair, with the slit of the mode of ``instrument.ctrl_params``.

    Raises
    ------
    ValueError
        If a disk is parked, if the disks turn at different speeds, or if their rims do not move
        across the beam in opposite directions.
    """
    ctrl_params = instrument.ctrl_params
    timings = chopper_timings(
        ctrl_params.lambda0,
        ctrl_params.rrm,
        instrument.source.frequency,
        ctrl_params.mode,
        ctrl_params.t0_offset,
    )  # as the instrument computes them for McStas
    nu = {f"nu_{name}": timing.nu for name, timing in timings.items()}
    first, second = (DISKS[name] for name in names)
    # the rim moves across the beam one way or the other: by the sense of rotation, and by the
    # side of the disk the beam is on, beam_angle 0 or 180 deg
    motion = [
        np.sign(nu[f"nu_{name}"]) * np.cos(np.deg2rad(DISKS[name].beam_angle)) for name in names
    ]
    if 0 in motion:
        raise ValueError(f"{names}: a parked disk has no opening time")
    if abs(nu[f"nu_{names[0]}"]) != abs(nu[f"nu_{names[1]}"]) or first.radius != second.radius:
        raise ValueError(f"{names}: the disks do not turn at the same rim speed")
    if motion[0] == motion[1]:
        raise ValueError(
            f"{names}: the rims move across the beam the same way, not counter-rotating"
        )
    mode = ctrl_params.mode
    _, slit_deg = first.slits[first.mode_slit[mode]]
    _, second_deg = second.slits[second.mode_slit[mode]]
    if slit_deg != second_deg:
        raise ValueError(f"{names}: the slits on the beam are {slit_deg} and {second_deg} deg")
    choppers = instrument.get_components(type="NXdisk_chopper")
    return ChopperPair(
        distance=(first.distance + second.distance) / 2,
        spacing=second.distance - first.distance,
        slit_arc=float(np.deg2rad(slit_deg) * first.radius),
        rim_speed=float(2 * np.pi * abs(nu[f"nu_{names[0]}"]) * first.radius),
        beam_width=float(choppers[names[0]].xwidth),
    )


def geometry_of(
    instrument: TRex,
    detector_distance: float,
    sample_radius: float,
    two_theta_ranges: tuple[tuple[float, float], ...],
) -> ResolutionGeometry:
    """Read the geometry of the resolution from the instrument, in its mode.

    Parameters
    ----------
    instrument:
        The instrument, with turning choppers and ``sample_pos``.
    detector_distance:
        From the sample to the detector, ``L2``, in m.
    sample_radius:
        The radius of the cylinder of the sample, in m.
    two_theta_ranges:
        The scattering angles the detector sees, as (start, stop) in deg.
    """
    pairs = {name: read_pair(instrument, disks) for name, disks in PAIRS.items()}
    positions = instrument.get_positions()
    monochromatic = np.mean([positions[name] for name in PAIRS["monochromatic"]], axis=0)
    lambda0 = instrument.ctrl_params.lambda0
    if lambda0 is None:
        raise ValueError("lambda0 is None: the white beam has no sub-pulses")
    return ResolutionGeometry(
        pulse_shaping=pairs["pulse_shaping"],
        monochromatic=pairs["monochromatic"],
        sample_distance=float(np.linalg.norm(np.array(positions["sample_pos"]) - monochromatic)),
        detector_distance=detector_distance,
        sample_radius=sample_radius,
        two_theta_ranges=two_theta_ranges,
        lambda0=lambda0,
    )


def pair_transmission(pair: ChopperPair, offset: float, times: np.ndarray) -> np.ndarray:
    """Compute how much of the beam passes a counter-rotating pair, at each time.

    The center of the slit of the first disk crosses the beam at ``u t``, that of the second at
    ``-u (t - offset)``. At ``x`` across the beam, of width ``w``, a neutron passes if it is inside
    both slits; the transmission is the length of the beam where it does, over ``w``.

    Parameters
    ----------
    offset:
        The time from when the first slit is centered on the beam to when the second is, for the
        neutrons of the sub-pulse, in s.
    times:
        The times, in s.

    Returns
    -------
    :
        The fraction of the beam that passes, at each time.

    Examples
    --------
    Slits of 20 mm moving at 400 m/s over a beam of 30 mm are open as a triangle of 25 µs FWHM,
    ``a / (2 u)``, eq. (1) of Gaspar (2007), and pass at most 20 mm of the 30:

    >>> pair = ChopperPair(distance=0, spacing=0, slit_arc=0.02, rim_speed=400, beam_width=0.03)
    >>> opening = pair_transmission(pair, 0.0, np.array([0.0, 12.5e-6, 25e-6]))
    >>> [round(float(value), 6) for value in opening]
    [0.666667, 0.333333, 0.0]
    """
    u, a, w = pair.rim_speed, pair.slit_arc, pair.beam_width
    first = (u * times - a / 2, u * times + a / 2)
    second = (-u * (times - offset) - a / 2, -u * (times - offset) + a / 2)
    low = np.maximum.reduce([first[0], second[0], np.full_like(times, -w / 2)])
    high = np.minimum.reduce([first[1], second[1], np.full_like(times, w / 2)])
    return np.clip(high - low, 0, None) / w


def sample_path_density(
    radius: float, two_theta_ranges: tuple[tuple[float, float], ...], paths: np.ndarray
) -> np.ndarray:
    """Compute the distribution of the extra flight path from the sample.

    For one 2θ, the extra path of a uniform disk of ``radius`` is a semicircle of radius
    ``2 radius |sin θ|``; it is averaged over ``two_theta_ranges``, evenly per degree.

    Parameters
    ----------
    radius:
        The radius of the cylinder, in m.
    two_theta_ranges:
        The scattering angles, as (start, stop) in deg.
    paths:
        The extra paths, evenly spaced, in m.

    Returns
    -------
    :
        The density at each path, in 1/m.

    Examples
    --------
    It is a distribution: it sums to 1 over the paths.

    >>> paths = np.linspace(-0.03, 0.03, 6001)
    >>> density = sample_path_density(0.01, ((5, 144),), paths)
    >>> round(float(density.sum() * (paths[1] - paths[0])), 3)
    1.0
    """
    angles = np.concatenate([np.linspace(start, stop, 721) for start, stop in two_theta_ranges])
    weights = np.concatenate(
        [np.full(721, (stop - start) / 721) for start, stop in two_theta_ranges]
    )
    density = np.zeros_like(paths)
    for angle, weight in zip(angles, weights):
        reach = 2 * radius * abs(np.sin(np.deg2rad(angle) / 2))
        if reach == 0:
            continue
        inside = np.clip(1 - (paths / reach) ** 2, 0, None)
        density += weight * 2 * np.sqrt(inside) / (np.pi * reach)  # a semicircle of area 1
    return density / weights.sum()


def _gaussian(x: np.ndarray, height: float, center: float, sigma: float) -> np.ndarray:
    return height * np.exp(-((x - center) ** 2) / (2 * sigma**2))


def fwhm_of(energies: np.ndarray, density: np.ndarray, fit_fraction: float = FIT_FRACTION) -> float:
    """Fit a Gaussian to the core of a distribution, as the reduction, and return its FWHM.

    Parameters
    ----------
    energies:
        The energies, evenly spaced, in meV.
    density:
        The distribution at each energy.
    fit_fraction:
        The lowest value fitted, as a fraction of the highest.

    Returns
    -------
    :
        ``FWHM_PER_SIGMA`` times the σ of the Gaussian, in meV.

    Examples
    --------
    >>> x = np.linspace(-5, 5, 1001)
    >>> round(fwhm_of(x, np.exp(-(x**2) / 2)), 4)
    2.3548
    """
    core = density >= fit_fraction * density.max()
    x, y = energies[core], density[core]
    mean = np.average(x, weights=y)
    start = (y.max(), mean, np.sqrt(np.average((x - mean) ** 2, weights=y)))
    # weighted as the reduction weighs a bin of counts: by an error of the square root of it. The
    # covariance is not used: a line that is a Gaussian, as in the example, fits it exactly and
    # leaves it undefined, which scipy warns of
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", OptimizeWarning)
        best, _ = curve_fit(_gaussian, x, y, p0=start, sigma=np.sqrt(y))
    return float(FWHM_PER_SIGMA * abs(best[2]))


def opening_of(pair: ChopperPair, offset: float = 0.0) -> tuple[float, float]:
    """Compute the FWHM and the area of the opening of a pair, from :func:`pair_transmission`.

    Parameters
    ----------
    offset:
        As :func:`pair_transmission`, in s.

    Returns
    -------
    :
        The full width at half maximum of the opening, in s, and its area, the fraction of the beam
        that passes integrated over time, in s.

    Examples
    --------
    Over a beam at least as wide as the slit, the triangle of eq. (1) of Gaspar (2007):

    >>> pair = ChopperPair(distance=0, spacing=0, slit_arc=0.02, rim_speed=400, beam_width=0.03)
    >>> fwhm, area = opening_of(pair)
    >>> round(fwhm * 1e6, 2), round(area * 1e6, 2)
    (25.0, 16.67)
    """
    reach = (pair.slit_arc + pair.beam_width) / (2 * pair.rim_speed) + abs(offset)
    times = np.linspace(-reach, reach, 200001)
    opening = pair_transmission(pair, offset, times)
    above = times[opening >= opening.max() / 2]
    return float(above[-1] - above[0]), float(opening.sum() * (times[1] - times[0]))


def slit_opening(pair: ChopperPair) -> float:
    """Return the FWHM of the opening of a pair from its slit alone, ``a / (2 u)``.

    Eq. (1) of Gaspar (2007), ``Δt = b / (2π f D)``: the triangle of a beam at least as wide as
    the slit, whatever the beam.

    Returns
    -------
    :
        The FWHM, in s.
    """
    return pair.slit_arc / (2 * pair.rim_speed)


def sample_path_spread(radius: float, two_theta_ranges: tuple[tuple[float, float], ...]) -> float:
    """Return the spread of the flight path from the sample of eq. (20) of Gaspar (2007).

    On the elastic line, eq. (20) is ``v Δt_s = sqrt(c² sin² 2θ + d² (1 - cos 2θ)²)``, for a
    rectangle of half-width ``c`` across the beam and half-thickness ``d`` along it, which Gaspar
    calls ``a``, here kept for the arc of a slit. For the cylinder, both are its ``radius``. It is
    averaged over ``two_theta_ranges`` as a root mean square, evenly per degree.

    Parameters
    ----------
    radius:
        The radius of the cylinder, in m.
    two_theta_ranges:
        The scattering angles, as (start, stop) in deg.

    Returns
    -------
    :
        ``ΔL``, the spread of the flight path, in m.

    Examples
    --------
    At 90°, a square of half-width 1 cm spreads the path by the root of 2 cm²:

    >>> round(sample_path_spread(0.01, ((89.999, 90.001),)) * 100, 4)
    1.4142
    """
    angles = np.deg2rad(
        np.concatenate([np.linspace(start, stop, 721) for start, stop in two_theta_ranges])
    )
    weights = np.concatenate(
        [np.full(721, (stop - start) / 721) for start, stop in two_theta_ranges]
    )
    spread = radius**2 * (np.sin(angles) ** 2 + (1 - np.cos(angles)) ** 2)
    return float(np.sqrt(np.average(spread, weights=weights)))


def literature_resolution(
    geometry: ResolutionGeometry, incident_energies: sc.Variable, openings: str = "slit"
) -> sc.Dataset:
    """Compute the FWHM of the elastic line from eq. (3) of Lechner (2000), on the elastic line.

    ``Δ(hν) = (2 Ei v0 / (L_PM L2)) sqrt((τ1 L_MD)² + (τ2 (L_PM + L_MD))² + (L_PM ΔL / v0)²)``:
    eq. (3) at ``λ = λ0``, with ``2 Ei v0`` for his 647.2 / λ³ in µeV, Å, m and µs, ``τ1`` and
    ``τ2`` the FWHM of the openings of the pulse-shaping and monochromatic pairs, and ``ΔL`` the
    spread of the flight path, here from the sample only, :func:`sample_path_spread`. The terms add
    in quadrature, as for Gaussians.

    Parameters
    ----------
    geometry:
        The geometry, as :func:`geometry_of` reads it.
    incident_energies:
        The incident energies, along one dimension.
    openings:
        ``"slit"`` for the opening times of the slits, :func:`slit_opening`; ``"beam"`` for
        the exact FWHM of the openings for the width of the beam, :func:`opening_of`.

    Returns
    -------
    :
        Along the dimension of ``incident_energies``, in meV: ``fwhm``, and ``pulse_shaping``,
        ``monochromatic`` and ``sample``, the three terms; with ``incident_energy`` as coordinate.

    Raises
    ------
    ValueError
        If ``openings`` is neither ``"slit"`` nor ``"beam"``.
    """
    if openings not in ("slit", "beam"):
        raise ValueError(f"openings {openings!r} is not 'slit' or 'beam'")
    dim = incident_energies.dim
    energies = incident_energies.to(unit="meV").values
    l_pm = geometry.monochromatic.distance - geometry.pulse_shaping.distance
    l_md = geometry.sample_distance + geometry.detector_distance
    spread = sample_path_spread(geometry.sample_radius, geometry.two_theta_ranges)
    v_lambda0 = speed_from_wavelength(geometry.lambda0)
    widths: dict[str, list[float]] = {
        name: [] for name in ("fwhm", "pulse_shaping", "monochromatic", "sample")
    }
    for ei in energies:
        v0 = _speed(float(ei))
        taus = {}
        for name in PAIRS:
            pair: ChopperPair = getattr(geometry, name)
            if openings == "slit":
                taus[name] = slit_opening(pair)
            else:
                taus[name], _ = opening_of(pair, pair.spacing * (1 / v0 - 1 / v_lambda0))
        scale = 2 * ei * v0 / (l_pm * geometry.detector_distance)
        terms = {
            "pulse_shaping": scale * taus["pulse_shaping"] * l_md,
            "monochromatic": scale * taus["monochromatic"] * (l_pm + l_md),
            "sample": scale * l_pm * spread / v0,
        }
        for name, value in terms.items():
            widths[name].append(float(value))
        widths["fwhm"].append(float(np.sqrt(sum(value**2 for value in terms.values()))))
    return sc.Dataset(
        {name: sc.array(dims=[dim], values=values, unit="meV") for name, values in widths.items()},
        coords={"incident_energy": incident_energies.to(unit="meV")},
    )


def optimal_ratio(geometry: ResolutionGeometry) -> float:
    """Return the optimal ratio of the opening times of the two pairs, eq. (4) of Lechner (2000).

    On the elastic line, ``ρ_opt = τ1 / τ2 = (L_PM + L_MD) / L_MD``, ``A / B``: the
    ratio at which the two chopper terms are equal, which gives the most intensity for a resolution.

    Parameters
    ----------
    geometry:
        The geometry.

    Returns
    -------
    :
        ``ρ_opt``.
    """
    a_coefficient, b_coefficient = geometry.coefficients
    return a_coefficient / b_coefficient


def energy_of(wavelength: float) -> float:
    """Return the energy of a neutron of ``wavelength`` Å, in meV.

    Examples
    --------
    >>> round(energy_of(2.0), 2)
    20.45
    """
    return float((h / (wavelength * 1e-10)) ** 2 / (2 * m_n) / electron_volt * 1e3)


def _speed(energy: float) -> float:
    """Return the speed of a neutron of ``energy`` meV, in m/s."""
    return float(np.sqrt(2 * energy * 1e-3 * electron_volt / m_n))


def line_shapes(
    geometry: ResolutionGeometry, ei: float
) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Compute the distribution of δE of each term, and of the three together, at one Ei.

    Each term is on one grid of δE, and the three are convolved.

    Parameters
    ----------
    geometry:
        The geometry, as :func:`geometry_of` reads it.
    ei:
        The incident energy, in meV.

    Returns
    -------
    :
        By term, ``pulse_shaping``, ``monochromatic``, ``sample`` and ``total``: the δE of the grid,
        in meV, and the distribution there, summing to 1 for the three terms.

    Examples
    --------
    The three terms together are wider than each alone:

    >>> from dataclasses import replace
    >>> pair = ChopperPair(distance=0, spacing=0, slit_arc=0.1, rim_speed=400, beam_width=0.05)
    >>> geometry = ResolutionGeometry(
    ...     pulse_shaping=pair,
    ...     monochromatic=replace(pair, distance=50, slit_arc=0.02),
    ...     sample_distance=2,
    ...     detector_distance=3,
    ...     sample_radius=0.01,
    ...     two_theta_ranges=((5, 140),),
    ...     lambda0=2,
    ... )
    >>> widths = {name: fwhm_of(*line) for name, line in line_shapes(geometry, 20).items()}
    >>> widths["total"] > max(widths[name] for name in ("pulse_shaping", "monochromatic", "sample"))
    True
    """
    v0 = _speed(ei)
    k = 2 * ei * v0 / geometry.detector_distance  # meV per s of flight time
    a_coefficient, b_coefficient = geometry.coefficients
    v_lambda0 = speed_from_wavelength(geometry.lambda0)
    # the energy of each term per its offset: δE = scale × offset
    scales = {
        "pulse_shaping": -k * b_coefficient,
        "monochromatic": k * a_coefficient,
        "sample": 2 * ei / geometry.detector_distance,
    }
    reaches = {}  # the largest offset of each term: in s for the pairs, in m for the sample
    offsets = {}
    for name in PAIRS:
        pair: ChopperPair = getattr(geometry, name)
        offsets[name] = pair.spacing * (1 / v0 - 1 / v_lambda0)
        reaches[name] = (pair.slit_arc + pair.beam_width) / (2 * pair.rim_speed) + abs(
            offsets[name]
        )
    reaches["sample"] = 2 * geometry.sample_radius
    spans = {name: abs(scales[name]) * reach for name, reach in reaches.items()}
    step = min(spans.values()) / GRID_STEPS
    half = sum(spans.values())
    energies = np.arange(-half, half + step / 2, step)
    terms = {}
    for name in PAIRS:
        times = energies / scales[name]
        # the opening is centered on its mean: its width does not depend on where it is
        opening = pair_transmission(getattr(geometry, name), offsets[name], times)
        terms[name] = opening / opening.sum()
    path_density = sample_path_density(
        geometry.sample_radius, geometry.two_theta_ranges, energies / scales["sample"]
    )
    terms["sample"] = path_density / path_density.sum()
    total = terms["pulse_shaping"]
    for name in ("monochromatic", "sample"):
        total = fftconvolve(total, terms[name], mode="same")
    terms["total"] = np.clip(total, 0, None)
    return {name: (energies, density) for name, density in terms.items()}


def elastic_resolution(
    geometry: ResolutionGeometry, incident_energies: sc.Variable, fit_fraction: float = FIT_FRACTION
) -> sc.Dataset:
    """Compute the FWHM of the elastic line at each incident energy, and that of each term.

    Parameters
    ----------
    geometry:
        The geometry, as :func:`geometry_of` reads it.
    incident_energies:
        The incident energies, along one dimension.
    fit_fraction:
        As :func:`fwhm_of`.

    Returns
    -------
    :
        Along the dimension of ``incident_energies``, in meV: ``fwhm``, of the three terms
        together, and ``pulse_shaping``, ``monochromatic`` and ``sample``, the FWHM of each term
        alone; with ``incident_energy`` as coordinate.
    """
    dim = incident_energies.dim
    energies = incident_energies.to(unit="meV").values
    widths: dict[str, list[float]] = {
        name: [] for name in ("fwhm", "pulse_shaping", "monochromatic", "sample")
    }
    for ei in energies:
        lines = line_shapes(geometry, float(ei))
        widths["fwhm"].append(fwhm_of(*lines["total"], fit_fraction))
        for name in ("pulse_shaping", "monochromatic", "sample"):
            widths[name].append(fwhm_of(*lines[name], fit_fraction))
    return sc.Dataset(
        {name: sc.array(dims=[dim], values=values, unit="meV") for name, values in widths.items()},
        coords={"incident_energy": incident_energies.to(unit="meV")},
    )
