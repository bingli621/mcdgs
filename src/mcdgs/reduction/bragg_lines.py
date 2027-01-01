"""The integrated intensity of each Bragg line of a powder, as reduced and as expected.

:func:`integrated_intensities` integrates the lines of the patterns of :func:`.powder_patterns`, and
sets them beside those of :func:`expected_line_intensities`, which the structure of the powder and
the beam on it give, for every sub-pulse.

A line of a reflection of multiplicity j holds, per unit volume of the powder and of path, the
fraction ``μ_hkl = λ³ j |F|² / (4 V0² sin θ)`` of the neutrons, those of ``PowderN``, spread
around a cone of half-angle 2θ: over ``2π sin 2θ`` steradians per radian of 2θ, and
``d|Q| / d(2θ) = ki cos θ``. Per incident neutron and per steradian, integrated over |Q|, it is
``∫ I d|Q| = 2π² j |F|² / (V0² Q²) ⟨ℓ T⟩``, independent of the wavelength, with ⟨ℓ T⟩ the path
of the incident neutrons through the sample, each attenuated on its way in and out,
``T = exp(-μ (l1 + l2))``, per neutron at the monitor.
"""

from dataclasses import dataclass

import numpy as np
import scipp as sc

from mcdgs.core import speed_from_wavelength
from mcdgs.reduction.pixels import DIRECT_BEAM_RADIUS

__all__ = [
    "Reflections",
    "SampleBeam",
    "attenuation",
    "cylinder_crossing",
    "expected_line_intensities",
    "integrated_intensities",
    "line_groups",
]

LINE_HALF_WIDTH = 0.08  # 1/Å: each line is integrated this far either side of its reflections
PATH_SEED = 0  # the random numbers of the scattering points and directions of the expectation
# λ [Å] of a neutron at 2200 m/s, the speed at which PowderN takes the absorption cross-section
WAVELENGTH_2200 = speed_from_wavelength(1.0) / 2200


@dataclass(frozen=True)
class Reflections:
    """The reflections of a powder and its cross-sections, as ``PowderN`` takes them.

    Attributes
    ----------
    hkl:
        The Miller indices of each reflection, one row of three each.
    multiplicity:
        The multiplicity j of each reflection.
    d:
        The d-spacing of each reflection, in Å.
    f2:
        The |F|² of each reflection, per unit cell, in barn.
    cell_volume:
        The volume of the unit cell V0, in Å³.
    sigma_abs:
        The absorption cross-section per unit cell at 2200 m/s, in barn.
    sigma_inc:
        The incoherent cross-section per unit cell, in barn.
    """

    hkl: np.ndarray
    multiplicity: np.ndarray
    d: np.ndarray
    f2: np.ndarray
    cell_volume: float
    sigma_abs: float
    sigma_inc: float

    @property
    def q(self) -> np.ndarray:
        """The |Q| of each reflection, 2π / d, in 1/Å."""
        return 2 * np.pi / self.d

    def label(self, index: int) -> str:
        """Return the Miller indices of a reflection, as ``(h k l)``."""
        return "({} {} {})".format(*self.hkl[index])


@dataclass(frozen=True)
class SampleBeam:
    """The neutrons of a beam that cross a sample, each with its sub-pulse.

    Attributes
    ----------
    entry:
        Where each enters the sample, one row of x, y, z each, in m, in the frame of the sample.
    direction:
        The unit direction of each.
    path:
        The length of the path of each through the sample, in m.
    weight:
        The weight of each, in n/s.
    wavelength:
        The wavelength of each, in Å.
    subpulse:
        The index of the sub-pulse of each.
    """

    entry: np.ndarray
    direction: np.ndarray
    path: np.ndarray
    weight: np.ndarray
    wavelength: np.ndarray
    subpulse: np.ndarray


def cylinder_crossing(
    position: np.ndarray, direction: np.ndarray, radius: float, height: float
) -> tuple[np.ndarray, np.ndarray]:
    """Return where each straight line enters and leaves a cylinder about the vertical axis y.

    The cylinder is centered on the origin, of ``radius`` and ``height``.

    Parameters
    ----------
    position:
        The start of each line, one row of x, y, z each, in m.
    direction:
        The unit direction of each line, as ``position``.
    radius, height:
        The size of the cylinder, in m.

    Returns
    -------
    :
        The distances along each line, from its start, at which it enters and leaves the
        cylinder, in m. A line that misses it leaves before it enters.
    """
    x, y, z = position.T
    ux, uy, uz = direction.T
    a = ux**2 + uz**2
    b = 2 * (x * ux + z * uz)
    c = x**2 + z**2 - radius**2
    root = np.sqrt(np.maximum(b**2 - 4 * a * c, 0.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        side = ((-b - root) / (2 * a), (-b + root) / (2 * a))
        faces = ((-height / 2 - y) / uy, (height / 2 - y) / uy)
    # a line parallel to the faces is between them or misses
    between = np.abs(y) < height / 2
    face_in = np.where(uy != 0, np.minimum(*faces), np.where(between, -np.inf, np.inf))
    face_out = np.where(uy != 0, np.maximum(*faces), np.where(between, np.inf, -np.inf))
    # a line parallel to the axis is inside the side all along or misses
    vertical = a == 0
    side_in = np.where(vertical, np.where(c < 0, -np.inf, np.inf), side[0])
    side_out = np.where(vertical, np.where(c < 0, np.inf, -np.inf), side[1])
    misses = ~vertical & (b**2 - 4 * a * c <= 0)
    enter = np.where(misses, np.inf, np.maximum(side_in, face_in))
    leave = np.where(misses, -np.inf, np.minimum(side_out, face_out))
    return enter, leave


def attenuation(reflections: Reflections, wavelength: np.ndarray, pack: float = 1.0) -> np.ndarray:
    """Return the attenuation coefficient of the powder at each wavelength, as ``PowderN``'s.

    It is the absorption, which goes as the wavelength from its value at 2200 m/s, the
    incoherent scattering, and the Bragg scattering of every reflection the neutron reaches,
    ``|Q| < 2 ki``, each ``μ_hkl = 4π³ j |F|² / (V0² ki² |Q|)``.

    Parameters
    ----------
    reflections:
        The reflections and the cross-sections of the powder.
    wavelength:
        The wavelengths, in Å.
    pack:
        The packing factor of the powder.

    Returns
    -------
    :
        The attenuation coefficient at each wavelength, in 1/m.
    """
    per_cell = sc.scalar(1.0, unit="barn") / sc.scalar(reflections.cell_volume, unit="Å**3")
    barn_per_volume = per_cell.to(unit="1/m").value  # 1/m for a cross-section of 1 barn per cell
    k = 2 * np.pi / wavelength
    mu = reflections.sigma_abs * wavelength / WAVELENGTH_2200 + reflections.sigma_inc
    for strength, q in zip(reflections.multiplicity * reflections.f2, reflections.q):
        reached = q < 2 * k
        # barn / (Å³ Å⁻² Å⁻¹) is barn per cell over the cell volume
        mu[reached] += 4 * np.pi**3 * strength / (reflections.cell_volume * k[reached] ** 2 * q)
    return pack * barn_per_volume * mu


def cone_directions(two_theta: np.ndarray, d_phi: float, rng: np.random.Generator) -> np.ndarray:
    """Draw directions on the Debye-Scherrer cones about z, within ``d_phi``, as ``PowderN``.

    The azimuth of each is uniform over the part of its cone that is within ``d_phi / 2`` of
    the horizontal plane, or over the whole cone if it is all within it, on either side of the
    beam.

    Parameters
    ----------
    two_theta:
        The half-angle of the cone of each, in rad.
    d_phi:
        The vertical range of the scattering, in deg. 0 is the whole cone.
    rng:
        The random numbers.

    Returns
    -------
    :
        The unit directions, one row of x, y, z each.
    """
    ratio = np.sin(np.radians(d_phi / 2)) / np.sin(two_theta)
    focused = (d_phi > 0) & (ratio < 1)
    half_range = np.where(focused, np.arcsin(np.minimum(ratio, 1.0)), np.pi)
    side = np.where(rng.random(two_theta.size) < 0.5, 0.0, np.pi)  # left or right of the beam
    phi = (2 * rng.random(two_theta.size) - 1) * half_range + side
    sine = np.sin(two_theta)
    return np.column_stack([sine * np.cos(phi), sine * np.sin(phi), np.cos(two_theta)])


def expected_line_intensities(
    reflections: Reflections,
    beam: SampleBeam,
    pulses: sc.DataArray,
    radius: float,
    height: float,
    d_phi: float,
    pack: float = 1.0,
    seed: int = PATH_SEED,
) -> sc.DataArray:
    """Return the intensity each reflection puts in its line, for each sub-pulse.

    Each neutron of the beam scatters at a random point along its path, into a random direction
    on the cone of the reflection, of :func:`cone_directions`, and is attenuated by the
    :func:`attenuation` of its wavelength along its path in and out of the cylinder. The
    intensity of a line, integrated over |Q|, is ``2π² j |F|² / (V0² Q²)`` times the sum of the
    paths through the sample of the neutrons of the sub-pulse that reach the reflection, so
    attenuated, over the intensity of the sub-pulse at its monitor: single scattering, as
    ``PowderN``.

    Parameters
    ----------
    reflections:
        The reflections and the cross-sections of the powder.
    beam:
        The neutrons that cross the sample.
    pulses:
        The sub-pulses, with their intensity at the monitor, in the unit of the weights, n/s.
    radius, height:
        The size of the cylinder of the sample, in m.
    d_phi:
        The vertical range of the scattering of the powder, in deg, its ``d_phi``.
    pack:
        The packing factor of the powder.

    Returns
    -------
    :
        The integrated intensity per incident neutron, at the monitor, and per steradian, in
        1/(sr Å), along ``subpulse`` and ``reflection``, with the ``Q`` of each reflection.
    """
    rng = np.random.default_rng(seed)
    n = pulses.sizes["subpulse"]
    k = 2 * np.pi / beam.wavelength
    mu = attenuation(reflections, beam.wavelength, pack)
    paths = np.zeros((n, reflections.d.size))  # Σ w ℓ T, in n/s m
    for i, q in enumerate(reflections.q):
        reached = q < 2 * k
        if not reached.any():
            continue
        inward = rng.random(reached.sum()) * beam.path[reached]
        point = beam.entry[reached] + beam.direction[reached] * inward[:, None]
        outward = cone_directions(2 * np.arcsin(q / (2 * k[reached])), d_phi, rng)
        _, leave = cylinder_crossing(point, outward, radius, height)
        # a point on the surface, rounded just outside, leaves at once
        transmission = np.exp(-mu[reached] * (inward + np.maximum(leave, 0.0)))
        paths[:, i] = np.bincount(
            beam.subpulse[reached],
            beam.weight[reached] * beam.path[reached] * transmission,
            minlength=n,
        )
    per_neutron = sc.array(
        dims=["subpulse", "reflection"], values=paths / pulses.values[:, None], unit="m"
    )
    q = sc.array(dims=["reflection"], values=reflections.q, unit="1/Å")
    strength = sc.array(
        dims=["reflection"], values=reflections.multiplicity * reflections.f2, unit="barn"
    )
    volume = sc.scalar(reflections.cell_volume, unit="Å**3")
    line = 2 * np.pi**2 * pack * strength / (volume**2 * q**2)
    expected = sc.DataArray(
        (line * per_neutron).to(unit="1/Å") / sc.scalar(1.0, unit="sr"), coords={"Q": q}
    )
    for name in ("incident_wavelength", "incident_energy"):
        expected.coords[name] = pulses.coords[name].copy()
    return expected


def line_groups(q: np.ndarray, half_width: float = LINE_HALF_WIDTH) -> list[np.ndarray]:
    """Group the reflections whose windows overlap into one line each.

    The window of a reflection is ``half_width`` either side of its |Q|: two reflections closer
    than twice that are integrated as one line.

    Parameters
    ----------
    q:
        The |Q| of each reflection, in 1/Å.
    half_width:
        The half width of the window of each reflection, in 1/Å.

    Returns
    -------
    :
        The indices of the reflections of each line, from the lowest |Q|.
    """
    groups: list[list[int]] = []
    for i in np.argsort(q):
        if groups and q[i] - q[groups[-1][-1]] < 2 * half_width:
            groups[-1].append(int(i))
        else:
            groups.append([int(i)])
    return [np.array(group) for group in groups]


def integrated_intensities(
    patterns: sc.DataArray,
    reflections: Reflections,
    expected: sc.DataArray,
    half_width: float = LINE_HALF_WIDTH,
    direct_beam_radius: float = DIRECT_BEAM_RADIUS,
) -> sc.DataArray:
    """Integrate each line of the patterns over |Q|, beside its expected intensity.

    The lines are the groups of :func:`line_groups`, each integrated from ``half_width`` below
    its lowest reflection to ``half_width`` above its highest, less a flat background: the
    median of the bins of the sub-pulse past the direct beam outside every window, the
    incoherent scattering. A line is left out of a sub-pulse, NaN, if any bin of its window is not
    seen by the pixels of the sub-pulse, or if its window reaches the direct beam, or if the
    sub-pulse reaches none of its reflections. The error is that of the bins, √Σσ²; that of the
    background is left out.

    Parameters
    ----------
    patterns:
        The patterns of :func:`.powder_patterns`.
    expected:
        The intensities of :func:`expected_line_intensities`, of the same sub-pulses.
    half_width:
        The half width of the window of each reflection, in 1/Å.
    direct_beam_radius:
        The |Q| of the direct beam, in 1/Å, that no window may reach.

    Returns
    -------
    :
        The integrated intensity of each line, in the unit of the patterns times 1/Å, with its
        variances, along ``subpulse`` and ``line``, with the ``expected`` intensity of each, the
        sum of its reflections, the edges ``Q_low`` and ``Q_high`` of its window, its ``Q``, that
        of its strongest reflection, the ``hkl`` of that reflection, and the
        ``incident_wavelength`` and ``incident_energy`` of each sub-pulse.
    """
    edges = patterns.coords["Q"].to(unit="1/Å").values
    centers = 0.5 * (edges[1:] + edges[:-1])
    widths = np.diff(edges)
    groups = line_groups(reflections.q, half_width)
    low = np.array([reflections.q[g].min() - half_width for g in groups])
    high = np.array([reflections.q[g].max() + half_width for g in groups])
    strength = reflections.multiplicity * reflections.f2 / reflections.q**2
    strongest = [int(g[np.argmax(strength[g])]) for g in groups]
    windows = (centers[np.newaxis, :] > low[:, np.newaxis]) & (
        centers[np.newaxis, :] < high[:, np.newaxis]
    )
    outside = ~windows.any(axis=0) & (centers > direct_beam_radius)

    n = patterns.sizes["subpulse"]
    values = np.full((n, len(groups)), np.nan)
    variances = np.full((n, len(groups)), np.nan)
    expected_values = np.stack([expected.values[:, g].sum(axis=1) for g in groups], axis=1)
    for s in range(n):
        pattern, errors = patterns.values[s], patterns.variances[s]
        background = np.nanmedian(pattern[outside])
        for i, window in enumerate(windows):
            seen = np.isfinite(pattern[window]).all()
            if seen and low[i] > direct_beam_radius and expected_values[s, i] > 0:
                values[s, i] = np.sum((pattern[window] - background) * widths[window])
                variances[s, i] = np.sum(errors[window] * widths[window] ** 2)
    unit = (sc.scalar(1.0, unit=patterns.unit) * sc.scalar(1.0, unit="1/Å")).unit
    lines = sc.DataArray(
        sc.array(dims=["subpulse", "line"], values=values, variances=variances, unit=unit),
        coords={
            "expected": sc.array(
                dims=["subpulse", "line"], values=expected_values, unit=expected.unit
            ).to(unit=unit),
            "Q_low": sc.array(dims=["line"], values=low, unit="1/Å"),
            "Q_high": sc.array(dims=["line"], values=high, unit="1/Å"),
            "Q": sc.array(dims=["line"], values=reflections.q[strongest], unit="1/Å"),
            "hkl": sc.array(dims=["line"], values=[reflections.label(i) for i in strongest]),
        },
    )
    for name in ("incident_wavelength", "incident_energy"):
        lines.coords[name] = patterns.coords[name].copy()
    # the lines that some sub-pulse sees
    seen = sc.array(dims=["line"], values=np.isfinite(values).any(axis=0))
    return lines[seen].copy()
