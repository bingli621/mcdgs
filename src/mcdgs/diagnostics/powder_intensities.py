"""The integrated intensity of each Bragg line of a powder, as reduced and as expected.

The powder-diffraction diagnostic of each instrument reduces the neutrons of each sub-pulse to
its intensity in |Q| with :func:`.powder_patterns`, per incident neutron and per steradian. This
module integrates each Bragg line of those patterns and sets it beside the intensity that the
structure of the powder and the beam on it give, for every sub-pulse:

- :func:`cif_reflections` lists the reflections of a CIF file, with their multiplicity j and
  |F|², and the cross-sections per unit cell, with ``cif2hkl`` of McStas, as ``PowderN`` does.
- :func:`sample_beam` reads the beam file of a run to the sample and keeps the neutrons that
  cross a cylinder sample, each with its sub-pulse and its path through the sample.
- :func:`expected_line_intensities` gives the intensity each reflection puts in its line, per
  incident neutron and per steradian, integrated over |Q|, from those neutrons.
- :func:`integrated_intensities` integrates the lines of the patterns, over the same windows.
- :func:`bragg_lines` does all of it for a ``PowderN`` cylinder and the beam file of a run to
  the sample (:func:`bragg_lines_of_run` for the run itself), and :func:`ratio_summary` writes how the two agree.
- :func:`plot_integrated_intensities` draws the reduced intensity of each line against the
  expected one, and their ratio along |Q|, for every sub-pulse.

A line of a reflection of multiplicity j holds, per unit volume of the powder and of path, the
fraction ``μ_hkl = λ³ j |F|² / (4 V0² sin θ)`` of the neutrons, those of ``PowderN``, spread
around a cone of half-angle 2θ: over ``2π sin 2θ`` steradians per radian of 2θ, and
``d|Q| / d(2θ) = ki cos θ``. Per incident neutron and per steradian, integrated over |Q|, it is
``∫ I d|Q| = 2π² j |F|² / (V0² Q²) ⟨ℓ T⟩``, independent of the wavelength, with ⟨ℓ T⟩ the path
of the incident neutrons through the sample, each attenuated on its way in and out,
``T = exp(-μ (l1 + l2))``, per neutron at the monitor.
"""

import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import mcpl
import numpy as np
import scipp as sc
from matplotlib.figure import Figure

from mcdgs.core.components import PowderN
from mcdgs.core.components.base import Component
from mcdgs.core.components.samples.crystal import CIF_DIR
from mcdgs.diagnostics.diffraction import DIRECT_BEAM_RADIUS
from mcdgs.diagnostics.powder_diffraction import HEADROOM
from mcdgs.mcstas import Run
from mcdgs.reduction.binning import bin_edges, bins_title
from mcdgs.reduction.inelastic import DEFAULT_ENERGY_TRANSFER_RATIO

LINE_HALF_WIDTH = 0.08  # 1/Å: each line is integrated this far either side of its reflections
PATH_SEED = 0  # the random numbers of the scattering points and directions of the expectation
# λ [Å] of a neutron at 2200 m/s, the speed at which PowderN takes the absorption cross-section
WAVELENGTH_2200 = 3956.0346 / 2200
INITIAL_RAY_COUNT = "initial_ray_count"  # the MCPL statistic MCPL_input scales the weights by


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


def read_reflections(path: Path) -> Reflections:
    """Read a reflection list of ``cif2hkl``, a LAZ file, with the cross-sections of its header.

    Parameters
    ----------
    path:
        The file, with the columns h, k, l, j, d and |F|² in barn, and ``Vc``, ``sigma_abs`` and
        ``sigma_inc`` in its header.

    Returns
    -------
    :
        The reflections.
    """
    header: dict[str, float] = {}
    for line in path.read_text().splitlines():
        words = line.lstrip("#").split()
        if (
            line.startswith("#")
            and len(words) >= 2
            and words[0] in ("Vc", "sigma_abs", "sigma_inc")
        ):
            header[words[0]] = float(words[1])
    table = np.atleast_2d(np.loadtxt(path, comments="#"))
    return Reflections(
        hkl=table[:, :3].astype(int),
        multiplicity=table[:, 3],
        d=table[:, 4],
        f2=table[:, 5],
        cell_volume=header["Vc"],
        sigma_abs=header["sigma_abs"],
        sigma_inc=header["sigma_inc"],
    )


def cif_reflections(cif: Path, wavelength: float) -> Reflections:
    """List the reflections of a CIF file with ``cif2hkl``, as ``PowderN`` does with it.

    ``cif2hkl`` comes with McStas: run inside its environment, e.g. with ``pixi run``.

    Parameters
    ----------
    cif:
        The CIF file.
    wavelength:
        The shortest wavelength of the neutrons, in Å: the list holds every reflection they
        reach, those with ``d > wavelength / 2``.

    Returns
    -------
    :
        The reflections, from the largest d-spacing.
    """
    program = shutil.which("cif2hkl")
    if program is None:
        raise FileNotFoundError("cif2hkl is not on the PATH: run in the McStas environment")
    with tempfile.TemporaryDirectory() as folder:
        out = Path(folder) / "reflections.laz"
        subprocess.run(
            [program, "--powder", "--mode", "NUC", "--lambda", str(wavelength), "--out", str(out)]
            + [str(cif)],
            cwd=folder,
            check=True,
            capture_output=True,
        )
        return read_reflections(out)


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


def sample_beam(beam_file: Path, pulses: sc.DataArray, radius: float, height: float) -> SampleBeam:
    """Read the neutrons of a beam file that cross a cylinder sample, by sub-pulse.

    The beam file is the MCPL file of a run to the sample, in the frame of the sample. Each
    neutron weighs its weight in the file over the ``initial_ray_count`` of the file, as
    ``MCPL_input`` scales it, and belongs to the sub-pulse whose incident wavelength is nearest
    its own, if within half the spacing of the sub-pulses: the others are left out.

    Parameters
    ----------
    beam_file:
        The MCPL file.
    pulses:
        The sub-pulses, with their ``incident_wavelength``.
    radius, height:
        The size of the cylinder of the sample, about the vertical axis y, in m.

    Returns
    -------
    :
        The neutrons that cross the sample.
    """
    centers = pulses.coords["incident_wavelength"].to(unit="Å").values
    reach = 0.5 * float(np.min(np.diff(centers))) if centers.size > 1 else np.inf
    beam = mcpl.MCPLFile(str(beam_file))
    scale = 1.0 / beam.stat_sum[INITIAL_RAY_COUNT]
    kept: dict[str, list[np.ndarray]] = {name: [] for name in SampleBeam.__dataclass_fields__}
    for block in beam.particle_blocks:
        # MCPL: positions in cm, kinetic energy in MeV
        position = np.column_stack([block.x, block.y, block.z]) / 100
        direction = np.column_stack([block.ux, block.uy, block.uz])
        energy = sc.array(dims=["neutron"], values=block.ekin * 1e9, unit="meV")
        wavelength = sc.to_unit(sc.constants.h / sc.sqrt(2 * sc.constants.m_n * energy), "Å")
        nearest = np.argmin(np.abs(wavelength.values[:, None] - centers[None, :]), axis=1)
        enter, leave = cylinder_crossing(position, direction, radius, height)
        crosses = (leave > enter) & (np.abs(wavelength.values - centers[nearest]) < reach)
        kept["entry"].append(position[crosses] + direction[crosses] * enter[crosses, None])
        kept["direction"].append(direction[crosses])
        kept["path"].append((leave - enter)[crosses])
        kept["weight"].append(block.weight[crosses] * scale)
        kept["wavelength"].append(wavelength.values[crosses])
        kept["subpulse"].append(nearest[crosses])
    return SampleBeam(**{name: np.concatenate(parts) for name, parts in kept.items()})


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
    seed:
        The seed of the random numbers.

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
    reflections:
        The reflections of the powder.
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


def bragg_lines(
    powder: PowderN, beam_file: Path, pulses: sc.DataArray, patterns: sc.DataArray
) -> sc.DataArray:
    """Integrate each Bragg line of the patterns of a powder, beside its expected intensity.

    The reflections are those ``cif2hkl`` lists from the CIF file of the powder, as ``PowderN``
    does, down to the shortest wavelength that crosses it, of :func:`cif_reflections`; the beam is
    that of :func:`sample_beam`, the neutrons of the beam file that cross the powder; the
    expected intensities are those of :func:`expected_line_intensities`, and the lines those of
    :func:`integrated_intensities`.

    Parameters
    ----------
    powder:
        The powder, a solid cylinder with its ``reflections`` in a CIF file relative to samples/,
        as :func:`.al2o3`.
    beam_file:
        The beam file of the run to the sample.
    pulses:
        The sub-pulses, with their intensity at the monitor and their ``incident_wavelength``.
    patterns:
        The patterns of :func:`.powder_patterns` of the same sub-pulses.

    Returns
    -------
    :
        The lines of :func:`integrated_intensities`, with their expected intensity.
    """
    if powder.reflections is None or not (CIF_DIR / powder.reflections).is_file():
        raise ValueError(f"the reflections of the powder are not a CIF file: {powder.reflections}")
    if powder.thickness != 0 or powder.geometry is not None:
        raise ValueError("the powder is not a solid cylinder")
    beam = sample_beam(beam_file, pulses, powder.radius, powder.yheight)
    reflections = cif_reflections(CIF_DIR / powder.reflections, float(beam.wavelength.min()))
    expected = expected_line_intensities(
        reflections, beam, pulses, powder.radius, powder.yheight, powder.d_phi, powder.pack
    )
    return integrated_intensities(patterns, reflections, expected)


def bragg_lines_of_run(
    sample: Component | None, to_sample: str | Path, pulses: sc.DataArray, patterns: sc.DataArray
) -> sc.DataArray:
    """Integrate the Bragg lines as :func:`bragg_lines`, from the run to the sample.

    Parameters
    ----------
    sample:
        The sample of the instrument, a ``PowderN`` cylinder.
    to_sample:
        The folder of the run to the sample, with its beam file.
    pulses, patterns:
        The sub-pulses, and their patterns from :func:`.powder_patterns`.

    Returns
    -------
    :
        The lines of :func:`bragg_lines`.

    Raises
    ------
    TypeError
        If the sample is not a ``PowderN`` powder.
    ValueError
        If the run has no beam file.
    """
    if not isinstance(sample, PowderN):
        raise TypeError("the sample of the instrument is not a PowderN powder")
    beam_file = Run.load(to_sample).beam_file
    if beam_file is None:
        raise ValueError(f"{to_sample} is not a run to the sample: it has no beam file")
    return bragg_lines(sample, beam_file, pulses, patterns)


def ratio_summary(lines: sc.DataArray) -> str:
    """Write the mean and the spread of the reduced over the expected intensity of the lines.

    Parameters
    ----------
    lines:
        The lines of :func:`integrated_intensities`.

    Returns
    -------
    :
        One line, over every line of every sub-pulse that is seen.
    """
    ratio = lines.values / lines.coords["expected"].values
    return (
        f"Bragg lines: reduced / expected = {np.nanmean(ratio):.3f} ± {np.nanstd(ratio):.3f}"
        f" (mean ± spread of {np.isfinite(ratio).sum()} lines of all sub-pulses)"
    )


def plot_integrated_intensities(
    lines: sc.DataArray,
    patterns: sc.DataArray,
    title: str,
    monitor: str,
    half_width: float = LINE_HALF_WIDTH,
    window: tuple[float, float] = DEFAULT_ENERGY_TRANSFER_RATIO,
) -> Figure:
    """Draw the integrated intensity of each line against the expected one, for every sub-pulse.

    On the left, the reduced intensity against the expected one, on linear scales from 0, with the line
    where they are equal; on the right, their ratio along |Q|, at the strongest reflection of each
    line, labeled with its Miller indices. Each sub-pulse has its own color, of turbo, from the
    shortest wavelength, as :func:`.plot_powder_patterns`. The bins of the patterns and the half
    width of the windows are written under the title, as :func:`.bins_title`.

    Parameters
    ----------
    lines:
        The lines of :func:`integrated_intensities`.
    patterns:
        The patterns they are integrated from, for their bins.
    title:
        The title of the figure.
    monitor:
        The monitor the intensities are normalized by, as :func:`.plot_powder_patterns`.
    half_width:
        The half width of the windows, in 1/Å, for the title.
    window:
        The smallest and the largest ``E / Ei`` of the arrival windows, as
        :func:`.arrival_window`, which the patterns sum over.

    Returns
    -------
    :
        The figure.
    """
    expected = lines.coords["expected"].values
    q = lines.coords["Q"].values
    wavelengths = lines.coords["incident_wavelength"].to(unit="Å").values
    energies = lines.coords["incident_energy"].to(unit="meV").values
    cmap = plt.get_cmap("turbo")
    colors = [cmap(x) for x in np.linspace(0.05, 0.95, lines.sizes["subpulse"])]

    fig, (direct, ratio) = plt.subplots(1, 2, figsize=(16, 7.5), layout="constrained")
    bins = bins_title({"|Q|": patterns.coords["Q"], "E/Ei": bin_edges("E/Ei", *window)})
    fig.suptitle(f"{title}\n{bins}, each line ±{half_width} 1/Å about its reflections")
    for i, (values, variances, color) in enumerate(zip(lines.values, lines.variances, colors)):
        seen = np.isfinite(values)
        errors = np.sqrt(variances[seen])
        style = {"color": color, "fmt": "o", "ms": 4, "elinewidth": 0.8, "capsize": 2}
        direct.errorbar(
            expected[i, seen],
            values[seen],
            yerr=errors,
            label=f"{i}: λi = {wavelengths[i]:.3f} Å, Ei = {energies[i]:.2f} meV",
            **style,
        )
        ratio.errorbar(
            q[seen], values[seen] / expected[i, seen], yerr=errors / expected[i, seen], **style
        )
    top = HEADROOM * float(np.nanmax([np.nanmax(expected), np.nanmax(lines.values)]))
    direct.plot([0, top], [0, top], color="gray", ls="--", lw=1, label="reduced = expected")
    unit = f"{lines.unit} per neutron at the {monitor}"
    direct.set(
        xlim=(0, top),
        ylim=(0, top),
        xlabel=f"Expected ∫ I d|Q| [{unit}]",
        ylabel=f"Reduced ∫ I d|Q| [{unit}]",
    )
    direct.grid(True, alpha=0.3)
    direct.legend(title="sub-pulse", fontsize="small", loc="upper left")
    ratio.axhline(1.0, color="gray", ls="--", lw=1)
    ratio.set(xlabel="|Q| [1/Å]", ylabel="Reduced / expected")
    ratio.grid(True, alpha=0.3)
    labels = ratio.secondary_xaxis("top")
    labels.set_xticks(q, lines.coords["hkl"].values, rotation=90, fontsize="small")
    return fig
