"""The integrated intensity of each Bragg line of a powder, from its files, and drawn.

:func:`bragg_lines` gives the lines of :func:`.integrated_intensities`, with the structure of the
powder from its CIF file with ``cif2hkl`` of McStas, as ``PowderN`` does, and the beam on it from
the beam file.
"""

import shutil
import subprocess
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import mcpl
import numpy as np
import scipp as sc
from matplotlib.figure import Figure

from mcdgs.core.components import PowderN
from mcdgs.core.components.base import Component
from mcdgs.core.components.samples.crystal import CIF_DIR
from mcdgs.diagnostics.powder_diffraction import HEADROOM
from mcdgs.mcstas import Run
from mcdgs.reduction.binning import bin_edges, bins_title
from mcdgs.reduction.bragg_lines import (
    LINE_HALF_WIDTH,
    Reflections,
    SampleBeam,
    cylinder_crossing,
    expected_line_intensities,
    integrated_intensities,
)
from mcdgs.reduction.inelastic import DEFAULT_ENERGY_TRANSFER_RATIO

INITIAL_RAY_COUNT = "initial_ray_count"  # the MCPL statistic MCPL_input scales the weights by


def read_reflections(path: Path) -> Reflections:
    """Read a reflection list of ``cif2hkl``, a LAZ file, with the cross-sections of its header.

    Parameters
    ----------
    path:
        The file, with the columns h, k, l, j, d and |F|² in barn, and ``Vc``, ``sigma_abs`` and
        ``sigma_inc`` in its header.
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


def bragg_lines(
    powder: PowderN, beam_file: Path, pulses: sc.DataArray, patterns: sc.DataArray
) -> sc.DataArray:
    """Integrate each Bragg line of the patterns of a powder, beside its expected intensity.

    The reflections are those ``cif2hkl`` lists from the CIF file of the powder, as ``PowderN``
    does, down to the shortest wavelength that crosses it, of :func:`cif_reflections`; the beam is
    that of :func:`sample_beam`, the neutrons of the beam file that cross the powder; the
    expected intensities are those of :func:`.expected_line_intensities`, and the lines those of
    :func:`.integrated_intensities`.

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
        The lines of :func:`.integrated_intensities`, with their expected intensity.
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
        The lines of :func:`.integrated_intensities`.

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

    On the left, one against the other, with the line where they are equal; on the right, their
    ratio along |Q|, labeled with the Miller indices of the strongest reflection of each line.

    Parameters
    ----------
    lines:
        The lines of :func:`.integrated_intensities`.
    patterns:
        The patterns they are integrated from, for their bins.
    monitor:
        The monitor the intensities are normalized by, as :func:`.plot_powder_patterns`.
    half_width:
        The half width of the windows, in 1/Å, for the title.
    window:
        The smallest and the largest ``E / Ei`` of the arrival windows, which the patterns sum over.
    """
    expected = lines.coords["expected"].values
    q = lines.coords["Q"].values
    wavelengths = lines.coords["incident_wavelength"].to(unit="Å").values
    energies = lines.coords["incident_energy"].to(unit="meV").values
    cmap = plt.get_cmap("turbo")
    colors = [cmap(x) for x in np.linspace(0.05, 0.95, lines.sizes["subpulse"])]

    fig, (direct, ratio) = plt.subplots(1, 2, figsize=(16, 7.5), layout="constrained")
    bins = bins_title({"|Q|": patterns.coords["Q"], "E/Ei": bin_edges("E/Ei", *window)})
    fig.suptitle(f"{title}\n{bins}, each line ±{half_width} 1/Å about its reflections", wrap=True)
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
