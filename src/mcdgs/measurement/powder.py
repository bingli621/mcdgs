"""The Bragg lines a powder should give, from its CIF file and the beam on it.

:func:`bragg_lines` integrates the lines of the patterns of a measurement, and sets each beside its
expected intensity, from the structure of the powder, as ``cif2hkl`` of McStas lists it, and the
neutrons of the beam file that cross the powder.
"""

import shutil
import subprocess
import tempfile
from pathlib import Path

import mcpl
import numpy as np
import scipp as sc
from scipp.constants import h, m_n

from mcdgs.core.components import Component, PowderN
from mcdgs.core.components.samples.crystal import CIF_DIR
from mcdgs.mcstas import Run
from mcdgs.reduction.bragg_lines import (
    Reflections,
    SampleBeam,
    cylinder_crossing,
    expected_line_intensities,
    integrated_intensities,
)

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
        wavelength = sc.to_unit(h / sc.sqrt(2 * m_n * energy), "Å")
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
    powder: Component, to_sample: Run, pulses: sc.DataArray, patterns: sc.DataArray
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
        The sample: a ``PowderN`` solid cylinder, with its ``reflections`` in a CIF file relative
        to samples/, as :func:`.al2o3`.
    to_sample:
        The run to the sample, with its beam file.
    pulses:
        The sub-pulses, with their intensity at the monitor and their ``incident_wavelength``.
    patterns:
        The patterns of :func:`.powder_patterns` of the same sub-pulses.

    Returns
    -------
    :
        The lines of :func:`.integrated_intensities`, with their expected intensity.
    """
    if not isinstance(powder, PowderN):
        raise TypeError("the sample is not a PowderN powder")
    if to_sample.beam_file is None:
        raise ValueError(f"{to_sample.name} is not a run to the sample: it has no beam file")
    if powder.reflections is None or not (CIF_DIR / powder.reflections).is_file():
        raise ValueError(f"the reflections of the powder are not a CIF file: {powder.reflections}")
    if powder.thickness != 0 or powder.geometry is not None:
        raise ValueError("the powder is not a solid cylinder")
    beam = sample_beam(to_sample.beam_file, pulses, powder.radius, powder.yheight)
    reflections = cif_reflections(CIF_DIR / powder.reflections, float(beam.wavelength.min()))
    expected = expected_line_intensities(
        reflections, beam, pulses, powder.radius, powder.yheight, powder.d_phi, powder.pack
    )
    return integrated_intensities(patterns, reflections, expected)
