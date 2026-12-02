"""The tof pulse of an ISIS moderator: the distribution McStas ``Commodus_I3`` draws from.

tof has pulses of the ESS moderator only. ``Commodus_I3`` draws its neutrons from a table of the
moderator, a McStas data file of an MCNP tally: the intensity per energy bin and emission time
bin of the neutrons leaving it toward one beamline. :func:`isis_source` gives tof the same pulse,
with :meth:`tof.Source.from_distribution`:

- :func:`table_path` finds the table where McStas does: a file of that path, else among the
  ISIS tables of McStas's own data files;
- :func:`read_moderator_table` reads it. McStas has no reader of it in Python, so it is read
  here, as ``readHtable`` in ``ViewModISIS.comp`` reads it;
- :func:`isis_pulse` turns it into the distribution of emission time and wavelength that
  ``Commodus_I3`` draws from, as ``getPoint`` in ``ViewModISIS.comp`` draws.

How ``Commodus_I3`` draws a neutron, in the band ``E0`` to ``E1``:

- an energy bin of the table, by its intensity in the band: the whole of a bin inside it, the
  part inside it of a bin at its edge;
- an emission time from the time profile of that bin, uniform within a time bin. The times of
  the table are the ends of the time bins, and the first row only starts the first bin;
- an energy within the bin, independently of the time: a uniform draw of the cumulative
  intensity across the bin, made an energy by the polynomial through the cumulative intensity at
  the edges of up to three bins on either side (Neville's method in ``polInterp``).

The neutron leaves the moderator face at its emission time: the time offset of the table
cancels in McStas (``rdumMid`` is ``timeOffset``), so the tof source is at 0 m. Its wavelength is
the one tof gives McStas's speed of its energy, ``SE2V √E``, so the two fly alike.

tof spreads a neutron across the width of its bin, which it takes from the centers of the bins
around it. That is the width of the bin to 0.3 % for the times of the tables of McStas, in even
steps of 2.66 % on a log scale rounded to five digits, but not for bins of uneven widths.

tof flies every neutron straight along the beam. McStas flies them from a point of the moderator
face to one of the focusing rectangle: for LET, about 0.06 % further, so the fastest arrive a
little later than in tof.
"""

import re
import subprocess
from functools import cache
from pathlib import Path

import numpy as np
import scipp as sc
import tof
from scipy.interpolate import BarycentricInterpolator

from mcdgs.core import SE2V, evaluate, speed_from_wavelength
from mcdgs.core.components import Commodus_I3

TABLES_FOLDER = Path("data", "ISIS_tables")  # in McStas's resources folder
MEV_PER_MEV = 1e9  # meV in an MeV: the table gives energies in MeV
US_PER_SHAKE = 1e-2  # µs in a shake: the table gives times in shakes, of 10 ns
ANGSTROM2_MEV = 81.793936  # meV Å²: a negative E0 or E1 is a wavelength, E = ANGSTROM2_MEV / λ²
POLYNOMIAL_REACH = 3  # bins on either side of a bin that its energy polynomial goes through
WAVELENGTH_BINS = 200  # bins of the wavelength axis of the pulse
SEGMENTS_PER_BIN = 4096  # straight segments of the energy polynomial across each energy bin

_ENERGY_BIN = re.compile(r"^\s*energy bin:\s*(\S+)\s+to\s+(\S+)")
_TOTAL = re.compile(r"^\s*total\b")
_ROW = re.compile(r"^\s*(\S+)\s+(\S+)\s+\(\S+\)\s*$")


@cache
def _resources_folder() -> Path:
    """Return McStas's resources folder, as mcrun gives it."""
    output = subprocess.run(
        ["mcrun", "--showcfg", "resourcedir"], capture_output=True, text=True, check=True
    ).stdout
    return Path(output.strip().splitlines()[-1])


def table_path(face: str) -> Path:
    """Return the file of a moderator table, as ``Commodus_I3`` finds it.

    Parameters
    ----------
    face:
        ``Face`` of ``Commodus_I3``: a path, or the name of a table of McStas.

    Returns
    -------
    :
        ``face`` if it is a file, else the table of that name among McStas's ISIS tables.

    Raises
    ------
    FileNotFoundError
        If it is neither.
    """
    if (path := Path(face)).is_file():
        return path
    if (path := _resources_folder() / TABLES_FOLDER / face).is_file():
        return path
    raise FileNotFoundError(f"no moderator table {face!r}, nor among the ISIS tables of McStas")


def read_moderator_table(path: Path) -> sc.DataArray:
    """Read a moderator table of ``Commodus_I3``.

    Parameters
    ----------
    path:
        The table.

    Returns
    -------
    :
        The intensity in each energy bin and time bin, per proton, with dimensions ``energy``
        and ``time`` and their bin edges, in meV and µs. The first row of each energy bin only
        starts the first time bin: its intensity is not drawn by McStas, and is left out.

    Raises
    ------
    ValueError
        If the energy bins do not follow each other, if they do not all have the same times, or
        if the table has no energy bin.
    """
    energies: list[tuple[float, float]] = []
    blocks: list[list[tuple[float, float]]] = []
    rows: list[tuple[float, float]] | None = None  # those of the energy bin being read
    with path.open() as table:
        for line in table:
            if match := _ENERGY_BIN.match(line):
                energies.append((float(match[1]), float(match[2])))
                rows = []
                blocks.append(rows)
            elif rows is not None and _TOTAL.match(line):
                rows = None
            elif rows is not None and (match := _ROW.match(line)):
                rows.append((float(match[1]), float(match[2])))
    if not blocks:
        raise ValueError(f"{path}: no energy bin")
    edges = np.array([low for low, _ in energies] + [energies[-1][1]])
    if not np.array_equal(edges[1:-1], [high for _, high in energies[:-1]]):
        raise ValueError(f"{path}: the energy bins do not follow each other")
    times = np.array([t for t, _ in blocks[0]])
    if any(not np.array_equal([t for t, _ in block], times) for block in blocks):
        raise ValueError(f"{path}: the energy bins do not all have the same times")
    return sc.DataArray(
        sc.array(dims=["energy", "time"], values=[[d for _, d in b][1:] for b in blocks]),
        coords={
            "energy": sc.array(dims=["energy"], values=edges * MEV_PER_MEV, unit="meV"),
            "time": sc.array(dims=["time"], values=times * US_PER_SHAKE, unit="us"),
        },
    )


def band_energies(e_0: float, e_1: float) -> tuple[float, float]:
    """Return the band of ``Commodus_I3`` in meV, from its ``E0`` and ``E1``.

    As ``convertEnergy`` and ``orderEnergy``: a negative value is a wavelength in Å.

    Parameters
    ----------
    e_0, e_1:
        ``E0`` and ``E1``, evaluated.

    Returns
    -------
    :
        The lower and the upper energy, in meV.
    """
    low, high = sorted(e if e > 0 else ANGSTROM2_MEV / e**2 for e in (e_0, e_1))
    return low, high


def isis_pulse(table: sc.DataArray, e_min: float, e_max: float) -> sc.DataArray:
    """Return the distribution ``Commodus_I3`` draws emission time and wavelength from.

    Parameters
    ----------
    table:
        The moderator table, from :func:`read_moderator_table`.
    e_min, e_max:
        The band in meV, from :func:`band_energies`.

    Returns
    -------
    :
        The probability of each bin of emission time and wavelength, summing to 1, with the
        dimensions ``wavelength`` and ``birth_time`` and their bin edges, in Å and µs: the
        times of the table, and ``WAVELENGTH_BINS`` bins over the wavelengths drawn.

    Raises
    ------
    ValueError
        If the band is empty or outside the table, or an energy bin in it has no intensity.
    """
    if not e_min < e_max:
        raise ValueError(f"the band {e_min:g} to {e_max:g} meV is empty")
    edges = table.coords["energy"].values
    # the part of each bin in the band, as calcFraction, of the bins McStas reads
    inside = np.clip((np.minimum(edges[1:], e_max) - np.maximum(edges[:-1], e_min)), 0, None)
    read = (edges[1:] > e_min) & (edges[:-1] < e_max)
    if not read.any():
        raise ValueError(f"the band {e_min:g} to {e_max:g} meV is outside the table")
    fraction = inside[read] / np.diff(edges)[read]
    profiles = table.values[read] * fraction[:, np.newaxis]  # intensity per energy and time bin
    weights = profiles.sum(axis=1)
    if not np.all(weights > 0):  # two points of the polynomial would be at the same intensity
        raise ValueError(
            f"an energy bin in the band {e_min:g} to {e_max:g} meV has no intensity, and McStas "
            "no polynomial to draw its energies with"
        )
    # the cumulative intensity at the edges of the bins, against their energies: EInt and
    # EnergyBin, the lowest edge raised to the band and the highest lowered to it
    cumulative = np.concatenate([[0.0], np.cumsum(weights)])
    energies = np.concatenate([[max(edges[:-1][read][0], e_min)], edges[1:][read][:-1], [e_max]])
    # the wavelengths across each bin, at evenly spaced values of its cumulative intensity
    paths = [
        _wavelength(
            _polynomial(cumulative, energies, i)(
                np.linspace(cumulative[i], cumulative[i + 1], SEGMENTS_PER_BIN + 1)
            )
        )
        for i in range(len(weights))
    ]
    wavelength_edges = np.linspace(
        min(path.min() for path in paths), max(path.max() for path in paths), WAVELENGTH_BINS + 1
    )
    spectra = np.array([_spectrum(path, wavelength_edges) for path in paths])
    # each energy bin: its time profile, times its wavelengths. Wavelength first, as tof's
    # source masks it
    probability = np.einsum("et,ew->wt", profiles, spectra)
    return sc.DataArray(
        sc.array(dims=["wavelength", "birth_time"], values=probability / probability.sum()),
        coords={
            "birth_time": table.coords["time"].rename_dims(time="birth_time"),
            "wavelength": sc.array(dims=["wavelength"], values=wavelength_edges, unit="angstrom"),
        },
    )


def _wavelength(energy: np.ndarray) -> np.ndarray:
    """Return the wavelength in Å of a neutron McStas gives an energy in meV: that of its speed."""
    return speed_from_wavelength(1.0) / (SE2V * np.sqrt(energy))


def _spectrum(path: np.ndarray, edges: np.ndarray) -> np.ndarray:
    """Return the part of an energy bin in each wavelength bin, summing to 1.

    Each segment between two wavelengths of ``path``, at evenly spaced values of the cumulative
    intensity, holds as much of the bin, spread evenly over it: the polynomial taken straight
    between them.
    """
    low = np.minimum(path[:-1], path[1:])[:, np.newaxis]
    high = np.maximum(path[:-1], path[1:])[:, np.newaxis]
    width = np.where(high > low, high - low, 1.0)  # a segment of no width is a step at its value
    below = np.clip((edges - low) / width, 0.0, 1.0)  # the part of each segment below each edge
    below = np.where(high > low, below, (edges >= low).astype(float))
    return np.diff(below.mean(axis=0))


def _polynomial(cumulative: np.ndarray, energies: np.ndarray, i: int) -> BarycentricInterpolator:
    """Return the energy of a cumulative intensity in bin ``i``, as ``getPoint`` gives it.

    The polynomial through the edges ``max(i + 1 - POLYNOMIAL_REACH, 0)`` to
    ``min(i + 1 + POLYNOMIAL_REACH, last)``: McStas's ``iStart`` and ``iEnd`` of ``Epnt``, which is
    ``i + 1``. It is the one polynomial through those points, which Neville's method also gives.
    """
    first = max(i + 1 - POLYNOMIAL_REACH, 0)
    last = min(i + 1 + POLYNOMIAL_REACH, len(energies) - 1)
    return BarycentricInterpolator(cumulative[first : last + 1], energies[first : last + 1])


def source_wavelengths(source: Commodus_I3, params: dict[str, float]) -> tuple[float, float]:
    """Return the band of a ``Commodus_I3`` in wavelength, as McStas flies its neutrons.

    Parameters
    ----------
    source:
        The moderator.
    params:
        The values of the instrument parameters, which ``E0`` and ``E1`` may name.

    Returns
    -------
    :
        The shortest and the longest wavelength, in Å: those of the speeds McStas gives the
        highest and the lowest energy of the band.
    """
    e_min, e_max = band_energies(
        float(evaluate(source.E0, params)), float(evaluate(source.E1, params))
    )
    return float(_wavelength(np.array(e_max))), float(_wavelength(np.array(e_min)))


def isis_source(
    source: Commodus_I3,
    params: dict[str, float],
    *,
    neutrons: int,
    pulses: int,
    seed: int | None,
) -> tof.Source:  # type: ignore
    """Return the tof source of a ``Commodus_I3``: :func:`isis_pulse` of its table and band.

    Parameters
    ----------
    source:
        The moderator.
    params:
        The values of the instrument parameters, which ``E0`` and ``E1`` may name.
    neutrons:
        Number of neutrons per pulse.
    pulses:
        Number of pulses, one :attr:`.Commodus_I3.frequency` apart.
    seed:
        Seed of the random numbers. If ``None``, every source differs.

    Returns
    -------
    :
        The source, at 0 m: where McStas emits the neutrons.
    """
    e_min, e_max = band_energies(
        float(evaluate(source.E0, params)), float(evaluate(source.E1, params))
    )
    return tof.Source.from_distribution(  # type: ignore
        p=isis_pulse(read_moderator_table(table_path(source.Face)), e_min, e_max),
        neutrons=neutrons,
        pulses=pulses,
        frequency=sc.scalar(source.frequency, unit="Hz"),
        seed=seed,
    )
