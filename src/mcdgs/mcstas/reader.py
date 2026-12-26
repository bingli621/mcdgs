"""Read the output of a McStas run into scipp, with McStasScript and mcstastox.

- :func:`read_mcstas_maps` reads the maps of monitors of a run, in n/s per bin, on their bin edges
  (:func:`.monitor_bins`): of a single run with McStasScript (``mcstasscript.load_data``), of a
  scan entry by entry with mcstastox, along the scan variable, since McStasScript loads only the
  first entry.
- :func:`map_on_bins` puts a map on its bins, for both.
- :func:`read_monitor_total` reads the total intensity of a monitor of a single run, as McStas
  sums it, with McStasScript.
- :func:`read_events` reads the neutrons of a detector, by pixel, with mcstastox.
- :func:`read_pixels` reads the detector pixels of every scan point, with mcstastox.
- :func:`read_detector_pixels` reads where every pixel of a detector is, reached or not, with
  mcstastox.
- :func:`numeric_parameters` keeps the instrument parameters of a file that are numbers.

:func:`.read_tof_maps` reads the maps of monitors of a tof run, on the same bins. Nothing here
knows an instrument: the components to read are named by the caller.

A scan file holds one entry per scan point (entry1, entry2, ...). Reading it needs a mcstastox
with ``entry_number`` support, which pyproject.toml pins.
"""

from collections.abc import Mapping
from pathlib import Path
from typing import Any

import mcstasscript as ms
import mcstastox
import numpy as np
import scipp as sc
from numpy.typing import ArrayLike, NDArray

from mcdgs.mcstas.runs import Run


def map_on_bins(
    name: str, intensity: NDArray, error: NDArray, bins: Mapping[str, sc.Variable]
) -> sc.DataArray:
    """Put the map of a monitor, in n/s per bin, on its bin edges.

    Parameters
    ----------
    name:
        The name of the monitor, for the error.
    intensity, error:
        The intensity per bin and its error, with an axis per item of ``bins``, in its order.
    bins:
        The bin edges of the map, by coordinate, as :func:`.monitor_bins` gives them.

    Returns
    -------
    :
        The intensity per bin, in n/s, with the square of its error as variances. Its dimensions
        are those of ``bins``, in their order, and its coordinates the bin edges.

    Raises
    ------
    ValueError
        If the map does not have the shape of ``bins``.
    """
    shape = tuple(len(edges) - 1 for edges in bins.values())
    if intensity.shape != shape:
        raise ValueError(
            f"{name}: McStas has a map of {intensity.shape} bins, the bins are {shape}"
        )
    return sc.DataArray(
        sc.array(dims=list(bins), values=intensity, variances=error**2, unit="1/s"),
        coords=dict(bins),
    )


def read_mcstas_maps(
    run: Run, bins: Mapping[str, Mapping[str, sc.Variable]]
) -> dict[str, sc.DataArray]:
    """Read the maps of monitors of a McStas run, in n/s per bin, on their bin edges.

    A single run is loaded once, as McStasScript loads it, ``mcstasscript.load_data``, which also
    reads McStas's own format of the runs of :class:`.McStasScriptDiagnostics`. A scan, a run
    with a ``variable``, is read entry by entry with mcstastox, since McStasScript loads only the
    first.

    Parameters
    ----------
    run:
        The run, as :class:`.Simulation` returns it or :meth:`.Run.load` reads it.
    bins:
        The bin edges of the map of each monitor, by the name of the monitor component, and by
        coordinate, in the order of the axes of the monitor, such as ``"toa"`` then
        ``"wavelength"`` of ``"time ... lambda ..."``: as :func:`.monitor_bins` gives them from
        its ``bin_limits``.

    Returns
    -------
    :
        The map of each monitor, by name: the intensity per bin, in n/s, with the square of its
        error as variances, along the dimensions of its bins, with the bin edges. Of a scan,
        along the scan variable first, with its values as the coordinate, in the unit of the
        record of the run and the order of the scan.

    Raises
    ------
    ValueError
        If several data sets of a single run have a name, or a map does not have the shape of
        its bins.

    Examples
    --------
    One monitor of a run, ``run``, on the bins of its ``Monitor_nD``, ``monitor``::

        maps = read_mcstas_maps(run, {"sample_monitor": monitor_bins(monitor.bin_limits)})
        sample_map = maps["sample_monitor"]
    """
    if run.variable is not None and run.values is not None:
        return _read_scan_maps(run.folder, run.variable, run.values, run.variable_unit, bins)
    data = ms.load_data(str(run.folder))  # once, for every monitor
    return {name: _read_run_map(name, data, edges) for name, edges in bins.items()}


def read_monitor_total(run: Run, monitor: str) -> float:
    """Return the total intensity of a monitor of a single run, as McStas sums it.

    It is the ``I`` McStas writes for the monitor, which ``mctest`` compares with the value of a
    ``%Example`` test, read with McStasScript, ``mcstasscript.load_data``.

    Parameters
    ----------
    run:
        The run, as :class:`.Simulation` returns it or :meth:`.Run.load` reads it: a single run,
        not a scan.
    monitor:
        The name of the monitor component.

    Raises
    ------
    ValueError
        If the run is a scan, or it has no data set or several of that name.
    """
    if run.variable is not None:
        raise ValueError(f"{run.folder}: a scan of {run.variable}, not a single run")
    component = ms.name_search(monitor, ms.load_data(str(run.folder)))
    if isinstance(component, list):  # McStasScript returns all of them, as a list
        raise ValueError(f"{monitor}: {len(component)} data sets of that name, not one")  # noqa: TRY004
    return float(component.metadata.total_I)


def _read_run_map(name: str, data: list[Any], bins: Mapping[str, sc.Variable]) -> sc.DataArray:
    """Read the map of a monitor of a single run, from the data McStasScript loads."""
    component = ms.name_search(name, data)
    if isinstance(component, list):  # McStasScript returns all of them, as a list
        # the name is ambiguous, not of a wrong type: a ValueError
        raise ValueError(f"{name}: {len(component)} data sets of that name, not one")  # noqa: TRY004
    # McStasScript has a 2D map as (y, x), the y axis first: the axes in reverse order of bins
    intensity = np.asarray(component.Intensity, dtype=float).T
    error = np.asarray(component.Error, dtype=float).T
    return map_on_bins(name, intensity, error, bins)


def _read_scan_maps(
    folder: Path,
    variable: str,
    values: list[float],
    unit: str | None,
    bins: Mapping[str, Mapping[str, sc.Variable]],
) -> dict[str, sc.DataArray]:
    """Read the maps of monitors of every entry of a scan, with mcstastox.

    Each entry is opened once, for every monitor. mcstastox's ``get_component_data`` finds no map
    of a ``Monitor_nD``, whose data lies one group below ``output``, in the group that its
    ``get_info_entry`` gives.
    """
    maps: dict[str, list[sc.DataArray]] = {name: [] for name in bins}
    for entry in range(1, len(values) + 1):
        with mcstastox.Read(str(folder), entry_number=entry) as data:
            for name, edges in bins.items():
                group = data.file_object.get_info_entry(name)
                intensity = np.asarray(group["data"], dtype=float)  # the axes in the order of bins
                error = np.asarray(group["errors"], dtype=float)
                maps[name].append(map_on_bins(name, intensity, error, edges))
    coord = sc.array(dims=[variable], values=values, unit=unit)
    return {
        name: sc.concat(entries, variable).assign_coords({variable: coord})
        for name, entries in maps.items()
    }


def numeric_parameters(parameters: Mapping[str, Any]) -> dict[str, float]:
    """Keep the instrument parameters that are numbers.

    Parameters
    ----------
    parameters:
        Instrument parameters by name.

    Returns
    -------
    :
        The numeric ones as floats. Others, e.g. the beam file name, are dropped.
    """
    numeric = {}
    for key, value in parameters.items():
        try:
            numeric[key] = float(value)
        except (TypeError, ValueError):
            pass
    return numeric


def _pixels(data: mcstastox.Read, detector: str, sample: str) -> sc.DataArray:
    """Return every pixel of ``detector``, from an open file, as :func:`read_detector_pixels`."""
    positions = np.ma.asarray(data.get_id_to_global_coordinates(component_name=detector))
    sample_position = data.get_global_component_coordinates(sample)
    # ids in a gap of the range are masked: no such pixel
    exists = ~np.ma.getmaskarray(positions).any(axis=1)
    (ids,) = np.nonzero(exists)
    return sc.DataArray(
        sc.ones(dims=["pixel_id"], shape=[ids.size]),
        coords={
            "pixel_id": sc.array(dims=["pixel_id"], values=ids),
            "position": sc.vectors(
                dims=["pixel_id"], values=np.ma.getdata(positions)[ids], unit="m"
            ),
            "sample_position": sc.vector(sample_position, unit="m"),
        },
    )


def _with_every_pixel(events: sc.DataArray, pixels: sc.DataArray) -> sc.DataArray:
    """Add to ``events``, by pixel, the pixels of ``pixels`` that have none, as empty bins."""
    reached = np.searchsorted(pixels.coords["pixel_id"].values, events.coords["pixel_id"].values)
    content = events.bins.constituents
    begin = np.zeros(pixels.size, dtype=np.int64)  # an empty bin begins and ends at 0
    end = begin.copy()
    begin[reached] = content["begin"].values
    end[reached] = content["end"].values
    binned = sc.bins(
        begin=sc.array(dims=pixels.dims, values=begin, unit=None),
        end=sc.array(dims=pixels.dims, values=end, unit=None),
        dim=content["dim"],
        data=content["data"],
    )
    return sc.DataArray(
        binned.copy(),  # puts the bins one after the other, as scipp needs to set their coords
        coords={
            "source_position": events.coords["source_position"],
            **{name: pixels.coords[name] for name in ("sample_position", "pixel_id", "position")},
        },
    )


def _export_events(
    data: mcstastox.Read,
    folder: str | Path,
    detector: str,
    source: str,
    sample: str,
    beam_direction: ArrayLike | None,
) -> sc.DataArray:
    """Export the events of ``detector``, by pixel, with mcstastox, from an open file.

    mcstastox gives the pixels the neutrons reached: the others are added, without events.

    Without ``source`` in the file, the source is put 1 m upstream of ``sample`` along
    ``beam_direction``, as :func:`read_pixels` describes.

    Raises
    ------
    ValueError
        If the file has no ``source`` and ``beam_direction`` is ``None``.
    """
    pixels = _pixels(data, detector, sample)
    if source in data.get_components():
        events = data.export_scipp(source, sample, component_name=detector)["events"]
        return _with_every_pixel(events, pixels)
    # no source in the file, e.g. a run from a beam file
    if beam_direction is None:
        raise ValueError(f"{folder}: no component {source!r}; give beam_direction to read it")
    direction = np.asarray(beam_direction, float)
    direction = direction / np.linalg.norm(direction)
    sample_pos = data.get_global_component_coordinates(sample)
    grouped = data.export_scipp(sample, sample, component_name=detector)["events"]
    grouped.coords["source_position"] = sc.vector(sample_pos - direction, unit="m")  # 1 m upstream
    return _with_every_pixel(grouped, pixels)


def read_events(
    folder: str | Path,
    detector: str,
    source: str,
    sample: str,
    beam_direction: ArrayLike | None = None,
    entry: int = 1,
) -> sc.DataArray:
    """Read the neutrons of a detector of a McStas NeXus file, by pixel.

    Parameters
    ----------
    folder:
        Run folder with the ``mccode.h5`` to read.
    detector:
        Name of the detector component, which must record an event list.
    source:
        Name of the component taken as the source. Only ``source_position`` comes from it, so
        any component on the incident beam will do: one just before the sample gives the
        direction of the beam there, where a guide bends it.
    sample:
        Name of the component at the sample position.
    beam_direction:
        Direction of the beam at the sample, for a file without ``source``, as in
        :func:`read_pixels`. If ``None``, a file without ``source`` raises.
    entry:
        The entry to read, from 1: of a scan file, the scan point.

    Returns
    -------
    :
        The neutrons, binned by ``pixel_id``, each with its weight in n/s and its time
        ``time_at_detector``, in ms. Every pixel of the detector is there, also those no neutron
        reached, since a normalization needs the solid angle of them all. The coords are
        ``position``, ``sample_position`` and ``source_position``, in the frame of the file.

    Raises
    ------
    ValueError
        If the file has no ``source`` and ``beam_direction`` is ``None``.
    """
    with mcstastox.Read(str(folder), entry_number=entry) as data:
        binned = _export_events(data, folder, detector, source, sample, beam_direction)
    binned.bins.coords["time_at_detector"] = binned.bins.coords.pop("t").to(unit="ms")
    binned.bins.unit = "1/s"  # McStas weights are n/s
    return binned


def read_detector_pixels(
    folder: str | Path, detector: str, sample: str, entry: int = 1
) -> sc.DataArray:
    """Read where every pixel of a detector is, without its neutrons.

    These are the pixels of :func:`read_events`, for a normalization, such as the coverage of
    MDNorm. mcstastox gives the position of every pixel id the detector has.

    Parameters
    ----------
    folder:
        Run folder with the ``mccode.h5`` to read.
    detector:
        Name of the detector component, which must record an event list.
    sample:
        Name of the component at the sample position.
    entry:
        The entry to read, from 1: of a scan file, the scan point. Every entry has the same
        pixels.

    Returns
    -------
    :
        One per pixel, along ``pixel_id``, with no data but ones, and the coords ``pixel_id``,
        ``position`` and ``sample_position``, in the frame of the file, as :func:`read_events`.
    """
    with mcstastox.Read(str(folder), entry_number=entry) as data:
        return _pixels(data, detector, sample)


def read_pixels(
    folder: str | Path,
    detector: str,
    source: str,
    sample: str,
    beam_direction: ArrayLike | None = None,
) -> list[tuple[dict[str, float], sc.DataArray]]:
    """Read the detector pixels of every scan point of a McStas NeXus file.

    Parameters
    ----------
    folder:
        Run folder with the ``mccode.h5`` to read.
    detector:
        Name of the detector component, which must record an event list.
    source:
        Name of the source component.
    sample:
        Name of the component at the sample position.
    beam_direction:
        Direction of the beam at the sample, for a file without ``source``, such as a run started
        from a beam file at the sample. It is in the frame of the file: for such a run that is
        the frame of ``sample_pos``, not the lab frame (see :class:`.Simulation`). The source is
        then put 1 m upstream of the sample along it, which gives the incident direction; the
        distance does not matter. If ``None``, a file without ``source`` raises.

    Returns
    -------
    :
        One ``(parameters, pixels)`` per scan point:

        - ``parameters``: the numeric instrument parameters of the point.
        - ``pixels``: event weights summed per pixel, over ``pixel_id``, 0 in those no
          neutron reached. The coords are those mcstastox gives, including ``position``,
          ``sample_position`` and ``source_position``.

    Raises
    ------
    ValueError
        If the file has no ``source`` and ``beam_direction`` is ``None``.
    """
    with mcstastox.Read(str(folder)) as data:
        n_entries = data.get_number_of_entries()

    points = []
    for entry in range(1, n_entries + 1):
        with mcstastox.Read(str(folder), entry_number=entry) as data:
            params = numeric_parameters(data.get_instrument_parameters())
            grouped = _export_events(data, folder, detector, source, sample, beam_direction)
        points.append((params, grouped.bins.sum()))  # events are grouped by pixel id
    return points
