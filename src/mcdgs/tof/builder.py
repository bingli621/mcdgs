"""Build the tof model of any :class:`.Instrument`, and give its disks as scippneutron choppers.

tof follows each neutron along a single flight path from the source, through the choppers, to
the detectors. It has no optics: guides, benders and slits transmit everything. So the builder
takes only the components tof understands, by type:

- the ``ESS_butterfly``, or the ``Polygon_ESS_butterfly`` that extends it, or the ISIS
  moderator ``Commodus_I3``, becomes the :class:`tof.Source`, which must be the only source;
- each ``NXdisk_chopper`` becomes a :class:`tof.Chopper`, through scippneutron's
  :class:`DiskChopper` (:func:`disk_chopper`), as both follow NeXus, with the slits the
  instrument gives tof on the beam axis, :meth:`.Instrument.tof_slit_edges`: its own, but for a
  disk whose slits are off the axis, such as the resolution choppers of LET;
- each ``Monitor_nD`` that histograms, a monitor, becomes a :class:`tof.Detector`, which records
  the neutrons reaching it. A curved one is centered on its position: its detector is its radius
  further on.
- the ``Monitor_nD`` that list pixels, the detector, whether one banana or several panels,
  become one :class:`tof.Detector`, ``DETECTOR``, where the first of them is in beam order. It is
  as far beyond the sample as they are (:func:`sample_to_detector`), which they must agree on;
- each sample that changes the energy of the neutrons, an ``Isotropic_Sqw``, a
  ``Phonon_simple`` or an inelastic or quasielastic ``Incoherent``, becomes a
  :class:`tof.InelasticSample` named after it (:func:`.inelastic_sample`): every neutron that
  reaches it loses or gains an energy drawn uniformly over the band of transfers of the McStas
  sample, from its lowest to its highest ``|w|``.

An instrument without a ``Monitor_nD`` gives a model without detectors.

Every other component, such as the optics, the markers or an elastic sample, is left out.

tof runs its components in the order of their distances, not of the McStas instrument. A monitor
that comes before an inelastic sample in beam order but lies beyond it, such as the beamstop
monitor of T-Rex, records in McStas the beam as if there were no sample, in tof the beam after
it.

:func:`get_choppers` gives the scippneutron :class:`DiskChopper` of each disk chopper by name,
which scippneutron can draw and :mod:`.acceptance` follows the pulse through.
:func:`beamline` gives the source and the distance of each component after it, for both.

The source: tof has a pulse of the ESS moderator for each instrument, sampled at its beam port.
The builder takes the one of the moderator's beam port, named by its ``sector`` and
``beamline`` (``"W7"``); a beam port it does not know gets tof's standard ESS pulse, ``"ess"``.
tof has no pulse of ISIS: a ``Commodus_I3`` gets the one it draws from its own table, from
:func:`.isis.isis_source`, at 0 m where McStas emits it.

Distances: a component's distance is the straight line from the source to its position
(:meth:`.Instrument.positions`). For T-Rex this is within 1 mm of the path along the curved
guide, under 1 % of the shortest chopper opening at 2 Å. McStas has the moderator at 0 m, and
the tof source stays where tof sampled its pulse, 5 cm from it: its times are those of the
neutrons there, so putting it at 0 m would add the flight over those 5 cm twice.
"""

from collections.abc import Mapping, Sequence

import numpy as np
import scipp as sc
import tof
from scippneutron.chopper.disk_chopper import DiskChopper

from mcdgs.core import Instrument, evaluate
from mcdgs.core.components import (
    Commodus_I3,
    Component,
    ESS_butterfly,
    Monitor_nD,
    NXdisk_chopper,
)
from mcdgs.tof.isis import isis_source, source_wavelengths
from mcdgs.tof.sample import inelastic_sample

Source = ESS_butterfly | Commodus_I3  # the sources tof takes; Polygon_ESS_butterfly extends one

# tof's pulse of the ESS moderator by beam port, ``sector`` and ``beamline``; else ``"ess"``
TOF_SOURCES = {"W7": "ess-trex", "W3": "ess-cspec"}
DETECTOR = "detector"  # the one tof detector of the Monitor_nD that list pixels
DETECTOR_TOLERANCE = 1e-6  # m, how far apart the components of the detector may put it


def sample_to_detector(component: Monitor_nD, params: Mapping[str, float]) -> float:
    """Return how far a detector component is from the sample, the component it is relative to.

    A curved one, such as a banana, is centered on the sample, or on the vertical through it:
    its radius. A flat one, such as a panel facing the sample: the distance of its center.

    Parameters
    ----------
    component:
        The detector component, relative to the sample.
    params:
        Instrument parameter values, for an ``at`` given as expressions.

    Returns
    -------
    :
        The distance in m.
    """
    if component.curved_radius is not None:
        return component.curved_radius
    return float(np.linalg.norm([float(evaluate(v, params)) for v in component.at]))


def disk_chopper(
    component: NXdisk_chopper,
    distance: float,
    params: Mapping[str, float],
    slit_edges: Sequence[float] | None = None,
) -> DiskChopper:
    """Return the scippneutron disk chopper of a McStas disk chopper.

    Both follow NeXus ``NXdisk_chopper``. On the beam axis, McStas has the angle under the beam,
    from the zero mark in the sense of ``slit_edges``, at
    ``beam_angle - 360 * nu * (t - delay)``; scippneutron at
    ``beam_position + phase - 360 * frequency * t``. So the slit edges, the signed frequency and
    the beam angle carry over, and the phase is ``360 * nu * delay``, as
    :meth:`DiskChopper.from_nexus` computes it from a delay.

    Only the timing on the beam axis counts for tof. ``zero_angle`` only says where the spindle
    lies, so it does not change it; ``xwidth``, ``jitter`` and ``abs_out`` are left out. The
    ``radius`` and, as the height of every slit, ``yheight`` carry over so that scippneutron
    draws the disk to scale, but tof does not use them; a ``yheight`` of 0 reaches the spindle,
    so the slits are as high as the radius.

    Parameters
    ----------
    component:
        The McStas disk chopper.
    distance:
        Its distance from the source, in m: the ``z`` of the axle.
    params:
        Instrument parameter values, for ``nu``, ``delay`` and ``beam_angle`` given as
        expressions.
    slit_edges:
        The slit edges to take, in deg, as :meth:`.Instrument.tof_slit_edges` gives them. If
        ``None``, those of ``component``.

    Returns
    -------
    :
        The disk chopper.

    Raises
    ------
    ValueError
        If ``nu`` is 0. McStas parks the disk, which tof cannot: it takes a disk at rest as open.

    Examples
    --------
    >>> chopper = NXdisk_chopper(name="c", slit_edges=[-10, 10], nu="f", delay=0.01)
    >>> disk = disk_chopper(chopper, 20.0, {"f": 14})
    >>> float(disk.frequency.value), float(disk.phase.value), disk.slit_end.values.tolist()
    (14.0, 50.4, [10.0])
    """
    nu = float(evaluate(component.nu, params))
    if nu == 0:
        raise ValueError(f"{component.name}: a parked disk (nu = 0) cannot be modeled in tof")
    delay = float(evaluate(component.delay, params))
    edges = np.array(component.slit_edges if slit_edges is None else slit_edges, float)
    n_slits = len(edges) // 2
    slit_height = component.yheight if component.yheight > 0 else component.radius
    return DiskChopper(
        axle_position=sc.vector([0.0, 0.0, distance], unit="m"),
        frequency=sc.scalar(nu, unit="Hz"),
        beam_position=sc.scalar(float(evaluate(component.beam_angle, params)), unit="deg"),
        phase=sc.scalar(360 * nu * delay, unit="deg"),
        slit_begin=sc.array(dims=["slit"], values=edges[0::2], unit="deg"),
        slit_end=sc.array(dims=["slit"], values=edges[1::2], unit="deg"),
        slit_height=sc.full(dims=["slit"], shape=[n_slits], value=float(slit_height), unit="m"),
        radius=sc.scalar(float(component.radius), unit="m"),
    )


def get_choppers(instrument: Instrument, *, as_built: bool = False) -> dict[str, DiskChopper]:
    """Return the scippneutron disk choppers of an instrument, through :func:`disk_chopper`.

    Parameters
    ----------
    instrument:
        The instrument, at its current parameters.
    as_built:
        If ``True``, each disk with its own slits, as McStas has it, to draw it. If ``False``,
        with the slits tof takes, :meth:`.Instrument.tof_slit_edges`.

    Returns
    -------
    :
        The disk chopper of each ``NXdisk_chopper`` after the source, by name, in beam order.

    Raises
    ------
    ValueError
        If the instrument has no source, ``ESS_butterfly``, ``Polygon_ESS_butterfly`` or
        ``Commodus_I3``, or more than one; or if a chopper is parked.
    """
    _, after_source = beamline(instrument)
    params = instrument.numeric_instr_params()
    return {
        name: disk_chopper(
            component,
            distance,
            params,
            None if as_built else instrument.tof_slit_edges(name, component),
        )
        for name, component, distance in after_source
        if isinstance(component, NXdisk_chopper)
    }


def build_tof(
    instrument: Instrument,
    *,
    neutrons: int = 1_000_000,
    seed: int | None = None,
    n_pulses: int = 1,
) -> tof.Model:  # type: ignore
    """Build the tof model of an instrument.

    Parameters
    ----------
    instrument:
        The instrument to build, at its current parameters.
    neutrons:
        Number of neutrons per pulse.
    seed:
        Seed of the random numbers of the source and of the inelastic samples. If ``None``,
        every build differs.
    n_pulses:
        Number of pulses of the source, one source period apart.

    Returns
    -------
    :
        The tof model: the source, then the choppers, the inelastic samples and the detectors
        in beam order: one detector per monitor, named after it, and ``DETECTOR`` for every
        ``Monitor_nD`` that lists pixels.

    Raises
    ------
    ValueError
        If the instrument has no source, ``ESS_butterfly``, ``Polygon_ESS_butterfly`` or
        ``Commodus_I3``, or more than one; if a chopper is parked; if the components of the detector
        are not all as far from the sample, or not relative to a component after the source; or if a
        file of an ``Isotropic_Sqw`` is not an S(q, w) or a powder file.
    """
    source, after_source = beamline(instrument)
    distances = {name: distance for name, _, distance in after_source}
    params = instrument.numeric_instr_params()
    model = tof.Model(source=_tof_source(source, params, neutrons, n_pulses, seed))
    detector: float | None = None  # where the detector is, once its first component is found
    for name, component, distance in after_source:
        match component:
            case NXdisk_chopper():
                # tof's conversion turns the signed frequency into a direction, and the phase
                edges = instrument.tof_slit_edges(name, component)
                disk = disk_chopper(component, distance, params, edges)
                model.add(tof.Chopper.from_diskchopper(disk, name=name))
            case Monitor_nD() if component.lists_pixels:  # part of the detector
                if component.at_relative not in distances:
                    raise ValueError(
                        f"{name}: the detector must be relative to the sample, after the source, "
                        f"not to {component.at_relative!r}"
                    )
                reached = distances[component.at_relative] + sample_to_detector(component, params)
                if detector is None:
                    detector = reached
                    model.add(tof.Detector(distance=sc.scalar(reached, unit="m"), name=DETECTOR))  # type: ignore
                elif abs(reached - detector) > DETECTOR_TOLERANCE:
                    raise ValueError(
                        f"{name}: {reached:g} m from the source, the detector {detector:g} m: tof "
                        "has one detector, all of it as far from the sample"
                    )
            case Monitor_nD():  # a curved one is centered on its position: its radius further on
                reached = distance + (component.curved_radius or 0)
                model.add(tof.Detector(distance=sc.scalar(reached, unit="m"), name=name))  # type: ignore
            case _:  # a sample that changes the energy, else not something tof understands
                sample = inelastic_sample(name, component, distance, seed)
                if sample is not None:
                    model.add(sample)
    return model


def _tof_source(
    source: Source, params: dict[str, float], neutrons: int, n_pulses: int, seed: int | None
) -> tof.Source:  # type: ignore
    """Return the tof source of an instrument's source, at its current parameters."""
    if isinstance(source, Commodus_I3):
        return isis_source(source, params, neutrons=neutrons, pulses=n_pulses, seed=seed)
    # the pulse of the moderator's beam port, else tof's standard ESS pulse, where tof sampled
    # it. cold_frac, yheight, the focusing and the performance factors are not used
    return tof.Source(
        facility=TOF_SOURCES.get(f"{source.sector}{source.beamline}", "ess"),
        neutrons=neutrons,
        pulses=n_pulses,
        frequency=sc.scalar(float(source.frequency), unit="Hz"),
        wmin=sc.scalar(float(evaluate(source.Lmin, params)), unit="angstrom"),
        wmax=sc.scalar(float(evaluate(source.Lmax, params)), unit="angstrom"),
        seed=seed,
    )  # type: ignore


def wavelength_band(source: Source, params: dict[str, float]) -> tuple[float, float]:
    """Return the band of a source in wavelength.

    Parameters
    ----------
    source:
        The source, from :func:`beamline`.
    params:
        The values of the instrument parameters, which the band may name.

    Returns
    -------
    :
        The shortest and the longest wavelength, in Å: ``Lmin`` and ``Lmax`` of an
        ``ESS_butterfly``, and those of the energy band of a ``Commodus_I3``
        (:func:`.isis.source_wavelengths`).
    """
    if isinstance(source, Commodus_I3):
        return source_wavelengths(source, params)
    return float(evaluate(source.Lmin, params)), float(evaluate(source.Lmax, params))


def beamline(
    instrument: Instrument,
) -> tuple[Source, list[tuple[str, Component, float]]]:
    """Return the source of an instrument and the components after it, with their distances.

    Parameters
    ----------
    instrument:
        The instrument.

    Returns
    -------
    :
        The source, and each component after it in beam order: its name, itself and
        its distance from the source, in m.

    Raises
    ------
    ValueError
        If the instrument has no source, ``ESS_butterfly``, ``Polygon_ESS_butterfly`` or
        ``Commodus_I3``, or more than one.
    """
    components = instrument.components
    sources = {
        name: c for name, c in components.items() if isinstance(c, ESS_butterfly | Commodus_I3)
    }
    if len(sources) != 1:
        raise ValueError(
            f"{instrument.name}: tof needs one source, ESS_butterfly, Polygon_ESS_butterfly or "
            f"Commodus_I3, found {list(sources)}"
        )
    ((source_name, source),) = sources.items()
    after_source = list(components)[list(components).index(source_name) + 1 :]

    positions = {name: np.array(xyz) for name, xyz in instrument.positions().items()}
    origin = positions[source_name]
    return source, [
        (name, components[name], float(np.linalg.norm(positions[name] - origin)))
        for name in after_source
    ]
