"""The monitors of LET, as ISIS_LET.instr has them.

ISIS_LET.instr has four kinds of McStas monitor. Each is here the ``Monitor_nD`` that records
the same: the same window, ``xwidth`` by ``yheight`` centered on the beam, the same axis, limits
and bins, and the neutron left unchanged.

- ``monitor1`` to ``monitor6``, ``TOF_monitor``: the time of arrival, in 100 bins over the times
  the neutrons of the band reach them, from the moderator at ``pha_offset``
  (:func:`time_limits`). ``monitor1`` is just before ``ps1``, each other just after a chopper.
  They record when the instrument parameter ``monitors_on`` is 1;
- at the entrance and the exit of the movable guide, ``PSD_monitor`` and ``Divergence_monitor``:
  the position, and the divergence within ±3°. They record when ``movable_monitors`` is 1;
- at the sample position, before the sample, two monitors that always record
  (:func:`sample_monitors`): ``sample_psd``, the position, as the ``PSD_monitor`` of
  ISIS_LET.instr there, and ``sample_monitor``, a map of the time of arrival against the
  wavelength over the whole band. Both are ``SAMPLE_WIDTH`` by ``SAMPLE_HEIGHT``, wider than the
  beam there, where ISIS_LET.instr has 40 mm by 60 mm, which cuts its edges.
  ISIS_LET.instr also has a ``Divergence_monitor``, a ``TOF_monitor`` and an ``E_monitor``
  there, which are left out.

:func:`shutter_monitor`, at the entrance of the shutter, is not in ISIS_LET.instr, nor in
:class:`.LET`: the diagnostics of the source and of the neutrons on the sample add it.
"""

from mcdgs.core import speed_from_energy
from mcdgs.core.components import Monitor_nD
from mcdgs.core.components.monitors import monitor_time_limits, time_lambda_options

from .choppers import L_CR, L_FO, L_PR, L_PS, L_RES, PAIR_HALFGAP, distance
from .detectors import L_SAMPLE
from .sources import (
    EMISSION_TIME,
    FOCUS_DISTANCE,
    FOCUS_HEIGHT,
    FOCUS_WIDTH,
    wavelength_band,
)

SMIDGE = 0.001  # m, from a disk to the monitor after it, or from monitor1 to ps1
TIME_BINS = 100  # of every time monitor
TOF_WIDTH = 0.06  # m, of monitor1 to monitor6
MOVABLE_FRONT = 21.485  # m, the monitors at the entrance of the movable guide
MOVABLE_BACK = 22.372  # m, the monitors at its exit
MOVABLE_WIDTH = 0.06  # m
MOVABLE_HEIGHT = 0.08  # m
MAX_DIVERGENCE = 3.0  # deg, either way, of every divergence monitor
DIVERGENCE_BINS = 50  # each way, of every divergence monitor
SAMPLE_WIDTH = 0.08  # m, of both monitors at the sample, across the beam
SAMPLE_HEIGHT = 0.1  # m
PSD_BINS = 100  # each way, of the position monitor at the sample
SAMPLE_TIME_RESOLUTION = 1e-5  # s, the width of a time bin of sample_monitor, 10 µs
SAMPLE_LAMBDA_BINS = 400  # of sample_monitor, over the band of the source
# the time axis of shutter_monitor runs from the fastest neutron leaving at 0 to the slowest leaving
# EMISSION_TIME late, by when the moderator of LET has emitted 99.9 % of its neutrons
SHUTTER_TIME_RESOLUTION = 2e-5  # s, the width of a time bin, 20 µs
SHUTTER_LAMBDA_BINS = 100  # over the band, whatever its width

MONITORS_ON = "monitors_on == 1"  # when monitor1 to monitor6 record
MOVABLE_ON = "movable_monitors == 1"  # when the monitors at the movable guide record

# the time monitors: where, from the moderator, in m, and their height, in m
TIME_MONITORS = {
    "monitor1": (distance(L_PS, -PAIR_HALFGAP, -SMIDGE), 0.1),
    "monitor2": (distance(L_PS, PAIR_HALFGAP, SMIDGE), 0.1),
    "monitor3": (distance(L_FO, SMIDGE), 0.1),
    "monitor4": (distance(L_PR, SMIDGE), 0.1),
    "monitor5": (distance(L_CR, SMIDGE), 0.08),
    "monitor6": (distance(L_RES, PAIR_HALFGAP, SMIDGE), 0.06),
}


def time_limits(
    distance: float, e_min: float, e_max: float, pha_offset: float
) -> tuple[float, float]:
    """Return when the neutrons of a band reach a distance, leaving the moderator at a time.

    Parameters
    ----------
    distance:
        From the moderator, in m.
    e_min, e_max:
        The band, in meV.
    pha_offset:
        When they leave the moderator, in s.

    Returns
    -------
    :
        The arrival of the fastest, of ``e_max``, and of the slowest, of ``e_min``, in s.
    """
    return (
        distance / speed_from_energy(e_max) + pha_offset,
        distance / speed_from_energy(e_min) + pha_offset,
    )


def _axis(variable: str, start: float, stop: float, bins: int) -> str:
    """Write an axis of ``Monitor_nD`` as McDGS reads it (:attr:`.Monitor_nD.bin_limits`).

    Every digit of the limits, so that McStas bins exactly where they say.
    """
    return f"{variable} limits=[{start!r} {stop!r}] bins={bins}"


def time_monitor(name: str, e_min: float, e_max: float, pha_offset: float) -> Monitor_nD:
    """Create one of ``monitor1`` to ``monitor6``, the ``TOF_monitor`` of that name.

    Parameters
    ----------
    name:
        A key of :data:`TIME_MONITORS`.
    e_min, e_max:
        The band of the source, in meV.
    pha_offset:
        When the neutrons leave the moderator, in s.

    Returns
    -------
    :
        A new monitor on the beam axis, relative to ``origin``, that records when
        ``monitors_on`` is 1.
    """
    distance, height = TIME_MONITORS[name]
    start, stop = time_limits(distance, e_min, e_max, pha_offset)
    return Monitor_nD(
        xwidth=TOF_WIDTH,
        yheight=height,
        restore_neutron=1,
        options=_axis("time", start, stop, TIME_BINS),
        filename=name,
        when=MONITORS_ON,
        at=[0, 0, distance],
        relative="origin",
    )


def _psd_options(bins: int, width: float, height: float) -> str:
    """Write the axes of a ``PSD_monitor`` of ``bins`` by ``bins`` over its window."""
    return f"{_axis('x', -width / 2, width / 2, bins)}, {_axis('y', -height / 2, height / 2, bins)}"


DIVERGENCE_OPTIONS = (  # those of every Divergence_monitor of ISIS_LET.instr
    f"{_axis('hdiv', -MAX_DIVERGENCE, MAX_DIVERGENCE, DIVERGENCE_BINS)}, "
    f"{_axis('vdiv', -MAX_DIVERGENCE, MAX_DIVERGENCE, DIVERGENCE_BINS)}"
)


def movable_monitors() -> dict[str, dict[str, Monitor_nD]]:
    """Create the monitors at the entrance and at the exit of the movable guide.

    Returns
    -------
    :
        ``"front"`` and ``"back"``, each with its position and its divergence monitor by
        name, relative to ``origin``, that record when ``movable_monitors`` is 1.
    """

    def monitor(name: str, z: float, options: str) -> Monitor_nD:
        return Monitor_nD(
            xwidth=MOVABLE_WIDTH,
            yheight=MOVABLE_HEIGHT,
            restore_neutron=1,
            options=options,
            filename=name,
            when=MOVABLE_ON,
            at=[0, 0, z],
            relative="origin",
        )

    return {
        "front": {
            "movable_front_psd": monitor(
                "movable_front_psd",
                MOVABLE_FRONT,
                _psd_options(50, MOVABLE_WIDTH, MOVABLE_HEIGHT),
            ),
            "movable_front_divergence": monitor(
                "movable_front_divergence", MOVABLE_FRONT, DIVERGENCE_OPTIONS
            ),
        },
        "back": {
            "movable_back_psd": monitor(
                "movable_back_psd", MOVABLE_BACK, _psd_options(100, MOVABLE_WIDTH, MOVABLE_HEIGHT)
            ),
            "movable_back_divergence": monitor(
                "movable_back_divergence", MOVABLE_BACK, DIVERGENCE_OPTIONS
            ),
        },
    }


def _sample_monitor(name: str, options: str) -> Monitor_nD:
    """Create a monitor at ``sample_pos``, ``SAMPLE_WIDTH`` by ``SAMPLE_HEIGHT``."""
    return Monitor_nD(
        xwidth=SAMPLE_WIDTH,
        yheight=SAMPLE_HEIGHT,
        restore_neutron=1,
        options=options,
        filename=name,
        at=[0, 0, 0],
        relative="sample_pos",
    )


def sample_monitors(ei: float, de: float | None) -> dict[str, Monitor_nD]:
    """Create the monitors at the sample position, which record the beam reaching the sample.

    Both are ``SAMPLE_WIDTH`` by ``SAMPLE_HEIGHT``, wider than the beam.

    Parameters
    ----------
    ei:
        Incident energy, in meV.
    de:
        Factor from ``ei`` to each end of the band of the source, or ``None`` for the widest band:
        it sets the axes of ``sample_monitor``.

    Returns
    -------
    :
        ``sample_psd``, the position in ``PSD_BINS`` by ``PSD_BINS``, and ``sample_monitor``, the
        time of arrival against the wavelength, in that order, relative to ``sample_pos``. Its
        wavelength axis is the band of the source in ``SAMPLE_LAMBDA_BINS`` bins; its time axis
        runs from the fastest neutron of the band, leaving the moderator at once, to the slowest,
        leaving ``EMISSION_TIME`` late, in bins of ``SAMPLE_TIME_RESOLUTION``.
    """
    band = wavelength_band(ei, de)
    time_limits = monitor_time_limits(L_SAMPLE, band, EMISSION_TIME)
    options = time_lambda_options(
        L_SAMPLE,
        time_limits,
        band,
        (band[1] - band[0]) / SAMPLE_LAMBDA_BINS,
        SAMPLE_TIME_RESOLUTION,
    )
    return {
        "sample_psd": _sample_monitor(
            "sample_psd", _psd_options(PSD_BINS, SAMPLE_WIDTH, SAMPLE_HEIGHT)
        ),
        "sample_monitor": _sample_monitor("sample_monitor", options),
    }


# --8<-- [start:shutter_monitor]
def shutter_monitor(ei: float, de: float | None) -> Monitor_nD:
    """Create the time and wavelength monitor at the entrance of the shutter.

    It is the entrance of the shutter, 1.68 m from the moderator, 40 mm wide and 90 mm high: the
    focusing rectangle of the source of LET. Its wavelength axis is the band of the source in
    ``SHUTTER_LAMBDA_BINS`` bins; its time axis runs from the fastest neutron of the band, leaving at
    once, to the slowest, leaving ``EMISSION_TIME`` late, in bins of ``SHUTTER_TIME_RESOLUTION``.

    Parameters
    ----------
    ei:
        Incident energy, in meV.
    de:
        The source simulates ``ei / de`` to ``ei * de``, or with ``None`` the widest band.

    Returns
    -------
    :
        A new monitor named ``source_monitor`` in McStas, relative to ``origin``.
    """
    band = wavelength_band(ei, de)
    time_limits = monitor_time_limits(FOCUS_DISTANCE, band, EMISSION_TIME)
    return Monitor_nD(
        xwidth=FOCUS_WIDTH,
        yheight=FOCUS_HEIGHT,
        restore_neutron=1,
        options=time_lambda_options(
            FOCUS_DISTANCE,
            time_limits,
            band,
            (band[1] - band[0]) / SHUTTER_LAMBDA_BINS,
            SHUTTER_TIME_RESOLUTION,
        ),
        filename="source_monitor",
        at=[0, 0, FOCUS_DISTANCE],
        relative="origin",
    )


# --8<-- [end:shutter_monitor]
