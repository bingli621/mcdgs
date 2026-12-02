"""The monitors of LET, as LET_vanad.instr has them.

LET_vanad.instr has four kinds of McStas monitor. Each is here the ``Monitor_nD`` that records
the same: the same window, ``xwidth`` by ``yheight`` centered on the beam, the same axis, limits
and bins, and the neutron left unchanged.

- ``monitor1`` to ``monitor6``, ``TOF_monitor``: the time of arrival, in 100 bins over the times
  the neutrons of the band reach them, from the moderator at ``pha_offset``
  (:func:`time_limits`). ``monitor1`` is just before Chopper 1, each other just after a chopper.
  They record when the instrument parameter ``monitors_on`` is 1;
- at the entrance and the exit of the movable guide, ``PSD_monitor`` and ``Divergence_monitor``:
  the position, and the divergence within ±3°. They record when ``movable_monitors`` is 1;
- at the sample position, before the sample: the position, the divergence, the time of arrival
  within 1 % of that of ``ei``, and the energy, ``E_monitor``, from ``ei`` less a twelfth of the
  band to ``ei`` plus a sixth of it, or the whole band with ``de`` ``None``
  (:func:`sample_energy_limits`). They always record.
"""

from mcdgs.core import speed_from_energy
from mcdgs.core.components import Monitor_nD

from .layout import CH1_5_HALFGAP, L_CH1, L_CH2, L_CH3, L_CH4, L_CH5, SMIDGE, distance
from .sources import energy_band

TIME_BINS = 100  # of every time monitor
ENERGY_BINS = 100  # of the energy monitor
TOF_WIDTH = 0.06  # m, of monitor1 to monitor6
MOVABLE_FRONT = 21.485  # m, the monitors at the entrance of the movable guide
MOVABLE_BACK = 22.372  # m, the monitors at its exit
MOVABLE_WIDTH = 0.06  # m
MOVABLE_HEIGHT = 0.08  # m
MAX_DIVERGENCE = 3.0  # deg, either way, of every divergence monitor
DIVERGENCE_BINS = 50  # each way, of every divergence monitor
SAMPLE_TIME_WINDOW = 0.01  # the time monitor at the sample spans that of ei, 1 % either way

MONITORS_ON = "monitors_on == 1"  # when monitor1 to monitor6 record
MOVABLE_ON = "movable_monitors == 1"  # when the monitors at the movable guide record

# the time monitors: where, from the moderator, in m, and their height, in m
TIME_MONITORS = {
    "monitor1": (distance(L_CH1, -CH1_5_HALFGAP, -SMIDGE), 0.1),
    "monitor2": (distance(L_CH1, CH1_5_HALFGAP, SMIDGE), 0.1),
    "monitor3": (distance(L_CH2, SMIDGE), 0.1),
    "monitor4": (distance(L_CH3, SMIDGE), 0.1),
    "monitor5": (distance(L_CH4, SMIDGE), 0.08),
    "monitor6": (distance(L_CH5, CH1_5_HALFGAP, SMIDGE), 0.06),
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


DIVERGENCE_OPTIONS = (  # those of every Divergence_monitor of LET_vanad.instr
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


def _sample_monitor(name: str, width: float, height: float, options: str) -> Monitor_nD:
    """Create a monitor at ``sample_pos``."""
    return Monitor_nD(
        xwidth=width,
        yheight=height,
        restore_neutron=1,
        options=options,
        filename=name,
        at=[0, 0, 0],
        relative="sample_pos",
    )


def sample_energy_limits(ei: float, de: float | None) -> tuple[float, float]:
    """Return the energies the energy monitor at the sample spans.

    LET_vanad.instr spans ``ei`` less a twelfth of the band to ``ei`` plus a sixth of it: the
    sub-pulse the choppers pass, which reaches further above ``ei`` than below. With ``de``
    ``None`` the band is the widest one, and the monitor spans all of it.

    Parameters
    ----------
    ei:
        Incident energy, in meV.
    de:
        Factor from ``ei`` to each end of the band of the source, or ``None`` for the widest band.

    Returns
    -------
    :
        The lowest and the highest energy, in meV.

    Examples
    --------
    >>> [round(e, 4) for e in sample_energy_limits(3.7, 1.1)]
    [3.6411, 3.8177]
    >>> [round(e, 3) for e in sample_energy_limits(3.7, None)]
    [0.818, 8180.42]
    """
    e_min, e_max = energy_band(ei, de)
    if de is None:
        return e_min, e_max
    band = e_max - e_min
    return ei - band / 12, ei + band / 6


def sample_monitors(
    ei: float, de: float | None, pha_offset: float, sample_distance: float
) -> dict[str, Monitor_nD]:
    """Create the monitors at the sample position, which record the beam reaching the sample.

    Parameters
    ----------
    ei:
        Incident energy, in meV.
    de:
        Factor from ``ei`` to each end of the band of the source, or ``None`` for the widest band:
        it sets the span of the energy monitor (:func:`sample_energy_limits`).
    pha_offset:
        When the neutrons leave the moderator, in s.
    sample_distance:
        From the moderator to the sample, in m.

    Returns
    -------
    :
        ``sample_psd``, ``sample_divergence``, ``sample_tof`` and ``sample_energy``, in that
        order, relative to ``sample_pos``.
    """
    arrival = sample_distance / speed_from_energy(ei) + pha_offset  # s, of the neutrons of ei
    energies = sample_energy_limits(ei, de)
    return {
        "sample_psd": _sample_monitor("sample_psd", 0.04, 0.06, _psd_options(100, 0.04, 0.06)),
        "sample_divergence": _sample_monitor("sample_divergence", 0.06, 0.06, DIVERGENCE_OPTIONS),
        "sample_tof": _sample_monitor(
            "sample_tof",
            0.04,
            0.06,
            _axis(
                "time",
                arrival * (1 - SAMPLE_TIME_WINDOW),
                arrival * (1 + SAMPLE_TIME_WINDOW),
                TIME_BINS,
            ),
        ),
        "sample_energy": _sample_monitor(
            "sample_energy",
            0.04,
            0.06,
            _axis("energy", *energies, ENERGY_BINS),
        ),
    }
