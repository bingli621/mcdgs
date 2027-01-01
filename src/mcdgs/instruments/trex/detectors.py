"""The detector of T-Rex, after the sample.

The banana detector, a cylinder around the sample on ``sample_pos`` that lists every neutron
reaching it. A neutron that misses the beamstop of :mod:`.monitors`, or is scattered backward,
reaches it.

It is not in Table of Optics v3.2: it takes its size and pixels from the earlier McStas model of
T-Rex.
"""

import math

from mcdgs.core.components import Monitor_nD

BANANA_RADIUS = 3.0  # m, FIXME, not in Table of Optics v3.2: the sample-detector distance
BANANA_HEIGHT = 2.2  # m, FIXME, not in Table of Optics v3.2: -25 to 15 deg at 3 m
BANANA_CENTER_Y = -0.2978  # m, FIXME, not in Table of Optics v3.2: below the beam
BANANA_THETA_LIMITS = (-36, 144)  # deg, FIXME, not in Table of Optics v3.2
BANANA_THETA_BINS = 288  # FIXME, not in Table of Optics v3.2: 0.625° pixels
BANANA_Y_BINS = 136  # FIXME, not in Table of Optics v3.2: pixels about 16 mm high
FOCUS_MARGIN = 1.0  # deg, the focusing window of the sample is this much wider than the detector


def banana_detector() -> Monitor_nD:
    """Create the banana detector, a cylinder of ``BANANA_RADIUS`` around the sample.

    Its axis is vertical, through ``sample_pos``; it spans ``BANANA_THETA_LIMITS`` in the
    horizontal plane, 0° along the beam. It is ``BANANA_HEIGHT`` high and lowered by
    ``-BANANA_CENTER_Y``, so that, seen from the sample, it spans 25° below the beam to 15° above.
    Its pixels are ``BANANA_THETA_BINS`` in angle by ``BANANA_Y_BINS`` in height, numbered from 0
    as Mantid does. It lists every neutron that reaches it, with its pixel, time and wavelength, for
    :func:`mcdgs.mcstas.reader.read_pixels`.
    """
    theta_start, theta_stop = BANANA_THETA_LIMITS
    return Monitor_nD(
        radius=BANANA_RADIUS,
        yheight=BANANA_HEIGHT,
        restore_neutron=1,
        options=(  # theta in deg: the pixels, then what each event lists
            f"mantid banana, theta limits=[{theta_start} {theta_stop}] bins={BANANA_THETA_BINS}, "
            f"y bins={BANANA_Y_BINS}, neutron pixel min=0 t lambda, list all neutrons"
        ),
        filename="banana_detector",
        at=[0, BANANA_CENTER_Y, 0],
        relative="sample_pos",
    )


def detector_window() -> dict[str, float]:
    """Return the focusing window that covers the banana detector, seen from the sample.

    The window is centered on the middle of the detector in the horizontal plane, and reaches
    as far above that plane as below it, to the lower edge of the detector, which is the further
    one. McStas turns a window centered above or below the plane as a whole, which would leave
    the corners of the detector outside. It is ``FOCUS_MARGIN`` wider on every side: the sample
    is not a point.

    Returns
    -------
    :
        ``target_x``, ``target_z``, ``focus_aw`` and ``focus_ah`` of the sample, in the frame
        of ``sample_pos``.

    Examples
    --------
    >>> window = detector_window()
    >>> round(window["focus_aw"], 2), round(window["focus_ah"], 2)
    (182.0, 51.96)
    """
    theta_start, theta_stop = BANANA_THETA_LIMITS
    # the elevation of the edge of the detector furthest from the horizontal plane
    reach = max(abs(BANANA_CENTER_Y + sign * BANANA_HEIGHT / 2) for sign in (-1, 1))
    elevation = math.degrees(math.atan2(reach, BANANA_RADIUS))
    azimuth = math.radians((theta_start + theta_stop) / 2)
    return {
        "target_x": math.sin(azimuth),
        "target_z": math.cos(azimuth),
        "focus_aw": theta_stop - theta_start + 2 * FOCUS_MARGIN,
        "focus_ah": 2 * (elevation + FOCUS_MARGIN),
    }
