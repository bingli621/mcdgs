"""The pixels of a detector, seen from the sample: their angles, and which of them see the beam.

The beam comes along ``BEAM_DIRECTION``, as in the frame of ``sample_pos``, where a run from the
sample is.
"""

import numpy as np
import scipp as sc

__all__ = [
    "BEAM_DIRECTION",
    "DIRECT_BEAM_RADIUS",
    "horizontal_angle",
    "scattered_pixels",
    "two_theta",
]

BEAM_DIRECTION = (0.0, 0.0, 1.0)  # the incident beam in the frame of SAMPLE
DIRECT_BEAM_RADIUS = 0.2  # 1/Å: the direct beam, far above the rest, is left out of the scale


def two_theta(binned: sc.DataArray) -> sc.Variable:
    """Return the scattering angle of each pixel, from the beam along ``BEAM_DIRECTION``.

    Parameters
    ----------
    binned:
        The neutrons by pixel, as :func:`.read_events`, with the pixel ``position`` and the
        ``sample_position``, in the frame of ``sample_pos``.

    Returns
    -------
    :
        The angle between the beam and the direction from the sample to each pixel, in deg,
        along the pixel dimension.
    """
    scattered = binned.coords["position"] - binned.coords["sample_position"]
    beam = sc.vector(BEAM_DIRECTION)
    cosine = sc.dot(scattered, beam) / sc.norm(scattered)
    return sc.acos(sc.values(cosine)).to(unit="deg")


def horizontal_angle(position: sc.Variable, sample_position: sc.Variable) -> sc.Variable:
    """Return the horizontal angle θ of each position about the vertical through the sample.

    θ is 0 along the beam, +z, and positive toward +x, as the ``theta`` of the banana detector
    of T-Rex and the :func:`.panel_angle` of the panels of CSPEC.

    Parameters
    ----------
    position:
        The positions, such as of the pixels.
    sample_position:
        The position of the sample.

    Returns
    -------
    :
        The angle in deg, from -180 to 180, along the dimensions of ``position``.
    """
    offset = position - sample_position
    return sc.atan2(y=offset.fields.x, x=offset.fields.z).to(unit="deg")


def scattered_pixels(binned: sc.DataArray, min_two_theta: float) -> sc.DataArray:
    """Leave out the pixels close to the beam, such as those that see the direct beam.

    Parameters
    ----------
    binned:
        The neutrons by pixel, as :func:`.read_events`.
    min_two_theta:
        The smallest scattering angle kept, in deg.

    Returns
    -------
    :
        The pixels at ``two_theta`` of ``min_two_theta`` or more, from :func:`two_theta`.
    """
    (dim,) = binned.dims
    keep = two_theta(binned).values >= min_two_theta
    return binned[dim, np.flatnonzero(keep)]
