"""Where the choppers and the sample of LET are, from the moderator, as LET_vanad.instr declares.

LET is straight: every component is on the beam axis, along +z from the moderator face at
``origin``, at the distance LET_vanad.instr gives it. The pulse-shaping and the resolution
choppers are pairs of disks that straddle their place, ``PAIR_HALFGAP`` before and after it,
and each monitor after a chopper is ``SMIDGE`` past the disk it follows. :func:`distance` adds
them up.

Around the resolution choppers the beam runs in two channels, the double funnel of Bewley et al.
(2011), centered ``CHANNEL_X`` to either side of the beam axis.
"""

L_PS = 7.833  # m, the pulse-shaping choppers, between the two disks
L_FO = 8.200  # m, the frame-overlap chopper
L_PR = 11.749  # m, the pulse-removal chopper
L_CR = 15.664  # m, the contaminant-removal chopper
L_RES = 23.499  # m, the resolution choppers, between the two disks
L_SAMPLE = 25.0  # m, the sample
PAIR_HALFGAP = 0.005  # m, from the place of a pair to each of its disks
SMIDGE = 0.001  # m, from a disk to the monitor after it, or to the one before ps1
CHANNEL_X = 0.010  # m, from the beam axis to the middle of each channel of the double funnel

NM_DIGITS = 9  # a distance is kept to 1 nm, in m, as Instrument.positions gives them


def distance(*parts: float) -> float:
    """Add up distances along the beam, to 1 nm.

    The sum of decimal distances in floating point can miss by 1e-15 m, such as
    ``8.200 + 0.001`` giving ``8.200999999999999``: rounded, it is the distance the file means.

    Parameters
    ----------
    *parts:
        The distances, in m, each signed.

    Returns
    -------
    :
        Their sum, rounded to ``NM_DIGITS`` decimals.

    Examples
    --------
    >>> distance(L_FO, SMIDGE), distance(L_RES, PAIR_HALFGAP)
    (8.201, 23.504)
    """
    return round(sum(parts), NM_DIGITS)
