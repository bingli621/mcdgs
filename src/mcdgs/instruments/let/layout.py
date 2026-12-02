"""Where the choppers and the sample of LET are, from the moderator, as LET_vanad.instr declares.

LET is straight: every component is on the beam axis, along +z from the moderator face at
``origin``, at the distance LET_vanad.instr gives it. The pairs of disks of Chopper 1 and Chopper
5 straddle their chopper's place, ``CH1_5_HALFGAP`` before and after it, and each monitor after a
chopper is ``SMIDGE`` past the disk it follows. :func:`distance` adds them up.
"""

L_CH1 = 7.833  # m, Chopper 1, between its two disks
L_CH2 = 8.200  # m, Chopper 2
L_CH3 = 11.749  # m, Chopper 3
L_CH4 = 15.664  # m, Chopper 4
L_CH5 = 23.499  # m, Chopper 5, between its two disks
L_SAMPLE = 25.0  # m, the sample
CH1_5_HALFGAP = 0.005  # m, from the place of Chopper 1 or 5 to each of its disks
SMIDGE = 0.001  # m, from a disk to the monitor after it, or to the one before Chopper 1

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
    >>> distance(L_CH2, SMIDGE), distance(L_CH5, CH1_5_HALFGAP)
    (8.201, 23.504)
    """
    return round(sum(parts), NM_DIGITS)
