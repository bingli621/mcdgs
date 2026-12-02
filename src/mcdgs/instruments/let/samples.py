"""The sample of LET_vanad.instr: a thin-walled vanadium tube.

A hollow cylinder 24 mm across and 4 mm high, with walls 0.25 mm thick. Its cross-sections and
volume per atom are those of vanadium, the defaults of ``Incoherent``. It scatters in every
direction, and a neutron interacts with a probability of 0.2. A neutron it does not scatter is
absorbed, so the direct beam does not reach the detector.
"""

from typing import Any

from mcdgs.core.components import Incoherent

ABSORB_UNSCATTERED = "if (!SCATTERED) ABSORB;"  # the EXTEND of the sample of LET_vanad.instr


def vanadium_tube(**params: Any) -> Incoherent:
    """Create the vanadium tube of LET_vanad.instr.

    Parameters
    ----------
    **params:
        Further ``Incoherent`` parameters, or changes to its values (e.g. ``name``,
        ``relative``).

    Returns
    -------
    :
        The sample.
    """
    return Incoherent(
        **{
            "radius": 0.012,
            "yheight": 0.004,
            "thickness": 0.00025,
            "p_interact": 0.2,
            "concentric": 0,
            "extend": ABSORB_UNSCATTERED,
            **params,
        }
    )
