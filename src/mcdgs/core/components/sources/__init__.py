"""Sources: the ESS butterfly moderator, the moderators of ISIS, and both masked by a chopper train."""

from .ess import ESS_butterfly
from .isis import Commodus_I3
from .masked import Polygon_Commodus_I3, Polygon_ESS_butterfly

__all__ = [
    "Commodus_I3",
    "ESS_butterfly",
    "Polygon_Commodus_I3",
    "Polygon_ESS_butterfly",
]
