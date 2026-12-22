"""Sources: the ESS butterfly moderator, the moderators of ISIS, and both masked by a chopper train."""

from .ess import ESS_butterfly
from .ess_masked import Polygon_ESS_butterfly
from .isis import Commodus_I3
from .isis_masked import Polygon_Commodus_I3

# the sources masked by a chopper train, whose ``choppers`` the builder declares: a type, and
# what ``isinstance`` takes
MaskedSource = Polygon_ESS_butterfly | Polygon_Commodus_I3

__all__ = [
    "Commodus_I3",
    "ESS_butterfly",
    "MaskedSource",
    "Polygon_Commodus_I3",
    "Polygon_ESS_butterfly",
]
