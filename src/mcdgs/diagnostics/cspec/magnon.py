"""The magnon of the powder of CSPEC: its S(|Q|, E) table, and the bins of its maps.

:mod:`.diagnostics.cspec.powder_magnon` runs it on CSPEC and
:mod:`.diagnostics.trex.powder_magnon_long` on T-Rex, so that the two instruments can be compared.
"""

from pathlib import Path

from mcdgs.instruments.cspec.model import CSPEC
from mcdgs.mcstas import Workspace
from mcdgs.samples import write_magnon_sqw

SQW_NAME = "cspec_powder_magnon.sqw"  # in the inputs folder of the workspace; not that of T-Rex
# the magnon: a gap of MAGNON_GAP at Q = 0, up to MAGNON_TOP at the corner of the zone, within
# the 0.8 Ei that the arrival windows of the sub-pulses reach, 12 to 4.6 meV
MAGNON_GAP = 1.0  # meV
MAGNON_TOP = 8.0  # meV
MAGNON_JS = (MAGNON_TOP - MAGNON_GAP) / 24  # meV: the band is 24 JS wide
MAGNON_WIDTH = 0.01  # meV, the σ of the line: far below the narrowest FWHM of CSPEC, 0.1 meV
SQW_E_STEP = 0.005  # meV, the spacing of E of the table, finer than the line
SQW_Q_MAX = 6.0  # 1/Å, past the largest |Q| of CSPEC, 2 ki at the highest Ei
ENERGY_STEP = 0.1  # meV, the bin width in E of the maps
Q_STEP = 0.05  # 1/Å, the bin width in |Q| of the maps


def sqw_path(workspace: Workspace | None = None) -> Path:
    """Return the S(|Q|, E) file of the powder: ``SQW_NAME`` in the inputs folder.

    McStas reads it from the folder it runs in, so the path is absolute.

    Parameters
    ----------
    workspace:
        The workspace of the instrument. If ``None``, :meth:`.Workspace.find` of its workfolder.
    """
    workspace = Workspace.find(instrument=CSPEC.name) if workspace is None else workspace
    return (workspace.inputs_folder / SQW_NAME).resolve()


def write_sqw(path: str | Path) -> Path:
    """Write the S(|Q|, E) of the magnon of this diagnostic with :func:`.write_magnon_sqw`.

    The magnon has ``MAGNON_JS``, ``MAGNON_GAP`` and ``MAGNON_WIDTH``; the table runs to
    ``SQW_Q_MAX`` in |Q|, in steps of ``SQW_E_STEP`` in E.

    Parameters
    ----------
    path:
        The file to write.

    Returns
    -------
    :
        The path of the file.
    """
    return write_magnon_sqw(
        path,
        js=MAGNON_JS,
        gap=MAGNON_GAP,
        width=MAGNON_WIDTH,
        q_max=SQW_Q_MAX,
        e_step=SQW_E_STEP,
        rings=True,
    )
