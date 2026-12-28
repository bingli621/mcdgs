"""The powder magnons of the diagnostics: their S(|Q|, E) tables, and the powder that scatters them.

Every page with a powder magnon runs one of these, chosen in reach of the incident energies of its
sub-pulses, and named after the top of its band:

- :data:`MAGNON_100_MEV`: T-Rex at 1 Å, :mod:`.diagnostics.trex.powder_magnon_short`.
- :data:`MAGNON_20_MEV`: T-Rex at 2 Å, :mod:`.diagnostics.trex.powder_magnon_middle`.
- :data:`MAGNON_8_MEV`: CSPEC at 3 Å, :mod:`.diagnostics.cspec.powder_magnon`, and T-Rex at 3 Å,
  :mod:`.diagnostics.trex.powder_magnon_long`. Both have sub-pulses of about 15 to 6 meV, so the two
  instruments can be compared.
- :data:`MAGNON_2P5_MEV`: LET, :mod:`.diagnostics.let.powder_magnon`.

All are the ferromagnet of :mod:`.samples.inelastic.powder`, with the cell of :data:`.MAGNON_A`, and
:func:`magnon_sample` is the powder of every page. :mod:`.diagnostics.powder_magnon` reduces and
draws what the instruments measure.
"""

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from mcdgs.core.components import Isotropic_Sqw
from mcdgs.mcstas import Workspace
from mcdgs.samples import powder_magnon, write_magnon_sqw
from mcdgs.samples.inelastic.powder import (
    MAGNON_GAP,
    MAGNON_SIGMA_COH,
    MAGNON_SIGMA_INC,
    MAGNON_TOP,
    MAGNON_WIDTH,
    SQW_E_STEP,
    SQW_Q_MAX,
    SQW_Q_STEP,
)

P_INTERACT = 0.9  # the fraction of the neutrons made to scatter in the powder
SAMPLE_SPLIT = 4  # each neutron of the beam goes through the powder this many times
SIGMA_INC = MAGNON_SIGMA_INC  # barns per cell: the incoherent line of the powder, elastic
INCOHERENT = SIGMA_INC / MAGNON_SIGMA_COH  # its weight against the coherent S, for the model


@dataclass(frozen=True)
class Magnon:
    """A magnon of a powder: its band, its S(|Q|, E) table, and the bins of its maps.

    Parameters
    ----------
    sqw_name:
        The name of the file of its table, in the inputs folder of each instrument.
    gap:
        The energy of the magnon at Q = 0, in meV.
    top:
        Its energy at the corner of the zone, in meV.
    width:
        σ of its line, in meV, far below the resolution of the instrument.
    sqw_q_max:
        The largest |Q| of the table, in 1/Å, past what the instrument reaches.
    sqw_e_step:
        The spacing of E in the table, in meV, finer than the line.
    energy_step, q_step:
        The bin widths of the maps, in meV and 1/Å.
    sqw_q_step:
        The spacing of |Q| in the table, in 1/Å.

    Examples
    --------
    >>> MAGNON_20_MEV.js
    0.625
    """

    sqw_name: str
    gap: float
    top: float
    width: float
    sqw_q_max: float
    sqw_e_step: float
    energy_step: float
    q_step: float
    sqw_q_step: float = SQW_Q_STEP

    @property
    def js(self) -> float:
        """The coupling times the spin, in meV: the band is 24 JS wide."""
        return (self.top - self.gap) / 24

    def sqw_path(self, instrument: str) -> Path:
        """Return the S(|Q|, E) file: ``sqw_name`` in the inputs folder of an instrument.

        Each instrument writes and reads its own copy. McStas reads it from the folder it runs in,
        so the path is absolute.

        Parameters
        ----------
        instrument:
            The name of the instrument, such as ``CSPEC.name``: its folder in the workspace.
        """
        return (Workspace.find(instrument=instrument).inputs_folder / self.sqw_name).resolve()

    def write_sqw(self, path: str | Path) -> Path:
        """Write the S(|Q|, E) table with :func:`.write_magnon_sqw`, with the Bragg rings at E = 0.

        Parameters
        ----------
        path:
            The file to write, such as :meth:`sqw_path`; its folder is created.
        """
        return write_magnon_sqw(
            path,
            js=self.js,
            gap=self.gap,
            width=self.width,
            q_max=self.sqw_q_max,
            q_step=self.sqw_q_step,
            e_step=self.sqw_e_step,
            rings=True,
        )


MAGNON_100_MEV = Magnon(
    sqw_name="trex_powder_magnon_short.sqw",
    gap=5.0,
    top=100.0,
    width=0.1,  # far below the narrowest FWHM of T-Rex at 1 Å, 1.5 meV
    sqw_q_max=24.0,  # past the largest |Q| of the highest Ei, 217 meV, on the gain side
    sqw_e_step=0.05,
    energy_step=1.0,
    q_step=0.1,
    sqw_q_step=0.05,
)

# the default magnon of mcdgs.samples
MAGNON_20_MEV = Magnon(
    sqw_name="trex_powder_magnon_middle.sqw",
    gap=MAGNON_GAP,
    top=MAGNON_TOP,
    width=MAGNON_WIDTH,
    sqw_q_max=SQW_Q_MAX,
    sqw_e_step=SQW_E_STEP,
    energy_step=0.25,
    q_step=0.1,
)

# the file keeps the name it had when only CSPEC ran it, so that the runs made with it stay valid
MAGNON_8_MEV = Magnon(
    sqw_name="cspec_powder_magnon.sqw",
    gap=1.0,
    top=8.0,  # within the 0.8 Ei that the arrival windows of CSPEC reach, 12 to 4.6 meV
    width=0.01,  # far below the narrowest FWHM of CSPEC, 0.1 meV
    sqw_q_max=6.0,  # past the largest |Q| of CSPEC, 2 ki at the highest Ei
    sqw_e_step=0.005,
    energy_step=0.1,
    q_step=0.05,
)

MAGNON_2P5_MEV = Magnon(
    sqw_name="let_powder_magnon.sqw",
    gap=0.3,
    top=2.5,  # within the 3 meV that the arrival window of the sub-pulse of ei, 3.7 meV, reaches
    width=0.005,
    sqw_q_max=10.0,  # past the largest |Q| of LET, 2 ki sin 70° at the highest Ei
    sqw_e_step=0.0025,
    energy_step=0.02,
    q_step=0.05,
)


# --8<-- [start:sample]
def magnon_sample(sqw_file: str | Path, d_phi: float, **params: Any) -> Isotropic_Sqw:
    """Return the powder of every page, :func:`.powder_magnon`, scattering once, onto the detector.

    Besides its table, the magnon and the Bragg rings, it scatters incoherently, with ``SIGMA_INC``:
    elastic, the same in every direction, as vanadium. ``P_INTERACT`` of the neutrons are made to
    scatter, and each goes through the powder ``SAMPLE_SPLIT`` times (McStas SPLIT), to fill S(Q, E)
    more smoothly.

    Parameters
    ----------
    sqw_file:
        Its S(|Q|, E) file, such as :meth:`Magnon.sqw_path`.
    d_phi:
        The height it scatters into, about the horizontal plane, in deg: that of the detector.
    **params:
        Further ``Isotropic_Sqw`` parameters.
    """
    return powder_magnon(
        sqw_file,
        name="sample",
        order=1,
        d_phi=d_phi,
        p_interact=P_INTERACT,
        split=SAMPLE_SPLIT,
        sigma_inc=SIGMA_INC,
        **params,
    )


# --8<-- [end:sample]
