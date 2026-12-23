"""The S(Q, E) of a powder magnon in every sub-pulse of T-Rex: the resolution across the RRM.

:class:`.TRexPowderMagnon` is :class:`.TRex` with the powder of :func:`.powder_magnon` on
``sample_pos``, with the beamstop and the banana detector, as
:mod:`.diagnostics.trex.elastic_resolution_incoherent_short` has its vanadium: the same
cylinder and the same choppers, but at the default ``lambda0`` of :class:`.Params`, 2 Å, so 15
sub-pulses, each with its own incident energy; :mod:`.diagnostics.trex.powder_magnon_long` runs
it at 3 Å. Where vanadium gives one line at E = 0, the powder gives a dispersive magnon, from its
gap of :data:`.MAGNON_GAP` at small |Q| to the top of its band, :data:`.MAGNON_TOP`. The
S(|Q|, E) of the powder, from :func:`.write_magnon_sqw`, is a band at each |Q| between sharp edges, with a line
far narrower than the resolution: how much each sub-pulse blurs those edges is its resolution,
across E and |Q|. The powder scatters once, within ``d_phi`` of the horizontal plane: the height
of the window of :func:`.solid_angles.detector_window`, which covers the banana detector.

It runs in the mode of ``MODES``, ``"FF"``, the wide slits of the choppers, for high flux. The
S(|Q|, E) file of the powder, :func:`sqw_path`, is in the inputs folder of the workspace.

The runs, the reduction and the figures are those of :class:`.PowderMagnonPage`, with the bins
``ENERGY_STEP`` and ``Q_STEP`` and a color scale up to the ``MAP_PERCENTILE`` percentile.

Run McStas, then reduce and draw::

    pixi run python -c "from mcdgs.diagnostics.trex.powder_magnon_middle import page; page.main()"

Running the module only reduces the runs again, without McStas; with ``--simulate``, it runs McStas
first::

    pixi run python -m mcdgs.diagnostics.trex.powder_magnon_middle
"""

from pathlib import Path

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.trex.powder_magnon import PowderMagnonPage, TRexPowderMagnon
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.model import Params, TRex
from mcdgs.mcstas import Workspace
from mcdgs.samples import write_magnon_sqw
from mcdgs.samples.inelastic.powder import MAGNON_GAP, MAGNON_JS

NAME = "trex_powder_magnon_middle"
SQW_NAME = "trex_powder_magnon_middle.sqw"  # in the inputs folder of the workspace
MODES: tuple[Mode, ...] = ("FF",)  # high flux
ENERGY_STEP = 0.25  # meV, the bin width in E of the maps
Q_STEP = 0.1  # 1/Å, the bin width in |Q| of the maps
# the top of the color scale, as a percentile of the bins with neutrons: below the direct beam,
# in the few bins at E = 0 and the smallest |Q|, over a million times the band
MAP_PERCENTILE = 99.0


def sqw_path(workspace: Workspace | None = None) -> Path:
    """Return the S(|Q|, E) file of the powder: ``SQW_NAME`` in the inputs folder.

    McStas reads it from the folder it runs in, so the path is absolute.

    Parameters
    ----------
    workspace:
        The workspace of the instrument. If ``None``, :meth:`.Workspace.find` of its workfolder.
    """
    workspace = Workspace.find(instrument=TRex.name) if workspace is None else workspace
    return (workspace.inputs_folder / SQW_NAME).resolve()


def write_sqw() -> Path:
    """Write the S(|Q|, E) of the magnon at :func:`sqw_path`, with :func:`.write_magnon_sqw`."""
    return write_magnon_sqw(sqw_path(), rings=True)


# --8<-- [start:instrument]
def define_instrument(mode: Mode = "FF") -> TRexPowderMagnon:
    """Return the instrument of this diagnostic: :class:`.TRexPowderMagnon` at its defaults.

    Parameters
    ----------
    mode:
        The slits of the pulse-shaping and monochromatic choppers: ``"FF"``, the default, for
        high flux, ``"RR"`` for high resolution, or ``"RF"`` or ``"FR"`` between.
    """
    params = Params(mode=mode, source_masked=True)  # the defaults, in the mode, masked
    return TRexPowderMagnon(sqw_path(), params=params)


# --8<-- [end:instrument]

page = PowderMagnonPage(
    NAME,
    define_instrument,
    write_sqw,
    MODES,
    js=MAGNON_JS,
    gap=MAGNON_GAP,
    energy_step=ENERGY_STEP,
    q_step=Q_STEP,
    percentile=MAP_PERCENTILE,
)


if __name__ == "__main__":
    args = cli.parse_args(__doc__)
    if args.simulate:
        page.main(out=args.out)  # McStas, then the reduction
    else:
        page.analyze(out=args.out)  # the reduction of the runs already there, without McStas
