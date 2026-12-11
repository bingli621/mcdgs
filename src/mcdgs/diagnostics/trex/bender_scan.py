"""How the bender passes each band of wavelengths, from a scan of its rotation.

:class:`TRexBenderScan` is :class:`.TRex` up to its sample monitor, at ``sample_pos``, with every
chopper parked and the bender in: without a sample, and without the beamstop and the banana
detector after it. The scan reads its sample monitor: its time and wavelength map, summed over
time, in bands of :data:`BAND_WIDTH` centered on its multiples.
:func:`run_bender_scan` scans ``b_rot`` with the bender in, and runs once with it out;
:func:`plot_bender_scan` reads the sample monitor of both with :func:`.read_mcstas_maps`, sums
each map over time and into the bands, and draws the intensity per band of the scan over that of
the same band with the bender out. :func:`main` does both; run the module for it::

    pixi run python -m mcdgs.diagnostics.trex.bender_scan
"""

from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import scipp as sc
from matplotlib.figure import Figure
from numpy.typing import NDArray

from mcdgs.diagnostics import cli
from mcdgs.instruments.trex.guides.bispectral import BENDER_ROTATION
from mcdgs.instruments.trex.model import Params, TRex
from mcdgs.instruments.trex.monitors import sample_monitor
from mcdgs.mcstas import Run, Simulation, Workspace, read_mcstas_maps
from mcdgs.reduction.binning import monitor_bins

BAND_WIDTH = 0.5  # Å: the bands are centered on its multiples, 0.5, 1.0, 1.5 Å, ...
BAND_LIMITS = (0.25, 9.75)  # Å: the edges of the first and the last band, 0.5 and 9.5 Å


# --8<-- [start:instrument]
class TRexBenderScan(TRex):
    """T-Rex from the source to the sample monitor, without a sample.

    The beamstop and the banana detector, after the sample, are left out. The sample monitor
    covers the bands, :data:`BAND_LIMITS`, so that the edge of every band is also the edge of a
    bin; it keeps them when the parameters change. Guide 4a, the bender and guide 4b are all in
    the instrument; ``bender_in`` chooses the path, as an instrument parameter, so that a run of
    the scan can set it.

    Parameters
    ----------
    params:
        Control parameters, as in :class:`.TRex`.
    """

    name = "trex_bender_scan"  # the McStas instrument name

    def __init__(self, params: Params) -> None:
        super().__init__(params=params)
        # after the sample monitor
        del self.beamstop
        del self.banana_detector
        self.sample_monitor = sample_monitor(lambda_limits=BAND_LIMITS)  # on the edges of the bands

    def update_params(self, **values: Any) -> None:
        """Change control parameters, as :meth:`.TRex.update_params`, keeping the bands.

        A new ``lambda0`` gives the sample monitor the band of the source in
        :meth:`.TRex.update_params`; it is set back to :data:`BAND_LIMITS` here.

        Parameters
        ----------
        **values:
            New values by parameter name.
        """
        super().update_params(**values)
        self.sample_monitor = sample_monitor(lambda_limits=BAND_LIMITS)


def define_instrument() -> TRexBenderScan:
    """Return the instrument of this diagnostic: :class:`TRexBenderScan`.

    The white beam, 0.1 to 10 Å, with every chopper parked on the wide slits of ``"FF"``, and the
    bender in. The runs of the scan still set ``bender_in`` themselves: the scan with the bender
    in, the run without it with it out.
    """
    # the white beam, every chopper parked, the bender in; the rest as default
    params = Params(lambda0=None, rrm=0, bender_in=True)
    return TRexBenderScan(params)


# --8<-- [end:instrument]


def run_bender_scan(
    instrument: TRexBenderScan,
    angles: NDArray | None = None,
    ncount: float = 1e7,
    seed: int = 1,
    workspace: Workspace | None = None,
) -> tuple[Run, Run]:
    """Scan the rotation of the bender, and run once without it.

    The scan goes to the run folder ``bender_scan`` of the workspace, the run without the
    bender to ``bender_out``; each replaces the one of an earlier call.

    Parameters
    ----------
    instrument:
        The instrument to run, as :func:`define_instrument` gives it. The runs set
        ``bender_in`` themselves.
    angles:
        The values of ``b_rot``, in deg. If ``None``, 19 from -0.8 to 0.1 deg.
    ncount:
        Number of McStas neutrons, per angle and in the run without the bender.
    seed:
        Seed of the random numbers.
    workspace:
        The folders to write into. If ``None``, :meth:`.Workspace.find`.

    Returns
    -------
    :
        The scan and the run without the bender.
    """
    if angles is None:
        angles = np.linspace(-0.8, 0.1, 19)

    # --8<-- [start:run_scan]
    sim = Simulation(instrument, workspace)
    bender_in_scan = sim.scan(
        variable="b_rot",
        values=angles,
        folder_name="bender_scan",
        ncount=ncount,
        seed=seed,
        bender_in=1,
    )
    print(f"Saved {bender_in_scan.data_file}")
    bender_out_run = sim.run(
        folder_name="bender_out",
        ncount=ncount,
        seed=seed,
        bender_in=0,
    )
    # --8<-- [end:run_scan]
    print(f"Saved {bender_out_run.data_file}")
    return bender_in_scan, bender_out_run


def plot_bender_scan(
    instrument: TRexBenderScan, bender_in_scan: Run, bender_out_run: Run
) -> Figure:
    """Draw the scan of :func:`run_bender_scan`.

    Each curve is one wavelength band, divided by the same band without the bender, so the
    bender-out intensity is 1. The bands take matplotlib's default colors in turn, solid for
    the first ten and dash-dotted for the next, and the legend gives the center and half width
    of each.

    Parameters
    ----------
    instrument:
        The instrument of the runs, whose sample monitor gives the bins of its maps.
    bender_in_scan:
        The scan with the bender in.
    bender_out_run:
        The run with the bender out.

    Returns
    -------
    :
        The figure.
    """
    bins = {"sample_monitor": monitor_bins(instrument.sample_monitor.bin_limits)}
    # --8<-- [start:read]
    bender_in = read_mcstas_maps(bender_in_scan, bins)["sample_monitor"]  # along b_rot
    bender_out = read_mcstas_maps(bender_out_run, bins)["sample_monitor"]
    # over time, then over the bins of each band: the edges of the bands, 0.25, 0.75, ...
    # 9.75 Å, are edges of bins, so each bin goes whole to one band, and the variances add
    bands = sc.linspace("wavelength", *BAND_LIMITS, 20, unit="Å")
    bender_in = bender_in.sum("toa").rebin(wavelength=bands)
    bender_out = bender_out.sum("toa").rebin(wavelength=bands)
    # --8<-- [end:read]
    # --8<-- [start:transmission]
    # scipp does not broadcast variances, which would correlate the points: each point gets a
    # copy of the reference of its own, and scipp adds the relative errors in quadrature
    ratio = bender_in / bender_out.broadcast(sizes=bender_in.sizes).copy()
    # --8<-- [end:transmission]
    angles = ratio.coords["b_rot"].values
    centers = sc.midpoints(ratio.coords["wavelength"]).values

    fig, ax = plt.subplots(figsize=(8, 4.8), layout="constrained")
    n_colors = 10  # the default color cycle, C0 to C9: past it the colors come again
    for band, center in enumerate(centers):
        curve = ratio["wavelength", band]
        ax.errorbar(
            angles,
            curve.values,
            sc.stddevs(curve).values,
            color=f"C{band % n_colors}",
            linestyle="-" if band < n_colors else "-.",
            label=f"{center:.2f}±{BAND_WIDTH / 2:.2f} Å",
        )
    ax.axhline(1, color="black", linestyle="--", label="bender out")
    ax.axvline(
        BENDER_ROTATION, color="black", linestyle=":", label=f"b_rot = {BENDER_ROTATION:.3f} deg"
    )
    ax.set_ylim(bottom=0)
    ax.set_xlabel("b_rot [deg]")
    ax.set_ylabel("Intensity at the sample monitor / bender out")
    ax.legend(loc="center left", bbox_to_anchor=(1, 0.5), fontsize="small")  # beside the plot
    return fig


def main(out: Path | None = None, ncount: float = 1e7, seed: int = 1) -> Path:
    """Run the scan of the bender and save its figure.

    Parameters
    ----------
    out:
        Folder of the figures. If ``None``, ``trex_bender_scan`` in the results folder of
        :meth:`.Workspace.find`.
    ncount:
        Number of McStas neutrons, per angle and in the run without the bender.
    seed:
        Seed of the random numbers.

    Returns
    -------
    :
        The path of the figure, ``bender_scan.png``.
    """
    instrument = define_instrument()
    bender_in_scan, bender_out_run = run_bender_scan(instrument, ncount=ncount, seed=seed)
    fig = plot_bender_scan(instrument, bender_in_scan, bender_out_run)
    return cli.save_figure(
        fig, cli.output_folder(out, "trex_bender_scan", TRex.name) / "bender_scan.png"
    )


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
