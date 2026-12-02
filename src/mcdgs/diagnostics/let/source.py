"""The beam at the entrance of the shutter of LET, from McStas and from tof.

:class:`LETSource` is the source of LET and a time and wavelength monitor at the entrance of
the shutter, the first optics, 1.68 m from the moderator, as large as the shutter: the focusing
rectangle of the source. Nothing stands between the two, so McStas and tof should see the same
pulse there. Both draw it from the same McStas table of the moderator (:mod:`mcdgs.tof.isis`).

Counts and intensity, scale and error bars are as at the source of T-Rex: McStas sets the
weights of its rays itself, in n/s, while each tof neutron has weight 1, so tof takes its weight
from McStas, the total of McStas over that of tof (:func:`.rescale_tof_to_mcstas`).

:func:`main` runs both models and reads the intensity of each on the bins of the monitor.
:func:`.rescale_tof_to_mcstas` gives the scale of tof, :func:`.mcstas_vs_tof` puts both maps side by
side in n/s, :func:`.print_means` prints their mean time and wavelength, and
:func:`.plot_comparison` draws them. Run the module to do all of it, with the band of LET at its
default ``ei``, 3.7 meV, and with a band of 1 to 10 Å::

    pixi run python -m mcdgs.diagnostics.let.source
"""

import math
from dataclasses import dataclass
from pathlib import Path

from mcdgs.core import SE2V, Instrument, param, speed_from_wavelength
from mcdgs.core.components import Commodus_I3, Monitor_nD, Progress_bar
from mcdgs.core.components.monitors import monitor_time_limits, time_lambda_options
from mcdgs.diagnostics import cli, compare
from mcdgs.instruments.let.sources import (
    FOCUS_DISTANCE,
    FOCUS_HEIGHT,
    FOCUS_WIDTH,
    energy_band,
    source,
    wavelength_band,
)
from mcdgs.mcstas import Simulation, read_mcstas_maps
from mcdgs.reduction.binning import monitor_bins
from mcdgs.tof import build_tof, read_tof_maps

# the moderator of LET emits 99.9 % of its neutrons within 3.2 ms: the time axis of the monitor
# runs from the fastest neutron leaving at 0 to the slowest leaving that late
EMISSION_TIME = 3.2e-3  # s
TIME_RESOLUTION = 2e-5  # s, the width of a time bin, 20 µs
LAMBDA_BINS = 100  # over the band, whatever its width

WIDE_BAND = (1.0, 10.0)  # Å, a band of most of the wavelengths LET uses


def band_of_wavelengths(l_min: float, l_max: float) -> tuple[float, float]:
    """Return the ``ei`` and ``de`` of the band from ``l_min`` to ``l_max``, as McStas flies it.

    Parameters
    ----------
    l_min, l_max:
        The band, in Å.

    Returns
    -------
    :
        ``ei``, in meV, and ``de``: ``ei * de`` is the energy of ``l_min`` and ``ei / de`` that
        of ``l_max``, of the speed McStas gives a neutron, ``SE2V √E``.

    Examples
    --------
    >>> ei, de = band_of_wavelengths(*WIDE_BAND)
    >>> round(ei, 4), round(de, 9)
    (8.1804, 10.0)
    """
    e_high, e_low = ((speed_from_wavelength(l) / SE2V) ** 2 for l in (l_min, l_max))
    return math.sqrt(e_high * e_low), math.sqrt(e_high / e_low)


# --8<-- [start:instrument]
@dataclass(frozen=True)
class LETSourceParams:
    """Control parameters of :class:`LETSource`, those of ``LET`` that set its source.

    Parameters
    ----------
    ei:
        Incident energy, in meV.
    de:
        The source simulates ``ei / de`` to ``ei * de``, as in ``LET``.
    """

    ei: float = param(3.7, "meV", "incident energy")
    de: float = param(1.1, "", "the source simulates ei / de to ei * de")


class LETSource(Instrument):
    """The source of LET and a time and wavelength monitor at the entrance of the shutter.

    The monitor is the entrance of the shutter, 1.68 m from the moderator, 40 mm wide and
    90 mm high: the focusing rectangle of the source. It spans the band of the source.

    Parameters
    ----------
    params:
        Control parameters. If ``None``, the defaults of :class:`LETSourceParams`.
    """

    params_class = LETSourceParams
    name = "let_source"  # the McStas instrument name

    origin: Progress_bar
    source: Commodus_I3
    source_monitor: Monitor_nD

    def __init__(self, params: LETSourceParams | None = None) -> None:
        super().__init__(params)
        ei, de = self.params.ei, self.params.de
        self.origin = Progress_bar(at=[0, 0, 0])
        self.source = source(*energy_band(ei, de))
        band = wavelength_band(ei, de)
        time_limits = monitor_time_limits(FOCUS_DISTANCE, band, EMISSION_TIME)
        self.source_monitor = Monitor_nD(
            xwidth=FOCUS_WIDTH,
            yheight=FOCUS_HEIGHT,
            restore_neutron=1,
            options=time_lambda_options(
                FOCUS_DISTANCE,
                time_limits,
                band,
                (band[1] - band[0]) / LAMBDA_BINS,
                TIME_RESOLUTION,
            ),
            filename="source_monitor",
            at=[0, 0, FOCUS_DISTANCE],
            relative="origin",
        )


def define_instrument(ei: float = 3.7, de: float = 1.1) -> LETSource:
    """Return the instrument of this diagnostic.

    Parameters
    ----------
    ei:
        Incident energy, in meV.
    de:
        The source simulates ``ei / de`` to ``ei * de``.

    Returns
    -------
    :
        :class:`LETSource` with that band.
    """
    source_params = LETSourceParams(ei=ei, de=de)
    return LETSource(source_params)


# --8<-- [end:instrument]


def main(
    out: Path | None = None,
    ncount: float = 1e6,
    neutrons: int = 1_000_000,
    seed: int = 1,
    ei: float = 3.7,
    de: float = 1.1,
    folder_name: str = "let_source",
) -> Path:
    """Run both models of :class:`LETSource`, print their means and save the figure.

    Parameters
    ----------
    out:
        Folder of the figure, ``<folder_name>.png``. If ``None``, ``let_source`` in the
        results folder of :meth:`.Workspace.find`.
    ncount:
        Number of McStas neutrons.
    neutrons:
        Number of tof neutrons.
    seed:
        Seed of the random numbers of both models.
    ei:
        Incident energy, in meV.
    de:
        The source simulates ``ei / de`` to ``ei * de``.
    folder_name:
        Name of the McStas run folder, and file name of the figure, without ``.png``.

    Returns
    -------
    :
        The path of the figure.
    """
    instrument = define_instrument(ei, de)
    # --8<-- [start:run_mcstas]
    # run McStas
    sim = Simulation(instrument)
    mcstas_run = sim.run(folder_name=folder_name, ncount=ncount, seed=seed)
    # --8<-- [end:run_mcstas]
    # --8<-- [start:run_tof]
    # run tof, then read the monitor of both on the bins of the McStas map: time, wavelength
    tof_model = build_tof(instrument, neutrons=neutrons, seed=seed)
    tof_run = tof_model.run()
    # --8<-- [end:run_tof]

    # the bins of the map of the monitor, time and wavelength, read from the monitor
    bins = {"source_monitor": monitor_bins(instrument.source_monitor.bin_limits)}
    # the map of each model on those bins, a scipp data array with its errors as variances:
    # McStas in n/s, tof in neutrons, a bin of N neutrons with the Poisson error √N
    mcstas_map = read_mcstas_maps(mcstas_run, bins)["source_monitor"]
    tof_counts = read_tof_maps(tof_run, bins)["source_monitor"]

    # tof has no flux: each of its neutrons stands for the total of McStas over that of tof
    scale = compare.rescale_tof_to_mcstas(tof_counts, mcstas_map)  # n/s per tof neutron
    # both maps side by side in n/s: tof times the scale, its Poisson errors scaled along
    comparison = compare.mcstas_vs_tof(
        "source_monitor", mcstas_map, tof_counts, ncount, neutrons, scale
    )

    # the mean time and wavelength of each model, weighted by its intensity, and the scale
    compare.print_means(comparison)
    print(f"McStas total {mcstas_map.sum().value:.4g} n/s, {scale:.4g} n/s per tof neutron")

    # top row: the time and wavelength map of each model, on one color scale; bottom row: the
    # wavelength spectrum and the time profile of both, with their error bars
    e_min, e_max = energy_band(ei, de)
    title = f"LET flux at the entrance of the shutter, {e_min:.3g} to {e_max:.3g} meV"
    fig = compare.plot_comparison(comparison, title)

    return cli.save_figure(fig, cli.output_folder(out, "let_source") / f"{mcstas_run.name}.png")


if __name__ == "__main__":
    out_folder = cli.parse_out(__doc__)
    # the band of LET at its default ei, 3.7 meV
    main(out=out_folder, folder_name="let_source_ei_3.7meV")
    # 1 to 10 Å
    wide_ei, wide_de = band_of_wavelengths(*WIDE_BAND)
    main(out=out_folder, ei=wide_ei, de=wide_de, folder_name="let_source_1_to_10A")
