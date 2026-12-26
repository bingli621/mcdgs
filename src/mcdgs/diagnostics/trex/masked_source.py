"""The neutrons that reach the sample of T-Rex, from ESS_butterfly and from Polygon_ESS_butterfly.

Both runs are :class:`.TRexToSampleMonitor`, T-Rex up to its sample monitor, with the same number
of rays and the same seed. The first has the source of :func:`.sources.source`,
``ESS_butterfly``. The second has that of :func:`.sources.masked_source`,
``Polygon_ESS_butterfly``, masked by the six choppers. The sample monitor of both has wavelength
bins of ``LAMBDA_RESOLUTION`` and time bins of ``TIME_RESOLUTION``, finer than those of T-Rex, to
show the shape of each sub-pulse. :mod:`mcdgs.diagnostics.masked_source` runs and compares them.

:func:`main` runs both and saves the figures and the table. Run the module to do it::

    pixi run python -m mcdgs.diagnostics.trex.masked_source
"""

from pathlib import Path

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.masked_source import (
    LAMBDA_RESOLUTION,
    TIME_RESOLUTION,
    find_peaks,
    plot_peaks,
    plot_sources,
    run_source,
    summary_table,
)
from mcdgs.diagnostics.trex.to_sample_monitor import TRexToSampleMonitor
from mcdgs.instruments.trex.model import CtrlParams, TRex

# --8<-- [start:instrument]


def define_instrument(
    source_masked: bool = False,
    lambda_resolution: float = LAMBDA_RESOLUTION,
    time_resolution: float = TIME_RESOLUTION,
) -> TRexToSampleMonitor:
    """Return an instrument of this diagnostic: :class:`.TRexToSampleMonitor` with one source.

    The masked one has a name of its own, so that each is compiled in a build folder of its own.

    Parameters
    ----------
    source_masked:
        True for the masked source, False for the plain one.
    lambda_resolution, time_resolution:
        As in :class:`.TRexToSampleMonitor`.
    """
    ctrl_params = CtrlParams(source_masked=source_masked)  # the defaults otherwise
    instrument = TRexToSampleMonitor(
        ctrl_params=ctrl_params,
        lambda_resolution=lambda_resolution,
        time_resolution=time_resolution,
    )
    if source_masked:
        instrument.name = "trex_to_sample_monitor_masked"
    return instrument


# --8<-- [end:instrument]


def main(
    out: Path | None = None,
    ncount: float = 1e8,
    seed: int = 1,
    lambda_resolution: float = LAMBDA_RESOLUTION,
    time_resolution: float = TIME_RESOLUTION,
) -> list[Path]:
    """Run both sources of :class:`.TRexToSampleMonitor`, print the table and save the files.

    The figures are ``trex_masked_source.png`` and ``trex_masked_source_log.png``, on a linear
    and on a log intensity axis, from :func:`plot_sources`, and ``trex_masked_source_peaks.png``,
    from :func:`plot_peaks`; ``trex_masked_source.txt`` is the table of :func:`summary_table`.

    Parameters
    ----------
    out:
        Folder of the files; by default ``trex_masked_source`` in the results folder.
    lambda_resolution:
        The wavelength bin of the sample monitor, in Å.
    time_resolution:
        Its time bin, in s.
    """
    name = "trex_masked_source"
    plain_instrument, masked_instrument = (
        define_instrument(masked, lambda_resolution, time_resolution) for masked in (False, True)
    )
    plain = run_source(plain_instrument, f"{name}_plain", ncount, seed)
    masked = run_source(masked_instrument, f"{name}_masked", ncount, seed)

    table = summary_table(plain, masked, ncount)
    print(table, end="")
    folder = cli.output_folder(out, "trex_masked_source", TRex.name)

    peaks = find_peaks(masked)
    conditions = (
        f"ncount = {int(ncount):,} each\n{plain_instrument.running_conditions('source_masked')}"
    )
    files = [
        cli.save_figure(
            plot_sources(
                (plain, masked),
                f"T-Rex flux at the sample monitor, {conditions}",
                log_y=log_y,
            ),
            folder / f"{name}{suffix}.png",
        )
        for suffix, log_y in (("", False), ("_log", True))
    ]
    fig = plot_peaks(
        (plain, masked),
        f"The {len(peaks)} sub-pulses at the sample monitor, {conditions}",
        peaks,
    )
    files.append(cli.save_figure(fig, folder / f"{name}_peaks.png"))
    files.append(cli.save_text(table, folder / f"{name}.txt"))
    return files


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
