"""The neutrons that reach the sample of LET, from Commodus_I3 and from Polygon_Commodus_I3.

Both runs are :class:`LETToSampleMonitor`, LET up to its sample monitor, with the same number of
rays and the same seed. The first has the source of :func:`.sources.source`, ``Commodus_I3``.
The second has that of :func:`.sources.masked_source`, ``Polygon_Commodus_I3``, masked by the
seven disks. The sample monitor of both is that of LET: over the widest band, 0.1 to 10 Å, a
map of wavelength bins of 0.025 Å and time bins of 10 µs, the time bins of the masked source
diagnostics of T-Rex and CSPEC, ``TIME_RESOLUTION``. Their wavelength bins,
``LAMBDA_RESOLUTION``, would make a map of 32 million bins over that band.
:mod:`mcdgs.diagnostics.masked_source` runs and compares them.

:func:`main` runs both and saves the figures and the table. Run the module to do it::

    pixi run python -m mcdgs.diagnostics.let.masked_source
"""

from pathlib import Path

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.masked_source import (
    find_peaks,
    plot_peaks,
    plot_sources,
    run_source,
    summary_table,
)
from mcdgs.instruments.let.model import DEFAULT_PARAMS, LET, Params


# --8<-- [start:instrument]
class LETToSampleMonitor(LET):
    """LET from the source to its sample monitor, without a sample.

    The detector and its arm, after the sample monitor, are left out.

    Parameters
    ----------
    params:
        Control parameters.
    source_masked:
        As in :class:`.LET`: False for the plain source, True for the masked one.
    """

    name = "let_to_sample_monitor"  # the McStas instrument name

    def __init__(self, params: Params = DEFAULT_PARAMS, source_masked: bool = False) -> None:
        super().__init__(params=params, source_masked=source_masked)
        # after the sample monitor
        del self.detector_arm
        del self.banana_detector


def define_instrument(source_masked: bool = False) -> LETToSampleMonitor:
    """Return an instrument of this diagnostic: :class:`LETToSampleMonitor` with one source.

    The masked one has a name of its own, so that each is compiled in a build folder of its own.

    Parameters
    ----------
    source_masked:
        True for the masked source, False for the plain one.

    Returns
    -------
    :
        The instrument, at the default control parameters.
    """
    params = Params()  # the default control parameters
    instrument = LETToSampleMonitor(params=params, source_masked=source_masked)
    if source_masked:
        instrument.name = "let_to_sample_monitor_masked"
    return instrument


# --8<-- [end:instrument]


def main(out: Path | None = None, ncount: float = 1e8, seed: int = 1) -> list[Path]:
    """Run both sources of :class:`LETToSampleMonitor`, print the table and save the files.

    The figures are ``let_masked_source.png`` and ``let_masked_source_log.png``, on a linear and
    on a log intensity axis, from :func:`.plot_sources`, and ``let_masked_source_peaks.png``,
    from :func:`.plot_peaks`; ``let_masked_source.txt`` is the table of :func:`.summary_table`.

    Parameters
    ----------
    out:
        Folder of the files. If ``None``, ``let_masked_source`` in the results folder of
        :meth:`.Workspace.find`.
    ncount:
        Number of McStas rays of each run.
    seed:
        Seed of the random numbers of both runs.

    Returns
    -------
    :
        The paths of the figures, linear, log then the peaks, and of the table.
    """
    name = "let_masked_source"
    plain_instrument, masked_instrument = (define_instrument(masked) for masked in (False, True))
    plain = run_source(plain_instrument, f"{name}_plain", ncount, seed)
    masked = run_source(masked_instrument, f"{name}_masked", ncount, seed)

    table = summary_table(plain, masked, ncount)
    print(table, end="")
    folder = cli.output_folder(out, name, LET.name)

    peaks = find_peaks(masked)
    conditions = f"ncount = {int(ncount):,} each\n{plain_instrument.running_conditions()}"
    files = [
        cli.save_figure(
            plot_sources(
                (plain, masked),
                f"LET flux at the sample monitor, {conditions}",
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
