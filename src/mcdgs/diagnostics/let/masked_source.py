"""The neutrons that reach the sample of LET, from Commodus_I3 and from Polygon_Commodus_I3.

Both runs are :class:`LETToSampleMonitor`, with the same number of rays and the same seed, one with
the plain source, one with that masked by the seven disks. The sample monitor is that of LET, with
wavelength bins of 0.025 Å: the ``LAMBDA_RESOLUTION`` of T-Rex and CSPEC would make a map of
32 million bins over 0.1 to 10 Å. :mod:`mcdgs.diagnostics.masked_source` runs and compares them.

Run it::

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
from mcdgs.instruments.let.model import LET, CtrlParams


# --8<-- [start:instrument]
class LETToSampleMonitor(LET):
    """LET from the source to its sample monitor, without a sample.

    The detector and its arm, after the sample monitor, are left out.
    """

    name = "let_to_sample_monitor"  # the McStas instrument name

    def __init__(self, ctrl_params: CtrlParams) -> None:
        super().__init__(ctrl_params=ctrl_params)
        # after the sample monitor
        self.remove_components("detector_arm", "banana_detector")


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
    ctrl_params = CtrlParams(source_masked=source_masked)  # the defaults otherwise
    instrument = LETToSampleMonitor(ctrl_params=ctrl_params)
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
        Folder of the files; by default ``let_masked_source`` in the results folder.
    """
    name = "let_masked_source"
    plain_instrument, masked_instrument = (define_instrument(masked) for masked in (False, True))
    plain = run_source(plain_instrument, f"{name}_plain", ncount, seed)
    masked = run_source(masked_instrument, f"{name}_masked", ncount, seed)

    table = summary_table(plain, masked, ncount)
    print(table, end="")
    folder = cli.output_folder(out, name, LET.name)

    peaks = find_peaks(masked)
    conditions = (
        f"ncount = {int(ncount):,} each\n{plain_instrument.running_conditions('source_masked')}"
    )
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
