"""The neutrons that reach the sample of CSPEC, from ESS_butterfly and from Polygon_ESS_butterfly.

Both runs are the section of :class:`.CSPEC` up to its sample monitor, with the same number of rays
and the same seed, one with the plain source, one with that masked by the eight choppers.
:mod:`mcdgs.diagnostics.masked_source` runs and compares them.

Run it::

    pixi run python -m mcdgs.diagnostics.cspec.masked_source
"""

from pathlib import Path

from mcdgs.core import Section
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
from mcdgs.instruments.cspec.model import CSPEC, CSPECCtrlParams
from mcdgs.instruments.cspec.monitors import sample_monitor
from mcdgs.instruments.cspec.sources import wavelength_band


# --8<-- [start:instrument]
def define_instrument(
    source_masked: bool = False,
    lambda_resolution: float = LAMBDA_RESOLUTION,
    time_resolution: float = TIME_RESOLUTION,
) -> Section:
    """Return an instrument of this diagnostic: CSPEC up to its sample monitor, with one source.

    The detector panels, after the sample monitor, are left out. The sample monitor spans the band
    of the source, with time and wavelength bins finer than those of CSPEC, to show the shape of
    each sub-pulse. The masked one has a name of its own, so that each is compiled in a build
    folder of its own.

    Parameters
    ----------
    source_masked:
        True for the masked source, False for the plain one.
    lambda_resolution:
        The wavelength bin of the sample monitor, in Å.
    time_resolution:
        Its time bin, in s.
    """
    ctrl_params = CSPECCtrlParams(
        t0_offset=1.7e-3,
        lambda0=3.0,
        nu_mc=224.0,
        n=1,
        bw3_delay=0.0,
        focused=False,
        source_masked=source_masked,
    )
    name = "cspec_to_sample_monitor_masked" if source_masked else "cspec_to_sample_monitor"
    cspec = Section(CSPEC(ctrl_params), before="detector_panel_0", name=name)
    cspec.sample_monitor = sample_monitor(  # in its place, with finer bins
        lambda_limits=wavelength_band(ctrl_params.lambda0),
        lambda_resolution=lambda_resolution,
        time_resolution=time_resolution,
    )
    return cspec


# --8<-- [end:instrument]


def main(
    out: Path | None = None,
    ncount: float = 1e8,
    seed: int = 1,
    lambda_resolution: float = LAMBDA_RESOLUTION,
    time_resolution: float = TIME_RESOLUTION,
) -> list[Path]:
    """Run both sources of :func:`define_instrument`, print the table and save the files.

    The figures are ``cspec_masked_source.png`` and ``cspec_masked_source_log.png``, on a linear
    and on a log intensity axis, from :func:`.plot_sources`, and
    ``cspec_masked_source_peaks.png``, from :func:`.plot_peaks`; ``cspec_masked_source.txt`` is
    the table of :func:`.summary_table`.

    Parameters
    ----------
    out:
        Folder of the files; by default ``cspec_masked_source`` in the results folder.
    lambda_resolution:
        The wavelength bin of the sample monitor, in Å.
    time_resolution:
        Its time bin, in s.
    """
    name = "cspec_masked_source"
    plain_instrument, masked_instrument = (
        define_instrument(masked, lambda_resolution, time_resolution) for masked in (False, True)
    )
    plain = run_source(plain_instrument, f"{name}_plain", ncount, seed)
    masked = run_source(masked_instrument, f"{name}_masked", ncount, seed)

    table = summary_table(plain, masked, ncount)
    print(table, end="")
    folder = cli.output_folder(out, "cspec_masked_source", CSPEC.name)

    peaks = find_peaks(masked)
    conditions = (
        f"ncount = {int(ncount):,} each\n{plain_instrument.running_conditions('source_masked')}"
    )
    files = [
        cli.save_figure(
            plot_sources(
                (plain, masked),
                f"CSPEC flux at the sample monitor, {conditions}",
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
