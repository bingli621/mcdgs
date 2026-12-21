"""The elastic resolution of CSPEC at a long wavelength, from vanadium: ``lambda0`` of 8 Å.

:mod:`.diagnostics.cspec.elastic_resolution_incoherent_short` at ``LAMBDA0`` instead of the
3 Å of :class:`.Params`: the same instrument, :class:`.CSPECElasticResolution` with the vanadium
cylinder and the detector panels, the same two runs split at ``sample_pos``, and the same
reduction, fits and figures, into the folders and files of ``NAME``. Only ``lambda0`` changes:
the choppers are phased to it, and the source simulates its band. The sub-pulses have about
a seventh of the Ei of those at 3 Å, and their elastic lines are some 0.01 meV wide, under a
tenth of those at 3 Å, so the spectra and the S(Q, E) maps are binned in E by ``ENERGY_STEP``, a
fiftieth of the 3 Å bins. The Gaussians are fitted within ``FIT_RANGE`` of E = 0 only: the
elastic neutrons of a 15th sub-pulse, too weak for :func:`.sample_runs.subpulse_timing`, fall in
the window of the last one found, near E = 0.66 meV. The S(Q, E) maps are drawn within
``MAP_RANGE`` of E = 0, where the lines are.

:func:`main` is :func:`simulate`, which runs McStas, then :func:`analyze`, which reduces and
draws. Run it to do both::

    pixi run python -c "from mcdgs.diagnostics.cspec.elastic_resolution_incoherent_long import main; main()"

Running the module only reduces the runs again, without McStas, with :func:`analyze`::

    pixi run python -m mcdgs.diagnostics.cspec.elastic_resolution_incoherent_long

With ``--simulate``, it runs :func:`main` instead, McStas first.
"""

from pathlib import Path

import scipp as sc

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.cspec import sample_runs as runs
from mcdgs.diagnostics.cspec.elastic_resolution_incoherent_short import (
    CSPECElasticResolution,
    Reduction,
    plot_resolution,
)
from mcdgs.diagnostics.elastic_resolution import (
    energy_spectra,
    fit_elastic_lines,
    lines_table,
    plot_q_e_maps,
    plot_spectra,
    q_e_maps,
    two_theta,
)
from mcdgs.instruments.cspec.model import CSPEC, Params
from mcdgs.mcstas import Simulation, Workspace
from mcdgs.reduction.inelastic import normalized_events

NAME = "cspec_elastic_resolution_incoherent_long"
LAMBDA0 = 8.0  # Å, the central wavelength
ENERGY_STEP = 0.001  # meV, the bin width in E of the spectra and maps: the lines are ~0.01 meV
FIT_RANGE = 0.5  # meV, the fits keep the bins of |E| up to this
MAP_RANGE = 1.0  # meV, the maps are drawn for |E| up to this


# --8<-- [start:instrument]
def define_instrument() -> CSPECElasticResolution:
    """Return the instrument of this diagnostic: :class:`.CSPECElasticResolution` at ``LAMBDA0``.

    Examples
    --------
    >>> define_instrument().params.lambda0
    8.0
    """
    params = Params(lambda0=LAMBDA0, source_masked=True)  # the defaults otherwise
    return CSPECElasticResolution(params=params)


# --8<-- [end:instrument]


def run_names() -> tuple[str, str]:
    """Return the run folders: the beam at ``sample_pos``, and the part from it.

    The beam is the one the diagnostics share, :func:`.sample_runs.beam_name`.

    Examples
    --------
    >>> run_names()
    ('cspec_beam_8A', 'cspec_elastic_resolution_incoherent_long_run_from_sample')
    """
    return runs.beam_name(define_instrument().params), f"{NAME}_run_from_sample"


def simulate(seed: int = runs.SAMPLE_SEED) -> tuple[Path, Path]:
    """Run the instrument of :func:`define_instrument` in McStas, in two parts at ``sample_pos``.

    As :func:`.elastic_resolution_incoherent_short.simulate`, into the folders of
    :func:`run_names`.

    Parameters
    ----------
    seed:
        Seed of the random numbers of the second part. The beam has its own,
        :data:`.sample_runs.BEAM_SEED`.

    Returns
    -------
    :
        The folders of the first and the second part.
    """
    instrument = define_instrument()
    beam = runs.beam_run(instrument.params)  # made only if it is not there yet
    # sample_pos -> detector, from the beam file, in the frame of sample_pos: the beam frame
    from_sample = Simulation(instrument).run_from_arm(
        instrument.sample_pos, folder_name=run_names()[1], beam_run=beam.name, seed=seed
    )
    return beam.folder, from_sample.folder


def reduce_runs(
    to_sample: str | Path | None = None, from_sample: str | Path | None = None
) -> Reduction:
    """Reduce the two parts of a McStas run of :func:`simulate`, without running McStas.

    As :func:`.elastic_resolution_incoherent_short.reduce_runs`, binned in E by ``ENERGY_STEP``.

    Parameters
    ----------
    to_sample, from_sample:
        The folders of the first and the second part. If ``None``, those of :func:`run_names`
        in the runs folder of :meth:`.Workspace.find`, where :func:`simulate` writes.

    Returns
    -------
    :
        The sub-pulses of :func:`.sample_runs.subpulse_timing`, the spectra of
        :func:`.energy_spectra` and the maps of :func:`.q_e_maps`.
    """
    workspace = Workspace.find(instrument=CSPEC.name)
    to_name, from_name = run_names()
    to_sample = Path(to_sample or workspace.run_folder(to_name))
    from_sample = Path(from_sample or workspace.run_folder(from_name))
    pulses = runs.subpulse_timing_of_run(to_sample, define_instrument())  # as simulate runs it
    binned = runs.read_detector(from_sample)
    pixels = runs.pixel_solid_angle(binned)
    events = normalized_events(binned, pulses, pixels)
    return Reduction(
        pulses,
        energy_spectra(events, pulses, pixels.sum(), step=ENERGY_STEP),
        q_e_maps(events, pulses, two_theta(binned), pixels, energy_step=ENERGY_STEP),
    )


def analyze(out: Path | None = None) -> list[Path]:
    """Reduce the runs, and save their spectra, their fits and their S(Q, E) maps.

    It runs no McStas, so it can run again on the same runs; :func:`main` runs them first. The
    files are ``cspec_elastic_resolution_incoherent_long.png``, from :func:`.plot_spectra`,
    ``cspec_elastic_resolution_incoherent_long_lines.txt``, the table of :func:`.lines_table`,
    ``cspec_elastic_resolution_incoherent_long_sqe.png``, from :func:`.plot_q_e_maps`, and
    ``cspec_elastic_resolution_incoherent_long_resolution.png``, from :func:`.plot_resolution`.

    Parameters
    ----------
    out:
        Folder of the files. If ``None``, ``cspec_elastic_resolution_incoherent_long`` in the
        results folder of :meth:`.Workspace.find`.

    Returns
    -------
    :
        The paths of the files.
    """
    folder = cli.output_folder(out, NAME, CSPEC.name)
    pulses, spectra, maps = reduce_runs()
    conditions = define_instrument().running_conditions()
    limit = sc.scalar(FIT_RANGE, unit="meV")
    lines = fit_elastic_lines(spectra["energy_transfer", -limit:limit])  # the line only
    table = lines_table(lines)
    print(table, end="")
    files = [cli.save_text(table, folder / f"{NAME}_lines.txt")]
    fig = plot_spectra(
        spectra,
        lines,
        f"CSPEC, vanadium: the energy transfer of {pulses.sizes['subpulse']} sub-pulses\n"
        f"{conditions}",
    )
    files.append(cli.save_figure(fig, folder / f"{NAME}.png"))
    zoom = sc.scalar(MAP_RANGE, unit="meV")
    fig = plot_q_e_maps(
        maps["energy_transfer", -zoom:zoom],
        f"CSPEC, vanadium: S(Q, E) of each sub-pulse\n{conditions}",
    )
    files.append(cli.save_figure(fig, folder / f"{NAME}_sqe.png"))
    fig = plot_resolution(
        lines,
        pulses,
        f"CSPEC, vanadium: the resolution and the flux of each sub-pulse\n{conditions}",
    )
    files.append(cli.save_figure(fig, folder / f"{NAME}_resolution.png"))
    return files


def main(out: Path | None = None, seed: int = runs.SAMPLE_SEED) -> list[Path]:
    """Run McStas with :func:`simulate`, then reduce and draw with :func:`analyze`.

    Parameters
    ----------
    out:
        Folder of the files, as :func:`analyze`.
    seed:
        As :func:`simulate`.

    Returns
    -------
    :
        The paths of the files.
    """
    simulate(seed=seed)
    return analyze(out)


if __name__ == "__main__":
    args = cli.parse_args(__doc__)
    if args.simulate:
        main(out=args.out)  # McStas, then the reduction
    else:
        analyze(out=args.out)  # the reduction of the runs already there, without McStas
