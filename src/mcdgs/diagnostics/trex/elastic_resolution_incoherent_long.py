"""The elastic resolution of T-Rex at a long wavelength, from vanadium: ``lambda0`` of 3 Å.

:mod:`.diagnostics.trex.elastic_resolution_incoherent_short` at ``LAMBDA0`` instead of its 1 Å:
the same instrument, :class:`.TRexElasticResolution` with the vanadium cylinder, the beamstop and
the banana detector, the same modes of ``MODES``, the same two runs split at ``sample_pos`` in each
mode, and the same reduction, fits, analytic model and figures, into the folders and files of
``NAME``. Two parameters change: ``lambda0``, to which the choppers are phased and whose band the
source simulates, and ``bender_in``, so the beam goes through the bender and the cold guide 4b
instead of the thermal guide 4a. The sub-pulses have about a ninth of the Ei of those at 1 Å, and
their elastic lines are down to about 0.1 meV wide in RR, a couple of the 0.05 meV bins at 1 Å, so
the spectra and the S(Q, E) maps are binned in E by ``ENERGY_STEP``, a tenth of those.

:func:`main` is :func:`simulate`, which runs McStas, then :func:`analyze`, which reduces and
draws. Run it to do both::

    pixi run python -c "from mcdgs.diagnostics.trex.elastic_resolution_incoherent_long import main; main()"

Running the module only reduces the runs again, without McStas, with :func:`analyze`::

    pixi run python -m mcdgs.diagnostics.trex.elastic_resolution_incoherent_long

With ``--simulate``, it runs :func:`main` instead, McStas first.
"""

from pathlib import Path

import scipp as sc

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.elastic_resolution import (
    energy_spectra,
    fit_elastic_lines,
    lines_table,
    plot_q_e_maps,
    plot_spectra,
    q_e_maps,
    scattered_pixels,
    two_theta,
)
from mcdgs.diagnostics.sample_beams import run_folders
from mcdgs.diagnostics.trex import elastic_resolution_model as model
from mcdgs.diagnostics.trex import sample_runs as runs
from mcdgs.diagnostics.trex.elastic_resolution_incoherent_short import (
    MIN_TWO_THETA,
    MODEL_POINTS,
    MODES,
    Reduction,
    TRexElasticResolution,
    calculations,
    calculations_table,
    lechner_table,
    model_geometry,
    model_resolutions,
    model_table,
    model_terms,
    plot_calculations,
    plot_model_terms,
    plot_resolutions,
    resolution_table,
    terms_table,
)
from mcdgs.instruments.trex.choppers import Mode
from mcdgs.instruments.trex.model import Params, TRex
from mcdgs.mcstas import Simulation
from mcdgs.reduction.inelastic import normalized_events

NAME = "trex_elastic_resolution_incoherent_long"
LAMBDA0 = 3.0  # Å, the central wavelength
BENDER_IN = True  # the bender and the cold guide 4b, not the thermal guide 4a
ENERGY_STEP = 0.005  # meV, the bin width in E of the spectra and maps: the lines are ~0.1 meV


# --8<-- [start:instrument]
def define_instrument(mode: Mode = "FF") -> TRexElasticResolution:
    """Return the instrument: :class:`.TRexElasticResolution` at ``LAMBDA0``, with the bender in.

    Parameters
    ----------
    mode:
        The slits of the pulse-shaping and monochromatic choppers: ``"FF"``, the default, for
        high flux, ``"RR"`` for high resolution, or ``"RF"`` or ``"FR"`` between.

    Examples
    --------
    >>> define_instrument().params.lambda0
    3.0
    >>> define_instrument().params.bender_in
    True
    """
    # the defaults otherwise, in the mode
    params = Params(mode=mode, lambda0=LAMBDA0, bender_in=BENDER_IN, source_masked=True)
    return TRexElasticResolution(params=params)


# --8<-- [end:instrument]


def run_names(mode: Mode) -> tuple[str, str]:
    """Return the run folders of a mode: the beam at ``sample_pos``, and the part from it.

    The beam is the one the diagnostics share, :func:`.sample_runs.beam_name`.

    Examples
    --------
    >>> run_names("RR")
    ('trex_beam_3A_rr_bender_in', 'trex_elastic_resolution_incoherent_long_rr_run_from_sample')
    """
    return runs.beam_name(define_instrument(mode).params), f"{NAME}_{mode.lower()}_run_from_sample"


def model_geometries(modes: tuple[Mode, ...] = MODES) -> dict[Mode, model.ResolutionGeometry]:
    """Return the geometry of :func:`.model_geometry` of :func:`define_instrument` in each mode.

    Parameters
    ----------
    modes:
        The modes.

    Returns
    -------
    :
        The geometries, by mode.
    """
    return {mode: model_geometry(define_instrument(mode)) for mode in modes}


def simulate(
    seed: int = runs.SAMPLE_SEED, modes: tuple[Mode, ...] = MODES
) -> dict[Mode, tuple[Path, Path]]:
    """Run the instrument of :func:`define_instrument` in McStas in each mode, in two parts.

    As :func:`.elastic_resolution_incoherent_short.simulate`, into the folders of
    :func:`run_names`.

    Parameters
    ----------
    seed:
        Seed of the random numbers of the second part, in every mode. The beam has its own,
        :data:`.sample_runs.BEAM_SEED`.
    modes:
        The modes to run.

    Returns
    -------
    :
        The folders of the first and the second part, by mode.
    """
    folders = {}
    for mode in modes:
        instrument = define_instrument(mode)
        beam = runs.beam_run(instrument.params)  # made only if it is not there yet
        # sample_pos -> detector, from the beam file, in the frame of sample_pos: the beam frame
        from_sample = Simulation(instrument).run_from_arm(
            instrument.sample_pos, folder_name=run_names(mode)[1], beam_run=beam.name, seed=seed
        )
        folders[mode] = (beam.folder, from_sample.folder)
    return folders


def reduce_runs(
    mode: Mode = "FF", to_sample: str | Path | None = None, from_sample: str | Path | None = None
) -> Reduction:
    """Reduce the two parts of a McStas run of :func:`simulate`, without running McStas.

    As :func:`.elastic_resolution_incoherent_short.reduce_runs`, binned in E by ``ENERGY_STEP``.

    Parameters
    ----------
    mode:
        The mode of the run.
    to_sample, from_sample:
        The folders of the first and the second part. If ``None``, those of :func:`run_names`
        in the runs folder of :meth:`.Workspace.find`, where :func:`simulate` writes.

    Returns
    -------
    :
        The sub-pulses of :func:`.sample_runs.subpulse_timing`, the spectra of
        :func:`.energy_spectra` and the maps of :func:`.q_e_maps`, from the pixels of
        :func:`.scattered_pixels`.
    """
    instrument = define_instrument(mode)
    to_sample, from_sample = run_folders(
        instrument,
        runs.beam_instrument(instrument.params),
        run_names(mode)[1],
        to_sample,
        from_sample,
    )
    # as simulate runs it
    pulses = runs.subpulse_timing_of_run(to_sample, instrument)
    binned = scattered_pixels(runs.read_detector(from_sample), MIN_TWO_THETA)
    pixels = runs.pixel_solid_angle(binned)
    events = normalized_events(binned, pulses, pixels)
    return Reduction(
        pulses,
        energy_spectra(events, pulses, pixels.sum(), step=ENERGY_STEP),
        q_e_maps(events, pulses, two_theta(binned), pixels, energy_step=ENERGY_STEP),
    )


def analyze(out: Path | None = None, modes: tuple[Mode, ...] = MODES) -> list[Path]:
    """Reduce the runs of every mode, save their spectra and fits, and compare the modes.

    As :func:`.elastic_resolution_incoherent_short.analyze`, with the same files, ``NAME``
    ``trex_elastic_resolution_incoherent_long``. It runs no McStas, so it can run again on the
    same runs; :func:`main` runs them first.

    Parameters
    ----------
    out:
        Folder of the files. If ``None``, ``trex_elastic_resolution_incoherent_long`` in the
        results folder of :meth:`.Workspace.find`.
    modes:
        The modes to reduce, whose runs :func:`simulate` made.

    Returns
    -------
    :
        The paths of the files.
    """
    folder = cli.output_folder(out, NAME, TRex.name)
    geometries = model_geometries(modes)
    files = []
    lines: dict[Mode, sc.Dataset] = {}
    fluxes: dict[Mode, sc.DataArray] = {}
    for mode in modes:
        pulses, spectra, maps = reduce_runs(mode)
        fluxes[mode] = pulses
        conditions = define_instrument(mode).running_conditions()
        stem = f"{NAME}_{mode.lower()}"
        lines[mode] = fit_elastic_lines(spectra)
        table = lines_table(lines[mode])
        print(f"{mode}:\n{table}", end="")
        files.append(cli.save_text(table, folder / f"{stem}_lines.txt"))
        fig = plot_spectra(
            spectra,
            lines[mode],
            f"T-Rex, vanadium: the energy transfer of {pulses.sizes['subpulse']} sub-pulses\n"
            f"{conditions}",
        )
        files.append(cli.save_figure(fig, folder / f"{stem}.png"))
        fig = plot_q_e_maps(maps, f"T-Rex, vanadium: S(Q, E) of each sub-pulse\n{conditions}")
        files.append(cli.save_figure(fig, folder / f"{stem}_sqe.png"))
    if len(lines) > 1:
        table = resolution_table(lines, fluxes)
        print(table, end="")
        files.append(cli.save_text(table, folder / f"{NAME}_modes.txt"))
        conditions = define_instrument().running_conditions().replace(f" · {modes[0]}", "")
        fig = plot_resolutions(
            lines,
            fluxes,
            f"T-Rex, vanadium: the elastic resolution in {', '.join(lines)}\n{conditions}",
            model_resolutions(lines, geometries),
        )
        files.append(cli.save_figure(fig, folder / f"{NAME}_modes.png"))
        table = model_table(lines, model_resolutions(lines, geometries, points=None))
        print(table, end="")
        files.append(cli.save_text(table, folder / f"{NAME}_model.txt"))
        at_subpulses = calculations(lines, geometries, points=None)
        fig = plot_calculations(
            lines,
            calculations(lines, geometries, MODEL_POINTS),
            at_subpulses,
            f"T-Rex, vanadium: the elastic resolution of Lechner (2000), of the model and of "
            f"McStas\n{conditions}",
        )
        files.append(cli.save_figure(fig, folder / f"{NAME}_calculations.png"))
        table = calculations_table(lines, at_subpulses)
        print(table, end="")
        files.append(cli.save_text(table, folder / f"{NAME}_calculations.txt"))
        table = lechner_table(fluxes, geometries)
        print(table, end="")
        files.append(cli.save_text(table, folder / f"{NAME}_lechner.txt"))
    ei, terms = model_terms(geometries)
    table = terms_table(ei, terms)
    print(table, end="")
    files.append(cli.save_text(table, folder / f"{NAME}_terms.txt"))
    _, terms = model_terms(geometries, "literature")
    table = terms_table(ei, terms)
    print(table, end="")
    files.append(cli.save_text(table, folder / f"{NAME}_literature_terms.txt"))
    conditions = define_instrument().running_conditions().replace(f" · {modes[0]}", "")
    fig = plot_model_terms(
        ei,
        geometries,
        f"T-Rex, the analytic elastic resolution at Ei = {ei:.2f} meV, that of λ0\n{conditions}",
    )
    files.append(cli.save_figure(fig, folder / f"{NAME}_terms.png"))
    return files


def main(out: Path | None = None, seed: int = runs.SAMPLE_SEED) -> list[Path]:
    """Run McStas in every mode with :func:`simulate`, then reduce and draw with :func:`analyze`.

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
