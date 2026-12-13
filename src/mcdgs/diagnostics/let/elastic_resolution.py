"""The elastic resolution of LET, from vanadium: the elastic line of each sub-pulse against E.

:class:`LETElasticResolution` is :class:`.LET` with the vanadium tube of LET_vanad.instr,
:func:`.vanadium_tube`, on ``sample_pos``, and the banana detector. Its control parameters are
those of :class:`.LET`, so the choppers turn and the beam on the sample is a train of six
sub-pulses, from 46 to 0.86 meV. Vanadium scatters incoherently and elastically, so every neutron
it scatters has an energy transfer of zero: the shape of its elastic line is the energy
resolution of the instrument. It follows
:mod:`.diagnostics.cspec.elastic_resolution_incoherent_short`.

:func:`main` runs it in two parts, with :class:`.Simulation`, as
:mod:`.diagnostics.let.powder_magnon` does: from the source to ``sample_pos``, then from the beam
there through ``sample_monitor`` and the tube to the banana, into the folders of
:func:`run_names`.

The reduction is that of :mod:`.diagnostics.let.sample_runs`: the sub-pulses at
``sample_monitor``, every pixel of the banana, and the neutrons of each sub-pulse normalized by
the solid angle of their pixel and by its flux, with :func:`.normalized_events`. The Ei of the
sub-pulses span a factor of 50, and the elastic line of each is a few percent of its Ei wide, so
one energy axis for all would leave the lines of the lowest Ei a single bin. Each sub-pulse has
its own bins instead, in proportion to its Ei, those of :func:`energy_bins`: about
``STEP_FRACTION`` of its Ei, and ``HIGHEST_STEP_FRACTION`` for the highest Ei, which has few
neutrons. :func:`subpulse_spectra` sums its neutrons in them with :func:`.energy_spectra`, and
:func:`subpulse_maps` histograms them with :func:`.q_e_maps`, every map over the range of the
highest Ei, so that they can be compared.

:func:`.fit_elastic_lines` fits a Gaussian to the core of each line, as on CSPEC.
:func:`plot_lines` draws each line on its own panel, around its center, with the Gaussian over it,
:func:`plot_maps` the S(Q, E) map of each sub-pulse, and :func:`plot_resolution` the FWHM and the
flux of each sub-pulse against Ei.

:func:`main` is :func:`simulate`, which runs McStas, then :func:`analyze`, which reduces and
draws. Run it to do both::

    pixi run python -c "from mcdgs.diagnostics.let.elastic_resolution import main; main()"

Running the module only reduces the runs again, without McStas, with :func:`analyze`::

    pixi run python -m mcdgs.diagnostics.let.elastic_resolution

With ``--simulate``, it runs :func:`main` instead, McStas first.
"""

from pathlib import Path
from typing import NamedTuple

import matplotlib.pyplot as plt
import numpy as np
import scipp as sc
from matplotlib.figure import Figure

from mcdgs.core.components import Incoherent
from mcdgs.diagnostics import cli
from mcdgs.diagnostics import elastic_resolution as resolution
from mcdgs.diagnostics.let import sample_runs as runs
from mcdgs.instruments.let.model import DEFAULT_PARAMS, LET, Params
from mcdgs.instruments.let.samples import vanadium_tube
from mcdgs.mcstas import Simulation, Workspace
from mcdgs.reduction.binning import bins_title
from mcdgs.reduction.inelastic import DEFAULT_ENERGY_TRANSFER_RATIO, normalized_events
from mcdgs.reduction.mdnorm import momentum_transfer

NAME = "let_elastic_resolution"
STEP_FRACTION = 0.0025  # the bin width in E of the spectra and maps, about this fraction of Ei
# that of the sub-pulse of the highest Ei, which has few neutrons
HIGHEST_STEP_FRACTION = 0.01
LINE_HALF_WIDTH = 5.0  # each line is drawn this many times its FWHM on each side of its center
MAP_Q_STEP = 0.05  # 1/Å, the bin width in |Q| of the maps
MAP_PERCENTILE = 99.9  # the top of the color scale of each map, as in .elastic_resolution
COLUMNS = 3  # the six sub-pulses in two rows of three


# --8<-- [start:instrument]
def sample() -> Incoherent:
    """Return the vanadium tube of LET_vanad.instr, :func:`.vanadium_tube`, named ``sample``.

    It scatters in every direction and absorbs the neutrons it does not scatter, as there.
    """
    return vanadium_tube(name="sample")


class LETElasticResolution(LET):
    """LET with the vanadium tube of :func:`sample`, from the source to the banana detector.

    Parameters
    ----------
    params:
        Control parameters.
    source_masked:
        As in :class:`.LET`. True by default: the masked source of
        :func:`.sources.masked_source` spends the rays where the choppers let neutrons through.
    """

    name = "let_elastic_resolution"  # the McStas instrument name

    def __init__(self, params: Params = DEFAULT_PARAMS, source_masked: bool = True) -> None:
        super().__init__(sample=sample(), params=params, source_masked=source_masked)


def define_instrument() -> LETElasticResolution:
    """Return the instrument of this diagnostic: :class:`LETElasticResolution` at its defaults."""
    params = Params()  # the default control parameters
    return LETElasticResolution(params=params)


# --8<-- [end:instrument]


class Reduction(NamedTuple):
    """The reduction of a run of :func:`simulate`, from :func:`reduce_runs`."""

    pulses: sc.DataArray  # the sub-pulses of :func:`.sample_runs.subpulse_timing`
    spectra: list[sc.DataArray]  # of :func:`subpulse_spectra`, one per sub-pulse
    maps: list[sc.DataArray]  # of :func:`subpulse_maps`, one per sub-pulse


def run_names() -> tuple[str, str]:
    """Return the run folders: the beam at ``sample_pos``, and the part from it.

    The beam is the one the diagnostics share, :func:`.sample_runs.beam_name`.

    Examples
    --------
    >>> run_names()
    ('let_beam_3.7meV', 'let_elastic_resolution_run_from_sample')
    """
    return runs.beam_name(define_instrument().params), f"{NAME}_run_from_sample"


def simulate(seed: int = runs.SAMPLE_SEED) -> tuple[Path, Path]:
    """Run :class:`LETElasticResolution` in McStas, in two parts split at ``sample_pos``.

    The first part is the beam at ``sample_pos`` the diagnostics share, of
    :func:`.sample_runs.beam_run`, made only if it is not there yet; the second runs from that
    beam through the vanadium to the banana. Both are in the folders of :func:`run_names`; the
    second replaces the folder of an earlier run.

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


def _one_subpulse(
    events: sc.DataArray, pulses: sc.DataArray, i: int
) -> tuple[sc.DataArray, sc.DataArray]:
    """Return the neutrons of sub-pulse ``i`` alone, and that sub-pulse, as sub-pulse 0."""
    mine = events.coords["subpulse"].values == i
    selected = events[sc.array(dims=events.dims, values=mine)].copy()
    selected.coords["subpulse"] = sc.zeros_like(selected.coords["subpulse"])
    return selected, pulses["subpulse", i : i + 1].copy()


def energy_bins(
    pulses: sc.DataArray,
    step_fraction: float = STEP_FRACTION,
    highest_step_fraction: float = HIGHEST_STEP_FRACTION,
) -> list[tuple[float, float]]:
    """Return the energy bins of each sub-pulse, for both its spectrum and its map.

    They run from ``-limit`` to ``limit``, its arrival window rounded up to a whole meV, in bins
    as close to ``step_fraction`` of its Ei as divide that range evenly; for the sub-pulse of the
    highest Ei, which has few neutrons, ``highest_step_fraction`` of its Ei.

    Parameters
    ----------
    pulses:
        The sub-pulses, with their ``incident_energy``.
    step_fraction:
        The bin width, as a fraction of the Ei.
    highest_step_fraction:
        That of the sub-pulse of the highest Ei.

    Returns
    -------
    :
        The ``limit`` and the bin width of each sub-pulse, in meV.
    """
    energies = pulses.coords["incident_energy"].to(unit="meV").values
    highest = int(np.argmax(energies))
    bins = []
    for i, ei in enumerate(energies):
        limit = float(np.ceil(max(map(abs, DEFAULT_ENERGY_TRANSFER_RATIO)) * ei))
        fraction = highest_step_fraction if i == highest else step_fraction
        bins.append((limit, 2 * limit / round(2 * limit / (fraction * ei))))
    return bins


def subpulse_spectra(
    events: sc.DataArray, pulses: sc.DataArray, solid_angle: sc.Variable
) -> list[sc.DataArray]:
    """Sum the neutrons of each sub-pulse into its spectrum, with the bins of :func:`energy_bins`.

    Each is :func:`.energy_spectra` of the sub-pulse alone.

    Parameters
    ----------
    events:
        The neutrons of :func:`.normalized_events`.
    pulses:
        The sub-pulses.
    solid_angle:
        The solid angle of all the pixels, in sr.

    Returns
    -------
    :
        The spectrum of each sub-pulse, as :func:`.energy_spectra`, along a ``subpulse`` of one.
    """
    spectra = []
    for i, (_, step) in enumerate(energy_bins(pulses)):
        mine, pulse = _one_subpulse(events, pulses, i)
        spectra.append(resolution.energy_spectra(mine, pulse, solid_angle, step=step))
    return spectra


def subpulse_maps(
    events: sc.DataArray,
    pulses: sc.DataArray,
    two_theta: sc.Variable,
    solid_angle: sc.Variable,
) -> list[sc.DataArray]:
    """Return S(Q, E) of each sub-pulse with :func:`.q_e_maps`, all over the same range.

    Every map spans the range of the sub-pulse of the highest Ei, so that they can be compared:
    in E its arrival window, rounded up to a whole meV, as :func:`energy_bins`; in |Q| from 0 to
    the largest |Q| it reaches, at the largest 2θ, rounded up to a whole 1/Å. Each keeps bins of
    E close to those of its spectrum, :func:`energy_bins`, as many as divide that range evenly;
    in |Q|, bins of ``MAP_Q_STEP``.

    Parameters
    ----------
    events:
        The neutrons of :func:`.normalized_events`.
    pulses:
        The sub-pulses.
    two_theta, solid_angle:
        The scattering angle and the solid angle of each pixel.

    Returns
    -------
    :
        The map of each sub-pulse, as :func:`.q_e_maps`, along a ``subpulse`` of one.
    """
    bins = energy_bins(pulses)
    highest = float(pulses.coords["incident_energy"].to(unit="meV").max().value)
    energy_limit = max(limit for limit, _ in bins)
    largest = float(two_theta.to(unit="deg").max().value)
    transfer = min(DEFAULT_ENERGY_TRANSFER_RATIO) * highest  # the largest kf: energy gain
    q_limit = float(np.ceil(momentum_transfer(highest, transfer, largest)))
    maps = []
    for i, (_, step) in enumerate(bins):
        mine, pulse = _one_subpulse(events, pulses, i)
        maps.append(
            resolution.q_e_maps(
                mine,
                pulse,
                two_theta,
                solid_angle,
                energy_step=2 * energy_limit / round(2 * energy_limit / step),
                q_step=MAP_Q_STEP,
                energy_limit=energy_limit,
                q_limit=q_limit,
            )
        )
    return maps


def reduce_runs(from_sample: str | Path | None = None) -> Reduction:
    """Reduce the second part of a McStas run of :func:`simulate`, without running McStas.

    The second part holds both what the reduction needs: ``sample_monitor``, before the
    vanadium, and the banana. Every pixel is kept: the vanadium absorbs the direct beam.

    Parameters
    ----------
    from_sample:
        The folder of the second part. If ``None``, that of :func:`run_names` in the runs folder
        of :meth:`.Workspace.find`, where :func:`simulate` writes.

    Returns
    -------
    :
        The sub-pulses, the spectra of :func:`subpulse_spectra` and the maps of
        :func:`subpulse_maps`.
    """
    from_sample = Path(
        from_sample or Workspace.find(instrument=LET.name).run_folder(run_names()[1])
    )
    pulses = runs.subpulse_timing_of_run(from_sample, define_instrument())  # as simulate runs it
    binned = runs.read_detector(from_sample)
    pixels = runs.pixel_solid_angle(binned)
    events = normalized_events(binned, pulses, pixels)
    return Reduction(
        pulses,
        subpulse_spectra(events, pulses, pixels.sum()),
        subpulse_maps(events, pulses, resolution.two_theta(binned), pixels),
    )


def _grid(n: int, width: float, height: float, title: str) -> tuple[Figure, np.ndarray]:
    """Return a figure of ``n`` panels in rows of ``COLUMNS``, the spare ones hidden."""
    rows = -(-n // COLUMNS)
    fig, axes = plt.subplots(
        rows, COLUMNS, figsize=(width * COLUMNS, height * rows), layout="constrained", squeeze=False
    )
    fig.suptitle(title)
    for ax in axes.flat[n:]:
        ax.set_visible(False)
    return fig, axes


def plot_lines(
    spectra: list[sc.DataArray],
    lines: sc.Dataset,
    title: str,
    half_width: float = LINE_HALF_WIDTH,
) -> Figure:
    """Draw the elastic line of each sub-pulse on its own panel, with its Gaussian.

    Each panel spans ``half_width`` times the FWHM of the Gaussian on each side of its center,
    in E, on a linear scale; the bins are points with their errors, the Gaussian of
    :func:`.fit_elastic_lines` a line. The highest Ei comes first.

    Parameters
    ----------
    spectra:
        The spectra of :func:`subpulse_spectra`.
    lines:
        The fits of :func:`.fit_elastic_lines`, one per sub-pulse.
    title:
        The title of the figure.
    half_width:
        How far each panel reaches on each side of the center, in FWHM.

    Returns
    -------
    :
        The figure.
    """
    energies = lines.coords["incident_energy"].to(unit="meV").values
    order = np.argsort(-energies)
    with plt.rc_context({"font.size": resolution.FONT_SIZE}):
        fig, axes = _grid(len(spectra), 7.0, 5.5, title)
        for ax, i in zip(axes.flat, order):
            spectrum = spectra[i]["subpulse", 0]
            edges = spectrum.coords["energy_transfer"].to(unit="meV")
            transfer = sc.midpoints(edges).values
            ei = float(energies[i])
            height, center, sigma, fwhm = (
                float(lines[name].values[i]) for name in ("height", "center", "sigma", "fwhm")
            )
            mid = ei - center  # the center of the Gaussian in E = Ei - Ef
            lo, hi = mid - half_width * fwhm, mid + half_width * fwhm
            inside = (transfer >= lo) & (transfer <= hi)
            ax.errorbar(
                transfer[inside],
                spectrum.values[inside],
                yerr=np.sqrt(spectrum.variances[inside]),
                fmt="o",
                ms=3,
                capsize=0,
                color="C0",
                label="McStas",
            )
            dense = np.linspace(lo, hi, 2000)
            ax.plot(
                dense,
                resolution.gaussian(dense, height, mid, sigma),
                color="C3",
                label="Gaussian fit",
            )
            step = float((edges[1] - edges[0]).value)
            ax.set(
                xlim=(lo, hi),
                xlabel="E = Ei − Ef [meV]",
                ylabel=f"Intensity [{spectrum.unit}]",
                title=f"{i}: Ei = {ei:.2f} meV, FWHM = {fwhm:.3g} meV = {100 * fwhm / ei:.2f} %\n"
                f"E bins {step:.3g} meV",
            )
            ax.set_ylim(bottom=0)
            ax.grid(True, alpha=0.3)
        axes.flat[0].legend()
    return fig


def plot_maps(maps: list[sc.DataArray], title: str, percentile: float = MAP_PERCENTILE) -> Figure:
    """Draw the S(Q, E) map of each sub-pulse on its own panel, with its own color scale.

    Each map has the bins of :func:`subpulse_maps`, all over the same range, turbo from 0 to the
    ``percentile`` percentile of its bins with neutrons; a bin its sub-pulse cannot reach is white.
    The highest Ei comes first.

    Parameters
    ----------
    maps:
        The maps of :func:`subpulse_maps`.
    title:
        The title of the figure.
    percentile:
        The top of the color scale of each map, as a percentile of its bins with neutrons.

    Returns
    -------
    :
        The figure.
    """
    energies = [float(m.coords["incident_energy"].to(unit="meV").values[0]) for m in maps]
    order = np.argsort(energies)[::-1]
    cmap = plt.get_cmap("turbo").with_extremes(bad="white")
    with plt.rc_context({"font.size": resolution.FONT_SIZE}):
        fig, axes = _grid(len(maps), 7.0, 5.5, title)
        for ax, i in zip(axes.flat, order):
            data = maps[i]["subpulse", 0].transpose(["energy_transfer", "Q"])
            values = data.values
            top = float(np.nanpercentile(values[values > 0], percentile))
            q, energy = data.coords["Q"], data.coords["energy_transfer"]
            mesh = ax.pcolormesh(
                q.values, energy.values, np.ma.masked_invalid(values), cmap=cmap, vmin=0, vmax=top
            )
            fig.colorbar(mesh, ax=ax, extend="max", label="S(Q, E) [1/(sr·meV)]")
            ax.set(
                xlabel="|Q| [1/Å]",
                ylabel="E = Ei − Ef [meV]",
                title=f"{i}: Ei = {energies[i]:.2f} meV\n{bins_title({'|Q|': q, 'E': energy})}",
            )
    return fig


def plot_resolution(lines: sc.Dataset, pulses: sc.DataArray, title: str) -> Figure:
    """Draw the FWHM of the elastic line and the flux of each sub-pulse against Ei.

    Three panels, as :func:`.cspec.elastic_resolution_incoherent_short.plot_resolution`: the
    FWHM of the Gaussian, the FWHM as a fraction of Ei, and the flux at ``sample_monitor``. The
    Ei span a factor of 50, so the Ei axis is logarithmic, as is that of the FWHM.

    Parameters
    ----------
    lines:
        The fits of :func:`.fit_elastic_lines`.
    pulses:
        The sub-pulses of :func:`.sample_runs.subpulse_timing`, with their flux.
    title:
        The title of the figure.

    Returns
    -------
    :
        The figure.
    """
    ei = lines.coords["incident_energy"].to(unit="meV").values
    fwhm = lines["fwhm"]
    error = np.sqrt(fwhm.variances)
    style = {"color": "C0", "fmt": "o", "ms": 7, "capsize": 3}
    with plt.rc_context({"font.size": resolution.FONT_SIZE}):
        fig, axes = plt.subplots(1, 3, figsize=(21, 6), sharex=True, layout="constrained")
        fig.suptitle(title)
        absolute, relative, flux_panel = axes
        absolute.errorbar(ei, fwhm.values, yerr=error, **style)
        relative.errorbar(ei, 100 * fwhm.values / ei, yerr=100 * error / ei, **style)
        flux_panel.plot(
            pulses.coords["incident_energy"].to(unit="meV").values,
            pulses.to(unit="1/s").values / 1e6,
            linestyle="none",
            marker="o",
            ms=7,
            color="C0",
        )
        absolute.set(ylabel="FWHM [meV]", title="The width of the elastic line", yscale="log")
        relative.set(ylabel="FWHM / Ei [%]", title="As a fraction of Ei")
        relative.set_ylim(bottom=0)
        flux_panel.set(
            ylabel="Neutrons through the whole monitor [$10^6$ n/s]",
            title=f"The flux at {runs.MONITOR}",
        )
        flux_panel.set_ylim(bottom=0)
        for ax in axes:
            ax.set(xlabel="Ei [meV]", xscale="log")
            ax.grid(True, which="both", alpha=0.3)
    return fig


def analyze(out: Path | None = None, from_sample: str | Path | None = None) -> list[Path]:
    """Reduce the run, and save the lines, their fits, the S(Q, E) maps and the resolution.

    It runs no McStas, so it can run again on the same run; :func:`main` runs it first. The
    files are ``let_elastic_resolution.png``, from :func:`plot_lines`,
    ``let_elastic_resolution_lines.txt``, the table of :func:`.lines_table`,
    ``let_elastic_resolution_sqe.png``, from :func:`plot_maps`, and
    ``let_elastic_resolution_resolution.png``, from :func:`plot_resolution`.

    Parameters
    ----------
    out:
        Folder of the files. If ``None``, ``let_elastic_resolution`` in the results folder of
        :meth:`.Workspace.find`.
    from_sample:
        The folder of the second part, as :func:`reduce_runs`.

    Returns
    -------
    :
        The paths of the files.
    """
    folder = cli.output_folder(out, NAME, LET.name)
    pulses, spectra, maps = reduce_runs(from_sample)
    conditions = define_instrument().running_conditions()
    lines = sc.concat([resolution.fit_elastic_lines(s) for s in spectra], "subpulse")
    table = resolution.lines_table(lines)
    print(table, end="")
    files = [cli.save_text(table, folder / f"{NAME}_lines.txt")]
    figures = {
        f"{NAME}.png": plot_lines(
            spectra,
            lines,
            f"LET, vanadium: the elastic line of each of the {pulses.sizes['subpulse']} "
            f"sub-pulses\n{conditions}",
        ),
        f"{NAME}_sqe.png": plot_maps(
            maps, f"LET, vanadium: S(Q, E) of each sub-pulse\n{conditions}"
        ),
        f"{NAME}_resolution.png": plot_resolution(
            lines,
            pulses,
            f"LET, vanadium: the resolution and the flux of each sub-pulse\n{conditions}",
        ),
    }
    for file_name, fig in figures.items():
        files.append(cli.save_figure(fig, folder / file_name))
        plt.close(fig)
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
    _, from_sample = simulate(seed=seed)
    return analyze(out, from_sample)


if __name__ == "__main__":
    args = cli.parse_args(__doc__)
    if args.simulate:
        main(out=args.out)  # McStas, then the reduction
    else:
        analyze(out=args.out)  # the reduction of the runs already there, without McStas
