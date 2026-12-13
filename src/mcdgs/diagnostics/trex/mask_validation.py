"""Test whether the mask of T-Rex's source keeps every neutron the choppers pass, in the guides.

``Polygon_ESS_butterfly`` takes each disk to be reached over a flight path from its ``path``,
along the guide axis, to ``path`` plus the depth of the moderator plus ``path_spread_fraction``
of ``path``: 1e-4 for T-Rex (``PATH_SPREAD_FRACTION``). A neutron bouncing along the guides
flies further than the axis, about θ²/2 per meter at an angle θ to it. One that flies further
than the mask allows passes the disks but is never emitted by the masked source, so the mask can
only lose intensity, never add it.

The test, at ``LAMBDA0`` = 2 Å, runs T-Rex to its sample monitor twice, with the same seed:

- with the default mask, ``PATH_SPREAD_FRACTION``, for the intensity at the sample;
- with a mask ``WIDE_SPREAD`` wide, which contains it and is as unbiased inside it. Each neutron
  carries its emission time, inverse speed and emission depth, user variables the source sets in
  its ``extend``, and a list monitor right after mc2 records every neutron that passes it.

Then:

- :func:`inside` tells which of the neutrons at mc2 the default mask holds, from its region, as
  :func:`.mask_a_source.transmit_train` computes it. Those outside it are what the default mask
  loses: :func:`loss_table` gives their share of the weight, per sub-pulse and in all, and
  :func:`plot_neutrons` draws them over the region.
- :func:`excess_path` gives each neutron's flight path to mc2 beyond the path the mask takes,
  as a fraction of ``path``: :func:`plot_excess_path` draws it against the wavelength, with
  ``PATH_SPREAD_FRACTION`` and ``WIDE_SPREAD``. It must stay well below ``WIDE_SPREAD``, or the
  wide mask is not wide enough.
- :func:`totals_table` compares the intensity of both masks at the sample.

:func:`main` runs both and saves the figures and the tables. Run the module to do it::

    pixi run python -m mcdgs.diagnostics.trex.mask_validation --out <folder>
"""

from collections.abc import Sequence
from dataclasses import dataclass, replace
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure
from matplotlib.path import Path as MplPath
from numpy.typing import NDArray

from mcdgs.core.components import Monitor_nD, Polygon_ESS_butterfly
from mcdgs.core.components.masked_source import ChopperTrainParameters
from mcdgs.diagnostics import cli
from mcdgs.diagnostics.masked_source import SourceRun, run_source
from mcdgs.diagnostics.trex.mask_a_source import (
    H_OVER_M_N,
    LAMBDA0,
    Polygon,
    _draw,
    _frame,
    numeric_train,
    read_emission_depth,
    read_region,
    sampled_rectangle,
    transmit_train,
)
from mcdgs.diagnostics.trex.masked_source import TRexToSampleMonitor
from mcdgs.instruments.trex.model import Params, TRex
from mcdgs.instruments.trex.sources import PATH_SPREAD_FRACTION

WIDE_SPREAD = 1e-3  # the path spread of the wide mask, ten times PATH_SPREAD_FRACTION
MC2_MONITOR = "mc2_monitor"  # the list monitor right after mc2
NCOUNT = 1e8  # rays of each run of main
# the user variables every neutron carries from the source: (C type, name, what it is)
USER_VARS = (
    ("double", "t_emit", "emission time, s"),
    ("double", "inv_v_emit", "inverse speed at emission, s/m"),
    ("double", "z_emit", "emission point along the beam, from the source's origin, m"),
)
# the source sets them once it has drawn the ray, after Polygon_ESS_butterfly's own TRACE
SOURCE_EXTEND = "t_emit = t; inv_v_emit = 1.0 / sqrt(vx * vx + vy * vy + vz * vz); z_emit = z;"


# --8<-- [start:instrument]
class TRexMaskValidation(TRexToSampleMonitor):
    """T-Rex to its sample monitor, masked, with a list monitor right after mc2.

    The masked source sets the user variables :data:`USER_VARS` of every neutron it emits, and
    ``mc2_monitor``, on the plane of mc2, lists every neutron that passes it: its weight, its time
    and wavelength there, and the user variables.

    Parameters
    ----------
    params:
        Control parameters. If ``None``, the defaults with ``lambda0`` = ``LAMBDA0``.
    path_spread_fraction:
        The path spread of the mask, as ``Polygon_ESS_butterfly`` takes it.
    """

    name = "trex_mask_validation"  # the McStas instrument name
    user_vars = tuple((c_type, name) for c_type, name, _ in USER_VARS)

    def __init__(
        self, params: Params | None = None, path_spread_fraction: float = WIDE_SPREAD
    ) -> None:
        params = Params(lambda0=LAMBDA0) if params is None else params
        super().__init__(params=params, source_masked=True)
        if not isinstance(self.source, Polygon_ESS_butterfly):
            raise TypeError(f"{self.name}: the source is not masked")
        self.source = replace(
            self.source, path_spread_fraction=path_spread_fraction, extend=SOURCE_EXTEND
        )
        # the monitor goes right after mc2: take the components after it out, and put them back
        names = list(self.components)
        after = {name: self.components[name] for name in names[names.index("mc2") + 1 :]}
        for name in after:
            delattr(self, name)
        self.mc2_monitor = Monitor_nD(
            xwidth=0.3,  # wider and higher than the beam: it records every neutron
            yheight=0.3,
            restore_neutron=1,
            options="list all t lambda user1 user2 user3",
            filename=MC2_MONITOR,
            user1="t_emit",
            user2="inv_v_emit",
            user3="z_emit",
            username1="t_emit",
            username2="inv_v_emit",
            username3="z_emit",
            at=[0, 0, 0],  # on the plane of the disk: its flight path is that of mc2
            relative="mc2",
        )
        self.add_components(after)


def define_instrument(path_spread_fraction: float = WIDE_SPREAD) -> TRexMaskValidation:
    """Return an instrument of this diagnostic: :class:`TRexMaskValidation`.

    Each mask has a name of its own, so that each is compiled in a build folder of its own.

    Parameters
    ----------
    path_spread_fraction:
        The path spread of the mask.

    Returns
    -------
    :
        The instrument, at the defaults with ``lambda0`` = ``LAMBDA0``.
    """
    params = Params(lambda0=LAMBDA0)
    instrument = TRexMaskValidation(params, path_spread_fraction)
    if path_spread_fraction != WIDE_SPREAD:
        instrument.name = "trex_mask_validation_default"
    return instrument


# --8<-- [end:instrument]


@dataclass(frozen=True)
class Neutrons:
    """The neutrons that pass mc2, as ``mc2_monitor`` lists them.

    Parameters
    ----------
    p:
        Weight, in n/s.
    t:
        Time at mc2, in s.
    wavelength:
        Wavelength at mc2, in Å.
    t_emit, inv_v_emit, z_emit:
        The user variables :data:`USER_VARS`: emission time in s, inverse speed at emission in
        s/m, emission point along the beam in m.
    """

    p: NDArray
    t: NDArray
    wavelength: NDArray
    t_emit: NDArray
    inv_v_emit: NDArray
    z_emit: NDArray

    def __len__(self) -> int:
        return len(self.p)


def read_neutrons(folder: Path) -> Neutrons:
    """Read the neutrons ``mc2_monitor`` lists, from the NeXus file of a run.

    McStas writes an event list of a ``Monitor_nD`` as a table, a row per neutron, with the
    columns of its ``options`` after the weight: ``p t lambda user1 user2 user3``.

    Parameters
    ----------
    folder:
        The run folder, with ``mccode.h5``.

    Returns
    -------
    :
        The neutrons.

    Raises
    ------
    ValueError
        If the file has no list of ``mc2_monitor``, or not of six columns.
    """
    with h5py.File(folder / "mccode.h5") as file:
        found: list[str] = []
        file.visititems(
            lambda name, item: (
                found.append(name)
                if isinstance(item, h5py.Dataset)
                and MC2_MONITOR in name
                and name.endswith("events")
                else None
            )
        )
        if not found:
            raise ValueError(f"{folder}: no list of {MC2_MONITOR}")
        table = np.asarray(file[found[0]])
    if table.ndim != 2 or 6 not in table.shape:
        raise ValueError(f"{folder}: the list of {MC2_MONITOR} is {table.shape}, not 6 columns")
    if table.shape[1] != 6:
        table = table.T
    return Neutrons(*(np.ascontiguousarray(column) for column in table.T))


def inside(neutrons: Neutrons, region: Sequence[Polygon]) -> NDArray:
    """Tell which neutrons were emitted inside a region, by emission inverse speed and time.

    Parameters
    ----------
    neutrons:
        The neutrons.
    region:
        Convex polygons of (inverse velocity, emission time), as :func:`.transmit_train` gives
        them.

    Returns
    -------
    :
        True for each neutron inside a polygon.
    """
    points = np.column_stack((neutrons.inv_v_emit, neutrons.t_emit))
    held = np.zeros(len(neutrons), dtype=bool)
    for polygon in region:
        held |= MplPath(polygon).contains_points(points)
    return held


def excess_path(neutrons: Neutrons, mc2_path: float) -> NDArray:
    """Return each neutron's flight path to mc2 beyond the shortest the mask takes, over ``path``.

    The flight path is the time of flight times the speed at emission; the mask takes the path
    to mc2 from its point of emission to be ``mc2_path - z_emit`` at the least, and allows up to
    ``path_spread_fraction`` of ``mc2_path`` more.

    Parameters
    ----------
    neutrons:
        The neutrons at mc2.
    mc2_path:
        The ``path`` of mc2, in m.

    Returns
    -------
    :
        ``((t - t_emit) / inv_v_emit - (mc2_path - z_emit)) / mc2_path``, per neutron.
    """
    flown = (neutrons.t - neutrons.t_emit) / neutrons.inv_v_emit
    return (flown - (mc2_path - neutrons.z_emit)) / mc2_path


def default_region(
    run_folder: Path, train: Sequence[ChopperTrainParameters], spread: float
) -> list[Polygon]:
    """Return the region of the default mask, computed for the sampled rectangle of a run.

    Parameters
    ----------
    run_folder:
        A run of the masked source, with its ``source.json`` and ``mcrun.log``.
    train:
        The chopper train, with numbers for ``speed`` and ``delay``.
    spread:
        The path spread of the default mask.

    Returns
    -------
    :
        Its polygons.
    """
    written = read_region(run_folder)
    lo, hi = written["sampled"]["inverse_velocity"], written["sampled"]["time"]
    rectangle = sampled_rectangle((lo[0], lo[1]), hi[1])
    return transmit_train(rectangle, train, read_emission_depth(run_folder), spread)[-1]


def _sub_pulses(neutrons: Neutrons, wide: Sequence[Polygon]) -> NDArray:
    """Return the polygon of the wide region each neutron was emitted in, -1 for none."""
    points = np.column_stack((neutrons.inv_v_emit, neutrons.t_emit))
    index = np.full(len(neutrons), -1)
    for i, polygon in enumerate(wide):
        index[(index < 0) & MplPath(polygon).contains_points(points)] = i
    return index


def _share(p: NDArray, lost: NDArray) -> tuple[float, float]:
    """Return the share of the weight that is lost, and its error, from the spread of weights."""
    total = p.sum()
    if total <= 0:
        return 0.0, 0.0
    share = p[lost].sum() / total
    # the error of a ratio of weighted sums, its numerator part of its denominator
    error = np.sqrt(np.sum((p * (lost - share)) ** 2)) / total
    return float(share), float(error)


def loss_table(neutrons: Neutrons, held: NDArray, wide: Sequence[Polygon]) -> str:
    """Return the share of the weight at mc2 the default mask loses, per polygon and in all.

    Parameters
    ----------
    neutrons:
        The neutrons at mc2, from the wide mask.
    held:
        Which of them the default mask holds, from :func:`inside`.
    wide:
        The region of the wide mask, whose polygons the rows are.

    Returns
    -------
    :
        A Markdown table, a row per polygon of the wide region that holds neutrons, by
        wavelength, then the total.
    """
    index = _sub_pulses(neutrons, wide)
    rows = []
    for i in sorted(set(index[index >= 0]), key=lambda i: wide[i][:, 0].mean()):
        mine = index == i
        share, error = _share(neutrons.p[mine], ~held[mine])
        polygon = wide[i]
        rows.append(
            (
                f"{polygon[:, 0].min() * H_OVER_M_N:.3f} to {polygon[:, 0].max() * H_OVER_M_N:.3f}",
                f"{polygon[:, 1].min() * 1e3:.2f} to {polygon[:, 1].max() * 1e3:.2f}",
                f"{mine.sum()}",
                f"{(~held[mine]).sum()}",
                f"{share:.2e} ± {error:.1e}",
            )
        )
    share, error = _share(neutrons.p, ~held)
    rows.append(("All", "", f"{len(neutrons)}", f"{(~held).sum()}", f"{share:.2e} ± {error:.1e}"))
    header = ["Wavelength (Å)", "Emission (ms)", "Neutrons", "Outside", "Share of the weight lost"]
    return cli.markdown_table(header, rows)


def totals_table(default: SourceRun, wide: SourceRun) -> str:
    """Return the intensity at the sample of both masks, and their ratio, as a Markdown table.

    Parameters
    ----------
    default, wide:
        The runs of the default and the wide mask.

    Returns
    -------
    :
        A row per mask, then the ratio of the default to the wide one.
    """
    rows = [
        (label, f"{spread:g}", f"{run.total:.4g} n/s", f"{run.relative_error:.2%}")
        for label, spread, run in (
            ("Default", PATH_SPREAD_FRACTION, default),
            ("Wide", WIDE_SPREAD, wide),
        )
    ]
    ratio = default.total / wide.total
    error = ratio * np.hypot(default.relative_error, wide.relative_error)
    rows.append(("Default over wide", "", f"{ratio:.4f} ± {error:.4f}", ""))
    return cli.markdown_table(["Mask", "Path spread", "At the sample", "Relative error"], rows)


def plot_neutrons(
    neutrons: Neutrons,
    held: NDArray,
    default: Sequence[Polygon],
    wide: Sequence[Polygon],
    rectangle: Polygon,
    mc2_path: float,
    title: str,
) -> Figure:
    """Draw the neutrons that pass mc2 at emission, over the default and the wide region.

    On the left, all of them on (emission time, wavelength); on the right, the polygon of the
    default region nearest ``LAMBDA0`` against the time a neutron would reach mc2 straight from
    the source's origin, emission time + ``mc2_path`` / v, where the edges of the monochromatic
    choppers stand upright. The neutrons the default region holds are gray, those outside red.

    Parameters
    ----------
    neutrons:
        The neutrons at mc2, from the wide mask.
    held:
        Which of them the default mask holds, from :func:`inside`.
    default, wide:
        The regions of both masks.
    rectangle:
        The rectangle the source draws from.
    mc2_path:
        The ``path`` of mc2, in m.
    title:
        The title of the figure.

    Returns
    -------
    :
        The figure.
    """
    fig, (whole, zoom) = plt.subplots(
        1, 2, figsize=(15, 6), layout="constrained", width_ratios=(1.3, 1)
    )
    fig.suptitle(title)
    time_ms = neutrons.t_emit * 1e3
    wavelength = neutrons.inv_v_emit * H_OVER_M_N
    _draw(whole, wide, fill=False, color="tab:blue", linewidth=0.6)
    _draw(whole, default, fill=False, color="black", linewidth=0.6)
    whole.scatter(time_ms[held], wavelength[held], s=1, color="0.6", rasterized=True)
    whole.scatter(time_ms[~held], wavelength[~held], s=6, color="tab:red", rasterized=True)
    _frame(whole, rectangle)
    whole.set_title(f"{len(neutrons)} neutrons at mc2, {(~held).sum()} outside the default mask")

    target = LAMBDA0 / H_OVER_M_N
    nearest = min(range(len(default)), key=lambda i: abs(default[i][:, 0].mean() - target))
    shear = mc2_path * 1e3  # ms per s/m

    def sheared(polygon: Polygon) -> NDArray:
        return np.column_stack(
            (polygon[:, 1] * 1e3 + shear * polygon[:, 0], polygon[:, 0] * H_OVER_M_N)
        )

    shown = sheared(default[nearest])
    (t0, l0), (t1, l1) = shown.min(axis=0), shown.max(axis=0)
    pad_t, pad_l = 1.5 * (t1 - t0), 0.4 * (l1 - l0)
    for region, color, label in ((wide, "tab:blue", "wide mask"), (default, "black", "default")):
        for i, polygon in enumerate(region):
            zoom.fill(*sheared(polygon).T, fill=False, color=color, label=label if i == 0 else None)
    x = time_ms + shear * neutrons.inv_v_emit
    zoom.scatter(x[held], wavelength[held], s=2, color="0.6", label="inside")
    zoom.scatter(x[~held], wavelength[~held], s=8, color="tab:red", label="outside")
    zoom.set(
        xlim=(t0 - pad_t, t1 + pad_t),
        ylim=(l0 - pad_l, l1 + pad_l),
        xlabel=f"Emission time + {mc2_path:.2f} m / v (ms)",
        ylabel="Wavelength (Å)",
        title="The polygon of the default mask nearest λ0",
    )
    zoom.legend(loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
    return fig


def plot_excess_path(neutrons: Neutrons, held: NDArray, mc2_path: float, title: str) -> Figure:
    """Draw each neutron's excess flight path to mc2 against its wavelength.

    Parameters
    ----------
    neutrons:
        The neutrons at mc2.
    held:
        Which of them the default mask holds.
    mc2_path:
        The ``path`` of mc2, in m.
    title:
        The title of the figure.

    Returns
    -------
    :
        The figure, with ``PATH_SPREAD_FRACTION`` and ``WIDE_SPREAD`` as lines.
    """
    excess = excess_path(neutrons, mc2_path)
    wavelength = neutrons.inv_v_emit * H_OVER_M_N
    fig, ax = plt.subplots(figsize=(10, 5.5), layout="constrained")
    fig.suptitle(title)
    ax.scatter(wavelength[held], excess[held], s=1, color="0.6", label="inside the default mask")
    ax.scatter(
        wavelength[~held], excess[~held], s=6, color="tab:red", label="outside the default mask"
    )
    for spread, style, label in (
        (PATH_SPREAD_FRACTION, "--", "default path_spread_fraction"),
        (WIDE_SPREAD, ":", "wide mask"),
    ):
        ax.axhline(spread, color="black", linestyle=style, linewidth=1, label=label)
    ax.set(
        xlabel="Wavelength (Å)",
        ylabel="Excess flight path to mc2 / path",
        yscale="symlog",
    )
    ax.set_yscale("symlog", linthresh=1e-6)
    ax.legend()
    ax.grid(True, linewidth=0.5, alpha=0.5)
    return fig


def main(out: Path | None = None, ncount: float = NCOUNT, seed: int = 1) -> list[Path]:
    """Run both masks, compare them, and save the figures and the tables.

    The figures are ``mask_validation_neutrons.png`` (:func:`plot_neutrons`) and
    ``mask_validation_excess_path.png`` (:func:`plot_excess_path`); the tables
    ``mask_validation_loss.txt`` (:func:`loss_table`) and ``mask_validation_totals.txt``
    (:func:`totals_table`).

    Parameters
    ----------
    out:
        Folder of the files. If ``None``, ``trex_mask_validation`` in the results folder of
        :meth:`.Workspace.find`.
    ncount:
        Number of McStas rays of each run.
    seed:
        Seed of the random numbers of both runs.

    Returns
    -------
    :
        The paths of the figures and the tables.
    """
    name = "mask_validation"
    default_instrument = define_instrument(PATH_SPREAD_FRACTION)
    wide_instrument = define_instrument(WIDE_SPREAD)
    default = run_source(default_instrument, f"{name}_default_{int(ncount)}", ncount, seed)
    wide = run_source(wide_instrument, f"{name}_wide_{int(ncount)}", ncount, seed)

    train = numeric_train(wide_instrument)
    mc2_path = train[-1]["path"]
    default_polygons = default_region(wide.folder, train, PATH_SPREAD_FRACTION)
    written = read_region(wide.folder)
    wide_polygons = written["polygons"]
    lo, hi = written["sampled"]["inverse_velocity"], written["sampled"]["time"]
    rectangle = sampled_rectangle((lo[0], lo[1]), hi[1])

    neutrons = read_neutrons(wide.folder)
    held = inside(neutrons, default_polygons)
    loss = loss_table(neutrons, held, wide_polygons)
    totals = totals_table(default, wide)
    excess = excess_path(neutrons, mc2_path)
    print(loss, totals, sep="\n", end="")
    print(
        f"excess path over path at mc2: median {np.median(excess):.2e}, "
        f"99.9th percentile {np.quantile(excess, 0.999):.2e}, largest {excess.max():.2e}, "
        f"against {PATH_SPREAD_FRACTION:g} and {WIDE_SPREAD:g}"
    )

    folder = cli.output_folder(out, "trex_mask_validation", TRex.name)
    conditions = f"ncount = {int(ncount):,}, {wide_instrument.running_conditions()}"
    return [
        cli.save_figure(
            plot_neutrons(
                neutrons,
                held,
                default_polygons,
                wide_polygons,
                rectangle,
                mc2_path,
                f"The neutrons that pass mc2, from the wide mask, at emission\n{conditions}",
            ),
            folder / f"{name}_neutrons.png",
        ),
        cli.save_figure(
            plot_excess_path(
                neutrons, held, mc2_path, f"The flight path to mc2 beyond the mask's\n{conditions}"
            ),
            folder / f"{name}_excess_path.png",
        ),
        cli.save_text(loss, folder / f"{name}_loss.txt"),
        cli.save_text(totals, folder / f"{name}_totals.txt"),
    ]


if __name__ == "__main__":
    main(out=cli.parse_out(__doc__))
