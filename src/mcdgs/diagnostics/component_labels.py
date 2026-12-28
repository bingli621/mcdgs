"""Write the names of the components in a drawing of an instrument, where there is room.

:func:`draw_components` draws the instrument with McStasScript, and
:func:`label_components` places a name above or below each with textalloc: over nothing that
is drawn. The names are placed from the last component to the first.
A thin arrow leads from the name to the center of the component, both in its color.
"""

from collections.abc import Collection, Sequence
from dataclasses import dataclass
from typing import Any
from unittest.mock import patch

import matplotlib.pyplot as plt
import numpy as np
import textalloc
from matplotlib.axes import Axes
from mcstasscript.geometry_viewer.renderer.matplotlib import LineDescriptor, MatplotlibRenderer
from mcstasscript.interface.instr import McStas_instr

FONT_SIZE = 10  # points
CELL = 6  # pixels, the grid on which the drawing is avoided
SAME_PLACE = 20  # pixels between the centers of two components that share a label


@dataclass(frozen=True)
class DrawnComponent:
    """What the drawing shows of one component.

    Parameters
    ----------
    position:
        Its position in the instrument, in m.
    center:
        Its center in the axes of the view, in m, where its arrow leads (:func:`_center`).
    segments:
        Its lines in the axes of the view, in m, of shape (lines, 2 ends, 2 axes).
    """

    name: str
    color: str
    position: tuple[float, ...]
    center: np.ndarray
    segments: np.ndarray


def draw_components(mcstas_instr: McStas_instr, **view: Any) -> list[DrawnComponent]:
    """Draw the instrument with ``show_instrument``, and return what it draws.

    Parameters
    ----------
    **view:
        The view, as ``show_instrument`` takes it, in its ``matplotlib_2d`` backend.

    Returns
    -------
    :
        The components in beam order, without those that draw nothing.
    """
    drawn: list[DrawnComponent] = []
    render = MatplotlibRenderer.render_component

    def record(renderer: MatplotlibRenderer, component: Any, component_index: int = 0) -> list[Any]:
        color = renderer.current_color
        children = render(renderer, component, component_index)
        if children:
            segments = np.concatenate([_segments(child) for child in children])
            color = next((c.color for c in children if isinstance(c, LineDescriptor)), color)
            position = tuple(np.round(component.global_position, 6))
            origin = renderer._remap_to_display(np.array([component.global_position]))[0, :2]
            center = _center(component.comp.component_name, origin, segments)
            drawn.append(DrawnComponent(component.comp.name, color, position, center, segments))
        return children

    # show_instrument returns nothing, and shows the figure before it can be changed
    with patch.object(plt, "show"), patch.object(MatplotlibRenderer, "render_component", record):
        mcstas_instr.show_instrument(backend="matplotlib_2d", **view)
    return drawn


def label_components(
    ax: Axes, drawn: Sequence[DrawnComponent], names: Collection[str] | None = None
) -> list[str]:
    """Write the names of the components in the axes, each with an arrow to its component.

    Components at the same position share a label if their arrows lead to the same place too,
    unlike a sample and the detector around it. The limits, the size and the aspect of the axes
    must be final, as the room is measured in pixels.

    Parameters
    ----------
    drawn:
        The components, from :func:`draw_components`.
    names:
        Those to label, if they are in view; None for all.

    Returns
    -------
    :
        The names in view for which there is no room.
    """
    ax.figure.canvas.draw()  # applies the aspect
    groups: list[list[DrawnComponent]] = []
    anchors: list[np.ndarray] = []  # where the arrow of each group leads, in pixels
    for component in reversed(drawn):  # leaves the most arrows vertical
        anchor = _anchor(ax, component)
        if anchor is None or (names is not None and component.name not in names):
            continue
        for group, other in zip(groups, anchors, strict=True):
            if (
                component.position == group[0].position
                and np.linalg.norm(anchor - other) < SAME_PLACE
            ):
                group.append(component)
                break
        else:
            groups.append([component])
            anchors.append(anchor)

    # first with no arrow over a name or another arrow, then the rest wherever there is room
    for strict in (True, False):
        placed = _place(ax, groups, anchors, strict=strict) if groups else []
        groups = [group for group, done in zip(groups, placed, strict=True) if not done]
        anchors = [anchor for anchor, done in zip(anchors, placed, strict=True) if not done]
    return [component.name for group in groups for component in group]


def _place(
    ax: Axes,
    groups: Sequence[Sequence[DrawnComponent]],
    anchors: Sequence[np.ndarray],
    *,
    strict: bool,
) -> list[bool]:
    """Write the names of each group and its arrow, and return whether there was room for them.

    Parameters
    ----------
    strict:
        True allows no arrow over a name or another arrow.
    """
    to_data = ax.transData.inverted()
    x, y = to_data.transform(anchors).T
    x_drawn, y_drawn = to_data.transform(_drawn_cells(ax)).T
    allocated: Any = textalloc.allocate(  # its texts and lines are typed as objects
        ax,
        x,
        y,
        ["\n".join(component.name for component in group) for group in groups],
        x_scatter=x_drawn,
        y_scatter=y_drawn,
        textsize=FONT_SIZE,
        va="bottom",  # in the room found for it; the default, "baseline", is below that
        direction=["north", "south"],  # above or below, for vertical arrows
        # distances as fractions of the axes
        margin=0.004,
        min_distance=0.025,
        max_distance=0.35,
        nbr_candidates=3000,
        draw_all=False,  # no name without room
        avoid_label_lines_overlap=strict,
        avoid_crossing_label_lines=strict,
    )
    _, arrows, texts, lines = allocated
    for line in filter(None, lines):
        line.remove()  # for an arrow
    for group, text, arrow in zip(groups, texts, arrows, strict=True):
        if text is None:
            continue
        # each name of a shared label in the color of its component
        extent = text.get_window_extent().transformed(ax.transAxes.inverted())
        text.remove()
        for row, component in enumerate(group):
            ax.text(
                (extent.x0 + extent.x1) / 2,
                extent.y1 - extent.height * (row + 0.5) / len(group),
                component.name,
                transform=ax.transAxes,
                color=component.color,
                ha="center",
                va="center",
                fontsize=FONT_SIZE,
            )
        (x_start, x_end), (y_start, y_end), _ = arrow
        ax.annotate(
            "",
            xy=(x_end, y_end),
            xytext=(x_start, y_start),
            arrowprops={
                "arrowstyle": "-|>",
                "color": group[0].color,
                "linewidth": 0.6,
                "mutation_scale": 7,
                "shrinkA": 0,
                "shrinkB": 1,
            },
        )
    return [text is not None for text in texts]


def _drawn_cells(ax: Axes) -> np.ndarray:
    """Return the middles of the cells of the axes in which anything is drawn, in pixels."""
    canvas: Any = ax.figure.canvas  # of Agg, as every backend that shows pixels
    canvas.draw()
    picture = np.asarray(canvas.buffer_rgba())[::-1, :, :3]  # from the bottom, as the pixels
    rows, columns = np.nonzero((picture < 255).any(axis=2))
    cells = np.unique(np.stack([columns, rows], axis=1) // CELL, axis=0)
    return _inside(ax, (cells + 0.5) * CELL)


def _inside(ax: Axes, points: np.ndarray) -> np.ndarray:
    """Return those of the points, in pixels, that are inside the axes."""
    return points[((points >= ax.bbox.min) & (points <= ax.bbox.max)).all(axis=1)]


def _segments(child: Any) -> np.ndarray:
    """Return the lines of one shape that McStasScript draws, of shape (lines, 2, 2)."""
    if isinstance(child, LineDescriptor):  # its points are the two ends of each line in turn
        return np.asarray(child.points)[:, :2].reshape(-1, 2, 2)
    outlines = [path.vertices for path in child.get_paths()]
    return np.concatenate([np.stack([line[:-1], line[1:]], axis=1) for line in outlines])


def _center(kind: str, origin: np.ndarray, segments: np.ndarray) -> np.ndarray:
    """Return the center of a component of this McStas kind, in the axes of the view.

    That of an arm is its origin, and that of a chopper the hub of its disk, where most of its
    lines meet: a wide slit shifts the middle of its outline. That of any other is its middle.
    """
    if kind == "Arm":
        return origin
    ends = segments.reshape(-1, 2)
    if "chopper" in kind.lower():
        places, counts = np.unique(ends.round(5), axis=0, return_counts=True)
        return places[counts.argmax()]
    return (ends.min(axis=0) + ends.max(axis=0)) / 2


def _anchor(ax: Axes, component: DrawnComponent) -> np.ndarray | None:
    """Return the visible point of a component nearest to its center, in pixels, if any.

    The center itself may be out of view, or where nothing is drawn, as for a curved detector.
    """
    ends = ax.transData.transform(component.segments.reshape(-1, 2)).reshape(-1, 2, 2)
    counts = (np.linalg.norm(ends[:, 1] - ends[:, 0], axis=1) / 2).astype(int) + 2
    points = np.concatenate([np.linspace(a, b, n) for (a, b), n in zip(ends, counts, strict=True)])
    points = _inside(ax, points)
    if not len(points):
        return None
    center = ax.transData.transform(component.center)
    return points[np.linalg.norm(points - center, axis=1).argmin()]
