"""Diffraction from an Al2O3 powder on T-Rex: its Debye-Scherrer rings, in (Qx, Qz) and in |Q|.

:class:`TRexWithAl2O3` runs in two parts, split at ``sample_pos``, and is reduced as the crystal of
:mod:`.diagnostics.trex.diffraction`. ``slit_mc`` is closed to the size of the powder, so that the
pre-sample monitor counts the beam that reaches it; the beam is then not the one the other
diagnostics share, but one of its own, ``TO_SAMPLE``.

The powder scatters elastically only, so every neutron in the arrival window of its sub-pulse
counts. Each sub-pulse has its own ki: its Bragg neutrons lie where its circle of radius ki, through
the origin, crosses the rings of the powder, of radius 2π / d.
:func:`.powder_patterns` gives the patterns in |Q|, :func:`.detector_views` the views of the
detector, and :func:`.measurement.powder.bragg_lines` the integrated Bragg lines beside those the
structure and the beam give.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.trex.powder_diffraction [--simulate]
"""

from pathlib import Path

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.diffraction import plot_plane, print_subpulse_table
from mcdgs.diagnostics.powder_diffraction import plot_detector_views, plot_powder_patterns
from mcdgs.diagnostics.powder_intensities import plot_integrated_intensities, ratio_summary
from mcdgs.instruments.trex.detectors import detector_window
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
from mcdgs.measurement import Beam, TRexMeasurement
from mcdgs.measurement.powder import bragg_lines
from mcdgs.reduction.powder import detector_views, powder_patterns
from mcdgs.samples import al2o3

NAME = "trex_powder_diffraction"
# the run folder of the first part, the beam through the closed slit: this diagnostic alone
TO_SAMPLE = f"{NAME}_beam"
FROM_SAMPLE = f"{NAME}_run_from_sample"  # that of the second part, from the sample
SAMPLE_SPLIT = 10  # McStas SPLIT on the powder: each neutron reaching it is repeated this often
QY_HALF_WIDTH = 0.25  # 1/Å: the (Qx, Qz) plane keeps the neutrons with |Qy| below this
VIEW_HEADROOM = 5.0  # the top of the color scale of the detector views, over the highest bin


# --8<-- [start:instrument]
class TRexWithAl2O3(TRex):
    """T-Rex with an Al2O3 powder, from the source to the banana detector.

    The powder is that of :func:`.al2o3`, its Bragg cones within ``d_phi`` of the horizontal
    plane, the height of the window of :func:`.trex.detectors.detector_window`, split
    ``SAMPLE_SPLIT`` times. ``slit_mc`` is closed to the size of the powder: as wide as the
    cylinder, ``2 * radius``, and as high, ``yheight``.
    """

    name = "trex_al2o3"  # the McStas instrument name

    def __init__(self, ctrl_params: TRexCtrlParams) -> None:
        sample = al2o3(name="sample", d_phi=detector_window()["focus_ah"], split=SAMPLE_SPLIT)
        super().__init__(sample=sample, ctrl_params=ctrl_params)
        # the slit, closed to the size of the powder
        self.slit_mc.xmin, self.slit_mc.xmax = -sample.radius, sample.radius
        self.slit_mc.ymin, self.slit_mc.ymax = -sample.yheight / 2, sample.yheight / 2


def define_instrument() -> TRexWithAl2O3:
    """Return the instrument of this diagnostic: :class:`TRexWithAl2O3` at its defaults."""
    ctrl_params = TRexCtrlParams(source_masked=True)  # the defaults, with the masked source
    return TRexWithAl2O3(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def define_measurement() -> TRexMeasurement:
    """Return the measurement of this page, from a beam of its own, through the closed slit."""
    trex = define_instrument()
    return TRexMeasurement(trex, FROM_SAMPLE, Beam(trex, TO_SAMPLE))


def analyze(out: Path | None = None) -> list[Path]:
    """Reduce the earlier runs, print the sub-pulses and save their figures, without McStas.

    The figures are ``trex_powder_diffraction.png``, the (Qx, Qz) plane, and with ``_q``,
    ``_detector`` and ``_intensities``, the patterns in |Q|, the detector views and the integrated
    Bragg lines against the expected ones.

    Parameters
    ----------
    out:
        Folder of the files; by default ``trex_powder_diffraction`` in the results folder.
    """
    measurement = define_measurement()
    runs = measurement.find_runs()
    pulses, events, binned, solid_angle = measurement.reduce(runs)
    patterns = powder_patterns(events, pulses, binned, solid_angle)
    views = detector_views(events, pulses, binned, solid_angle)
    lines = bragg_lines(measurement.instrument.sample, runs.to_sample, pulses, patterns)
    print_subpulse_table(pulses, events)
    print(ratio_summary(lines))

    conditions = measurement.instrument.running_conditions()
    n = pulses.sizes["subpulse"]
    folder = cli.output_folder(out, NAME, TRex.name)
    plane = plot_plane(
        events,
        f"T-Rex, Al2O3 powder: (Qx, Qz) of {n} sub-pulses\n{conditions}",
        qy_half_width=QY_HALF_WIDTH,
    )
    pattern = plot_powder_patterns(
        patterns,
        f"T-Rex, Al2O3 powder: I(|Q|) of each of {n} sub-pulses\n{conditions}",
        monitor="pre-sample monitor",
    )
    detector = plot_detector_views(
        views,
        f"T-Rex, Al2O3 powder: detector view of each of {n} sub-pulses\n{conditions}",
        monitor="pre-sample monitor",
        headroom=VIEW_HEADROOM,
    )
    intensities = plot_integrated_intensities(
        lines,
        patterns,
        f"T-Rex, Al2O3 powder: integrated intensity of each Bragg line of {n} sub-pulses\n"
        f"{conditions}",
        monitor="pre-sample monitor",
    )
    return [
        cli.save_figure(plane, folder / f"{NAME}.png"),
        cli.save_figure(pattern, folder / f"{NAME}_q.png"),
        cli.save_figure(detector, folder / f"{NAME}_detector.png"),
        cli.save_figure(intensities, folder / f"{NAME}_intensities.png"),
    ]


def main(out: Path | None = None) -> list[Path]:
    """Run McStas, then reduce and draw the runs with :func:`analyze`, into the folder ``out``."""
    define_measurement().simulate()
    return analyze(out)


if __name__ == "__main__":
    cli.run_page(__doc__, analyze, main)
