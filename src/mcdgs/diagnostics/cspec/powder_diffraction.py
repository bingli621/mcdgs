"""Diffraction from an Al2O3 powder on CSPEC: its Debye-Scherrer rings, in (Qx, Qz) and in |Q|.

:class:`CSPECWithAl2O3` runs from the beam file of :mod:`.diagnostics.cspec.diffraction`, which does
not depend on the sample, and is reduced as the crystal there. The powder scatters elastically only,
so every neutron in the arrival window of its sub-pulse counts. Each sub-pulse has its own ki: its
Bragg neutrons lie where its circle of radius ki, through the origin, crosses the rings of the
powder, of radius 2π / d.

:func:`.powder_patterns` gives the patterns in |Q|, :func:`.detector_views` the views of the
detector, and :func:`.measurement.powder.bragg_lines` the integrated Bragg lines beside those the
structure and the beam give.

Reduce the runs already there, or with ``--simulate`` run McStas first::

    pixi run python -m mcdgs.diagnostics.cspec.powder_diffraction [--simulate]
"""

from pathlib import Path

from mcdgs.diagnostics import cli
from mcdgs.diagnostics.diffraction import plot_plane, print_subpulse_table
from mcdgs.diagnostics.powder_diffraction import plot_detector_views, plot_powder_patterns
from mcdgs.diagnostics.powder_intensities import plot_integrated_intensities, ratio_summary
from mcdgs.instruments.cspec.detectors import detector_window
from mcdgs.instruments.cspec.model import CSPEC, CSPECCtrlParams
from mcdgs.measurement import CSPECMeasurement, CSPECWithTimingMonitor
from mcdgs.measurement.powder import bragg_lines
from mcdgs.reduction.powder import detector_views, powder_patterns
from mcdgs.samples import al2o3

NAME = "cspec_powder_diffraction"
FROM_SAMPLE = f"{NAME}_run_from_sample"  # the run folder of the part from the sample
SAMPLE_SPLIT = 10  # McStas SPLIT on the powder: each neutron reaching it is repeated this often
# the color scale spans this many decades below the highest bin, two fewer than for T-Rex: the
# highest bin, where the arcs of all the sub-pulses meet near the origin, is only about two decades
# above the incoherent arcs, which a deeper scale would lift into cyan and green
LOG_DECADES = 2
QY_HALF_WIDTH = 0.25  # 1/Å: the (Qx, Qz) plane keeps the neutrons with |Qy| below this


# --8<-- [start:instrument]
class CSPECWithAl2O3(CSPECWithTimingMonitor):
    """CSPEC with an Al2O3 powder, from the source to the detector panels.

    The powder is that of :func:`.al2o3`, its Bragg cones within ``d_phi`` of the horizontal
    plane, the height of the window of :func:`.cspec.detectors.detector_window`,
    split ``SAMPLE_SPLIT`` times.
    """

    name = "cspec_al2o3"  # the McStas instrument name

    def __init__(self, ctrl_params: CSPECCtrlParams) -> None:
        sample = al2o3(name="sample", d_phi=detector_window()["focus_ah"], split=SAMPLE_SPLIT)
        super().__init__(sample=sample, ctrl_params=ctrl_params)


def define_instrument() -> CSPECWithAl2O3:
    """Return the instrument of this diagnostic: :class:`CSPECWithAl2O3` at its defaults."""
    ctrl_params = CSPECCtrlParams(source_masked=True)  # the defaults, with the masked source
    return CSPECWithAl2O3(ctrl_params=ctrl_params)


# --8<-- [end:instrument]


def define_measurement() -> CSPECMeasurement:
    """Return the measurement of this page, from the beam shared by those at its settings."""
    return CSPECMeasurement(define_instrument(), FROM_SAMPLE)


def analyze(out: Path | None = None) -> list[Path]:
    """Reduce the earlier runs, print the sub-pulses and save their figures, without McStas.

    The figures are ``cspec_powder_diffraction.png``, the (Qx, Qz) plane, and with ``_q``,
    ``_detector`` and ``_intensities``, the patterns in |Q|, the detector views and the integrated
    Bragg lines against the expected ones.

    Parameters
    ----------
    out:
        Folder of the files; by default ``cspec_powder_diffraction`` in the results folder.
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
    folder = cli.output_folder(out, NAME, CSPEC.name)
    plane = plot_plane(
        events,
        f"CSPEC, Al2O3 powder: (Qx, Qz) of {n} sub-pulses\n{conditions}",
        qy_half_width=QY_HALF_WIDTH,
        log_decades=LOG_DECADES,
    )
    pattern = plot_powder_patterns(
        patterns,
        f"CSPEC, Al2O3 powder: I(|Q|) of each of {n} sub-pulses\n{conditions}",
        monitor="mc_monitor",
    )
    detector = plot_detector_views(
        views,
        f"CSPEC, Al2O3 powder: detector view of each of {n} sub-pulses\n{conditions}",
        monitor="mc_monitor",
    )
    intensities = plot_integrated_intensities(
        lines,
        patterns,
        f"CSPEC, Al2O3 powder: integrated intensity of each Bragg line of {n} sub-pulses\n"
        f"{conditions}",
        monitor="mc_monitor",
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
