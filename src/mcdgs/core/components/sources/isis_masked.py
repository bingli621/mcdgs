"""An ISIS moderator masked by a chopper train, Polygon_Commodus_I3.

``Polygon_Commodus_I3`` is ``Commodus_I3`` emitting only where a chopper train lets neutrons
through.
"""

from dataclasses import dataclass, field
from typing import Any

from .chopper_train import ChopperTrainParameters
from .isis import Commodus_I3


@dataclass(kw_only=True, repr=False)  # repr: Component's
class Polygon_Commodus_I3(Commodus_I3):
    """An ISIS moderator masked by a chopper train: McStas ``Commodus_I3``, with the region.

    McStas has no such component: mcdgs writes it, ``Polygon_Commodus_I3.comp`` in
    ``mcdgs.mcstas``, which the build copies next to the instrument. It extends
    :class:`.Commodus_I3` as :class:`.Polygon_ESS_butterfly` extends ``ESS_butterfly``: it has
    all of its parameters and defaults.

    Before the run, it computes the region of (inverse velocity along the beam, emission time)
    that the disks of ``choppers`` let through, as :class:`.Polygon_ESS_butterfly` does. Each ray
    keeps the point and direction ``Commodus_I3`` draws, and is drawn again from the table as
    ``Commodus_I3`` draws: an energy bin among those that can reach the region, and an energy in
    it, until the region has emission times at the ray's inverse velocity where the bin has
    intensity; then an emission time from the bin's time profile, only within those times. Its
    weight is multiplied by the share of the intensity of ``E0`` to ``E1`` in those bins, and by
    the share of the bin's intensity within those times, both exact, and by the probability that
    an energy drawn has such times, estimated before the run from ``acceptance_draws`` rays.
    McStas prints the estimate and its standard error, a systematic error of the intensity.

    Name and instance keywords (``name``, ``at``, ...) are as in :class:`.Component`.

    Parameters
    ----------
    choppers:
        The disks of the chopper train, in any order, as :class:`.ChopperTrainParameters`, their
        ``path`` from the moderator face. McStas's ``chopper_count`` is computed from it. It
        takes at least one disk: without one, the region is no mask.
    filename:
        Base name of the output file. If ``None``, the name of the component.
    path_spread_fraction:
        Extra flight path a ray may have, as a fraction of each disk's ``path``, >= 0.
    acceptance_draws:
        Rays drawn before the run to estimate the probability that an energy drawn has emission
        times in the region.
    save_polygons:
        1 writes the region to ``{filename}.json``.
    use_region:
        1 limits the emission to the region, 0 does not: every ray is then that of
        ``Commodus_I3``. Or the instrument parameter that gives it, such as
        ``"source_masked"``, so that a run switches the mask on or off.

    Notes
    -----
    ``modPosition`` must be 0, the neutrons starting at the moderator face, from which the
    paths are measured: McStas refuses 1. Every default of its own is the McStas
    component's.

    Examples
    --------
    >>> source = Polygon_Commodus_I3(
    ...     name="source",
    ...     Face="Let_TS2_HydroMod_Upgrade2021_8cmThick.mcstas",
    ...     E0="emin",
    ...     E1="emax",
    ...     choppers=[
    ...         {
    ...             "speed": "nu_ps1",
    ...             "delay": "delay_ps1",
    ...             "beam": 0,
    ...             "edges": [-5, 5],
    ...             "path": 7.828,
    ...             "aperture": 4.0,
    ...         }
    ...     ],
    ... )
    >>> source.mcstas_parameters()["chopper_count"]
    1
    """

    choppers: list[ChopperTrainParameters] = field(default_factory=list)
    filename: str | None = None
    path_spread_fraction: float = 0
    acceptance_draws: float = 1e6
    save_polygons: int = 1
    use_region: int | str = 1

    def mcstas_parameters(self) -> dict[str, Any]:
        """Return the McStas parameters, with ``chopper_count`` and ``filename`` set.

        An unset ``filename`` is the component's name, as for :class:`.Polygon_ESS_butterfly`.

        Returns
        -------
        :
            The fields, with ``filename`` set, plus ``chopper_count``.

        Raises
        ------
        ValueError
            If there is no disk, or ``modPosition`` is not 0: McStas would refuse them after
            the compilation.
        """
        if not self.choppers:
            raise ValueError(f"{self.name}: no disk to mask the source with")
        if self.modPosition != 0:
            raise ValueError(
                f"{self.name}: modPosition {self.modPosition}; the disks' paths are from the "
                "moderator face, modPosition 0"
            )
        return super().mcstas_parameters() | {
            "chopper_count": len(self.choppers),
            "filename": self.name if self.filename is None else self.filename,
        }
