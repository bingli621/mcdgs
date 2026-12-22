"""The ESS butterfly source masked by a chopper train, Polygon_ESS_butterfly.

``Polygon_ESS_butterfly`` is ``ESS_butterfly`` emitting only where a chopper train lets neutrons
through.
"""

from dataclasses import dataclass, field
from typing import Any

from .chopper_train import ChopperTrainParameters
from .ess import ESS_butterfly


@dataclass(kw_only=True, repr=False)  # repr: Component's
class Polygon_ESS_butterfly(ESS_butterfly):
    """The ESS butterfly source masked by a chopper train, as McStas ``Polygon_ESS_butterfly``.

    It extends :class:`.ESS_butterfly` as the McStas component extends it: it has all of its
    parameters, defaults, ``frequency`` and ``pulse_length``, and checks ``sector`` the same way.

    Before the run, it computes the exact region of (inverse velocity, emission time) that the
    disks of ``choppers`` let through, a union of convex polygons. It then emits only inside
    it: with ``resample``, a ray drawn outside is drawn again inside, and every ray's weight is
    multiplied by the share of the sampled plane the region covers.

    Name and instance keywords (``name``, ``at``, ...) are as in :class:`.Component`.

    Parameters
    ----------
    choppers:
        The disks of the chopper train, in any order, as :class:`.ChopperTrainParameters`.
        McStas's ``chopper_count`` is computed from it. Without a disk, the region is all the
        source samples, so the source is ``ESS_butterfly``.
    filename:
        Base name of the output file. If ``None``, the name of the component.
    path_spread_fraction:
        Extra flight path a ray may have, as a fraction of each disk's ``path``, >= 0.
    noise_fraction:
        Probability of keeping a ray outside the region, 0 to 1.
    emission_depth:
        1 allows for the depth of the moderator surfaces along the beam, 0 emits as though from
        the component's origin.
    use_region:
        1 limits the emission to the region, 0 does not: every ray is then that of
        ``ESS_butterfly``. Or the instrument parameter that gives it, such as
        ``"source_masked"``, so that a run switches the mask on or off.
    resample:
        1 draws a ray outside the region again, inside it; 0 absorbs it. With time focusing,
        ``use_region`` 0 or a ``noise_fraction``, McStas refuses 1, so the source runs with 0
        and says so. Or an instrument parameter, as ``use_region``, which must then be 0 where
        ``use_region`` is: McStas refuses 1 without the region, and the check here sees only
        the name.
    save_polygons:
        1 writes the region to ``{filename}.json``.
    verify_acceptance:
        1 counts the rays drawn and those inside the region, and reports their ratio next to the
        acceptance the geometry gives.

    Notes
    -----
    Every default of its own is McStas's.

    Examples
    --------
    >>> source = Polygon_ESS_butterfly(
    ...     name="source",
    ...     Lmin=1.0,
    ...     Lmax=3.0,
    ...     choppers=[
    ...         {
    ...             "speed": "nu_ps1",
    ...             "delay": "delay_ps1",
    ...             "beam": 180,
    ...             "edges": [-10, 10],
    ...             "path": 107.95,
    ...             "aperture": 3.2,
    ...         }
    ...     ],
    ... )
    >>> source.mcstas_parameters()["chopper_count"]
    1
    """

    choppers: list[ChopperTrainParameters] = field(default_factory=list)
    filename: str | None = None
    path_spread_fraction: float = 0
    noise_fraction: float = 0
    emission_depth: int = 1
    use_region: int | str = 1
    resample: int | str = 1
    save_polygons: int = 1
    verify_acceptance: int = 1

    def mcstas_parameters(self) -> dict[str, Any]:
        """Return the McStas parameters, with ``resample`` 0 where McStas refuses 1.

        ``sector`` is checked as in :meth:`.ESS_butterfly.mcstas_parameters`.

        McStas stops the run in INITIALIZE, after the compilation, if ``resample`` is 1 with
        time focusing, ``use_region`` 0 or a ``noise_fraction``. Then ``resample`` is 0 here,
        and the field stays as it is, and a line printed says why.

        An unset ``filename`` is the component's name: McStas names the file after the
        component only for an empty one, and McStas's ``"NULL"`` would name it ``NULL.json``.

        Returns
        -------
        :
            The fields, with ``filename`` set and ``resample`` as McStas takes it, plus
            ``chopper_count``.

        Raises
        ------
        ValueError
            If ``sector`` is not N, S, E or W.
        """
        parameters = super().mcstas_parameters() | {
            "chopper_count": len(self.choppers),
            "filename": self.name if self.filename is None else self.filename,
        }
        refused = [
            reason
            for reason, applies in (
                ("time focusing", self.tfocus_width > 0),
                ("use_region=0", not self.use_region),
                (f"noise_fraction={self.noise_fraction}", self.noise_fraction != 0),
            )
            if applies
        ]
        if self.resample and refused:
            print(
                f"{self.name}: resample=1 does not go with {', '.join(refused)}; running with "
                "resample=0, which absorbs the rays outside the region"
            )
            parameters["resample"] = 0
        return parameters
