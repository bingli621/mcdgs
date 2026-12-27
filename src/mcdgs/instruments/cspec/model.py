"""The CSPEC instrument and its control parameters."""

from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Annotated, Any

from mcdgs.core import BaseCtrlParams, Instrument, Param, ParamDict
from mcdgs.core.components import (
    Arm,
    Component,
    FlatEllipse_finite_mirror,
    Guide_gravity,
    NXdisk_chopper,
    Progress_bar,
)
from mcdgs.core.components.sources.chopper_train import chopper_train
from mcdgs.core.components.sources.ess import ESS_SOURCE_FREQUENCY

from .choppers import chopper, chopper_timings
from .detectors import detector_panels
from .guides.bender import guides_bender
from .guides.exchanger import arm_guide_exchanger, guide_10_01, nose_horizontal, nose_vertical
from .guides.frame import arm_iscs
from .guides.straight import guides_straight, sample_pos
from .monitors import (
    beam_monitor,
    bwfa_monitor,
    mc_monitor,
    psc_monitor,
    sample_monitor,
    source_monitor,
)
from .sources import source, wavelength_band


@dataclass(frozen=True)
class CtrlParams(BaseCtrlParams):
    """Control parameters of CSPEC.

    Frozen: change them with ``CSPEC.update_ctrl_params``. Each field is annotated with its unit
    and comment.

    Parameters
    ----------
    t0_offset:
        Time from the start of the pulse at which the neutrons the choppers are phased to leave
        the moderator, in s.
    lambda0:
        Central wavelength, in Å. ``None`` is the white beam: the source simulates the whole
        of ``L_MIN`` to ``L_MAX``. The choppers then have no wavelength to be phased to, so
        ``nu_mc`` must be 0, which parks them.
    nu_mc:
        Frequency of the monochromatic choppers, in Hz. The pulse-shaping choppers turn at half
        of it. 0 parks every chopper, the bandwidth choppers too, on its first slit.
    n:
        The RRM chopper turns at ``nu_mc / n``.
    bw3_delay:
        Delay added to that of the bandwidth chopper ``bw3``, in s.
    omega:
        Goniometer rotation about +y, in deg.
    focused:
        True uses the focusing nose in the guide exchanger, False the unfocused guide W03-10-01.
    source_masked:
        True masks the source, :func:`.sources.source`, by the eight choppers, for many
        more neutrons through them per ray; False emits every ray of ``ESS_butterfly``. Not with
        ``nu_mc`` 0: the mask needs the choppers turning.

    Raises
    ------
    ValueError
        If ``source_masked`` is True while ``nu_mc`` is 0.
    """

    t0_offset: Annotated[
        float, "s", "time added to choppers shifting to middle of the long pulse"
    ] = 1.7e-3

    lambda0: Annotated[float | None, "Å", "central wavelength"] = 3.0
    nu_mc: Annotated[float, "Hz", "frequency of the monochromatic choppers"] = 224.0
    n: Annotated[int, "", "the RRM chopper turns at nu_mc / n"] = 1
    bw3_delay: Annotated[float, "s", "delay added to that of chopper bw3"] = 0.0

    omega: Annotated[float, "deg", "rotation of the goniometer about +Y"] = 0.0
    focused: Annotated[bool, "", "focusing nose = 1, unfocused guide = 0"] = False

    source_masked: Annotated[bool, "", "source masked = 1, not = 0"] = False

    def __post_init__(self) -> None:
        # the masked source emits where the choppers open as they turn: parked, they do not
        if self.source_masked and self.nu_mc == 0:
            raise ValueError("nu_mc 0 parks the choppers, and the masked source needs them turning")


class CSPEC(Instrument):
    """The CSPEC instrument.

    Parameters
    ----------
    ctrl_params:
        Control parameters.
    sample:
        The sample, if any: any component, such as those of :mod:`mcdgs.samples`, relative to
        ``sample_pos`` or to nothing (``relative`` ``None``). A copy goes in the instrument,
        relative to ``sample_pos``; ``sample`` itself is not changed.

    Notes
    -----
    The source is :func:`.sources.source`, ``Polygon_ESS_butterfly``, masked by the eight
    choppers. The instrument parameter ``source_masked`` switches its mask on or off, so a run
    can switch it without building the instrument again; off, every ray is that of
    ``ESS_butterfly``. McStas cannot hold both components in one instrument: they define the
    same functions.

    Raises
    ------
    ValueError
        If ``sample`` is relative to a component other than ``sample_pos``.
    """

    name = "CSPEC"  # the McStas instrument name
    summary = "the cold chopper spectrometer at ESS"

    if TYPE_CHECKING:  # the arms and the guides are set by name: see append_components

        def __getattr__(self, name: str) -> Arm | Guide_gravity | FlatEllipse_finite_mirror:
            """Type the attributes that ``__init__`` sets by name."""
            ...

    def __init__(self, ctrl_params: CtrlParams, sample: Component | None = None) -> None:
        for frame in () if sample is None else (sample.at_relative, sample.rotated_relative):
            if frame not in (None, "sample_pos"):
                raise ValueError(f"the sample is relative to {frame!r}, not to 'sample_pos'")
        super().__init__(ctrl_params)

        to_gap_bbg, to_bwc1, to_bwc2, to_gap_bwfa, to_end_of_bender = guides_bender()
        to_bwc3, to_psc, to_mc, to_guide_exchanger = guides_straight()
        # the source simulates the band of lambda0, and the time and wavelength monitors span it
        band = wavelength_band(self.ctrl_params.lambda0)

        # the choppers and the masked source need the guides in place: they are set at the end,
        # in the places kept for them here, the choppers by a disk without slits
        self.origin = Progress_bar(at=[0, 0, 0])
        # the masked source, its mask switched by source_masked; without its chopper train yet,
        # which it gets at the end
        self.source = source(*band, choppers=[], mask="source_masked")
        # the frame of the sheet, which every guide and gap hangs off
        self.arm_iscs = arm_iscs()
        self.source_monitor = source_monitor()  # the entrance of W03-01-011, the widest band
        # the S-bender
        self.append_components(to_gap_bbg)
        self.beam_monitor = beam_monitor(lambda_limits=band)
        self.append_components(to_bwc1)
        self.bw1 = NXdisk_chopper()
        self.append_components(to_bwc2)
        self.bw2 = NXdisk_chopper()
        self.append_components(to_gap_bwfa)
        self.bwfa_monitor = bwfa_monitor(lambda_limits=band)
        self.append_components(to_end_of_bender)
        # the straight guides
        self.append_components(to_bwc3)
        self.bw3 = NXdisk_chopper()
        self.append_components(to_psc)
        self.ps1 = NXdisk_chopper()
        self.ps2 = NXdisk_chopper()
        self.psc_monitor = psc_monitor(lambda_limits=band)
        self.append_components(to_mc)
        self.rrm = NXdisk_chopper()
        self.mc1 = NXdisk_chopper()
        self.mc2 = NXdisk_chopper()
        self.mc_monitor = mc_monitor(lambda_limits=band)
        self.append_components(to_guide_exchanger)
        # the guide exchanger: the unfocused guide or the focusing nose
        self.arm_guide_exchanger = arm_guide_exchanger()
        self.guide_10_01 = guide_10_01(when="focused==0")
        self.nose_vertical = nose_vertical(when="focused==1")
        self.nose_horizontal = nose_horizontal(when="focused==1")
        # sample position, and the beam reaching it
        self.sample_pos = sample_pos()
        self.sample_monitor = sample_monitor(lambda_limits=band)
        self.sample = (
            None
            if sample is None
            else replace(sample, relative="sample_pos", _at_reference=None, _rotated_reference=None)
        )
        # detectors: the direct beam passes between the two panels closest to it
        self.append_components(detector_panels())

        # each chopper with its flight path, in its place; the masked source is masked by these
        # same choppers
        choppers = self._create_choppers()
        for name, (nx_chopper, _) in choppers.items():
            setattr(self, name, nx_chopper)
        self._chopper_train = chopper_train(list(choppers.values()))
        self._mask_source()

    def _mask_source(self) -> None:
        """Give the source the choppers that mask it: none while they are parked.

        The chopper train does not say where a parked disk stands, so it only describes turning
        ones. A :meth:`section` without the source has nothing to mask.
        """
        if "source" in self.components:
            train = [] if self.ctrl_params.nu_mc == 0 else self._chopper_train
            self.source = replace(self.source, choppers=train)

    def _create_choppers(self) -> dict[str, tuple[NXdisk_chopper, float]]:
        """Create the choppers, each with a beam window as wide as the guide in front.

        Returns
        -------
        :
            Each chopper in the place kept for it in :attr:`components` with its flight path,
            from :func:`.choppers.chopper`, by name, in beam order.
        """
        return {name: chopper(name, self.get_upstream_guide_of(name)) for name in self.choppers}

    def update_ctrl_params(self, **values: Any) -> None:
        """Change control parameters.

        A new ``lambda0`` also gives the source the band of :func:`.sources.wavelength_band`, and
        creates the time and wavelength monitors again with it, all but the source monitor. The
        source keeps everything else. A new ``nu_mc`` gives the source its chopper train, or none
        if it is 0.

        Parameters
        ----------
        **values:
            New values by parameter name, e.g. ``update_ctrl_params(lambda0=4.0)``.

        Raises
        ------
        TypeError
            If a name is not a field of :class:`CtrlParams`.
        ValueError
            If ``nu_mc`` 0 and ``source_masked`` True would come together; the parameters are
            then left as they were.
        """
        super().update_ctrl_params(**values)
        if "nu_mc" in values:
            self._mask_source()
        if "lambda0" in values:
            band = wavelength_band(self.ctrl_params.lambda0)
            if "source" in self.components:
                self.source = replace(self.source, Lmin=band[0], Lmax=band[1])
            self.replace_components(
                beam_monitor=beam_monitor(lambda_limits=band),
                bwfa_monitor=bwfa_monitor(lambda_limits=band),
                psc_monitor=psc_monitor(lambda_limits=band),
                mc_monitor=mc_monitor(lambda_limits=band),
                sample_monitor=sample_monitor(lambda_limits=band),
            )

    @property
    def _all_instr_params(self) -> ParamDict:
        """McStas instrument parameters.

        Whether the source is masked, the choice of guide exchanger, the rotation of the
        goniometer, and the frequency and delay of each chopper, from
        :meth:`_chopper_instr_params`.
        """
        return ParamDict(
            **self.ctrl_params.to_instr_params("source_masked", "focused", "omega"),
            **self._chopper_instr_params(),
        )

    def _chopper_instr_params(self) -> ParamDict:
        """Return the McStas instrument parameters of the choppers.

        The frequency, delay and park angle of each chopper, computed from ``lambda0``,
        ``nu_mc``, ``n``, ``t0_offset`` and ``bw3_delay`` with :func:`.chopper_timings`.

        Returns
        -------
        :
            ``nu_<name>``, ``delay_<name>`` and ``park_<name>`` of each chopper, in beam order.

        Raises
        ------
        ValueError
            If ``lambda0`` is ``None`` while ``nu_mc`` is not 0: turning choppers have no
            wavelength to be phased to.
        """
        timings = chopper_timings(
            self.ctrl_params.lambda0,
            self.ctrl_params.nu_mc,
            self.ctrl_params.n,
            ESS_SOURCE_FREQUENCY,
            self.ctrl_params.t0_offset,
            self.ctrl_params.bw3_delay,
        )
        params = ParamDict()
        for name, timing in timings.items():
            params[f"nu_{name}"] = Param(timing.nu, "Hz", f"rotation frequency of chopper {name}")
            params[f"delay_{name}"] = Param(timing.delay, "s", f"delay of chopper {name}")
            params[f"park_{name}"] = Param(
                timing.park_angle, "deg", f"park angle of chopper {name}"
            )
        return params
