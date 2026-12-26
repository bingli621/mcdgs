# Simulate the choppers with tof

[tof](https://scipp.github.io/tof) follows neutrons from the source through the choppers along a
single flight path. It knows nothing of guides or benders, so a million neutrons through T-Rex
take well under a second, with nothing to compile. It answers timing questions: which wavelengths
reach the sample, when they arrive, and how the mode or `rrm` changes that. For intensities, divergence or anything the
optics do, use [McStas](run-a-simulation.md).

The same instrument object feeds both. [`build_tof`](../reference/tof.md) turns it into a tof
model, with no change to the instrument.

## Build and run

```python
from mcdgs.instruments.trex.model import CtrlParams, TRex
from mcdgs.tof import build_tof

ctrl_params = CtrlParams()  # the default control parameters
trex = TRex(ctrl_params)
model = build_tof(trex, neutrons=1_000_000, seed=1)
tof_run = model.run()
print(tof_run)
```

The result says how many neutrons each chopper lets through and how many it stops.

`tof_run.plot()` draws the time-distance diagram of the run: the path of each neutron, time across
and distance up, with the choppers where they stop it.
`time_distance_diagram(trex)`, from `mcdgs.tof.time_distance`, builds, runs and draws it in one
call; see
[Time-distance diagram](../instruments/trex/time-distance.md).

## What goes into the model

`build_tof` takes only what tof understands, by the type of the component:

| Component | In tof |
| --------- | ------ |
| `ESS_butterfly`, or `Polygon_ESS_butterfly` | The source: tof's pulse for the beam port that `sector` and `beamline` name, from `Lmin` to `Lmax`, at 14 Hz. The number of pulses is not the source's: `build_tof` takes it as `n_pulses`, 1 by default. W7 gets the T-Rex pulse and W3 the C-SPEC one; a beam port mcdgs does not know yet gets tof's standard ESS pulse. `cold_frac` and the focusing are not used. |
| `Commodus_I3`, or `Polygon_Commodus_I3` | The source: the pulse of its McStas table, which tof does not have, from `E0` to `E1`, in meV, at the frequency of its ISIS target station, 10 Hz for LET. See [Source of LET](../instruments/let/source.md). |
| `NXdisk_chopper` | A chopper, with the same slit edges, frequency, direction and phase as in McStas, but for the resolution choppers of LET, whose two slits become one (see [Choppers of LET](../instruments/let/details.md#choppers)). |
| `Monitor_nD` that histograms, a monitor | A detector named after it, which records the neutrons reaching it. T-Rex has five: `source_monitor`, at the entrance of guide 1; `beam_monitor`, after guide 4; `pre_sample_monitor`, before the sample; `sample_monitor`, at the sample position; and `beamstop_monitor`, after it. A curved one is its radius beyond its position, where its neutrons arrive. |
| `Monitor_nD` that lists pixels, the detector | One detector, `detector`, for all of them: the banana of T-Rex or of LET, or the twelve panels of CSPEC. It is as far beyond the sample, the component they are relative to, as they are: the radius of a curved one, the distance of the center of a flat one. They must all be as far from the sample, or `build_tof` raises. With no `Monitor_nD`, the model has no detector. |
| A sample that changes the energy: `Isotropic_Sqw`, such as the powder magnon; `Phonon_simple`, such as lead; or `Incoherent` with `deltaE` or `f_QE` | An inelastic sample named after it. Every neutron that reaches it loses an energy $\Delta E = E_i - E_f$ drawn uniformly over two bands, from $-w_\mathrm{max}$ to $-w_\mathrm{min}$, the neutron gaining energy, and from $w_\mathrm{min}$ to $w_\mathrm{max}$, losing it, as often. For `Isotropic_Sqw`, $w_\mathrm{min}$ and $w_\mathrm{max}$ are the lowest and the highest $\lvert w \rvert$ at which its S(q, w) file reaches the sample's `threshold`, below which McStas leaves S(q, w) out: 0 and 20.12 meV for the powder magnon of T-Rex at 2 Å, whose file holds the Bragg rings at 0 and a band of 5 to 20 meV, widened by its line. For `Phonon_simple`, they are the ends of its branch, `gap` and $\sqrt{\mathrm{gap}^2 + (4c/a)^2}$. For `Incoherent`, they are those of $E_\mathrm{trans} \pm \Delta E$, or 0 and $10\gamma$ for its quasielastic Lorentzian, which has no end; $\pm 10\gamma$ holds 94 % of it. It shows every arrival time the sample can give, not the intensities. A monitor before the sample in beam order but beyond it, such as `beamstop_monitor`, then records the beam after the sample, not before. |
| Anything else, such as `Guide_gravity`, `Slit`, `Single_crystal`, `PowderN` or an elastic `Incoherent` such as vanadium | Left out: tof takes the optics as letting everything through, and an elastic sample as not there. |

A component's distance is the straight line from the moderator to its position. For T-Rex this
is within 1 mm of the path along the curved guide: 0.3 µs of flight at 2 Å, about 1 % of the
shortest chopper opening. The tof source itself is 5 cm from the moderator, where tof sampled
its pulse, so that its neutrons do not fly those 5 cm twice.

The choppers open and close exactly as in McStas. The tests check this every 0.5 µs over two
pulses, for every T-Rex disk in the FF and RR modes, and check that a neutron reaches the sample in tof
exactly when the McStas disks would let it through. Two settings of `NXdisk_chopper` cannot be
carried over:

- A parked disk (`nu = 0`) raises an error: McStas holds it still at `park_angle`, while tof would
  take it as always open.
- The size of the openings, `jitter` and `abs_out` have no part in tof.

## Read the neutrons

Each detector holds every neutron of the source, with a mask for those stopped on the way:

```python
neutrons = tof_run["sample_monitor"].data["pulse", 0]
reached = neutrons[~neutrons.masks["blocked_by_others"]]
print(reached.coords["wavelength"].min(), reached.coords["wavelength"].max())
print(reached.coords["toa"].to(unit="ms"))  # time of arrival
```

The coordinates also hold the `birth_time` and the `speed` of each neutron. The neutrons arrive
in sub-pulses, told apart by the gaps of about 4 ms between them.

## Compare settings

Building a model is cheap, so change the control parameters and build again:

```python
for mode in ("FF", "RR"):
    trex.update_ctrl_params(mode=mode)
    reading = build_tof(trex, seed=1).run()["sample_monitor"]
    print(mode, reading)
```

With the same seed, both runs start from the same neutrons.

Without neutrons, the [acceptance diagram](../instruments/trex/choppers.md#acceptance-diagram)
shows the same cut of the band into sub-pulses, exactly, at the times they leave the moderator.
