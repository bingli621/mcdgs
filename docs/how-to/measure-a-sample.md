# Measure a sample

A measurement puts a sample on an instrument, runs McStas, and reduces the detector to neutrons with
their energy and momentum transfer. [`TRexMeasurement`](../reference/measurement.md) does this for
T-Rex, `CSPECMeasurement` for CSPEC and `LETMeasurement` for LET. This page measures vanadium on
T-Rex at 2 Å, whose elastic line is the energy resolution, and then turns a crystal.

## Define the measurement

Give the instrument its sample, and the measurement the name of its run folder:

```python
from mcdgs.instruments.trex.detectors import detector_window
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
from mcdgs.measurement import Beam, TRexMeasurement
from mcdgs.samples import vanadium

ctrl_params = TRexCtrlParams(lambda0=2.0, source_masked=True)
trex = TRex(ctrl_params, sample=vanadium(name="sample", order=1, **detector_window()))
beam = Beam(TRex(ctrl_params), "my_beam_2A", ncount=1e8)
measurement = TRexMeasurement(trex, "my_vanadium", beam)
```

- `source_masked=True` simulates only the neutrons the choppers let through: see
  [Mask a source](mask-a-source.md).
- `detector_window` makes the vanadium scatter only towards the detector.
- `beam` is the beam at the sample. This one has 1e8 rays, for a first try. Without it, the
  measurement starts from the beam that all measurements at these settings share,
  `trex_beam_2A_ff_bender_out`, with 5e9 rays, which takes some 7 minutes on 18 cores.

## Run McStas

```python
runs = measurement.simulate()
```

McStas runs in two parts, [split at the sample](run-a-simulation.md#a-split-run-at-an-arm):
`runs.to_sample`, from the source to `sample_pos`, and `runs.from_sample`, from there through the
sample to the detector. The first part runs only if its beam is not there yet, so another sample at
the same settings takes only the second, a few seconds.

Later, `find_runs` gives the same runs without McStas:

```python
runs = measurement.find_runs()
```

It raises an `OutdatedRunError` if the instrument, its sample or its parameters changed since.
Then simulate again.

## Reduce the runs

```python
reduced = measurement.reduce(runs, min_two_theta=5)
```

`min_two_theta` leaves out the pixels within 5° of the beam, which see the direct beam past the
beamstop of T-Rex. CSPEC and LET need no such limit. `reduced` holds:

| Field | What it is |
| ----- | ---------- |
| `pulses` | The flux of each sub-pulse, with its `incident_energy` and the time it reaches the sample |
| `events` | The neutrons, each with its `subpulse`, its `energy_transfer` and its Q, per incident neutron and per steradian |
| `binned` | The neutrons as McStas counts them, by pixel, with the `position` of every pixel |
| `solid_angle` | The solid angle of each pixel, in sr |

The functions of [`reduction`](../reference/reduction.md) take them from there. The elastic line of
each sub-pulse, and its width:

```python
from mcdgs.reduction.elastic_lines import energy_spectra, fit_elastic_lines

spectra = energy_spectra(reduced.events, reduced.pulses, reduced.solid_angle.sum(), step=0.1)
lines = fit_elastic_lines(spectra)
lines["fwhm"]  # of each sub-pulse, in meV
```

and S(Q, E), normalized by the coverage of each bin:

```python
from mcdgs.reduction.pixels import two_theta
from mcdgs.reduction.q_e_maps import q_e_maps

maps = q_e_maps(
    reduced.events, reduced.pulses, two_theta(reduced.binned), reduced.solid_angle, energy_step=0.1
)
maps["subpulse", 0]  # along energy_transfer and Q
```

## Turn a crystal

`scan` runs the part from the sample once for each value of an instrument parameter, such as the
angle `omega` of the sample, and `reduce_scan` reduces one value at a time, so the scan never needs
all its neutrons in memory:

```python
from mcdgs.reduction.frame import crystal_frame
from mcdgs.samples import la2ni7

crystal = la2ni7(name="sample", rotated=[0, "omega", 0])
measurement = TRexMeasurement(TRex(ctrl_params, sample=crystal), "my_crystal", beam)
runs = measurement.scan("omega", [0, 10, 20])
for omega, reduced in measurement.reduce_scan(runs):
    events = crystal_frame(reduced.events, omega)  # Q in the frame of the crystal
```

Every angle starts from the same beam, here that of the vanadium, so McStas does not run it again.

## On CSPEC and LET

`LETMeasurement` takes `LET`. `CSPECMeasurement` takes `CSPECWithTimingMonitor` instead of `CSPEC`:
its `mc_monitor` has finer time bins, which time the sub-pulses.

```python
from mcdgs.instruments.cspec.model import CSPECCtrlParams
from mcdgs.measurement import CSPECMeasurement, CSPECWithTimingMonitor

ctrl_params = CSPECCtrlParams(source_masked=True)
cspec = CSPECWithTimingMonitor(ctrl_params, sample=vanadium(name="sample", order=1))
measurement = CSPECMeasurement(cspec, "my_vanadium")
```

For another instrument, write a subclass of `Measurement` with the three methods that differ:
`shared_beam`, `subpulses` and `solid_angle`. `LETMeasurement`, in
[`measurement/let.py`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/measurement/let.py), is
the shortest example.
