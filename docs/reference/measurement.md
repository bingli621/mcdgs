# Measurement

A sample measured on an instrument: run McStas in two parts split at the sample, or find the runs
made earlier, and reduce them to neutrons with their energy and momentum transfer. A
`TRexMeasurement` takes T-Rex with a sample, and the run folder of the part from the sample:

```python
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams
from mcdgs.measurement import TRexMeasurement
from mcdgs.samples import vanadium

ctrl_params = TRexCtrlParams(lambda0=2.0, source_masked=True)
trex = TRex(ctrl_params, sample=vanadium(name="sample"))
measurement = TRexMeasurement(trex, "vanadium_from_sample")
runs = measurement.simulate()  # or find_runs(), for those made earlier
reduced = measurement.reduce(runs)
reduced.events  # the neutrons, per incident neutron and per steradian
```

It builds on `core`, `instruments`, `mcstas` and `reduction`, and draws nothing. See
[Measure a sample](../how-to/measure-a-sample.md) for how to use it, and
[Diffraction (single-crystal)](../instruments/trex/diffraction.md#the-reduction) for the reduction.

::: mcdgs.measurement.base

::: mcdgs.measurement.beam

::: mcdgs.measurement.trex

::: mcdgs.measurement.cspec

::: mcdgs.measurement.let

::: mcdgs.measurement.powder
