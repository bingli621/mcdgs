# McDGS

McDGS is a Monte Carlo (MC) simulation of the Direct Geometry Spectrometers (DGS) T-Rex and CSPEC
at the European Spallation Source (ESS), and of LET at ISIS, from
[McStas](https://www.mcstas.org) to S(Q,E). An instrument is
described once, as a Python class holding its components and parameters. That one description
can be simulated in two ways:

- **McStas**, the whole instrument: McDGS writes the McStas instrument with
  [McStasScript](https://github.com/PaNOSC-ViNYL/McStasScript) and runs it with McStas's own
  `mcrun`, then loads the detector data from the McStas NeXus files with
  [McStasToX](https://github.com/mads-bertelsen-agentic/McStasToX).
- **[tof](https://scipp.github.io/tof)**, the chopper cascade alone: the source, the choppers and
  the flight path, without the optics, in under a second.

The reduction normalizes the data by the incident monitor and the pixel solid angle and converts
it to momentum and energy transfer, with the kernels of [Scipp](https://scipp.github.io) and
[ScippNeutron](https://scipp.github.io/scippneutron).

```python
from mcdgs.instruments.trex.model import TRex, TRexCtrlParams

ctrl_params = TRexCtrlParams()  # the default control parameters
trex = TRex(ctrl_params)
print(trex)  # every parameter and component, with its position and angles in the lab frame
```

## Status

| Part | State |
| ---- | ----- |
| [T-Rex](instruments/trex/details.md) | Modeled from the source to the detector: the guides, the choppers, the monitors, a beamstop and a banana detector. The polarizers and the collimators are not modeled yet. |
| [CSPEC](instruments/cspec/details.md) | Modeled from the source to the detector: the guides, the choppers, the monitors and twelve detector panels. The beamstop is not modeled yet, and the guide exchanger, an unfocused guide or a focusing nose, has an assumed size. |
| [LET](instruments/let/details.md) | Modeled from the source to the detector as ISIS_LET.instr, the LET example of McStas, has it: the moderator of ISIS target station 2, the guides, the five choppers, the monitors and a banana detector, with a vanadium sample. |
| [Simulation with McStas](how-to/run-a-simulation.md) | Single runs, parameter scans and split runs at the sample position. |
| [Simulation with tof](how-to/simulate-the-choppers-with-tof.md) | The source, the choppers and every monitor, with the choppers timed as in McStas: tof's own pulse of the ESS moderator, and that of an ISIS moderator from its McStas table. |
| [Chopper acceptance](instruments/trex/choppers.md#acceptance-diagram) | The acceptance diagram of the choppers, exact and without neutrons, with scippneutron. |
| Reading the output | Monitors and detector pixels from McStas NeXus files; the neutrons at each tof detector; the time and wavelength map of a monitor from both, on the same bins, to compare them. |
| [Parameters files](reference/io.md) | Save an instrument to a YAML file: a record of its parameters and components, for reading only. |
| [Reduction](reference/reduction.md) | The incident energy of each sub-pulse from two monitors, and the energy and momentum transfer of each neutron, per incident neutron and per steradian: the [diffraction](instruments/trex/diffraction.md) of a crystal, and S(Q, E) normalized by the coverage of each bin of (\|Q\|, E), for [vanadium](instruments/trex/elastic-resolution-incoherent-short.md#sq-e). |

## Where to go next

- [Install and first run](getting-started.md): set up the environment and run T-Rex to the sample
  position.
- [Core concepts](concepts.md): how instruments, components and parameters fit together.
- [How-to guides](how-to/run-a-simulation.md): run a McStas scan, simulate the choppers with tof,
  read the output.
- [T-Rex](instruments/trex/details.md) and its results so far: the
  [source](instruments/trex/source.md), the [extraction guides](instruments/trex/extraction.md),
  the [bender](instruments/trex/bender-scan.md), the
  [guide transmission](instruments/trex/guides.md), the
  [brilliance transfer](instruments/trex/brilliance-transfer.md), the
  [beam monitor](instruments/trex/beam-monitor.md), the [choppers](instruments/trex/choppers.md),
  the [time-distance diagram](instruments/trex/time-distance.md), the
  [neutrons on the sample](instruments/trex/neutrons-on-sample.md), the
  [masked source](instruments/trex/masked-source.md), the
  [incident energy](instruments/trex/incident-energy.md), the elastic resolution from vanadium at
  [1](instruments/trex/elastic-resolution-incoherent-short.md),
  [2](instruments/trex/elastic-resolution-incoherent-middle.md) and
  [3 Å](instruments/trex/elastic-resolution-incoherent-long.md) with its
  [analytic model](instruments/trex/elastic-resolution-model.md), the
  [diffraction](instruments/trex/diffraction.md) and
  [diffraction scan](instruments/trex/diffraction-scan.md) of a crystal, the
  [diffraction](instruments/trex/powder-diffraction.md) of a powder, and the S(Q, E) of a powder
  magnon in every sub-pulse at [1](instruments/trex/powder-magnon-short.md),
  [2](instruments/trex/powder-magnon-middle.md) and
  [3 Å](instruments/trex/powder-magnon-long.md), and that of a
  [single-crystal magnon](instruments/trex/single-crystal-magnon.md) from a scan of its angle.
- [CSPEC](instruments/cspec/details.md) and the same results, from the
  [source](instruments/cspec/source.md) to the
  [powder magnon](instruments/cspec/powder-magnon.md).
- [LET](instruments/let/index.md): the model of ISIS_LET.instr, its
  [technical details](instruments/let/details.md), its
  [McStas instrument file](instruments/let/instr-file.md), and its results, from the
  [source](instruments/let/source.md) to the
  [powder magnon](instruments/let/powder-magnon.md).
- [Reference](reference/core.md): the Python API, generated from the source.
