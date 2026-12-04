# Code layout

The code is the Python package `mcdgs`, in `src/mcdgs/`, one folder per layer.
[Core concepts](concepts.md) explains what the parts are.

## Layers

Dependencies point inwards, so an instrument never depends on how it is simulated:

| Package | Role |
| ------- | ---- |
| `core` | `Instrument`, the components, parameters and geometry. It imports nothing else from `mcdgs`. |
| `instruments`, `samples` | The instruments, T-Rex, CSPEC and LET, and ready-made samples, built on `core`. |
| `mcstas` | An adapter that works with any instrument: builds it with McStasScript, runs it with `mcrun`, reads the output. |
| `tof` | An adapter that works with any instrument: builds its chopper cascade as a tof model, gives its disks as scippneutron disk choppers, draws its chopper acceptance and time-distance diagrams, and counts the neutrons of a run on the bins of a McStas monitor. |
| `io` | An adapter that saves any instrument to a YAML parameters file and loads it back. It imports `instruments` only to know every instrument class a file may name. |
| `reduction` | Data reduction with the kernels of scippneutron: the incident energy of a straight flight, the patches of a time and wavelength map, the energy and momentum transfer of each neutron, the sub-pulse it belongs to, the coverage of each bin of (|Q|, E) that normalizes S(Q, E), the solid angle of the pixels and bin edges. It imports nothing else from `mcdgs`. |
| `diagnostics` | Setups that study one part of an instrument, such as T-Rex up to guide 4, and what reads their McStas and tof results. One module per setup, in a package per instrument, such as `trex.source`, built on all the other packages; nothing else imports it. The modules share `compare`, which puts two time and wavelength maps of a monitor side by side and draws them, `drawing`, which describes and draws any instrument, `phase_space`, which reads the rays of a point in a window of position and divergence, and `cli`, their command line and the files they write. The diagnostics with a sample also share the `sample_runs` of their instrument, such as `trex.sample_runs`, which reduces the two parts of a run split at the sample, and `elastic_resolution`, `diffraction`, `diffraction_scan`, `powder_diffraction` and `powder_magnon`, which reduce and draw what the instruments measure with vanadium, with a crystal, with a crystal turned through a scan, with a powder and with a powder magnon. |

Each box is a package, with the main things it offers, and each dashed arrow points to a package it
imports from:

```mermaid
classDiagram
    direction BT
    class core {
        <<package>>
        Instrument
        Component
        InstrParam
    }
    class instruments {
        <<package>>
        TRex
        CSPEC
        LET
    }
    class samples {
        <<package>>
        aluminum()
    }
    class mcstas {
        <<package>>
        build_mcstas()
        Simulation
        read_mcstas_maps()
        read_pixels()
    }
    class tof {
        <<package>>
        build_tof()
        read_tof_maps()
        acceptance_diagram()
        time_distance_diagram()
    }
    class io {
        <<package>>
        save()
        load()
    }
    class reduction {
        <<package>>
        EI_GRAPH
        incident_flight()
    }
    class diagnostics {
        <<package>>
        compare
        trex.overview to trex.powder_magnon_long
    }
    instruments ..> core
    samples ..> core
    mcstas ..> core
    tof ..> core
    io ..> core
    io ..> instruments
    diagnostics ..> core
    diagnostics ..> instruments
    diagnostics ..> samples
    diagnostics ..> mcstas
    diagnostics ..> tof
    diagnostics ..> reduction
```
