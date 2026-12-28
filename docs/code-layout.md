# Code layout

The code is the Python package `mcdgs`, in `src/mcdgs/`, one folder per layer.
[Core concepts](concepts.md) explains what the parts are.

## Layers

Dependencies point inwards, so an instrument never depends on how it is simulated:

| Package | Role |
| ------- | ---- |
| `core` | `Instrument`, the components, parameters and geometry. It imports nothing else from `mcdgs`. |
| `instruments`, `samples` | The instruments, T-Rex, CSPEC and LET, the example SimpleDGS, and ready-made samples, built on `core`. |
| `mcstas` | An adapter that works with any instrument: builds it with McStasScript, runs it with `mcrun`, reads the output. |
| `tof` | An adapter that works with any instrument: builds its chopper cascade as a tof model, gives its disks as scippneutron disk choppers, draws its chopper acceptance and time-distance diagrams, and counts the neutrons of a run on the bins of a McStas monitor. |
| `io` | An adapter that saves any instrument to a YAML parameters file, a record for reading only. |
| `reduction` | Data reduction with the kernels of scippneutron: the incident energy of a straight flight, the patches of a time and wavelength map, the energy and momentum transfer of each neutron, the sub-pulse it belongs to, the coverage of each bin of (\|Q\|, E) that normalizes S(Q, E), the solid angle of the pixels and bin edges. It imports only `core` from `mcdgs`. |
| `diagnostics` | Setups that study one part of an instrument, such as T-Rex up to guide 4, and what reads their McStas and tof results. One module per setup, in a package per instrument, such as `trex.source`, built on all the other packages but `io`; nothing else imports it. The modules share `compare`, which puts two time and wavelength maps of a monitor side by side and draws them, `drawing`, which describes and draws any instrument, `component_labels`, which writes the names of the components in a drawing, `phase_space`, which reads the rays of a point in a window of position and divergence, and `cli`, their command line and the files they write. The diagnostics with a sample also share the `sample_runs` of their instrument, such as `trex.sample_runs`, which reduces the two parts of a run split at the sample, and `elastic_resolution`, `diffraction`, `diffraction_scan`, `powder_diffraction` and `powder_magnon`, which reduce and draw what the instruments measure with vanadium, with a crystal, with a crystal turned through a scan, with a powder and with a powder magnon. |

Each large box is a package, and the boxes in it are its main classes and functions. The work goes
from top to bottom: describe an instrument, simulate it, reduce the data, study it. Read an arrow
as a sentence, such as "`Simulation` returns a `Run`"; dashed arrows carry data. Of the
packages, `diagnostics` imports all the others but `io`, and those import only `core`.

<div>
--8<-- "docs/figures/code-layout.svg"
</div>
