# Code layout

The code is the Python package `mcdgs`, in `src/mcdgs/`, one folder per layer.
[Core concepts](concepts.md) explains what the parts are.

## Layers

Dependencies point inwards, so an instrument never depends on how it is simulated:

| Package | Role |
| ------- | ---- |
| `core` | `Instrument`, which holds its components in beam order, `Section`, a stretch of the beam of one, the components, parameters and geometry. It imports nothing else from `mcdgs`. |
| `instruments`, `samples` | The instruments, T-Rex, CSPEC and LET, and the example SimpleDGS, one folder each, and ready-made samples. Built on `core`. |
| `mcstas` | An adapter that works with any instrument: builds it with McStasScript, draws it with the names of its components, runs it with `mcrun`, reads the output. |
| `tof` | An adapter that works with any instrument: builds its chopper cascade as a tof model, gives its disks as scippneutron disk choppers, draws its chopper acceptance and time-distance diagrams, and counts the neutrons of a run on the bins of a McStas monitor. |
| `io` | An adapter that saves any instrument to a YAML parameters file, a record for reading only. |
| `reduction` | Data reduction with the kernels of scippneutron: the incident energy of a straight flight, the patches of a time and wavelength map, the energy and momentum transfer of each neutron, the sub-pulse it belongs to, the coverage of each bin of (\|Q\|, E) that normalizes S(Q, E), the solid angle of the pixels and bin edges; and what a page reads from them: elastic lines, S(Q, E) maps, powder patterns and their Bragg lines, the count rate of a monitor and the brilliance of a beam. It takes arrays and returns arrays, and imports only `core` from `mcdgs`. |
| `measurement` | A sample measured on an instrument: runs McStas in two parts split at the sample, or finds the earlier runs, and reduces them. `Measurement` holds the steps, the same for every instrument, and a subclass for each instrument, such as `TRexMeasurement`, what differs. It builds on `core`, `instruments`, `mcstas` and `reduction`, and draws nothing. |
| `diagnostics` | Setups that study one part of an instrument, such as T-Rex up to guide 4, and what reads their McStas and tof results. One module per setup, in a package per instrument, such as `trex.source`. It is built on all the other packages but `io`, and nothing else imports it. |

What the instruments share in `diagnostics` is in modules directly in it:

| Module | What it shares |
| ------ | -------------- |
| `cli` | The command line of the modules and the files they write. |
| `compare` | Two time and wavelength maps of a monitor, side by side. |
| `sample_beams` | The beam at the sample: its seeds, its number of rays, and when an earlier one is reused. |
| `elastic_resolution`, `diffraction`, `diffraction_scan`, `powder_diffraction`, `powder_magnon` | Draw what an instrument measures with vanadium, a crystal, a crystal turned through a scan, a powder and a powder magnon. |
| `magnon` | The magnon of each page with a powder magnon, its S(\|Q\|, E) table, and the powder that scatters it. |

Each instrument also has its own `sample_runs`, such as `trex.sample_runs`, which runs and reduces
the two parts of a run split at the sample.

## The main classes and functions

Each large box is a package, and the boxes in it are its main classes and functions. The work goes
from top to bottom: describe an instrument, simulate it, reduce the data, study it. Read an arrow
as a sentence, such as "`Simulation` returns a `Run`"; dashed arrows carry data. Of the
packages, `diagnostics` imports all the others but `io`, and those import only `core`.

<div>
--8<-- "docs/figures/code-layout.svg"
</div>
