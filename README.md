# McDGS

[![CI](https://github.com/bingli621/mcdgs/actions/workflows/ci.yml/badge.svg)](https://github.com/bingli621/mcdgs/actions/workflows/ci.yml)

Monte Carlo (MC) simulation of the Direct Geometry Spectrometers (DGS) T-Rex and CSPEC at the
European Spallation Source, and LET at ISIS. From McStas to S(Q,E).

**Documentation: <https://bingli621.github.io/mcdgs/>**, including the T-Rex, CSPEC and LET models
and their results.

## Use

```bash
pixi run pytest --cov=mcdgs     # tests and coverage
pixi run ruff check             # lint; CI also runs ruff format --check
pixi run mypy src/mcdgs         # types
pixi run pre-commit install     # once: ruff check, ruff format and mypy on every commit
pixi run docs                   # preview the documentation site
pixi run docs-diagnostics       # remake the files of the site, then commit them
pixi run docs-diagnostics trex  # the same, for T-Rex only
pixi run clean-scans            # free disk space: lists the scans, and asks before deleting
```

The files the site includes, such as the table of the chopper modes, the McStas drawings of
T-Rex and the figures of its diagnostics, are committed: the site does not make them.
`docs-diagnostics` runs every diagnostics module, in the order of the `PAGES` of its
instrument, writes the files of each to the results folder of the workspace, and copies those
the site shows to `docs/instruments/<instrument>/figures/`, such as `trex/figures/source/`.

## Layout

```
src/mcdgs/
  core/          entities shared by any instrument: Instrument, components, params, geometry,
                 and the speed, energy and wavelength of a neutron
  instruments/   the instruments, one package each, T-Rex, CSPEC and LET: their sources, guides,
                 choppers, monitors and detectors
  samples/       ready-made samples
  io/            save an instrument to a YAML file, a record for reading only
  mcstas/        write the instrument with McStasScript, run it with mcrun, read the NeXus
                 output
  tof/           the chopper cascade of an instrument: a tof model, scippneutron's disk
                 choppers and the acceptance diagram
  reduction/     data reduction with scippneutron: the incident energy of the sub-pulses,
                 the energy and momentum transfer of each neutron, the pixel solid angle
  measurement/   a sample measured on an instrument: its McStas runs, and their reduction
  diagnostics/   setups that study one part of an instrument, one module each, in a folder
                 per instrument (trex/source.py, ...); each module with a main makes the
                 files of one page of the documentation
scripts/         build tooling of the documentation site, and the pixi activation that
                 registers the plugins of graphviz
tests/
docs/            the documentation site, built with Zensical
```

What the simulations write goes next to the clone, not in it, to `../mcdgs_workspace/`: a folder per
instrument, with the generated McStas files (`builds/`), the files the runs read (`inputs/`), a
folder per run (`runs/`) and what is made from the runs (`results/`). The environment variable `MCDGS_WORKSPACE` names another folder.

Dependencies point inwards: `core` imports nothing from the other layers; `instruments` and
`samples` build on it; `io`, `mcstas`, `tof` and `reduction` import only `core`, so they work with
any instrument. `measurement` builds on `instruments`, `mcstas` and `reduction`. `diagnostics` builds
on all of them but `io`, and nothing in `mcdgs` imports it.

## License

[BSD-3-Clause](LICENSE)
