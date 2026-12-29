# Diagnostics

Setups that study one part of an instrument, and what reads their results. Each module with a
`main` runs as `python -m <module> [--out FOLDER] [--simulate]`, and makes the files of one page of
the documentation:

| What it studies | T-Rex | CSPEC | LET |
| --------------- | ----- | ----- | --- |
| The model | [T-Rex](../instruments/trex/index.md) | [CSPEC](../instruments/cspec/index.md) | [LET](../instruments/let/index.md) |
| Source | [T-Rex](../instruments/trex/source.md) | [CSPEC](../instruments/cspec/source.md) | [LET](../instruments/let/source.md) |
| Extraction guides | [T-Rex](../instruments/trex/extraction.md) | | |
| Bender | [T-Rex](../instruments/trex/bender-scan.md) | | |
| Guide transmission | [T-Rex](../instruments/trex/guides.md) | [CSPEC](../instruments/cspec/guides.md) | |
| Brilliance transfer | [T-Rex](../instruments/trex/brilliance-transfer.md) | | |
| Beam monitor | [T-Rex](../instruments/trex/beam-monitor.md) | [CSPEC](../instruments/cspec/beam-monitor.md) | |
| Choppers | [T-Rex](../instruments/trex/choppers.md) | [CSPEC](../instruments/cspec/choppers.md) | [LET](../instruments/let/choppers.md) |
| Time-distance diagram | [T-Rex](../instruments/trex/time-distance.md) | [CSPEC](../instruments/cspec/time-distance.md) | [LET](../instruments/let/time-distance.md) |
| Neutrons on sample | [T-Rex](../instruments/trex/neutrons-on-sample.md) | [CSPEC](../instruments/cspec/neutrons-on-sample.md) | [LET](../instruments/let/neutrons-on-sample.md) |
| Masked source | [T-Rex](../instruments/trex/masked-source.md) | [CSPEC](../instruments/cspec/masked-source.md) | [LET](../instruments/let/masked-source.md) |
| Incident energy | [T-Rex](../instruments/trex/incident-energy.md) | [CSPEC](../instruments/cspec/incident-energy.md) | |
| Elastic resolution | [short](../instruments/trex/elastic-resolution-incoherent-short.md), [middle](../instruments/trex/elastic-resolution-incoherent-middle.md), [long wavelength](../instruments/trex/elastic-resolution-incoherent-long.md), [analytic](../instruments/trex/elastic-resolution-model.md) | [short](../instruments/cspec/elastic-resolution-incoherent-short.md), [long wavelength](../instruments/cspec/elastic-resolution-incoherent-long.md) | [LET](../instruments/let/elastic-resolution.md) |
| Diffraction, single-crystal | [T-Rex](../instruments/trex/diffraction.md) | [CSPEC](../instruments/cspec/diffraction.md) | [LET](../instruments/let/diffraction.md) |
| Diffraction scan | [T-Rex](../instruments/trex/diffraction-scan.md) | [CSPEC](../instruments/cspec/diffraction-scan.md) | [LET](../instruments/let/diffraction-scan.md) |
| Diffraction, powder | [T-Rex](../instruments/trex/powder-diffraction.md) | [CSPEC](../instruments/cspec/powder-diffraction.md) | |
| Powder magnon | [short](../instruments/trex/powder-magnon-short.md), [middle](../instruments/trex/powder-magnon-middle.md), [long wavelength](../instruments/trex/powder-magnon-long.md) | [CSPEC](../instruments/cspec/powder-magnon.md) | [LET](../instruments/let/powder-magnon.md) |
| Single-crystal magnon | [T-Rex](../instruments/trex/single-crystal-magnon.md) | | |
| Focusing nose comparison | | [CSPEC](../instruments/cspec/nose-comparison.md) | |

The modules of `simple_dgs` make the figures of four how-to guides:
[Design the choppers for RRM](../how-to/design-the-choppers-for-rrm.md),
[Build an instrument](../how-to/build-an-instrument.md),
[Simulate the choppers with tof](../how-to/simulate-the-choppers-with-tof.md) and
[Determine the incident energy](../how-to/determine-the-incident-energy.md). Two more guides show
code of the diagnostics of T-Rex: [Mask a source](../how-to/mask-a-source.md) and
[Run McStasScript's diagnostics](../how-to/run-mcstasscript-diagnostics.md).

The modules directly in `mcdgs.diagnostics` come first: what the instruments share. Those of each
instrument follow, in the order of its pages. The diagnostics with a sample share their beam at the
sample: `sample_beams` has the settings of the beam, which are the same for every instrument, and
the `sample_runs` of each instrument runs and reduces both parts of a run split at the sample.

::: mcdgs.diagnostics.compare

::: mcdgs.diagnostics.cli

::: mcdgs.diagnostics.docs

::: mcdgs.diagnostics.sample_beams

::: mcdgs.diagnostics.phase_space

::: mcdgs.diagnostics.time_distance

::: mcdgs.diagnostics.beam_monitor

::: mcdgs.diagnostics.guides_diagnostics

::: mcdgs.diagnostics.masked_source

::: mcdgs.diagnostics.incident_energy

::: mcdgs.diagnostics.neutrons_on_sample

::: mcdgs.diagnostics.elastic_resolution

::: mcdgs.diagnostics.diffraction

::: mcdgs.diagnostics.diffraction_scan

::: mcdgs.diagnostics.powder_diffraction

::: mcdgs.diagnostics.powder_intensities

::: mcdgs.diagnostics.magnon

::: mcdgs.diagnostics.powder_magnon

::: mcdgs.diagnostics.trex.overview

::: mcdgs.diagnostics.trex.source

::: mcdgs.diagnostics.trex.extraction

::: mcdgs.diagnostics.trex.bender_scan

::: mcdgs.diagnostics.trex.beam_monitor

::: mcdgs.diagnostics.trex.choppers

::: mcdgs.diagnostics.trex.time_distance

::: mcdgs.diagnostics.trex.neutrons_on_sample

::: mcdgs.diagnostics.trex.to_sample_monitor

::: mcdgs.diagnostics.trex.masked_source

::: mcdgs.diagnostics.trex.source_region

::: mcdgs.diagnostics.trex.mask_a_source

::: mcdgs.diagnostics.trex.mask_validation

::: mcdgs.diagnostics.trex.incident_energy

::: mcdgs.diagnostics.trex.sample_runs

::: mcdgs.diagnostics.trex.elastic_resolution

::: mcdgs.diagnostics.trex.elastic_resolution_modes

::: mcdgs.diagnostics.trex.elastic_resolution_incoherent_short

::: mcdgs.diagnostics.trex.elastic_resolution_incoherent_middle

::: mcdgs.diagnostics.trex.elastic_resolution_incoherent_long

::: mcdgs.diagnostics.trex.elastic_resolution_model

::: mcdgs.diagnostics.trex.elastic_resolution_wavelengths

::: mcdgs.diagnostics.trex.solid_angles

::: mcdgs.diagnostics.trex.diffraction

::: mcdgs.diagnostics.trex.diffraction_scan

::: mcdgs.diagnostics.trex.powder_diffraction

::: mcdgs.diagnostics.trex.powder_magnon

::: mcdgs.diagnostics.trex.powder_magnon_short

::: mcdgs.diagnostics.trex.powder_magnon_middle

::: mcdgs.diagnostics.trex.powder_magnon_long

::: mcdgs.diagnostics.trex.single_crystal_magnon

::: mcdgs.diagnostics.trex.guides_diagnostics

::: mcdgs.diagnostics.trex.brilliance_transfer

::: mcdgs.diagnostics.cspec.overview

::: mcdgs.diagnostics.cspec.source

::: mcdgs.diagnostics.cspec.guides_diagnostics

::: mcdgs.diagnostics.cspec.beam_monitor

::: mcdgs.diagnostics.cspec.choppers

::: mcdgs.diagnostics.cspec.time_distance

::: mcdgs.diagnostics.cspec.neutrons_on_sample

::: mcdgs.diagnostics.cspec.masked_source

::: mcdgs.diagnostics.cspec.incident_energy

::: mcdgs.diagnostics.cspec.sample_runs

::: mcdgs.diagnostics.cspec.elastic_resolution

::: mcdgs.diagnostics.cspec.elastic_resolution_incoherent_short

::: mcdgs.diagnostics.cspec.elastic_resolution_incoherent_long

::: mcdgs.diagnostics.cspec.diffraction

::: mcdgs.diagnostics.cspec.diffraction_scan

::: mcdgs.diagnostics.cspec.powder_diffraction

::: mcdgs.diagnostics.cspec.powder_magnon

::: mcdgs.diagnostics.cspec.focusing_nose

::: mcdgs.diagnostics.cspec.nose_comparison

::: mcdgs.diagnostics.let.overview

::: mcdgs.diagnostics.let.source

::: mcdgs.diagnostics.let.choppers

::: mcdgs.diagnostics.let.time_distance

::: mcdgs.diagnostics.let.neutrons_on_sample

::: mcdgs.diagnostics.let.masked_source

::: mcdgs.diagnostics.let.sample_runs

::: mcdgs.diagnostics.let.elastic_resolution

::: mcdgs.diagnostics.let.diffraction

::: mcdgs.diagnostics.let.diffraction_scan

::: mcdgs.diagnostics.let.powder_magnon

::: mcdgs.diagnostics.simple_dgs.build_an_instrument

::: mcdgs.diagnostics.simple_dgs.simulate_the_choppers_with_tof

::: mcdgs.diagnostics.simple_dgs.determine_the_incident_energy
