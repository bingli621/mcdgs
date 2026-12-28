# Diagnostics

Setups that study one part of an instrument, and what reads their results. Each module with a
`main` runs as `python -m <module> [--out FOLDER] [--simulate]`, and makes the files of one page of
the documentation. The diagnostics with a sample share their beam at the sample, as
`sample_beams` says. See [Source](../instruments/trex/source.md),
[Extraction guides](../instruments/trex/extraction.md),
[Bender](../instruments/trex/bender-scan.md), [Guide transmission](../instruments/trex/guides.md),
[Brilliance transfer](../instruments/trex/brilliance-transfer.md),
[Beam monitor](../instruments/trex/beam-monitor.md),
[Choppers](../instruments/trex/choppers.md),
[Time-distance diagram](../instruments/trex/time-distance.md),
[Neutrons on sample](../instruments/trex/neutrons-on-sample.md),
[Masked source](../instruments/trex/masked-source.md),
[Build an instrument](../how-to/build-an-instrument.md),
[Mask a source](../how-to/mask-a-source.md),
[Determine the incident energy](../how-to/determine-the-incident-energy.md),
[Incident energy](../instruments/trex/incident-energy.md),
[Elastic resolution (short wavelength)](../instruments/trex/elastic-resolution-incoherent-short.md),
[Elastic resolution (middle wavelength)](../instruments/trex/elastic-resolution-incoherent-middle.md),
[Elastic resolution (long wavelength)](../instruments/trex/elastic-resolution-incoherent-long.md),
[Analytic resolution](../instruments/trex/elastic-resolution-model.md),
[Diffraction (single-crystal)](../instruments/trex/diffraction.md),
[Diffraction scan](../instruments/trex/diffraction-scan.md),
[Diffraction (powder)](../instruments/trex/powder-diffraction.md),
[Powder magnon (short wavelength)](../instruments/trex/powder-magnon-short.md),
[Powder magnon (middle wavelength)](../instruments/trex/powder-magnon-middle.md),
[Powder magnon (long wavelength)](../instruments/trex/powder-magnon-long.md) and
[Single-crystal magnon](../instruments/trex/single-crystal-magnon.md) for what they show for
T-Rex, and
[Source](../instruments/cspec/source.md),
[Guide transmission](../instruments/cspec/guides.md),
[Beam monitor](../instruments/cspec/beam-monitor.md),
[Choppers](../instruments/cspec/choppers.md),
[Time-distance diagram](../instruments/cspec/time-distance.md),
[Neutrons on sample](../instruments/cspec/neutrons-on-sample.md),
[Masked source](../instruments/cspec/masked-source.md),
[Incident energy](../instruments/cspec/incident-energy.md),
[Elastic resolution (short wavelength)](../instruments/cspec/elastic-resolution-incoherent-short.md),
[Elastic resolution (long wavelength)](../instruments/cspec/elastic-resolution-incoherent-long.md),
[Diffraction (single-crystal)](../instruments/cspec/diffraction.md),
[Diffraction scan](../instruments/cspec/diffraction-scan.md),
[Diffraction (powder)](../instruments/cspec/powder-diffraction.md),
[Powder magnon](../instruments/cspec/powder-magnon.md) and
[Focusing nose comparison](../instruments/cspec/nose-comparison.md) for CSPEC, and the [overview](../instruments/let/index.md), the
[source](../instruments/let/source.md), the [choppers](../instruments/let/choppers.md), the
[time-distance diagram](../instruments/let/time-distance.md), the
[neutrons on sample](../instruments/let/neutrons-on-sample.md), the
[masked source](../instruments/let/masked-source.md), the
[elastic resolution](../instruments/let/elastic-resolution.md), the
[single-crystal diffraction](../instruments/let/diffraction.md), the
[diffraction scan](../instruments/let/diffraction-scan.md) and the
[powder magnon](../instruments/let/powder-magnon.md) for LET.
[Run McStasScript's diagnostics](../how-to/run-mcstasscript-diagnostics.md) has the code of
`guides_diagnostics`, and [Guide transmission](../instruments/trex/guides.md) its figures.

::: mcdgs.diagnostics.compare

::: mcdgs.diagnostics.cli

::: mcdgs.diagnostics.docs

::: mcdgs.diagnostics.sample_beams

::: mcdgs.diagnostics.drawing

::: mcdgs.diagnostics.component_labels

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

::: mcdgs.diagnostics.cspec.magnon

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
