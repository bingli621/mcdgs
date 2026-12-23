"""The diagnostics of T-Rex, one module per page of its documentation.

In the order of the beam, which is also the order of :data:`PAGES`:

1. :mod:`.overview`: the printout, the instrument file and the drawings of T-Rex.
2. :mod:`.source`: the source, at the entrance of guide 1.
3. :mod:`.extraction`: the extraction guides up to the beam monitor, with the bender out.
4. :mod:`.bender_scan`: the same with the bender in, and a scan of its rotation, at the sample
   monitor, every chopper parked.
5. :mod:`.guides_diagnostics`: the beam along the guides, with McStasScript's diagnostics.
6. :mod:`.brilliance_transfer`: the brilliance transfer of the guides, in a window of position and
   divergence.
7. :mod:`.beam_monitor`: the beam monitor after guide 4.
8. :mod:`.choppers`: the disks and the chopper acceptance diagram.
9. :mod:`.time_distance`: the time-distance diagram.
10. :mod:`.neutrons_on_sample`: the neutrons at the sample monitor.
11. :mod:`.masked_source`: the source masked by the choppers, against the plain one.
12. :mod:`.mask_a_source`: the region of the masked source, disk by disk, and its statistics, for
    the how-to page Mask a source.
13. :mod:`.mask_validation`: whether the mask keeps every neutron the choppers pass, bouncing in
    the guides, from a wider mask and a list monitor after mc2, for the same page.
14. :mod:`.incident_energy`: the incident energy of each sub-pulse.
15. :mod:`.elastic_resolution_incoherent_short`: the elastic resolution of each sub-pulse, from
    vanadium, at 1 Å.
16. :mod:`.elastic_resolution_incoherent_middle`: the same at 2 Å.
17. :mod:`.elastic_resolution_incoherent_long`: the same at 3 Å, with the bender in.
18. :mod:`.elastic_resolution_wavelengths`: the elastic resolution at the three wavelengths in one
    figure, on the page of the analytic resolution.
19. :mod:`.diffraction`: the diffraction of a La2Ni7 crystal, in the horizontal plane. It writes the
    beam file that the next one reads.
20. :mod:`.diffraction_scan`: a diffraction scan of that crystal, turned through its angles.
21. :mod:`.powder_diffraction`: the Debye-Scherrer rings of an Al2O3 powder.
22. :mod:`.powder_magnon_short`: the S(Q, E) of a powder magnon in each sub-pulse, at 1 Å, in
    RR, and of all the sub-pulses together.
23. :mod:`.powder_magnon_middle`: the S(Q, E) of a powder magnon in each sub-pulse, at 2 Å.
24. :mod:`.powder_magnon_long`: the same at 3 Å, with the bender in and the powder of CSPEC.
25. :mod:`.single_crystal_magnon`: the S(Q, E) of the magnons of an antiferromagnet crystal along
    (h 0 0), from a scan of its angle, from the beam file of :mod:`.powder_magnon_middle`.

The diagnostics share eight modules that are not diagnostics of a page themselves:
:mod:`.sample_runs`, which reduces the two parts of a run split at the sample;
:mod:`.diagnostics.trex.elastic_resolution`, the instrument, the runs and the reduction of the
three pages with vanadium; :mod:`.elastic_resolution_modes`, which compares their modes;
:mod:`.diagnostics.trex.powder_magnon`, the same for the three pages with a powder magnon;
:mod:`.to_sample_monitor`, T-Rex without a sample, and :mod:`.source_region`, the region its
choppers let through, for those of the masked source;
:mod:`.elastic_resolution_model`, the analytic elastic resolution; and :mod:`.solid_angles`, whose
:func:`.solid_angles.detector_window` is the window the samples scatter into.
"""

# the modules of the pages, in the order above, with the folder of docs/instruments/trex/figures/
# the files its page shows go to: pixi run docs-diagnostics runs them one after the other
PAGES: tuple[tuple[str, str], ...] = (
    ("overview", "overview"),
    ("source", "source"),
    ("extraction", "extraction"),
    ("bender_scan", "bender-scan"),
    ("guides_diagnostics", "guides"),
    ("brilliance_transfer", "brilliance-transfer"),
    ("beam_monitor", "beam-monitor"),
    ("choppers", "choppers"),
    ("time_distance", "time-distance"),
    ("neutrons_on_sample", "neutrons-on-sample"),
    ("masked_source", "masked-source"),
    ("mask_a_source", "mask-a-source"),
    ("mask_validation", "mask-validation"),
    ("incident_energy", "incident-energy"),
    ("elastic_resolution_incoherent_short", "elastic-resolution-incoherent-short"),
    ("elastic_resolution_incoherent_middle", "elastic-resolution-incoherent-middle"),
    ("elastic_resolution_incoherent_long", "elastic-resolution-incoherent-long"),
    ("elastic_resolution_wavelengths", "elastic-resolution-model"),
    ("diffraction", "diffraction"),
    ("diffraction_scan", "diffraction-scan"),
    ("powder_diffraction", "powder-diffraction"),
    ("powder_magnon_short", "powder-magnon-short"),
    ("powder_magnon_middle", "powder-magnon-middle"),
    ("powder_magnon_long", "powder-magnon-long"),
    ("single_crystal_magnon", "single-crystal-magnon"),
)
