"""The diagnostics of CSPEC, one module per page of its documentation, two for the focusing nose.

In the order of the beam, then the focusing nose, which is also the order of :data:`PAGES`:

1. :mod:`.overview`: the printout, the instrument file and the drawings of CSPEC.
2. :mod:`.source`: the source, at the entrance of the guide system.
3. :mod:`.guides_diagnostics`: the beam along the guides, with McStasScript's diagnostics.
4. :mod:`.beam_monitor`: the beam at the beam monitor, after the BBG.
5. :mod:`.choppers`: each disk, and the acceptance diagram of the cascade.
6. :mod:`.time_distance`: the time-distance diagram.
7. :mod:`.neutrons_on_sample`: the neutrons at the sample monitor.
8. :mod:`.masked_source`: the plain and the masked source, at the sample monitor.
9. :mod:`.incident_energy`: the incident energy of each sub-pulse.
10. :mod:`.elastic_resolution_incoherent_short`: the elastic resolution, from vanadium, at 3 Å.
11. :mod:`.elastic_resolution_incoherent_long`: the same at 8 Å.
12. :mod:`.diffraction`: the horizontal scattering plane of a La2Ni7 crystal.
13. :mod:`.diffraction_scan`: a diffraction scan of the crystal, turned through its angles, mapping
    a plane of reciprocal space.
14. :mod:`.powder_diffraction`: the Debye-Scherrer rings of an Al2O3 powder.
15. :mod:`.powder_magnon`: the S(Q, E) of a powder magnon in every sub-pulse.
16. :mod:`.focusing_nose`: the focusing nose and the unfocused guide, drawn from the side and from
    above, on the page of :mod:`.nose_comparison`.
17. :mod:`.nose_comparison`: the unfocused guide and the focusing nose compared, at the sample and
    on the powder.

:mod:`.sample_runs` reduces the runs split at the sample of the diagnostics with a sample,
:mod:`.diagnostics.cspec.elastic_resolution` has the instrument, the runs and the reduction of the
two pages with vanadium, and :mod:`.cspec.magnon` the magnon of :mod:`.powder_magnon`, which T-Rex
runs too.
"""

# the modules of the pages, in the order above, with the folder of docs/instruments/cspec/figures/
# the files its page shows go to: pixi run docs-diagnostics runs them one after the other
PAGES: tuple[tuple[str, str], ...] = (
    ("overview", "overview"),
    ("source", "source"),
    ("guides_diagnostics", "guides"),
    ("beam_monitor", "beam-monitor"),
    ("choppers", "choppers"),
    ("time_distance", "time-distance"),
    ("neutrons_on_sample", "neutrons-on-sample"),
    ("masked_source", "masked-source"),
    ("incident_energy", "incident-energy"),
    ("elastic_resolution_incoherent_short", "elastic-resolution-incoherent-short"),
    ("elastic_resolution_incoherent_long", "elastic-resolution-incoherent-long"),
    ("diffraction", "diffraction"),
    ("diffraction_scan", "diffraction-scan"),
    ("powder_diffraction", "powder-diffraction"),
    ("powder_magnon", "powder-magnon"),
    ("focusing_nose", "focusing-nose"),  # on the page of nose_comparison, in a folder of its own
    ("nose_comparison", "nose-comparison"),
)
