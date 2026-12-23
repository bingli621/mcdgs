"""The diagnostics of LET, one module per page of its documentation.

In the order of the beam, which is also the order of :data:`PAGES`:

1. :mod:`.overview`: the printout, the instrument file and the drawings of LET.
2. :mod:`.source`: the source, at the entrance of the shutter.
3. :mod:`.choppers`: each disk, and the acceptance diagrams of the cascade.
4. :mod:`.time_distance`: the time-distance diagrams.
5. :mod:`.neutrons_on_sample`: the neutrons at the sample position.
6. :mod:`.masked_source`: the plain and the masked source, at the sample monitor.
7. :mod:`.elastic_resolution`: the elastic resolution, from vanadium.
8. :mod:`.diffraction`: the diffraction of a La2Ni7 crystal, in Q.
9. :mod:`.diffraction_scan`: the same crystal turned, angle by angle, from the beam of 8.
10. :mod:`.powder_magnon`: S(Q, E) of a powder of a magnon.

:mod:`.sample_runs` is what 7 to 10 share, the reduction of a run split at the sample; it
is not a page.
"""

# the modules of the pages, in the order above, with the folder of docs/instruments/let/figures/
# the files its page shows go to: pixi run docs-diagnostics runs them one after the other
PAGES: tuple[tuple[str, str], ...] = (
    ("overview", "overview"),
    ("source", "source"),
    ("choppers", "choppers"),
    ("time_distance", "time-distance"),
    ("neutrons_on_sample", "neutrons-on-sample"),
    ("masked_source", "masked-source"),
    ("elastic_resolution", "elastic-resolution"),
    ("diffraction", "diffraction"),
    ("diffraction_scan", "diffraction-scan"),
    ("powder_magnon", "powder-magnon"),
)
