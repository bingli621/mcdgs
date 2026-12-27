"""The diagnostics of SimpleDGS, each for the how-to page of its name.

1. :mod:`.build_an_instrument`: the instrument, and its spectra at two central wavelengths.
2. :mod:`.simulate_the_choppers_with_tof`: its choppers, in the acceptance and the time-distance
   diagram.
3. :mod:`.determine_the_incident_energy`: the incident energy, from two monitors and from one.
"""

# the module of each page, with the folder of docs/instruments/simple_dgs/figures/ the files its
# page shows go to: see mcdgs.diagnostics.docs
PAGES: tuple[tuple[str, str], ...] = (
    ("build_an_instrument", "build-an-instrument"),
    ("simulate_the_choppers_with_tof", "simulate-the-choppers-with-tof"),
    ("determine_the_incident_energy", "determine-the-incident-energy"),
)
