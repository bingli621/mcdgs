"""Setups that study one part of an instrument, such as a section of it with extra monitors.

They build on the instruments, mcstas/, tof/, reduction/ and measurement/, and nothing else in mcdgs
imports them. One package per instrument, as in instruments/. The modules share :mod:`.compare`,
which puts two time and wavelength maps of a monitor side by side and draws them, and :mod:`.cli`,
their command line and files. The other modules here, such as :mod:`.elastic_resolution` and
:mod:`.powder_magnon`, draw what the diagnostics of a page measure, for any instrument.
"""
