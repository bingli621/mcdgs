"""Setups that study one part of an instrument, such as a section of it with extra monitors.

They build on the instruments, mcstas/, tof/ and reduction/, and nothing else in mcdgs imports
them. One package per instrument, as in instruments/. The modules share :mod:`.compare`, which
puts two time and wavelength maps of a monitor side by side and draws them, :mod:`.drawing`,
which describes and draws any instrument, :mod:`.phase_space`, which reads the rays of a point in
a window of position and divergence, and :mod:`.cli`, their command line and files. The other
modules here, such as :mod:`.elastic_resolution` and :mod:`.powder_magnon`, reduce and draw what
the diagnostics of a page measure, for any instrument.
"""
