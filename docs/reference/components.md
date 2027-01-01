# Components

One dataclass per McStas component. The fields are the McStas parameters, so the
[McStas component manual](https://www.mcstas.org/download/components/) is the reference for what
each one does. The choppers also hold `Disk`, the design of a disk an instrument builds a
chopper from, `ChopperTiming`, how a chopper turns or where it is parked, and the functions that
make the choppers of an instrument and their instrument parameters from them.

::: mcdgs.core.components.base

::: mcdgs.core.components.sources.ess

::: mcdgs.core.components.sources.isis

::: mcdgs.core.components.sources.ess_masked

::: mcdgs.core.components.sources.isis_masked

::: mcdgs.core.components.sources.chopper_train

::: mcdgs.core.components.optics

::: mcdgs.core.components.choppers

::: mcdgs.core.components.monitors

::: mcdgs.core.components.samples.crystal

::: mcdgs.core.components.samples.powder

::: mcdgs.core.components.samples.phonon

::: mcdgs.core.components.samples.magnon

::: mcdgs.core.components.samples.incoherent

::: mcdgs.core.components.samples.iso_sqw

::: mcdgs.core.components.misc
