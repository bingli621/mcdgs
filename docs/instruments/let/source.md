# Source

The diagnostic
[`mcdgs.diagnostics.let.source`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/let/source.py)
compares McStas and [tof](../../how-to/simulate-the-choppers-with-tof.md) at the entrance of the
shutter, the first optics of LET. Nothing stands between the moderator and that point, so the two
should see the same pulse there.

Both draw it from the same table: the McStas table of the hydrogen moderator of ISIS target
station 2 for LET, an MCNP tally of the neutrons leaving it, per energy and emission time. McStas
draws each neutron from it with `Commodus_I3`. tof has no pulse of ISIS, so
[`mcdgs.tof.isis`](../../reference/tof.md) reads the same table and gives tof the distribution
`Commodus_I3` draws from: each energy bin of the band by its intensity, its own time profile, and
the energies within it as McStas draws them.

## The setup

The instrument is a section of `LET`, cut right after its source, with a monitor added:

| Component | What it is |
| --------- | ---------- |
| `origin` | The origin, the moderator face. |
| `source` | The source of `LET` with its table. Its mask is off, so it emits as `Commodus_I3`, aimed at the entrance of the shutter. Its band is that of `LET`: by default the widest, 0.1 to 10 Å, or `ei / de` to `ei * de`. |
| `source_monitor` | A `Monitor_nD` that is the entrance of the shutter, 1.68 m from the moderator, 40 mm wide and 90 mm high: the focusing rectangle of the source. |

The monitor records one 2D map of time against wavelength. Its wavelength axis is the band, in
100 bins. Its time axis runs from the fastest neutron of the band, leaving at once, to the
slowest, leaving 3.2 ms late, in bins of 20 µs: the moderator emits 99.9 % of its neutrons within
3.2 ms. The monitor has `restore_neutron=1`, so it does not change the beam.

The section has control parameters of its own, `SourceCtrlParams`, with `ei` and `de`, which set the
band of the source. Their defaults are those of `LET`: `de` `None`, the widest band. The McStas
instrument parameters include the frequency and delay of all seven choppers, although none of them
is in the section: the source uses them when its mask is on.

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/let/source.py:instrument"
```
<!-- fmt:on -->

The added monitor is `shutter_monitor`, which
[Neutrons on sample](neutrons-on-sample.md) uses too:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/instruments/let/monitors.py:shutter_monitor"
```
<!-- fmt:on -->

## Running both models

The same object runs in McStas and in tof. McStasScript writes the instrument file,
and McStas runs it and saves the monitor in its run folder:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/let/source.py:run_mcstas"
```
<!-- fmt:on -->

tof builds its model from the same components: the source becomes a tof source of the
pulse of its table, at 10 Hz, at the moderator face, where McStas emits its neutrons; the
`Monitor_nD` becomes a detector named `source_monitor`, 1.68 m on. `read_mcstas_maps` reads the
map of McStas in n/s per bin and `read_tof_maps` counts the tof neutrons on the same bins:

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/let/source.py:run_tof"
```
<!-- fmt:on -->

## Counts, intensity and error bars

McStas sets the weights of its rays itself; each tof neutron has weight 1. tof takes its weight
from McStas: the scale, the McStas total over the tof total, is the intensity each tof neutron
stands for. Scaled, tof has the level of McStas, and the shape in time and wavelength of its own
model: the comparison is of shapes, not of absolute flux. A bin of $N$ neutrons has the Poisson
error $\sqrt{N}$. [Source of T-Rex](../trex/source.md#counts-and-intensity) explains both in full.

The intensities of `Commodus_I3` are per µA of proton current, `beamcurrent` = 1: the figures
give n/s at 1 µA.

## The figures

`main` runs both models with the same seed, 1e6 neutrons in each, reads each monitor on the same
bins, and uses the functions of
[`mcdgs.diagnostics.compare`](../../reference/diagnostics.md#mcdgs.diagnostics.compare) to scale
tof, print the means and draw the figure. Run as a module, it makes two figures,
`let_source.png`, over the band of `LET` at its defaults, and `let_source_de_1.1.png`, over that
of ISIS_LET.instr, in `mcdgs_workspace/LET/results/let_source/`, or in the folder given with
`--out`. Each has two rows:

- **Top:** the time and wavelength map of McStas and of tof, side by side on one color scale.
- **Bottom:** the wavelength spectrum, summed over time, and the time profile, summed over
  wavelength, of both models on the same axes, with their error bars.

### Over the widest band

![McStas and tof at the entrance of the shutter of LET, from 0.1 to 10 Å: time and wavelength maps, the wavelength spectrum and the time profile](figures/source/let_source.png)

The default of `LET`, `de` `None`: 0.1 to 10 Å, 0.818 to 8180 meV. The total at the entrance of the
shutter is 9.50e8 n/s, so each tof neutron stands for 950 n/s.

| | McStas | tof |
| --- | --- | --- |
| Mean time | 1.358 ms | 1.358 ms |
| Mean wavelength | 2.666 Å | 2.667 Å |

The two models agree within their error bars. The spectrum is highest at the shortest
wavelengths, the epithermal neutrons that the hydrogen moderator has not slowed down, falls to a
minimum near 1.4 Å, and peaks again at 2.5 Å, the cold neutrons, then falls twentyfold by 8 Å. In
time, the short wavelengths arrive first, within 0.2 ms, then each wavelength along the line of
its flight time, with the long tail of the pulse behind it. The table has many energy bins in this
band, which make small steps along the band of the map.

### The band of ISIS_LET.instr

![McStas and tof at the entrance of the shutter of LET, over the band of ei = 3.7 meV with de = 1.1](figures/source/let_source_de_1.1.png)

`de` = 1.1, as ISIS_LET.instr has it, around the default `ei`, 3.7 meV: 3.364 to 4.07 meV, 4.483
to 4.932 Å. The total is 3.60e7 n/s, so each tof neutron stands for 36.0 n/s.

| | McStas | tof |
| --- | --- | --- |
| Mean time | 2.345 ms | 2.344 ms |
| Mean wavelength | 4.698 Å | 4.698 Å |

The two models agree within their error bars here too. A neutron of 4.70 Å flies the 1.68 m in
2.00 ms, so the pulse adds 0.35 ms on average. The moderator emits most at 95 µs, and at half that
or more from 38 to 163 µs; then the pulse decays slowly: half of the neutrons leave within 0.2 ms,
but 1 % after 2 ms. The spectrum falls by a quarter over the band.

The table has two energy bins in this band, which meet at 3.594 meV, 4.771 Å. Each has its own
time profile, and within a bin the time does not depend on the energy: the faint step across the
map at 4.77 Å is where they meet, in both models alike.

The pulse is short against that of the ESS moderator, 2.86 ms long: at half its height or more
it lasts 0.12 ms, though its tail runs on for ms.

The figures need McStas, so they are not made with the site: `pixi run docs-diagnostics` makes
them again, with the other files of the LET pages. To make both yourself, run:

```bash
pixi run python -m mcdgs.diagnostics.let.source
```
