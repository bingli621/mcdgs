# Elastic resolution

`LETElasticResolution`, in
[`mcdgs.diagnostics.let.elastic_resolution`](https://github.com/bingli621/mcdgs/blob/main/src/mcdgs/diagnostics/let/elastic_resolution.py),
puts the vanadium tube of LET_vanad.instr on `sample_pos` and reduces every neutron that reaches
the banana to its energy transfer E = Ei − Ef. Vanadium scatters incoherently and elastically, so
every neutron it scatters has E = 0. The line it gives is the energy resolution of LET, one for
each of the 6 sub-pulses. Anything away from the line would come from the instrument or the
reduction, not from the sample. It follows
[Elastic resolution (short wavelength) of CSPEC](../cspec/elastic-resolution-incoherent-short.md)
and [of T-Rex](../trex/elastic-resolution-incoherent-short.md), with one change: the sub-pulses
of LET span a factor of 50 in Ei, so each has energy bins of its own.

The reduction is that of [Diffraction (single-crystal)](diffraction.md#the-reduction). The parts
the instruments share are in
[`mcdgs.diagnostics.elastic_resolution`](../../reference/diagnostics.md).

## The setup

`LETElasticResolution` is `LET` with `vanadium_tube` on `sample_pos` and the banana detector. Its
control parameters are the defaults: `ei` = 3.7 meV in the high-flux mode, `res` = HF, with the
[masked source](masked-source.md). The choppers turn, so the beam on the sample is a train of 6
sub-pulses, from 45.9 to 0.86 meV.

| | |
| - | - |
| Sample | the vanadium tube of LET_vanad.instr, `Incoherent`: a hollow cylinder 24 mm across and 4 mm high, with walls 0.25 mm thick |
| Cross-sections | those of vanadium, the defaults of `Incoherent`: 5.08 b absorption at 2200 m/s, 5.08 b incoherent, 13.827 Å³ per atom |
| Scattering | elastic, in every direction, as in LET_vanad.instr: no focusing window; 20 % of the neutrons made to scatter (`p_interact=0.2`) |
| The direct beam | absorbed by the tube, every neutron it does not scatter: the banana runs through 0°, and LET has no beamstop |
| Detector | the banana, 3.5 m from the sample, from −40° to 140°, 4 m high, 295 by 136 pixels |

<!-- fmt:off -->
```python
--8<-- "src/mcdgs/diagnostics/let/elastic_resolution.py:instrument"
```
<!-- fmt:on -->

## Two runs, split at the sample

`simulate` runs McStas in the two parts of
[Diffraction (single-crystal)](diffraction.md#two-runs-split-at-the-sample):

1. **From the source to `sample_pos`**, with 1e9 rays from the masked source, in 6 minutes.
2. **From that beam through `sample_monitor` and the tube to the banana**, in a few seconds.
   23,694 neutrons reach the banana, on 17,875 pixels, at $2\theta$ from 0.6° to 139.7°.

The tube is thin and scatters in every direction, so few neutrons reach the banana: 710 to
9,940 for each sub-pulse. The lines below are noisy for this reason, and most of all for
sub-pulse 0, with 1,206.

## The reduction

1. **The sub-pulses.** `subpulse_timing`, of `sample_runs`, finds the 6 sub-pulses at
   `sample_monitor`, just before the sample. The Ei of each comes from its flight from the
   source, leaving it at `pha_offset`, as on
   [Neutrons on sample](neutrons-on-sample.md). Together they bring 6.4 × 10⁴ n/s to
   `sample_monitor`.
2. **The pixels.** `read_detector` reads the neutrons of the banana, by pixel. Every pixel is
   kept, also those no neutron reached: the tube absorbs the direct beam. `pixel_solid_angle`
   gives the solid angle of each; the 40,120 pixels cover 3.12 sr.
3. **The windows.** `events_to_q_and_energy` gives each pixel and sub-pulse the arrival window
   of `arrival_window`, from −0.8 Ei to 0.8 Ei. A neutron inside the window of a sub-pulse takes
   its Ei and its time at the sample, and `QE_GRAPH` gives its energy transfer.
4. **The normalization.** `normalized_events` divides each neutron by the solid angle of its
   pixel and by the intensity of its sub-pulse at `sample_monitor`.
5. **The spectra.** `energy_spectra` sums the neutrons of each sub-pulse into bins of E, divides
   each by its $k_f/k_i = \sqrt{E_f/E_i}$, and divides by the solid angle of all the pixels, as
   on [T-Rex](../trex/elastic-resolution-incoherent-short.md#the-reduction): S(E) averaged over
   the detector, per neutron at `sample_monitor`, per steradian and per meV.

**Energy bins of each sub-pulse.** On CSPEC and T-Rex every sub-pulse has the same bins. The Ei
of LET run from 45.9 to 0.86 meV, and the line of each is a few percent of its Ei wide: one set
of bins fine enough for the line at 0.86 meV, 0.014 meV wide, would cut the arrival window of
45.9 meV, ±37 meV, into tens of thousands of bins. `energy_bins` gives each sub-pulse its own:
from minus to plus its arrival window, 0.8 Ei rounded up to a whole meV, in bins of about 0.25 %
of its Ei (`STEP_FRACTION`), so that every line spans about the same number of bins. Sub-pulse 0
has so few neutrons that its line breaks up on such bins, so it has bins of 1 % of its Ei,
0.46 meV (`HIGHEST_STEP_FRACTION`). The S(Q, E) maps keep bins of E close to these, over a
range of their own (see [S(Q, E)](#sq-e)).

## The elastic lines

`plot_lines` draws the line of each sub-pulse on its own panel, from the highest Ei to the
lowest, within 5 FWHM of its center, each bin a point with its error. The red line is the
Gaussian of `fit_elastic_lines`, as on
[T-Rex](../trex/elastic-resolution-incoherent-short.md#the-gaussian-fits): fitted against Ef to
the core of the line, the bins of at least 20 % of the highest.

![The elastic line of each of the 6 sub-pulses of LET, from vanadium, on a panel of its own, from 45.9 meV to 0.86 meV, the bins as points with their errors and the Gaussian fit as a red line](figures/elastic-resolution/let_elastic_resolution.png)

- **Sub-pulses 1 and 2, at 9.0 and 3.7 meV, are not Gaussian.** Both have a tail on the
  energy-gain side, E < 0, which the Gaussian misses: down to about −0.5 meV for sub-pulse 1,
  about twice its FWHM below the center, and −0.15 meV for sub-pulse 2. On the energy-loss side the
  line falls at least as fast as the Gaussian. Over the core, $\chi^2$ per degree of freedom is
  2.2 for both.
- **Sub-pulses 3 to 5, at 2.0, 1.3 and 0.86 meV, are close to Gaussian** within their errors,
  with perhaps a hint of the same tail at sub-pulse 3. They have fewer neutrons, 3,366 to 710, so a tail
  as weak as that of sub-pulses 1 and 2 would be hard to see.
- **Sub-pulse 0, at 45.9 meV, has too few neutrons** to show its shape. Its Gaussian is centered
  at an Ef 0.76 meV, 1.7 %, below its Ei; every other center lies within 0.010 meV of its Ei,
  under 0.3 % of it.

The FWHM below is that of the Gaussian, so of the core of the line, and leaves the tail out.
`analyze` prints the table:

--8<-- "docs/instruments/let/figures/elastic-resolution/let_elastic_resolution_lines.txt"

## S(Q, E)

`plot_maps` draws S(Q, E) of each sub-pulse with `q_e_maps`, normalized by the coverage of each
bin, on a panel of its own. Every map spans the same range, that of sub-pulse 0, so that they can
be compared, as on CSPEC: in E its arrival window rounded up to a whole meV, −37 to 37 meV, and
in |Q| from 0 to the largest |Q| it reaches, rounded up, 11 Å⁻¹, in bins of 0.05 Å⁻¹. Each keeps
bins of E close to those of its spectrum, as many as divide that range evenly. Each map has a
color scale of its own, turbo from 0 to the 99.9th percentile of its bins with neutrons; white
where the sub-pulse cannot reach.

![S(Q, E) of vanadium in each of the 6 sub-pulses of LET, |Q| across and E up, all over the range of the highest Ei, each on a color scale of its own: one flat line at E = 0 across the coverage of each sub-pulse, which shrinks towards the origin as Ei falls](figures/elastic-resolution/let_elastic_resolution_sqe.png)

The coverage of each sub-pulse shrinks with its Ei, from ±37 meV and 10 Å⁻¹ for sub-pulse 0 to
±0.69 meV and 1.5 Å⁻¹ for sub-pulse 5, a sliver in the corner of its map. Each map is one flat
line at E = 0, across all the |Q| its sub-pulse reaches, and nothing else over the rest of its
window. Vanadium scatters the same at every |Q|, so the line has no
structure in |Q| beyond the noise. The coverage is that of the banana, $2\theta$ from 0.6° to
139.7°: on the line, up to $\lvert Q \rvert = 2 k_i \sin 69.85°$, 8.8 Å⁻¹ for sub-pulse 0 and
1.2 Å⁻¹ for sub-pulse 5. Each line is 6 to 12 bins of E high, its FWHM over bins of about
0.25 % of Ei; on the common scale of ±37 meV, only the line of sub-pulse 0 is more than a thin
stripe. The [elastic lines](#the-elastic-lines) show their shapes.

## Resolution against Ei

`plot_resolution` draws the FWHM of each sub-pulse, the FWHM as a fraction of Ei, and the
intensity of each sub-pulse at `sample_monitor`, against Ei on a log scale.

![The FWHM of the elastic line of each sub-pulse against Ei, on log scales, the FWHM as a fraction of Ei, and the flux of each sub-pulse at sample_monitor](figures/elastic-resolution/let_elastic_resolution_resolution.png)

The FWHM grows from 0.014 meV at 0.86 meV to 2.1 meV at 45.9 meV, from 1.7 % to 4.6 % of Ei. A
straight line through the six points on log scales, weighted by their errors, gives
$\text{FWHM} \propto E_i^{1.30}$; through the four of 0.86 to 3.7 meV, $E_i^{1.22}$.

If every term of the width were a fixed spread of time, such as how long the choppers are
open, the FWHM would grow as $E_i^{3/2}$:

$$
\delta E \approx \frac{2 E_i v}{L}\,\delta t, \qquad v \propto \sqrt{E_i}, \qquad \text{so} \qquad \text{FWHM} \propto E_i^{3/2}, \quad \frac{\text{FWHM}}{E_i} \propto \sqrt{E_i}.
$$

LET grows more slowly. Two terms would do it, though this run does not separate them: where in
the 24 mm tube a neutron scatters gives a fixed spread of path, so a fixed fraction of Ei,
$\text{FWHM} \propto E_i$; and the pulse of the moderator is longer at long wavelength, so it
adds the most at low Ei. A model of the terms, as
[Elastic resolution model](../trex/elastic-resolution-model.md) has for T-Rex, would tell.

The intensity at `sample_monitor` peaks at sub-pulse 1, 9.0 meV, with 2.6 × 10⁴ n/s, and falls
on both sides: to 2.4 × 10³ n/s at 0.86 meV and 3.5 × 10³ n/s at 45.9 meV.

## Making the figures

The figures need McStas, so they are not made with the site. To run McStas and make them, run:

```bash
pixi run python -c "from mcdgs.diagnostics.let.elastic_resolution import main; main()"
```

`main` runs the beam at `sample_pos`, 1e9 rays from the masked source with seed 1, if it is not
there yet, then the part from it with seed 2, then `analyze`, which prints the table and writes
`let_elastic_resolution.png`, `let_elastic_resolution_sqe.png`,
`let_elastic_resolution_resolution.png` and `let_elastic_resolution_lines.txt` to
`mcdgs_workspace/LET/results/let_elastic_resolution/`, or to the folder given as `out`. Running the
module, as `pixi run docs-diagnostics` does, only reduces the runs again, without McStas; with
`--simulate`, it runs `main`, McStas first:

```bash
pixi run python -m mcdgs.diagnostics.let.elastic_resolution
```
