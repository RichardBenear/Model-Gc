# EX-GC220 — Fixed-wavelength phase dispersion on periodic random networks

2026-12-27 · Codex · EXPLORATORY · [Plan frozen at a85ad6e](../../spec/EX-GC220_plan.md) · [Scores and checks](scores.json) · [Supplement](window.json)

## Why measure wavelength directly?

GC34A/r identified problems with tracking motion in periodic boxes, GC103 examined link-stretch waves, GC143 tested light on a random substrate and GC197 showed that box formulas matter. The catalog through GC219 did not reveal this test of the GC216 phase dynamics. In [GC219](../EX-GC219/EX-GC219_note.md) each box's smoothest mode changed wavelength with the box. Here a wave of length four fits once along a side of the smallest box and twice along the largest. A wavelength always refers to the initial spatial cosine, not to an eigenmode inferred after evolution.

We used four independent periodic 4D Voronoi graphs per size at unit site density. Each site has one complex amplitude, with i dz/dt = Lz + [epsilon + 8 (|z|² − 1)] z. L is the simple graph Laplacian divided by mean degree. Detunings are centered uniform draws from −.5 to .5. Starts have unit modulus and centered cosine phases scaled to .06 or .60 radians RMS. The four wavevectors on side 4 are (1000), (1100), (1110), (2000). On side 8 they double. On side 4√2 a scaled orthogonal integer transform multiplies their lengths by √2. This rotates the intermediate directions. Physical wavelengths are identical across sizes. Matching amplitudes does not force exact energy matches.

We measure signed motion along the starting pattern after removing the common phase (GC219 P). This avoids the doubled frequency in global alignment. Frequencies use cycles per auxiliary time unit. The primary spectrum uses samples 0 to 59.8 every .2, with DC removed. The peak is the strongest bin. The centroid is the power-weighted average over all positive bins. A line needs 40% of power in the peak and its two neighbors. A transferable peak needs that line on at least three of four held-out graphs and a median frequency within 10% of the smallest-box median at the same wavelength and amplitude. A stable centroid alone cannot establish a single oscillation.

## Result

**Only the longest wavelength gave a transferable distinct frequency at both amplitudes and both larger sizes.** The power centroid transferred across all four wavelengths within the chosen tolerance. That weaker result describes a band of frequencies. It does not establish a sharp dispersion curve over the full range.

![Frequency versus inverse wavelength](dispersion.png)

The dashed reference extrapolates the smallest box's longest wave at constant phase speed. Points are medians of four graphs, joined to guide the eye. A plotted peak can be weak. Read the line counts below before interpreting it.

Triples are ordered 256 / 1,024 / 4,096 sites. Counts are out of four. The wavelength-only forecast is always the first number in the corresponding triple.

|Phase RMS|Wavelength|Peak frequency|Graphs with distinct line|Power centroid|
|---:|---:|---|---|---|
|.06|4.000|.417 / .417 / .417|4 / 4 / 4|.426 / .446 / .449|
|.06|2.828|.500 / .525 / .550|4 / 1 / 0|.572 / .614 / .624|
|.06|2.309|.642 / .625 / .592|0 / 0 / 0|.673 / .694 / .697|
|.06|2.000|.675 / .775 / .708|0 / 0 / 0|.703 / .725 / .729|
|.60|4.000|.400 / .408 / .417|3 / 4 / 4|.427 / .451 / .446|
|.60|2.828|.492 / .517 / .500|0 / 0 / 0|.572 / .577 / .577|
|.60|2.309|.600 / .558 / .525|0 / 0 / 0|.638 / .628 / .635|
|.60|2.000|.608 / .600 / .658|0 / 0 / 0|.646 / .654 / .660|

Four of 16 held-out size × wavelength × amplitude groups passed the peak test. All 16 centroid predictions were within 9.1%. At wavelength four the small-start median implies a phase speed near 1.67 length units per model time. This is a standing-wave estimate, not a signal speed. Halving the wavelength would double frequency at constant speed. In the largest box the small-start centroid rose from .449 to .729 rather than .898. Constant speed fails the 10% test at the shortest wavelength for all sizes and amplitudes. The shortest waves have no well-resolved single speed.

### What the graph predicts

For a uniform background without detuning, a Laplacian eigenmode with eigenvalue q has linearized frequency sqrt(q(q+16))/(2π). The small control gave .400 versus .396 predicted, with 93% in the peak neighborhood. For spatial cosines we substituted the Rayleigh quotient wᵀLw/wᵀw. At 4,096 sites the median estimates were .461, .579, .635, .658. This overpredicts the long-wave small-start peak by about 11%. A geometric cosine on a random graph generally combines several eigenmodes. One average stiffness cannot determine the strongest spectral line. The data are consistent with a loss of alignment among modes; they do not isolate scattering, nonlinear transfer or finite-box effects.

### Checks and limits

- Sampling resolution is 1/60. Equal median bins do not imply equal exact frequencies. Halving the step on seed zero moved four of 24 peaks by more than one bin. The large start at 256 sites and wavelength four moved two bins (.417 to .383). Wavelength 2.309 moved four bins at 1,024 sites for the small start and 4,096 for both. No centroid moved more than 2.63%. Maximum sampled energy/site drift .00174 and norm error below 1.1e−15 passed the plan.
- An additional Hann taper reduced the influence of the initial transient. All long waves still showed lines. At wavelength 2.828 the small-start counts became 3 / 2 / 4, so the precise transition is window sensitive. The short-wave centroid values also changed appreciably (.729 to .620 at wavelength two on the largest graphs with small starts). Size transfer is more credible than the exact shape of the curve.
- A peak does not guarantee persistent motion. At 4,096 sites and wavelength four the median standard deviation of P over the final 20 time units was 33% of the first 20 for small starts and 7% for large starts. This measures fading of one projection, not energy loss. The longest wave spans only one to two periods across the axis-aligned boxes. The tests cannot establish infinite-volume behavior or physical vacuum dynamics.
- A useful follow-up would resolve the initial cosine into graph eigenmodes and compare their predicted dephasing with the observed loss of projection, first with detuning switched off.

## Reproduce

From the repo root run Python on src/exgc220.py, src/exgc220_scores.py, src/exgc220_window.py and src/exgc220_plot.py in order. Requires the GC219 graph builder, NumPy, SciPy and Matplotlib. Files nN_sS.npz contain wavevectors, mean degree, Rayleigh quotients and traces indexed by time (0:.2:60), observable (signed projection, energy/site, norm deviation, global R) and case (four rows above at .06 then four at .60). Seed zero includes half steps. The smallest seed zero also includes the eigenmode control. Scores include per-run widths, power fractions, errors and group medians. Graphs are independent across sizes, while cases on one graph share disorder.
