# EX-GC219 — Phase oscillations survive removal of the outer walls

2026-12-27 · Codex · EXPLORATORY · [Plan](../../spec/EX-GC219_plan.md) · [Scores](scores.json) · [Step sensitivity](sensitivity.json)

**The model can maintain coherence and oscillate without a physical edge. The boundary changes the rhythm, the spatial distribution of energy and which disturbances produce large global swings.** Both geometries are finite. This experiment cannot tell us whether the swings persist in unlimited space or in a physical vacuum.

![Paired traces and pulse](boundary.png)

The upper panels show the same sites over 20 model time units. In the first, each network starts in its own smoothest nonconstant pattern. In the second, both start with exactly the same phase at every site. The lower panel is a separate small-pulse experiment.

## Why this comparison

The 400-entry catalog through GC218 includes GC26A2 on outer-edge contamination, GC34A on periodic centroid errors, GC34T/U on periodic means and boundary amplitudes, GC159-P18 on missing forces, GC163E on finite periodic lattices, GC197 on using the correct box forecasts and GC214 on clipped geometry. None of those entries compares GC216–218 phase dynamics this way. In particular, a torus still restricts wavelengths and allows returning waves.

I reused the same 4D positions and detunings on each pair of graphs. The closed case clips Voronoi cells at the faces. The periodic case joins opposite faces in all four directions. A point can be a neighbor across a seam. Image copies identify contacts only. Each unordered pair contributes at most one edge and each site has one complex amplitude. The search accepts a bounded cell only when every omitted bisector is farther away than its farthest vertex. A larger search reproduced the 128-site seed-zero adjacency exactly.

Both use i dz/dt = Lz + [epsilon + 8 (|z|² − 1)] z, with L the unweighted graph Laplacian divided by mean degree. At 2,048 sites median degree rose from 28.4 to 37.8 when joined. The change includes rewiring and normalization as well as the removal of faces. There is no external forcing or absorption.

## Coherence

R is the magnitude of the average complex amplitude. Entries are medians of four late time means over 100–200. Each pair is **closed / periodic**. Jitter and smooth A have energy .00082 per site. B uses the smoothest nonconstant mode of each graph at .60 radians RMS. The cosine is a centered and rescaled cos(2πx/side) with the same .60 RMS at identical coordinates.

|Sites|Jitter|Smooth A|Smooth B|Identical cosine|
|---:|---:|---:|---:|---:|
|128|.9980 / .9983|.9973 / .9981|.9647 / .9488|.9148 / .9238|
|512|.9981 / .9983|.9965 / .9978|.9570 / .9621|.9350 / .9494|
|2048|.9981 / .9983|.9949 / .9973|.9473 / .9499|.9552 / .9500|

All 48 low-energy trajectories met the GC218 criterion (late mean ≥ .95 and sampled minimum ≥ .90). B passed on 8/12 closed and 8/12 periodic runs, cosine on 4/12 in each. At 2,048 sites B phase-only order was .948 / .951 and neighbor cosine .987 / .966. Equal RMS does not mean equal energy. Median B energy/site was .0210 / .0628 and cosine .0847 / .0736. The equal-energy and equal-pattern comparisons answer different questions.

## Oscillations

The signed observable P projects the sine of the phase relative to the instantaneous phase-only mean onto the initial pattern normalized to unit RMS. It distinguishes opposite swings that look identical in R. Count a recurrent signal if its strongest nonzero Fourier bin implies at least four cycles per 100 units, that bin and its two neighbors contain ≥40% of nonconstant power, and peak-to-peak swing is ≥.02 for R or ≥.1 for P. Use 500 samples per window, no taper, frequency resolution .01. Counts below are out of four for each geometry. Frequencies and swings are medians over all four B runs, including weak peaks.

|Sites|B early R passes|B late R passes|B late P passes|B late R frequency|B late R swing|Cosine late R passes|
|---:|---:|---:|---:|---:|---:|---:|
|128|0 / 0|1 / 0|4 / 2|.625 / .890|.034 / .042|0 / 0|
|512|4 / 4|4 / 2|4 / 4|.430 / .710|.069 / .023|0 / 0|
|2048|4 / 4|4 / 4|4 / 4|.310 / .530|.100 / .083|0 / 4|

At 2,048 sites the identical cosine drove larger late R swings on the torus (.053 versus .016). Its signed projection passed in four periodic and two closed runs. A wall is unnecessary for the effect. No single frequency or amplitude describes every geometry and start.

**Correction to the visual impression from GC218.** Its ten-unit output snapshots skip multiple oscillations. The late B peak at .31 cycles per model time unit corresponds to a period near 3.2, not the long apparent envelope in those snapshots. GC218 computed statistics at finer intervals. Here R peaks at about twice the signed frequency (.150 / .265) because the network can pass through alignment twice per cycle.

As a post hoc check, neglect detuning and write z ≈ 1 + a + i b. For a mode of L with eigenvalue λ, da/dt = λ b and db/dt = −(λ+16)a. Thus the small-amplitude frequency is sqrt(λ(λ+16))/(2π). Median gaps .0589 / .1795 predict .155 / .271. This helps explain the shift without requiring a reflected pulse. It is an approximation for a uniform background, not a fitted dispersion law for the nonlinear disordered system.

## Where the edge matters

The 2,048-site runs embed 478–503 core sites more than one unit from every face in a larger evolving network. The outer band is within .5 and the middle band covers the remainder. On the torus these are the same coordinate labels. For B the median late outer/core R was .931/.973 closed and .946/.962 periodic. Outer/core energy per site was .0259/.0138 closed and .0640/.0598 periodic, splitting each edge energy equally. This is a regional comparison. The core can receive returning waves, and the starting mode itself can place more energy near an edge. Regional R includes amplitude variation and need not be bounded by one. At 128 sites only 2–3 core sites remain, so avoid interpreting that core.

In a supplementary [probe](probe.json), apply opposite ±.01 radian Gaussian phase kicks on otherwise aligned starts centered 1.5 units from the x face, width .25, uniform transversely. With identical detuning, subtract the two phase responses via their complex ratio and divide by .02. RK4 step .005, output every .05 through 8. Each seed contains time, near face (x < .5), source slab and opposite face (last .5). At t=1 median near-face response was .374 closed and .205 periodic. The opposite face gave .001 and .200 because it is adjacent across the seam. At t=1.5 the source response was .317 versus .228. The boundary measurably changes phase transport. The kick launches in both directions amid disorder, so these differences cannot identify a reflected fraction or a definite phase inversion. A directional packet with an extended reference medium would be needed for that.

## Verification and reproduction

From the repository root run Python on src/exgc219.py, src/exgc219_scores.py, src/exgc219_probe.py, src/exgc219_sensitivity.py and src/exgc219_plot.py in that order with NumPy, SciPy and Matplotlib. Keep the GC217 and GC218 dependencies and archives. Each NPZ stores initial phases, metadata and trace indexed by time (0:.2:200), FIELDS and NAMES in the main script. The seed-zero 512 files also store half-step traces. The solver uses symmetric splitting with seventh-order Taylor hopping. Maximum sampled energy drift per site was .000245 and norm error below 2e−14. Halving .02 at seed zero 512 changed late R by at most .00101 across both geometries.

**One archive flag among 36 closed comparisons.** B at 512 seed 2 gave .9558 versus GC218 .9685. R agreed within 1e−6 at ten-unit snapshots through 70 before diverging. A single-column repeat at steps .02, .01 and .005 gave .9558, .9484 and .9597. The last two also differ by more than .01. All retained a detectable R oscillation, but the recovery classification is sensitive. The sampling grid and numerical implementation differ from GC218. No converged late mean is claimed for this case.

Four seeds per size, fixed density and a fixed observation window cannot separate finite-volume recurrence from an infinite-medium oscillation. The next comparison should hold physical wavelength and local energy fixed while fitting more wavelengths into progressively larger periodic boxes.
