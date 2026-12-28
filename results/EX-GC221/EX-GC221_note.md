# EX-GC221 — Dephasing predicts weak-wave fading. Strong waves also redistribute energy

2026-12-27 · Codex · EXPLORATORY · [Frozen plan 1742a68](../../spec/EX-GC221_plan.md) · [Scores](scores.json) · [Background check](background.json)

**A weak wave can almost disappear from view while the modes carrying it keep essentially the same energy. A strong wave also moves a large fraction of the conserved budget into faster graph modes.** Both effects are possible in this finite classical system. Neither requires an energy sink.

![One paired run](fading.png)

Top panels compare the actual signed wave with independent oscillators. Bottom panels track the full system. The starting set and the low-frequency band overlap and should not be added. The illustration is seed zero, not an ensemble average.

## What changed since GC220

In the catalog through GC220, GC188 considered phase and geometry exchange, GC192 tick phases, GC215 near-frequency pairs, GC216–219 retention, scaling, disturbances and boundaries, and GC220 dispersion. I found no matched test of fading against conserved modal energies. I selected GC220's wavelength four because its peak transferred most reliably. The shorter waves remain untested here.

On each of the same twelve periodic random 4D graphs I replayed the centered unit-RMS cosine w with phase spread .06 or .60 radians. I repeated the full dynamics with site-rate offsets (detuning) removed. I also solved the independent small-motion equations on each graph, with and without those offsets. All comparisons start with the same phase pattern. The independent model is a counterfactual at large amplitude.

## How much of the wave remains?

For each graph divide the standard deviation of the signed projection during [40,60) by that during [0,20), sampled every .2. A value of .33 means one-third of the earlier oscillation strength in that projection. This is not an energy fraction. Entries are medians of four graphs with standard detuning.

|Sites|Weak independent|Weak full|Strong independent|Strong full|
|---:|---:|---:|---:|---:|
|256|.637|.621|.627|.325|
|1024|.247|.260|.278|.142|
|4096|.326|.334|.344|.071|

The weak full and independent traces had correlations of at least .984 on all twelve graphs. Eight weak and all twelve strong full runs fell below the planned .5 ratio. With offsets removed, nine weak runs still faded below .5 and none crossed the 10% redistribution threshold. A single independent mode retained .990–1.007, so the fading of the independent sum comes from modes getting out of step.

## Where the energy went

Changes below are losses of share in percentage points of the total positive budget, initial minus mean over integer snapshots 40 through 59. TV is half the sum of absolute changes over all individual modal shares. It measures net redistribution, not cumulative flow. Each column is a separate median.

|Sites|Weak TV|Weak starting set loss|Weak low band loss|Strong TV|Strong starting set loss|Strong low band loss|
|---:|---:|---:|---:|---:|---:|---:|
|256|22.7|0.65|0.31|54.6|43.3|36.5|
|1024|23.8|1.20|0.10|60.2|47.9|38.3|
|4096|24.5|0.84|0.29|60.0|48.9|37.3|

**The weak detuned case is not pure dephasing.** Individual shares changed materially on every graph. But in a supplemental test with no imposed wave, detuning alone generated median TV of 27.2% at 1024 sites while the low band's loss stayed below 0.1 percentage point in absolute value. Do not subtract this background as if the system were linear. It shows why individual share changes alone cannot explain fading.

Without detuning, weak TV medians were 1.2%, 3.0% and 4.9%. On the largest graphs the weak wave retained .325 versus .347 predicted independently. The strong wave retained .059 versus .347 and lost 38.6 percentage points from the low band. Across all 24 strong runs with or without offsets the low band's loss ranged from 32.7 to 47.3 points. The complementary higher band gained that share. This survives grouping nearby modes and removing the detuning background. The test does not assign an additive fraction of fading to each mechanism.

## Derivation and measurement

Use GC219's mean-degree-normalized Laplacian L and the GC220 equation i dz/dt = Lz + [ε + 8ρ]z with ρ = |z|² − 1. For eigenvector v of eigenvalue q, write W = vᵀw and D = vᵀε. Linearizing z around 1 with real displacement a and imaginary displacement b gives a′ = qb and b′ = −(q+16)a − D in each mode. Thus for initial spread A,

    ω² = q(q+16)
    b(t) = A W cos(ωt) − D sin(ωt)/ω
    P_linear = sum(W b)/N

Use the continuous limit at zero. Each quadratic budget q(a²+b²)+4(2a+D/8)² is constant. The full P is the mean of w times the sine of site phase relative to the mean unit phasor. Its small-displacement limit is the projection above.

For full nonlinear trajectories use the following exact partition per site, from completing the square and orthogonality.

    E_v = [q |vᵀz|² + 4 |vᵀ(ρ+ε/8)|²]/N
    sum E_v = [z* L z + εᵀρ + 4 ρᵀρ]/N + mean(ε²)/16

The constant shift makes shares positive and includes a background that matters especially for weak waves. The starting set takes the largest qW² terms through 80% of their sum. This selection is based on the initial linear phase energy only. The broad low band uses ω/(2π) below .50 cycles per model time, chosen to include the GC220 .417 peak. The numerical band edge was selected during implementation. These labels are linearized frequencies. Nonlinear energy has no unique modal partition. The result measures redistribution in this explicit graph basis, without establishing irreversible heating or a particular microscopic scattering mechanism.

## Checks and reproducibility

The maximum discrepancy between summed modal and direct budgets was 2.0e−15 or less. Maximum sampled drift per site was .000465 or less and norm error below 1e−15. GC220 fading ratios agreed within .00282. Halving the step from .04 on 1024 seed zero changed fading by at most .0065, TV by .034 and band loss by .037, below the .05 flags. Only one graph received this step check. Four seeds per size and 60 auxiliary time units cannot establish asymptotic decay or exclude recurrence.

Run Python on src/exgc221.py, src/exgc221_scores.py, src/exgc221_background.py and src/exgc221_plot.py from the repo root with GC220 and its dependencies available. Each NPZ uses case order weak/strong detuned then weak/strong undetuned. Trace stores P, budget and norm deviation every .2. Bank and band shares are sampled every unit. Initial and late arrays are normalized mode shares. Half-step keys use the half_ prefix. The background control sets the starting phase to zero on all four medium graphs.
