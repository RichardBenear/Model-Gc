# EX-GC224 — How reconstruction precision changes with elapsed time

2026-12-27 · Codex · EXPLORATORY · [Frozen forecasts f29dfc4](../../spec/EX-GC224_plan.md) · [Primary scores](scores.json) · [Additional graphs](validation.json)

## What was predicted

I checked 405 catalog entries through [GC223](../EX-GC223/EX-GC223_note.md). GC34F identified a growing instability and GC35C examined long-time numerical constraints. GC39A, GC159 and GC181–184 address entropy, entanglement and geometry. GC215–222 cover close frequencies, phase retention, dephasing, energy transfer and memory. GC223 measured precision at just two times. I found no prior test of a multi-delay reconstruction law for this model.

With exact site amplitudes GC223 found 6 phase bits at both delays for weak launches and 15 then 29 for strong ones. Before new measurements, those two calibration points gave the forecasts

    Weak     B(t) = 6
    Strong   B(t) = 1 + 0.70 t

B is phase bits per site. A b-bit uniform circular quantizer has angular step 2π/2^b. Thus linear growth in bits means an exponentially shrinking allowable rounding step. This is an empirical prediction for a particular refocusing procedure with known graph, detuning, energy and time. It does not specify the information content of the wave.

## Experiment

Use GC223 graphs 0–7, one preselected wavelength-four cosine per graph (seed modulo four), 1,024 sites on each periodic 4D network. All sites start with unit amplitude. Weak and strong refer to RMS phase spreads .06 and .60 radians. The equation is i dz/dt = Lz + [ε + 8(|z|²−1)]z. L is the simple periodic Voronoi graph Laplacian divided by mean degree. Detunings are centered uniform draws.

At every delay, round the phases in the circular mean frame, keep each amplitude, restore the snapshot's link energy by rescaling the rounded pattern, conjugate and evolve for the elapsed time. Direction and amplitude are scored only afterwards. Use the signed GC222 projection onto the launch pattern after accounting for reversal. Require the right direction and projection within 10% of launch, on seven of eight networks at that precision and every finer tested level. The grid is 4–9 for weak and the strong prediction rounded half up ±6, lower limit 3, plus 44. Zero in the files denotes the unrounded control. Missing energy matches count as failures. The experiment searches a neighborhood of the forecast. A threshold touching the grid boundary needs separate scrutiny.

Times 20 and 40 are known calibrations. The other eight are the primary test, including three backcasts below 20 and two extrapolations beyond 40. We also fit 5–25 only and evaluated 30–50; that secondary check includes the already known 40. After the initial short-delay results I added eight new graphs, seeds 8–15, at 30 and 50. These probe specific bit budgets and were not used for fitting or for choosing the primary criteria.

## Stability measurement

Advance a second copy with an initially random, centered phase perturbation of RMS 1e−7. Each unit of time remove the common phase offset, measure complex RMS separation, accumulate its log2 growth relative to 1e−7, then restore the separation to 1e−7 and normalize the norm. This tests forward sensitivity independently of quantization and reversal. Fitting cumulative doublings over the ten sampled delays gives a finite-time growth rate per graph. It differs from the group precision statistic, so agreement in scale is a cross-check, not a mathematical identity. One perturbation direction and a finite horizon do not establish an asymptotic Lyapunov exponent.

## Results

**The linear forecast passed the planned test.** At the eight new times it missed the strong threshold by a mean 0.69 bits and at most 1.5 bits. The weak threshold was six at all ten times. The forecast estimates a group transition, not a guaranteed budget.

![Reconstruction and perturbation growth](law.png)

Left: the line uses seven successes, shading spans six to eight. Right: thin curves show the individual perturbed systems, thick curves the pointwise medians. Cumulative growth sums unit-interval log ratios after renormalization, not the distance between two freely diverging states.

|Delay|Weak measured|Strong forecast|Strong measured|Strong six to eight successes|
|---:|---:|---:|---:|---:|
|5|6|4.5|4|4–4|
|10|6|8|7|6–7|
|15|6|11.5|11|11–11|
|20*|6|15|15|15–16|
|25|6|18.5|19|18–20|
|30|6|22|22|22–23|
|35|6|25.5|27|27–30|
|40*|6|29|29|28–30|
|45|6|32.5|33|33–38|
|50|6|36|37|35–44|

Asterisks mark calibration times. The primary thresholds are inside the consecutive search grids. At 50 the eight-of-eight threshold is only bracketed above 42 and through 44 because 43 was not tested. At late times individual thresholds can be censored by the grid. Six-, seven- and eight-graph fitted slopes are .719, .737 and .869 bits per time unit. The strictest slope is more sensitive to individual trajectories.

The flat 22-bit alternative had 9.75 bits mean absolute error. The two-point logarithmic forecast 15 + 14 log2(t/20) had 4.04 bits error or 2.29 after imposing a physically sensible one-bit floor. The early-only fit B = .76t − .20 missed the five later thresholds by .84 bits on average. None of these comparisons covers all possible functions.

### Transfer to new graphs

At time 30 the 22-bit strong prediction worked on all eight new graphs. At 50, 36 bits worked on six of eight in both sets. Raising the budget to 40 worked on all eight new graphs and seven original ones. At 44 all sixteen passed. Six weak bits worked on every new graph at both times. The validation checked fixed budgets rather than inferring a new threshold.

### Interpreting stability

The median fitted perturbation rate across eight graphs was .728 doublings per unit for strong launches (range .639–.945) and .00046 for weak launches. Compare the strong reconstruction slope .737. The original .70 forecast corresponds to roughly halving the allowable angular step every 1.43 model time units. This agreement is consistent with amplification of rounding errors. The two measurements share trajectories and are not independent evidence of a universal constant.

Microscopic reversibility survived these delays. The need for more precise records indicates reduced practical recoverability with finite measurement precision. We did not measure thermodynamic entropy, quantum information loss or physical time. The scope is one wavelength, graph size, phase quantizer and interaction strength at two launch amplitudes.

## Checks and reproduction

Every exact reversal passed. Across primary, half-step and additional graphs the maximum energy mismatch was below 1e−14 per site, sampled drift below .000094 and final norm error below 4e−15. At half step on seed zero, weak thresholds changed by at most one bit and strong by at most two across 10, 30 and 45. Individual thresholds can shift even when exact controls pass. No planned numerical flag fired.

Run in the repo with NumPy, SciPy, Matplotlib and the earlier graph code:

    python src/exgc224.py
    python src/exgc224_scores.py
    python src/exgc224_plot.py
    python src/exgc224.py --validation
    python src/exgc224_validation.py

Files sSEED_STEP.json contain cumulative weak/strong growth, forward drift and results by delay. Each case maps phase bits to signed recovered fraction and success. Scores include every success count, secondary reliability levels, individual grid thresholds, growth rates and half-step pairs. Same symmetric split schedule as GC223, with dt=.02 and .01 for the check. Drift is sampled each time unit.
