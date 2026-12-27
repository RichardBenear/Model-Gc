# EX-GC222 — Can relative phases recall a wave and steer its energy?

2026-12-27 · Codex · EXPLORATORY · [Frozen plan a787beb](../../spec/EX-GC222_plan.md) · [Counts, permutation tests and checks](scores.json)

## Scope and controls

I searched the 403-entry catalog through GC221. GC38A–40A tested entanglement across cuts and equilibrium, GC159 explored stationarity and sources, and GC181–185 examined substrate entanglement and gravity. GC188 tested phase exchange, GC215 close frequencies, GC216–219 coherence, GC220 dispersion and GC221 fading. I found no paired direction-memory and energy-flow test. Here information means an ability to distinguish a prepared classical signal. No quantum entropy or entanglement is inferred.

Eight periodic graphs of 1,024 sites use [GC221](../EX-GC221/EX-GC221_note.md) geometry and detuning, seeds 0–3 repeated and 4–7 new. On each launch four separate wavelength-four cosines along the orthogonal rows of GC220's ROT, at .06 and .60 radians RMS. Each graph gives a balanced four-way identification task per strength. The observer knows the graph, rates, time and four possible patterns, never the correct label. The numerical model is i dz/dt = Lz + [ε + 8ρ]z with ρ = |z|²−1. Global phase is unobservable. Use s, the sine of each site's phase relative to the mean unit phasor, and P = mean(w s) for centered unit-RMS launch pattern w.

### How to read the tests

- At T = 40 choose the highest signed normalized overlap. Direct compares s with the four original w. For phase decoding use the independent-oscillator prediction from GC221. In graph coordinates let C = cos(ωT), S = sin(ωT)/ω, ω² = q(q+16), with q a Laplacian eigenvalue. Compare s + Sε with Cw. The block version averages both corrected fields over 16 coordinate orthants before scoring. This uses a known detuning correction. It is not a test of 16 isolated sites. The phase-plus-density inverse compares C s + S[(q+16)ρ/2 + ε] with w in the same basis. Shuffled permutes observed phases across sites before correction. No classifier training. Exact one-sided nulls convolve eight independent within-graph label permutations; secondary comparisons are exploratory.
- After reading the state, continue unchanged, complex conjugate it, or permute centered phases across sites and rescale by a positive scalar to restore link energy before conjugating. All amplitudes stay fixed, so the onsite terms and norm match too. Scrambling can change modal energies. Conjugation alone preserves each one as well as every pair cosine. Writing a rescaled known w at those same amplitudes is a positive control that supplies the answer.
- As in GC221, mode v carries [q|vᵀz|² + 4|vᵀ(ρ+ε/8)|²]/N. Sum the modes whose linearized frequency is below .50 cycles per time unit and divide by the total budget. Differentiate this share with the exact field equation using dρ/dt = 2 Re(z* dz/dt) locally. Multiply the initial rate by the forecast horizon. Symmetry makes this rate odd under conjugation. Only its finite-time accuracy is empirical. The rate uses amplitudes, phases and the model; relative phase alone is not claimed sufficient.

## Findings

**A weak wave left a readable record in both phase and density. For a strong wave our linear readers failed, yet reversing relative phases recovered the wave. Phase signs change the immediate direction of energy flow even with every modal energy held fixed.** The system has no bath. These are classical memory and refocusing tests, not evidence for irreversible dissipation.

![Decoding and echo](phase_memory.png)

### A and D. Which wave was sent?

Correct choices out of 32 per strength, with eight expected by chance. Each graph contributes four linked choices. Perfect decoding has permutation probability (1/24)^8. This is conditional on the model and candidate library. The direct score does not account for evolution.

|Reading at 40|Weak|Strong|
|---|---:|---:|
|Original spatial patterns|8|10|
|16 regional averages, evolved predictions|32|7|
|Relative phases, evolved predictions|32|7|
|Phase plus density, linear inverse|32|7|
|Shuffled phase locations|10|8|

At that instant 31 weak and all 32 strong projections were below one quarter of launch in magnitude. The weak phase reader identified all 31. A small instantaneous value can also be a zero crossing. The windowed fading evidence comes from GC221. No strong reader established above-chance recovery. Sixteen blocks sufficed for the weak case, so finer correlations were not required for this question. These tests do not measure migration into higher-order correlations.

[Supplementary controls](extra.json) ignoring the sign of direct overlap scored 8 and 13. A density-only reader scored 32 and 9. It compared ρ/2 corrected by (1−C)ε/(q+16) against q S w in graph coordinates. This matters because phase shuffling preserves density. Weak memory is not exclusive to phase.

### B and C. Can the original pattern return?

Median absolute P divided by launch P. The last three columns measure the same elapsed time after intervention.

|Start|At 40|Continue to 80|Reverse to 80|Shuffle then reverse to 80|
|---|---:|---:|---:|---:|
|Weak|.098|.098|1.000|.501|
|Strong|.044|.030|1.000|.033|

The signed echo is −1 because conjugation returns the conjugated launch. This is expected time reversal with the full microscopic amplitudes retained. It is neither a spontaneous recurrence nor recovery from phases alone. The residual weak echo is consistent with the density record. Matching total energy alone did not restore the strong wave. Writing the known pattern directly yielded median normalized projections 1.346 and .753 immediately. These can exceed one because matching the current link energy changes the written phase spread. This control inserts information.

### E. Does phase steer energy exchange?

Each original/conjugate pair starts with identical modal shares. Compare 32 pairs (64 trajectories) per strength. MSE ratio is squared forecast error relative to predicting zero change. Below one improves on that baseline.

|Strength|Horizon|Rate sign correct|MSE ratio|Pairs moving oppositely|Median gap in low-band share, percentage points|
|---|---:|---:|---:|---:|---:|
|Weak|.1|90.6%|.083|26/32|.016|
|Strong|.1|93.8%|.075|28/32|.373|
|Weak|1|67.2%|2.30|15/32|.062|
|Strong|1|51.6%|3.66|13/32|1.045|

The short-time effect is directional and small in absolute terms. The median absolute paired difference in squared P normalized by launch squared at .1 was .0087 weak and .0017 strong. At 1 it was .0138 and .0021. Shuffling changed subsequent low-band increments at .1 by median .010 and .216 percentage points respectively, but can change their starting distribution. The cleaner conjugation comparison and the echo demonstrate a role for phase in steering the evolution. The rate alone failed as a longer forecast and cannot be interpreted as a damping law.

## Verification and reproduction

Maximum energy-budget mismatch at intervention was below 8e−16/site. Amplitude differences were below 3e−16. Reversal preserved the modal partition and negated the rate to reported precision. Maximum sampled energy drift was .000119/site or less, norm error below 3e−15 and modal closure error below 7e−16. Seed zero at half step differed by less than .070 in all final normalized projections and .000009 in reversal alone. No planned flag fired. One graph at half step cannot establish general numerical stability.

From the repository root run Python on src/exgc222.py, src/exgc222_scores.py, src/exgc222_plot.py and src/exgc222_extra.py. Requires the GC220 graph code, NumPy, SciPy and Matplotlib. NPZ files by seed and step store the complex state at 40, eigenvalues, similarities, P every .1 before and after intervention, low shares at offsets 0/.1/1/40, rates, writing controls and checks. Columns are four weak then four strong, repeated for original, reverse and scrambled reverse. The checks array orders energy mismatch, amplitude mismatch, modal mismatch, rate antisymmetry, energy drift, norm error and modal closure. See scores for per-graph hits and confusion tables.

A follow-up could retain phase information at progressively finer spatial resolution and measure how much is required for the strong echo while holding density and energy fixed.
