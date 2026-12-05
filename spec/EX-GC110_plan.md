# EX-GC110 plan — a quadrature pilot for the balanced lapse stiffness

2026-12-05 | EXPLORATORY | Claude | Richard asked for this plan at 00:31 UTC ("go ahead with the pilot plan"), after Codex's GC109 review. **Not run.** It needs his go-ahead and a cap. This plan requests **3 core-h**, with an in-run stop at 2.8, which is above the 2 core-h default. Our construction; not LaViolette's Model G and not Chain Theory.

## Why

GC109 could not resolve μ = 0.05. The balanced vacuum's lapse stiffness K_N cancels about 4 × 10⁴-fold between flavours, and with the a = 0.8 mapped grid it was still moving at L = 24:

| L | 16 | 20 | 24 |
|---|---|---|---|
| K_N (A, μ = 0.05) | 5.0e-6 | 1.07e-4 | 1.44e-4 |

Spectrum B's K_N even went negative at L = 20.

Codex's review asked for a small pilot whose pass/fail quantity is the balanced K_N itself, for both spectra, comparing stronger mappings, before any direction scan or gauge-identity study. That is this study. It computes only the lapse response.

## The idea being tested: why the grid fails, and which a should fix it

The Brillouin-zone sums are trapezoid sums in u, where p = u − a sin u along each axis. For a periodic analytic integrand, the trapezoid error falls as e^(−dL). Here d is the distance from the real u-axis to the nearest singularity of the mapped integrand.

The nearest singularity is the propagator pole p = ±i m of the lightest flavour, so d solves u − a sin u = i m.
- **Small a.** The map stretches the pole outward: d ≈ m/(1 − a).
- **a close to 1.** The root leaves the imaginary axis, and d shrinks again.
- **So there is a best a.** This is not simply "the more points near p = 0 the better".

Computed for the lightest mass μ = 0.05, which binds for both spectra:

| a | d | predicted change ratio per ΔL = 4 (e^(−4d)) | root |
|---|---|---|---|
| 0.8 | 0.262 | 0.351 | on the imaginary axis, so the error does not oscillate |
| 0.9 | 0.498 | 0.137 | off-axis, so the error may oscillate in sign |
| 0.95 | 0.419 | 0.187 | off-axis |

**Post hoc check on GC109's data.** For A at a = 0.8, the successive changes are 1.02e-4 (L 16 → 20) and 3.7e-5 (20 → 24). Their ratio is 0.36, against the predicted 0.351. Extrapolating geometrically gives K_N ≈ 1.64e-4.

**Development check (lapse only, spectrum A, μ = 0.05, discarded; 0.10 core-h):**

| a | L = 16 | L = 20 |
|---|---|---|
| 0.9 | 1.847e-4 | 1.643e-4 |
| 0.95 | 1.443e-4 | 1.709e-4 |

The a = 0.9 pair extrapolates (ratio 0.137) to about 1.61e-4, consistent with a = 0.8's 1.64e-4. The a = 0.95 values approach from below while a = 0.9's approach from above. An off-axis root allows an error that changes sign as L grows, so two points cannot be extrapolated.

**Codex's other option, an inner/outer split grid, is not included.** On this analysis the mapped grid is already a smooth split, and its accuracy is set by where the pole lands under the map, which this pilot tests directly. A split grid with edges inside the zone would lose the periodic trapezoid's exponential accuracy unless built with care. It stays the fallback if P1–P2 fail.

## Method

- **Engine unchanged.** `exgc108.respEw` (the GC106 Whitney engine on the mapped grid), the lapse family diag(−2, −2, −2, 2), and K_N = Σ w_f [Π_f(q x̂) − Π_f(0)] / q².
- **Spectra.** A: fermions μ, 3μ and a complex boson √5 μ. B: fermions μ, 2μ and a complex boson √(5/2) μ. Weights are +1, +1, −2. Here μ = 0.05, which gives five distinct masses, since the fermion at μ is shared.
- **Grids:**
  - a = 0.8 at L = 20, 24 and 28;
  - a = 0.9 and a = 0.95 at L = 20, 24, 28 and 32;
  - all at |q| = 0.02.
- **Momentum check.** q = 0.01 at a = 0.9, L = 24, 28 and 32. This is the same q/μ (0.4 and 0.2) for both spectra, as Codex asked. Only the q ≠ 0 response is recomputed; the uniform one is shared.
- **Files.** `src/exgc110.py` writes one record per (mass, L, a, q). `src/exgc110_score.py` scores them. `src/exgc110_recompute.py` rebuilds K_N from the records by explicit supertrace sums and refits the convergence ratios.

## Scored predictions

| | Prediction | Role |
|---|---|---|
| S1 | **Sound.** (a) m = 0.05, L = 20, a = 0.8 reproduces GC109's lapse record to ≤ 1e-12 (relative). (b) Imaginary parts ≤ 1e-12. (c) The single-flavour K_N at m = 0.05, L = 32 (a = 0.9 and 0.95) and L = 28 (a = 0.8) agree to ≤ 1e-4 (relative). | the engine and the single-flavour sums |
| P1 | **The error law.** For a = 0.8, the ratio of successive K_N changes, (24 → 28)/(20 → 24), is between 0.30 and 0.40 for both spectra. For B this is prospective. | the grid error is the mapped pole, e^(−dL) |
| P2 | **Convergence.** At a = 0.9, K_N changes from L = 28 → 32 by ≤ 0.3% (A) and ≤ 1% (B). At L = 32, a = 0.9 and a = 0.95 agree within the same bounds. | μ = 0.05 is resolved |
| P3 | **Sign and spectrum scaling.** With P2 passing, the balanced K_N is positive for both spectra, and K_N(A)/K_N(B) is within ±4% of the continuum ratio 3.819 (3.67–3.97). At μ = 0.1 the ratio was 3.876 (GC109, L = 16), and lattice corrections should be smaller at μ = 0.05. | B's negative value in GC109 was grid error; G scales as Sakharov predicts |
| P4 | **The q-dependence is resolved.** At a = 0.9, K_N(q = 0.01)/K_N(q = 0.02) changes by ≤ 0.3% from L = 28 → 32, for both spectra. The ratio itself is reported, not scored. (GC109's single-grid value for A was 0.89.) | separates grid error from genuine q-dependence |

**Priors:**
- S1, P1: high. P1 already matches A's GC109 data.
- P2: moderate to high. Predicted residual at L = 32 is about 1e-8 in K_N (under 0.1% for A).
- P3: moderate. It is the physics claim.
- P4: moderate to high if P2 passes.

**Reported, not scored:**
- K_N for each spectrum. Expected: A about 1.6e-4; B about 4.2e-5 (Codex's continuum target is 4.07e-5).
- The fitted d for a = 0.9 and 0.95.
- K_N/μ², against GC108's 0.066 at μ = 0.1.

## Frozen interpretation

- **P1–P3 pass.** The grid error is understood and fixed. μ = 0.05 can be resolved at a = 0.9, L ≈ 28–32. B's negative K_N was a grid artefact, and the stiffness scales with the spectrum as the continuum predicts.
  - Next: rerun the full GC109 tensor channels at μ = 0.05 with a = 0.9, at L = 28 and 32, to score one G and isotropy. Then the gauge identity.
- **P1 passes, P2 fails.** The error law is right, but L = 32 is not enough. Report the extrapolated values, and size the grid needed.
- **P1 fails.** Something other than the lightest pole limits the sum. Try the inner/outer split before going further.
- **P3 fails with P2 passing.** A real result. Either B's K_N is genuinely negative or small at μ = 0.05, or the spectrum scaling departs from the continuum log. Report it as a limit on the GC108 picture.
- **S1 fails.** Fix before reading.

## Budget

- Measured lapse-only cost: about 18 s (L = 16) and 44 s (L = 20) per flavour, scaling as L⁴. This gives about 92, 172 and 288 s at L = 24, 28 and 32.
- a = 0.8: 5 masses × 3 grids, about 0.43 core-h.
- a = 0.9 and 0.95: 2 × 5 × 4 grids, about 1.66 core-h.
- q = 0.01: 5 × 3 grids, one response each, about 0.38 core-h.
- Total about 2.5 core-h, plus about 10% parallel overhead.
- **Requested cap 3 core-h**, with an in-run stop at 2.8. The largest jobs run first. If the stop is hit, the missing pieces are reported unscored.
- Development so far: 0.10 core-h.

## Limits

- Lapse sector only. The tensor channels, one G and isotropy at μ = 0.05 wait for the follow-up rerun.
- One mass scale, one mapping family.
- Euclidean only, no gauge identity. The bosons are put in by hand, as in GC108.
