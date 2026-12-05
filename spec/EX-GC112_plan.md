# EX-GC112 plan — is the 2% one-G deficit a finite-momentum effect?

2026-12-05 | EXPLORATORY | Claude | PI go-ahead 13:08 UTC ("go ahead"), on GC111's suggested next step: find where the remaining 2% in the one-G ratio comes from. No cap was named, so the default **2 core-h** applies, with an in-run stop at 1.9. Our construction; not LaViolette's Model G and not Chain Theory.

## Why

GC111 found that 2K₊/K_N levels off at 0.245, about 2% below GR's 1/4, at μ = 0.1 and 0.05. Every stiffness so far is a secant at fixed |q| = 0.02. As Codex noted in the GC108 review, q/μ then rises as μ falls: 0.2 at μ = 0.1 and 0.4 at μ = 0.05. So the secant mixes the q → 0 stiffness with O(q²/μ²) terms. Those come from the induced action's curvature-squared terms, whose coefficients ∝ STr ln M² do not shrink with μ.

The tensor channel sees only the spin-2 part of those terms, while the lapse channel also sees the spin-0 part. So the two channels' finite-q corrections differ, and the secant ratio can sit off 1/4 even when the q → 0 ratio is exact.

## Development check (discarded; L = 16, a = 0.9, μ = 0.05, spectrum A)

| q | K_N | axial K₊ | 2K₊/K_N |
|---|---|---|---|
| 0.02 | 1.8470e-4 | 2.01409e-5 | 0.2181 |
| 0.01 | 1.7713e-4 | 1.96059e-5 | 0.2214 |
| 0.005 | 1.7514e-4 | 1.94685e-5 | 0.2223 |
| 0.0025 | 1.7462e-4 | 1.94364e-5 | 0.2226 |

- **The secants are clean in q².** Successive differences shrink by 3.8–3.9, against 4 for pure q².
- **Precision is adequate down to q = 0.0025.**
- **The q-correction at q = 0.02 differs between channels.** Richardson extrapolation to q = 0 shows K_N's secant is 5.9% high and K₊'s 3.7% high. So the q → 0 ratio is 2.1% above the q = 0.02 ratio.
- (L = 16 is not grid-converged in absolute terms; GC110 needs L ≥ 28. The q-correction fractions are long-wavelength physics and should carry over.)

## Forecast (made before the run)

Applying those fractions to GC111's converged L = 28 secants at μ = 0.05:
- **K_N(q → 0) ≈ 1.558e-4.** Codex's continuum Sakharov value 0.0621545 μ² = 1.5539e-4, so +0.3%.
- **K₊(q → 0) ≈ 1.949e-5.** Continuum 0.00776931 μ² = 1.9423e-5, so +0.4%.
- **2K₊/K_N(q → 0) ≈ 0.2502.**

If this holds, the 2% "plateau" is entirely the finite-momentum secant. The balanced lattice vacuum then reproduces the continuum covariant Sakharov action, which has one G, to well under 1% at μ = 0.05.

## Method

- **Engine unchanged.** `exgc108.respEw` (GC106 Whitney engine, mapped grid a = 0.9), spectrum A, weights (+1, +1, −2).
- **Responses:**
  - the temporal invariant probes (Π_xx, Π_xx+yy, Π_xy) with q along t, which give axial K₊ and K× and every channel's K_t;
  - the lapse response with q along x;
  - for speeds, the three GC109 spatial channels.
- **Jobs, in priority order (essentials first):**
  1. μ = 0.05, L = 28: temporal and lapse at q = 0.005 and 0.0025. Uniform and q = 0.02 are reused from GC111's records.
  2. μ = 0.05, L = 28: spatial channels at q = 0.005.
  3. μ = 0.05, L = 24: temporal and lapse at q = 0.0025, for a grid check. The rest is reused from GC111.
  4. μ = 0.1, L = 20 (a = 0.9): uniform, then temporal and lapse at q = 0.02, 0.01 and 0.005.
- **Extrapolation.** Richardson in q²: K₀ = (4K(q/2) − K(q))/3, applied to the two smallest q at each mass. Speeds at q → 0 use K_t and K_s at q = 0.02 and 0.005: K₀ = (16K(0.005) − K(0.02))/15.
- **Files.** `src/exgc112.py` (run), `src/exgc112_score.py`, and `src/exgc112_recompute.py`. The recompute fits K(q) = K₀ + b q² + c q⁴ by least squares over all q, with weights solved afresh, and compares the result with the Richardson extrapolation.

## Scored predictions

| | Prediction | Role |
|---|---|---|
| S1 | **Sound.** (a) Imaginary parts ≤ 1e-12. (b) At μ = 0.05, the Richardson extrapolation (0.005, 0.0025) and the extrapolation from (0.02, 0.005) give the same K₊ and K_N within 0.3%, so the secant is q²-clean. (c) At μ = 0.05, the q → 0 K₊ and K_N at L = 24 and L = 28 agree within 0.3%. | the extrapolation and the grid |
| P1 | **One G at q → 0 (μ = 0.05).** 2K₊/K_N = 0.250 ± 0.003. | the headline: is the 2% a finite-q effect? |
| P2 | **Continuum normalisation (μ = 0.05).** K₊, K× and K_N at q → 0 are each within 1.5% of Codex's continuum values (0.00776931 μ² for both tensors, 0.0621545 μ² for K_N). | the lattice reproduces the covariant Sakharov action |
| P3 | **Order of limits (μ = 0.1).** At q → 0: 2K₊/K_N = 0.250 ± 0.005, and K₊, K×, K_N each within 3% of continuum. | the agreement is not special to μ = 0.05 |
| P4 | **Light cone at q → 0 (μ = 0.05).** All three off-axis speeds are within 0.5% of 1. | isotropy in the limit |

**Priors:**
- S1: high.
- P1, P2: moderate to high, from the development check.
- P3: moderate; lattice corrections are larger at μ = 0.1.
- P4: moderate; the spatial q-corrections were not checked in development.

**Reported, not scored:**
- the q⁴ coefficients and the tensor/lapse difference in them;
- secant one-G at each q;
- K× against K₊ at q → 0.

## Frozen interpretation

- **P1 and P2 pass.** The 2% deficit was the finite-momentum secant, not a property of the vacuum. At μ = 0.05 the balanced counted vacuum's induced action matches the continuum covariant Sakharov action, with one G, in absolute normalisation and in the tested channels.
  - Next: the lapse–shift gauge (Ward) identity in the balanced sea, then a Lorentzian check.
- **P1 passes and P2 fails.** One G holds, but the absolute stiffness differs from the heat-kernel value. Either the benchmark or the lattice vertex normalisation needs a second look.
- **P1 fails.** A real residual from 1/4 remains at q → 0. Report its size. The continuum covariance question stays open.
- **P3 fails with P1 passing.** Lattice corrections at μ = 0.1 are larger than 3%. Report them.
- **S1 fails.** Fix before reading.

## Budget

- Measured cost under 4-way load (GC111): about 116 s per response at L = 28, 63 s at L = 24, and about 30 s at L = 20.
- Job 1: 24 responses, about 0.77 core-h.
- Job 2: 9 responses, about 0.29 core-h.
- Job 3: 12 responses, about 0.21 core-h.
- Job 4: 48 responses, about 0.40 core-h.
- Total about 1.67 core-h.
- **Cap 2 core-h**, with an in-run stop at 1.9. Jobs run in priority order, so if the stop is hit, μ = 0.1 pieces are reported unscored.
- Development so far: about 0.03 core-h.

## Limits

- Spectrum A only. Euclidean only. Centre placement only.
- Continuum values are Codex's heat-kernel benchmark, which this study does not recompute.
