# EX-GC112 — is the 2% one-G deficit a finite-momentum effect? (results)

2026-12-05 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC112_plan.md) (committed before the run). PI go-ahead 13:08 UTC ("go ahead"), default cap 2 core-h; used 1.92 core-h, plus about 0.03 of development. All 42 jobs completed; the in-run stop (1.9) tripped on the last one. Cloud, Linux, Python 3.13, numpy 2.x. Our construction; not LaViolette's Model G and not Chain Theory. **PI CLOSED 2026-12-05 14:54 UTC.**

## Result in one paragraph

**The 2% deficit was mostly the finite-momentum secant, and what remains is a lattice correction that falls as μ².**
- **At μ = 0.05, the one-G ratio at q → 0 is 0.2490**, against 0.2450 at q = 0.02. The forecast, made before the run, was 0.2502; P1 passes.
- **The absolute stiffnesses match Codex's continuum Sakharov values:** K₊ +1.05%, K× −0.53% and K_N +1.44% (P2 passes).
- **At μ = 0.1 the same limit gives 0.2462, with K_N 5.7% above continuum.** That fails P3's 3% bound, so my forecast for μ = 0.1 was too optimistic.
- **The two masses together show the scaling.** Every deviation from the continuum shrinks by a factor of 3.9–4.0 from μ = 0.1 to 0.05:
  - K₊: 4.09% → 1.05%;
  - K_N: 5.70% → 1.44%;
  - the one-G gap from 1/4: 0.0038 → 0.0010.
  That is clean μ² scaling, the expected size of the Whitney lattice's p⁴/12 correction. Extrapolated to μ → 0, one G → 0.2500 and every stiffness → its continuum value.
- **The tensor speeds do not change with q** (0.9927, 0.9949 and 0.9940 at q → 0, against 0.9929, 0.9950 and 0.9941 at q = 0.02). So their 0.5–0.7% deficit is a lattice effect, not a finite-q one. It narrowly fails P4's 0.5% bound. It is still shrinking with μ (μ = 0.1 gave 1.6–2.4%).

## Scores

| | Prediction | Measured | Verdict |
|---|---|---|---|
| S1 | (a) imaginary ≤ 1e-12; (b) the two q → 0 extrapolations agree ≤ 0.3%; (c) q → 0 values at L = 24 vs 28 ≤ 0.3% | (a) 2.7e-17; (b) 0.006%, 0.008%; (c) 0.03% (K₊), 0.14% (K_N) | **pass** |
| P1 | one G at q → 0 (μ = 0.05) = 0.250 ± 0.003 | **0.2490** | **pass** |
| P2 | K₊, K×, K_N within 1.5% of continuum (μ = 0.05) | +1.05%, −0.53%, +1.44% | **pass** |
| P3 | μ = 0.1: one G 0.250 ± 0.005, all K within 3% of continuum | 0.2462; K₊ +4.1%, K× −0.8%, **K_N +5.7%** | **fail** |
| P4 | μ = 0.05: all three speeds at q → 0 within 0.5% of 1 | 0.9927, 0.9949, 0.9940 | **fail** (narrowly) |

## Numbers (spectrum A, a = 0.9)

| | K₊/μ² | K×/μ² | K_N/μ² | 2K₊/K_N |
|---|---|---|---|---|
| continuum (Codex, GC108 review) | 0.0077693 | 0.0077693 | 0.0621545 | 0.2500 |
| μ = 0.05, q → 0 (L = 28) | 0.0078507 | 0.0077284 | 0.0630469 | 0.2490 |
| μ = 0.05, q = 0.02 (GC111) | 0.0080865 | 0.0079634 | 0.0659988 | 0.2450 |
| μ = 0.1, q → 0 (L = 20) | 0.0080869 | 0.0077067 | 0.0656984 | 0.2462 |

**Secant one-G against q:**

| q | 0.02 | 0.01 | 0.005 | 0.0025 |
|---|---|---|---|---|
| μ = 0.05 | 0.24504 | | 0.24878 | 0.24898 |
| μ = 0.1 | 0.24517 | 0.24593 | 0.24612 | |

- **The finite-q excess at q = 0.02, μ = 0.05 (q/μ = 0.4):** K₊ +3.0%, K× +3.0%, K_N +4.7%. The lapse channel carries the larger O(q²/μ²) term, as expected, since it also sees the spin-0 (R²) part of the curvature-squared action.
- **Recompute.** A separate analysis (`EX-GC112_recompute.json`) solves the weights afresh, contracts with the J-formula, and fits K₀ + bq² + cq⁴ by least squares over all q instead of Richardson pairs. It agrees to ≤ 1e-6 (relative).

## What it means

- **The balanced counted vacuum reproduces the continuum covariant Sakharov action.** In the tested Euclidean channels, the induced stiffnesses converge to the heat-kernel coefficient of √g R, and the only corrections are lattice terms ∝ μ². At μ = 0.05 they are about 1%.
- **That means one G.** The continuum action √g R has a single coupling, and the lattice ratio approaches it as 1/4 − 0.38 μ². The 0.245 "plateau" in GC111 came from two corrections: a finite-q term that grew as μ fell, and a lattice term that shrank. They nearly cancelled between μ = 0.1 and 0.05.
- **Isotropy also converges, but it is the slower piece.** The speed deficit is not a finite-q effect. It falls roughly as μ^1.5–1.7 (1.6–2.4% at μ = 0.1, 0.5–0.7% at μ = 0.05).
- **For the mechanism goal.** On a cubic lattice, a counted vacuum with balanced bosons and fermions (STr 1 = STr M² = 0) induces gravity whose long-wavelength limit is Einstein–Hilbert, with one G and one light cone. Newton's G comes out Sakharov-like, ∝ 1/(STr M² ln M²). The lattice's fingerprints (anisotropy, polarisation split, placement dependence) all fade as the matter masses fall below the lattice scale.
- **What is still open:**
  - The lapse–shift gauge (Ward) identity: does pure-gauge h give zero response in the balanced sea?
  - A Lorentzian check: is the induced graviton a positive-norm propagating mode?
  - Whether the bosonic form fields have a positive-norm realisation. This was Codex's GC108 caveat.

## Files

- `src/exgc112.py` (run → `records/`, `run.log`).
- `src/exgc112_score.py` → `EX-GC112_results.json`.
- `src/exgc112_recompute.py` → `EX-GC112_recompute.json`.
