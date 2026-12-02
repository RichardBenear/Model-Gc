# EX-GC79 — controlled refinement of the t = 0 knot-pair force (results)

2026-12-01 | EXPLORATORY | PI CLOSED 2026-12-02 (Richard: "close 75-81.") | Claude | Plan `spec/EX-GC79_plan.md` (PI go-ahead 2026-12-01 13:37 UTC). Ran in the cloud (Linux, 4 cores, 15 GB; Python and NumPy versions in each record). 4.73 core-h (4.14 for the 32 force jobs, 0.59 for the four rest knots) against an 8 core-h cap. Peak memory 13.8 GB (h = 0.1). Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Conclusion first

- **With the geometry held fixed, R₀(4) does not settle at 1. It falls steadily through 1 and keeps going.**

  | h | 0.2 | 0.15 | 0.12 | 0.1 |
  |---|---|---|---|---|
  | R₀(4) | 1.0036 | 0.9997 | 0.9979 | 0.9965 |
  | R₀(3) | 1.0427 | 1.0401 | 1.0389 | 1.0381 |
  | λ* | 4.093 | 3.993 | 3.949 | 3.917 |
  | rest pull ÷ Newton | 0.944 | 0.965 | 0.973 | 0.978 |

  The registered h² fit is good (largest residual 1.9e-4) and extrapolates to **R∞(4) = 0.9944 and λ*∞ = 3.87**. Adding an h⁴ term moves R∞(4) by only 0.0006. A fit linear in h gives 0.989.
- **So the registered central predictions fail.** P3 (R∞(4) = 1.000 ± 0.002) and P2 (λ*∞ = 4.00 ± 0.05) fail. 78's apparent landing on 1 at h = 0.15 was the series passing through 1, which the review's caution about two points anticipated.
- **Everything the review asked us to check passes.**
  - Single-knot baseline: a lone knot's field-induced force is 1.3–3.9e-4 of the pair's (P6). The pull is mutual.
  - Upper and lower knots' F_grav are equal and opposite to 3e-5 (P9).
  - Separation: the pair excess falls as d^−1.997 over d = 8–11.2 (P7), at 0.943–0.944 of Newton.
  - 78's summed velocity changes R₀(4) by 1e-6 (P8).
  - A bigger matter box changes F_grav by 1e-9 (C6).
- **Reading, by the registered decision rule:** P3 fails with a good fit, which the plan reads as "the shift sector is missing something even for bound bodies". The size is small: a 0.56% shortfall in the moving pair's pull at λ = 4, or λ ≈ 3.87 needed. Before that reading is taken at face value, three confounders need ruling out. They are listed under Limits, and the first one is real.

## Scores (registered, not re-scored)

| | Quantity | Prediction | Result | |
|---|---|---|---|---|
| P1 | R₀(4) − 1 at every h | within ±0.004 | +0.0036, −0.0003, −0.0021, −0.0035 | pass |
| P2 | λ*∞ | 4.00 ± 0.05 | 3.867 | FAIL |
| P3 | R∞(4), h² fit | 1.000 ± 0.002 | 0.9944 | FAIL |
| P4 | rest F_grav ÷ Newton | 0.95 ± 0.04 | 0.944, 0.965, 0.973, 0.978 | pass |
| P5 | R₀(4) − R₀(3) | −0.039 ± 0.004 | −0.0391, −0.0404, −0.0410, −0.0416 | pass |
| P6 | single ÷ pair | within ±0.03 | ≤ 3.9e-4 | pass |
| P7 | separation exponent | −2.0 ± 0.2 | −1.997 | pass |
| P8 | summed − product velocity | within ±0.001 | −9e-7 | pass |
| P9 | upper ÷ (−lower) | 1 ± 0.01 | within 3.2e-5 | pass |

Decision rule: P3 fails, the h² fit is good (residuals < 0.001) and the h⁴ term moves R∞ by 0.0006 (< 0.002), so the registered reading is the second branch.

## Checks

- C1: final field residuals ≤ 1.7e-10: pass.
- C2: pair F_grav at δt = 0.01 and 0.005 agree to 3.1e-6 relative: pass. ~~(The summary's `C2` key also includes the single-knot jobs … that is not the registered check.)~~ [Correction after the Codex review: the plan's C2 makes no single-body exemption, so under its literal wording C2 FAILS for some single-knot jobs, whose near-zero F_grav (about 1e-8) changes by up to 0.93% relative. The largest absolute change is 1.35e-6 of the matching pair force, so no conclusion depends on it.]
- C3: matter SHA unchanged between the on and off evaluations (asserted; all 32 jobs completed).
- C4: rest-knot SHAs and gradients recorded in `rest_h*.json`.
- C5: the linear-field step matches 78's full step to 3e-8 (h = 0.2, 0.15): pass.
- C6: box check at h = 0.2, d = 9.6, matter half-width 12.8 against 12.0: ΔF_grav/F_grav = 1e-9.

## Recompute

`src/exgc79_recompute.py` uses δt = 0.01 forces, the antisymmetric pair force (lower − upper)/2 and a closed-form least-squares line. It gives R₀(4) = 1.00364, 0.99972, 0.99790, 0.99653, R∞(4) = 0.99439 and λ*∞ = 3.8674, matching the summary to 2e-6. Shared with the main path: the records, the kernel and the state construction.

## Review (Codex, 2026-12-01, `review/EX-GC79_codex_review.md`)

Reproduced every number; 7 of 9 predictions pass. Leave-one-out intercepts 0.99467 (no h = 0.1) and 0.99413 (no h = 0.2); single-body subtraction gives 0.99412. Its points: the h² intercept has no bound on errors shared across resolutions; knot-preparation bias should be measured by continuing the optimizer at fixed h and pairing old and new forces; the rest separation scan does not test the moving-to-rest benchmark at finite separation; the field box (16.2) was not varied. It recommends keeping λ = 4 as the reference and not fitting a new λ until a residual is attributed.

## Limits (what could make R∞ < 1 without the shift sector being wrong)

1. **The fine-grid rest knots are less converged.** One recipe (75's optimizer, 300 iterations) was applied at every h, as registered. The projected gradient rises from 7e-7 (h = 0.2) to 7e-5 (h = 0.1), and E₂/E₄ drifts (0.881, 0.932, 0.956, 0.977). The knot's flat-space stress excess Q/E − 1 is 0.063, 0.035, 0.023, 0.011: it scales as h² (1.58, 1.55, 1.58 × h²) except at h = 0.1 (1.14 × h²), where the under-converged knot departs from the trend. Since R₀ depends on the knots' internal stress, the h = 0.1 point, and so the extrapolation, carries this. **This needs checking first:** rerun the optimizer to a fixed gradient tolerance at every h.
2. **Unrelaxed product-ansatz states.** The force belongs to the instantaneous product of two flat-space knots placed in a well. Their mismatch with the well changes with h along with everything else.
3. **Continuum finite-size effects.** A moving extended body at d = 9.6 (core radius about 1) may not give R = 1 exactly even in the continuum; the point model's R = 1 is for point dust. The separation series is at rest only, so it does not bound this for the moving pair.

One speed, one orientation, G = 0.01.
