# EX-GC93 note — compact 3D sources in the Dirac–Kähler sea

2026-12-03 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC93_plan.md) (PI go-ahead 15:47 UTC; cap raised by the PI to 3.5 core-h at 16:16 UTC) | Run: `python src/exgc93.py` (calibration, then pairs; resumed once) · recomputation `python src/exgc93_recompute.py` | 3.05 core-h. Our construction; not LaViolette's Model G and not Chain Theory.

## Conclusion first

- **The 3D forecast works.** Before any pair energy, I took the empty sea's 3D response (one exact response column) and each isolated point source's own 3D charge. With no fit, these predict the exactly minimised N-mediated energy and the one-site force in both boxes and along all three directions.
  - Energy within 1.66% and force within 1.70% at δ = 0.1; both are halved at δ = 0.05 (0.82% / 0.84%).
  - P4 and P5 pass in all three sets.
- **But the force is not simply attractive.** Like point sources **repel** along the cube axis and the body diagonal, and **attract** along the face diagonal. The registered attraction test (P6) fails.
  - The kernel forecast this pattern before the pair runs (calibration commit `0eb65f6`), and every one of the 16 measured signs matches it.
- **Why.** A point defect's lapse charge is a compact pattern that alternates in sign over its own cell:
  - +5.4e-3 at the defect vertex;
  - −7.5e-3 at axis neighbours;
  - +6.5e-3 at face-diagonal neighbours;
  - −5.7e-3 at body-diagonal neighbours.
  
  Its net charge is small (Q = −1.04e-3) and its tail beyond two sites is about 1e-7. At these separations (r ≤ 5, inside the field's correlation length 1/m = 5, in boxes of 8 and 10), the interaction is set by this cell-scale pattern and by the periodic images, not by a monopole.
- **No inverse-square content.** The 1/r monopole reading misses by 29% at best and by up to a factor of about 30, often with the opposite sign. As frozen, the box is far too small for that claim.
- **The full 3D kernel matters here, unlike in 92.** A periodic Poisson forecast with 90's stiffness alone misses by 4.5–134%.

## Registered scores

| | Quantity | Prediction | Result | Verdict |
|---|---|---|---|---|
| P1 | 3D kernel: cubic symmetry; two FD steps | ≤ 1e-8; ≤ 1e-6 | 1.2e-11 / 9.7e-12; 1.8e-9. Every nonzero 3D mode is positive (min â = 1.86 at L = 10). Small-k stiffness 4.867 (L = 10), 4.869 (L = 8), vs 90's 4.859 | **pass** |
| P2 | floor ε_F | ≤ 1e-11 | 5.6e-10 (L = 10), 4.2e-10 (L = 8). Full-matrix eigenvalue sums round off far more than 92's block sums | **fail** |
| P3 | convergence; restart | gradient ≤ 1e-10, mean ≤ 1e-13; restart within ε_Δ | max gradient 1.5e-11, 4 iterations everywhere; restart Δ identical to the base run | **pass** |
| **P4** | **E_N vs E_pred, \|r\| ≥ 2** | **within 2% + 0.3% abs + ε** | worst \|rel\|: 1.66% (L = 10, δ = 0.1), 1.65% (L = 8, 0.1), 0.82% (L = 8, 0.05) | **pass, all 3 sets** |
| **P5** | **F vs F_pred, 3 directions** | **within 3% + 0.5% abs + ε** | worst \|rel\|: 1.69% / 1.70% / 0.84% | **pass** (with the P2 gating below) |
| **P6** | **resolved attractive at every P5 point** | **attractive** | axis: resolved **reversal** (repulsion) at every s; face diagonal: attractive; body diagonal: **reversal** | **fail** (as the frozen forecast itself said) |
| P7 | exchange (L − 3 vs 3); rotation (0,3,0) vs (3,0,0) | within ε_E | ≤ 5.5e-12 | **pass** |
| P8 | ρ(0.05)/ρ(0.1) at (3,0,0), L = 8 | 0.3–0.7 if resolved | residuals 2.5e-10 and 3.3e-11, both below 10ε_E = 6.3e-9 | **inconclusive** (post hoc ratio 0.51) |
| P9 | box dependence E_N(L = 10) − E_N(L = 8) | within summed tol | passes at all 6 shared r | **pass**, but weak: the tolerances are mostly larger than the differences. Best resolved: ax4, −3.019e-9 measured vs −3.022e-9 predicted |

**P2 gating (frozen rule).** Amplitude scoring is invalid wherever 3ε_F ≥ 10% of |F_pred|. That removes two points:
- L = 10, δ = 0.1, axis s = 4 → 5;
- L = 8, δ = 0.05, axis s = 3 → 4.

Both still match within 1.4% and 0.7%, and their sign labels are kept. Every other force point is scored and passes.

**Cost overrun (recorded).** Planned at 1.0–1.3 core-h with a 2 core-h cap; used 3.05 core-h.
- L = 10 relaxations took about 580 CPU-s each under parallel load, about 4× my solo benchmark. This is the same lesson as 84: benchmark under full parallel load.
- I stopped the run at 1.35 core-h (four L = 10 runs kept).
- The PI raised the cap to 3.5 core-h, and the run resumed with 2 workers. Running only 2 at once did not lower the CPU time per L = 10 job.

## Readings (not scored)

- **Charge structure.** Q/δ = −0.01390 (L = 8, δ = 0.1), −0.01279 (L = 8, 0.05), −0.01038 (L = 10, 0.1), against weak limits of −0.01189 and −0.00837. The profile is dominated by the alternating cell pattern described above.
- **Direct fixed-N exchange.** It is 15–100× larger than E_N at r = 2–3. For example, at L = 10, axis r = 2: −2.4e-5 vs +2.6e-7. Δ removes it exactly.
- **Long-wave comparator** (periodic lattice Poisson with K_DK = 4.859, same charge profiles): it misses E_N by 38–69% along the axis, −5% to +59% along the face diagonal, and +106% to +134% along the body diagonal. In 3D the finite-wavevector kernel is essential at these ranges, so this test does discriminate it.
- **1/r reading** (−Q²/(4πK r)): it misses by 29% at best and by up to a factor of about 30, with the sign often reversed. That is expected for r ≤ 1/m in a periodic box with a mean-zero Green function.
- **Residual scaling.** At (3,0,0), L = 8, ρ is −1.10% at δ = 0.1 and −0.56% at δ = 0.05, a ratio of 0.51. That is consistent with a correction ∝ δ, but unresolved under the frozen rule.
- **The field stays weak.** max |N − 1| = 5.4e-4.

## Separate recomputation

`src/exgc93_recompute.py` uses none of the exgc93 code. It builds the full L³ × L³ stiffness matrix from the archived column, solves the mean-constrained (bordered) system by dense linear algebra, and contracts with the translated probe charge.
- Predictions agree with the driver's FFT pseudo-inverse to 6e-9.
- Worst energy misses: 1.657%, 1.652% and 0.819%. Worst force misses: 1.691%, 1.702% and 0.842%. Same as the driver.
- The 16 sign labels are identical.

Shared dependencies: the archived column, charges and Δ values (not a second simulation).

## What this means for the gravity question

- **Confirmed in 3D, not only planes.** 92's lesson holds: the counted DK vacuum's static linear response, plus each source's own charge, predicts the N-mediated interaction quantitatively with no fit. The empty sea's 3D response also has no unstable mode.
- **A bare mass defect is not yet a gravitating "particle".** Its lapse charge is a compact, sign-alternating cell pattern with a small net monopole. Within the correlation length 1/m, that pattern, not the monopole, sets the force, so the sign depends on direction.
- **What an attractive 1/r law needs:**
  - separations well beyond both the pattern's size and 1/m;
  - boxes much larger than that;
  - or sources whose charge is monopole-dominated (smoother sources, or a larger m that shrinks 1/m).

  Full diagonalisation cannot reach those sizes (L = 10 is already 8000 states).

**Possible next step (not approved):** freeze a monopole-regime forecast. Either:
- validate linear response once more at accessible sizes with m raised to 0.5–1 (so 1/m ≪ L/2), then predict the far field in large boxes from the kernel plus calibrated charges; or
- build a sparse exact solver (for example a Chebyshev expansion of the projector) to reach L ≈ 20–24.

## Limits

L = 8 and 10 periodic boxes (images large; r ≤ 1/m); rule G only; m = 0.2; static N; DK sea only (no scalars); point mass defects, not particles or knots; the force is an energy difference, not an acceleration; LNO at vertices assumed; G in lattice units.

Platform: Linux x86_64, Python 3.13.18, numpy 2.5.3, scipy 1.18.1. CPU 10995 s (3.05 core-h): calibration 0.70 core-h, then 37 relaxations (resumed once).
