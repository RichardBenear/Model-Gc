# EX-GC144 note: the CVM inherits the everpresent-Λ scaling, but its natural amplitude is ~100× too large (EXPLORATORY)

2026-12-13 | cloud (Linux, 4 workers) | Claude: all roles | CVM, our construction.
Plan `spec/EX-GC144_plan.md` (frozen in 0dc2cfe). PI go-ahead 2026-12-13 00:02 UTC (card "Run it, cap 3 core-h (cloud)").
Compute: 2.45 core-h production ledger + ~0.10 recompute + gates (seconds) ≈ 2.56 of 3. **PI CLOSED 2026-12-13 01:54 UTC** ("go ahead and close").

## Result first
- **The 1/√N law holds.** On the fixed-count ("number = volume") random substrate, the realised vacuum term of a sample
  fluctuates by σ_Γ/√N per event, with σ_Γ constant in N. 3D exponents of sd(Γ/N) are −0.49, −0.46, −0.56 (±0.05 to
  0.07) over a 19× range in event count. In 4D the per-event noise is the same in boxes 3 and 4 (ratio 0.98 at s = 2).
  No cancellation and no long-range build-up was seen. So the CVM inherits the everpresent-Λ scaling, δΛ ∝ 1/√N, with
  the Step 1 caveats (this is the central limit theorem for local noise; the CVM has no growth rule yet).
- **The amplitude is too large at the natural scale.** α_CVM = 8πG σ_Γ = **2.14 ± 0.18** with the regulators at the
  cell scale (s = 1) and 5.33 at s = 2. The everpresent-Λ models need α ≈ 0.01–0.02, and their published model
  breaks down near α ≈ 1. α grows with the regulator-to-cell ratio as about s^1.3. A power-law extrapolation (reading
  only) reaches α = 0.015 at s ≈ 0.02, i.e. regulator fields about 45× lighter than the cell scale.
- Plain reading: the CVM gets the right *law* for free. To get the observed *size*, it needs its vacuum's heavy fields
  well below the cell scale, or a further suppression this test does not contain. That is now a concrete constraint
  on the model rather than a free parameter.

## Scores (frozen forecasts)
| | forecast | result | score |
|---|---|---|---|
| F1 s 0.5 (3D, L 8–16) | exponent in [−0.65, −0.35] | −0.491 ± 0.070 | pass |
| F1 s 1 (3D, L 6–16) | same | −0.457 ± 0.051 | pass |
| F1 s 2 (3D, L 6–16) | same | −0.561 ± 0.048 | pass |
| F2 s 2 (4D) | σ_Γ(L4)/σ_Γ(L3) in [0.75, 1.33] | 0.985 ± 0.131 | pass |
| F2 s 1 (4D) | reported only | 0.921 ± 0.115 | – |
| F3 | α(s 1, 4D L4) in [0.7, 6] | 2.14 ± 0.18 | pass |
| F4 | α(2)/α(1) in [1.5, 5] | 2.49 | pass |
Gates: G1 factorisations 1.7e-16 (3D block route), 8.0e-16 (4D SuperLU); G2 8.9e-16; G3 0. All pass.

## Per-point values (σ_Γ = sd(Γ)/√N, noise per event; mean Γ/N = lattice vacuum density)
| d | L (N) | samples | s 0.5 | s 1 | s 2 | mean Γ/N at s 1 |
|---|---|---|---|---|---|---|
| 3 | 6 (216) | 40 | 8.4e-5 | 8.3e-4 | 7.9e-3 | 0.01406 |
| 3 | 8 (512) | 40 | 9.0e-5 | 9.4e-4 | 7.4e-3 | 0.01390 |
| 3 | 10 (1000) | 40 | 10.9e-5 | 9.7e-4 | 6.1e-3 | 0.01388 |
| 3 | 12 (1728) | 40 | 10.7e-5 | 9.9e-4 | 6.0e-3 | 0.01388 |
| 3 | 16 (4096) | 40 | 9.4e-5 | 9.5e-4 | 7.0e-3 | 0.01388 |
| 4 | 3 (81) | 47 | – | 2.13e-3 | 1.98e-2 | 0.02107 |
| 4 | 4 (256) | 44 | – | 1.96e-3 | 1.95e-2 | 0.01529 |
8πG = 1094.5 (s 1), 273.6 (s 2) in cell units (continuum heat-kernel value; numerical integration in the recompute
agrees to 1e-11).

## Readings (not scored)
- Distributions are close to Gaussian: |skew| ≤ 0.71, |excess kurtosis| ≤ 1.04, largest |z| 3.04 (one 3D L6 sample).
  No sliver-driven tails.
- The sample's own counts of edges, triangles and higher cells explain 16–29% of the variance in 3D and 49–75% in 4D.
  A counting rule that also fixed those counts would remove much of the noise and lower α (development said 77–85%;
  the production values are lower).
- The mean vacuum density (0.0139 per event in 3D at s 1) is constant in N to 1e-4 for L ≥ 8. That is the part
  number = volume removes (GC121). In 4D at s 1 it still moves between boxes 3 and 4 (finite box), as noted in the plan.

## Recompute (`src/exgc144_recompute.py`, `EX-GC144_recompute.json`)
Separate path: exact rational PV weights, jackknife and median-absolute-deviation noise, a weighted fit and a two-point
exponent, numerical 8πG, and W re-factorised with SuperLU for three production samples (relative differences 4e-16,
2.5e-15, 3e-16). All scores reproduce. Weighted exponents −0.488, −0.449, −0.578; two-point −0.48, −0.46, −0.54. The
robust (MAD) estimates scatter more (4D ratio 0.85 to 1.27; α_MAD 2.77), which is expected for 44–47 samples and
leaves every conclusion unchanged. Shared dependency: both paths build complexes with the GC133E engine.

## Deviations and disclosures
- The in-run stop (frozen at 2.6 with a 4 × 150 s reserve) ended production at 2.45 core-h, so 4D has 47 (L3) and
  44 (L4) samples instead of 48. All 3D points are complete. The round-robin order was designed for this.
- Development before the plan used ~2.1 core-h outside the cap (disclosed in the plan).

## Caveats (from Step 1, still open)
- Forms (Hodge Dirac–Kähler), not the CVM's spinors; Euclidean substrate; continuum G.
- On one fixed substrate the noise is a constant and drops out like the mean. It acts as Λ only if events are added
  over time with fresh noise, which the CVM does not yet model. A Λ varying in space and time is also not exactly
  Λ g_μν; the everpresent-Λ models share this.
- 4D boxes are small (3 and 4 cells across); the scaling evidence in 4D is a two-point check, not a fit.

## Possible next steps (not requested)
- Step 3 (cosmology) would only test α ≈ 2, which the published work says is already excluded. Better first: find
  what in the CVM could set s small, or a counting rule that removes the cell-count part of the noise. Then re-measure α.
