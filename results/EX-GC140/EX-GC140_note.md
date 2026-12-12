# EX-GC140: one-G rerun on the exact-geodesic random spinor substrate, 2+1D (EXPLORATORY)

CVM, our construction. Plan spec/EX-GC140_plan.md (frozen, commit 073644f). PI go-ahead 2026-12-11 23:11 UTC (card,
cap 65 PC core-h). Run on the PI PC (Windows 11, Python 3.13.2, numpy 2.2.4, scipy 1.16.1, 8 workers); in-run stop at
**57.3 core-h** (stop rule 60). Status: done. **PI CLOSED 2026-12-12 13:42 UTC.**

## Conclusion
With exact cells, the random spinor substrate gives the continuum one-loop gravity response in both channels to
within the noise. All three scored forecasts pass: no graviton mass (F1), one covariant action fits all five points
(F2, p = 0.99), and both channels have the continuum's sign (F3). But the data are not precise enough to separate a
Newton-constant shift from curvature-squared terms: a Newton-only fit is also acceptable (p = 0.27). So "one G" holds
here in the sense "lattice G = continuum G within roughly 30-60%", not as a sharp measurement. Both gates failed on
technical points (below) that do not touch the scored numbers.

## Scored outcome
| check | result | pass |
|---|---|---|
| G1 construction | anti-Hermitian 8e-16; curvature 3e-7; continuum cutoffs agree; geodesic residual <= 1e-11; **L16: 5 of 46 samples had incomplete Voronoi stars (11% > 5%)** | FAIL |
| G2 exact covariance | transverse gauge <= 1e-8; **longitudinal 1.0-1.2e-5 per mass (bound 1e-5)** | FAIL (narrow) |
| F1 no graviton mass | TT k = 0: D = -0.0003, SE 0.0086 | pass |
| F2 one covariant action | chi2 0.027 on 2 dof, p 0.99 | pass |
| F3 continuum-like | conformal +0.123 (7.7 SE, L12), +0.124 (4.5 SE, L16); TT L12 -0.0215 (4.7 SE) | pass |

Samples: L12 n0 40/40, L12 n1 49/80, L16 n1 46/60 (the stop came first: the PC ran ~3.5x slower per sample than
the cloud estimate, not 1.7-2.4x). Incomplete-star samples excluded per the plan (L12 n1: 1, L16 n1: 5).

## Points (PV-combined Delta, eps 0.5)
| point | samples | lattice | continuum | lattice/continuum |
|---|---|---|---|---|
| TT, L12, k 0 | 40 | -0.0261 +- 0.0086 | -0.0258 | 1.01 |
| TT, L12, k 0.524 | 48 | -0.0215 +- 0.0046 | -0.0206 | 1.05 +- 0.22 |
| TT, L16, k 0.393 | 41 | -0.0153 +- 0.0086 | -0.0212 | 0.72 +- 0.41 |
| conformal, L12, k 0.524 | 48 | +0.123 +- 0.016 | +0.081 | 1.52 +- 0.20 |
| conformal, L16, k 0.393 | 41 | +0.124 +- 0.027 | +0.110 | 1.13 +- 0.25 |

(EX-GC138 with the old cells: TT -0.095, conformal -0.220 at L12.) Per-sample sd: TT 0.03-0.055, conformal 0.11-0.18.

## Readings (not scored)
- Covariant fit: da = -3.4e-4 +- 3.7e-4 (I_R), db = 6.8e-4 +- 6.8e-4, dc = -1.3e-3 +- 1.5e-3; all consistent with 0.
  Relative to the continuum Newton coefficient (T/I_R at L16, 5.7e-4): dkappa/kappa = -0.59 +- 0.65.
- Newton-only fit: da = 1.5e-4 +- 0.9e-4, i.e. dkappa/kappa = +0.26 +- 0.16 (p 0.27).
- The L12 conformal point is 2.6 SE above the continuum; it carries most of the fit's lever on curvature-squared terms.

## The two gate failures
- G1: the incomplete stars occur also in the FLAT build (L16 seeds 35, 39), so they come from rare large empty
  regions of the Poisson points reaching past the candidate radius (more points at L16, so more such voids), not from
  curvature. Including those 5+1 samples moves the points by < 0.4 SE (TT L16 -0.0135, conformal L16 +0.132).
- G2: the longitudinal leftover is the same ~1.1e-5 at every PV mass, so it cancels in the PV sum (combined leftover
  4-7e-8), 10^5 below the signals. The bound was set per mass and is exceeded by 20%.

## Recompute (src/exgc140_recompute.py, separate path; shares the engine)
Lattice log-dets rebuilt on Linux from the seeds, dense slogdet vs the Windows records: <= 2.4e-11 (L12, L16).
k = 0 continuum by the 3D image sum -0.02584 vs spectral -0.02578. Curvature integrals from sympy <= 6e-6. Fit chi2
identical. Point means from raw records by a separate loop <= 2e-13.

## What it means for the goal
The construction question is settled: exact-geodesic random cells are intrinsic and reproduce the continuum curved
response, where the old cells did not. The physics question ("is the substrate's G the continuum one-loop G, and are
there extra local terms?") is answered only at the 30-60% level. Sharpening it needs ~10x more samples (noise, not
bias, is the limit), or a lower-noise observable.
