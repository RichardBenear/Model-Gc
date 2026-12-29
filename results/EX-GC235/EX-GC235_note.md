# EX-GC235 (EXPLORATORY): boson–fermion mode balance removes the unit ambiguity and leaves an attracting, nearly mass-independent induced coupling, but it still differs between ensembles

Our construction (CVM). 2026-12-29 | Claude | Go-ahead: "Do the balance desk check" (Richard, 15:25 UTC). Forecasts frozen in the LOG row and pushed (commit ecb8dfd) before computing. Compute about 0.16 core-h (cloud, 4 workers).
Closure: PI CLOSED on merge of PR #269, unless the PI says "it's open".

## Result
1. **Exact algebra (P1 PASS, 4e-12).** On a closed 3-manifold the alternating sum of the form Laplacians' log-determinants vanishes. So one Kähler–Dirac fermion equals a 0-form plus a 2-form sector, and one fermion plus two real substrate scalars (one complex scalar, the mode-balanced set) is exactly ln det(m² + L2). That sector has 2 modes per tetrahedron and none per vertex. Its induced coupling no longer depends on the units modes are counted in (shift exactly 0).
2. **The balanced coupling is resolved, of the attracting (Einstein) sign, and nearly mass-independent.** The induced k0 per balanced set is:
   - k0 = 0 ensemble: +1.65(7), +1.57(6), +1.38(4) at m = 0.2, 0.5, 1;
   - k0 = 4 ensemble: +1.28(7), +1.28(6), +1.21(4).
   - **P3 PASS:** the spread over mass is 6–18%, under the 30% limit.
   - **P2 FAILED:** I had forecast |c0| < 1. It is about half the unpaired fermion's +3.3, not far below it.

   It comes from geometry. More vertices at fixed volume means edges shared by fewer tetrahedra, which stiffens the 2-form operator.
3. **Not one constant coupling (P4 FAILED).** At the same mass the two ensembles differ by z ≈ 3.7 (m 0.2) and 3.2 (m 1). Post hoc reading: the ensembles have different mean curvature (N0/N3 = 0.17 vs 0.21). A log-determinant also contains curvature-squared terms, so its slope in N0 depends on where the ensemble sits. Separating the Einstein term from those terms needs a range of curvatures, not two points.

| induced k0 per set | m 0.2 | m 0.5 | m 1 |
|---|---|---|---|
| fermion alone, k0 0 (unit-dependent) | +3.37(8) | +3.33(6) | +3.28(4) |
| two real scalars, k0 0 (unit-dependent) | −1.72(1) | −1.77(1) | −1.90(0) |
| **balanced, k0 0** | **+1.65(7)** | **+1.57(6)** | **+1.38(4)** |
| **balanced, k0 4** | **+1.28(7)** | **+1.28(6)** | **+1.21(4)** |

## Reading
- **The balance condition is a real constraint.** Requiring the induced coupling to be independent of units forces a fixed boson-to-fermion mode ratio per cell: two real scalars per Kähler–Dirac fermion in 2+1D. That is a prediction of the counting, not a fit.
- **With the balance, the substrate gives a definite attraction** of order one in cell units, with no partner masses and no Wilson r. It is only weakly sensitive to the common mass.
- **What is still missing:** a clean separation of the Einstein term from the curvature-squared terms (P4), and the 4D version of the balance. In 4D the alternating sum gives F_DK = ln L0 + ln L2 + ln L4, so the balanced partner set changes.

Files: src/exgc235.py, src/exgc235_score.py, results/EX-GC235 (6 replica records, score). Separate check: the per-sample identity (P1) is computed independently of the fit. Platform: Linux cloud, Python 3.13.18, numpy 2.5.3, scipy 1.18.1, numba (pip, latest).
