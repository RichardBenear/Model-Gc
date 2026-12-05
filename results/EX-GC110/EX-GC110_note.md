# EX-GC110 — a quadrature pilot for the balanced lapse stiffness (results)

2026-12-05 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC110_plan.md) (committed before the run). PI go-ahead 00:50 UTC ("go ahead"), cap 3 core-h; used 2.42 core-h of production plus 0.10 of development. Cloud, Linux, Python 3.13, numpy 2.x. Our construction; not LaViolette's Model G and not Chain Theory. **PI CLOSED 2026-12-05 14:54 UTC.**

## Result in one paragraph

**μ = 0.05 is now resolved for the lapse sector, and GC109's failure was grid error.**
- With the mapping a = 0.9 at L = 32, the balanced lapse stiffness converges to 0.015% (spectrum A) and 0.15% (spectrum B). a = 0.95 agrees.
- **Both values are positive:** K_N = 1.650 × 10⁻⁴ (A) and 4.42 × 10⁻⁵ (B). B's negative value in GC109 was an artefact.
- **The spectra scale as the continuum predicts.** K_N(A)/K_N(B) = 3.73, 2.3% from the continuum 3.82.
- **Sakharov scaling is reached.** K_N/μ² for A is 0.0660, the same as at μ = 0.1 (0.066). GC109's apparent 13% change was grid error.
- **The momentum dependence is small and now resolved.** Halving q lowers K_N by 3.3% (A) and 5.4% (B), stable to 0.02% between grids. GC109's single-grid 11% was mostly grid error.
- **The error law half-works.** P1 passes for A (0.364, forecast 0.351) but fails for B (0.431 against a 0.30–0.40 window). The forecast best mapping, a = 0.9, was right, and a = 0.95 was nearly as good.

## Scores

| | Prediction | Measured | Verdict |
|---|---|---|---|
| S1 | (a) GC109 lapse record reproduced ≤ 1e-12; (b) imaginary ≤ 1e-12; (c) single-flavour K_N across mappings ≤ 1e-4 | (a) 0 (bit-identical); (b) 3.5e-17; (c) 1.2e-6 | **pass** |
| P1 | a = 0.8 change ratio (24 → 28)/(20 → 24) in 0.30–0.40, both spectra | A 0.364; **B 0.431** | **fail** (B) |
| P2 | a = 0.9: L 28 → 32 ≤ 0.3% (A), ≤ 1% (B); a = 0.9 and 0.95 agree at L = 32 within the same bounds | A 0.015%, 0.007%; B 0.15%, 0.18% | **pass** |
| P3 | K_N > 0 for both; A/B within 3.67–3.97 | 1.650e-4, 4.42e-5; ratio 3.733 | **pass** |
| P4 | K_N(q = 0.01)/K_N(q = 0.02) at a = 0.9 changes ≤ 0.3% from L 28 → 32 | A 0.008%, B 0.023% | **pass** |

## Numbers (balanced K_N, μ = 0.05, q = 0.02)

| | L = 20 | 24 | 28 | 32 | three-point extrapolation |
|---|---|---|---|---|---|
| A, a = 0.8 | 1.0736e-4 | 1.4411e-4 | 1.5750e-4 | | 1.652e-4 |
| A, a = 0.9 | 1.6428e-4 | 1.6518e-4 | 1.6500e-4 | 1.6502e-4 | 1.6502e-4 |
| A, a = 0.95 | 1.7093e-4 | 1.6584e-4 | 1.6497e-4 | 1.6501e-4 | 1.6501e-4 |
| B, a = 0.8 | −2.60e-6 | 2.503e-5 | 3.694e-5 | | 4.60e-5 |
| B, a = 0.9 | 4.6736e-5 | 4.3820e-5 | 4.4146e-5 | 4.4210e-5 | 4.423e-5 |
| B, a = 0.95 | 4.0168e-5 | 4.6143e-5 | 4.4130e-5 | 4.4131e-5 | 4.413e-5 |

The full sequences are in `EX-GC110_results.json`.
- **q-dependence (a = 0.9, L = 32):** K_N(0.01)/K_N(0.02) = 0.9666 (A) and 0.9461 (B).
- **Fitted decay rates d:**
  - a = 0.8: 0.252 (A) and 0.210 (B), against the forecast 0.262.
  - a = 0.9: 0.40–0.49 (A) and 0.41–0.55 (B), against 0.498, with sign-alternating changes as forecast for an off-axis root.
  - a = 0.95: the changes fall faster than forecast at the last step.
- **Against the continuum:** Codex's continuum targets are 1.554e-4 (A) and 4.07e-5 (B). The lattice values are 6.2% and 8.6% above them, consistent with O(μ) lattice corrections.
- **Recompute.** A separate analysis (`EX-GC110_recompute.json`) solves the supertrace weights afresh, rebuilds every K_N from the raw records and recomputes the forecast d. It agrees to round-off.

## What it means

- **The lapse sector of the balanced vacuum is resolved at μ = 0.05.** Its Newtonian stiffness is positive for both spectra. Its size scales with the spectrum as the continuum Sakharov formula predicts, and it has reached the μ² regime. This supports GC108's picture that only long-wavelength physics near the masses survives the boson–fermion cancellation.
- **GC109's failures were the grid, as suspected.** Its a = 0.8 K_N values (0.05–1.44e-4 for A, negative for B at L = 20) were under-resolved; a = 0.8 is still 4.5% low for A at L = 28.
- **Why P1 failed for B.** The forecast assumed a single pole dominates the error. B's error decays more slowly than its lightest pole allows. That can happen when two poles contribute with opposite signs. The lightest-pole d still predicted the best mapping correctly, so the practical rule holds, but the single-exponential model is not exact.
- **One G at μ = 0.05 is still not scored.** Combining this K_N with GC109's unconverged L = 24 axial K₊ (1.95e-5) gives 2K₊/K_N ≈ 0.236. That is a rough reading only, because K₊ moved 8.8% on GC109's last grid. The follow-up should settle it.

## Next step (as frozen)

Rerun the GC109 tensor channels at μ = 0.05 with a = 0.9, at L = 28 and 32, to score isotropy and one G there. Then the gauge identity with lapse and shift.
- Cost estimate: the full channel set is about 5.5 times the lapse-only cost per job. Spectrum A alone at L = 28 and 32 would be about 2.1 core-h, so L = 28 alone (about 0.8 core-h) may be enough given how far a = 0.9 has converged there.

## Files

- `src/exgc110.py` (run → `records/`, `run.log`).
- `src/exgc110_score.py` → `EX-GC110_results.json`.
- `src/exgc110_recompute.py` → `EX-GC110_recompute.json`.
