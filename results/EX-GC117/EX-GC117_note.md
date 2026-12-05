# EX-GC117 note — one G and the gauge identity with spinor-coupled fermions

2026-12-05 | EXPLORATORY | Claude | PI CLOSED 2026-12-05 20:40 UTC | [Plan](../../spec/EX-GC117_plan.md) (committed before the run) | PI go-ahead 20:13 UTC, default cap 2 core-h; used **0.61 core-h** (6 records). Cloud, Linux, Python 3.13.18, numpy 2.5.3. CVM, our construction.

## Result first

**The spinor term from GC116 is not diffeomorphism-covariant at the lattice scale.** Its uncancelled lattice-scale stiffness, which now sets G, is not Einstein–Hilbert-shaped:
- **One G fails.** 2K₊/K_N = **0.163**, against 1/4 for GR. The spinor term adds ΔK_N ≈ 0.353 per fermion flavour, but only ΔK₊ ≈ 0.029.
- **Gauge identity fails.** Measured on the spinor term's own contribution (post hoc), the identity is violated at 27–42% of that contribution's tensor stiffness, depending on the gauge direction.

So GC116's tensor speeds (within 3% of 1) were not enough: the lattice-scale piece passes a speed test but fails one G and gauge invariance.

**The registered gauge test (Q2, Q3) was badly designed.** It tested a single flavour, assuming each flavour is separately covariant. That holds in the continuum but not on the lattice. A single Hodge flavour violates the identity at 35–145%, and the CVM's balanced sums exist precisely to cancel those lattice-scale pieces. The control therefore failed (Q3), and by the frozen reading Q2 cannot be read. The meaningful quantity is the spin-minus-Hodge difference for the same flavour: the spinor term's own contribution, which nothing cancels. I computed that post hoc and report it as such.

## Scores (registered, not re-scored)

| | Prediction | Result | Verdict |
|---|---|---|---|
| S | bilinear engine exact; imaginary parts ≤ 1e-12 | diag ≤ 7.5e-14, polarisation ≤ 1.2e-14; imag ≤ 7e-17 | pass |
| Q1 | 2K₊/K_N = 0.25 ± 5% (spectrum C, μ = 0.1, with V_R) | 0.163 (K₊ = 0.0857, K_N = 1.055) | **FAIL** |
| Q2 | gauge residual ρ ≤ 2%, spinor flavour m = 0.1 | 1.33 / 0.34 / 0.34 / 1.33 (ξ = t, x, y, z ordering as in the code) | **FAIL** |
| Q3 | same bound, Hodge control | 1.45 / 0.35 / 0.35 / 1.45 | **FAIL** (design flaw) |

**Post hoc, spinor term alone** (spin − Hodge at the same q, same flavour), normalised by its own TT stiffness: ρ = 0.42, 0.28, 0.28, 0.42.

**Separate recompute** (`src/exgc117_recompute.py`): weights solved afresh and K₊ written out by hand as 2a − xxyy/2. It reproduces the ratio 0.16260 and all residuals to 1e-11.

## What this means

- **The tension is now sharp.**
  - Hodge-coupled fermions: their lattice-scale terms cancel against the bosons (good one G at 0.249, gauge residuals ≤ 0.5%), but they are negative-norm (ghost).
  - Spinor-coupled fermions: positive-norm, but the extra term's lattice-scale stiffness does not cancel and is not covariant (one G 0.163, gauge violations about 30–40%).
- **Options**, each a new study:
  - **(a) Cancel the spinor term's lattice-scale pieces.** Add heavy spinor-coupled Pauli–Villars partners of opposite statistics at a mass near the lattice scale. They are negative-norm, but only at the cutoff, as in standard Pauli–Villars. This would bring G back to the μ-scale Sakharov value, so the physical low-energy sector stays positive and covariant.
  - **(b) A covariant lattice spinor coupling.** For example a finite-element or simplicial Dirac operator with the spin connection on links, where the lattice-scale stiffness is covariant by construction.
  - **(c) Codex's original check.** The full H g on the balanced Hodge vacuum, about 1.7 core-h.
- **What I'd do next:** (a). It reuses the CVM's cancellation idea, moves the ghost to the cutoff, and is cheap to test with the existing engine.

## Files

`src/exgc117.py` (bilinear `respB`, run), `src/exgc117_score.py`, `src/exgc117_recompute.py`, `results/EX-GC117/` (checks, records, results, recompute, run log).
