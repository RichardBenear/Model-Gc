# EX-GC118 plan — Pauli–Villars-regulated spinor fermions: covariant and healthy below the cutoff?

2026-12-05 | EXPLORATORY | Claude | Richard: "go ahead with the PV spinor run" (20:45 UTC). No cap named, so the default **2 core-h** applies, with an in-run stop at 1.9. CVM, our construction.

## Why

- **GC116:** spinor-coupled fermions remove the ghost.
- **GC117:** the spinor term's lattice-scale stiffness does not cancel and is not covariant (one G 0.163; gauge violation 27–42%).
- **The fix tested here:** cancel every lattice-scale piece the way the CVM did, but with **spinor-coupled Pauli–Villars (PV) fields** in place of the Hodge bosons.
  - The vacuum becomes physical fermions μ, 2μ, 3μ (+1 each), plus three heavy PV fields of the same type. Their weights are fixed by STr 1 = STr M² = STr M⁴ = 0 over the whole set.
  - Every field has the same operator D_Hodge + V_R, so all mass-independent, M² and M⁴ lattice pieces cancel, including the spinor term's.
  - The PV fields are negative-norm, as regulators always are. Their spectral weight starts only at their pair threshold 2M ≥ 0.8 (8μ). Below that, only the physical spinor fermions contribute (c = +24 each, positive).
  - **The CVM's Hodge bosons are no longer needed.** This is ordinary PV-regulated induced gravity, with G set by the PV scale: K ∝ STr M² ln M².

## Spectra

| Set | Masses (weights) | STr M² ln M² |
|---|---|---|
| A | physical 0.1, 0.2, 0.3 (+1); PV 0.4 (−10.80), 0.5 (+11.09), 0.6 (−3.29) | 0.142 |
| B | physical as A; PV 0.6 (−13.00), 0.75 (+14.38), 0.9 (−4.38) | 0.483 |

Set B is A's PV scale × 1.5. It tests whether covariance improves as the PV masses come down, relative to the lattice.

## Method

- **Engines.** `exgc116.resp` (Whitney, a = 0.9, V_R) and `exgc117.respB` (bilinear). Physical-fermion inputs reuse GC113/116/117 records (same engine, L = 20).
- **One G.** 2K₊/K_N at q = 0.01, L = 20, as GC117 (K₊ from temporal invariants, K_N from the lapse).
- **Ghost.** Balanced temporal F(Q) at Q/μ ∈ {0.05 … 1.5}, degree-4 fit, F(−ω²) for ω < 2μ (GC114 method). Set A only.
- **Speeds.** GC108 channels at q = 0.01. Set A only.
- **Gauge identity.** Full H g on the balanced sum, which is the correct object. GC117's single-flavour test was the design flaw.
  - Gauge modes ξ_t and ξ_y at q = 0.02 (1, 0, 0, 1)/√2, the worst and a mixed mode from GC117.
  - Ten basis components, subtracted at q = 0, normalised by the balanced TT stiffness at the same q.
  - Set A, **L = 16** for cost.
- **Uniform term.** Balanced Π(0) for set A: the graviton mass term. Reported.

## Scored predictions

| | Prediction | Prior |
|---|---|---|
| P1 | Positive G: balanced F(0) > 0 for A. The forecast from GC116's per-flavour F(0)(m) fit is ≈ 3e-4. | moderate–high |
| P2 | No ghost below 2μ: F′(0) < 0 and F(−ω²) > 0 for ω < 2μ (set A) | high |
| P3 | One G: 2K₊/K_N = 0.25 within 5% (set A) | moderate |
| P4 | Covariance improves with lighter PV: \|2K₊/K_N − 0.25\| is smaller for A than for B | moderate |
| P5 | Gauge identity on the balanced sum: ρ ≤ 5% for both modes (set A, L = 16) | moderate |
| P6 | Tensor speeds within 5% of 1 (set A) | moderate–high |

## Frozen reading

- **P1–P3, P5, P6 pass.** A PV-regulated counted spinor vacuum gives linearised GR below the PV scale: positive-norm, one G, one light cone, gauge-invariant. The CVM's Hodge bosons are then unnecessary.
- **P3 or P5 fails and P4 passes.** The approach works in the limit of light PV fields relative to the lattice. The next test is PV scale versus lattice spacing.
- **P3 and P4 both fail.** The spinor term's non-covariance is not a pure lattice-scale constant. Its form must change (a covariant lattice spin connection).

## Budget

84 jobs:
- set A singles: 18 per mass;
- set B: 6 per mass;
- 12 bilinear jobs at L = 16.

About 1.5 core-h. Cap 2, in-run stop at 1.9, singles first.
